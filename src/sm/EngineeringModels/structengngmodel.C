/*
 *
 *                 #####    #####   ######  ######  ###   ###
 *               ##   ##  ##   ##  ##      ##      ## ### ##
 *              ##   ##  ##   ##  ####    ####    ##  #  ##
 *             ##   ##  ##   ##  ##      ##      ##     ##
 *            ##   ##  ##   ##  ##      ##      ##     ##
 *            #####    #####   ##      ######  ##     ##
 *
 *
 *             OOFEM : Object Oriented Finite Element Code
 *
 *               Copyright (C) 1993 - 2025   Borek Patzak
 *
 *
 *
 *       Czech Technical University, Faculty of Civil Engineering,
 *   Department of Structural Mechanics, 166 29 Prague, Czech Republic
 *
 *  This library is free software; you can redistribute it and/or
 *  modify it under the terms of the GNU Lesser General Public
 *  License as published by the Free Software Foundation; either
 *  version 2.1 of the License, or (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

#include "sm/EngineeringModels/structengngmodel.h"
#include "batch/batchmanager.h"
#include "parallelerrorguard.h"
#include "sm/Elements/structuralelement.h"
#include "sm/Elements/structuralelementevaluator.h"
#include "sm/Elements/Interfaces/structuralinterfaceelement.h"
#include "sm/Contact/ContactElement/structuralcontactelement.h"
#include "dofmanager.h"
#include "dof.h"
#include "element.h"
#include "timestep.h"
#include "outputmanager.h"
#include "activebc.h"
#include "assemblercallback.h"
#include "unknownnumberingscheme.h"
#include "outputwriter.h"
#include "outputselection.h"
#include "set.h"
#include "node.h"
#include "domain.h"
#include "fieldmanager.h"
#include "logger.h"
#include "generalboundarycondition.h"
#include "bcvaltype.h"

#include <algorithm>

#include "sm/Materials/structuralmaterial.h"
#include "sm/CrossSections/structuralcrosssection.h"

namespace oofem {

void LastEquilibratedInternalForceAssembler :: vectorFromElement(FloatArray& vec, Element& element, TimeStep* tStep, ValueModeType mode) const
{
    //static_cast< StructuralElement & >( element ).giveInternalForcesVector(vec, tStep, 1);
    element.giveCharacteristicVector(vec, LastEquilibratedInternalForcesVector, mode, tStep);
}

void LinearizedDilationForceAssembler :: vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const
{
    StructuralElement &selem = static_cast< StructuralElement & >( element );

    vec.clear();
    for ( auto &gp : *selem.giveDefaultIntegrationRulePtr() ) {
        /// @todo Problematic: Needs direct access to material model. Should do without (can be easily done by adding lots of code, but I'm searching for a simple, general, implementation) / Mikael
        auto epsilonTemperature = static_cast< StructuralMaterial *>( selem.giveStructuralCrossSection()->giveMaterial(gp) )->computeStressIndependentStrainVector(gp, tStep, VM_Incremental);

        if ( epsilonTemperature.giveSize() > 0 ) {
            FloatMatrix D, B;
            FloatArray s;
            double dV = selem.computeVolumeAround(gp);
            selem.computeBmatrixAt(gp, B);
            selem.computeConstitutiveMatrixAt(D, ElasticStiffness, gp, tStep);
            s.beProductOf(D, epsilonTemperature);
            vec.plusProduct(B, s, dV);
        }
    }
}

void InitialStressMatrixAssembler :: matrixFromElement(FloatMatrix &answer, Element &element, TimeStep *tStep) const
{
    static_cast< StructuralElement & >( element ).computeInitialStressMatrix(answer, tStep);
}

void LumpedInitialStressMatrixAssembler :: matrixFromElement(FloatMatrix &answer, Element &element, TimeStep *tStep) const
{
    static_cast< StructuralElement & >( element ).computeLumpedInitialStressMatrix(answer, tStep);
}



StructuralEngngModel :: StructuralEngngModel(int i, EngngModel *_master) : EngngModel(i, _master),
    internalVarUpdateStamp(0), internalForcesEBENorm()
{ }


StructuralEngngModel :: ~StructuralEngngModel()
{ }


void
StructuralEngngModel :: printReactionForces(TimeStep *tStep, int di, FILE *out)
//
// computes and prints reaction forces in all supported or restrained dofs
//
{
    FloatArray reactions;
    IntArray dofManMap, dofidMap, eqnMap;

    Domain *domain = this->giveDomain(di);

    // map contains corresponding dofmanager and dofs numbers corresponding to prescribed equations
    // sorted according to dofmanger number and as a minor crit. according to dof number
    // this is necessary for extractor, since the sorted output is expected
    this->buildReactionTable(dofManMap, dofidMap, eqnMap, tStep, di);

    //
    // print header
    //
    fprintf(out, "\n\n\tR E A C T I O N S  O U T P U T:\n\t_______________________________\n\n\n");

    // compute reaction forces
    this->computeReaction(reactions, tStep, di);

    //
    // loop over reactions and print them
    //
    for ( int i = 1; i <= dofManMap.giveSize(); i++ ) {
        int number = dofManMap.at(i);
        if ( !domain->giveOutputManager()->testDofManOutput(number, tStep) ) {
            continue;
        }
        DofManager *dman = domain->giveDofManager(number);
        fprintf(out, "\tNode %8d iDof %2d reaction % .4e    [bc-id: %d]\n",
                dman->giveLabel(), dofidMap.at(i), reactions.at( eqnMap.at(i) ),
                dman->giveDofWithID( dofidMap.at(i) )->giveBcId() );
        // after the last restrained DOF of a node with a local coordinate system (the table is sorted by dof
        // manager): the reactions of its vector DOF groups in global components
        Node *node = dynamic_cast< Node * >( dman );
        if ( node && node->hasLocalCS() && ( i == dofManMap.giveSize() || dofManMap.at(i + 1) != number ) ) {
            for ( DofIDItem first : { D_u, R_u } ) {
                FloatArrayF< 3 > global;
                if ( this->giveGlobalReaction(global, number, first, reactions, dofManMap, dofidMap, eqnMap, di) ) {
                    // no "iDof" in the line, so that parsers of the reaction lines skip it
                    fprintf(out, "\tNode %8d global reaction dofs %d %d %d  % .4e % .4e % .4e\n", dman->giveLabel(),
                            ( int ) first, ( int ) first + 1, ( int ) first + 2, global [ 0 ], global [ 1 ], global [ 2 ]);
                }
            }
        }
    }
}


bool
StructuralEngngModel :: giveGlobalReaction(FloatArrayF< 3 > &answer, int dofMan, DofIDItem first, const FloatArray &reactions,
                                           const IntArray &restrDofMans, const IntArray &restrDofs, const IntArray &eqn, int di)
{
    // the entries of the dof manager are consecutive (the table is sorted by dof manager)
    auto range = std :: equal_range( restrDofMans.begin(), restrDofMans.end(), dofMan );
    FloatArrayF< 3 > local;
    bool found = false;
    for ( auto it = range.first; it != range.second; ++it ) {
        int index = ( int ) ( it - restrDofMans.begin() ) + 1;
        int component = restrDofs.at(index) - ( int ) first;
        if ( component >= 0 && component < 3 ) {
            local [ component ] = reactions.at( eqn.at(index) );
            found = true;
        }
    }
    Node *node = dynamic_cast< Node * >( this->giveDomain(di)->giveDofManager(dofMan) );
    answer = node ? node->giveGlobalVector(local) : local;
    return found;
}


void
StructuralEngngModel :: reportReactionForces(OutputWriter &writer, TimeStep *tStep, int di, int nodeSet)
{
    FloatArray reactions;
    IntArray dofManMap, dofidMap, eqnMap;
    Domain *domain = this->giveDomain(di);

    // the table is sorted by dof manager number (and dof id), so the dofs of a dof manager are consecutive
    this->buildReactionTable(dofManMap, dofidMap, eqnMap, tStep, di);
    this->computeReaction(reactions, tStep, di);
    const IntArray *nodes = nodeSet ? & domain->giveSet(nodeSet)->giveNodeList() : nullptr;

    // closes the record of a dof manager, with the reactions of its vector DOF groups in global components
    // if it is a node with a local coordinate system
    auto endRecord = [&] (int number) {
        writer.endList();
        Node *node = dynamic_cast< Node * >( domain->giveDofManager(number) );
        if ( node && node->hasLocalCS() ) {
            bool open = false;
            for ( DofIDItem first : { D_u, R_u } ) {
                FloatArrayF< 3 > global;
                if ( !this->giveGlobalReaction(global, number, first, reactions, dofManMap, dofidMap, eqnMap, di) ) {
                    continue;
                }
                if ( !open ) {
                    writer.beginList("global");
                    open = true;
                }
                writer.beginGroup();
                writer.field( "dofs", IntArray { ( int ) first, ( int ) first + 1, ( int ) first + 2 } );
                writer.field( "value", FloatArray(global) );
                writer.endGroup();
            }
            if ( open ) {
                writer.endList();
            }
        }
        writer.endRecord();
    };

    writer.beginSection("reactions");
    int current = 0; // dof manager with open record (0 = none)
    for ( int i = 1; i <= dofManMap.giveSize(); i++ ) {
        int number = dofManMap.at(i);
        if ( nodes && !nodes->contains(number) ) {
            continue;
        }
        DofManager *dman = domain->giveDofManager(number);
        if ( number != current ) {
            if ( current ) {
                endRecord(current);
            }
            writer.beginRecord( number, dman->giveLabel(), dman->giveClassName() );
            writer.beginList("dofs");
            current = number;
        }
        Dof *dof = dman->giveDofWithID( dofidMap.at(i) );
        writer.beginGroup();
        writer.field( "id", dofidMap.at(i) );
        writer.field( "name", __DofIDItemToString( dof->giveDofID() ) );
        writer.field( "value", reactions.at( eqnMap.at(i) ) );
        writer.field( "bc", dof->giveBcId() );
        writer.endGroup();
    }
    if ( current ) {
        endRecord(current);
    }
    writer.endSection();
}


void
StructuralEngngModel :: reportDomainOutputAt(OutputWriter &writer, Domain *domain, TimeStep *tStep, const OutputFilter &filter)
{
    if ( filter.reactions ) {
        this->reportReactionForces( writer, tStep, domain->giveNumber(), filter.giveNodeSet( domain->giveNumber() ) );
    }
}


void StructuralEngngModel :: terminate(TimeStep *tStep){
    EngngModel :: terminate(tStep);
}


bool
StructuralEngngModel :: computeReaction(FloatArray &answer, TimeStep *tStep, int di)
{
    FloatArray contribution;

    answer.resize( this->giveNumberOfDomainEquations( di, EModelDefaultPrescribedEquationNumbering() ) );
    answer.zero();

    // Add internal forces
    this->assembleVector( answer, tStep, LastEquilibratedInternalForceAssembler(), VM_Total,
                         EModelDefaultPrescribedEquationNumbering(), this->giveDomain(di) );
    // Subtract external loading
    ///@todo All engineering models should be using this (for consistency)
    //this->assembleVector( answer, tStep, ExternalForceAssembler(), VM_Total,
    //                    EModelDefaultPrescribedEquationNumbering(), this->giveDomain(di) );
    ///@todo This method is overloaded in some functions, it needs to be generalized.
    this->computeExternalLoadReactionContribution(contribution, tStep, di);
    answer.subtract(contribution);
    this->updateSharedDofManagers(answer, EModelDefaultPrescribedEquationNumbering(), ReactionExchangeTag);
    // the reactions of the remote dof managers (element cut) are those of their originals
    if ( !this->updateRemoteDofManagers(answer, EModelDefaultPrescribedEquationNumbering(), RemoteDofManExchangeTag) ) {
        OOFEM_ERROR("exchange of the reactions of the remote dof managers failed");
    }
    return true;
}


void
StructuralEngngModel :: computeExternalLoadReactionContribution(FloatArray &reactions, TimeStep *tStep, int di)
{
    reactions.resize( this->giveNumberOfDomainEquations( di, EModelDefaultPrescribedEquationNumbering() ) );
    reactions.zero();
    this->assembleVector( reactions, tStep, ExternalForceAssembler(), VM_Total,
                         EModelDefaultPrescribedEquationNumbering(), this->giveDomain(di) );
}


void
StructuralEngngModel :: updateInternalRHS(FloatArray &answer, TimeStep *tStep, Domain *d, FloatArray *eNorm)
{
#ifdef VERBOSE
    OOFEM_LOG_DEBUG("Updating internal forces\n");
#endif
    // Update solution state counter
    tStep->incrementStateCounter();

    answer.resize( this->giveNumberOfDomainEquations( d->giveNumber(), EModelDefaultEquationNumbering() ) );
    answer.zero();
    this->assembleVector(answer, tStep, InternalForceAssembler(), VM_Total, EModelDefaultEquationNumbering(), d, eNorm);

    // Redistributes answer so that every process have the full values on all shared equations
    this->updateSharedDofManagers(answer, EModelDefaultEquationNumbering(), InternalForcesExchangeTag);

    // Remember last internal vars update time stamp.
    internalVarUpdateStamp = tStep->giveSolutionStateCounter();
}


void
StructuralEngngModel :: updateYourself(TimeStep *tStep)
{
    this->updateInternalState(tStep);
    EngngModel :: updateYourself(tStep);
}


int
StructuralEngngModel :: checkConsistency()
{
    Domain *domain = this->giveDomain(1);
    // check for proper element type
    for ( auto &elem : domain->giveElements() ) {
        StructuralElement *sePtr = dynamic_cast< StructuralElement * >( elem.get() );
        StructuralInterfaceElement *siePtr = dynamic_cast< StructuralInterfaceElement * >( elem.get() );
        StructuralElementEvaluator *see = dynamic_cast< StructuralElementEvaluator * >( elem.get() );
        StructuralContactElement *sce = dynamic_cast< StructuralContactElement * >( elem.get() );
        if ( sePtr == NULL && see == NULL && siePtr == NULL  && sce == NULL ) {
            OOFEM_WARNING("Element %d has no structural support", elem->giveLabel());
            return 0;
        }
    }

    EngngModel :: checkConsistency();

    return 1;
}


void
StructuralEngngModel :: printOutputAt(FILE *file, TimeStep *tStep)
{
    if ( !this->giveDomain(1)->giveOutputManager()->testTimeStepOutput(tStep) ) {
        return; // Do not print even Solution step header
    }

    EngngModel :: printOutputAt(file, tStep);
    this->printReactionForces(tStep, 1, file);
}


void
StructuralEngngModel :: updateElementStatesOf(Domain *d, TimeStep *tStep)
{
    for ( auto &dman : d->giveDofManagers() ) {
        dman->updateYourself(tStep);
    }
    for ( auto &elem : d->giveElements() ) {
        if ( elem->giveParallelMode() == Element_remote ) {
            continue; // evaluated by its own partition
        }
        elem->updateInternalState(tStep);
        elem->updateYourself(tStep);
    }
}


void
StructuralEngngModel :: warnOfModeStateLoads(EngngModel *emodel, Domain *d, bool &warned)
{
    if ( warned ) {
        return;
    }
    bool loads = emodel->giveContext()->giveFieldManager()->isFieldRegistered(FT_Temperature);
    for ( auto &bc : d->giveBcs() ) {
        loads = loads || bc->giveBCValType() == TemperatureBVT || bc->giveBCValType() == EigenstrainBVT;
    }
    if ( loads ) {
        // a log warning: not promoted to an error by -Werror (the modes themselves are not affected)
        OOFEM_LOG_WARNING("%s: the stresses of the modes are evaluated by the materials, which subtract the temperature "
                          "and eigenstrain loads (at the time given by the number of the mode) from the strains of the mode "
                          "shapes\n", emodel->giveClassName() );
        warned = true;
    }
}


void
StructuralEngngModel :: updateInternalState(TimeStep *tStep)
{
    // errors of the threads in the loops below, raised after each loop (see ParallelErrorGuard)
    ParallelErrorGuard errors;
    for ( auto &domain: domainList ) {
        if ( requiresUnknownsDictionaryUpdate() ) {
#ifdef _OPENMP
#pragma omp parallel for 
#endif
            for ( auto &dman : domain->giveDofManagers() ) {
                if ( errors.failed() ) {
                    continue;
                }
                try {
                    this->updateDofUnknownsDictionary(dman.get(), tStep);
                } catch ( ... ) {
                    errors.capture();
                }
            }
            errors.rethrow();
        }
        
#ifdef _OPENMP
#pragma omp parallel for 
#endif
        for ( auto &bc : domain->giveBcs() ) {
            if ( errors.failed() ) {
                continue;
            }
            try {
                ActiveBoundaryCondition *abc;

                if ( ( abc = dynamic_cast< ActiveBoundaryCondition * >(bc.get()) ) ) {
                    int ndman = abc->giveNumberOfInternalDofManagers();
                    for ( int j = 1; j <= ndman; j++ ) {
                        this->updateDofUnknownsDictionary(abc->giveInternalDofManager(j), tStep);
                    }
                }
            } catch ( ... ) {
                errors.capture();
            }
        }
        errors.rethrow();

        if ( internalVarUpdateStamp != tStep->giveSolutionStateCounter() ) {
            // batched elements (see BatchManager) are evaluated by their batches
            BatchManager *bm = domain->giveBatchManager();
            const bool batches = bm && bm->isActive(tStep);
            if ( batches ) {
                bm->updateInternalState(tStep);
            }
#ifdef _OPENMP
#pragma omp parallel for 
#endif
            for ( auto &elem : domain->giveElements() ) {
                if ( errors.failed() ) {
                    continue;
                }
                try {
                    if ( batches && bm->isBatched( elem->giveNumber() ) ) {
                        continue;
                    }
                    elem->updateInternalState(tStep);
                } catch ( ... ) {
                    errors.capture();
                }
            }
            errors.rethrow();
            internalVarUpdateStamp = tStep->giveSolutionStateCounter();
        }
    }
}



#ifdef __OOFEG
void
StructuralEngngModel :: showSparseMtrxStructure(int type, oofegGraphicContext &gc, TimeStep *tStep)
{
    Domain *domain = this->giveDomain(1);

    if ( type != 1 ) {
        return;
    }

    for ( auto &elem : domain->giveElements() ) {
        elem->showSparseMtrxStructure(TangentStiffnessMatrix, gc, tStep);
    }
}
#endif
} // end namespace oofem
