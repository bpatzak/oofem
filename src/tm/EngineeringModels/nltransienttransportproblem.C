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

#include "tm/EngineeringModels/nltransienttransportproblem.h"
#include "timestep.h"
#include "element.h"
#include "dofmanager.h"
#include "dof.h"
#include "verbose.h"
#include "tm/Elements/transportelement.h"
#include "classfactory.h"
#include "mathfem.h"
#include "assemblercallback.h"
#include "batch/batchmanager.h"
#include "domain.h"
#include "unknownnumberingscheme.h"

#include <typeinfo>

namespace oofem {
REGISTER_EngngModel(NLTransientTransportProblem);

NLTransientTransportProblem :: NLTransientTransportProblem(int i, EngngModel *_master = nullptr) : NonStationaryTransportProblem(i, _master)
{
}

void
NLTransientTransportProblem :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
     NonStationaryTransportProblem :: initializeFrom(ir);

    int val = 30;
    IR_GIVE_OPTIONAL_FIELD(ir, val, _IFT_NLTransientTransportProblem_nsmax);
    nsmax = val;

    IR_GIVE_FIELD(ir, rtol, _IFT_NLTransientTransportProblem_rtol);

    NR_Mode = nrsolverModifiedNRM;
    MANRMSteps = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, MANRMSteps, _IFT_NLTransientTransportProblem_manrmsteps);
    if ( MANRMSteps > 0 ) {
        NR_Mode = nrsolverAccelNRM;
    } else {
        NR_Mode = nrsolverModifiedNRM;
    }
}

TimeStep *
NLTransientTransportProblem :: giveNextStep()
{
    double intrinsicTime;
    NonStationaryTransportProblem :: giveNextStep();
    intrinsicTime = previousStep->giveTargetTime() + this->alpha*(currentStep->giveTargetTime()-previousStep->giveTargetTime());
    currentStep->setIntrinsicTime(intrinsicTime);
    return currentStep.get();
}


void NLTransientTransportProblem :: solveYourselfAt(TimeStep *tStep)
{
    // creates system of governing eq's and solves them at given time step
    // first assemble problem at current time step

    // Right hand side
    FloatArray rhs;
    double solutionErr, incrementErr;
    int neq =  this->giveNumberOfDomainEquations( 1, EModelDefaultEquationNumbering() );

#ifdef VERBOSE
    OOFEM_LOG_RELEVANT( "Solving [step number %8d, time %15e]\n", tStep->giveNumber(), tStep->giveTargetTime() );
#endif
    //Delete lhs matrix and create a new one. This is necessary due to growing/decreasing number of equations.
    //Also in the first step after a restart from a context file.
    if ( tStep->isTheFirstStep() || this->changingProblemSize || !conductivityMatrix ) {

        conductivityMatrix = classFactory.createSparseMtrx(sparseMtrxType);
        if ( !conductivityMatrix ) {
            OOFEM_ERROR("sparse matrix creation failed");
        }

        conductivityMatrix->buildInternalStructure( this, 1, EModelDefaultEquationNumbering() );
        this->tangentConstant = transportTangentIsIndependentOfState( this->giveDomain(1) );
        this->hasTangent = false;
#ifdef VERBOSE
        OOFEM_LOG_INFO("Assembling conductivity and capacity matrices\n");
#endif
    }

    //create previous solution from IC or from previous tStep
    if ( tStep->isTheFirstStep() ) {
        if ( !stepWhenIcApply ) {
            stepWhenIcApply = std::make_unique<TimeStep>( *tStep->givePreviousStep() );
        }
        this->applyIC(stepWhenIcApply.get()); //insert solution to hash=1(previous), if changes in equation numbering
    }

    double dTTau = tStep->giveTimeIncrement();
    double Tau = tStep->giveTargetTime() - ( 1. - alpha ) * tStep->giveTimeIncrement();
    //Time step in which material laws are taken into account
    TimeStep TauStep(tStep->giveNumber(), this, tStep->giveMetaStepNumber(), Tau, dTTau, tStep->giveSolutionStateCounter() + 1);

    //Predictor
    FloatArray *solutionVector;
    UnknownsField->advanceSolution(tStep);
    solutionVector = UnknownsField->giveSolutionVector(tStep);

    //Initialize and give solutionVector from previous solution
    if ( changingProblemSize ) {
        if ( !tStep->isTheFirstStep() ) {
            //copy recent solution to previous position, copy from hash=0 to hash=1(previous)
            copyUnknownsInDictionary( VM_Total, tStep, tStep->givePreviousStep() );
        }

        UnknownsField->initialize( VM_Total, tStep->givePreviousStep(), *solutionVector, EModelDefaultEquationNumbering() );
    } else {
        //copy previous solution vector to actual
        *solutionVector = *UnknownsField->giveSolutionVector( tStep->givePreviousStep() );
    }

    this->updateInternalState(& TauStep); //insert to hash=0(current), if changes in equation numbering

    FloatArray solutionVectorIncrement(neq);
    int nite = 0;

    OOFEM_LOG_INFO("Time            Iter       ResidNorm       IncrNorm\n__________________________________________________________\n");


    do {
        nite++;

        // Corrector
#ifdef VERBOSE
        // printf("\nAssembling conductivity and capacity matrices");
#endif

        // a constant matrix (see transportTangentIsIndependentOfState) assembled for the same time increment is kept,
        // with its factorization
        const bool keptTangent = this->tangentConstant && this->hasTangent && dTTau == this->tangentDeltaT;
        if ( !keptTangent && ( ( nite == 1 ) || ( NR_Mode == nrsolverFullNRM ) || ( ( NR_Mode == nrsolverAccelNRM ) && ( nite % MANRMSteps == 0 ) ) ) ) {
            this->hasTangent = true;
            this->tangentDeltaT = dTTau;
            conductivityMatrix->zero();
            //Assembling left hand side - start with conductivity matrix
            this->assemble( *conductivityMatrix, & TauStep, IntSourceLHSAssembler(),
                           EModelDefaultEquationNumbering(), this->giveDomain(1) );
            conductivityMatrix->times(alpha);
            //Add capacity matrix
            this->assemble( *conductivityMatrix, & TauStep, MidpointLhsAssembler(lumpedCapacityStab, alpha),
                           EModelDefaultEquationNumbering(), this->giveDomain(1) );
        }

        rhs.resize(neq);
        rhs.zero();
        //edge or surface loads of the element records, internal source vector on elements, nodal loads (in the node
        //records and given by sets)
        this->assembleVector( rhs, tStep, TransportExternalForceAssembler(), VM_Total,
                              EModelDefaultEquationNumbering(), this->giveDomain(1) );

        // subtract the rhs part depending on previous solution
        assembleAlgorithmicPartOfRhs(rhs, EModelDefaultEquationNumbering(), tStep);
        // set-up numerical model
        this->giveNumericalMethod( this->giveCurrentMetaStep() );

        // call numerical model to solve arised problem
#ifdef VERBOSE
        //OOFEM_LOG_INFO("Solving ...\n");
#endif

        // compute norm of residuals from balance equations
        solutionErr = rhs.computeNorm();

        linSolver->solve(*conductivityMatrix, rhs, solutionVectorIncrement);
        solutionVector->add(solutionVectorIncrement);
        this->updateInternalState(tStep); //insert to hash=0(current), if changes in equation numbering
        // compute error in the solutionvector increment
        incrementErr = solutionVectorIncrement.computeNorm();

        // update solution state counter
        TauStep.incrementStateCounter();
        tStep->incrementStateCounter();

        OOFEM_LOG_INFO("%-15e %-10d %-15e %-15e\n", tStep->giveTargetTime(), nite, solutionErr, incrementErr);

        currentIterations = nite;

        if ( nite >= nsmax ) {
            OOFEM_ERROR("convergence not reached after %d iterations", nsmax);
        }
    } while ( ( fabs(solutionErr) > rtol ) || ( fabs(incrementErr) > rtol ) );
}


double NLTransientTransportProblem :: giveUnknownComponent(ValueModeType mode, TimeStep *tStep, Domain *d, Dof *dof)
// returns unknown quantity like displacement, velocity of equation
// This function translates this request to numerical method language
{
    if ( this->requiresUnknownsDictionaryUpdate() ) {
        if ( mode == VM_Incremental ) { //get difference between current and previous time variable
            return dof->giveUnknowns()->at(0) - dof->giveUnknowns()->at(1);
        } else if ( mode == VM_TotalIntrinsic ) { // intrinsic value only for current step
            return this->alpha * dof->giveUnknowns()->at(0) + (1.-this->alpha) * dof->giveUnknowns()->at(1);
        }
        int hash = this->giveUnknownDictHashIndx(mode, tStep);
        if ( dof->giveUnknowns()->includes(hash) ) {
            return dof->giveUnknowns()->at(hash);
        } else {
            OOFEM_ERROR("Dof unknowns dictionary does not contain unknown of value mode (%s)", __ValueModeTypeToString(mode) );
        }
    }

    double t = tStep->giveTargetTime();
    TimeStep *pStep = this->givePreviousStep(), *cStep = this->giveCurrentStep();

    if ( dof->__giveEquationNumber() == 0 ) {
        OOFEM_ERROR("invalid equation number on DoF %d", dof->giveDofID() );
    }

    if ( ( t >= pStep->giveTargetTime() ) && ( t <= cStep->giveTargetTime() ) ) {
        ///@todo Shouldn't it be enough to just run this?
        //UnknownsField->giveUnknownValue(dof, mode, cStep);
        double rtdt = UnknownsField->giveUnknownValue(dof, VM_Total, cStep);
        double rt   = UnknownsField->giveUnknownValue(dof, VM_Total, pStep);
        double psi = ( t - pStep->giveTargetTime() ) / cStep->giveTimeIncrement();
        if ( mode == VM_Velocity ) {
            return ( rtdt - rt ) / cStep->giveTimeIncrement();
        } else if ( mode == VM_TotalIntrinsic ) {
            // only supported for current step
            return this->alpha * rtdt + ( 1. - this->alpha ) * rt; 
        } else if ( mode == VM_Total ) {
            return psi * rtdt + ( 1. - psi ) * rt;
        } else if ( mode == VM_Incremental ) {
            if ( pStep->isIcApply() ) {
                return 0;
            } else {
                return ( rtdt - rt );
            }
        } else {
            OOFEM_ERROR("Unknown mode %s is undefined for this problem", __ValueModeTypeToString(mode) );
        }
    } else {
        OOFEM_ERROR("time value %f not within bounds %f and %f", t, pStep->giveTargetTime(), cStep->giveTargetTime() );
    }

    return 0.; // to make compiler happy;
}


void
NLTransientTransportProblem :: applyIC(TimeStep *_stepWhenIcApply)
{
    Domain *domain = this->giveDomain(1);

    NonStationaryTransportProblem :: applyIC(_stepWhenIcApply);

    // update element state according to given ic
    for ( auto &elem : domain->giveElements() ) {
        TransportElement *element = static_cast< TransportElement * >( elem.get() );
        element->updateInternalState(_stepWhenIcApply);
        element->updateYourself(_stepWhenIcApply);
    }
}

void
NLTransientTransportProblem :: createPreviousSolutionInDofUnknownsDictionary(TimeStep *tStep)
{
    //Copy the last known temperature to be a previous solution
    for ( auto &domain: domainList ) {
        if ( requiresUnknownsDictionaryUpdate() ) {
            for ( auto &node : domain->giveDofManagers() ) {
                for ( Dof *dof: *node ) {
                    double val = dof->giveUnknown(VM_Total, tStep); //get number on hash=0(current)
                    dof->updateUnknownsDictionary(tStep->givePreviousStep(), VM_Total, val);
                }
            }
        }
    }
}


void
NLTransientTransportProblem :: updateYourself(TimeStep *tStep)
{
    //this->updateInternalState(tStep);
    //Set intrinsic time for a staggered problem here. This is important for materials such as hydratingconcretemat, who keep history of intrinsic times.
    double intrinsicTime = tStep->giveIntrinsicTime();
    double Tau = tStep->giveTargetTime() - ( 1. - alpha ) * tStep->giveTimeIncrement();
    tStep->setIntrinsicTime(Tau);
    NonStationaryTransportProblem :: updateYourself(tStep);
    //return back to original intrinsic time
    tStep->setIntrinsicTime(intrinsicTime);
}

int
NLTransientTransportProblem :: giveUnknownDictHashIndx(ValueModeType mode, TimeStep *tStep)
{
    if ( mode == VM_Total ) { //Nodal temperature
        if ( tStep->giveNumber() == this->giveCurrentStep()->giveNumber() ) { //current time
            return 0;
        } else if ( tStep->giveNumber() == this->giveCurrentStep()->giveNumber() - 1 ) { //previous time
            return 1;
        } else {
            OOFEM_ERROR("No history available at TimeStep %d = %f, called from TimeStep %d = %f", tStep->giveNumber(), tStep->giveTargetTime(), this->giveCurrentStep()->giveNumber(), this->giveCurrentStep()->giveTargetTime() );
        }
    } else {
        OOFEM_ERROR("ValueModeType %s undefined", __ValueModeTypeToString(mode));
    }
}

void
NLTransientTransportProblem :: updateDofUnknownsDictionary(DofManager *inode, TimeStep *tStep)
{
    // update DoF unknowns dictionary. Store the last and previous temperature only, see giveUnknownDictHashIndx
    for ( Dof *dof: *inode ) {
        int eqNum = dof->__giveEquationNumber();
        double val;
        if ( dof->hasBc(tStep) ) { // boundary condition
            val = dof->giveBcValue(VM_Total, tStep);
        } else {
            FloatArray *vect = this->UnknownsField->giveSolutionVector(tStep);
            val = vect->at(eqNum);
        }

        //update temperature, which is present in every node
        dof->updateUnknownsDictionary(tStep, VM_Total, val);
    }
}


void
NLTransientTransportProblem :: updateInternalState(TimeStep *tStep)
{
    for ( auto &domain: domainList ) {
        if ( requiresUnknownsDictionaryUpdate() ) {
            for ( auto &dman : domain->giveDofManagers() ) {
                //update dictionary entry or add a new pair if the position is missing
                this->updateDofUnknownsDictionary(dman.get(), tStep);
            }
        }

        // the values at the intermediate time the batches read (VM_TotalIntrinsic)
        this->prepareFreeUnknowns(VM_TotalIntrinsic, tStep, BO_FieldState);
        this->updateElementStates(domain.get(), tStep);
        this->releaseFreeUnknowns();
    }
}

void
NLTransientTransportProblem :: assembleAlgorithmicPartOfRhs(FloatArray &answer,
                                                            const UnknownNumberingScheme &ns, TimeStep *tStep)
{
    //
    // Computes right hand side on all nodes
    //
    double t = tStep->giveTargetTime();
    TimeStep *pStep = this->givePreviousStep(); //r_t
    TimeStep *cStep = this->giveCurrentStep(); //r_{t+\Delta t}. Note that *tStep is a Tau step between r_t and r_{t+\Delta t}
    if ( !( ( t >= pStep->giveTargetTime() ) && ( t <= cStep->giveTargetTime() ) ) ) {
        OOFEM_ERROR("unsupported time value");
    }

    // the elements in parallel, the batched ones through their batches (see NLTransientRhsAssembler), which read
    // r_c and r_p (prepared when the time of the current step is not exactly reproduced, see giveFreeUnknownVector)
    this->prepareFreeUnknowns(VM_Total, cStep, BO_MatrixProduct);
    this->prepareFreeUnknowns(VM_Total, pStep, BO_MatrixProduct);
    NLTransientRhsAssembler va(this->lumpedCapacityStab != 0, this->alpha, pStep, cStep);
    this->assembleVectorFromElements(answer, tStep, va, VM_Total, ns, this->giveDomain(1) );
    this->releaseFreeUnknowns();
    // the boundary loads given by sets (see TransportLoadProductAssembler)
    this->assembleVectorFromBC(answer, tStep, va, VM_Total, ns, this->giveDomain(1) );
}


const FloatArray *
NLTransientTransportProblem :: giveFreeUnknownVector(ValueModeType mode, TimeStep *tStep, Domain *d)
{
    // the cases of giveUnknownComponent without the dictionary of the dofs
    TimeStep *pStep = this->givePreviousStep(), *cStep = this->giveCurrentStep();
    if ( !pStep || !cStep ) {
        return nullptr;
    }
    const double t = tStep->giveTargetTime();
    if ( !( t >= pStep->giveTargetTime() && t <= cStep->giveTargetTime() ) ) {
        return nullptr;
    }
    FloatArray *rc = this->giveStoredSolutionVector(cStep, d), *rp = this->giveStoredSolutionVector(pStep, d);
    if ( !rc || !rp ) {
        return nullptr;
    }
    for ( int k = 0; k < this->nprepared; k++ ) {
        const PreparedUnknowns &p = this->prepared [ k ];
        if ( p.mode == mode && p.step == tStep && p.time == t ) {
            return & p.values;
        }
    }
    if ( mode == VM_Total ) {
        // psi rtdt + (1 - psi) rt: exactly rtdt for psi 1 and rt for psi 0 (other times: prepareFreeUnknowns)
        const double psi = ( t - pStep->giveTargetTime() ) / cStep->giveTimeIncrement();
        return psi == 1. ? rc : psi == 0. ? rp : nullptr;
    }
    return nullptr;
}


void
NLTransientTransportProblem :: prepareFreeUnknowns(ValueModeType mode, TimeStep *tStep, BatchOperation op)
{
    Domain *d = this->giveDomain(1);
    BatchManager *bm = d->giveBatchManager();
    if ( !bm || !bm->supports(op) || this->nprepared == 3 ) {
        return;
    }
    TimeStep *pStep = this->givePreviousStep(), *cStep = this->giveCurrentStep();
    if ( !pStep || !cStep ) {
        return;
    }
    const double t = tStep->giveTargetTime();
    if ( !( t >= pStep->giveTargetTime() && t <= cStep->giveTargetTime() ) ) {
        return;
    }
    const FloatArray *rc = this->giveStoredSolutionVector(cStep, d), *rp = this->giveStoredSolutionVector(pStep, d);
    if ( !rc || !rp ) {
        return;
    }
    // the expressions of giveUnknownComponent
    double a, b;
    if ( mode == VM_Total ) {
        const double psi = ( t - pStep->giveTargetTime() ) / cStep->giveTimeIncrement();
        if ( psi == 1. || psi == 0. ) {
            return; // the stored vectors (see giveFreeUnknownVector)
        }
        a = psi;
        b = 1. - psi;
    } else if ( mode == VM_TotalIntrinsic ) {
        a = this->alpha;
        b = 1. - this->alpha;
    } else {
        return;
    }
    PreparedUnknowns &p = this->prepared [ this->nprepared++ ];
    p.mode = mode;
    p.step = tStep;
    p.time = t;
    const int n = rc->giveSize();
    p.values.resize(n);
    for ( int i = 0; i < n; i++ ) {
        p.values [ i ] = a * ( * rc ) [ i ] + b * ( * rp ) [ i ];
    }
}


void
NLTransientRhsAssembler :: vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType /*mode*/) const
{
    // per thread scratch (the elements are evaluated by several threads)
    thread_local FloatMatrix charMtrxCond, charMtrxCap;
    thread_local FloatArray r, drdt, help, rp, rc;

    element.giveCharacteristicMatrix(charMtrxCond, TangentStiffnessMatrix, tStep);
    element.giveCharacteristicMatrix(charMtrxCap, CapacityMatrix, tStep);

    element.computeVectorOf(VM_Total, this->currentStep, rc);
    element.computeVectorOf(VM_Total, this->previousStep, rp);

    //approximate derivative with a difference
    drdt.beDifferenceOf(rc, rp);
    drdt.times( 1. / this->currentStep->giveTimeIncrement() );
    //approximate current solution from linear interpolation
    rp.times(1 - alpha);
    rc.times(alpha);
    r = rc;
    r.add(rp);
    // bp: r can be computed simply as element->computeVectorOf(VM_TotalIntrinsic, currentStep, r);

    if ( this->lumped ) {
        int size = charMtrxCap.giveNumberOfRows();
        for ( int j = 1; j <= size; j++ ) {
            double s = 0.0;
            for ( int k = 1; k <= size; k++ ) {
                s += charMtrxCap.at(j, k);
                charMtrxCap.at(j, k) = 0.0;
            }

            charMtrxCap.at(j, j) = s;
        }
    }

    help.beProductOf(charMtrxCap, drdt);

    vec.beProductOf(charMtrxCond, r);
    vec.add(help);
    vec.negated();
}


bool
NLTransientRhsAssembler :: giveLoadProductVector(FloatArray &x, double &c, Element &element, TimeStep * /*tStep*/, ValueModeType /*mode*/) const
{
    // r = alpha r_c + (1 - alpha) r_p, as in vectorFromElement
    FloatArray rp;
    element.computeVectorOf(VM_Total, this->currentStep, x);
    element.computeVectorOf(VM_Total, this->previousStep, rp);
    x.times(this->alpha);
    x.add(1. - this->alpha, rp);
    c = -1.;
    return true;
}


BatchOperation NLTransientRhsAssembler :: giveBatchOperation() const
{
    return typeid( * this ) == typeid( NLTransientRhsAssembler ) ? BO_MatrixProduct : BO_None;
}


BatchProductOperation NLTransientRhsAssembler :: giveBatchProduct(TimeStep * /*tStep*/) const
{
    // -(K r + C drdt), the vectors formed as in vectorFromElement: r = alpha r_c + (1 - alpha) r_p,
    // drdt = (r_c - r_p) (1 / dt)
    BatchProductOperation o;
    o.nterms = 2;
    o.rmode = TangentStiffness;
    o.lumped = this->lumped;
    o.sign = -1.;
    BatchProductTerm &tk = o.terms [ 0 ], &tc = o.terms [ 1 ];
    tk.k = 1.;
    tk.x.mode1 = VM_Total;
    tk.x.step1 = this->currentStep;
    tk.x.a1 = this->alpha;
    tk.x.mode2 = VM_Total;
    tk.x.step2 = this->previousStep;
    tk.x.a2 = 1 - this->alpha;
    tc.m = 1.;
    tc.x.mode1 = VM_Total;
    tc.x.step1 = this->currentStep;
    tc.x.a1 = 1.;
    tc.x.mode2 = VM_Total;
    tc.x.step2 = this->previousStep;
    tc.x.a2 = -1.;
    tc.x.b = 1. / this->currentStep->giveTimeIncrement();
    return o;
}
} // end namespace oofem
