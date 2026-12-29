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

#include "tm/EngineeringModels/nonstationarytransportproblem.h"
#include "tm/EngineeringModels/stationarytransportproblem.h"
#include "nummet.h"
#include "timestep.h"
#include "element.h"
#include "dofmanager.h"
#include "nodalload.h"
#include "dof.h"
#include "maskedprimaryfield.h"
#include "verbose.h"
#include "tm/Elements/transportelement.h"
#include "classfactory.h"
#include "datastream.h"
#include "contextioerr.h"
#include "function.h"
#include "sparsenonlinsystemnm.h"
#include "unknownnumberingscheme.h"
#include "domain.h"
#include "batch/batchmanager.h"
#include "bodyload.h"
#include "boundaryload.h"
#include "feinterpol.h"

#include <typeinfo>

#ifdef __CEMHYD_MODULE
 #include "tm/Materials/cemhyd/cemhydmat.h"
#endif

namespace oofem {
REGISTER_EngngModel(NonStationaryTransportProblem);

namespace {
// The rows of the dofs of the nodes bNodes (element numbers) of an element vector, node by node (the element dofs are
// ordered node by node, with the same number of unknowns at each node, see TransportElement::assembleLocalContribution),
// as EngngModel::assembleVectorFromBC locates the vector of a boundary load (locationFromElementNodes).
void restrictToNodes(FloatArray &answer, const FloatArray &full, const IntArray &bNodes, int nnodes)
{
    const int nu = full.giveSize() / nnodes;
    answer.resize(bNodes.giveSize() * nu);
    for ( int k = 0; k < bNodes.giveSize(); k++ ) {
        for ( int j = 0; j < nu; j++ ) {
            answer [ k * nu + j ] = full [ ( bNodes [ k ] - 1 ) * nu + j ];
        }
    }
}


// The rows and columns of the dofs of the nodes bNodes of an element matrix (see above)
void restrictToNodes(FloatMatrix &answer, const FloatMatrix &full, const IntArray &bNodes, int nnodes)
{
    const int nu = full.giveNumberOfRows() / nnodes;
    const int n = bNodes.giveSize() * nu;
    answer.resize(n, n);
    for ( int k = 0; k < bNodes.giveSize(); k++ ) {
        for ( int j = 0; j < nu; j++ ) {
            for ( int l = 0; l < bNodes.giveSize(); l++ ) {
                for ( int m = 0; m < nu; m++ ) {
                    answer(k * nu + j, l * nu + m) = full( ( bNodes [ k ] - 1 ) * nu + j, ( bNodes [ l ] - 1 ) * nu + m );
                }
            }
        }
    }
}


// The vector of a boundary load given by a set on the nodes bNodes; empty for a load of the element record
void setLoadVector(FloatArray &vec, Element &element, BoundaryLoad *load, int boundary, const IntArray &bNodes,
                   TimeStep *tStep, ValueModeType mode)
{
    vec.clear();
    auto &telem = static_cast< TransportElement & >( element );
    if ( telem.hasBCInRecord(load, boundary) ) {
        return;
    }
    FloatArray full;
    telem.computeBCVectorOfLoad(full, load, boundary, tStep, mode);
    if ( full.isNotEmpty() ) {
        restrictToNodes(vec, full, bNodes, element.giveNumberOfDofManagers() );
    }
}


// The convection matrix of a boundary load given by a set on the nodes bNodes; empty for a load of the element record
// or a load without one
void setLoadMatrix(FloatMatrix &mat, Element &element, BoundaryLoad *load, int boundary, const IntArray &bNodes,
                   TimeStep *tStep)
{
    mat.clear();
    auto &telem = static_cast< TransportElement & >( element );
    // the set loop of EngngModel::assemble does not ask for the activity of the element, the vector loops do
    // (EngngModel::assembleVectorFromBC): an element switched off gives no load, as with the loads of its record
    if ( telem.hasBCInRecord(load, boundary) || !element.isActivated(tStep) ||
         !element.giveDomain()->giveEngngModel()->isElementActivated(& element) ) {
        return;
    }
    FloatMatrix full;
    telem.computeBCMtrxOfLoad(full, load, boundary, tStep);
    if ( full.isNotEmpty() ) {
        restrictToNodes(mat, full, bNodes, element.giveNumberOfDofManagers() );
    }
}
} // end anonymous namespace

void TransportExternalForceAssembler :: vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const
{
    TransportElement *telem = static_cast< TransportElement* >(&element);
    telem->computeBCVectorAt(vec, tStep, mode);
    FloatArray tmp;
    telem->computeInternalSourceRhsVectorAt(tmp, tStep, mode);
    vec.add(tmp);
}

void TransportExternalForceAssembler :: vectorFromNodeLoad(FloatArray &vec, DofManager &dman, NodalLoad *load, TimeStep *tStep, ValueModeType mode) const
{
    // as ExternalForceAssembler
    vec.clear();
    if ( !load->reference ) {
        dman.computeLoadVector(vec, load, ExternalForcesVector, tStep, mode);
    }
}


void TransportExternalForceAssembler :: vectorFromLoad(FloatArray &vec, Element &element, BodyLoad *load, TimeStep *tStep, ValueModeType mode) const
{
    vec.clear();
    auto &telem = static_cast< TransportElement & >( element );
    if ( !telem.hasBCInRecord(load, 0) ) {
        telem.computeBCVectorOfLoad(vec, load, 0, tStep, mode);
    }
}


void TransportExternalForceAssembler :: vectorFromSurfaceLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int boundary, TimeStep *tStep, ValueModeType mode) const
{
    // the nodes of EngngModel::assembleVectorFromBC
    setLoadVector(vec, element, load, boundary, element.giveBoundarySurfaceNodes(boundary), tStep, mode);
}


void TransportExternalForceAssembler :: vectorFromEdgeLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int edge, TimeStep *tStep, ValueModeType mode) const
{
    setLoadVector(vec, element, load, edge, element.giveBoundaryEdgeNodes(edge), tStep, mode);
}


void TransportLoadProductAssembler :: computeLoadProduct(FloatArray &vec, Element &element, BoundaryLoad *load, int boundary,
                                                         const IntArray &bNodes, TimeStep *tStep, ValueModeType mode) const
{
    vec.clear();
    auto &telem = static_cast< TransportElement & >( element );
    if ( telem.hasBCInRecord(load, boundary) ) {
        return;
    }
    // the vector first: most elements have no prescribed values (MidpointDirichletRhsAssembler)
    FloatArray x;
    double c = 0.;
    if ( !this->giveLoadProductVector(x, c, element, tStep, mode) ) {
        return;
    }
    FloatMatrix h;
    telem.computeBCMtrxOfLoad(h, load, boundary, tStep);
    if ( !h.isNotEmpty() ) {
        return;
    }
    FloatArray full;
    full.beProductOf(h, x);
    full.times(c);
    restrictToNodes(vec, full, bNodes, element.giveNumberOfDofManagers() );
}


void TransportLoadProductAssembler :: vectorFromSurfaceLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int boundary, TimeStep *tStep, ValueModeType mode) const
{
    this->computeLoadProduct(vec, element, load, boundary, element.giveBoundarySurfaceNodes(boundary), tStep, mode);
}


void TransportLoadProductAssembler :: vectorFromEdgeLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int edge, TimeStep *tStep, ValueModeType mode) const
{
    this->computeLoadProduct(vec, element, load, edge, element.giveBoundaryEdgeNodes(edge), tStep, mode);
}


MidpointLhsAssembler :: MidpointLhsAssembler(bool lumped, double alpha) : 
    MatrixAssembler(), lumped(lumped), alpha(alpha)
{}


void MidpointLhsAssembler :: matrixFromElement(FloatMatrix &answer, Element &el, TimeStep *tStep) const
{
    FloatMatrix capacity;
    el.giveCharacteristicMatrix(answer, TangentStiffnessMatrix, tStep);
    el.giveCharacteristicMatrix(capacity, this->lumped ? LumpedMassMatrix : MassMatrix, tStep);
    answer.times(this->alpha);
    answer.add(1. / tStep->giveTimeIncrement(), capacity);
}


void MidpointLhsAssembler :: matrixFromSurfaceLoad(FloatMatrix &answer, Element &el, BoundaryLoad *load, int boundary, TimeStep *tStep) const
{
    // the nodes of EngngModel::assemble
    setLoadMatrix(answer, el, load, boundary, el.giveInterpolation()->boundaryGiveNodes( boundary, el.giveGeometryType() ), tStep);
    answer.times(this->alpha);
}


void MidpointLhsAssembler :: matrixFromEdgeLoad(FloatMatrix &answer, Element &el, BoundaryLoad *load, int edge, TimeStep *tStep) const
{
    setLoadMatrix(answer, el, load, edge, el.giveInterpolation()->boundaryEdgeGiveNodes( edge, el.giveGeometryType() ), tStep);
    answer.times(this->alpha);
}


BatchMatrixOperation MidpointLhsAssembler :: giveBatchOperation(TimeStep *tStep) const
{
    // the steps of matrixFromElement: K alpha + (1 / dt) C
    BatchMatrixOperation o;
    o.rmode = TangentStiffness;
    o.k = this->alpha;
    o.m = 1. / tStep->giveTimeIncrement();
    o.lumped = this->lumped != 0.;
    o.op = typeid( * this ) == typeid( MidpointLhsAssembler ) ? BO_EffectiveTangent : BO_None;
    return o;
}


void MidpointRhsAssembler :: vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType /*mode*/) const
{
    // per thread scratch (the elements are evaluated by several threads)
    thread_local FloatMatrix charMtrx, charMtrx2;
    thread_local FloatArray unknownVec;
    //(alpha-1)*K+C/dt
    element.giveCharacteristicMatrix(charMtrx, TangentStiffnessMatrix, tStep);
    element.giveCharacteristicMatrix(charMtrx2, this->lumped ? LumpedMassMatrix : MassMatrix, tStep);

    charMtrx.times(this->alpha - 1.0);
    charMtrx.add(1. / tStep->giveTimeIncrement(), charMtrx2);

    if ( charMtrx.isNotEmpty() ) {
        element.computeVectorOf(VM_Total, tStep, unknownVec);
        vec.beProductOf(charMtrx, unknownVec);
    } else {
        vec.clear();
    }
}


void MidpointDirichletRhsAssembler :: vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const
{
    // per thread scratch (the elements are evaluated by several threads)
    thread_local IntArray dofids;
    thread_local FloatArray rp;
    thread_local FloatMatrix s, capacity;

    element.giveElementDofIDMask(dofids);
    element.computeVectorOfPrescribed(dofids, mode, tStep, rp);
    if ( rp.containsOnlyZeroes() ) {
        vec.clear();
        return;
    }
    element.giveCharacteristicMatrix(s, TangentStiffnessMatrix, tStep);
    element.giveCharacteristicMatrix(capacity, this->lumped ? LumpedMassMatrix : MassMatrix, tStep);
    s.times(this->alpha);
    s.add(1. / tStep->giveTimeIncrement(), capacity);

    vec.beProductOf(s, rp);
    vec.negated();
}


bool MidpointRhsAssembler :: giveLoadProductVector(FloatArray &x, double &c, Element &element, TimeStep *tStep, ValueModeType /*mode*/) const
{
    // (alpha - 1) H u, as the tangent in vectorFromElement
    element.computeVectorOf(VM_Total, tStep, x);
    c = this->alpha - 1.0;
    return true;
}


bool MidpointDirichletRhsAssembler :: giveLoadProductVector(FloatArray &x, double &c, Element &element, TimeStep *tStep, ValueModeType mode) const
{
    // -alpha H r_p, as the tangent in vectorFromElement
    IntArray dofids;
    element.giveElementDofIDMask(dofids);
    element.computeVectorOfPrescribed(dofids, mode, tStep, x);
    c = -this->alpha;
    return !x.containsOnlyZeroes();
}


BatchOperation MidpointRhsAssembler :: giveBatchOperation() const
{
    return typeid( * this ) == typeid( MidpointRhsAssembler ) ? BO_MatrixProduct : BO_None;
}


BatchProductOperation MidpointRhsAssembler :: giveBatchProduct(TimeStep *tStep) const
{
    // ((alpha - 1) K + (1 / dt) C) u, the matrix formed as in vectorFromElement
    BatchProductOperation o;
    o.nterms = 1;
    o.rmode = TangentStiffness;
    o.lumped = this->lumped;
    o.terms [ 0 ].k = this->alpha - 1.0;
    o.terms [ 0 ].m = 1. / tStep->giveTimeIncrement();
    o.terms [ 0 ].x.mode1 = VM_Total;
    o.terms [ 0 ].x.step1 = tStep;
    return o;
}


BatchMatrixOperation IntSourceLHSAssembler :: giveBatchOperation(TimeStep * /*tStep*/) const
{
    BatchMatrixOperation o;
    o.rmode = IntSource;
    o.op = typeid( * this ) == typeid( IntSourceLHSAssembler ) ? BO_SourceTangent : BO_None;
    return o;
}


void IntSourceLHSAssembler :: matrixFromElement(FloatMatrix &answer, Element &el, TimeStep *tStep) const
{
    static_cast< TransportElement * >( &el )->computeIntSourceLHSMatrix(answer, tStep);
}


NonStationaryTransportProblem :: NonStationaryTransportProblem(int i, EngngModel *_master = nullptr) : StationaryTransportProblem(i, _master)
{
}


NumericalMethod *NonStationaryTransportProblem :: giveNumericalMethod(MetaStep *mStep)
// only one has reason for LinearStatic
//     - SolutionOfLinearEquations
{
    if ( !linSolver ) { 
        linSolver = classFactory.createSparseLinSolver(solverType, this->giveDomain(1), this);
        if ( !linSolver ) {
            OOFEM_ERROR("linear solver creation failed for lstype %d", solverType);
        }
    }
    return linSolver.get();
}

void
NonStationaryTransportProblem :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    EngngModel :: initializeFrom(ir);

    if ( ir->hasField(_IFT_NonStationaryTransportProblem_initt) ) {
        IR_GIVE_FIELD(ir, initT, _IFT_NonStationaryTransportProblem_initt);
    }

    if ( ir->hasField(_IFT_NonStationaryTransportProblem_deltat) ) {
        IR_GIVE_FIELD(ir, deltaT, _IFT_NonStationaryTransportProblem_deltat);
    } else if ( ir->hasField(_IFT_NonStationaryTransportProblem_deltatfunction) ) {
        IR_GIVE_FIELD(ir, dtFunction, _IFT_NonStationaryTransportProblem_deltatfunction);
    } else if ( ir->hasField(_IFT_NonStationaryTransportProblem_prescribedtimes) ) {
        IR_GIVE_FIELD(ir, discreteTimes, _IFT_NonStationaryTransportProblem_prescribedtimes);
    } else {
        throw ValueInputException(ir, "none", "Time step not defined");
    }

    IR_GIVE_FIELD(ir, alpha, _IFT_NonStationaryTransportProblem_alpha);
    /* The following done in updateAttributes
     * if (this->giveNumericalMethod (giveCurrentStep())) nMethod -> instanciateFrom (ir);
     */
    // read lumped capacity stabilization flag
    if ( ir->hasField(_IFT_NonStationaryTransportProblem_lumpedcapa) ) {
        lumpedCapacityStab = 1;
    }

    //secure equation renumbering, otherwise keep efficient algorithms
    if ( ir->hasField(_IFT_NonStationaryTransportProblem_changingproblemsize) ) {
        changingProblemSize = true;
        UnknownsField = std::make_unique<DofDistributedPrimaryField>(this, 1, FT_TransportProblemUnknowns, 1);
    } else {
        UnknownsField = std::make_unique<PrimaryField>(this, 1, FT_TransportProblemUnknowns, 1);
    }

    //read other input data from StationaryTransportProblem
    StationaryTransportProblem :: initializeFrom(ir);

    int val = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, val, _IFT_EngngModel_lstype);
    solverType = ( LinSystSolverType ) val;
}


double NonStationaryTransportProblem :: giveUnknownComponent(ValueModeType mode, TimeStep *tStep, Domain *d, Dof *dof)
// returns unknown quantity like displacement, velocity of equation eq
// This function translates this request to numerical method language
{
    if ( this->requiresUnknownsDictionaryUpdate() ) {
        if (mode == VM_TotalIntrinsic) mode = VM_Total;
        int hash = this->giveUnknownDictHashIndx(mode, tStep);
        if ( dof->giveUnknowns()->includes(hash) ) {
            return dof->giveUnknowns()->at(hash);
        } else {
            OOFEM_ERROR("Dof unknowns dictionary does not contain unknown of value mode (%s)", __ValueModeTypeToString(mode));
        }
    }

    if ( dof->__giveEquationNumber() == 0 ) {
        OOFEM_ERROR("invalid equation number on DoF %d", dof->giveDofID());
    }

    if (mode == VM_TotalIntrinsic) {
      /*
      if (tStep == this->giveCurrentStep()) {
	double rt = UnknownsField->giveUnknownValue(dof, VM_Total, tStep);
	double rtm1 = UnknownsField->giveUnknownValue(dof, VM_Total, tStep);
	return (1.-alpha)*rtm1+alpha*rt;
      } else {
	OOFEM_ERROR ("mode only supported for current step");
      }
      */
      mode = VM_Total;
    } 
    return UnknownsField->giveUnknownValue(dof, mode, tStep);
}


TimeStep *
NonStationaryTransportProblem :: giveSolutionStepWhenIcApply(bool force)
{
    if ( master && (!force)) {
        return master->giveSolutionStepWhenIcApply();
    } else {
        if ( !stepWhenIcApply ) {
            stepWhenIcApply = std::make_unique<TimeStep>(giveNumberOfTimeStepWhenIcApply(), this, 0, this->initT - giveDeltaT( giveNumberOfFirstStep() ), giveDeltaT( giveNumberOfFirstStep() ), 0);
            //stepWhenIcApply = std::make_unique<TimeStep>(giveNumberOfTimeStepWhenIcApply(), this, 0, -deltaT, deltaT, 0);
        }

        return stepWhenIcApply.get();
    }
}


void
NonStationaryTransportProblem :: postInitialize()
{
    StationaryTransportProblem :: postInitialize();

    // Without nsteps, there is one step for each prescribed time.
    if ( this->discreteTimes.giveSize() > 0 && this->giveNumberOfMetaSteps() == 1 && this->giveMetaStep(1)->giveNumberOfSteps() == 0 ) {
        this->giveMetaStep(1)->setNumberOfSteps( this->discreteTimes.giveSize() );
    }

    // The first step is at initT and step n adds giveDeltaT(n), see giveNextStep.
    this->setMetaStepFinalTimes(this->initT, true, [this](MetaStep &, int n) {
        const int nTimes = this->discreteTimes.giveSize();
        return ( nTimes > 0 && n > nTimes ) ? 0. : this->giveDeltaT(n);
    });
}


Function *
NonStationaryTransportProblem :: giveDtFunction()
// Returns the load-time function of the receiver.
{
    if ( !dtFunction ) {
        return NULL;
    }

    return giveDomain(1)->giveFunction(dtFunction);
}

double
NonStationaryTransportProblem :: giveDeltaT(int n)
{
    if ( giveDtFunction() ) {
        return giveDtFunction()->evaluateAtTime(n);
    }

    if ( discreteTimes.giveSize() > 0 ) {
        return this->giveDiscreteTime(n) - this->giveDiscreteTime(n - 1);
    }

    return deltaT;
}

double
NonStationaryTransportProblem :: giveDiscreteTime(int iStep)
{
    if ( ( iStep > 0 ) && ( iStep <= discreteTimes.giveSize() ) ) {
        return ( discreteTimes.at(iStep) );
    }

    if ( ( iStep == 0 ) && ( iStep <= discreteTimes.giveSize() ) ) {
        return ( initT );
    }

    OOFEM_ERROR("invalid iStep");
}


TimeStep *
NonStationaryTransportProblem :: giveNextStep()
{
    int istep = this->giveNumberOfFirstStep();
    double totalTime = this->initT;
    double intrinsicTime;
    StateCounterType counter = 1;

    if ( currentStep ) {
        istep =  currentStep->giveNumber() + 1;
        totalTime = currentStep->giveTargetTime() + giveDeltaT(istep);
        counter = currentStep->giveSolutionStateCounter() + 1;
    } else {
        // first step -> generate initial step
        currentStep = std::make_unique<TimeStep>( *giveSolutionStepWhenIcApply() );
    }

    previousStep = std :: move(currentStep);
    currentStep = std::make_unique<TimeStep>(istep, this, 1, totalTime, this->giveDeltaT ( istep ), counter);
    //set intrinsic time to time of integration
    intrinsicTime = currentStep->giveTargetTime();
//     intrinsicTime = previousStep->giveTargetTime() + this->alpha *this->giveDeltaT(istep);
    currentStep->setIntrinsicTime(intrinsicTime);
    return currentStep.get();
}


void NonStationaryTransportProblem :: solveYourselfAt(TimeStep *tStep)
{
    // Creates system of governing eq's and solves them at given tStep
    // The solution is stored in UnknownsField. If the problem is growing/decreasing, the UnknownsField is projected on DoFs when needed.
    // If equations are not renumbered, the algorithm is efficient without projecting unknowns to DoFs (nodes).

    //Right hand side
    FloatArray rhs;
    TimeStep *icStep = this->giveSolutionStepWhenIcApply();

    int neq = this->giveNumberOfDomainEquations( 1, EModelDefaultEquationNumbering() );
#ifdef VERBOSE
    OOFEM_LOG_RELEVANT( "Solving [step number %8d, time %15e]\n", tStep->giveNumber(), tStep->giveTargetTime() );
#endif

    //Solution at the first time step needs history. Therefore, return back one time increment and create it.
    if ( tStep->isTheFirstStep() ) {

        bcRhs.resize(neq); //rhs vector from solution step i-1
        bcRhs.zero();

        this->applyIC(icStep);

        //project initial conditions to have temporary temperature in integration points

        //edge or surface loads of the element records, internal source vector on elements, nodal loads (in the node
        //records and given by sets)
        this->assembleVector( bcRhs, icStep, TransportExternalForceAssembler(),
                              VM_Total, EModelDefaultEquationNumbering(), this->giveDomain(1) );
        //add prescribed value, such as temperature, on nodes
        this->assembleDirichletBcRhsVector( bcRhs, icStep, VM_Total,
                                           EModelDefaultEquationNumbering(), this->giveDomain(1) );
    }

    //Create a new lhs matrix if necessary (also in the first step after a restart from a context file; the matrix is
    //then assembled with the restored material statuses, which for materials whose properties depend on the state
    //differ from the initial ones used by an uninterrupted run)
    if ( tStep->isTheFirstStep() || this->changingProblemSize || !conductivityMatrix ) {

        conductivityMatrix = classFactory.createSparseMtrx(sparseMtrxType);
        if ( !conductivityMatrix ) {
            OOFEM_ERROR("sparse matrix creation failed");
        }

        conductivityMatrix->buildInternalStructure( this, 1, EModelDefaultEquationNumbering() );

#ifdef VERBOSE
        OOFEM_LOG_INFO("Assembling conductivity and capacity matrices\n");
#endif

        //Add contribution of alpha*K+C/dt (where K has contributions from conductivity and Neumann b.c.s)
        this->assemble( *conductivityMatrix, icStep, MidpointLhsAssembler(lumpedCapacityStab, alpha),
                       EModelDefaultEquationNumbering(), this->giveDomain(1) );
    }

    //get the previous Rhs vector
    if ( !tStep->isTheFirstStep() && this->changingProblemSize ) {
        UnknownsField->initialize( VM_RhsTotal, tStep, bcRhs, EModelDefaultEquationNumbering() );
    }

    //prepare position in UnknownsField to store the results
    FloatArray *solutionVector;
    UnknownsField->advanceSolution(tStep);
    solutionVector = UnknownsField->giveSolutionVector(tStep);
//     solutionVector->resize(neq);
//     solutionVector->zero();

    //Initialize and give solutionVector from previous solution
    //copy previous solution vector so we can use solution-dependent boundary conditions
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

    ///@todo missing this->updateInternalState(& TauStep);

#ifdef VERBOSE
    OOFEM_LOG_INFO("Assembling rhs\n");
#endif
    // assembling load from elements
    rhs = bcRhs;
    rhs.times(1. - alpha);
    bcRhs.zero();
    //boundary conditions evaluated at targetTime: the loads of the element records, the nodal loads (in the node
    //records and given by sets) and the prescribed values
    this->assembleVector( bcRhs, tStep, TransportExternalForceAssembler(),
                          VM_Total, EModelDefaultEquationNumbering(), this->giveDomain(1) );
    this->assembleDirichletBcRhsVector( bcRhs, tStep, VM_Total,
                                       EModelDefaultEquationNumbering(), this->giveDomain(1) );
    for ( int i = 1; i <= neq; i++ ) {
        rhs.at(i) += bcRhs.at(i) * alpha;
    }

    // add the rhs part depending on previous solution
    assembleAlgorithmicPartOfRhs( rhs, EModelDefaultEquationNumbering(), tStep->givePreviousStep() );
    // set-up numerical model
    this->giveNumericalMethod( this->giveCurrentMetaStep() );

    // call numerical model to solve arised problem
#ifdef VERBOSE
    OOFEM_LOG_INFO("Solving ...\n");
#endif
//     UnknownsField->giveSolutionVector(tStep)->resize(neq);
    linSolver->solve(*conductivityMatrix, rhs, *UnknownsField->giveSolutionVector(tStep) );
    // update solution state counter
    tStep->incrementStateCounter();
}

void
NonStationaryTransportProblem :: updateYourself(TimeStep *tStep)
{
    this->updateInternalState(tStep);
    EngngModel :: updateYourself(tStep);

    ///@todo Find a cleaner way to do these cemhyd hacks
#ifdef __CEMHYD_MODULE
    for ( auto &domain: this->domainList ) {
        for ( int i = 1; i <= domain->giveNumberOfElements(); ++i ) {
            TransportElement *elem = static_cast< TransportElement * >( domain->giveElement(i) );
            //store temperature and associated volume on each GP before performing averaging
            CemhydMat *cem = dynamic_cast< CemhydMat * >( elem->giveMaterial() );
            if ( cem ) {
                cem->clearWeightTemperatureProductVolume(elem);
                cem->storeWeightTemperatureProductVolume(elem, tStep);
            }
        }
        //perform averaging on each material instance
        for ( int i = 1; i <= domain->giveNumberOfMaterialModels(); i++ ) {
            CemhydMat *cem = dynamic_cast< CemhydMat * >( domain->giveMaterial(i) );
            if ( cem ) {
                cem->averageTemperature();
            }
        }
    }
 #ifdef VERBOSE
    VERBOSE_PRINT0("Updated Materials ", 0)
 #endif
#endif
}

void
NonStationaryTransportProblem :: copyUnknownsInDictionary(ValueModeType mode, TimeStep *fromTime, TimeStep *toTime)
{
    Domain *domain = this->giveDomain(1);

    for ( auto &node : domain->giveDofManagers() ) {
        for ( Dof *dof: *node ) {
            double val = dof->giveUnknown(mode, fromTime);
            dof->updateUnknownsDictionary(toTime, mode, val);
        }
    }
}


void
NonStationaryTransportProblem :: updateInternalState(TimeStep *tStep)
{
    for ( auto &domain: domainList ) {
        if ( requiresUnknownsDictionaryUpdate() ) {
            //update temperature vector
            UnknownsField->update( VM_Total, tStep, * ( this->UnknownsField->giveSolutionVector(tStep) ), EModelDefaultEquationNumbering() );
            //update Rhs vector
            UnknownsField->update(VM_RhsTotal, tStep, bcRhs, EModelDefaultEquationNumbering());
        }

        if ( internalVarUpdateStamp != tStep->giveSolutionStateCounter() ) {
            this->updateElementStates(domain.get(), tStep);
            internalVarUpdateStamp = tStep->giveSolutionStateCounter();
        }
    }
}


FloatArray *
NonStationaryTransportProblem :: giveStoredSolutionVector(TimeStep *tStep, Domain *d)
{
    // DofDistributedPrimaryField (changingproblemsize) keeps the unknowns in the dofs
    if ( this->requiresUnknownsDictionaryUpdate() || d != this->giveDomain(1) || !this->UnknownsField ) {
        return nullptr;
    }
    // the steps UnknownsField keeps (one history vector, see initializeFrom)
    const int n = this->UnknownsField->giveActualStepNumber(), k = tStep->giveNumber();
    if ( k != n && k != n - 1 ) {
        return nullptr;
    }
    FloatArray *v = this->UnknownsField->giveSolutionVector(tStep);
    return v->giveSize() == this->giveNumberOfDomainEquations(1, EModelDefaultEquationNumbering() ) ? v : nullptr;
}


const FloatArray *
NonStationaryTransportProblem :: giveFreeUnknownVector(ValueModeType mode, TimeStep *tStep, Domain *d)
{
    // giveUnknownComponent: UnknownsField->giveUnknownValue(dof, VM_Total, tStep), the solution vector of the step
    // at the equation of the dof
    if ( mode != VM_Total && mode != VM_TotalIntrinsic ) {
        return nullptr;
    }
    return this->giveStoredSolutionVector(tStep, d);
}


void
NonStationaryTransportProblem :: updateElementStates(Domain *d, TimeStep *tStep)
{
    // the mode of the unknowns TransportElement::updateInternalState takes
    BatchManager *bm = d->giveBatchManager();
    const bool batches = bm && bm->supports(BO_FieldState) && bm->isActive(tStep);
    if ( batches ) {
        bm->updateFieldStates(tStep, tStep->isIcApply() ? VM_Total : VM_TotalIntrinsic);
    }
    const int nelem = d->giveNumberOfElements();
    for ( int i = 1; i <= nelem; i++ ) {
        if ( batches && bm->isBatched(i, BO_FieldState) ) {
            continue;
        }
        d->giveElement(i)->updateInternalState(tStep);
    }
}


void
NonStationaryTransportProblem :: saveContext(DataStream &stream, ContextMode mode)
{
    contextIOResultType iores;

    EngngModel :: saveContext(stream, mode);
    UnknownsField->saveContext(stream);
    // The boundary condition part of the right hand side of this step enters the next step with the weight 1 - alpha
    if ( ( iores = bcRhs.storeYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }
}


void
NonStationaryTransportProblem :: restoreContext(DataStream &stream, ContextMode mode)
{
    contextIOResultType iores;

    EngngModel :: restoreContext(stream, mode);
    UnknownsField->restoreContext(stream);
    if ( ( iores = bcRhs.restoreYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }
}


int
NonStationaryTransportProblem :: checkConsistency()
{
    // check internal consistency
    // if success returns nonzero
    Domain *domain = this->giveDomain(1);

    // check for proper element type
    for ( auto &elem : domain->giveElements() ) {
        if ( !dynamic_cast< TransportElement * >( elem.get() ) ) {
            OOFEM_WARNING("Element %d has no TransportElement base", elem->giveLabel());
            return 0;
        }
    }

    EngngModel :: checkConsistency();

    return 1;
}


void
NonStationaryTransportProblem :: updateDomainLinks()
{
    EngngModel :: updateDomainLinks();
    this->giveNumericalMethod( this->giveCurrentMetaStep() )->setDomain( this->giveDomain(1) );
}

int
NonStationaryTransportProblem :: giveUnknownDictHashIndx(ValueModeType mode, TimeStep *tStep)
{
    if ( mode == VM_Total ) { //Nodal temperature
        return 0;
    } else if ( mode == VM_RhsTotal ) { //Nodal Rhs
        return 1;
    } else {
        OOFEM_ERROR("ValueModeType %s undefined", __ValueModeTypeToString(mode));
    }
}


void
NonStationaryTransportProblem :: assembleAlgorithmicPartOfRhs(FloatArray &answer,
                                                              const UnknownNumberingScheme &s, TimeStep *tStep)
{
    // the elements in parallel, the batched ones through their batches (see MidpointRhsAssembler)
    MidpointRhsAssembler va(this->lumpedCapacityStab != 0, this->alpha);
    this->assembleVectorFromElements(answer, tStep, va, VM_Total, s, this->giveDomain(1) );
    // the boundary loads given by sets (see TransportLoadProductAssembler)
    this->assembleVectorFromBC(answer, tStep, va, VM_Total, s, this->giveDomain(1) );
}


void
NonStationaryTransportProblem :: applyIC(TimeStep *_stepWhenIcApply)
{
    Domain *domain = this->giveDomain(1);
    int neq =  this->giveNumberOfDomainEquations( 1, EModelDefaultEquationNumbering() );
    FloatArray *solutionVector;
    double val;

#ifdef VERBOSE
    OOFEM_LOG_INFO("Applying initial conditions\n");
#endif

    UnknownsField->advanceSolution(_stepWhenIcApply);
    solutionVector = UnknownsField->giveSolutionVector(_stepWhenIcApply);
    solutionVector->resize(neq);
    solutionVector->zero();

    for ( auto &node : domain->giveDofManagers() ) {

        for ( Dof *dof: *node ) {
            // ask for initial values obtained from
            // bc (boundary conditions) and ic (initial conditions)
            if ( !dof->isPrimaryDof() ) {
                continue;
            }

            int jj = dof->__giveEquationNumber();
            if ( jj ) {
                val = dof->giveUnknown(VM_Total, _stepWhenIcApply);
                solutionVector->at(jj) = val;
                //update in dictionary, if the problem is growing/decreasing
                if ( this->changingProblemSize ) {
                    dof->updateUnknownsDictionary(_stepWhenIcApply, VM_Total, val);
                }
            }
        }
    }


    //project initial temperature to integration points

    //     for ( int j = 1; j <= nelem; j++ ) {
    //         domain->giveElement(j)->updateInternalState(_stepWhenIcApply);
    //     }

#ifdef __CEMHYD_MODULE
    // Not relevant in linear case, but needed for CemhydMat for temperature averaging before solving balance equations
    // Update element state according to given ic
    for ( auto &elem : domain->giveElements() ) {
        TransportElement *element = static_cast< TransportElement * >( elem.get() );
        CemhydMat *cem = dynamic_cast< CemhydMat * >( element->giveMaterial() );
        //assign status to each integration point on each element
        if ( cem ) {
            cem->initMaterial(element); //create microstructures and statuses on specific GPs
            element->updateInternalState(_stepWhenIcApply);   //store temporary unequilibrated temperature
            element->updateYourself(_stepWhenIcApply);   //store equilibrated temperature
            cem->clearWeightTemperatureProductVolume(element);
            cem->storeWeightTemperatureProductVolume(element, _stepWhenIcApply);
        }
    }

    //perform averaging on each material instance of CemhydMatClass
    for ( auto &mat : domain->giveMaterials() ) {
        CemhydMat *cem = dynamic_cast< CemhydMat * >( mat.get() );
        if ( cem ) {
            cem->averageTemperature();
        }
    }

#endif //__CEMHYD_MODULE

    // update element state according to given ic
    for ( auto &elem : domain->giveElements() ) {
        TransportElement *element = static_cast< TransportElement * >( elem.get() );
        element->updateInternalState(_stepWhenIcApply);
        element->updateYourself(_stepWhenIcApply);
    }
}


void
NonStationaryTransportProblem :: assembleDirichletBcRhsVector(FloatArray &answer, TimeStep *tStep,
                                                              ValueModeType mode,
                                                              const UnknownNumberingScheme &ns, Domain *d)
{
    // the elements in parallel (the elements of the matrix, see EngngModel::assembleVectorFromElements)
    MidpointDirichletRhsAssembler va(this->lumpedCapacityStab != 0, this->alpha);
    this->assembleVectorFromElements(answer, tStep, va, mode, ns, d);
    // the boundary loads given by sets (see TransportLoadProductAssembler)
    this->assembleVectorFromBC(answer, tStep, va, mode, ns, d);
}

#ifdef __CEMHYD_MODULE
// needed for CemhydMat
void
NonStationaryTransportProblem :: averageOverElements(TimeStep *tStep)
{
    ///@todo Verify this, the function is completely unused.
    Domain *domain = this->giveDomain(1);
    FloatArray vecTemperature;

    for ( auto &elem : domain->giveElements() ) {
        TransportMaterial *mat = dynamic_cast< CemhydMat * >( elem->giveMaterial() );
        if ( mat ) {
            for ( GaussPoint *gp: *elem->giveDefaultIntegrationRulePtr() ) {
                elem->giveIPValue(vecTemperature, gp, IST_Temperature, tStep);
                //mat->IP_volume += dV;
                //mat->average_temp += vecState.at(1) * dV;
            }
        }
    }

    for ( auto &mat : domain->giveMaterials() ) {
        CemhydMat *cem = dynamic_cast< CemhydMat * >( mat.get() );
        if ( cem ) {
            //cem->average_temp /= mat->IP_volume;
        }
    }
}
#endif
} // end namespace oofem
