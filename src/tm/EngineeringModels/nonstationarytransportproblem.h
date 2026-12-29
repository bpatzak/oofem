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

#ifndef nonstationarytransportproblem_h
#define nonstationarytransportproblem_h

#include "sparselinsystemnm.h"
#include "sparsemtrx.h"
#include "primaryfield.h"
#include "dofdistributedprimaryfield.h"
#include "tm/Materials/transportmaterial.h"
#include "tm/EngineeringModels/stationarytransportproblem.h"
#include "linsystsolvertype.h"

///@name Input fields for NonStationaryTransportProblem
//@{
#define _IFT_NonStationaryTransportProblem_Name "nonstationaryproblem"
#define _IFT_NonStationaryTransportProblem_initt "initt"
#define _IFT_NonStationaryTransportProblem_deltat "deltat"
#define _IFT_NonStationaryTransportProblem_deltatfunction "deltatfunction"
#define _IFT_NonStationaryTransportProblem_prescribedtimes "prescribedtimes"
#define _IFT_NonStationaryTransportProblem_alpha "alpha"
#define _IFT_NonStationaryTransportProblem_lumpedcapa "lumpedcapa"
#define _IFT_NonStationaryTransportProblem_changingproblemsize "changingproblemsize"
//@}

namespace oofem {


/**
 * Callback class for assembling element external forces:
 * - edge, surface and body loads of the element records (TransportElement::computeBCVectorAt) and given by sets
 *   (vectorFromEdgeLoad, vectorFromSurfaceLoad, vectorFromLoad)
 * - add internal source vector on elements
 * - nodal loads (in the node records and given by sets)
 * @author Mikael Öhman
 */
class TransportExternalForceAssembler : public VectorAssembler
{
public:
    void vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const override;
    /// The nodal loads, in the node records (EngngModel::assembleVectorFromDofManagers) and given by sets
    /// (EngngModel::assembleVectorFromBC), as ExternalForceAssembler.
    void vectorFromNodeLoad(FloatArray &vec, DofManager &dman, NodalLoad *load, TimeStep *tStep, ValueModeType mode) const override;
    /**
     * The loads given by sets (EngngModel::assembleVectorFromBC), as TransportElement::computeBCVectorOfLoad;
     * nothing for a load of the element record, which vectorFromElement gives (EngngModel::assembleVectorFromElements
     * calls these for the loads of the records too).
     */
    void vectorFromLoad(FloatArray &vec, Element &element, BodyLoad *load, TimeStep *tStep, ValueModeType mode) const override;
    void vectorFromSurfaceLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int boundary, TimeStep *tStep, ValueModeType mode) const override;
    void vectorFromEdgeLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int edge, TimeStep *tStep, ValueModeType mode) const override;
};


/**
 * Base of the vector assemblers of the transport problems with the legacy load formulation
 * (NonStationaryTransportProblem, NLTransientTransportProblem) that multiply the element matrices with element
 * vectors. The tangent of an element contains the convection matrices H of the boundary loads of its record
 * (TransportElement::computeBCMtrxAt); for the boundary loads given by sets (EngngModel::assembleVectorFromBC) this
 * class gives c H x on the nodes of the boundary, with c and x of giveLoadProductVector. Nothing for a load of the
 * element record (EngngModel::assembleVectorFromElements calls the load methods for these too), so that a load given
 * both in the record and by a set on the same boundary acts once in these problems (twice in TransientTransport and
 * the structural problems, whose assemblers add every load they are called with).
 */
class TransportLoadProductAssembler : public VectorAssembler
{
public:
    void vectorFromSurfaceLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int boundary, TimeStep *tStep, ValueModeType mode) const override;
    void vectorFromEdgeLoad(FloatArray &vec, Element &element, BoundaryLoad *load, int edge, TimeStep *tStep, ValueModeType mode) const override;

protected:
    /**
     * The factor and the element vector of the product with the matrix of a boundary load.
     * @param x The vector on the element dofs.
     * @param c The factor.
     * @param element The element.
     * @param tStep Step of the assembly.
     * @param mode Value mode of the assembly.
     * @return False if there is no contribution (e.g. zero prescribed values).
     */
    virtual bool giveLoadProductVector(FloatArray &x, double &c, Element &element, TimeStep *tStep, ValueModeType mode) const = 0;
    /// c H x of a boundary load on the boundary nodes bNodes (element numbers), empty if none.
    void computeLoadProduct(FloatArray &vec, Element &element, BoundaryLoad *load, int boundary, const IntArray &bNodes,
                            TimeStep *tStep, ValueModeType mode) const;
};


/**
 * Callback class for assembling mid point effective tangents
 * @author Mikael Öhman
 */
class MidpointLhsAssembler : public MatrixAssembler
{
protected:
    double lumped;
    double alpha;

public:
    MidpointLhsAssembler(bool lumped, double alpha);
    void matrixFromElement(FloatMatrix &mat, Element &element, TimeStep *tStep) const override;
    /**
     * alpha H of a boundary load given by a set (EngngModel::assemble), H its convection matrix
     * (TransportElement::computeBCMtrxOfLoad) on the boundary nodes; nothing for a load of the element record, whose H
     * is in the tangent of matrixFromElement.
     */
    void matrixFromSurfaceLoad(FloatMatrix &mat, Element &element, BoundaryLoad *load, int boundary, TimeStep *tStep) const override;
    void matrixFromEdgeLoad(FloatMatrix &mat, Element &element, BoundaryLoad *load, int edge, TimeStep *tStep) const override;
    /// BO_EffectiveTangent alpha K + C / dt (dt the increment of tStep), C lumped or not.
    BatchMatrixOperation giveBatchOperation(TimeStep *tStep) const override;
};


/**
 * The part of the right hand side of NonStationaryTransportProblem that depends on the solution of the previous step:
 * per element ((alpha - 1) K + C / dt) u, K the tangent (conductivity and the boundary terms of the element), C the
 * capacity matrix (lumped or not), dt the increment of the step and u the unknowns of the element at the step passed
 * to the assembly (the previous step). Batched elements give the same vectors (BO_MatrixProduct). The boundary loads
 * given by sets add (alpha - 1) H u (see TransportLoadProductAssembler).
 */
class MidpointRhsAssembler : public TransportLoadProductAssembler
{
protected:
    bool lumped; ///< Lumped capacity matrix.
    double alpha; ///< Parameter of the generalized midpoint rule.

public:
    /// @param lumped Lumped capacity matrix. @param alpha Parameter of the generalized midpoint rule.
    MidpointRhsAssembler(bool lumped, double alpha) : lumped(lumped), alpha(alpha) { }
    void vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const override;
    BatchOperation giveBatchOperation() const override;
    BatchProductOperation giveBatchProduct(TimeStep *tStep) const override;

protected:
    bool giveLoadProductVector(FloatArray &x, double &c, Element &element, TimeStep *tStep, ValueModeType mode) const override;
};


/**
 * The part of the right hand side of NonStationaryTransportProblem from the prescribed values: per element with a
 * nonzero prescribed value -(alpha K + C / dt) r_p, r_p the prescribed values of the element (value mode of the
 * assembly; zero at its free dofs), K the tangent and C the capacity matrix (lumped or not). The boundary loads given
 * by sets add -alpha H r_p (see TransportLoadProductAssembler).
 */
class MidpointDirichletRhsAssembler : public TransportLoadProductAssembler
{
protected:
    bool lumped; ///< Lumped capacity matrix.
    double alpha; ///< Parameter of the generalized midpoint rule.

public:
    /// @param lumped Lumped capacity matrix. @param alpha Parameter of the generalized midpoint rule.
    MidpointDirichletRhsAssembler(bool lumped, double alpha) : lumped(lumped), alpha(alpha) { }
    void vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const override;

protected:
    bool giveLoadProductVector(FloatArray &x, double &c, Element &element, TimeStep *tStep, ValueModeType mode) const override;
};


/**
 * Callback class for assembling CBS pressure matrices
 * @author Mikael Öhman
 */
class OOFEM_EXPORT IntSourceLHSAssembler : public MatrixAssembler
{
public:
    void matrixFromElement(FloatMatrix &mat, Element &element, TimeStep *tStep) const override;
    /// BO_SourceTangent with the response mode IntSource (TransportElement::computeIntSourceLHSMatrix).
    BatchMatrixOperation giveBatchOperation(TimeStep *tStep) const override;
};


/**
 * This class represents linear nonstationary transport problem.
 */
class NonStationaryTransportProblem : public StationaryTransportProblem
{
protected:
    /**
     * Contains last time stamp of internal variable update.
     * This update is made via various services
     * (like those for computing real internal forces or updating the internal state).
     */
    StateCounterType internalVarUpdateStamp;

    LinSystSolverType solverType = ST_Direct; ///@todo Remove this and use nonlinear methods.
    std :: unique_ptr< SparseLinearSystemNM > linSolver; ///@todo Remove this and use nonlinear methods.

    /// Right hand side vector from boundary conditions.
    FloatArray bcRhs;

    /// Initial time from which the computation runs. Default is zero.
    double initT = 0.;
    /// Length of time step.
    double deltaT = 0.;
    double alpha = 0.;

    /// If set then stabilization using lumped capacity will be used.
    int lumpedCapacityStab = 0;

    /// Associated time function for time step increment.
    int dtFunction = 0;

    /// Specified times where the problem is solved
    FloatArray discreteTimes;

    /// Determines if there are change in the problem size (no application/removal of Dirichlet boundary conditions).
    bool changingProblemSize = false;

public:
    NonStationaryTransportProblem(int i, EngngModel * _master);

    void solveYourselfAt(TimeStep *tStep) override;
    void updateYourself(TimeStep *tStep) override;
    double giveUnknownComponent(ValueModeType, TimeStep *tStep, Domain *d, Dof *dof) override;
    /// The stored solution vector of tStep for VM_Total and VM_TotalIntrinsic (which giveUnknownComponent maps to it).
    const FloatArray *giveFreeUnknownVector(ValueModeType mode, TimeStep *tStep, Domain *d) override;
    void saveContext(DataStream &stream, ContextMode mode) override;
    void restoreContext(DataStream &stream, ContextMode mode) override;

    void updateDomainLinks() override;

    TimeStep *giveNextStep() override;
    TimeStep *giveSolutionStepWhenIcApply(bool force = false) override;
    NumericalMethod *giveNumericalMethod(MetaStep *mStep) override;

    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;
    void postInitialize() override;
    int checkConsistency() override;

    // identification
    const char *giveInputRecordName() const { return _IFT_NonStationaryTransportProblem_Name; }
    const char *giveClassName() const override { return "NonStationaryTransportProblem"; }
    fMode giveFormulation() override { return TL; }

    /// Allows to change number of equations during solution.
    int requiresUnknownsDictionaryUpdate() override { return changingProblemSize; }
    bool requiresEquationRenumbering(TimeStep *tStep) override { return changingProblemSize; }
    //Store solution vector to involved DoFs
    //void updateDofUnknownsDictionary(DofManager *dman, TimeStep *tStep) override;

    int giveUnknownDictHashIndx(ValueModeType mode, TimeStep *tStep) override;

    /**
     * Returns time function for time step increment.
     * Used time function should provide step lengths as function of step number.
     * Initial step with number 0 is considered as [ -dt(0), 0 ], first step is [ 0, dt(1) ], ...
     */
    Function *giveDtFunction();

    /**
     * Returns the time step length for given step number n, initial step is number 0.
     */
    double giveDeltaT(int n);

    /**
     * Returns time for time step number n (array discreteTimes must be specified)
     */
    double giveDiscreteTime(int n);

#ifdef __CEMHYD_MODULE
    void averageOverElements(TimeStep *tStep);
#endif

protected:
    virtual void assembleAlgorithmicPartOfRhs(FloatArray &rhs,
                                              const UnknownNumberingScheme &s, TimeStep *tStep);

    /**
     * This function is normally called at the first time to project initial conditions to previous (0^th) solution vector.
     * @param tStep Previous solution step.
     */
    virtual void applyIC(TimeStep *tStep);

    /**
     * Assembles part of RHS due to Dirichlet boundary conditions.
     * @param answer Global vector where the contribution will be added.
     * @param tStep Solution step.
     * @param mode Mode of result.
     * @param s A map of non-default equation numbering if required.
     * @param d Domain.
     */
    virtual void assembleDirichletBcRhsVector(FloatArray &answer, TimeStep *tStep, ValueModeType mode,
                                              const UnknownNumberingScheme &s, Domain *d);
    /**
     * Copy unknowns in DOF's from previous to current position.
     * @param mode What the unknown describes (increment, total value etc.).
     * @param fromTime From which time step to obtain value.
     * @param toTime To which time to copy.
     */
    virtual void copyUnknownsInDictionary(ValueModeType mode, TimeStep *fromTime, TimeStep *toTime);

    /**
     * Updates IP values on elements.
     * @param tStep Solution step.
     */
    virtual void updateInternalState(TimeStep *tStep);
    /**
     * Gives the field values at the integration points of the elements of d to their material statuses
     * (Element::updateInternalState); the batched elements through their batches (BO_FieldState).
     * @param d Domain.
     * @param tStep Solution step.
     */
    void updateElementStates(Domain *d, TimeStep *tStep);
    /**
     * The solution vector of tStep kept by UnknownsField (indexed by equation), if it holds the step (the current one
     * or the one before) and the unknowns are not kept in the dofs (changingproblemsize); nullptr otherwise.
     * @param tStep Solution step. @param d Domain.
     */
    FloatArray *giveStoredSolutionVector(TimeStep *tStep, Domain *d);
};
} // end namespace oofem
#endif // nonstationarytransportproblem_h
