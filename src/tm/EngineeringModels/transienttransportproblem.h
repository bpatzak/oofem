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

#ifndef transienttransportproblem_h
#define transienttransportproblem_h

#include "engngm.h"
#include "sparselinsystemnm.h"
#include "sparsemtrx.h"
#include "sparsenonlinsystemnm.h"

#include <memory>

///@name Input fields for TransientTransportProblem
//@{
#define _IFT_TransientTransportProblem_Name "transienttransport"
#define _IFT_TransientTransportProblem_alpha "alpha" ///< Defines the time discretization of the value: @f$ u = u_n (1-\alpha) + u_{n+1} \alpha @f$.
#define _IFT_TransientTransportProblem_deltaT "deltat" ///< Fixed timestep.
#define _IFT_TransientTransportProblem_initt "initt" ///< Initial time
#define _IFT_TransientTransportProblem_dtFunction "dtfunction" ///< Function that determines size of time step.
#define _IFT_TransientTransportProblem_prescribedTimes "prescribedtimes" ///< Discrete times for each time step.
#define _IFT_TransientTransportProblem_keepTangent "keeptangent" ///< Fixes the tangent to be reused on each step.
#define _IFT_TransientTransportProblem_lumped "lumped" ///< Use of lumped "mass" matrix
#define _IFT_TransientTransportProblem_exportFields "exportfields" ///< Fields to export for staggered problems.
//@}

namespace oofem {
class DofDistributedPrimaryField;
class Function;

/**
 * Solves general nonlinear transient transport problems.
 * @author Mikael Öhman
 */
class TransientTransportProblem : public EngngModel
{
protected:
    SparseMtrxType sparseMtrxType = SMT_Skyline;
    std :: unique_ptr< DofDistributedPrimaryField > field;

    std :: unique_ptr< SparseMtrx > effectiveMatrix;

    FloatArray solution;
    FloatArray internalForces;
    FloatArray eNorm;

    /// Numerical method used to solve the problem
    std :: unique_ptr< SparseNonLinearSystemNM > nMethod;

    double alpha = 0.5;
    int dtFunction = 0;
    FloatArray prescribedTimes;
    /// Initial time from which the computation runs. Default is zero.
    double initT = 0.;
    double deltaT = 1.;
    bool keepTangent = false, hasTangent = false;
    /**
     * Whether the effective matrix stays the same in every step with the same time increment, so that the assembled
     * (and factorized) matrix is kept without keeptangent: decided when the matrix is created (see
     * transportTangentIsIndependentOfState).
     */
    bool tangentConstant = false;
    /// Time increment of the assembled effective matrix.
    double tangentDeltaT = 0.;
    bool lumped = false;

    IntArray exportFields;

    /**
     * Version of the values of the field, incremented whenever they change (fieldChanged): the vectors of the free
     * unknowns of giveFreeUnknownVector are built again when it differs from theirs.
     */
    long fieldVersion = 0;
    /// The vectors of the free unknowns of giveFreeUnknownVector (VM_Total, VM_TotalIntrinsic, VM_Velocity).
    struct FreeUnknowns {
        long version = -1, epoch = -1;
        int step = -1;
        FloatArray values;
    } freeUnknowns [ 3 ];
    /// Marks the values of the field as changed (see fieldVersion).
    void fieldChanged() { this->fieldVersion++; }
    /// Builds the vectors of giveFreeUnknownVector the batched elements read in the residual (if there are batches).
    void prepareFreeUnknownVectors(TimeStep *tStep, Domain *d);

public:
    TransientTransportProblem(int i, EngngModel *master=nullptr);

    void solveYourselfAt(TimeStep *tStep) override;
    void updateComponent(TimeStep *tStep, NumericalCmpn cmpn, Domain *d) override;
    bool newDofHandling() override { return true; }
    void updateSolution(FloatArray &solutionVector, TimeStep *tStep, Domain *d) override;
    void updateInternalRHS(FloatArray &answer, TimeStep *tStep, Domain *d, FloatArray *eNorm) override;
    void updateMatrix(SparseMtrx &mat, TimeStep *tStep, Domain *d) override;
    double giveUnknownComponent(ValueModeType mode, TimeStep *tStep, Domain *d, Dof *dof) override;
    /**
     * The values of giveUnknownComponent for the free dofs of the current step (VM_Total, VM_TotalIntrinsic,
     * VM_Velocity), built from the field once for every change of its values and kept until the next one, so that the
     * batched elements read the unknowns directly (ElementBatch).
     */
    const FloatArray *giveFreeUnknownVector(ValueModeType mode, TimeStep *tStep, Domain *d) override;
    void saveContext(DataStream &stream, ContextMode mode) override;
    void restoreContext(DataStream &stream, ContextMode mode) override;

    virtual void applyIC();

    int requiresUnknownsDictionaryUpdate() override;
    int giveUnknownDictHashIndx(ValueModeType mode, TimeStep *tStep) override;
    void updateDomainLinks() override;

    Function *giveDtFunction();
    double giveDeltaT(int n);
    double giveDiscreteTime(int iStep);

    TimeStep *giveNextStep() override;
    TimeStep *giveSolutionStepWhenIcApply(bool force = false) override;
    NumericalMethod *giveNumericalMethod(MetaStep *mStep) override;

    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;
    void postInitialize() override;

    bool requiresEquationRenumbering(TimeStep *tStep) override;
    int forceEquationNumbering() override;
    /// Whether the effective matrix assembled before is the tangent for tStep (keeptangent or a constant matrix).
    bool isTangentKept(TimeStep *tStep) const;

    void printOutputAt(FILE *file, TimeStep *tStep) override;
    /**
     * Reactions: the residual of the solved equations, F(T) + C dT/dt - Q, in the prescribed equations, i.e. the
     * flux entering the domain at the prescribed dofs (conduction and capacity terms, the lumped capacity with
     * lumped).
     */
    bool computeReaction(FloatArray &answer, TimeStep *tStep, int di) override;
    
    void updateYourself(TimeStep *tStep) override;
    
    int checkConsistency() override;
    FieldPtr giveField (FieldType key, TimeStep *tStep) override;
    // identification
    const char *giveInputRecordName() const { return _IFT_TransientTransportProblem_Name; }
    const char *giveClassName() const override { return "TransientTransportProblem"; }
    fMode giveFormulation() override { return TL; }
};
} // end namespace oofem
#endif // transienttransportproblem_h
