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

#ifndef nltransienttransportproblem_h
#define nltransienttransportproblem_h

#include "tm/EngineeringModels/nonstationarytransportproblem.h"
#include "sparselinsystemnm.h"
#include "sparsemtrx.h"

///@name Input fields for NLTransientTransportProblem
//@{
#define _IFT_NLTransientTransportProblem_Name "nltransienttransportproblem"
#define _IFT_NLTransientTransportProblem_nsmax "nsmax"
#define _IFT_NLTransientTransportProblem_rtol "rtol"
#define _IFT_NLTransientTransportProblem_manrmsteps "manrmsteps"
//@}

namespace oofem {
/**
 * The part of the right hand side of NLTransientTransportProblem that depends on the solution: per element
 * -(K r + C (r_c - r_p) / dt), K the tangent (conductivity and the boundary terms of the element) and C the capacity
 * matrix (lumped or not) at the step passed to the assembly, r_c and r_p the unknowns of the element at the current
 * and the previous step, r = alpha r_c + (1 - alpha) r_p, dt the increment of the current step. Batched elements give
 * the same vectors (BO_MatrixProduct).
 */
class NLTransientRhsAssembler : public TransportLoadProductAssembler
{
protected:
    bool lumped; ///< Lumped capacity matrix.
    double alpha; ///< Parameter of the generalized midpoint rule.
    TimeStep *previousStep, *currentStep; ///< Steps of the unknowns r_p and r_c.

public:
    /**
     * @param lumped Lumped capacity matrix.
     * @param alpha Parameter of the generalized midpoint rule.
     * @param previousStep Step of the unknowns r_p. @param currentStep Step of the unknowns r_c.
     */
    NLTransientRhsAssembler(bool lumped, double alpha, TimeStep *previousStep, TimeStep *currentStep) :
        lumped(lumped), alpha(alpha), previousStep(previousStep), currentStep(currentStep) { }
    void vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const override;
    BatchOperation giveBatchOperation() const override;
    BatchProductOperation giveBatchProduct(TimeStep *tStep) const override;

protected:
    /// -H r of the boundary loads given by sets, r = alpha r_c + (1 - alpha) r_p (see TransportLoadProductAssembler).
    bool giveLoadProductVector(FloatArray &x, double &c, Element &element, TimeStep *tStep, ValueModeType mode) const override;
};


/**
 * This class represents nonlinear transient transport problem. The problem can be growing/decreasing, signalized by flag "changingproblemsize"
 * in the problem description. The solution is stored in UnknownsField, which can obtain/ project solution from/to DOFs (nodes). If the problem
 * keeps the same equation numbers, solution is taken from UnknownsField without any projection, which is more efficient. See the matlibmanual
 * for solution strategy of balance equations and the solution algorithm.
 *
 * @todo Documentation errors (there is no "UnknownsField" used here).
 */
class NLTransientTransportProblem : public NonStationaryTransportProblem
{
protected:
    enum nlttp_ModeType { nrsolverModifiedNRM, nrsolverFullNRM, nrsolverAccelNRM };

    double rtol = 0.;
    int nsmax = 0;
    nlttp_ModeType NR_Mode = nrsolverModifiedNRM;
    int MANRMSteps = 0;
    int currentIterations = 0;
    /// Time increment of the assembled matrix (a constant matrix is kept for the same increment, see tangentConstant).
    double tangentDeltaT = 0.;
    /**
     * Vectors of giveFreeUnknownVector built before an evaluation by the batches (prepareFreeUnknowns) and kept
     * unchanged until it ends (releaseFreeUnknowns): the value mode, the step and its target time, and the values of
     * giveUnknownComponent by equation.
     */
    struct PreparedUnknowns {
        ValueModeType mode = VM_Unknown;
        TimeStep *step = nullptr;
        double time = 0.;
        FloatArray values;
    } prepared [ 3 ];
    /// Number of the valid entries of prepared.
    int nprepared = 0;

public:
    NLTransientTransportProblem(int i, EngngModel * _master);

    TimeStep* giveNextStep() override;
    void solveYourselfAt(TimeStep *tStep) override;
    void updateYourself(TimeStep *tStep) override;
    double giveUnknownComponent(ValueModeType mode, TimeStep *tStep, Domain *d, Dof *dof) override;
    /**
     * The values of giveUnknownComponent by equation: the vectors built for the evaluation (prepareFreeUnknowns), and
     * the stored solution vectors for VM_Total at the time of the current or the previous step.
     */
    const FloatArray *giveFreeUnknownVector(ValueModeType mode, TimeStep *tStep, Domain *d) override;

    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;

    // identification
    const char *giveInputRecordName() const { return _IFT_NLTransientTransportProblem_Name; }
    const char *giveClassName() const override { return "NLTransientTransportProblem"; }
    fMode giveFormulation() override { return nonLinFormulation; }
    int giveUnknownDictHashIndx(ValueModeType mode, TimeStep *tStep) override;
    void updateDofUnknownsDictionary(DofManager *dman, TimeStep *tStep) override;

    int giveCurrentNumberOfIterations() override { return currentIterations; }

protected:
    /**
     * Builds the vector of giveUnknownComponent(mode, tStep) for the free dofs (VM_Total at a time between the steps,
     * VM_TotalIntrinsic), if a batch evaluates op, for the evaluation that follows: giveFreeUnknownVector returns it
     * until releaseFreeUnknowns. Called outside parallel regions, so the vector does not change while the threads of
     * the evaluation read it.
     */
    void prepareFreeUnknowns(ValueModeType mode, TimeStep *tStep, BatchOperation op);
    /// Ends the validity of the vectors of prepareFreeUnknowns.
    void releaseFreeUnknowns() { this->nprepared = 0; }
    void updateInternalState(TimeStep *tStep) override;
    void applyIC(TimeStep *tStep) override;
    void createPreviousSolutionInDofUnknownsDictionary(TimeStep *tStep);
    void assembleAlgorithmicPartOfRhs(FloatArray &rhs, const UnknownNumberingScheme &s, TimeStep *tStep) override;
};
} // end namespace oofem
#endif // nltransienttransportproblem_h
