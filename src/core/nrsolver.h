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


#ifndef nrsolver_h
#define nrsolver_h

#include <set>
#include <vector>

#include "sparselinsystemnm.h"
#include "sparsenonlinsystemnm.h"
#include "sparsemtrx.h"
#include "floatarray.h"
#include "linesearch.h"
#include "convergedreason.h"
#include "exportmodule.h"

#include <memory>
#include <map>

///@name Input fields for NRSolver
//@{
#define _IFT_NRSolver_Name "nrsolver"
#define _IFT_NRSolver_maxiter "maxiter"
#define _IFT_NRSolver_miniterations "miniter"
#define _IFT_NRSolver_minsteplength "minsteplength"
#define _IFT_NRSolver_manrmsteps "manrmsteps"
#define _IFT_NRSolver_lstype "lstype"
#define _IFT_NRSolver_ddm "ddm"
#define _IFT_NRSolver_ddv "ddv"
#define _IFT_NRSolver_ddfunc "ddltf"
#define _IFT_NRSolver_linesearch "linesearch"
#define _IFT_NRSolver_rtolv "rtolv"
#define _IFT_NRSolver_atolv "atolv"
#define _IFT_NRSolver_rtolf "rtolf"
#define _IFT_NRSolver_atolf "atolf"
#define _IFT_NRSolver_rtold "rtold"
#define _IFT_NRSolver_atold "atold"
#define _IFT_NRSolver_calcstiffbeforeres "calcstiffbeforeres"
#define _IFT_NRSolver_constrainedNRalpha "constrainednralpha"
#define _IFT_NRSolver_constrainedNRminiter "constrainednrminiter"
#define _IFT_NRSolver_maxinc "maxinc"
#define _IFT_NRSolver_forceScale "forcescale"
#define _IFT_NRSolver_forceScaleDofs "forcescaledofs"
#define _IFT_NRSolver_solutionDependentExternalForces "soldepextforces"
#define _IFT_NRSolver_ewForcing "ewforcing" ///< Inexact Newton with Eisenstat-Walker forcing terms (nonzero: on)
#define _IFT_NRSolver_ewEtaMax "ewetamax" ///< Largest forcing term (default 1e-2)
#define _IFT_NRSolver_ewGamma "ewgamma" ///< Factor of the forcing terms (default 0.9)
#define _IFT_NRSolver_ewAlpha "ewalpha" ///< Exponent of the residual ratio in the forcing terms (default 2)
//@}

namespace oofem {
#ifdef __PETSC_MODULE
class PetscSparseMtrx;
#endif
class Domain;
class EngngModel;

/**
 * This class implements Newton-Raphson Method, derived from abstract NumericalMethod class
 * for solving non-linear problems.
 * Except the traditional load control, it also provides direct displacement control without
 * requiring BC applied,
 * so that the equation renumbering is not required when combining arc-length and Newton-Raphson
 * solvers within a simulation.
 *
 * The direct displacement control is achieved by adding a large number alpha to the corresponding
 * diagonal member of K and replacing the right-hand side by alpha*prescribed_value.
 * If alpha is very much larger than other stiffness coefficients then this alteration
 * effectively replaces the corresponding equation by
 * alpha*unknown_value = alpha*prescribed_value
 * that is, the required condition, but the whole system remains symmetric and minimal
 * changes are necessary in the computational sequence.
 * The above artifice has been introduced by Payne and Irons.
 */
class OOFEM_EXPORT NRSolver : public SparseNonLinearSystemNM
{
protected:
    enum nrsolver_ModeType { nrsolverModifiedNRM, nrsolverFullNRM, nrsolverAccelNRM };

    int nsmax, minIterations;
    double minStepLength;
    nrsolver_ModeType NR_Mode, NR_OldMode;
    int NR_ModeTick;
    int MANRMSteps;
    /// The variant of Newton-Raphson (modified by default) was reported in the log.
    bool variantReported = false;
    /// The hint on the force errors of the DOF groups without load was reported in the log.
    bool unloadedGroupsHintReported = false;
    /// The DOF groups whose force error did not converge in the last check.
    IntArray unconvergedForceGroups;
    /// Whether they all had no external load and a residual small against the force level of the problem.
    bool unconvergedGroupsUnloaded = false;
    /// Logs, once, that the step failed with only DOF groups without external load unconverged in force, and the remedies.
    void reportUnloadedGroupsHint();

    /// linear system solver
    std :: unique_ptr< SparseLinearSystemNM >linSolver;
    /// linear system solver ID
    LinSystSolverType solverType;
    /// sparse matrix version, used to control constrains application to stiffness
    SparseMtrx :: SparseMtrxVersionType smConstraintVersion;
    /// Number of the dofs under direct displacement control held by this partition (entries of prescribedEqs).
    int numberOfPrescribedDofs;
    /**
     * Flag indicating that some dofs are controlled under displacement control (given in the input, the same in
     * all partitions). In parallel mode, numberOfPrescribedDofs is local (related to specific partition)
     * so its zero value does not mean that there are no prescribed dofs on other partitions.
     */
    bool prescribedDofsFlag;

    /// Array of pairs identifying prescribed dofs (node, dof)
    IntArray prescribedDofs;
    /// Array of prescribed values
    FloatArray prescribedDofsValues;
    /// Load Time Function of prescribed values
    int prescribedDisplacementTF;
    /// Equations of the dofs under direct displacement control held by this partition, in the order of the input.
    IntArray prescribedEqs;
    /// Prescribed values of the entries of prescribedEqs.
    FloatArray prescribedEqsValues;
    /// Index of each entry of prescribedEqs in the input (pair number in prescribedDofs).
    IntArray prescribedEqsEntry;
    /**
     * Equations of all dofs under direct displacement control that this partition holds, the mirrors of dof managers
     * of other partitions (element cut) included: the line search keeps the prescribed part of the correction exact
     * there, so that a cut element gets the same displacements in all partitions holding it.
     */
    IntArray lineSearchPrescribedEqs;
    /// Flag indicating that prescribedEqs were initialized
    bool prescribedEqsInitFlag;
    /// Computed reactions. They are stored in order to print them in printState method.
    FloatArray lastReactions;
    /// Flag indicating whether to use line-search
    bool lsFlag;
    /// Line search solver
    std :: unique_ptr< LineSearchNM >linesearchSolver;
    /// Flag indicating if the stiffness should be evaluated before the residual in the first iteration.
    bool mCalcStiffBeforeRes;
    /// Whether the next solve may use the matrix it is given as its first tangent (see setFirstTangentCurrent).
    bool firstTangentCurrent = false;
    /// Flag indicating whether to use constrained Newton
    bool constrainedNRFlag;
    /// Scale factor for dX, dX_new = alpha * dX
    double constrainedNRalpha;
    /// Minimum number of iterations before constraint is activated
    int constrainedNRminiter;

    /// Relative unbalanced force tolerance for each group
    FloatArray rtolf;
    /// Relative iterative displacement change tolerance for each group
    FloatArray rtold;
    
    /// Absolute unbalanced force tolerance for each group
    FloatArray atolf;
    /// Absolute iterative displacement change tolerance for each group
    FloatArray atold;

    ///@todo This doesn't check units, it is nonsense and must be corrected / Mikael
    FloatArray forceErrVec;
    FloatArray forceErrVecOld;

    /// Solution dependent external forces - updating then each NR iteration
    bool solutionDependentExternalForcesFlag;



    /// Optional user supplied scale of forces used in convergence check.
    std :: map< int, double >dg_forceScale;

    double maxIncAllowed;

    /**
     * Inexact Newton with the forcing terms of Eisenstat and Walker (SIAM J. Sci. Comput. 17, 1996, choice 2):
     * the linear system of iteration k is solved to the relative residual
     * @f$ \eta_k = \min(\eta_{max}, \gamma (\Vert r_k \Vert / \Vert r_{k-1} \Vert)^\alpha) @f$, by iterative
     * solvers that support it (SparseLinearSystemNM::setRelativeTolerance); their own tolerance stays the lower
     * bound. The first iteration of a step uses @f$ \eta_{max} @f$.
     */
    bool ewForcing = false;
    /// Largest forcing term.
    double ewEtaMax = 1.e-2;
    /// Factor of the forcing term.
    double ewGamma = 0.9;
    /// Exponent of the residual ratio in the forcing term.
    double ewAlpha = 2.0;

    /// Data of the last iteration, filled by checkConvergence and passed to export modules.
    SolverIterationInfo iterInfo;
public:
    NRSolver(Domain *d, EngngModel *m);
    virtual ~NRSolver();

    // Overloaded methods:
    ConvergedReason solve(SparseMtrx &k, FloatArray &R, FloatArray *R0,
                    FloatArray &X, FloatArray &dX, FloatArray &F,
                    const FloatArray &internalForcesEBENorm, double &l, referenceLoadInputModeType rlm,
                    int &nite, TimeStep *) override;
    void printState(FILE *outputStream) override;

    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;
    const char *giveClassName() const override { return "NRSolver"; }
    virtual const char *giveInputRecordName() const { return _IFT_NRSolver_Name; }

    void setDomain(Domain *d) override {
        this->domain = d;
        if ( linSolver ) {
            linSolver->setDomain(d);
        }
        if ( linesearchSolver ) {
            linesearchSolver->setDomain(d);
        }
    }
    void reinitialize() override {
        if ( linSolver ) {
            linSolver->reinitialize();
        }
    }

    SparseLinearSystemNM *giveLinearSolver() override;
    /**
     * Declares that the matrix passed to the next solve is the tangent at the state the solve starts from (the
     * engineering model assembled it for this step, at the same material state, and its value does not depend on
     * the displacements), possibly factorized already by the linear solver: the solve then skips its assembly of the
     * tangent before the first residual (see calcstiffbeforeres), saving an assembly and a factorization. Valid for
     * the next solve only; ignored when the tangent is evaluated after the residual (calcstiffbeforeres 0) or the
     * solver adds constraints to the matrix (ddm).
     */
    void setFirstTangentCurrent() { this->firstTangentCurrent = true; }

protected:
    /// Constructs and returns a line search solver.
    LineSearchNM *giveLineSearchSolver();

    /// Initiates prescribed equations
    void initPrescribedEqs();
#ifdef __PETSC_MODULE
    /**
     * Row of a dof under direct displacement control in a PETSc matrix, and its index in the local part of a PETSc
     * vector of the same layout (e.g. the diagonal of the matrix).
     * @param k PETSc matrix.
     * @param eq Local equation number of the dof.
     * @param[out] local Index of the row in the local part of a global vector, if this partition owns the row.
     * @return The 0-based global row, or -1 if another partition owns it.
     */
    int givePetscRow(PetscSparseMtrx &k, int eq, int &local) const;
#endif
    void applyConstraintsToStiffness(SparseMtrx &k);
    void applyConstraintsToLoadIncrement(int nite, const SparseMtrx &k, FloatArray &R,
                                         referenceLoadInputModeType rlm, TimeStep *tStep);

    /**
     * Determines whether or not the solution has reached convergence.
     * @return True if solution has converged, otherwise false.
     */
    bool checkConvergence(FloatArray &RT, FloatArray &F, FloatArray &rhs, FloatArray &ddX, FloatArray &X,
                          double RRT, const FloatArray &internalForcesEBENorm, int nite, bool &errorOutOfRange);
};
} // end namespace oofem
#endif // nrsolver_h
