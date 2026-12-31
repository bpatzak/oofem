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

#include "nrsolver.h"
#include "verbose.h"
#include "timestep.h"
#include "mathfem.h"
// includes for ddc - not very clean (NumMethod knows what is "node" and "dof")
#include "node.h"
#include "element.h"
#include "generalboundarycondition.h"
#include "dof.h"
#include "function.h"
#include "linesearch.h"
#include "classfactory.h"
#include "exportmodulemanager.h"
#include "engngm.h"
#include "parallelcontext.h"
#ifdef __MPI_PARALLEL_MODE
// parallelordering.C is compiled in parallel builds only: MSVC emits the vtables of these exported classes wherever
// their definition is seen, and a serial build would not link
 #include "parallelordering.h"
#endif
#include "unknownnumberingscheme.h"
#include "convergenceexception.h"
#include "perfscope.h"

#ifdef __PETSC_MODULE
 #include "petscsolver.h"
 #include "petscsparsemtrx.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>

namespace oofem {
#define nrsolver_ERROR_NORM_SMALL_NUM 1.e-6
#define NRSOLVER_MAX_REL_ERROR_BOUND 1.e20
#define NRSOLVER_MAX_RESTARTS 4
#define NRSOLVER_RESET_STEP_REDUCE 0.25
#define NRSOLVER_DEFAULT_NRM_TICKS 10

REGISTER_SparseNonLinearSystemNM(NRSolver)

NRSolver :: NRSolver(Domain *d, EngngModel *m) :
    SparseNonLinearSystemNM(d, m), prescribedDofs(), prescribedDofsValues()
{
    //
    // constructor
    //
    nsmax = 60;     // default maximum number of sweeps allowed
    deltaL = 1.0;
    NR_Mode = NR_OldMode = nrsolverModifiedNRM;
    NR_ModeTick = -1; // do not switch to calm_NR_OldMode
    MANRMSteps = 0;
    numberOfPrescribedDofs = 0;
    prescribedDofsFlag = false;
    prescribedEqsInitFlag = false;
    prescribedDisplacementTF = 0;
    lsFlag = 0; // no line-search

    constrainedNRFlag = false;
    this->forceErrVecOld.resize(0);
    this->forceErrVec.resize(0);
    constrainedNRalpha = 0.5; // default

    smConstraintVersion = 0;
    mCalcStiffBeforeRes = true;

    maxIncAllowed = 1.0e20;
}


NRSolver :: ~NRSolver()
{}


void
NRSolver :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    SparseNonLinearSystemNM :: initializeFrom(ir);

    // Choosing a big "enough" number. (Alternative: Force input of maxinter)
    nsmax = ( int ) 1e8;
    IR_GIVE_OPTIONAL_FIELD(ir, nsmax, _IFT_NRSolver_maxiter);
    if ( nsmax < 0 ) {
        OOFEM_ERROR("nsmax < 0");
    }

    minIterations = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, minIterations, _IFT_NRSolver_miniterations);

    minStepLength = 0.0;
    IR_GIVE_OPTIONAL_FIELD(ir, minStepLength, _IFT_NRSolver_minsteplength);

    // read if MANRM method is used
    MANRMSteps = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, MANRMSteps, _IFT_NRSolver_manrmsteps);
    if ( MANRMSteps > 0 ) {
        NR_Mode = NR_OldMode = nrsolverAccelNRM;
    } else {
        NR_Mode = nrsolverModifiedNRM;
    }

    int _val = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, _val, _IFT_NRSolver_lstype);
    solverType = ( LinSystSolverType ) _val;
    this->giveLinearSolver()->initializeFrom(ir); // make sure that linear solver is initialized from it as well

    // read relative error tolerances of the solver
    // if rtolv provided set to this tolerance both rtolf and rtold
    rtolf.resize(1);
    rtolf.at(1) = 1.e-3; // Default relative tolerance for force.
    rtold.resize(1);
    rtold.at(1) = 0.0;   //= Vec1(0.0);   // Default relative tolerance for displacement (off).
    IR_GIVE_OPTIONAL_FIELD(ir, rtolf.at(1), _IFT_NRSolver_rtolv);
    IR_GIVE_OPTIONAL_FIELD(ir, rtold.at(1), _IFT_NRSolver_rtolv);

    // read optional force and displacement tolerances
    IR_GIVE_OPTIONAL_FIELD(ir, rtolf.at(1), _IFT_NRSolver_rtolf);
    IR_GIVE_OPTIONAL_FIELD(ir, rtold.at(1), _IFT_NRSolver_rtold);

    atolf.resize(1); atolf.at(1) = 0.0; // Default absolute tolerance for force (off).
    atold.resize(1); atold.at(1) = 0.0; // Default absolute tolerance for displacement (off).
    IR_GIVE_OPTIONAL_FIELD(ir, atolf.at(1), _IFT_NRSolver_atolv);
    IR_GIVE_OPTIONAL_FIELD(ir, atold.at(1), _IFT_NRSolver_atolv);

    // read optional force and displacement tolerances
    IR_GIVE_OPTIONAL_FIELD(ir, atolf.at(1), _IFT_NRSolver_atolf);
    IR_GIVE_OPTIONAL_FIELD(ir, atold.at(1), _IFT_NRSolver_atold);

    prescribedDofs.clear();
    IR_GIVE_OPTIONAL_FIELD(ir, prescribedDofs, _IFT_NRSolver_ddm);
    prescribedDofsValues.clear();
    IR_GIVE_OPTIONAL_FIELD(ir, prescribedDofsValues, _IFT_NRSolver_ddv);
    prescribedDisplacementTF = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, prescribedDisplacementTF, _IFT_NRSolver_ddfunc);

    numberOfPrescribedDofs = prescribedDofs.giveSize() / 2;
    if ( numberOfPrescribedDofs != prescribedDofsValues.giveSize() ) {
        OOFEM_ERROR("direct displacement mask size mismatch");
    }
    // collected again with these dofs and values (e.g. read again for a new metastep); none if no ddm is given
    prescribedEqsInitFlag = false;
    prescribedEqs.clear();
    prescribedEqsValues.clear();
    prescribedEqsEntry.clear();
    lineSearchPrescribedEqs.clear();
    lastReactions.clear();

    if ( numberOfPrescribedDofs ) {
        prescribedDofsFlag = true;
    } else {
        prescribedDofsFlag = false;
    }

    this->lsFlag = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, lsFlag, _IFT_NRSolver_linesearch);

    if ( this->lsFlag ) {
        this->giveLineSearchSolver()->initializeFrom(ir);
    }

    int calcStiffBeforeResFlag = 1;
    IR_GIVE_OPTIONAL_FIELD(ir, calcStiffBeforeResFlag, _IFT_NRSolver_calcstiffbeforeres);
    if ( calcStiffBeforeResFlag == 0 ) {
        mCalcStiffBeforeRes = false;
    }

    solutionDependentExternalForcesFlag = ir->hasField(_IFT_NRSolver_solutionDependentExternalForces);


    this->constrainedNRminiter = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->constrainedNRminiter, _IFT_NRSolver_constrainedNRminiter);
    this->constrainedNRFlag = this->constrainedNRminiter != 0;


    IR_GIVE_OPTIONAL_FIELD(ir, this->maxIncAllowed, _IFT_NRSolver_maxinc);

    int ew = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, ew, _IFT_NRSolver_ewForcing);
    this->ewForcing = ew != 0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->ewEtaMax, _IFT_NRSolver_ewEtaMax);
    IR_GIVE_OPTIONAL_FIELD(ir, this->ewGamma, _IFT_NRSolver_ewGamma);
    IR_GIVE_OPTIONAL_FIELD(ir, this->ewAlpha, _IFT_NRSolver_ewAlpha);
    if ( this->ewForcing ) {
        if ( this->ewEtaMax <= 0.0 || this->ewEtaMax >= 1.0 || this->ewGamma <= 0.0 || this->ewGamma > 1.0 ||
             this->ewAlpha <= 1.0 || this->ewAlpha > 2.0 ) {
            throw ValueInputException(ir, _IFT_NRSolver_ewForcing,
                                      "forcing terms need 0 < ewetamax < 1, 0 < ewgamma <= 1, 1 < ewalpha <= 2");
        }
        if ( !this->giveLinearSolver()->setRelativeTolerance(0.0) ) {
            OOFEM_WARNING("ewforcing: the tolerance of the linear solver %s cannot be set, solves stay exact",
                          this->giveLinearSolver()->giveClassName() );
        }
    }

    dg_forceScale.clear();
    if ( ir->hasField(_IFT_NRSolver_forceScale) ) {
        IntArray dofs;
        FloatArray forces;
        IR_GIVE_FIELD(ir, forces, _IFT_NRSolver_forceScale);
        IR_GIVE_FIELD(ir, dofs, _IFT_NRSolver_forceScaleDofs);
        for ( int i = 0; i < dofs.giveSize(); ++i ) {
            dg_forceScale [ dofs [ i ] ] = forces [ i ];
        }
    }

}


ConvergedReason
NRSolver :: solve(SparseMtrx &k, FloatArray &R, FloatArray *R0,
                  FloatArray &X, FloatArray &dX, FloatArray &F,
                  const FloatArray &internalForcesEBENorm, double &l, referenceLoadInputModeType rlm,
                  int &nite, TimeStep *tStep)
//
// this function solve the problem of the unbalanced equilibrium
// using NR scheme
//
//
{
    // timing of the whole nonlinear solution of the step (see perfscope.h)
    OOFEM_PERF_SCOPE("nr.solve");
    // residual, iteration increment of solution, total external force
    FloatArray rhs, ddX, RT;
    double RRT;
    int neq = X.giveSize();
    bool converged, errorOutOfRangeFlag;
    ParallelContext *parallel_context = engngModel->giveParallelContext( this->domain->giveNumber() );

    // the variant of the method, once: modified Newton-Raphson (the default) keeps the matrix of the start of the
    // step, which may converge slowly or diverge on strongly nonlinear problems
    if ( !variantReported && engngModel->giveProblemScale() == macroScale ) {
        variantReported = true;
        if ( NR_Mode == nrsolverModifiedNRM ) {
            OOFEM_LOG_INFO("NRSolver: modified Newton-Raphson, the matrix of the start of each step (manrmsteps 1: full Newton-Raphson)\n");
        } else if ( NR_Mode == nrsolverAccelNRM && MANRMSteps == 1 ) {
            OOFEM_LOG_INFO("NRSolver: full Newton-Raphson, the matrix updated in every iteration\n");
        } else if ( NR_Mode == nrsolverAccelNRM ) {
            OOFEM_LOG_INFO("NRSolver: Newton-Raphson with the matrix updated every %d iterations\n", MANRMSteps);
        }
    }

    if ( engngModel->giveProblemScale() == macroScale ) {
        OOFEM_LOG_INFO("NRSolver: Iteration");
        if ( rtolf.at(1) > 0.0 ) {
            OOFEM_LOG_INFO(" ForceError");
        }
        if ( rtold.at(1) > 0.0 ) {
            OOFEM_LOG_INFO(" DisplError");
        }
        if ( atolf.at(1) > 0.0 ) {
            OOFEM_LOG_INFO(" AbsForceError");
        }
        if ( atold.at(1) > 0.0 ) {
            OOFEM_LOG_INFO(" AbsDisplError");
        }
        OOFEM_LOG_INFO("\n----------------------------------------------------------------------------\n");
    }

    l = 1.0;

    ConvergedReason status = CR_UNKNOWN;
    this->giveLinearSolver();

    // compute total load R = R+R0
    RT = R;
    if ( R0 ) {
        RT.add(* R0);
    }

    RRT = parallel_context->localNorm(RT);
    RRT *= RRT;

    ddX.resize(neq);
    ddX.zero();

    // Fetch the matrix before evaluating internal forces.
    // This is intentional, since its a simple way to drastically increase convergence for nonlinear problems.
    // (This old tangent is just used)
    // This improves convergence for many nonlinear problems, but not all. It may actually
    // cause divergence for some nonlinear problems. Therefore a flag is used to determine if
    // the stiffness should be evaluated before the residual (default yes). /ES

    // the matrix given may be the current tangent already (see setFirstTangentCurrent), for this solve only
    const bool reuseTangent = this->firstTangentCurrent && mCalcStiffBeforeRes && !this->prescribedDofsFlag;
    this->firstTangentCurrent = false;
    if ( !reuseTangent ) {
        OOFEM_PERF_SCOPE("nr.tangent");
        engngModel->updateComponent(tStep, NonLinearLhs, domain);
    }
    if ( this->prescribedDofsFlag ) {
        if ( !prescribedEqsInitFlag ) {
            this->initPrescribedEqs();
        }
        applyConstraintsToStiffness(k);
    }

    // forcing terms (ewForcing): residual norm and forcing term of the previous iteration of this step; the
    // solver's own tolerance is restored when the step ends, also by an exception
    double ewPrevNorm = 0.0, ewPrevEta = 0.0;
    struct RelativeToleranceReset {
        SparseLinearSystemNM *solver;
        bool active;
        ~RelativeToleranceReset() { if ( active ) { solver->setRelativeTolerance(0.0); } }
    } relativeToleranceReset { linSolver.get(), this->ewForcing };

    nite = 0;
    for ( nite = 0; ; ++nite ) {
        // Compute the residual
        engngModel->initForNewIteration(domain, tStep, nite, X);
        {
            // internal forces = constitutive evaluation in all integration points
            OOFEM_PERF_SCOPE("nr.internal");
            engngModel->updateComponent(tStep, InternalRhs, domain);
        }
        rhs.beDifferenceOf(RT, F);

        if ( this->prescribedDofsFlag ) {
            this->applyConstraintsToLoadIncrement(nite, k, rhs, rlm, tStep);
        }

        // convergence check
        converged = this->checkConvergence(RT, F, rhs, ddX, X, RRT, internalForcesEBENorm, nite, errorOutOfRangeFlag);

        if ( errorOutOfRangeFlag ) {
            status = CR_DIVERGED_TOL;
        } else if ( converged && ( nite >= minIterations ) ) {
            status = CR_CONVERGED;
        } else if ( nite >= nsmax ) {
            status = CR_DIVERGED_ITS;
        }

        // Report the iteration to export modules (e.g. live progress monitoring).
        // This has to happen before the divergence exceptions below are thrown,
        // otherwise the terminating iteration of a failed attempt would never be reported.
        this->iterInfo.iteration = nite;
        this->iterInfo.status = status;
        engngModel->giveExportModuleManager()->doIterationOutput(tStep, this->iterInfo);

        if ( status == CR_DIVERGED_TOL ) {
            throw ConvergenceException( "Divergence reached after iterations" );
        } else if ( status == CR_DIVERGED_ITS ) {
            this->reportUnloadedGroupsHint();
            throw ConvergenceException( "Maximum number of iterations reached without convergence" );
        } else if ( status == CR_CONVERGED ) {
            break;
        }

        if ( nite > 0 || !mCalcStiffBeforeRes ) {
            if ( ( NR_Mode == nrsolverFullNRM ) || ( ( NR_Mode == nrsolverAccelNRM ) && ( nite % MANRMSteps == 0 ) ) ) {
                {
                    OOFEM_PERF_SCOPE("nr.tangent");
                    engngModel->updateComponent(tStep, NonLinearLhs, domain);
                }
                applyConstraintsToStiffness(k);
            }
        }

        if ( ( nite == 0 ) && ( deltaL < 1.0 ) ) { // deltaL < 1 means no increment applied, only equilibrate current state
            rhs.zero();
            R.zero();
            ddX = rhs;
        } else {
            //            if ( engngModel->giveProblemScale() == macroScale ) {
            //              k.writeToFile("k.txt");
            //            }

            if ( this->ewForcing ) {
                const double rNorm = parallel_context->localNorm(rhs);
                double eta = this->ewEtaMax;
                if ( ewPrevNorm > 0.0 ) {
                    eta = this->ewGamma * std::pow(rNorm / ewPrevNorm, this->ewAlpha);
                    // safeguard against tightening too fast after a loose solve
                    const double etaPrev = this->ewGamma * std::pow(ewPrevEta, this->ewAlpha);
                    if ( etaPrev > 0.1 ) {
                        eta = std::max(eta, etaPrev);
                    }
                    eta = std::min(eta, this->ewEtaMax);
                }
                ewPrevNorm = rNorm;
                ewPrevEta = eta;
                linSolver->setRelativeTolerance(eta);
                OOFEM_LOG_DEBUG("NRSolver: forcing term %e\n", eta);
            }
            OOFEM_PERF_SCOPE("nr.linsolve");
            linSolver->solve(k, rhs, ddX);
        }

        //
        // update solution
        //
        if ( this->lsFlag ) {
            // The energy line search is applied to every Newton correction.
            // The first correction is often the most important one to damp
            // when contact activates within a load step.
            LineSearchNM :: LS_status LSstatus;
            double eta;
            this->giveLineSearchSolver()->solve(X, ddX, F, R, R0, lineSearchPrescribedEqs, 1.0, eta, LSstatus, tStep);
            if (LSstatus == LineSearchNM::ls_failed) {
                throw ConvergenceException(
                    "No admissible line-search correction; requesting time-step reduction");
            }
        } else if ( this->constrainedNRFlag && ( nite > this->constrainedNRminiter ) ) {
            ///@todo This doesn't check units, it is nonsense and must be corrected / Mikael
            if ( this->forceErrVec.computeSquaredNorm() > this->forceErrVecOld.computeSquaredNorm() ) {
                OOFEM_LOG_INFO("Constraining increment to be %e times full increment...\n", this->constrainedNRalpha);
                ddX.times(this->constrainedNRalpha);
            }
            //this->giveConstrainedNRSolver()->solve(X, & ddX, this->forceErrVec, this->forceErrVecOld, status, tStep);
        }


        /////////////////////////////////////////

        double maxInc = 0.0;
        for ( double inc : ddX ) {
            if ( fabs(inc) > maxInc ) {
                maxInc = fabs(inc);
            }
        }

        if ( maxInc > maxIncAllowed ) {
            if ( engngModel->giveProblemScale() == macroScale ) {
                printf("Restricting increment. maxInc: %e\n", maxInc);
            }
            ddX.times(maxIncAllowed / maxInc);
        }

        /////////////////////////////////////////


        X.add(ddX);
        dX.add(ddX);

        if ( solutionDependentExternalForcesFlag ) {
            engngModel->updateComponent(tStep, ExternalRhs, domain);
            RT = R;
            if ( R0 ) {
                RT.add(* R0);
            }
        }



        tStep->incrementStateCounter(); // update solution state counter
        tStep->incrementSubStepNumber();

        engngModel->giveExportModuleManager()->doOutput(tStep, true);
    }

    // Modify Load vector to include "quasi reaction"
    if ( R0 ) {
        for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
            R.at( prescribedEqs.at(i) ) = F.at( prescribedEqs.at(i) ) - R0->at( prescribedEqs.at(i) ) - R.at( prescribedEqs.at(i) );
        }
    } else {
        for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
            R.at( prescribedEqs.at(i) ) = F.at( prescribedEqs.at(i) ) - R.at( prescribedEqs.at(i) );
        }
    }

    this->lastReactions.resize(numberOfPrescribedDofs);

#ifdef VERBOSE
    if ( numberOfPrescribedDofs ) {
        // print quasi reactions if direct displacement control used
        OOFEM_LOG_INFO("\n");
        OOFEM_LOG_INFO("NRSolver:     Quasi reaction table                                 \n");
        OOFEM_LOG_INFO("NRSolver:     Node            Dof             Displacement    Force\n");
        double reaction;
        for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
            reaction = R.at( prescribedEqs.at(i) );
            if ( R0 ) {
                reaction += R0->at( prescribedEqs.at(i) );
            }
            lastReactions.at(i) = reaction;
            int entry = prescribedEqsEntry.at(i);
            OOFEM_LOG_INFO("NRSolver:     %-15d %-15d %-+15.5e %-+15.5e\n", prescribedDofs.at(2 * entry - 1), prescribedDofs.at(2 * entry),
                           X.at( prescribedEqs.at(i) ), reaction);
        }
        OOFEM_LOG_INFO("\n");
    }
#endif

    return status;
}


SparseLinearSystemNM *
NRSolver :: giveLinearSolver()
{
    if ( linSolver ) {
        if ( linSolver->giveLinSystSolverType() == solverType ) {
            return linSolver.get();
        }
    }

    linSolver = classFactory.createSparseLinSolver(solverType, domain, engngModel);
    if ( !linSolver ) {
        OOFEM_ERROR("linear solver creation failed for lstype %d", solverType);
    }

    return linSolver.get();
}


LineSearchNM *
NRSolver :: giveLineSearchSolver()
{
    if ( !linesearchSolver ) {
        linesearchSolver = std :: make_unique< LineSearchNM >(domain, engngModel);
    }

    return linesearchSolver.get();
}

void
NRSolver :: initPrescribedEqs()
{
    EModelDefaultEquationNumbering dn;
    ParallelContext *parallel_context = engngModel->giveParallelContext( this->domain->giveNumber() );
    const int nentries = prescribedDofs.giveSize() / 2;

    // dof managers by their global numbers (the input numbers); in parallel, only those counted in this partition
    std :: map< int, DofManager * >byGlobalNumber;
    for ( auto &dman : domain->giveDofManagers() ) {
        if ( parallel_context->isLocal( dman.get() ) ) {
            byGlobalNumber [ dman->giveGlobalNumber() ] = dman.get();
        }
    }

    // the entries keep the order of the input, so that each equation gets its own prescribed value
    int count = 0;
    prescribedEqs.resize(nentries);
    prescribedEqsValues.resize(nentries);
    prescribedEqsEntry.resize(nentries);
    FloatArray found(nentries), foundAll;
    found.zero();
    for ( int i = 1; i <= nentries; i++ ) {
        auto it = byGlobalNumber.find( prescribedDofs.at(2 * i - 1) );
        if ( it == byGlobalNumber.end() ) {
            continue; // held by another partition
        }
        found.at(i) = 1.;
        int idofid = prescribedDofs.at(2 * i);
        int eq = it->second->giveDofWithID(idofid)->giveEquationNumber(dn);
        if ( eq == 0 ) {
            OOFEM_ERROR("dof %d of dof manager %d under direct displacement control (ddm) has a boundary condition",
                        idofid, prescribedDofs.at(2 * i - 1) );
        }
        count++;
        prescribedEqs.at(count) = eq;
        prescribedEqsValues.at(count) = prescribedDofsValues.at(i);
        prescribedEqsEntry.at(count) = i;
    }
    prescribedEqs.resizeWithValues(count);
    prescribedEqsValues.resizeWithValues(count);
    prescribedEqsEntry.resizeWithValues(count);

    // the line search mask: the controlled equations held here, the mirrors (remote dof managers) included
    lineSearchPrescribedEqs = prescribedEqs;
    for ( auto &dman : domain->giveDofManagers() ) {
        if ( dman->giveParallelMode() != DofManager_remote ) {
            continue;
        }
        for ( int i = 1; i <= nentries; i++ ) {
            if ( prescribedDofs.at(2 * i - 1) == dman->giveGlobalNumber() ) {
                int eq = dman->giveDofWithID( prescribedDofs.at(2 * i) )->giveEquationNumber(dn);
                if ( eq ) {
                    lineSearchPrescribedEqs.followedBy(eq);
                }
            }
        }
    }

    // every entry must name a dof manager of the model (collective: called by all partitions alike)
    parallel_context->accumulate(found, foundAll);
    for ( int i = 1; i <= nentries; i++ ) {
        if ( foundAll.at(i) == 0. ) {
            OOFEM_ERROR("dof manager %d under direct displacement control (ddm) not found", prescribedDofs.at(2 * i - 1) );
        }
    }

    numberOfPrescribedDofs = count;

    this->prescribedEqsInitFlag = true;
}


#ifdef __PETSC_MODULE
int
NRSolver :: givePetscRow(PetscSparseMtrx &k, int eq, int &local) const
{
 #ifdef __MPI_PARALLEL_MODE
    if ( engngModel->isParallel() ) {
        // local equations are not PETSc rows in parallel: the row is the global number of the equation, and only the
        // partition owning it (Natural2LocalOrdering) holds its diagonal value
        ParallelContext *pc = engngModel->giveParallelContext( domain->giveNumber() );
        local = -1;
        if ( !pc->giveN2Lmap()->giveNewEq(eq) ) {
            return -1;
        }
        int row = pc->giveN2Gmap()->giveNewEq(eq);
        PetscInt rstart, rend;
        MatGetOwnershipRange(* k.giveMtrx(), & rstart, & rend);
        if ( row < rstart || row >= rend ) {
            OOFEM_ERROR("row %d of equation %d is not owned by this partition (%d-%d)", row, eq, (int)rstart, (int)rend);
        }
        local = row - (int)rstart;
        return row;
    }
 #endif
    local = eq - 1;
    return eq - 1;
}
#endif


void
NRSolver :: applyConstraintsToStiffness(SparseMtrx &k)
{
    if ( this->smConstraintVersion == k.giveVersion() ) {
        return;
    }

#ifdef __PETSC_MODULE
    PetscSparseMtrx *lhs = dynamic_cast< PetscSparseMtrx * >(& k);
    if ( lhs ) {
        Vec diag;
        PetscScalar *ptr;
        int eq;

        lhs->createVecGlobal(& diag);
        MatGetDiagonal(* lhs->giveMtrx(), diag);
        VecGetArray(diag, & ptr);
        for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
            // the row in the PETSc matrix, set by the partition owning it only (the diagonal is local there)
            int local;
            eq = this->givePetscRow(* lhs, prescribedEqs.at(i), local);
            if ( eq >= 0 ) {
                MatSetValue(* ( lhs->giveMtrx() ), eq, eq, ptr [ local ] * 1.e6, INSERT_VALUES);
            }
        }

        // collective: all partitions get here, whatever the number of their controlled dofs
        MatAssemblyBegin(* lhs->giveMtrx(), MAT_FINAL_ASSEMBLY);
        MatAssemblyEnd(* lhs->giveMtrx(), MAT_FINAL_ASSEMBLY);
        VecRestoreArray(diag, & ptr);
        VecDestroy(& diag);
        if ( prescribedDofsFlag ) {
            this->smConstraintVersion = k.giveVersion();
        }

        return;
    }

#endif // __PETSC_MODULE
    for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
        k.at( prescribedEqs.at(i), prescribedEqs.at(i) ) *= 1.e6;
    }

    if ( prescribedDofsFlag ) {
        this->smConstraintVersion = k.giveVersion();
    }
}


void
NRSolver :: applyConstraintsToLoadIncrement(int nite, const SparseMtrx &k, FloatArray &R,
                                            referenceLoadInputModeType rlm, TimeStep *tStep)
{
    double factor = engngModel->giveDomain(1)->giveFunction(prescribedDisplacementTF)->evaluateAtTime( tStep->giveTargetTime() );
    if ( ( rlm == rlm_total ) && ( !tStep->isTheFirstStep() ) ) {
        //factor -= engngModel->giveDomain(1)->giveFunction(prescribedDisplacementTF)->
        // at(tStep->givePreviousStep()->giveTime()) ;
        factor -= engngModel->giveDomain(1)->giveFunction(prescribedDisplacementTF)->
                  evaluateAtTime( tStep->giveTargetTime() - tStep->giveTimeIncrement() );
    }

    if ( nite == 0 ) {
#if 0
 #ifdef __PETSC_MODULE
        if ( solverType == ST_Petsc ) {
            //Natural2LocalOrdering* n2lpm = engngModel->giveParallelContext(1)->giveN2Lmap();
            //IntArray* map = n2lpm->giveN2Lmap();
            for ( i = 1; i <= prescribedEqs.giveSize(); i++ ) {
                eq = prescribedEqs.at(i);
                R.at(eq) = prescribedEqsValues.at(i) * factor; // local eq
            }

            return;
        }

 #endif
#else
 #ifdef __PETSC_MODULE
        const PetscSparseMtrx *lhs = dynamic_cast< const PetscSparseMtrx * >(& k);
        if ( lhs ) {
            Vec diag;
            PetscScalar *ptr;
            lhs->createVecGlobal(& diag);
            MatGetDiagonal(* ( const_cast< PetscSparseMtrx * >(lhs)->giveMtrx() ), diag);
            VecGetArray(diag, & ptr);

            for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
                int local;
                if ( this->givePetscRow(* const_cast< PetscSparseMtrx * >(lhs), prescribedEqs.at(i), local) >= 0 ) {
                    R.at( prescribedEqs.at(i) ) = ptr [ local ] * prescribedEqsValues.at(i) * factor;
                }
            }

            VecRestoreArray(diag, & ptr);
            VecDestroy(& diag);
            return;
        }
 #endif
#endif
        for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
            int eq = prescribedEqs.at(i);
            R.at(eq) = k.at(eq, eq) * prescribedEqsValues.at(i) * factor;
        }
    } else {
        for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
            R.at( prescribedEqs.at(i) ) = 0.0;
        }
    }
}


void
NRSolver :: printState(FILE *outputStream)
{
#ifdef VERBOSE
    // print quasi reactions if direct displacement control used
    fprintf(outputStream, "\nQuasi reaction table:\n\n");
    fprintf(outputStream, "  node  dof            force\n");
    fprintf(outputStream, "============================\n");
    if ( lastReactions.giveSize() == 0 ) {
        return;
    }

    double reaction;
    for ( int i = 1; i <= numberOfPrescribedDofs; i++ ) {
        reaction = lastReactions.at(i);
        int entry = prescribedEqsEntry.at(i);
        fprintf(outputStream, "%6d  %3d   %+11.5e\n", prescribedDofs.at(2 * entry - 1), prescribedDofs.at(2 * entry), reaction);
    }
    fprintf(outputStream, "============================\n\n");
#endif
}


void
NRSolver :: reportUnloadedGroupsHint()
{
    if ( unloadedGroupsHintReported || unconvergedForceGroups.isEmpty() || !unconvergedGroupsUnloaded ||
         engngModel->giveProblemScale() != macroScale ) {
        return;
    }
    unloadedGroupsHintReported = true;
    std::string groups;
    for ( int dg : unconvergedForceGroups ) {
        groups += " " + DofIDItemToString( ( DofIDItem ) dg );
    }
    OOFEM_LOG_INFO("NRSolver: the force errors of the DOF groups%s did not converge; these groups have no external "
                   "load, so their errors are relative to their internal forces, which may vanish at equilibrium as "
                   "well (the ratio then stays finite), or absolute where those vanish (marked *, then at the level of "
                   "round-off): give an absolute tolerance (atolf) or a characteristic force (forcescale, "
                   "forcescaledofs)\n", groups.c_str() );
}


bool
NRSolver :: checkConvergence(FloatArray &RT, FloatArray &F, FloatArray &rhs,  FloatArray &ddX, FloatArray &X,
                             double RRT, const FloatArray &internalForcesEBENorm,
                             int nite, bool &errorOutOfRange) // NOLINT(readability-function-cognitive-complexity)
{
    double forceErr, dispErr;
    FloatArray dg_forceErr, dg_dispErr, dg_totalLoadLevel, dg_totalDisp;
    bool answer;
    EModelDefaultEquationNumbering dn;
    ParallelContext *parallel_context = engngModel->giveParallelContext( this->domain->giveNumber() );

    /*
     * The force errors are (if possible) evaluated as relative errors.
     * If the norm of applied load vector is zero (one may load by temperature, etc)
     * then the norm of reaction forces is used in relative norm evaluation.
     *
     * Note: This is done only when all dofs are included (nccdg = 0). Not implemented if
     * multiple convergence criteria are used.
     *
     */

    answer = true;
    errorOutOfRange = false;

    // Reset the iteration record passed to export modules; errors not evaluated stay NaN.
    this->iterInfo.dofGroups.clear();
    this->iterInfo.forceErr.clear();
    this->iterInfo.dispErr.clear();
    this->iterInfo.rtolf = rtolf.at(1);
    this->iterInfo.rtold = rtold.at(1);

    // Store the errors associated with the dof groups
    if ( this->constrainedNRFlag ) {
        this->forceErrVecOld = this->forceErrVec; // copy the old values
        this->forceErrVec.resize( internalForcesEBENorm.giveSize() );
        forceErrVec.zero();
        // @todo: this is only for force, not displacement. Should be generalized.
        // @todo: this is only for the no-grouping case. Should be generalized.
    }

    if ( internalForcesEBENorm.giveSize() > 1 ) { // Special treatment when just one norm is given; No grouping
        int nccdg = this->domain->giveMaxDofID();
        // Keeps tracks of which dof IDs are actually in use;
        IntArray idsInUse(nccdg);
        idsInUse.zero();
        // zero error norms per group
        dg_forceErr.resize(nccdg);
        dg_forceErr.zero();
        dg_dispErr.resize(nccdg);
        dg_dispErr.zero();
        dg_totalLoadLevel.resize(nccdg);
        dg_totalLoadLevel.zero();
        dg_totalDisp.resize(nccdg);
        dg_totalDisp.zero();
        // loop over dof managers
        for ( auto &dofman : domain->giveDofManagers() ) {
            if ( !parallel_context->isLocal( dofman.get() ) ) {
                continue;
            }

            // loop over individual dofs
            for ( Dof *dof : *dofman ) {
                if ( !dof->isPrimaryDof() ) {
                    continue;
                }
                int eq = dof->giveEquationNumber(dn);
                int dofid = dof->giveDofID();
                if ( !eq ) {
                    continue;
                }

                dg_forceErr.at(dofid) += rhs.at(eq) * rhs.at(eq);
                dg_dispErr.at(dofid) += ddX.at(eq) * ddX.at(eq);
                dg_totalLoadLevel.at(dofid) += RT.at(eq) * RT.at(eq);
                dg_totalDisp.at(dofid) += X.at(eq) * X.at(eq);
                idsInUse.at(dofid)++;
            } // end loop over DOFs
        } // end loop over dof managers

        // loop over elements and their DOFs
        for ( auto &elem : domain->giveElements() ) {
            if ( elem->giveParallelMode() != Element_local ) {
                continue;
            }

            // loop over element internal Dofs
            for ( int idofman = 1; idofman <= elem->giveNumberOfInternalDofManagers(); idofman++ ) {
                DofManager *dofman = elem->giveInternalDofManager(idofman);
                // loop over individual dofs
                for ( Dof *dof : *dofman ) {
                    if ( !dof->isPrimaryDof() ) {
                        continue;
                    }
                    int eq = dof->giveEquationNumber(dn);
                    int dofid = dof->giveDofID();

                    if ( !eq ) {
                        continue;
                    }

                    dg_forceErr.at(dofid) += rhs.at(eq) * rhs.at(eq);
                    dg_dispErr.at(dofid) += ddX.at(eq) * ddX.at(eq);
                    dg_totalLoadLevel.at(dofid) += RT.at(eq) * RT.at(eq);
                    dg_totalDisp.at(dofid) += X.at(eq) * X.at(eq);
                    idsInUse.at(dofid)++;
                } // end loop over DOFs
            } // end loop over element internal dofmans
        } // end loop over elements

        // loop over boundary conditions and their internal DOFs
        for ( auto &bc : domain->giveBcs() ) {
            // loop over element internal Dofs
            for ( int idofman = 1; idofman <= bc->giveNumberOfInternalDofManagers(); idofman++ ) {
                DofManager *dofman = bc->giveInternalDofManager(idofman);
                // loop over individual dofs
                for ( Dof *dof : *dofman ) {
                    if ( !dof->isPrimaryDof() ) {
                        continue;
                    }
                    int eq = dof->giveEquationNumber(dn);
                    int dofid = dof->giveDofID();

                    if ( !eq ) {
                        continue;
                    }

                    dg_forceErr.at(dofid) += rhs.at(eq) * rhs.at(eq);
                    dg_dispErr.at(dofid) += ddX.at(eq) * ddX.at(eq);
                    dg_totalLoadLevel.at(dofid) += RT.at(eq) * RT.at(eq);
                    dg_totalDisp.at(dofid) += X.at(eq) * X.at(eq);
                    idsInUse.at(dofid)++;
                } // end loop over DOFs
            } // end loop over element internal dofmans
        } // end loop over elements

        // exchange individual partition contributions (simultaneously for all groups)
        FloatArray collectiveErr(nccdg);
        parallel_context->accumulate(dg_forceErr,       collectiveErr);
        dg_forceErr       = collectiveErr;
        parallel_context->accumulate(dg_dispErr,        collectiveErr);
        dg_dispErr        = collectiveErr;
        parallel_context->accumulate(dg_totalLoadLevel, collectiveErr);
        dg_totalLoadLevel = collectiveErr;
        parallel_context->accumulate(dg_totalDisp,      collectiveErr);
        dg_totalDisp      = collectiveErr;
        // the numbers of dofs of the groups too: a partition without dofs of a group must still check it, or the
        // partitions could decide differently whether the step has converged (and wait for each other forever)
        FloatArray localIdsInUse(nccdg), collectiveIdsInUse;
        for ( int dg = 1; dg <= nccdg; dg++ ) {
            localIdsInUse.at(dg) = idsInUse.at(dg);
        }
        parallel_context->accumulate(localIdsInUse, collectiveIdsInUse);
        for ( int dg = 1; dg <= nccdg; dg++ ) {
            idsInUse.at(dg) = (int)std::lround( collectiveIdsInUse.at(dg) );
        }

        if ( engngModel->giveProblemScale() == macroScale ) {
            OOFEM_LOG_INFO("NRSolver: %-5d", nite);
        }

        int maxNumPrintouts = 6;
        int numPrintouts = 0;

        //bool zeroNorm = false;
        // loop over dof groups and check convergence individually
        bool converged_force = true;
        bool converged_disp = true;
        unconvergedForceGroups.clear();
        unconvergedGroupsUnloaded = true;
        // the force level of the problem: the largest reference of the groups in use (for the hint on the groups
        // without load, see reportUnloadedGroupsHint)
        double refMax = 0.;
        int nGroupsInUse = 0;
        for ( int dg = 1; dg <= nccdg; dg++ ) {
            if ( idsInUse.at(dg) ) {
                nGroupsInUse++;
                refMax = std::max( refMax, dg_totalLoadLevel.at(dg) + internalForcesEBENorm.at(dg) );
            }
        }
        for ( int dg = 1; dg <= nccdg; dg++ ) {
            double current_force_err_abs = 0.0;
            double current_disp_err_abs = 0.0;
            bool zeroFNorm = false, zeroDNorm = false;
            // Skips the ones which aren't used in this problem (the residual will be zero for these anyway, but it is annoying to print them all)
            if ( idsInUse.at(dg) == 0 ) {
                continue;
            }

            numPrintouts++;

            // register the group in the iteration record (errors filled in below, if evaluated)
            this->iterInfo.dofGroups.followedBy(dg);
            int igroup = this->iterInfo.dofGroups.giveSize();
            this->iterInfo.forceErr.resizeWithValues(igroup);
            this->iterInfo.forceErr.at(igroup) = std::numeric_limits<double>::quiet_NaN();
            this->iterInfo.dispErr.resizeWithValues(igroup);
            this->iterInfo.dispErr.at(igroup) = std::numeric_limits<double>::quiet_NaN();

            if ( engngModel->giveProblemScale() == macroScale && numPrintouts <= maxNumPrintouts ) {
                OOFEM_LOG_INFO( "  %s:", DofIDItemToString( ( DofIDItem ) dg ).c_str() );
            }

            if ( rtolf.at(1) > 0.0 || atolf.at(1) > 0.0 ) {
                current_force_err_abs = sqrt( dg_forceErr.at(dg) );
                //  compute a relative error norm
                if ( dg_forceScale.find(dg) != dg_forceScale.end() ) {
                    forceErr = sqrt( dg_forceErr.at(dg) / ( dg_totalLoadLevel.at(dg) + internalForcesEBENorm.at(dg) +
                                                            idsInUse.at(dg) * dg_forceScale [ dg ] * dg_forceScale [ dg ] ) );
                } else if ( ( dg_totalLoadLevel.at(dg) + internalForcesEBENorm.at(dg) ) >= nrsolver_ERROR_NORM_SMALL_NUM ) {
                    forceErr = sqrt( dg_forceErr.at(dg) / ( dg_totalLoadLevel.at(dg) + internalForcesEBENorm.at(dg) ) );
                } else {
                    forceErr = current_force_err_abs; // Fallback to absolute error if denominator is too small
                    zeroFNorm = true;
                }

                if ( std::isnan( forceErr ) || forceErr > rtolf.at(1) * NRSOLVER_MAX_REL_ERROR_BOUND ) {
                    errorOutOfRange = true;
                }

                // Check convergence for force
                if ( !( (rtolf.at(1) > 0.0 && forceErr <= rtolf.at(1)) || (atolf.at(1) > 0.0 && current_force_err_abs <= atolf.at(1)) ) ) {
                    converged_force = false;
                    // a group without external load: its error is relative to its internal forces, which may vanish
                    // at equilibrium too, so that the ratio stays finite (see reportUnloadedGroupsHint); only when
                    // its residual is small against the force level of the problem (with other groups in use, no
                    // absolute tolerance and no characteristic force given): otherwise it has genuinely not
                    // converged (e.g. a problem controlled by prescribed displacements, without any load)
                    unconvergedForceGroups.followedBy(dg);
                    const bool stalled = dg_totalLoadLevel.at(dg) == 0.0 && nGroupsInUse > 1 && atolf.at(1) <= 0.0 &&
                                         dg_forceScale.find(dg) == dg_forceScale.end() &&
                                         dg_forceErr.at(dg) <= rtolf.at(1) * rtolf.at(1) * refMax;
                    if ( !stalled ) {
                        unconvergedGroupsUnloaded = false;
                    }
                }

                // Special handling for first iteration
        		if ( (forceErr > 0.0) && (nite == 0) ) { // Only relative force error matters here
		            // if forceError > 0 and first iteration we report no convergence to actually
		            // apply the loading
		            converged_force = false;
	        	}

                if ( engngModel->giveProblemScale() == macroScale  && numPrintouts <= maxNumPrintouts ) {
                    OOFEM_LOG_INFO(zeroFNorm ? " *%.3e" : "  %.3e", forceErr);
                }

                // Store the errors from the current iteration
                if ( this->constrainedNRFlag ) {
                    forceErrVec.at(dg) = forceErr;
                }
                this->iterInfo.forceErr.at(igroup) = forceErr;
            }

            if ( rtold.at(1) > 0.0 || atold.at(1) > 0.0 ) {
                current_disp_err_abs = sqrt( dg_dispErr.at(dg) );
                // compute displacement error
                if ( dg_totalDisp.at(dg) >  nrsolver_ERROR_NORM_SMALL_NUM ) {
                    dispErr = sqrt( dg_dispErr.at(dg) / dg_totalDisp.at(dg) );
                } else {
                    dispErr = current_disp_err_abs; // Fallback to absolute error if denominator is too small
                }
                if ( std::isnan( dispErr ) || dispErr  > rtold.at(1) * NRSOLVER_MAX_REL_ERROR_BOUND ) {
                    errorOutOfRange = true;
                }

                // Check convergence for displacement
                if ( !( (rtold.at(1) > 0.0 && dispErr <= rtold.at(1)) || (atold.at(1) > 0.0 && current_disp_err_abs <= atold.at(1)) ) ) {
                    converged_disp = false;
                }

                if ( engngModel->giveProblemScale() == macroScale  && numPrintouts <= maxNumPrintouts ) {
                    OOFEM_LOG_INFO(zeroDNorm ? " *%.3e" : "  %.3e", dispErr);
                }
                this->iterInfo.dispErr.at(igroup) = dispErr;
            }
        }
        answer = converged_force && converged_disp;

        if ( engngModel->giveProblemScale() == macroScale ) {
            OOFEM_LOG_INFO("\n");
            // @todo: Add logging for absolute errors here.
        }

        //if ( zeroNorm ) OOFEM_WARNING("Had to resort to absolute error measure (marked by *)");
    } else { // No dof grouping
        double dXX, dXdX;

        if ( engngModel->giveProblemScale() == macroScale ) {
            OOFEM_LOG_INFO("NRSolver:     %-15d", nite);
        } else {
            //            OOFEM_LOG_INFO("  NRSolver:     %-15d", nite);
        }


        forceErr = parallel_context->localNorm(rhs);
        forceErr *= forceErr;
        dXX = parallel_context->localNorm(X);
        dXX *= dXX;                                       // Note: Solutions are always total global values (natural distribution makes little sense for the solution)
        dXdX = parallel_context->localNorm(ddX);
        dXdX *= dXdX; // Squared norm of displacement increment

        double forceErr_abs = sqrt(forceErr); // Absolute force error
        double dispErr_abs = sqrt(dXdX);      // Absolute displacement error

        // single group of all dofs: dofGroups stays empty, errors filled in below, if evaluated
        this->iterInfo.forceErr = Vec1( std::numeric_limits<double>::quiet_NaN() );
        this->iterInfo.dispErr = Vec1( std::numeric_limits<double>::quiet_NaN() );

        bool converged_force = false;
        if ( rtolf.at(1) > 0.0 || atolf.at(1) > 0.0 ) {
            // we compute a relative error norm
            if ( ( RRT + internalForcesEBENorm.at(1) ) > nrsolver_ERROR_NORM_SMALL_NUM ) {
                forceErr = sqrt( forceErr / ( RRT + internalForcesEBENorm.at(1) ) );
            } else {
                forceErr = forceErr_abs;   // absolute norm as last resort
            }
            if ( fabs(forceErr) > rtolf.at(1) * NRSOLVER_MAX_REL_ERROR_BOUND ) {
                errorOutOfRange = true;
            }

            if ( (rtolf.at(1) > 0.0 && fabs(forceErr) <= rtolf.at(1)) || (atolf.at(1) > 0.0 && fabs(forceErr_abs) <= atolf.at(1)) ) {
                converged_force = true;
            }

            if ( engngModel->giveProblemScale() == macroScale ) {
                OOFEM_LOG_INFO(" %-15e", forceErr); // Relative force error
                if (atolf.at(1) > 0.0) OOFEM_LOG_INFO(" %-15e", forceErr_abs); // Absolute force error
            }
            
            if ( this->constrainedNRFlag ) {
                // store the errors from the current iteration for use in the next
                forceErrVec.at(1) = forceErr;
            }
            this->iterInfo.forceErr.at(1) = forceErr;
        }

        if ( rtold.at(1) > 0.0 ) {
            bool converged_disp = false;
            // compute displacement error
            // err is relative displacement change
            if ( dXX > nrsolver_ERROR_NORM_SMALL_NUM ) {
                dispErr = sqrt(dXdX / dXX);
            } else {
                dispErr = dispErr_abs;
            }
            if ( fabs(dispErr)  > rtold.at(1) * NRSOLVER_MAX_REL_ERROR_BOUND ) {
                errorOutOfRange = true;
            }

            if ( (rtold.at(1) > 0.0 && fabs(dispErr) <= rtold.at(1)) || (atold.at(1) > 0.0 && fabs(dispErr_abs) <= atold.at(1)) ) {
                converged_disp = true;
            }

            if ( engngModel->giveProblemScale() == macroScale ) {
                OOFEM_LOG_INFO(" %-15e", dispErr); // Relative displacement error
                if (atold.at(1) > 0.0) OOFEM_LOG_INFO(" %-15e", dispErr_abs); // Absolute displacement error
            }
            this->iterInfo.dispErr.at(1) = dispErr;
            answer = converged_force && converged_disp;
        } else {
            answer = converged_force; // Only force convergence was checked
        }

        if ( engngModel->giveProblemScale() == macroScale ) {
            OOFEM_LOG_INFO("\n");
        }
    } // end default case (all dofs contributing)

    return answer;
}
} // end namespace oofem
