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

#include "sm/EngineeringModels/deidynamic.h"
#include "outputwriter.h"
#include "timestep.h"
#include "dofmanager.h"
#include "element.h"
#include "dof.h"
#include "verbose.h"
#include "mathfem.h"
#include "classfactory.h"
#include "unknownnumberingscheme.h"

namespace oofem {
#define ZERO_MASS  1.E-10   // unit dependent !!!!

REGISTER_EngngModel(DEIDynamic);

DEIDynamic :: ~DEIDynamic() { }

NumericalMethod *DEIDynamic :: giveNumericalMethod(MetaStep *mStep)
// only one has reason for DEIDynamic
//     - SolutionOfLinearEquations

{
    return NULL;  // not necessary here - diagonal matrix is used-simple inversion
}


void
DEIDynamic :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    StructuralEngngModel :: initializeFrom(ir);

    IR_GIVE_FIELD(ir, dumpingCoef, _IFT_DEIDynamic_dumpcoef); // C = dumpingCoef * M
    IR_GIVE_FIELD(ir, deltaT, _IFT_DEIDynamic_deltat);
}


double DEIDynamic :: giveUnknownComponent(ValueModeType mode, TimeStep *tStep, Domain *d, Dof *dof)
// returns unknown quantity like displacement, velocity of equation eq in time t
// This function translates this request to numerical method language
{
    int eq = dof->__giveEquationNumber();
#ifdef DEBUG
    if ( eq == 0 ) {
        OOFEM_ERROR("invalid equation number");
    }
#endif

    if ( tStep != this->giveCurrentStep() ) {
        OOFEM_ERROR("unknown time step encountered");
    }

    switch ( mode ) {
    case VM_Total:
        return displacementVector.at(eq);

    case VM_Incremental:
        return previousIncrementOfDisplacementVector.at(eq);

    case VM_Velocity:
        return velocityVector.at(eq);

    case VM_Acceleration:
        return accelerationVector.at(eq);

    default:
        OOFEM_ERROR("Unknown is of undefined ValueModeType for this problem");
    }

    // return 0.0;
}


TimeStep *DEIDynamic :: giveNextStep()
{
    int istep = giveNumberOfFirstStep();
    double totalTime = 0.;
    StateCounterType counter = 1;

    if ( currentStep ) {
        totalTime = currentStep->giveTargetTime() + deltaT;
        istep     = currentStep->giveNumber() + 1;
        counter = currentStep->giveSolutionStateCounter() + 1;
    }

    previousStep = std :: move(currentStep);
    currentStep = std::make_unique<TimeStep>(istep, this, 1, totalTime, deltaT, counter);

    return currentStep.get();
}


void DEIDynamic :: solveYourselfAt(TimeStep *tStep)
{
    // This is an explicit problem: the equations are assembled at the time of the step, and their solution
    // gives the displacements of the next step. Step 0 only sets up the start.
    Domain *domain = this->giveDomain(1);
    int neq = this->giveNumberOfDomainEquations( 1, EModelDefaultEquationNumbering() );

    if ( tStep->giveNumber() == giveNumberOfFirstStep() ) {
#ifdef VERBOSE
        OOFEM_LOG_INFO("Assembling mass matrix\n");
#endif
        int nelem = domain->giveNumberOfElements();
        IntArray loc;
        FloatMatrix charMtrx, charMtrx2, R;
        double maxOm = 0.;

        massMatrix.resize(neq);
        massMatrix.zero();
        EModelDefaultEquationNumbering dn;
        for ( int i = 1; i <= nelem; i++ ) {
            Element *element = domain->giveElement(i);
            element->giveLocationArray(loc, dn);
            element->giveCharacteristicMatrix(charMtrx,  LumpedMassMatrix, tStep);
            element->giveCharacteristicMatrix(charMtrx2, TangentStiffnessMatrix, tStep);
            if ( charMtrx2.isNotEmpty() ) {
              ///@todo This rotation matrix is not flexible enough.. it can only work with full size matrices and doesn't allow for flexibility in the matrixassembler.
              if ( element->giveRotationMatrix(R) ) {
                charMtrx2.rotatedWith(R);
                charMtrx.rotatedWith(R);
              }
            }

#ifdef DEBUG
            if ( loc.giveSize() != charMtrx.giveNumberOfRows() ) {
                OOFEM_ERROR("dimension mismatch");
            }
#endif

            int n = loc.giveSize();

            // The highest eigenfrequency of the element, estimated from the diagonals, limits the time step.
            double maxOmEl = 0.;
            for ( int j = 1; j <= n; j++ ) {
                if ( charMtrx.at(j, j) > ZERO_MASS ) {
                    maxOmEl = max( maxOmEl, charMtrx2.at(j, j) / charMtrx.at(j, j) );
                }
            }

            maxOm = max(maxOm, maxOmEl);

            if (maxOmEl > ZERO_MASS) {
              // update zero mass diagonal entries ; but skip massless elements
              for ( int j = 1; j <= n; j++ ) {
                int jj = loc.at(j);
                if ( ( jj ) && ( charMtrx.at(j, j) <= ZERO_MASS ) ) {
                  charMtrx.at(j, j) = charMtrx2.at(j, j) / maxOmEl;
                }
              }
            }

            for ( int j = 1; j <= n; j++ ) {
                int jj = loc.at(j);
                if ( jj ) {
                    massMatrix.at(jj) += charMtrx.at(j, j);
                }
            }
        }

        // The central difference method is stable for deltaT <= 2 / omega_max. omega_max is estimated from the
        // diagonals K_jj / M_jj, which is not an upper bound: a deltaT reduced to this limit is not guaranteed stable.
        double maxDt = 2 / sqrt(maxOm);
        if ( deltaT > maxDt ) {
            OOFEM_LOG_RELEVANT("DEIDynamic: deltaT reduced to %e\n", maxDt);
            deltaT = maxDt;
            tStep->setTimeIncrement(deltaT);
        }

        //
        // Start: the initial conditions give the displacements of step 1 and their previous increment.
        //
        displacementVector.resize(neq);
        displacementVector.zero();
        previousIncrementOfDisplacementVector.resize(neq);
        previousIncrementOfDisplacementVector.zero();
        velocityVector.resize(neq);
        velocityVector.zero();
        accelerationVector.resize(neq);
        accelerationVector.zero();

        for ( auto &node : domain->giveDofManagers() ) {
            for ( Dof *iDof: *node ) {
                // ask for initial values obtained from
                // bc (boundary conditions) and ic (initial conditions)
                if ( !iDof->isPrimaryDof() ) {
                    continue;
                }

                int jj = iDof->__giveEquationNumber();
                if ( jj ) {
                    displacementVector.at(jj) = iDof->giveUnknown(VM_Total, tStep);
                    velocityVector.at(jj)     = iDof->giveUnknown(VM_Velocity, tStep);
                    accelerationVector.at(jj) = iDof->giveUnknown(VM_Acceleration, tStep);
                }
            }
        }

        for ( int j = 1; j <= neq; j++ ) {
            previousIncrementOfDisplacementVector.at(j) = velocityVector.at(j) * deltaT;
            displacementVector.at(j) -= previousIncrementOfDisplacementVector.at(j);
        }

        return;
    } // end of init step

#ifdef VERBOSE
    OOFEM_LOG_INFO("Assembling right hand side\n");
#endif

    displacementVector.add(previousIncrementOfDisplacementVector);

    // Internal forces from the element stresses (with the prescribed displacements of the step); this also
    // increments the solution state counter, as the displacements have changed.
    this->updateInternalRHS(internalForces, tStep, domain, nullptr);

    //
    // External forces.
    //
    loadVector.resize(neq);
    loadVector.zero();
    this->assembleVector(loadVector, tStep, ExternalForceAssembler(),
                         VM_Total, EModelDefaultEquationNumbering(), domain);
    this->updateSharedDofManagers(loadVector, EModelDefaultEquationNumbering(), LoadExchangeTag);
    loadVector.subtract(internalForces);

    //
    // Inverse of the diagonal mass matrix: no linear solver is needed.
    //
#ifdef VERBOSE
    OOFEM_LOG_RELEVANT( "Solving [step number %8d, time %15e]\n", tStep->giveNumber(), tStep->giveTargetTime() );
#endif
    const double c1 = 1. / ( deltaT * deltaT );
    const double c2 = dumpingCoef / ( 2. * deltaT );
    for ( int i = 1; i <= neq; i++ ) {
        double prevIncr = previousIncrementOfDisplacementVector.at(i);
        double incr = ( loadVector.at(i) + massMatrix.at(i) * ( c1 - c2 ) * prevIncr ) /
                      ( massMatrix.at(i) * ( c1 + c2 ) );

        accelerationVector.at(i) = ( incr - prevIncr ) / ( deltaT * deltaT );
        velocityVector.at(i)     = ( incr + prevIncr ) / ( 2. * deltaT );
        previousIncrementOfDisplacementVector.at(i) = incr;
    }
}


void DEIDynamic :: printDofOutputAt(FILE *stream, Dof *iDof, TimeStep *tStep)
{
    static char dofchar[] = "dva";
    static ValueModeType dofmodes[] = {
        VM_Total, VM_Velocity, VM_Acceleration
    };

    iDof->printMultipleOutputAt(stream, tStep, dofchar, dofmodes, 3);
}


void
DEIDynamic :: reportDofOutputAt(OutputWriter &writer, Dof *iDof, TimeStep *tStep)
{
    iDof->reportOutputAt(writer, tStep, "d", VM_Total);
    iDof->reportOutputAt(writer, tStep, "v", VM_Velocity);
    iDof->reportOutputAt(writer, tStep, "a", VM_Acceleration);
}
} // end namespace oofem
