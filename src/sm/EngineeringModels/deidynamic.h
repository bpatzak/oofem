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

#ifndef deidynamic_h
#define deidynamic_h

#include "sm/EngineeringModels/structengngmodel.h"

///@name Input fields for DEIDynamic
//@{
#define _IFT_DEIDynamic_Name "deidynamic"
#define _IFT_DEIDynamic_dumpcoef "dumpcoef"
#define _IFT_DEIDynamic_deltat "deltat"
//@}

namespace oofem {
class OutputWriter;
/**
 * Direct explicit integration of dynamic problems by the central difference method, with a diagonal
 * (lumped) mass matrix and mass proportional damping C = dumpcoef * M.
 *
 * The step is written in displacement increments, as in NlDEIDynamic: with r = f(t_n) - f_int(u_n),
 * @f[ (u_{n+1} - u_n) M (1/\Delta t^2 + c/(2\Delta t)) = r + (u_n - u_{n-1}) M (1/\Delta t^2 - c/(2\Delta t)). @f]
 * The internal forces f_int are assembled from the element stresses (StructuralEngngModel::updateInternalRHS),
 * so no stiffness matrix is assembled, prescribed displacements and temperature or eigenstrain loads act, and
 * nonlinear materials are integrated as in NlDEIDynamic.
 *
 * Step 0 sets up the start: the mass matrix is assembled (DOFs without mass get the mass that matches the
 * highest eigenfrequency of their element), deltaT is reduced to the stability limit 2/omega_max estimated
 * from the diagonals of the element matrices (not guaranteed stable), and the initial conditions u_0, v_0
 * (of step 0) give the displacements of step 1, u_0, and their previous increment, deltaT v_0. Step 0 shows
 * the initial conditions and step 1 starts again from u_0, so the response lags the time functions of the
 * loads and prescribed displacements by one deltaT (as in NlDEIDynamic). Because the method is explicit,
 * solving step n gives the displacements of step n+1; the output of step n gives its displacements and the
 * central differences for the velocities and accelerations.
 */
class DEIDynamic : public StructuralEngngModel
{
protected:
    /// Diagonal of the lumped mass matrix.
    FloatArray massMatrix;
    /// External forces of the current step.
    FloatArray loadVector;
    /// Internal forces of the current step.
    FloatArray internalForces;
    /// Increment of the displacements in the previous step, u_n - u_{n-1}; after the solution, u_{n+1} - u_n.
    FloatArray previousIncrementOfDisplacementVector;
    /// Displacements u_n, velocities and accelerations of the current step.
    FloatArray displacementVector, velocityVector, accelerationVector;
    /// Damping coefficient c in C = c * M (1/time), and the time step.
    double dumpingCoef, deltaT;

public:
    DEIDynamic(int i, EngngModel *master = nullptr) : StructuralEngngModel(i, master) {
        ndomains = 1;
    }
    virtual ~DEIDynamic();

    void solveYourselfAt(TimeStep *tStep) override;

    double giveUnknownComponent(ValueModeType type, TimeStep *tStep, Domain *d, Dof *dof) override;
    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;
    TimeStep *giveNextStep() override;
    NumericalMethod *giveNumericalMethod(MetaStep *mStep) override;

    void printDofOutputAt(FILE *stream, Dof *iDof, TimeStep *tStep) override;
    void reportDofOutputAt(OutputWriter &writer, Dof *iDof, TimeStep *tStep) override;
    /// Displacements 'd', velocities 'v' and accelerations 'a', as printDofOutputAt.
    void giveDofOutputModes(std :: vector< std :: pair< char, ValueModeType > > &answer) const override
    { answer = { { 'd', VM_Total }, { 'v', VM_Velocity }, { 'a', VM_Acceleration } }; }

    // identification
    const char *giveClassName() const override { return "DEIDynamic"; }
    const char *giveInputRecordName() const { return _IFT_DEIDynamic_Name; }
    fMode giveFormulation() override { return TL; }
    int giveNumberOfFirstStep(bool force = false) override { return 0; }
};
} // end namespace oofem
#endif // deidynamic_h
