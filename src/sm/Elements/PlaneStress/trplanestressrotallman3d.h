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

#ifndef trplanestressrotallman3d_h
#define trplanestressrotallman3d_h

#include "sm/Elements/PlaneStress/trplanestressrotallman.h"

#define _IFT_TrPlanestressRotAllman3d_Name "trplanestressrotallman3d"

namespace oofem {
#ifndef __CHARTENSOR
 #define __CHARTENSOR
enum CharTensor {
    LocalStrainTensor,
    GlobalStrainTensor,
    LocalCurvatureTensor,
    GlobalCurvatureTensor,

    LocalForceTensor,
    GlobalForceTensor,
    LocalMomentTensor,
    GlobalMomentTensor
};
#endif

/**
 * This class represent triangular plane stress element with rotational degree of freedom around normal
 * that can be arbitrary oriented in space, in contrast to base TrPlanestressRotAllman element that is
 * defined in xy-plane.
 * 
 *
 */
class TrPlanestressRotAllman3d : public TrPlanestressRotAllman
{
protected:
    /**
     * Transformation Matrix form GtoL(3,3) is stored
     * at the element level for computation efficiency
     */
    FloatMatrix *GtoLRotationMatrix;

public:
    TrPlanestressRotAllman3d(int n, Domain * d);
    virtual ~TrPlanestressRotAllman3d() {
        delete GtoLRotationMatrix;
    }

protected:
    void computeLocalNodalCoordinates(std::vector< Coordinates > &lxy) override;

    double computeVolumeAround(GaussPoint *gp) override;
    /// The area around a point of the surface (the element itself) in the plane of the element, without the
    /// thickness (the default takes the 2D interpolation in the global x, y coordinates: the projected area).
    double computeSurfaceVolumeAround(GaussPoint *gp, int iSurf) override
    { return this->computeVolumeAround(gp) / this->giveStructuralCrossSection()->give(CS_Thickness, gp); }
    /// The rotation of the load components of a surface load in the local c.s. (cstype 1: the element axes) to the
    /// global axes of the load vector.
    int computeLoadLSToLRotationMatrix(FloatMatrix &answer, int iSurf, GaussPoint *gp) override
    {
        giveElementToGlobalLoadRotation(answer, *this->computeGtoLRotationMatrix(), 6);
        return 1;
    }
    /**
     * The characteristic tensor (3x3) at the integration point, in the element or the global axes: the membrane
     * forces (stresses times the thickness, force per unit length; printed as the stresses of the element) or the
     * membrane strains (tensor components); the moment and curvature tensors are zero.
     */
    void giveCharacteristicTensor(FloatMatrix &answer, CharTensor type, GaussPoint *gp, TimeStep *tStep);

    int computeLoadGToLRotationMtrx(FloatMatrix &answer) override;
    void computeBodyLoadVectorAt(FloatArray &answer, Load *forLoad, TimeStep *tStep, ValueModeType mode) override;

    friend class TR_SHELL02; // its membrane part (body load)

public:
    // definition & identification
    const char *giveInputRecordName() const override { return _IFT_TrPlanestressRotAllman3d_Name; }
    const char *giveClassName() const override { return "TrPlaneStressRotAllman3d"; }
    /// The element axes (rows): the local system of the element in 3D space (computeGtoLRotationMatrix).
    bool giveElementAxesAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp) override;

    int computeNumberOfDofs() override { return 9; }
    int computeNumberOfGlobalDofs() override { return 18; }
    void giveDofManDofIDMask(int inode, IntArray &) const override;
    int giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep) override;
    const FloatMatrix *computeGtoLRotationMatrix();
    bool computeGtoLRotationMatrix(FloatMatrix &answer) override;
    int testElementExtension(ElementExtension ext) override
    { return ( ( ext == Element_SurfaceLoadSupport ) ? 1 : 0 ); }

    void printOutputAt(FILE *file, TimeStep *tStep) override;
    /// Reports the text of printOutputAt (no structured output yet).
    void reportOutput(OutputWriter &writer, TimeStep *tStep) override { this->reportLegacyOutput(writer, tStep); }
};
} // end namespace oofem
#endif //  trplanestressrotallman3d_h
