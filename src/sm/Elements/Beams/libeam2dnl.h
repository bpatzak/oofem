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

#ifndef libeam2dnl_h
#define libeam2dnl_h

#include "sm/Elements/nlstructuralelement.h"
#include "sm/CrossSections/layeredcrosssection.h"
#include "floatarrayf.h"

#define _IFT_LIBeam2dNL_Name "libeam2dNL"

namespace oofem {
/**
 * This class implements a 2-dimensional Linear Isoparametric
 * Mindlin theory beam element, with reduced integration.
 * With nlgeo 1 the element is corotational (M. A. Crisfield, Non-linear finite element analysis of solids and
 * structures, vol. 1, Wiley 1991, chapter 7): the linear element in axes that follow the chord of the element, with
 * the deformations u_l = l - L0 (the elongation of the chord) and r_l1, r_l2 (the rotations of the nodes relative to
 * the chord), so that rigid rotations of any size are exact and the strains are small; the internal forces and the
 * consistent tangent follow from those of the linear element. With nlgeo 0 the element is linear.
 */
class LIBeam2dNL : public NLStructuralElement, public LayeredCrossSectionInterface
{
protected:
    double pitch, length;

    /// The current chord of the element (nlgeo 1): its length ln, the vectors r = dl/dp and z = l d(beta)/dp (global
    /// DOFs u1, w1, r_v1, u2, w2, r_v2), and the local displacements (0, 0, r_l1, u_l, 0, r_l2) of the linear element.
    struct CorotationalState {
        double ln = 0.;
        FloatArrayF< 6 >r, z, pl;
    };
    /// The current chord and the local deformations of the element at tStep.
    CorotationalState computeCorotationalState(TimeStep *tStep);
    /// The 3x6 matrix Bc of d(u_l, r_l1, r_l2) = Bc dp (global DOFs).
    void computeCorotationalB(FloatMatrix &answer, const CorotationalState &st);

public:
    LIBeam2dNL(int n, Domain *d);
    virtual ~LIBeam2dNL() { }

    void computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep) override;
    void computeMassMatrix(FloatMatrix &answer, TimeStep *tStep) override
    { computeLumpedMassMatrix(answer, tStep); }
    bool computeGtoLRotationMatrix(FloatMatrix &answer) override;
    void computeInitialStressMatrix(FloatMatrix &answer, TimeStep *tStep) override;
    /// The tangent stiffness; corotational with nlgeo 1 (in the element axes of the DOFs).
    void computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) override;
    /// The internal forces; corotational with nlgeo 1 (in the element axes of the DOFs).
    void giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord = 0) override;
    /// The strains eps, kappa, gamma of the linear element in the corotated axes with nlgeo 1.
    void computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep) override;
    /// Updates the statuses of the integration points to the current state (corotational with nlgeo 1).
    void updateInternalState(TimeStep *tStep) override;
    /// The statuses hold the strains and forces of the corotated element (nlgeo 1), not F and P.
    bool usesDeformationGradient() const override { return false; }

    int computeGlobalCoordinates(Coordinates &answer, const FloatArray &lcoords) override;

    void computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;

    // layered cross section support functions
    void computeStrainVectorInLayer(FloatArray &answer, const FloatArray &masterGpStrain,
                                    GaussPoint *masterGp, GaussPoint *slaveGp, TimeStep *tStep) override;

    Interface *giveInterface(InterfaceType it) override;

    int computeNumberOfDofs() override { return 6; }
    void giveDofManDofIDMask(int inode, IntArray &) const override;
    double computeVolumeAround(GaussPoint *gp) override;

    int giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep) override;

    // definition & identification
    const char *giveInputRecordName() const override { return _IFT_LIBeam2dNL_Name; }
    const char *giveClassName() const override { return "LIBeam2dNL"; }
    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;

#ifdef __OOFEG
    void drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep) override;
    void drawDeformedGeometry(oofegGraphicContext &gc, TimeStep *tStep, UnknownType) override;
#endif

    integrationDomain giveIntegrationDomain() const override { return _Line; }
    MaterialMode giveMaterialMode() override { return _2dBeam; }
    Element_Geometry_Type giveGeometryType() const override { return EGT_line_1; }

protected:
    // edge load support
    void giveEdgeDofMapping(IntArray &answer, int) const override;
    double computeEdgeVolumeAround(GaussPoint *, int) override;
    int computeLoadLEToLRotationMatrix(FloatMatrix &, int, GaussPoint *) override;
    int computeLoadGToLRotationMtrx(FloatMatrix &answer) override;
    void computeBodyLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode) override;

    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int = 1, int = ALL_STRAINS) override;
    // nonlinear part of geometrical eqs. for i-th component of strain vector.
    void computeNLBMatrixAt(FloatMatrix &answer, GaussPoint *gp, int);
    void computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer) override;
    void computeGaussPoints() override;
    double computeLength() override;
    double givePitch();
};
} // end namespace oofem
#endif // libeam2dnl_h
