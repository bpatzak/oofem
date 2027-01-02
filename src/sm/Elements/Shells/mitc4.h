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

#ifndef mitc4_h
#define mitc4_h

#include "sm/Elements/structuralelement.h"
#include "zznodalrecoverymodel.h"
#include "sprnodalrecoverymodel.h"
#include "nodalaveragingrecoverymodel.h"
#include "spatiallocalizer.h"
#include "load.h"
#include "floatmatrixf.h"

#include <utility>
#include <vector>
//#include "eleminterpmapperinterface.h"//

#define _IFT_MITC4Shell_Name "mitc4shell"
#define _IFT_MITC4Shell_nipZ "nipz"
#define _IFT_MITC4Shell_directorType "directortype"

namespace oofem {
class FEI2dQuadLin;
class ParamKey;
#ifndef __CHARTENSOR
 #define __CHARTENSOR
enum CharTensor {
    LocalStrainTensor,
    GlobalStrainTensor,
    LocalForceTensor,
    GlobalForceTensor,
};
#endif

/**
 * This class implements an quad element based on Mixed Interpolation of Tensorial Components (MITC).
 * This element is a shell element suitable for both thin and thick shells.
 * The element has 24 DOFs (u,v,w-displacements and three rotations) in each node
 *
 * The strains are the covariant strains of the degenerated shell (E. N. Dvorkin, K. J. Bathe: A continuum mechanics
 * based four-node shell element for general non-linear analysis, Eng. Comput. 1, 77-88, 1984), computed from the
 * geometry x = sum_k h_k (c_k + r3 a_k / 2 V_k) of the nodes c_k (in the local axes of the element, also out of its
 * plane when the element is warped) and the directors V_k, with the transverse shear strains e_13, e_23 of the edge
 * midpoints interpolated linearly (MITC4), and transformed to the local Cartesian axes of the element with the inverse
 * Jacobian. Rigid motions of a warped element are strain free.
 *
 * Tasks:
 * - calculating its B,D matrices and dV.
 */

class MITC4Shell : public StructuralElement, public ZZNodalRecoveryModelInterface,
    public SPRNodalRecoveryModelInterface, public NodalAveragingRecoveryModelInterface,
    public SpatialLocalizerInterface
{
protected:
    /// Element geometry approximation
    static FEI2dQuadLin interp_lin;
    /**
     * Transformation Matrix form GtoL(3,3) is stored
     * at the element level for computation efficiency.
     */
    FloatMatrixF< 3, 3 >GtoLRotationMatrix;
    int nPointsXY = 0, nPointsZ = 0, directorType = 0;
    /// The coefficient of the spring of drilltype 1, of giveDrillCoeff (zero until computed; stored in the context).
    double drillCoeff = 0.;

    static ParamKey IPK_MITC4Shell_nipZ;
    static ParamKey IPK_MITC4Shell_directorType;

public:
    MITC4Shell(int n, Domain *d);

    FEInterpolation *giveInterpolation() const override;
    FEInterpolation *giveInterpolation(DofIDItem id) const override;
    int testElementExtension(ElementExtension ext) override { return ( ( ( ext == Element_EdgeLoadSupport ) || ( ext == Element_SurfaceLoadSupport ) ) ? 1 : 0 ); }

    Interface *giveInterface(InterfaceType interface) override;
    // definition & identification
    const char *giveClassName() const override { return "MITC4Shell"; }
    const char *giveInputRecordName() const override { return _IFT_MITC4Shell_Name; }
    integrationDomain giveIntegrationDomain() const override { return _3dDegShell; }
    MaterialMode giveMaterialMode() override { return _3dDegeneratedShell; }
    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;
    /// Writes nip (the in-plane points), nipz and directortype besides the fields of the structural element.
    void giveInputRecord(DynamicInputRecord &input) override;
    void postInitialize() override;
    void saveContext(DataStream &stream, ContextMode mode) override;
    void restoreContext(DataStream &stream, ContextMode mode) override;
    int computeNumberOfDofs() override { return 24; }
    int computeNumberOfGlobalDofs() override { return 24; }
    Element_Geometry_Type giveGeometryType() const override {return EGT_quad_1;}


    void SPRNodalRecoveryMI_giveSPRAssemblyPoints(IntArray &pap) override;
    void SPRNodalRecoveryMI_giveDofMansDeterminedByPatch(IntArray &answer, int pap) override;
    int SPRNodalRecoveryMI_giveNumberOfIP() override;
    SPRPatchType SPRNodalRecoveryMI_givePatchType() override;
    /// The point of the mid-surface of an integration point (the fit of the patch is in the mid-surface).
    void SPRNodalRecoveryMI_computeIPGlobalCoordinates(Coordinates &answer, Element *element, GaussPoint *gp) override;
    void NodalAveragingRecoveryMI_computeNodalValue(FloatArray &answer, int node, InternalStateType type, TimeStep *tStep, IPValueFrame frame) override;
    void giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord) override;

    // transformation
    bool computeGtoLRotationMatrix(FloatMatrix &answer) override;
    int computeLoadGToLRotationMtrx(FloatMatrix &answer) override;
    std::array< FloatMatrixF< 3, 3 >, 4 >computeLToDirectorRotationMatrix();
    int computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp) override;
#ifdef __OOFEG
    void drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep) override;
    void drawDeformedGeometry(oofegGraphicContext &gc, TimeStep *tStep, UnknownType type) override;
    void drawScalar(oofegGraphicContext &gc, TimeStep *tStep) override;
#endif

protected:
    void computeGaussPoints() override;
    void computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) override;
    /**
     * The drilling stiffness of the absolute penalty (the drillstiffness k of the cross section, a moment per unit
     * area per radian, i.e. a force per unit length, as for Quad1MindlinShell3D): k times the integral over the
     * mid-surface of (N - 1/4)(N - 1/4)^T, a penalty on the drilling rotations (about the nodal directors) relative
     * to their mean over the element. A rigid rotation does not load it when the directors of the element coincide
     * (directorType 0, or a flat mesh); with averaged or given directors (directorType 1, 2) on a curved mesh it
     * does, in proportion to k, so k should be small there. Used when the cross section has no drillType 1 (the
     * relative spring).
     * @param answer The 4x4 matrix for the drilling DOFs (6, 12, 18, 24), zero size without drillstiffness.
     */
    void computeAbsoluteDrillingStiffness(FloatMatrix &answer);
    /**
     * The spring of drilltype 1: drillCoeff (see giveDrillCoeff) on the
     * deviations of the drilling rotations (about the directors) from their mean over the element, and
     * drillMeanFactor drillCoeff on the mean.
     * @param answer The 4x4 matrix for the drilling DOFs (6, 12, 18, 24).
     * @param tStep The time step, for giveDrillCoeff.
     */
    void computeDrillingSpringStiffness(FloatMatrix &answer, TimeStep *tStep);
    /**
     * The coefficient drillCoeff of the spring of drilltype 1: reldrillstiffness times the smallest nonzero diagonal
     * term of the elastic stiffness of the element, computed at the first call where it is positive and then kept
     * (also through the context), so that the spring is the same in every step.
     * @param tStep The time step of the elastic stiffness (at the first call).
     */
    double giveDrillCoeff(TimeStep *tStep);
    /// The part of the spring of drilltype 1 on the mean drilling rotation of the element (relative to drillCoeff): small,
    /// so that the spring does not resist the rotation of a curved shell about its normal, nonzero, so that the uniform
    /// drilling rotation of a flat mesh is supported.
    static constexpr double drillMeanFactor = 1.e-3;
    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int = 1, int = ALL_STRAINS) override;
    void computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer) override;
    /// The body load of StructuralElement, after the check of computeBodyLoadComponents (no nonzero component for a
    /// rotation: the rows of the rotations of the N-matrix are zero, such a component was dropped silently).
    void computeBodyLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode) override
    {
        FloatArray components;
        this->computeBodyLoadComponents(components, load, tStep, mode); // only for its check of the rotations
        StructuralElement::computeBodyLoadVectorAt(answer, load, tStep, mode);
    }
    void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    void computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep) override;


private:
    /// The geometry of the element in its local axes: node coordinates c (also out of the element plane), directors V
    /// with the axes V1, V2 of the rotations alpha, beta, and nodal thicknesses a.
    struct ShellGeometry {
        std::array< FloatArrayF< 3 >, 4 >c, V, V1, V2;
        std::array< double, 4 >a;
    };
    /// The index pairs (i, j) of the strain components in the Voigt order xx, yy, zz, yz, xz, xy (0-based).
    static constexpr int covariantPairs [ 6 ] [ 2 ] = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 1, 2 }, { 0, 2 }, { 0, 1 } };
    /// The geometry of the element (nodes, directors, thicknesses) in its local axes.
    ShellGeometry giveShellGeometry();
    /// The Jacobian dx_j/dr_i (rows g_1, g_2, g_3) of the degenerated shell at the natural coordinates lcoords.
    FloatMatrixF< 3, 3 >computeJacobian(const FloatArrayF< 3 > &lcoords, const ShellGeometry &geo);
    /**
     * The Jacobian J (rows g_1, g_2, g_3) and the derivatives D[i] = du/dr_i of the displacement for each of the 24
     * element DOFs (columns) at the natural coordinates lcoords.
     */
    void computeDisplacementDerivatives(const FloatArrayF< 3 > &lcoords, const ShellGeometry &geo, FloatMatrixF< 3, 3 > &J,
                                        std::array< FloatMatrixF< 3, 24 >, 3 > &D);
    /**
     * The covariant strain component p (0 to 5: e_11, e_22, e_33, e_23, e_13, e_12, tensor components)
     * e_ij = (g_i . u_,j + g_j . u_,i) / 2 for each of the 24 element DOFs, from J and D of computeDisplacementDerivatives.
     */
    FloatArrayF< 24 >computeCovariantStrain(const FloatMatrixF< 3, 3 > &J, const std::array< FloatMatrixF< 3, 24 >, 3 > &D, int p);
    /// The covariant strain component p (as above) at the natural coordinates lcoords.
    FloatArrayF< 24 >computeCovariantStrain(const FloatArrayF< 3 > &lcoords, const ShellGeometry &geo, int p);
    std::array< FloatArrayF< 3 >, 4 >giveNodeCoordinates();
    std::array< FloatArrayF< 3 >, 4 >giveDirectorVectors();
    std::array< FloatArrayF< 3 >, 4 >giveLocalDirectorVectors();
    std::array< double, 4 >giveThickness();
    FloatMatrixF< 3, 3 >giveJacobian(const FloatArrayF< 3 > &lcoords);
    FloatArrayF< 3 >giveLocalCoordinates(const FloatArrayF< 3 > &global);
    int giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep) override;
    FloatMatrix giveCharacteristicTensor(CharTensor type, GaussPoint *gp, TimeStep *tStep);
    /// The stress of the material status at gp (the last converged state) in the local axes of the element.
    FloatArrayF< 6 >giveLocalStress(GaussPoint *gp, TimeStep *tStep);
    void printOutputAt(FILE *file, TimeStep *tStep) override;
    /// Reports the text of printOutputAt (no structured output yet).
    void reportOutput(OutputWriter &writer, TimeStep *tStep) override { this->reportLegacyOutput(writer, tStep); }
    /// The global coordinates of the point with the natural coordinates lcoords (r1, r2 and, optionally, r3 through the
    /// thickness: x = sum_k h_k (X_k + r3 a_k / 2 V_k)).
    int computeGlobalCoordinates(Coordinates &answer, const FloatArray &lcoords) override;
    /**
     * The natural coordinates (r1, r2, r3) of the point coords (global): r1, r2 of its projection along the local z
     * axis onto the mid-surface, r3 its distance from the mid-surface in units of half the thickness (for the
     * directors along the local z axis, directortype 0); with tilted directors the inverse of
     * computeGlobalCoordinates (Newton iterations from that projection).
     * @return True when the point lies in the element and within the thickness.
     */
    bool computeLocalCoordinates(FloatArray &answer, const Coordinates &coords) override;
    double computeVolumeAround(GaussPoint *gp) override;
    std::array< FloatArrayF< 3 >, 3 >computeLocalBaseVectors();

    /**
     * The shell forces, moments (per unit length, integrated over the thickness normal to the element), mid-surface
     * strains or curvatures at the in-plane integration point gpXY (0-based), in the global axes.
     */
    FloatArray giveMidplaneIPValue(int gpXY, InternalStateType type, TimeStep *tStep);
    /**
     * The in-plane points of the default rule: its distinct in-plane natural coordinates (r1, r2), in the order in
     * which they first appear (the order of the in-plane points of the rule).
     */
    std::vector< std::pair< double, double > >giveInPlaneCoordinates();
    /**
     * The integration points of the default rule through the thickness below the in-plane point gpXY (0-based, as in
     * giveInPlaneCoordinates), in all layers; empty for no such point.
     */
    std::vector< GaussPoint * >giveThroughThicknessPoints(int gpXY);
    /// The in-plane point (0-based, as in giveInPlaneCoordinates) below the integration point gp, found by its in-plane natural coordinates.
    int giveInPlanePointNumber(GaussPoint *gp);

    // edge & body load
    double computeEdgeVolumeAround(GaussPoint *gp, int iEdge) override;
    void giveEdgeDofMapping(IntArray &answer, int iEdge) const override;
    void giveDofManDofIDMask(int inode, IntArray &) const override;
    double computeSurfaceVolumeAround(GaussPoint *gp, int iSurf) override;
    /// The rotation of the load components of a surface load in the local c.s. (cstype 1: the element axes) to the
    /// global axes of the load vector.
    int computeLoadLSToLRotationMatrix(FloatMatrix &answer, int iSurf, GaussPoint *gp) override
    {
        giveElementToGlobalLoadRotation(answer, FloatMatrix(GtoLRotationMatrix), 6);
        return 1;
    }
    /// The Jacobian of the mid-surface in the element plane at the natural coordinates lcoords (area per unit area of
    /// the parent square).
    double computeMidSurfaceJacobian(const FloatArrayF< 2 > &lcoords);
    void computeSurfaceNMatrixAt(FloatMatrix &answer, int iSurf, GaussPoint *sgp);  ///@note This method isn't overloaded, it's never called for any class
    void giveSurfaceDofMapping(IntArray &answer, int iSurf) const override;

    void computeSurfaceNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords) override;
    void computeEdgeNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords) override;
    void setupIRForMassMtrxIntegration(IntegrationRule &iRule) override;
};
} // end namespace oofem
#endif // mitc4_h
