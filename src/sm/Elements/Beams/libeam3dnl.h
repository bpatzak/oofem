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

#ifndef libeam3dnl_h
#define libeam3dnl_h

#include "sm/Elements/nlstructuralelement.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"
#include "nodalaveragingrecoverymodel.h"


///@name Input fields for LIBeam3dNL
//@{
#define _IFT_LIBeam3dNL_Name "libeam3dnl"
#define _IFT_LIBeam3dNL_refnode "refnode"
//@}

namespace oofem {
class ParamKey;
/**
 * This class implements a 3-dimensional Linear Isoparametric
 * Mindlin theory beam element, with reduced integration.
 * Geometric nonlinearities are taken into account.
 * Based on Element due to Simo and Vu-Quoc, description taken from
 * Crisfield monograph (M. A. Crisfield, Non-linear finite element analysis of solids and structures, vol. 2, Wiley
 * 1997): the triad at the centre is updated by the rotation of the mean of the increments of the nodal rotations, the
 * curvature by kappa_n + Tn^T psi' (first order in the step; LIBeam3dNL2 updates it exactly). The consistent tangent
 * (computeConsistentTangent) is nonsymmetric in 3D: a nonsymmetric sparse matrix is needed (e.g. smtype 1).
 */
class LIBeam3dNL : public NLStructuralElement, public NodalAveragingRecoveryModelInterface
{
private:
    /// Initial length.
    double l0;
    /// Last equilibrium triad at the centre.
    FloatMatrix tc;
    // curvature at the centre
    // FloatArray  kappa;
    /// Temporary triad at the centre.
    FloatMatrix tempTc;
    /// Time stamp of temporary centre triad.
    StateCounterType tempTcCounter;
    /// Reference node.
    int referenceNode;

    static ParamKey IPK_LIBeam3dNL_refnode;
public:
    LIBeam3dNL(int n, Domain *d);
    virtual ~LIBeam3dNL() { }

    void computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep) override;
    void computeConsistentMassMatrix(FloatMatrix &answer, TimeStep *tStep, double &mass, const double *ipDensity = NULL) override
    { computeLumpedMassMatrix(answer, tStep); }
    void computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep) override;
    //int computeGtoLRotationMatrix(FloatMatrix &answer);
    //void computeInitialStressMatrix(FloatMatrix& answer, TimeStep* tStep);

    int computeNumberOfDofs() override { return 12; }
    void giveDofManDofIDMask(int inode, IntArray &) const override;
    double computeVolumeAround(GaussPoint *gp) override;
    int giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep) override;
    int computeGlobalCoordinates(Coordinates &answer, const FloatArray &lcoords) override;

    void computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;

    // definition & identification
    const char *giveInputRecordName() const override { return _IFT_LIBeam3dNL_Name; }
    const char *giveClassName() const override { return "LIBeam3dNL"; }
    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;
    void postInitialize() override;
    Element_Geometry_Type giveGeometryType() const override { return EGT_line_1; }

    void NodalAveragingRecoveryMI_computeNodalValue(FloatArray &answer, int node, InternalStateType type, TimeStep *tStep, IPValueFrame frame) override;
    Interface *giveInterface(InterfaceType it) override;
    
#ifdef __OOFEG
    void drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep) override;
    void drawDeformedGeometry(oofegGraphicContext &gc, TimeStep *tStep, UnknownType) override;
#endif

    void computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) override;
    void giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord = 0) override;
    /// The element is always nonlinear (whatever nlgeo): its statuses hold its strains and forces, not F and P.
    bool usesDeformationGradient() const override { return false; }
    /// Updates the statuses to the strains and forces of the element (StructuralElement::updateInternalState with the
    /// strains of computeStrainVector; NLStructuralElement would evaluate the deformation gradient with nlgeo 1).
    void updateInternalState(TimeStep *tStep) override { StructuralElement::updateInternalState(tStep); }

    /// The left Jacobian J_l of the rotation exp(S(psi)): d exp(S(psi)) = S(J_l d(psi)) exp(S(psi)); the right one is
    /// J_r(psi) = J_l(-psi).
    static FloatMatrixF< 3, 3 >computeLeftJacobian(const FloatArrayF< 3 > &psi);
    /// The derivative d(J_r(psi) a) / d(psi) of the right Jacobian times a vector a.
    static FloatMatrixF< 3, 3 >computeRightJacobianDerivative(const FloatArrayF< 3 > &psi, const FloatArrayF< 3 > &a);
    /**
     * The consistent tangent stiffness of the element of Simo and Vu-Quoc in the form of Crisfield (LIBeam3dNL,
     * LIBeam3dNL2): the derivative of the internal forces f = (-n, -xd x n / 2 - m, n, -xd x n / 2 + m) (n = T n_l,
     * m = T m_l the forces and moments in global axes) with respect to the nodal displacements and rotations, where
     * the triad at the centre is T = exp(S(psi)) Tn (psi the mean of the increments of the nodal rotations, Tn the
     * triad of the last equilibrium), the strains eps = T^T xd / l0 - e1 and the curvatures
     * kappa = kappa_n + Tn^T J_r(psi) psi' (exactCurvature, Simo and Vu-Quoc) or kappa_n + Tn^T psi' (first order),
     * psi' = (increment of the rotation of node 2 - that of node 1) / l0.
     * @param xd The current chord x2 - x1.
     * @param T The current triad at the centre (columns the local axes).
     * @param Tn The triad at the centre of the last equilibrium.
     * @param psi The rotation of the centre in the step.
     * @param psip The derivative psi' of the incremental rotations along the element.
     * @param l0 The initial length.
     * @param stress The forces and moments in local axes (n_l, m_l).
     * @param D The tangent of the cross section (6x6, local).
     * @param exactCurvature The update of the curvature (see above).
     * @return The 12x12 tangent (global DOFs u1, r1, u2, r2).
     */
    static FloatMatrixF< 12, 12 >computeConsistentTangent(const FloatArrayF< 3 > &xd, const FloatMatrixF< 3, 3 > &T,
                                                           const FloatMatrixF< 3, 3 > &Tn, const FloatArrayF< 3 > &psi,
                                                           const FloatArrayF< 3 > &psip, double l0, const FloatArrayF< 6 > &stress,
                                                           const FloatMatrixF< 6, 6 > &D, bool exactCurvature);

    integrationDomain giveIntegrationDomain() const override { return _Line; }
    MaterialMode giveMaterialMode() override { return _3dBeam; }

    /// Saves the triad at the centre of the last equilibrium (tc) after the element data.
    void saveContext(DataStream &stream, ContextMode mode) override;
    /// Restores the triad tc written by saveContext; the temp triad is set to it.
    void restoreContext(DataStream &stream, ContextMode mode) override;

protected:
    // edge load support
    void giveEdgeDofMapping(IntArray &answer, int iEdge) const override;
    double computeEdgeVolumeAround(GaussPoint *gp, int iEdge) override;
    int computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp) override;
    int computeLoadGToLRotationMtrx(FloatMatrix &answer) override;
    void computeBodyLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode) override;

    void updateYourself(TimeStep *tStep) override;
    void initForNewStep() override;
    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx, int upperIndx) override
    { OOFEM_ERROR("not implemented"); }
    //int computeGtoLRotationMatrix(FloatMatrix& answer);

    void computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer) override;
    void computeGaussPoints() override;
    double computeLength() override;
    //double givePitch();
    int giveLocalCoordinateSystem(FloatMatrix &answer) override;
    /**
     * Updates the temporary triad at the centre to the state identified by given solution step.
     * The attribute tempTc is changed to reflect new state and tempTcCounter is set to
     * solution step counter to avoid multiple updates.
     * @param tStep Solution step identifying reached state.
     */
    void updateTempTriad(TimeStep *tStep);
    /**
     * Compute the temporary curvature at the centre to the state identified by given solution step.
     * @param answer
     * @param tStep Solution step identifying reached state.
     */
    void computeTempCurv(FloatArray &answer, TimeStep *tStep);

    /**
     * Evaluates the S matrix from given vector vec.
     * @param answer Assembled result.
     * @param vec Source vector.
     */
    void computeSMtrx(FloatMatrix &answer, FloatArray &vec);
    /**
     * Evaluates the rotation matrix for large rotations according to Rodrigues formula for given
     * pseudovector psi.
     * @param answer Result.
     * @param psi Pseudovector.
     */
    void computeRotMtrx(FloatMatrix &answer, FloatArray &psi);
    /**
     * Computes X mtrx at given solution state.
     * @param answer Returned x matrix.
     * @param tStep Determines solution state.
     */
    void computeXMtrx(FloatMatrix &answer, TimeStep *tStep);
    /**
     * Computes x_21' vector for given solution state.
     * @param answer Returned x_21'.
     * @param tStep Determines solution state.
     */
    void computeXdVector(FloatArray &answer, TimeStep *tStep);
};
} // end namespace oofem
#endif // libeam3dnl_h
