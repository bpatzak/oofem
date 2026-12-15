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

#ifndef structural3delement_h
#define structural3delement_h

#include "sm/Elements/nlstructuralelement.h"
#include "floatarrayf.h"


#define _IFT_Structural3DElement_materialCoordinateSystem "matcs" ///< [optional] Support for material directions based on element orientation.

namespace oofem {
class GaussPoint;
class FloatMatrix;
class FloatArray;
class IntArray;
class ParamKey;
class Solid3dSmallStrainLoop;

/**
 * Base class 3D elements.
 *
 * @author Jim Brouzoulis
 * @author Mikael Öhman
 */
class Structural3DElement : public NLStructuralElement
{
    // the fixed size loops (see giveSmallStrainLoop) evaluate the element with its protected members
    template< class G, class Interp >friend class Solid3dLoopFor;

protected:
    bool matRotation;
    static ParamKey IPK_Structural3DElement_materialCoordinateSystem; ///< [optional] Material coordinate system (local) for the element.
public:
    /**
     * Constructor. Creates element with given number, belonging to given domain.
     * @param n Element number.
     * @param d Domain to which new material will belong.
     */
    Structural3DElement(int n, Domain *d);
    /// Destructor.
    virtual ~Structural3DElement() { }

    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;
    /**
     * Stops with an error for a material orientation (matcs) at large deformations (nlgeo), which is not supported:
     * the first Piola-Kirchhoff stress is not rotated to the material axes.
     */
    void postInitialize() override;

    MaterialMode giveMaterialMode() override;
    int computeNumberOfDofs() override;
    void giveDofManDofIDMask(int inode, IntArray &answer) const override;
    double computeVolumeAround(GaussPoint *gp) override;

    double giveCharacteristicLength(const FloatArray &normalToCrackPlane) override;

    void giveMaterialOrientationAt(FloatArray &x, FloatArray &y, FloatArray &z, const FloatArray &lcoords);
    void computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep) override;
    /**
     * The stress of the status in the element axes: rotated back from the material axes with a material orientation
     * (matcs; see NLStructuralElement::giveStatusStressVector), the stress of the status otherwise.
     */
    void giveStatusStressVector(FloatArray &answer, GaussPoint *gp) override;
    /**
     * The strain in the material axes with a material orientation (matcs), as computeStressVector rotates it (see
     * StructuralElement::giveStrainInMaterialAxes).
     */
    bool giveStrainInMaterialAxes(FloatArray &answer, const FloatArray &strain, GaussPoint *gp) override;
    /// The strain e (6 components, Voigt order; element axes) in the material axes x, y, z (unit vectors).
    static FloatArrayF< 6 >computeStrainInMaterialAxes(const FloatArray &e, const FloatArray &x, const FloatArray &y,
                                                       const FloatArray &z);
    /// The stress s (6 components, Voigt order) in the material axes x, y, z (unit vectors) in the element axes.
    static FloatArrayF< 6 >computeStressInElementAxes(const FloatArrayF< 6 > &s, const FloatArray &x, const FloatArray &y,
                                                       const FloatArray &z);
    void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;

    void computeInitialStressMatrix(FloatMatrix &answer, TimeStep *tStep) override;

    /// Whether the material directions are given by the orientation of the element (matcs).
    bool hasMaterialOrientation() const { return matRotation; }
    /**
     * The fixed size small strain loops of the element (Solid3dLoopFor: the geometry of its interpolation and the
     * kinematics Solid3d, shared with the batched path), nullptr if it has none (the default) or computes B otherwise
     * (implementations check the exact type, so that derived elements with their own B use the generic loops).
     * Used by giveInternalForcesVector, computeStiffnessMatrix and updateInternalState at small strains with one
     * integration rule, and by the kernels of the batched path (Solid3dKernel).
     */
    virtual const Solid3dSmallStrainLoop *giveSmallStrainLoop() const { return nullptr; }
    /// Internal forces by the fixed size loop of the element at small strains (see giveSmallStrainLoop), else generic.
    void giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord = 0) override;
    /**
     * Stiffness by the fixed size loop of the element at small strains with one integration rule, not in the AL
     * formulation (see giveSmallStrainLoop), else generic.
     */
    void computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep) override;
    /// Strains and stresses by the fixed size loop under the conditions of computeStiffnessMatrix, else generic.
    void updateInternalState(TimeStep *tStep) override;

protected:
    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx = 1, int upperIndx = ALL_STRAINS) override;
    void computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer) override;
    void computeGaussPoints() override;

    // Edge support
    void giveEdgeDofMapping(IntArray &answer, int iEdge) const override;
    double computeEdgeVolumeAround(GaussPoint *gp, int iEdge) override;
    int computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp) override;

    int testElementExtension(ElementExtension ext) override
    { return ( ( ( ext == Element_EdgeLoadSupport ) || ( ext == Element_SurfaceLoadSupport ) ) ? 1 : 0 ); }

    void computeSurfaceNMatrixAt(FloatMatrix &answer, int iSurf, GaussPoint *gp);
    void giveSurfaceDofMapping(IntArray &answer, int) const override;
    double computeSurfaceVolumeAround(GaussPoint *gp, int) override;
    int computeLoadLSToLRotationMatrix(FloatMatrix &answer, int, GaussPoint *gp) override;

private:
    double dnx(int i, int arg2);
};
} // end namespace oofem
#endif // structural3delement_h
