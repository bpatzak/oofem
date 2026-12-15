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

#ifndef structural2delement_h
#define structural2delement_h

#include "sm/Elements/nlstructuralelement.h"
#include "feinterpol2d.h"
#include "floatarrayf.h"

namespace oofem {
class ParamKey;
class Solid2dSmallStrainLoop;
/**
 * Base class for planar 2D elements.
 *
 * @author Jim Brouzoulis
 */
class Structural2DElement : public NLStructuralElement
{
    // the fixed size loops (see giveSmallStrainLoop) evaluate the element with its protected members
    template< class G, int NS, class Interp, bool ReducedShear >friend class Solid2dLoopFor;

protected:
    /**
     * To facilitate the transformation of 2d elements into 3d, the complexity of transformation from 3d to
     *  local 2d system can be efficiently hidden in custom FEICellGeometry wrapper, that performs the transformation
     * into local system. This way, the existing 2d intrpolation classes can be used.
     * The element maintain its FEICellGeometry, which is accesible through the giveCellGeometryWrapper.
     * Generalization to 3d then would require only substitution of the geometry warpper and definition of
     * element transformation matrix.
     */
    FEICellGeometry *cellGeometryWrapper;

    bool matRotation;

    static ParamKey IPK_Structural2DElement_materialCoordinateSystem; ///< [optional] Material coordinate system (local) for the element.
public:
    /**
     * Constructor. Creates element with given number, belonging to given domain.
     * @param n Element number.
     * @param d Domain to which new material will belong.
     */
    Structural2DElement(int n, Domain *d);
    /// Destructor.
    virtual ~Structural2DElement();
    /**
     * Also stops with an error for a material orientation (matcs) at large deformations (nlgeo), which is not
     * supported: the first Piola-Kirchhoff stress is not rotated to the material axes.
     */
    void postInitialize() override;
    int giveNumberOfNodes() const override;
    /**
     * Returns the Cell Geometry Wrapper. Default inplementation creates FEIElementGeometryWrapper.
     */
    virtual FEICellGeometry *giveCellGeometryWrapper();

    int computeNumberOfDofs() override;
    void giveDofManDofIDMask(int inode, IntArray &answer) const override;
    double computeVolumeAround(GaussPoint *gp) override;

    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;

    double giveCharacteristicLength(const FloatArray &normalToCrackPlane) override;

    /// Whether the material directions are given by the orientation of the element (matcs); for the batched path,
    /// which refuses such elements (as Structural3DElement::hasMaterialOrientation).
    bool hasMaterialOrientation() const { return matRotation; }
    /**
     * The fixed size small strain loops of the element (Solid2dLoopFor: the geometry of its interpolation and the
     * kinematics Solid2d, shared with the batched path), nullptr if it has none (the default) or computes B otherwise
     * (implementations check the exact type, so that derived elements with their own B use the generic loops).
     * Used by giveInternalForcesVector, computeStiffnessMatrix and updateInternalState at small strains with one
     * integration rule (as Structural3DElement::giveSmallStrainLoop).
     */
    virtual const Solid2dSmallStrainLoop *giveSmallStrainLoop() const { return nullptr; }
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
    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx = 1, int upperIndx = ALL_STRAINS) override = 0;
    void computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer) override = 0;
    void computeGaussPoints() override;

    void giveMaterialOrientationAt(FloatArray &x, FloatArray &y, const FloatArray &lcoords);

    // Edge support
    void giveEdgeDofMapping(IntArray &answer, int iEdge) const override;
    double computeEdgeVolumeAround(GaussPoint *gp, int iEdge) override;
    int computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp) override;
    int testElementExtension(ElementExtension ext) override { return ( ( ext == Element_EdgeLoadSupport ) ? 1 : 0 ); }
    
};


class PlaneStressElement : public Structural2DElement
{
public:
    PlaneStressElement(int n, Domain *d);
    virtual ~PlaneStressElement() { }
    MaterialMode giveMaterialMode() override { return _PlaneStress; }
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
    /// The strain e (xx, yy, xy; element axes) in the material axes x, y (unit vectors in the element plane).
    static FloatArrayF< 3 >computeStrainInMaterialAxes(const FloatArray &e, const FloatArray &x, const FloatArray &y);
    /// The stress s (xx, yy, xy) in the material axes x, y (unit vectors in the element plane) in the element axes.
    static FloatArrayF< 3 >computeStressInElementAxes(const FloatArrayF< 3 > &s, const FloatArray &x, const FloatArray &y);
    void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    
protected:
    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx = 1, int upperIndx = ALL_STRAINS) override;
    void computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer) override;
};


class PlaneStrainElement : public Structural2DElement
{
public:
    PlaneStrainElement(int n, Domain *d);
    virtual ~PlaneStrainElement() { }
    MaterialMode giveMaterialMode() override { return _PlaneStrain; }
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
    /// The strain e (xx, yy, zz, xy; element axes) in the material axes x, y (unit vectors in the element plane).
    static FloatArrayF< 4 >computeStrainInMaterialAxes(const FloatArray &e, const FloatArray &x, const FloatArray &y);
    /// The stress s (xx, yy, zz, xy) in the material axes x, y (unit vectors in the element plane) in the element axes.
    static FloatArrayF< 4 >computeStressInElementAxes(const FloatArrayF< 4 > &s, const FloatArray &x, const FloatArray &y);
    void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;

protected:
    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx = 1, int upperIndx = ALL_STRAINS) override;
    void computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer) override;
};


class AxisymElement : public Structural2DElement
{
public:
    AxisymElement(int n, Domain *d);
    virtual ~AxisymElement() { }
    MaterialMode giveMaterialMode() override { return _3dMat; }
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
    /// The strain e (6 components, Voigt order; z the hoop direction; element axes) in the material axes x, y (unit vectors in the element plane).
    static FloatArrayF< 6 >computeStrainInMaterialAxes(const FloatArray &e, const FloatArray &x, const FloatArray &y);
    /**
     * The stress s (6 components, Voigt order; z the hoop direction) in the material axes x, y (unit vectors in the r-z
     * plane) in the element axes.
     */
    static FloatArrayF< 6 >computeStressInElementAxes(const FloatArrayF< 6 > &s, const FloatArray &x, const FloatArray &y);
    void computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;
    void computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep) override;

    double giveCharacteristicLength(const FloatArray &crackToNormalPlane) override;
    double computeVolumeAround(GaussPoint *gp) override;

protected:
    void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx = 1, int upperIndx = ALL_STRAINS) override;
    void computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer) override;
    void computeGaussPoints() override;
    double computeEdgeVolumeAround(GaussPoint *gp, int iEdge) override;
};
} // end namespace oofem
#endif // structural2delement_h
