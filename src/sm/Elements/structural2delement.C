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

#include "sm/Elements/structural2delement.h"
#include "sm/Elements/solid2dloop.h"
#include "engngm.h"
#include "feinterpol2d.h"
#include "gausspoint.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "gaussintegrationrule.h"
#include "mathfem.h"
#include "parametermanager.h"
#include "paramkey.h"

namespace oofem {

ParamKey Structural2DElement::IPK_Structural2DElement_materialCoordinateSystem("matcs");

Structural2DElement::Structural2DElement(int n, Domain *aDomain) :
    NLStructuralElement(n, aDomain),
    matRotation(false)
{
    cellGeometryWrapper = NULL;
}

Structural2DElement::~Structural2DElement()
{
    if ( cellGeometryWrapper ) {
        delete cellGeometryWrapper;
    }
}


void
Structural2DElement::initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    ParameterManager &ppm = domain->elementPPM;
    NLStructuralElement::initializeFrom(ir, priority);
    PM_CHECK_FLAG_AND_REPORT(ppm, ir, this->number, IPK_Structural2DElement_materialCoordinateSystem, priority, matRotation) ;
}


void
Structural2DElement::postInitialize()
{
    // Element must be created before giveNumberOfNodes can be called
    StructuralElement::postInitialize();
    this->numberOfDofMans = this->giveNumberOfNodes();
    if ( this->matRotation && this->nlGeometry != 0 ) {
        // the first Piola-Kirchhoff stress is not rotated to the material axes (only the small strain stress and the
        // tangents are)
        OOFEM_ERROR("material orientation (matcs) is not supported at large deformations (nlgeo): the first Piola-Kirchhoff stress is not rotated to the material axes (element %d)",
                    this->giveNumber() );
    }
}


int
Structural2DElement::giveNumberOfNodes() const
{
    return numberOfDofMans;//this->giveInterpolation()->giveNumberOfNodes(this->giveGeometryType());
}


FEICellGeometry *
Structural2DElement::giveCellGeometryWrapper()
{
    if ( !cellGeometryWrapper ) {
        cellGeometryWrapper = new FEIElementGeometryWrapper(this);
    }

    return cellGeometryWrapper;
}


int
Structural2DElement::computeNumberOfDofs()
{
    ///@todo move one hiearchy up and generalize
    IntArray dofIdMask;
    this->giveDofManDofIDMask(-1, dofIdMask); // ok for standard elements
    return this->giveInterpolation()->giveNumberOfNodes(this->giveGeometryType()) * dofIdMask.giveSize();
}


void
Structural2DElement::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = {
        D_u, D_v
    };
}


double
Structural2DElement::computeVolumeAround(GaussPoint *gp)
{
    // Computes the volume element dV associated with the given gp.

    double weight = gp->giveWeight();
    const FloatArray &lCoords = gp->giveNaturalCoordinates(); // local/natural coords of the gp (parent domain)
    double detJ = fabs(this->giveInterpolation()->giveTransformationJacobian(lCoords, * this->giveCellGeometryWrapper() ) );
    double thickness = this->giveCrossSection()->give(CS_Thickness, gp); // the cross section keeps track of the thickness

    return detJ * thickness * weight; // dV
}


void
Structural2DElement::giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord)
{
    const Solid2dSmallStrainLoop *loop = this->giveSmallStrainLoop();
    // one integration rule, as computeStiffnessMatrix and updateInternalState (the loop evaluates the default one)
    if ( loop && nlGeometry == 0 && integrationRulesArray.size() == 1 ) {
        loop->internalForces(* this, answer, tStep, useUpdatedGpRecord);
        if ( !this->isActivated(tStep) ) {
            // as the generic loop: the stresses are updated, but an inactive element gives no forces
            answer.zero();
        }
        return;
    }
    NLStructuralElement::giveInternalForcesVector(answer, tStep, useUpdatedGpRecord);
}


void
Structural2DElement::computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep)
{
    // one integration rule as the first branch of the generic loop; the AL formulation adds the initial stress
    // matrix there (also at small strains), which the fixed size loop does not
    const Solid2dSmallStrainLoop *loop = this->giveSmallStrainLoop();
    if ( loop && nlGeometry == 0 && integrationRulesArray.size() == 1 &&
         this->domain->giveEngngModel()->giveFormulation() != AL ) {
        if ( !this->isActivated(tStep) ) {
            answer.clear(); // as the generic loop
            return;
        }
        if ( loop->stiffness(* this, answer, rMode, tStep) ) {
            return;
        }
    }
    NLStructuralElement::computeStiffnessMatrix(answer, rMode, tStep);
}


void
Structural2DElement::updateInternalState(TimeStep *tStep)
{
    const Solid2dSmallStrainLoop *loop = this->giveSmallStrainLoop();
    if ( loop && nlGeometry == 0 && integrationRulesArray.size() == 1 ) {
        loop->updateInternalState(* this, tStep);
        return;
    }
    NLStructuralElement::updateInternalState(tStep);
}


void
Structural2DElement::computeGaussPoints()
{
    // Sets up the integration rule array which contains all the Gauss points
    // Default: create one integration rule
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 3);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], this->numberOfGaussPoints, this);
    }
}


void
Structural2DElement::giveMaterialOrientationAt(FloatArray &x, FloatArray &y, const FloatArray &lcoords)
{
    if ( this->elemLocalCS.isNotEmpty() ) { // User specified orientation
        x = Vec2(
            elemLocalCS.at(1, 1), elemLocalCS.at(2, 1)
        );
        y = Vec2(
            -x(1), x(0)
        );
    } else {
        FloatMatrix jac;
        this->giveInterpolation()->giveJacobianMatrixAt(jac, lcoords, * this->giveCellGeometryWrapper() );
        x.beColumnOf(jac, 1); // This is {dx/dxi, dy/dxi, dz/dxi}
        x.normalize();
        y = Vec2(
            -x(1), x(0)
        );
    }
}


double
Structural2DElement::giveCharacteristicLength(const FloatArray &normalToCrackPlane)
{
    return this->giveCharacteristicLengthForPlaneElements(normalToCrackPlane);
}



// Edge support

void
Structural2DElement::giveEdgeDofMapping(IntArray &answer, int iEdge) const
{
    /*
     * provides dof mapping of local edge dofs (only nonzero are taken into account)
     * to global element dofs
     */
    const auto &eNodes = static_cast< FEInterpolation2d * >( this->giveInterpolation() )->computeLocalEdgeMapping(iEdge);

    answer.resize(eNodes.giveSize() * 2);
    for ( int i = 1; i <= eNodes.giveSize(); i++ ) {
        answer.at(i * 2 - 1) = eNodes.at(i) * 2 - 1;
        answer.at(i * 2) = eNodes.at(i) * 2;
    }
}


double
Structural2DElement::computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    /* Returns the line element ds associated with the given gp on the specific edge.
     * Note: The name is misleading since there is no volume to speak of in this case.
     * The returned value is used for integration of a line integral (external forces).
     */
    double detJ = static_cast< FEInterpolation2d * >( this->giveInterpolation() )->
                  edgeGiveTransformationJacobian(iEdge, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );
    return detJ * gp->giveWeight();
}


int
Structural2DElement::computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp)
{
    // returns transformation matrix from
    // edge local coordinate system
    // to element local c.s
    // (same as global c.s in this case)
    //
    // i.e. f(element local) = T * f(edge local)
    //
    FloatArray normal(2);

    static_cast< FEInterpolation2d * >( this->giveInterpolation() )->
    edgeEvalNormal(normal, iEdge, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );

    answer.resize(2, 2);
    answer.zero();
    answer.at(1, 1) = normal.at(2);
    answer.at(1, 2) = normal.at(1);
    answer.at(2, 1) = -normal.at(1);
    answer.at(2, 2) = normal.at(2);

    return 1;
}


// Plane stress

PlaneStressElement::PlaneStressElement(int n, Domain *aDomain) :
    Structural2DElement(n, aDomain)
    // Constructor. Creates an element with number n, belonging to aDomain.
{}


void
PlaneStressElement::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx, int upperIndx)
{
    FEInterpolation *interp = this->giveInterpolation();
    FloatMatrix dNdx;
    interp->evaldNdx(dNdx, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );

    answer.resize(3, dNdx.giveNumberOfRows() * 2);
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at(1, i * 2 - 1) = dNdx.at(i, 1);
        answer.at(2, i * 2 - 0) = dNdx.at(i, 2);

        answer.at(3, 2 * i - 1) = dNdx.at(i, 2);
        answer.at(3, 2 * i - 0) = dNdx.at(i, 1);
    }
}


void
PlaneStressElement::computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer)
{
    // Returns the [ 4 x (nno*2) ] displacement gradient matrix {BH} of the receiver,
    // evaluated at gp.
    /// @todo not checked if correct

    FloatMatrix dNdx;
    this->giveInterpolation()->evaldNdx(dNdx, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );

    answer.resize(4, dNdx.giveNumberOfRows() * 2);
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at(1, 2 * i - 1) = dNdx.at(i, 1);     // du/dx -1
        answer.at(2, 2 * i - 0) = dNdx.at(i, 2);     // dv/dy -2
        answer.at(3, 2 * i - 1) = dNdx.at(i, 2);     // du/dy -6
        answer.at(4, 2 * i - 0) = dNdx.at(i, 1);     // dv/dx -9
    }
}


void
PlaneStressElement::computeStressVector(FloatArray &answer, const FloatArray &e, GaussPoint *gp, TimeStep *tStep)
{
    if ( this->matRotation ) {
        // the stress kept by the status is in the material axes (see giveStatusStressVector)
        FloatArray x, y;
        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        // Transform to material c.s.
        FloatArrayF< 3 >rotStrain = computeStrainInMaterialAxes(e, x, y);

        auto s = this->giveStructuralCrossSection()->giveRealStress_PlaneStress(rotStrain, gp, tStep);

        answer = computeStressInElementAxes(s, x, y);
    } else {
        answer = this->giveStructuralCrossSection()->giveRealStress_PlaneStress(e, gp, tStep);
    }
}


FloatArrayF< 3 >
PlaneStressElement::computeStrainInMaterialAxes(const FloatArray &e, const FloatArray &x, const FloatArray &y)
{
    return {
        e [ 0 ] * x [ 0 ] * x [ 0 ] + e [ 2 ] * x [ 0 ] * x [ 1 ] + e [ 1 ] * x [ 1 ] * x [ 1 ],
        e [ 0 ] * y [ 0 ] * y [ 0 ] + e [ 2 ] * y [ 0 ] * y [ 1 ] + e [ 1 ] * y [ 1 ] * y [ 1 ],
        2 * e [ 0 ] * x [ 0 ] * y [ 0 ] + 2 * e [ 1 ] * x [ 1 ] * y [ 1 ] + e [ 2 ] * ( x [ 1 ] * y [ 0 ] + x [ 0 ] * y [ 1 ] )
    };
}


bool
PlaneStressElement::giveStrainInMaterialAxes(FloatArray &answer, const FloatArray &strain, GaussPoint *gp)
{
    if ( !this->matRotation ) {
        return false;
    }
    FloatArray x, y;
    this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
    answer = computeStrainInMaterialAxes(strain, x, y);
    return true;
}


FloatArrayF< 3 >
PlaneStressElement::computeStressInElementAxes(const FloatArrayF< 3 > &s, const FloatArray &x, const FloatArray &y)
{
    return {
        s [ 0 ] * x [ 0 ] * x [ 0 ] + 2 * s [ 2 ] * x [ 0 ] * y [ 0 ] + s [ 1 ] * y [ 0 ] * y [ 0 ],
        s [ 0 ] * x [ 1 ] * x [ 1 ] + 2 * s [ 2 ] * x [ 1 ] * y [ 1 ] + s [ 1 ] * y [ 1 ] * y [ 1 ],
        s [ 1 ] * y [ 0 ] * y [ 1 ] + s [ 0 ] * x [ 0 ] * x [ 1 ] + s [ 2 ] * ( x [ 1 ] * y [ 0 ] + x [ 0 ] * y [ 1 ] )
    };
}

void
PlaneStressElement::giveStatusStressVector(FloatArray &answer, GaussPoint *gp)
{
    Structural2DElement::giveStatusStressVector(answer, gp);
    if ( this->matRotation && answer.giveSize() > 0 ) {
        // the status keeps the stress in the material axes
        if ( answer.giveSize() == 6 ) {
            // a material evaluated by its 3D implementation keeps the full stress: that of the material mode
            FloatArray full = std::move(answer);
            StructuralMaterial::giveReducedSymVectorForm(answer, full, gp->giveMaterialMode() );
        }
        if ( answer.giveSize() != 3 ) {
            OOFEM_ERROR("stress of the material status has %d components, 3 expected (element %d)", answer.giveSize(),
                        this->giveNumber() );
        }
        FloatArray x, y;
        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        answer = computeStressInElementAxes(FloatArrayF< 3 >(answer), x, y);
    }
}


void
PlaneStressElement::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_PlaneStress(rMode, gp, tStep);
    if ( this->matRotation ) {
        FloatArray x, y;
        FloatMatrix Q;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );

        Q = FloatMatrix({
            { x(0) * x(0), x(1) * x(1), x(0) * x(1) },
            { y(0) * y(0), y(1) * y(1), y(0) * y(1) },
            { 2 * x(0) * y(0), 2 * x(1) * y(1), x(1) * y(0) + x(0) * y(1) }
        });
        answer.rotatedWith(Q, 't');
    }
}

void
PlaneStressElement::computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_dPdF_PlaneStress(rMode, gp, tStep);
    if ( this->matRotation ) {
        FloatArray x, y;
        FloatMatrix Q;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );

        Q = FloatMatrix({
            { x(0) * x(0), x(1) * x(1), x(0) * x(1), x(1) * x(0) },
            { y(0) * y(0), y(1) * y(1), y(0) * y(1), y(1) * y(0) },
            { x(0) * y(0), x(1) * y(1), x(0) * y(1), x(1) * y(0) },
            { y(0) * x(0), y(1) * x(1), y(0) * x(1), y(1) * x(0) }
        });
        answer.rotatedWith(Q, 't');
    }
}


// Plane strain


PlaneStrainElement::PlaneStrainElement(int n, Domain *aDomain) :
    Structural2DElement(n, aDomain)
    // Constructor. Creates an element with number n, belonging to aDomain.
{}


void
PlaneStrainElement::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int lowerIndx, int upperIndx)
// Returns the [ 4 x (nno*2) ] strain-displacement matrix {B} of the receiver,
// evaluated at gp.
{
    FEInterpolation *interp = this->giveInterpolation();
    FloatMatrix dNdx;
    interp->evaldNdx(dNdx, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );


    answer.resize(4, dNdx.giveNumberOfRows() * 2);
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at(1, i * 2 - 1) = dNdx.at(i, 1);
        answer.at(2, i * 2 - 0) = dNdx.at(i, 2);

        answer.at(4, 2 * i - 1) = dNdx.at(i, 2);
        answer.at(4, 2 * i - 0) = dNdx.at(i, 1);
    }
}


void
PlaneStrainElement::computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer)
{
    // Returns the [ 5 x (nno*2) ] displacement gradient matrix {BH} of the receiver,
    // evaluated at gp: the rows of the plane strain deformation gradient (StructuralMaterial::giveVoigtVectorMask,
    // xx, yy, zz, xy, yx); the row zz (dw/dz) is zero.

    FloatMatrix dNdx;
    this->giveInterpolation()->evaldNdx(dNdx, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );

    answer.resize(5, dNdx.giveNumberOfRows() * 2);
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at(1, 2 * i - 1) = dNdx.at(i, 1);     // du/dx -1
        answer.at(2, 2 * i - 0) = dNdx.at(i, 2);     // dv/dy -2
        answer.at(4, 2 * i - 1) = dNdx.at(i, 2);     // du/dy -6
        answer.at(5, 2 * i - 0) = dNdx.at(i, 1);     // dv/dx -9
    }
}


void
PlaneStrainElement::computeStressVector(FloatArray &answer, const FloatArray &e, GaussPoint *gp, TimeStep *tStep)
{
    if ( this->matRotation ) {
        // the stress kept by the status is in the material axes (see giveStatusStressVector)
        FloatArray x, y;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        // Transform to material c.s.
        FloatArrayF< 4 >rotStrain = computeStrainInMaterialAxes(e, x, y);
        auto s = this->giveStructuralCrossSection()->giveRealStress_PlaneStrain(rotStrain, gp, tStep);
        answer = computeStressInElementAxes(s, x, y);
    } else {
        answer = this->giveStructuralCrossSection()->giveRealStress_PlaneStrain(e, gp, tStep);
    }
}


FloatArrayF< 4 >
PlaneStrainElement::computeStrainInMaterialAxes(const FloatArray &e, const FloatArray &x, const FloatArray &y)
{
    return {
        e [ 0 ] * x [ 0 ] * x [ 0 ] + e [ 3 ] * x [ 0 ] * x [ 1 ] + e [ 1 ] * x [ 1 ] * x [ 1 ],
        e [ 0 ] * y [ 0 ] * y [ 0 ] + e [ 3 ] * y [ 0 ] * y [ 1 ] + e [ 1 ] * y [ 1 ] * y [ 1 ],
        e [ 2 ],
        2 * e [ 0 ] * x [ 0 ] * y [ 0 ] + 2 * e [ 1 ] * x [ 1 ] * y [ 1 ] + e [ 3 ] * ( x [ 1 ] * y [ 0 ] + x [ 0 ] * y [ 1 ] )
    };
}


bool
PlaneStrainElement::giveStrainInMaterialAxes(FloatArray &answer, const FloatArray &strain, GaussPoint *gp)
{
    if ( !this->matRotation ) {
        return false;
    }
    FloatArray x, y;
    this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
    answer = computeStrainInMaterialAxes(strain, x, y);
    return true;
}


FloatArrayF< 4 >
PlaneStrainElement::computeStressInElementAxes(const FloatArrayF< 4 > &s, const FloatArray &x, const FloatArray &y)
{
    return {
        s [ 0 ] * x [ 0 ] * x [ 0 ] + 2 * s [ 3 ] * x [ 0 ] * y [ 0 ] + s [ 1 ] * y [ 0 ] * y [ 0 ],
        s [ 0 ] * x [ 1 ] * x [ 1 ] + 2 * s [ 3 ] * x [ 1 ] * y [ 1 ] + s [ 1 ] * y [ 1 ] * y [ 1 ],
        s [ 2 ],
        y [ 1 ] * ( s [ 3 ] * x [ 0 ] + s [ 1 ] * y [ 0 ] ) + x [ 1 ] * ( s [ 0 ] * x [ 0 ] + s [ 3 ] * y [ 0 ] )
    };
}

void
PlaneStrainElement::giveStatusStressVector(FloatArray &answer, GaussPoint *gp)
{
    Structural2DElement::giveStatusStressVector(answer, gp);
    if ( this->matRotation && answer.giveSize() > 0 ) {
        // the status keeps the stress in the material axes
        if ( answer.giveSize() == 6 ) {
            // a material evaluated by its 3D implementation keeps the full stress: that of the material mode
            FloatArray full = std::move(answer);
            StructuralMaterial::giveReducedSymVectorForm(answer, full, gp->giveMaterialMode() );
        }
        if ( answer.giveSize() != 4 ) {
            OOFEM_ERROR("stress of the material status has %d components, 4 expected (element %d)", answer.giveSize(),
                        this->giveNumber() );
        }
        FloatArray x, y;
        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        answer = computeStressInElementAxes(FloatArrayF< 4 >(answer), x, y);
    }
}


void
PlaneStrainElement::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_PlaneStrain(rMode, gp, tStep);
    if ( this->matRotation ) {
        FloatArray x, y;
        FloatMatrix Q;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        Q = FloatMatrix({
            { x(0) * x(0), x(1) * x(1), 0, x(0) * x(1) },
            { y(0) * y(0), y(1) * y(1), 0, y(0) * y(1) },
            { 0, 0, 1, 0 },
            { 2 * x(0) * y(0), 2 * x(1) * y(1), 0, x(1) * y(0) + x(0) * y(1) }
        });

        answer.rotatedWith(Q, 't');
    }
}


void
PlaneStrainElement::computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_dPdF_PlaneStrain(rMode, gp, tStep);
    if ( this->matRotation ) {
        FloatArray x, y;
        FloatMatrix Q;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );

        Q = FloatMatrix({
            { x(0) * x(0), x(1) * x(1), 0, x(0) * x(1), x(1) * x(0) },
            { y(0) * y(0), y(1) * y(1), 0, y(0) * y(1), y(1) * y(0) },
            { 0, 0, 1, 0, 0           },
            { x(0) * y(0), x(1) * y(1), 0, x(0) * y(1), x(1) * y(0) },
            { y(0) * x(0), y(1) * x(1), 0, y(0) * x(1), y(1) * x(0) }
        });
        answer.rotatedWith(Q, 't');
    }
}


// Axisymmetry

AxisymElement::AxisymElement(int n, Domain *aDomain) :
    Structural2DElement(n, aDomain)
    // Constructor. Creates an element with number n, belonging to aDomain.
{
    //nlGeometry = 0; // Geometrical nonlinearities disabled as default
}


double
AxisymElement::giveCharacteristicLength(const FloatArray &normalToCrackPlane)
//
// returns receiver's characteristic length for crack band models
// for a crack formed in the plane with normal normalToCrackPlane.
//
{
    return this->giveCharacteristicLengthForAxisymmElements(normalToCrackPlane);
}


double
AxisymElement::computeVolumeAround(GaussPoint *gp)
// Returns the portion of the receiver which is attached to gp.
{
    // note: radius is accounted by interpolation (of Fei2d*Axi type)
    double determinant = fabs(static_cast< FEInterpolation2d * >( this->giveInterpolation() )->
                              giveTransformationJacobian(gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() ) );

    double weight = gp->giveWeight();
    return determinant * weight;
}


void
AxisymElement::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int li, int ui)
//
// Returns the [ 6 x (nno*2) ] strain-displacement matrix {B} of the receiver,
// evaluated at gp.
// (epsilon_x,epsilon_y,...,Gamma_xy) = B . r
// r = ( u1,v1,u2,v2,u3,v3,u4,v4)
{
    FEInterpolation *interp = this->giveInterpolation();

    FloatArray N;
    interp->evalN(N, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );
    double r = 0.0;
    for ( int i = 1; i <= this->giveNumberOfDofManagers(); i++ ) {
        double x = this->giveNode(i)->giveCoordinate(1);
        r += x * N.at(i);
    }

    FloatMatrix dNdx;
    interp->evaldNdx(dNdx, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );
    answer.resize(6, dNdx.giveNumberOfRows() * 2);
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at(1, i * 2 - 1) = dNdx.at(i, 1);
        answer.at(2, i * 2 - 0) = dNdx.at(i, 2);
        answer.at(3, i * 2 - 1) = N.at(i) / r;
        answer.at(6, 2 * i - 1) = dNdx.at(i, 2);
        answer.at(6, 2 * i - 0) = dNdx.at(i, 1);
    }
}


void
AxisymElement::computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer)
// Returns the [ 9 x (nno*2) ] displacement gradient matrix {BH} of the receiver,
// evaluated at gp.
// BH matrix  -  9 rows : du/dx, dv/dy, dw/dz = u/r, 0, 0, du/dy,  0, 0, dv/dx
// (dw/dz = u/r also for large deformations: the hoop stretch is (r + u) / r)
{
    FloatArray n;
    FloatMatrix dnx;
    FEInterpolation2d *interp = static_cast< FEInterpolation2d * >( this->giveInterpolation() );

    interp->evalN(n, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );
    interp->evaldNdx(dnx, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );


    int nRows = dnx.giveNumberOfRows();
    answer.resize(9, nRows * 2);
    answer.zero();

    double r = 0., x;
    for ( int i = 1; i <= this->giveNumberOfDofManagers(); i++ ) {
        x  = this->giveNode(i)->giveCoordinate(1);
        r += x * n.at(i);
    }


    // mode is _3dMat (rows xx, yy, zz, yz, xz, xy, zy, zx, yx): rows 4, 5, 7 and 8 are zero; node i has the
    // columns 2i-1 (u, radial) and 2i (v, axial)
    for ( int i = 1; i <= nRows; i++ ) {
        answer.at(1, 2 * i - 1) = dnx.at(i, 1);     // du/dx
        answer.at(2, 2 * i - 0) = dnx.at(i, 2);     // dv/dy
        answer.at(6, 2 * i - 1) = dnx.at(i, 2);     // du/dy
        answer.at(9, 2 * i - 0) = dnx.at(i, 1);     // dv/dx
    }

    for ( int i = 0; i < this->giveNumberOfDofManagers(); i++ ) {
        answer.at(3, 2 * i + 1) = n.at(i + 1) / r;
    }
}


double
AxisymElement::computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    FloatArray c(2);
    double result = static_cast< FEInterpolation2d * >( this->giveInterpolation() )->
                    edgeGiveTransformationJacobian(iEdge, gp->giveNaturalCoordinates(), * this->giveCellGeometryWrapper() );


    return result * gp->giveWeight();
    // note: radius taken into account by Fei*Axi interpolation
}


void
AxisymElement::computeGaussPoints()
{
    // Sets up the integration rule array which contains all the Gauss points
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 6);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], this->numberOfGaussPoints, this);
    }
}

void
AxisymElement::computeStressVector(FloatArray &answer, const FloatArray &e, GaussPoint *gp, TimeStep *tStep)
{
    if ( this->matRotation ) {
        // the stress kept by the status is in the material axes (see giveStatusStressVector)
        FloatArray x, y;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        // Transform to material c.s.
        FloatArrayF< 6 >rotStrain = computeStrainInMaterialAxes(e, x, y);
        auto s = this->giveStructuralCrossSection()->giveRealStress_3d(rotStrain, gp, tStep);
        answer = computeStressInElementAxes(s, x, y);
    } else {
        answer = this->giveStructuralCrossSection()->giveRealStress_3d(e, gp, tStep);
    }
}


FloatArrayF< 6 >
AxisymElement::computeStrainInMaterialAxes(const FloatArray &e, const FloatArray &x, const FloatArray &y)
{
    return {
        e [ 0 ] * x [ 0 ] * x [ 0 ] + e [ 5 ] * x [ 0 ] * x [ 1 ] + e [ 1 ] * x [ 1 ] * x [ 1 ],
        e [ 0 ] * y [ 0 ] * y [ 0 ] + e [ 5 ] * y [ 0 ] * y [ 1 ] + e [ 1 ] * y [ 1 ] * y [ 1 ],
        e [ 2 ],
        e [ 4 ] * y [ 0 ] + e [ 3 ] * y [ 1 ],
        e [ 4 ] * x [ 0 ] + e [ 3 ] * x [ 1 ],
        2 * e [ 0 ] * x [ 0 ] * y [ 0 ] + 2 * e [ 1 ] * x [ 1 ] * y [ 1 ] + e [ 5 ] * ( x [ 1 ] * y [ 0 ] + x [ 0 ] * y [ 1 ] )
    };
}


bool
AxisymElement::giveStrainInMaterialAxes(FloatArray &answer, const FloatArray &strain, GaussPoint *gp)
{
    if ( !this->matRotation ) {
        return false;
    }
    FloatArray x, y;
    this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
    answer = computeStrainInMaterialAxes(strain, x, y);
    return true;
}


FloatArrayF< 6 >
AxisymElement::computeStressInElementAxes(const FloatArrayF< 6 > &s, const FloatArray &x, const FloatArray &y)
{
    return {
        s [ 0 ] * x [ 0 ] * x [ 0 ] + 2 * s [ 5 ] * x [ 0 ] * y [ 0 ] + s [ 1 ] * y [ 0 ] * y [ 0 ],
        s [ 0 ] * x [ 1 ] * x [ 1 ] + 2 * s [ 5 ] * x [ 1 ] * y [ 1 ] + s [ 1 ] * y [ 1 ] * y [ 1 ],
        s [ 2 ],
        s [ 4 ] * x [ 1 ] + s [ 3 ] * y [ 1 ],
        s [ 4 ] * x [ 0 ] + s [ 3 ] * y [ 0 ],
        y [ 1 ] * ( s [ 5 ] * x [ 0 ] + s [ 1 ] * y [ 0 ] ) + x [ 1 ] * ( s [ 0 ] * x [ 0 ] + s [ 5 ] * y [ 0 ] )
    };
}

void
AxisymElement::giveStatusStressVector(FloatArray &answer, GaussPoint *gp)
{
    Structural2DElement::giveStatusStressVector(answer, gp);
    if ( this->matRotation && answer.giveSize() > 0 ) {
        // the status keeps the stress in the material axes
        if ( answer.giveSize() != 6 ) {
            OOFEM_ERROR("stress of the material status has %d components, 6 expected (element %d)", answer.giveSize(),
                        this->giveNumber() );
        }
        FloatArray x, y;
        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        answer = computeStressInElementAxes(FloatArrayF< 6 >(answer), x, y);
    }
}


void
AxisymElement::computeConstitutiveMatrixAt(FloatMatrix &answer,
                                           MatResponseMode rMode, GaussPoint *gp,
                                           TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_3d(rMode, gp, tStep);
    if ( this->matRotation ) {
        FloatArray x, y;
        FloatMatrix Q;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        Q = FloatMatrix({
            { x(0) * x(0), x(1) * x(1), 0, 0, 0, x(0) * x(1) },
            { y(0) * y(0), y(1) * y(1), 0, 0, 0, y(0) * y(1) },
            { 0, 0, 1, 0, 0, 0 },
            { 0, 0, 0, y(1), y(0), 0 },
            { 0, 0, 0, x(1), x(0), 0 },
            { 2 * x(0) * y(0), 2 * x(1) * y(1), 0, 0, 0, x(1) * y(0) + x(0) * y(1) }
        });

        answer.rotatedWith(Q, 't');
    }
}

void
AxisymElement::computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_dPdF_3d(rMode, gp, tStep);
    if ( this->matRotation ) {
        FloatArray x, y;
        FloatMatrix Q;

        this->giveMaterialOrientationAt(x, y, gp->giveNaturalCoordinates() );
        Q = FloatMatrix({
            { x(0) * x(0), x(1) * x(1), 0, 0,    0,    x(0) * x(1), 0, 0, x(1) * x(0) },
            { y(0) * y(0), y(1) * y(1), 0, 0,    0,    y(0) * y(1), 0, 0, y(1) * y(0) },
            { 0,           0,           1, 0,    0,    0,           0, 0, 0           },
            { 0,           0,           0, y(1), y(0), 0,           0, 0, 0 },
            { 0, 0, 0, x(1), x(0), 0 },
            { 2 * x(0) * y(0), 2 * x(1) * y(1), 0, 0, 0, x(1) * y(0) + x(0) * y(1) }
        });

        answer.rotatedWith(Q, 't');
    }
}
} // end namespace oofem
