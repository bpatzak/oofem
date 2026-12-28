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

#include "sm/Elements/structural3delement.h"
#include "batch/batchmanager.h"
#include "sm/Elements/solid3dloop.h"
#include "engngm.h"
#include "feinterpol3d.h"
#include "gausspoint.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "gaussintegrationrule.h"
#include "mathfem.h"
#include "parametermanager.h"
#include "paramkey.h"

namespace oofem {

namespace {
/**
 * Before an object oriented evaluation of a batched element: the temp state of the last batched evaluation into its
 * statuses (BatchManager::pushTempState), which the material kernels of the batch keep in their arrays until the end
 * of the step (e.g. NonLinearDynamic computes K v by the elements between the batched evaluations).
 */
void pushBatchTempState(Element &e)
{
    if ( const BatchManager *bm = e.giveDomain()->giveBatchManager() ) {
        bm->pushTempState(e);
    }
}
} // end anonymous namespace



Structural3DElement::Structural3DElement(int n, Domain *aDomain) :
    NLStructuralElement(n, aDomain)
{}


void
Structural3DElement::postInitialize()
{
    NLStructuralElement::postInitialize();
    if ( this->matRotation && this->nlGeometry != 0 ) {
        // the first Piola-Kirchhoff stress is not rotated to the material axes (only the small strain stress and the
        // tangents are)
        OOFEM_ERROR("material orientation (matcs) is not supported at large deformations (nlgeo): the first Piola-Kirchhoff stress is not rotated to the material axes (element %d)",
                    this->giveNumber() );
    }
    this->checkMaterialOrientation();
}


void
Structural3DElement::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int li, int ui)
// Returns the [ 6 x (nno*3) ] strain-displacement matrix {B} of the receiver, eva-
// luated at gp.
// B matrix  -  6 rows : epsilon-X, epsilon-Y, epsilon-Z, gamma-YZ, gamma-ZX, gamma-XY  :
{
    FEInterpolation *interp = this->giveInterpolation();
    FloatMatrix dNdx;
    interp->evaldNdx(dNdx, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );

    answer.resize(6, dNdx.giveNumberOfRows() * 3);
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at(1, 3 * i - 2) = dNdx.at(i, 1);
        answer.at(2, 3 * i - 1) = dNdx.at(i, 2);
        answer.at(3, 3 * i - 0) = dNdx.at(i, 3);

        answer.at(5, 3 * i - 2) = answer.at(4, 3 * i - 1) = dNdx.at(i, 3);
        answer.at(6, 3 * i - 2) = answer.at(4, 3 * i - 0) = dNdx.at(i, 2);
        answer.at(6, 3 * i - 1) = answer.at(5, 3 * i - 0) = dNdx.at(i, 1);
    }
}



void
Structural3DElement::computeBHmatrixAt(GaussPoint *gp, FloatMatrix &answer)
// Returns the [ 9 x (nno * 3) ] displacement gradient matrix {BH} of the receiver,
// evaluated at gp.
// BH matrix  -  9 rows : du/dx, dv/dy, dw/dz, dv/dz, du/dz, du/dy, dw/dy, dw/dx, dv/dx
{
    FEInterpolation *interp = this->giveInterpolation();
    FloatMatrix dNdx;
    interp->evaldNdx(dNdx, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );

    answer.resize(9, dNdx.giveNumberOfRows() * 3);
    answer.zero();

    for ( int i = 1; i <= dNdx.giveNumberOfRows(); i++ ) {
        answer.at(1, 3 * i - 2) = dNdx.at(i, 1);     // du/dx
        answer.at(2, 3 * i - 1) = dNdx.at(i, 2);     // dv/dy
        answer.at(3, 3 * i - 0) = dNdx.at(i, 3);     // dw/dz
        answer.at(4, 3 * i - 1) = dNdx.at(i, 3);     // dv/dz
        answer.at(7, 3 * i - 0) = dNdx.at(i, 2);     // dw/dy
        answer.at(5, 3 * i - 2) = dNdx.at(i, 3);     // du/dz
        answer.at(8, 3 * i - 0) = dNdx.at(i, 1);     // dw/dx
        answer.at(6, 3 * i - 2) = dNdx.at(i, 2);     // du/dy
        answer.at(9, 3 * i - 1) = dNdx.at(i, 1);     // dv/dx
    }
}


void
Structural3DElement::computeInitialStressMatrix(FloatMatrix &answer, TimeStep *tStep)
{
    FloatArray stress;
    FloatMatrix B, DB, stress_ident;

    answer.clear();
    stress_ident.resize(9, 9);
    // assemble initial stress matrix
    for ( auto &gp : * this->giveDefaultIntegrationRulePtr() ) {
        if ( this->hasMaterialOrientation() ) {
            // the status keeps the stress in the material axes (matcs): rotated to the element axes
            this->giveStatusStressVector(stress, gp);
        } else {
            // This function fetches the full form of the tensor
            this->giveIPValue(stress, gp, IST_StressTensor, tStep);
        }
        stress_ident.zero();
        if ( stress.giveSize() ) {
            // Construct the stress_ident matrix
            // product answer_ijkl = delta_ik * sigma_jl
            /*ij      11       22     33     23   13     12       32     31     21
             * kl
             * 11  [ sig11,     0,     0,     0, sig13, sig12,     0,     0,     0]
             * 22  [     0, sig22,     0, sig23,     0,     0,     0,     0, sig12]
             * 33  [     0,     0, sig33,     0,     0,     0, sig23, sig13,     0]
             * 23  [     0, sig23,     0, sig33,     0,     0,     0,     0, sig13]
             * 13  [ sig13,     0,     0,     0, sig33, sig23,     0,     0,     0]
             * 12  [ sig12,     0,     0,     0, sig23, sig22,     0,     0,     0]
             * 32  [     0,     0, sig23,     0,     0,     0, sig22, sig12,     0]
             * 31  [     0,     0, sig13,     0,     0,     0, sig12, sig11,     0]
             * 21  [     0, sig12,     0, sig13,     0,     0,     0,     0, sig11]
             */

            stress_ident.at(1, 1) = stress.at(1);
            stress_ident.at(1, 5) = stress.at(5);
            stress_ident.at(1, 6) = stress.at(6);

            stress_ident.at(2, 2) = stress.at(2);
            stress_ident.at(2, 4) = stress.at(4);
            stress_ident.at(2, 9) = stress.at(6);

            stress_ident.at(3, 3) = stress.at(3);
            stress_ident.at(3, 7) = stress.at(4);
            stress_ident.at(3, 8) = stress.at(5);

            stress_ident.at(4, 2) = stress.at(4);
            stress_ident.at(4, 4) = stress.at(3);
            stress_ident.at(4, 9) = stress.at(5);

            stress_ident.at(5, 1) = stress.at(5);
            stress_ident.at(5, 5) = stress.at(3);
            stress_ident.at(5, 6) = stress.at(4);

            stress_ident.at(6, 1) = stress.at(6);
            stress_ident.at(6, 5) = stress.at(4);
            stress_ident.at(6, 6) = stress.at(2);

            stress_ident.at(7, 3) = stress.at(4);
            stress_ident.at(7, 7) = stress.at(2);
            stress_ident.at(7, 8) = stress.at(6);

            stress_ident.at(8, 3) = stress.at(5);
            stress_ident.at(8, 7) = stress.at(6);
            stress_ident.at(8, 8) = stress.at(1);

            stress_ident.at(9, 2) = stress.at(6);
            stress_ident.at(9, 4) = stress.at(5);
            stress_ident.at(9, 9) = stress.at(1);
        }

        // tested by matcs_linstab3d (critical loads of a column; they converge to the Euler load under refinement)
        this->computeBHmatrixAt(gp, B);
        DB.beProductOf(stress_ident, B);
        answer.plusProductUnsym(B, DB,  this->computeVolumeAround(gp) );
    }
}



MaterialMode
Structural3DElement::giveMaterialMode()
{
    return _3dMat;
}


FloatMatrixF< 3, 3 >
Structural3DElement::giveMaterialAxesAt(GaussPoint *gp)
{
    if ( this->elemLocalCS.isNotEmpty() ) { // User specified orientation (columns: the axes)
        return FloatMatrixF< 3, 3 >(this->elemLocalCS);
    }
    ///@todo This is subject to change. I'm not sure which is the best way to define a local c.s.
    FloatMatrix jac;
    this->giveInterpolation()->giveJacobianMatrixAt(jac, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );
    FloatArrayF< 3 >x = { jac.at(1, 1), jac.at(2, 1), jac.at(3, 1) }; // {dx/dxi, dy/dxi, dz/dxi}
    FloatArrayF< 3 >help = { jac.at(1, 2), jac.at(2, 2), jac.at(3, 2) };
    x /= norm(x);
    auto z = cross(x, help); // Normal to the xi-eta plane.
    z /= norm(z);
    auto y = cross(z, x);
    return FloatMatrixF< 3, 3 >{ x [ 0 ], x [ 1 ], x [ 2 ],  y [ 0 ], y [ 1 ], y [ 2 ],  z [ 0 ], z [ 1 ], z [ 2 ] };
}


void
Structural3DElement::computeStressVector(FloatArray &answer, const FloatArray &e, GaussPoint *gp, TimeStep *tStep)
{
    FloatMatrix T;
    if ( this->giveStrainTransformationToMaterialAxesAt(T, gp) ) {
        // material orientation (matcs): the material is evaluated in the material axes, the stress kept by the status
        // is in the material axes (see giveStatusStressVector)
        FloatArray em;
        em.beProductOf(T, e);
        FloatArray s = this->giveStructuralCrossSection()->giveRealStress_3d(em, gp, tStep);
        answer.beTProductOf(T, s);
    } else {
        answer = this->giveStructuralCrossSection()->giveRealStress_3d(e, gp, tStep);
    }
}


void
Structural3DElement::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_3d(rMode, gp, tStep);
    FloatMatrix T;
    if ( this->giveStrainTransformationToMaterialAxesAt(T, gp) ) {
        answer.rotatedWith(T, 'n'); // T^T D T
    }
}


void
Structural3DElement::computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    // a material orientation (matcs) at large deformations is refused (Structural3DElement::postInitialize)
    answer = this->giveStructuralCrossSection()->giveStiffnessMatrix_dPdF_3d(rMode, gp, tStep);
}



void
Structural3DElement::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = {
        D_u, D_v, D_w
    };
}


int
Structural3DElement::computeNumberOfDofs()
{
    ///@todo move one hiearchy up and generalize
    IntArray dofIdMask;
    this->giveDofManDofIDMask(-1, dofIdMask); // ok for standard elements
    return this->giveInterpolation()->giveNumberOfNodes(this->giveGeometryType()) * dofIdMask.giveSize();
}


void
Structural3DElement::giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord)
{
    pushBatchTempState(* this);
    const Solid3dSmallStrainLoop *loop = this->giveSmallStrainLoop();
    // one integration rule, as computeStiffnessMatrix and updateInternalState (the loop evaluates the default one);
    // at large deformations not in the updated Lagrangian formulation (Cauchy stress, generic loop)
    if ( loop && integrationRulesArray.size() == 1 && ( nlGeometry == 0 || !this->isUpdatedLagrangian() ) ) {
        if ( nlGeometry == 0 ) {
            loop->internalForces(* this, answer, tStep, useUpdatedGpRecord);
        } else {
            loop->internalForcesF(* this, answer, tStep, useUpdatedGpRecord);
        }
        if ( !this->isActivated(tStep) ) {
            // as the generic loop: the stresses are updated, but an inactive element gives no forces
            answer.zero();
        }
        return;
    }
    NLStructuralElement::giveInternalForcesVector(answer, tStep, useUpdatedGpRecord);
}


bool
Structural3DElement::isTangentIndependentOfDisplacements() const
{
    // one integration rule as the first branch of the generic loop; the AL formulation adds the initial stress
    // matrix there (also at small strains), which the fixed size loop does not
    return this->giveSmallStrainLoop() && nlGeometry == 0 && integrationRulesArray.size() == 1 &&
           this->domain->giveEngngModel()->giveFormulation() != AL;
}


void
Structural3DElement::computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep)
{
    pushBatchTempState(* this);
    // the conditions of the fixed size loop (see isTangentIndependentOfDisplacements)
    const Solid3dSmallStrainLoop *loop = this->giveSmallStrainLoop();
    if ( this->isTangentIndependentOfDisplacements() ) {
        if ( !this->isActivated(tStep) ) {
            answer.clear(); // as the generic loop
            return;
        }
        if ( loop->stiffness(* this, answer, rMode, tStep) ) {
            return;
        }
    } else if ( loop && nlGeometry == 1 && integrationRulesArray.size() == 1 && !this->isUpdatedLagrangian() ) {
        // large deformations, total Lagrangian: BH^T (dP/dF) BH, without an initial stress matrix (as the generic loop)
        if ( !this->isActivated(tStep) ) {
            answer.clear();
            return;
        }
        if ( loop->stiffnessF(* this, answer, rMode, tStep) ) {
            return;
        }
    }
    NLStructuralElement::computeStiffnessMatrix(answer, rMode, tStep);
}


void
Structural3DElement::updateInternalState(TimeStep *tStep)
{
    pushBatchTempState(* this);
    const Solid3dSmallStrainLoop *loop = this->giveSmallStrainLoop();
    if ( loop && integrationRulesArray.size() == 1 ) {
        if ( nlGeometry == 0 ) {
            loop->updateInternalState(* this, tStep);
            return;
        } else if ( !this->isUpdatedLagrangian() ) {
            loop->updateInternalStateF(* this, tStep);
            return;
        }
    }
    NLStructuralElement::updateInternalState(tStep);
}


void Structural3DElement::computeGaussPoints()
// Sets up the array containing the four Gauss points of the receiver.
{
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 6);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], numberOfGaussPoints, this);
    }
}



double
Structural3DElement::computeVolumeAround(GaussPoint *gp)
// Returns the portion of the receiver which is attached to gp.
{
    double determinant, weight, volume;
    determinant = fabs(this->giveInterpolation()->giveTransformationJacobian(gp->giveNaturalCoordinates(),
                                                                             FEIElementGeometryWrapper(this) ) );

    weight = gp->giveWeight();
    volume = determinant * weight;

    return volume;
}


double
Structural3DElement::giveCharacteristicLength(const FloatArray &normalToCrackPlane)
{
    return this->giveLengthInDir(normalToCrackPlane);
}


// Surface support
void
Structural3DElement::computeSurfaceNMatrixAt(FloatMatrix &answer, int iSurf, GaussPoint *sgp)
{
    /* Returns the [ 3 x (nno*3) ] shape function matrix {N} of the receiver,
     * evaluated at the given gp.
     * {u} = {N}*{a} gives the displacements at the integration point.
     */

    // Evaluate the shape functions at the position of the gp.
    FloatArray N;
    static_cast< FEInterpolation3d * >( this->giveInterpolation() )->
    surfaceEvalN(N, iSurf, sgp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );
    answer.beNMatrixOf(N, 3);
}

void
Structural3DElement::giveSurfaceDofMapping(IntArray &answer, int iSurf) const
{
    const int ndofsn = 3;

    const auto &nodes = static_cast< FEInterpolation3d * >( this->giveInterpolation() )->computeLocalSurfaceMapping(iSurf);

    answer.resize(nodes.giveSize() * 3);

    for ( int i = 1; i <= nodes.giveSize(); i++ ) {
        answer.at(i * ndofsn - 2) = nodes.at(i) * ndofsn - 2;
        answer.at(i * ndofsn - 1) = nodes.at(i) * ndofsn - 1;
        answer.at(i * ndofsn) = nodes.at(i) * ndofsn;
    }
}

double
Structural3DElement::computeSurfaceVolumeAround(GaussPoint *gp, int iSurf)
{
    double determinant = fabs(static_cast< FEInterpolation3d * >( this->giveInterpolation() )->
                              surfaceGiveTransformationJacobian(iSurf, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) ) );

    double weight = gp->giveWeight();
    return determinant * weight;
}


int
Structural3DElement::computeLoadLSToLRotationMatrix(FloatMatrix &answer, int, GaussPoint *)
{
    OOFEM_ERROR("surface local coordinate system not supported");
}


// Edge support

void
Structural3DElement::giveEdgeDofMapping(IntArray &answer, int iEdge) const
{
    /*
     * provides dof mapping of local edge dofs (only nonzero are taken into account)
     * to global element dofs
     */
    const auto &eNodes = static_cast< FEInterpolation3d * >( this->giveInterpolation() )->computeLocalEdgeMapping(iEdge);

    answer.resize(eNodes.giveSize() * 3);
    for ( int i = 1; i <= eNodes.giveSize(); i++ ) {
        answer.at(i * 3 - 2) = eNodes.at(i) * 3 - 2;
        answer.at(i * 3 - 1) = eNodes.at(i) * 3 - 1;
        answer.at(i * 3)     = eNodes.at(i) * 3;
    }
}


double
Structural3DElement::computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    /* Returns the line element ds associated with the given gp on the specific edge.
     * Note: The name is misleading since there is no volume to speak of in this case.
     * The returned value is used for integration of a line integral (external forces).
     */
    double detJ = static_cast< FEInterpolation3d * >( this->giveInterpolation() )->
                  edgeGiveTransformationJacobian(iEdge, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );
    return detJ * gp->giveWeight();
}


int
Structural3DElement::computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp)
{
    // returns transformation matrix from
    // edge local coordinate system
    // to element local c.s
    // (same as global c.s in this case)
    //
    // i.e. f(element local) = T * f(edge local)
    //
    ///@todo how should this be supported
    OOFEM_ERROR("egde local coordinate system not supported");
}
} // end namespace oofem
