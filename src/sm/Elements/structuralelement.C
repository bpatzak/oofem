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

#include "sm/Elements/structuralelement.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "sm/Materials/structuralmaterial.h"
#include "sm/Materials/structuralms.h"
#include "sm/Materials/InterfaceMaterials/structuralinterfacematerialstatus.h"
#ifdef __LM_MODULE
 #include "lm/Materials/latticematstatus.h"
#endif
#include "Loads/structtemperatureload.h"
#include "sm/Materials/structuralnonlocalmaterialext.h"
#include "Loads/structeigenstrainload.h"
#include "feinterpol.h"
#include "domain.h"
#include "material.h"
#include "nonlocalmaterialext.h"
#include "load.h"
#include "boundaryload.h"
#include "pointload.h"
#include "gausspoint.h"
#include "gaussintegrationrule.h"
#include "intarray.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "nonlocmatstiffinterface.h"
#include "mathfem.h"
#include "materialmapperinterface.h"
#include "unknownnumberingscheme.h"
#include "set.h"
#include "cltypes.h"
#include "parametermanager.h"

#ifdef __OOFEG
 #include "oofeggraphiccontext.h"
 #include "connectivitytable.h"
#endif


namespace oofem {
    StructuralElement :: StructuralElement(int n, Domain *aDomain) :
    Element(n, aDomain)
{}


StructuralElement :: ~StructuralElement()
{}


ParamKey StructuralElement::IPK_StructuralElement_materialCoordinateSystem(_IFT_StructuralElement_materialCoordinateSystem);


void
StructuralElement :: initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    Element :: initializeFrom(ir, priority);
    // a flag is only set: a record of a lower priority without it (e.g. the elemprops of a set) keeps it
    ParameterManager &ppm = this->domain->elementPPM;
    bool found = false;
    PM_CHECK_FLAG_AND_REPORT(ppm, ir, this->number, IPK_StructuralElement_materialCoordinateSystem, priority, found);
    if ( found ) {
        this->matRotation = true;
        if ( !this->supportsMaterialOrientation() ) {
            OOFEM_ERROR("material orientation (matcs) is not supported by %s (element %d)", this->giveClassName(), this->giveNumber() );
        }
    }
}


FloatMatrixF< 3, 3 >
StructuralElement :: giveMaterialAxesAt(GaussPoint *gp)
{
    if ( this->elemLocalCS.isNotEmpty() ) {
        return FloatMatrixF< 3, 3 >(this->elemLocalCS); // the columns are the axes (Element::initializeFrom)
    }
    OOFEM_ERROR("material orientation (matcs) of %s needs the axes given by lcs (element %d)", this->giveClassName(), this->giveNumber() );
    return FloatMatrixF< 3, 3 >();
}


bool
StructuralElement :: giveMaterialRotationAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp)
{
    if ( !this->matRotation ) {
        return false;
    }
    // material axes -> global axes -> element axes
    FloatMatrixF< 3, 3 >E;
    answer = this->giveMaterialAxesAt(gp);
    if ( this->giveElementAxesAt(E, gp) ) {
        answer = dot(E, answer);
    }
    return true;
}


FloatMatrix
StructuralElement :: giveStrainTransformationToMaterialAxes(const FloatMatrixF< 3, 3 > &Q, MaterialMode mode)
{
    // the full transformation: strain_m = T strain_e, Voigt order, engineering shear strains
    auto T6 = StructuralMaterial :: giveStrainVectorTranformationMtrx(Q);
    if ( mode == _3dMat ) {
        return FloatMatrix(T6);
    }
    if ( mode != _PlaneStress && mode != _PlaneStrain && mode != _PlaneStressRot ) {
        OOFEM_ERROR("material orientation (matcs) is not supported for material mode %s", __MaterialModeToString(mode) );
    }
    // the reduced strain vector is closed under the rotation only for a rotation about the z axis
    const double tol = 1.e-12;
    if ( fabs( Q.at(1, 3) ) > tol || fabs( Q.at(2, 3) ) > tol || fabs( Q.at(3, 1) ) > tol || fabs( Q.at(3, 2) ) > tol ) {
        OOFEM_ERROR("material orientation (matcs) in material mode %s needs material axes rotated about the z axis of the element",
                    __MaterialModeToString(mode) );
    }
    // the components of the mode in the full vector; the drilling component of _PlaneStressRot (the difference of
    // the rotation and the rotation of the continuum about z) is invariant under a rotation about z
    IntArray indx;
    if ( mode == _PlaneStressRot ) {
        indx = { 1, 2, 6, 0 };
    } else {
        StructuralMaterial :: giveVoigtSymVectorMask(indx, mode);
    }
    FloatMatrix answer(indx.giveSize(), indx.giveSize() );
    for ( int i = 1; i <= indx.giveSize(); i++ ) {
        for ( int j = 1; j <= indx.giveSize(); j++ ) {
            if ( indx.at(i) && indx.at(j) ) {
                answer.at(i, j) = T6.at(indx.at(i), indx.at(j) );
            } else {
                answer.at(i, j) = ( i == j ) ? 1. : 0.;
            }
        }
    }
    return answer;
}


bool
StructuralElement :: giveStrainTransformationToMaterialAxesAt(FloatMatrix &answer, GaussPoint *gp)
{
    FloatMatrixF< 3, 3 >Q;
    if ( !this->giveMaterialRotationAt(Q, gp) ) {
        return false;
    }
    answer = giveStrainTransformationToMaterialAxes(Q, gp->giveMaterialMode() );
    return true;
}


bool
StructuralElement :: giveStrainInMaterialAxes(FloatArray &answer, const FloatArray &strain, GaussPoint *gp)
{
    FloatMatrix T;
    if ( !this->giveStrainTransformationToMaterialAxesAt(T, gp) ) {
        return false;
    }
    answer.beProductOf(T, strain);
    return true;
}


void
StructuralElement :: giveStatusStrainVector(FloatArray &answer, GaussPoint *gp)
{
    answer = static_cast< StructuralMaterialStatus * >( this->giveCrossSection()->giveMaterial(gp)->giveStatus(gp) )->giveStrainVector();
    FloatMatrixF< 3, 3 >Q;
    if ( answer.giveSize() > 0 && this->giveMaterialRotationAt(Q, gp) ) {
        // the status keeps the strain in the material axes; the inverse of the transformation for the rotation Q is
        // the transformation for Q^T (the material and element axes are orthonormal)
        auto Tinv = giveStrainTransformationToMaterialAxes(transpose(Q), gp->giveMaterialMode() );
        if ( answer.giveSize() == 6 && Tinv.giveNumberOfRows() != 6 ) {
            FloatArray full = std :: move(answer);
            StructuralMaterial :: giveReducedSymVectorForm(answer, full, gp->giveMaterialMode() );
        }
        if ( answer.giveSize() != Tinv.giveNumberOfRows() ) {
            OOFEM_ERROR("strain of the material status has %d components, %d expected (element %d)", answer.giveSize(),
                        Tinv.giveNumberOfRows(), this->giveNumber() );
        }
        FloatArray e = std :: move(answer);
        answer.beProductOf(Tinv, e);
    }
}


void
StructuralElement :: giveStatusStressVector(FloatArray &answer, GaussPoint *gp)
{
    answer = static_cast< StructuralMaterialStatus * >( this->giveCrossSection()->giveMaterial(gp)->giveStatus(gp) )->giveStressVector();
    FloatMatrix T;
    if ( answer.giveSize() > 0 && this->giveStrainTransformationToMaterialAxesAt(T, gp) ) {
        // the status keeps the stress in the material axes
        if ( answer.giveSize() == 6 && T.giveNumberOfRows() != 6 ) {
            // a material evaluated by its 3D implementation keeps the full stress: that of the material mode
            FloatArray full = std :: move(answer);
            StructuralMaterial :: giveReducedSymVectorForm(answer, full, gp->giveMaterialMode() );
        }
        if ( answer.giveSize() != T.giveNumberOfRows() ) {
            OOFEM_ERROR("stress of the material status has %d components, %d expected (element %d)", answer.giveSize(),
                        T.giveNumberOfRows(), this->giveNumber() );
        }
        FloatArray s = std :: move(answer);
        answer.beTProductOf(T, s);
    }
}


int
StructuralElement :: giveLocalCoordinateSystemOfMaterialStrain(FloatMatrix &answer)
{
    if ( this->matRotation ) {
        // the strain is passed to the material in the material axes
        answer.clear();
        return 0;
    }
    return this->giveLocalCoordinateSystem(answer);
}


void
StructuralElement :: checkMaterialOrientation()
{
    if ( !this->matRotation ) {
        return;
    }
    auto rule = this->giveDefaultIntegrationRulePtr();
    if ( rule && rule->giveNumberOfIntegrationPoints() > 0 ) {
        FloatMatrix T;
        this->giveStrainTransformationToMaterialAxesAt(T, rule->getIntegrationPoint(0) );
    }
}

#if 0
void
StructuralElement :: computeConstitutiveMatrixAt(FloatMatrix &answer,
                                                 MatResponseMode rMode, GaussPoint *gp,
                                                 TimeStep *tStep)
// Returns the  material matrix {E} of the receiver.
// type of matrix is determined by this->giveMaterialMode()
// rMode parameter determines type of stiffness matrix to be requested
// (tangent, secant, ...)
{
    this->giveStructuralCrossSection()->giveCharMaterialStiffnessMatrix(answer, rMode, gp, tStep);
}
#endif

void StructuralElement :: computeLoadVector(FloatArray &answer, BodyLoad *load, CharType type, ValueModeType mode, TimeStep *tStep)
{
    if ( type != ExternalForcesVector ) {
        answer.clear();
        return;
    }
    // Just a wrapper for the deadweight body load computations:
    PointLoad *p = dynamic_cast< PointLoad * >( load );
    if ( p ) {
        FloatArray lcoords;
        if ( this->computeLocalCoordinates(lcoords, p->giveCoordinates() ) ) {
            this->computePointLoadVectorAt(answer, load, tStep, mode);
        }
    } else {
        ///@todo This assumption of dead-weight loads needs to be lifted. We can have other body loads, such as
        this->computeBodyLoadVectorAt(answer, load, tStep, mode);
    }
}

void StructuralElement :: computeBoundarySurfaceLoadVector(FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global)
{
    answer.clear();
    if ( type != ExternalForcesVector ) {
        return;
    }

    FEInterpolation *fei = this->giveInterpolation();
    if ( !fei ) {
        OOFEM_ERROR("No interpolator available");
    }

    FloatArray n_vec;
    FloatMatrix n, T;
    FloatArray force;
    Coordinates globalIPcoords;
    const bool interpolation2d = fei->giveNsd(this->giveGeometryType() ) == 2;
    const IntArray bNodes = this->giveBoundarySurfaceNodes(boundary);
    IntArray surfaceDofs;
    this->giveDofManDofIDMask(bNodes.at(1), surfaceDofs);

    std :: unique_ptr< IntegrationRule >iRule(this->giveBoundarySurfaceIntegrationRule(load->giveApproxOrder(), boundary) );

    for ( GaussPoint *gp : * iRule ) {
        const FloatArray &lcoords = gp->giveNaturalCoordinates();

        // Construct n-matrix
        this->computeSurfaceNMatrix(n, boundary, lcoords); // to allow adaptation on element level

        if ( load->giveFormulationType() == Load :: FT_Entity ) {
            load->computeValueAt(force, tStep, lcoords, mode);
        } else {
            if ( interpolation2d ) {
                // the boundary mapping of a 2D interpolation is that of an edge (boundaryLocal2Global), not of the
                // surface, and in x, y only: the point in 3D from the coordinates of the surface nodes (isoparametric)
                fei->boundarySurfaceEvalN(n_vec, boundary, lcoords, FEIElementGeometryWrapper(this) );
                globalIPcoords = Coordinates { 0., 0., 0. };
                for ( int i = 1; i <= bNodes.giveSize(); i++ ) {
                    const auto &x = this->giveNode( bNodes.at(i) )->giveCoordinates();
                    for ( int j = 1; j <= std::min(3, x.giveSize() ); j++ ) {
                        globalIPcoords.at(j) += n_vec.at(i) * x.at(j);
                    }
                }
            } else {
                fei->boundaryLocal2Global(globalIPcoords, boundary, lcoords, FEIElementGeometryWrapper(this) );
            }
            load->computeValueAt(force, tStep, globalIPcoords, mode);
        }

        // one component per row of the n-matrix (the DOFs of the surface nodes), in the c.s. of the load (before a
        // rotation of the components): by the load's dofs, or in the order of the DOFs (missing ones zero)
        if ( surfaceDofs.giveSize() != n.giveNumberOfRows() ) {
            OOFEM_ERROR("element %d: the surface interpolation does not match the DOFs of the surface nodes", this->giveLabel() );
        }
        {
            FloatArray given = force;
            this->giveLoadComponentsForDofs(force, load, given, surfaceDofs);
        }

        // We always want the global values in the end, so we might as well compute them here directly:
        // transform force
        if ( load->giveCoordSystMode() == Load :: CST_Global ) {
            // then just keep it in global c.s
        } else {
            // transform from the local surface c.s. to the c.s. of the load vector components (global for the shells
            // and membranes in 3D, whose load vector has global components; see giveElementToGlobalLoadRotation)
            // uncommented since the other (now commented) approach did not work correctly
            if ( this->computeLoadLSToLRotationMatrix(T, boundary, gp) ) {
                if ( T.giveNumberOfColumns() != force.giveSize() || T.giveNumberOfRows() != n.giveNumberOfRows() ) {
                    OOFEM_ERROR("element %d: the rotation of the local surface load %d does not match its components",
                                this->giveLabel(), load->giveNumber() );
                }
                force.rotatedWith(T, 'n');
            }
            // then to global c.s
            //if ( this->computeLoadGToLRotationMtrx(T) ) {
            //    force.rotatedWith(T, 't');
            //}
        }

        ///@todo Some way to ask for the thickness at a global coordinate maybe?
        double thickness = 1.0; // Should be the circumference for axisymm-elements.
        double dV = thickness * this->computeSurfaceVolumeAround(gp, boundary);
        answer.plusProduct(n, force, dV);
    }
}

void
StructuralElement :: giveLoadComponentsForDofs(FloatArray &answer, Load *load, const FloatArray &components, const IntArray &dofIDs) const
{
    const IntArray &loadDofs = load->giveDofIDs();
    // whether a component is zero is judged on the components of the input where the load has them (a time function
    // that is zero in a step must not hide a component that has no DOF)
    const FloatArray &given = load->giveComponentArray();
    auto isNonzero = [ & ] (int k) {
        return given.giveSize() == components.giveSize() ? given.at(k) != 0. : components.at(k) != 0.;
    };
    answer.resize( dofIDs.giveSize() );
    answer.zero();
    if ( loadDofs.giveSize() ) {
        if ( loadDofs.giveSize() != components.giveSize() ) {
            OOFEM_ERROR("load %d: %d dofs for %d component(s)", load->giveNumber(), loadDofs.giveSize(), components.giveSize() );
        }
        for ( int k = 1; k <= loadDofs.giveSize(); k++ ) {
            int pos = dofIDs.findFirstIndexOf( loadDofs.at(k) );
            if ( pos ) {
                answer.at(pos) = components.at(k);
            } else if ( isNonzero(k) ) {
                OOFEM_ERROR("load %d: element %d has no DOF %d", load->giveNumber(), this->giveLabel(), loadDofs.at(k) );
            }
        }
    } else {
        // components beyond the DOFs of the element may be given if they are zero (e.g. one load with six components on
        // shells and trusses or solids)
        for ( int k = dofIDs.giveSize() + 1; k <= components.giveSize(); k++ ) {
            if ( isNonzero(k) ) {
                OOFEM_ERROR("load %d has %d component(s), but element %d has %d DOF(s) per node (one component per DOF, in "
                            "their order; the components beyond them must be zero, or use the dofs of the load)",
                            load->giveNumber(), components.giveSize(), this->giveLabel(), dofIDs.giveSize() );
            }
        }
        for ( int k = 1; k <= std::min( components.giveSize(), dofIDs.giveSize() ); k++ ) {
            answer.at(k) = components.at(k);
        }
    }
}


void
StructuralElement :: computeBodyLoadComponents(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode) const
{
    FloatArray components;
    IntArray dofIDs;
    load->computeComponentArrayAt(components, tStep, mode);
    this->giveDofManDofIDMask(1, dofIDs);
    this->giveLoadComponentsForDofs(answer, load, components, dofIDs);
    // dead weight acts on the displacements: a component for a rotation is an input error (e.g. the acceleration in
    // w of a plate given as its third component, theta_y), not a load to drop silently; judged on the components of
    // the input where they match (a time function zero in a step must not hide it)
    FloatArray inputComponents;
    const FloatArray &given = load->giveComponentArray();
    if ( given.giveSize() == components.giveSize() ) {
        this->giveLoadComponentsForDofs(inputComponents, load, given, dofIDs);
    } else {
        inputComponents = answer;
    }
    for ( int i = 1; i <= dofIDs.giveSize(); i++ ) {
        if ( ( dofIDs.at(i) == R_u || dofIDs.at(i) == R_v || dofIDs.at(i) == R_w ) && inputComponents.at(i) != 0. ) {
            OOFEM_ERROR("body load %d: element %d: a nonzero component for the rotation DOF %d (component %d); the body "
                        "load acts on the displacements (for plates w is the first component), or use the dofs of the load",
                        load->giveNumber(), this->giveLabel(), dofIDs.at(i), i);
        }
    }
}


void
StructuralElement :: giveElementToGlobalLoadRotation(FloatMatrix &answer, const FloatMatrix &GtoL, int ncomp)
{
    answer.resize(ncomp, ncomp);
    answer.zero();
    for ( int b = 0; b < ncomp; b += 3 ) {
        for ( int i = 1; i <= 3; i++ ) {
            for ( int j = 1; j <= 3; j++ ) {
                answer.at(b + i, b + j) = GtoL.at(j, i); // a global component is the sum over the local axes
            }
        }
    }
}


double
StructuralElement :: computeSurfaceVolumeAround(GaussPoint *gp, int iSurf)
{
    FEInterpolation *fei = this->giveInterpolation();
    const FloatArray &lcoords = gp->giveNaturalCoordinates();
    double J = fei->boundarySurfaceGiveTransformationJacobian(iSurf, lcoords, FEIElementGeometryWrapper(this) );

    return ( gp->giveWeight() * J );
}

void
StructuralElement :: computeSurfaceNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords)
{
    FloatArray n_vec;
    this->giveInterpolation()->boundarySurfaceEvalN(n_vec, boundaryID, lcoords, FEIElementGeometryWrapper(this) );
    // one row per unknown of the surface nodes, as the location array of the surface counts them (the number of
    // spatial dimensions of the interpolation is not that for plates and shells: 2, but 3 and 6 DOFs per node)
    IntArray bNodes = this->giveBoundarySurfaceNodes(boundaryID), dofIDMask, nodeMask;
    this->giveDofManDofIDMask(bNodes.at(1), dofIDMask);
    for ( int i = 2; i <= bNodes.giveSize(); i++ ) {
        this->giveDofManDofIDMask(bNodes.at(i), nodeMask);
        if ( nodeMask.giveSize() != dofIDMask.giveSize() ) {
            // the location array of the surface would not match the columns of the matrix
            OOFEM_ERROR("element %d, surface %d: the default surface interpolation needs the same DOFs at all nodes of the surface",
                        this->giveLabel(), boundaryID);
        }
    }
    answer.beNMatrixOf(n_vec, dofIDMask.giveSize() );
}


void StructuralElement :: computeBoundaryEdgeLoadVector(FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global)
{
    answer.clear();
    if ( type != ExternalForcesVector ) {
        return;
    }

    FEInterpolation *fei = this->giveInterpolation();
    if ( !fei ) {
        OOFEM_ERROR("No interpolator available");
    }

    FloatMatrix n, T;
    FloatArray force, n_vec;
    Coordinates globalIPcoords;
    const bool interpolation2d = fei->giveNsd(this->giveGeometryType() ) == 2;
    const IntArray eNodes = interpolation2d ? this->giveBoundaryEdgeNodes(boundary) : IntArray();

    std :: unique_ptr< IntegrationRule >iRule(this->giveBoundaryEdgeIntegrationRule(load->giveApproxOrder(), boundary) );

    for ( GaussPoint *gp : * iRule ) {
        const FloatArray &lcoords = gp->giveNaturalCoordinates();

        if ( load->giveFormulationType() == Load :: FT_Entity ) {
            load->computeValueAt(force, tStep, lcoords, mode);
        } else {
            if ( interpolation2d ) {
                fei->boundaryEdgeEvalN(n_vec, boundary, lcoords, FEIElementGeometryWrapper(this) );
            }
            if ( interpolation2d && n_vec.giveSize() == eNodes.giveSize() ) {
                // the edge mapping of a 2D interpolation is in its x, y only (a shell out of the global x-y plane, or
                // a warped one, lost the rest), and the line interpolations of 2D bars and beams have none (the point
                // was the origin): the point in 3D from the coordinates of the edge nodes (isoparametric)
                globalIPcoords = Coordinates { 0., 0., 0. };
                for ( int i = 1; i <= eNodes.giveSize(); i++ ) {
                    const auto &x = this->giveNode( eNodes.at(i) )->giveCoordinates();
                    for ( int j = 1; j <= std::min(3, x.giveSize() ); j++ ) {
                        globalIPcoords.at(j) += n_vec.at(i) * x.at(j);
                    }
                }
            } else {
                fei->boundaryEdgeLocal2Global(globalIPcoords, boundary, lcoords, FEIElementGeometryWrapper(this) );
            }
            load->computeValueAt(force, tStep, globalIPcoords, mode);
        }

        ///@todo Make sure this part is correct.
        // We always want the global values in the end, so we might as well compute them here directly:
        // transform force
        if ( load->giveCoordSystMode() == Load :: CST_Global ) {
            // then just keep it in global c.s
        } else {
            ///@todo Support this...
            // transform from local boundary to element local c.s
            if ( this->computeLoadLEToLRotationMatrix(T, boundary, gp) ) {
                force.rotatedWith(T, 'n');
            }
            // then to global c.s
            if ( this->computeLoadGToLRotationMtrx(T) ) {
                force.rotatedWith(T, 't');
            }
        }

        // Construct n-matrix
        //fei->boundaryEdgeEvalN( n_vec, boundary, lcoords, FEIElementGeometryWrapper(this) );
        //n.beNMatrixOf(n_vec, nsd);
        this->computeEdgeNMatrix(n, boundary, lcoords); // to allow adapttation on element level

        double dV = this->computeEdgeVolumeAround(gp, boundary);
        answer.plusProduct(n, force, dV);
    }
}

double
StructuralElement :: computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    FEInterpolation *fei = this->giveInterpolation();
    const FloatArray &lcoords = gp->giveNaturalCoordinates();
    double J = fei->boundaryEdgeGiveTransformationJacobian(iEdge, lcoords, FEIElementGeometryWrapper(this) );

    return ( gp->giveWeight() * J );
}

void
StructuralElement :: computeEdgeNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords)
{
    FloatArray n_vec;
    this->giveInterpolation()->boundaryEdgeEvalN(n_vec, boundaryID, lcoords, FEIElementGeometryWrapper(this) );
    answer.beNMatrixOf(n_vec, this->giveInterpolation()->giveNsd(this->giveGeometryType()) );
}




void
StructuralElement :: computeBodyLoadVectorAt(FloatArray &answer, Load *forLoad, TimeStep *tStep, ValueModeType mode)
// Computes numerically the load vector of the receiver due to the body
// loads, at tStep.
// load is assumed to be in global cs.
// load vector is then transformed to coordinate system in each node.
// (should be global coordinate system, but there may be defined
//  different coordinate system in each node)
{
    double dens, dV;
    FloatArray force, ntf;
    FloatMatrix n, T;

    if ( ( forLoad->giveBCGeoType() != BodyLoadBGT ) || ( forLoad->giveBCValType() != ForceLoadBVT ) ) {
        OOFEM_ERROR("unknown load type");
    }

    // note: force is assumed to be in global coordinate system.
    FloatArray components;
    forLoad->computeComponentArrayAt(components, tStep, mode);
    answer.clear();
    if ( components.isEmpty() ) {
        return;
    }
    // one component per row of the N-matrix: the first DOFs of the element (the displacements of mixed elements);
    // an element without an N-matrix (e.g. lattice elements) or integration points gets no load, as before
    IntegrationRule *defaultRule = this->giveDefaultIntegrationRulePtr();
    if ( !defaultRule || defaultRule->giveNumberOfIntegrationPoints() == 0 ) {
        return;
    }
    this->computeNmatrixAt(defaultRule->getIntegrationPoint(0)->giveSubPatchCoordinates(), n);
    if ( n.giveNumberOfRows() == 0 ) {
        return;
    }
    {
        IntArray dofIDs, rowDofs;
        this->giveDofManDofIDMask(1, dofIDs);
        rowDofs.resize( std::min( n.giveNumberOfRows(), dofIDs.giveSize() ) );
        for ( int i = 1; i <= rowDofs.giveSize(); i++ ) {
            rowDofs.at(i) = dofIDs.at(i);
        }
        this->giveLoadComponentsForDofs(force, forLoad, components, rowDofs);
    }
    // transform from global to element local c.s
    if ( this->computeLoadGToLRotationMtrx(T) ) {
        force.rotatedWith(T, 'n');
    }

    if ( force.giveSize() ) {
        for ( GaussPoint *gp : * this->giveDefaultIntegrationRulePtr() ) {
            this->computeNmatrixAt(gp->giveSubPatchCoordinates(), n);
            dV  = this->computeVolumeAround(gp);
            dens = this->giveCrossSection()->give('d', gp);
            ntf.beTProductOf(n, force);
            answer.add(dV * dens, ntf);
        }
    } else {
        return;
    }
}

void
StructuralElement :: computePointLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode, bool global)
{
    FloatArray force, lcoords;
    FloatMatrix T, n;

    PointLoad *pointLoad = dynamic_cast< PointLoad * >( load );
    FloatArray coords = pointLoad->giveCoordinates();
    pointLoad->computeValueAt(force, tStep, coords, mode);
    if ( this->computeLocalCoordinates(lcoords, pointLoad->giveCoordinates() ) ) {
        this->computeNmatrixAt(lcoords, n);
        answer.beTProductOf(n, force);
    } else {
        OOFEM_WARNING("point load outside element");
    }

    // transform force
    if ( pointLoad->giveCoordSystMode() == Load :: CST_Global ) {
        // transform from global to element local c.s
        if ( this->computeLoadGToLRotationMtrx(T) ) {
            answer.rotatedWith(T, 'n');
        }
    }
}

int
StructuralElement :: giveNumberOfIPForMassMtrxIntegration()
{
    IntegrationRule *iRule = this->giveIntegrationRule(0);
    // returns necessary number of ip to integrate the mass matrix
    // \int_V N^T*N dV => (order of the approximation)*2 (constant density assumed)
    ///TODO this is without the jacobian and density
    int order = this->giveInterpolation()->giveInterpolationOrder();
    return iRule->getRequiredNumberOfIntegrationPoints(this->giveInterpolation()->giveIntegrationDomain(this->giveGeometryType()), 2 * order);
}

void
StructuralElement :: computeConsistentMassMatrix(FloatMatrix &answer, TimeStep *tStep, double &mass, const double *ipDensity)
// Computes numerically the consistent (full) mass matrix of the receiver.
{
    int ndofs = computeNumberOfDofs();
    double density, dV;
    FloatMatrix n;
    GaussIntegrationRule iRule(1, this, 1, 1);
    IntArray mask;

    answer.resize(ndofs, ndofs);
    answer.zero();
    if ( !this->isActivated(tStep) ) {
        return;
    }

    this->setupIRForMassMtrxIntegration(iRule);

    this->giveMassMtrxIntegrationgMask(mask);

    mass = 0.;

    for ( GaussPoint *gp : iRule ) {
        this->computeNmatrixAt(gp->giveSubPatchCoordinates(), n);
        density = this->giveCrossSection()->give('d', gp);

        if ( ipDensity != NULL ) {
            // Override density if desired
            density = * ipDensity;
        }

        dV = this->computeVolumeAround(gp);
        mass += density * dV;

        if ( mask.isEmpty() ) {
            answer.plusProductSymmUpper(n, n, density * dV);
        } else {
            for ( int i = 1; i <= ndofs; i++ ) {
                for ( int j = i; j <= ndofs; j++ ) {
                    double summ = 0.;
                    for ( int k = 1; k <= n.giveNumberOfRows(); k++ ) {
                        if ( mask.at(k) == 0 ) {
                            continue;
                        }

                        summ += n.at(k, i) * n.at(k, j);
                    }

                    answer.at(i, j) += summ * density * dV;
                }
            }
        }
    }

    answer.symmetrized();
}

void
StructuralElement :: setupIRForMassMtrxIntegration(IntegrationRule &iRule)
{
    int nip;
    if ( ( nip = this->giveNumberOfIPForMassMtrxIntegration() ) == 0 ) {
        OOFEM_ERROR("no integration points available");
    }
    iRule.setUpIntegrationPoints(this->giveIntegrationDomain(), nip, this->giveMaterialMode() );
}

void
StructuralElement :: computeMassMatrix(FloatMatrix &answer, TimeStep *tStep)
// Returns the lumped mass matrix of the receiver.
{
    double mass;

    this->computeConsistentMassMatrix(answer, tStep, mass);
}

void
StructuralElement :: computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep)
// Returns the lumped mass matrix of the receiver.
{
    double mass = 0.;

    IntArray nodeDofIDMask, dimFlag(3);
    int indx = 0, ldofs, dim;
    double summ;

    if ( !this->isActivated(tStep) ) {
        int ndofs = computeNumberOfDofs();
        answer.resize(ndofs, ndofs);
        answer.zero();
        return;
    }

    this->computeConsistentMassMatrix(answer, tStep, mass);
    ldofs = answer.giveNumberOfRows();

    for ( int i = 1; i <= this->giveNumberOfDofManagers(); i++ ) {
        this->giveDofManDofIDMask(i, nodeDofIDMask);
        //this->giveDofManager(i)->giveLocationArray(nodeDofIDMask, nodalArray);
        for ( int j = 1; j <= nodeDofIDMask.giveSize(); j++ ) {
            indx++;
            // zero all off-diagonal terms
            for ( int k = 1; k <= ldofs; k++ ) {
                if ( k != indx ) {
                    answer.at(indx, k) = 0.;
                    answer.at(k, indx) = 0.;
                }
            }

            if ( ( nodeDofIDMask.at(j) != D_u ) && ( nodeDofIDMask.at(j) != D_v ) && ( nodeDofIDMask.at(j) != D_w ) ) {
                // zero corresponding diagonal member too <= no displacement dof
                answer.at(indx, indx) = 0.;
            } else if ( nodeDofIDMask.at(j) == D_u ) {
                dimFlag.at(1) = 1;
            } else if ( nodeDofIDMask.at(j) == D_v ) {
                dimFlag.at(2) = 1;
            } else if ( nodeDofIDMask.at(j) == D_w ) {
                dimFlag.at(3) = 1;
            }
        }
    }

    if ( indx != ldofs ) {
        OOFEM_ERROR("internal consistency check failed");
    }

    dim = dimFlag.at(1) + dimFlag.at(2) + dimFlag.at(3);
    summ = 0.;
    for ( int k = 1; k <= ldofs; k++ ) {
        summ += answer.at(k, k);
    }

    answer.times(dim * mass / summ);
}


void
StructuralElement :: computeResultingIPTemperatureAt(FloatArray &answer, TimeStep *tStep, GaussPoint *gp, ValueModeType mode)
// Computes at tStep the resulting force due to all temperature loads that act
// on the receiver. This force is used by the element for computing its
// body load vector.
{
    int n, nLoads;
    Load *load;
    FloatArray temperature;
    Coordinates gCoords;
    //int nbc = domain->giveNumberOfBoundaryConditions();

    // The global coordinates of gp are needed only to evaluate a load found below; computing
    // them for every integration point regardless was a large part of the constitutive update
    // of elements without temperature or eigenstrain loads.
    bool haveCoords = false;
    auto giveCoords = [ & ] () -> const Coordinates & {
        if ( !haveCoords ) {
            if ( this->computeGlobalCoordinates(gCoords, gp->giveNaturalCoordinates() ) == 0 ) {
                OOFEM_ERROR("computeGlobalCoordinates failed");
            }
            haveCoords = true;
        }
        return gCoords;
    };

    answer.clear();
    nLoads = this->giveBodyLoadArray()->giveSize();
    for ( int i = 1; i <= nLoads; i++ ) {
        n = bodyLoadArray.at(i);
        load = domain->giveLoad(n);
        if ( load->giveBCValType() == TemperatureBVT ) {
            load->computeValueAt(temperature, tStep, giveCoords(), mode);
            answer.add(temperature);
        }
    }


    // new approach using sets
    // add exact end forces due to nonnodal loading applied indirectly (via sets)
    BCTracker *bct = this->domain->giveBCTracker();
    const BCTracker::entryListType& bcList = bct->getElementRecords(this->number);
    
    for (BCTracker::entryListType::const_iterator it = bcList.begin(); it != bcList.end(); ++it) {
      GeneralBoundaryCondition *bc = this->domain->giveBc((*it).bcNumber);
            if ( ( load = dynamic_cast< StructuralTemperatureLoad * >( bc ) ) ) {
            if  ( bc->giveSetNumber() && bc->isImposed(tStep) ) {
                if ( load->giveBCValType() == TemperatureBVT ) {
                    load->computeValueAt(temperature, tStep, giveCoords(), mode);
                    answer.add(temperature);
                }
            }
        }
    }
}

void
StructuralElement :: computeResultingIPEigenstrainAt(FloatArray &answer, TimeStep *tStep, GaussPoint *gp, ValueModeType mode)
// Computes at tStep all eigenstrains that act on the receiver. Eigenstrains are used by the element for computing its body load vector.
{
    int n, nLoads;
    Load *load;
    Coordinates gCoords;
    FloatArray eigenstrain;
    //int nbc = domain->giveNumberOfBoundaryConditions();

    // The global coordinates of gp are needed only to evaluate a load found below; computing
    // them for every integration point regardless was a large part of the constitutive update
    // of elements without temperature or eigenstrain loads.
    bool haveCoords = false;
    auto giveCoords = [ & ] () -> const Coordinates & {
        if ( !haveCoords ) {
            if ( this->computeGlobalCoordinates(gCoords, gp->giveNaturalCoordinates() ) == 0 ) {
                OOFEM_ERROR("computeGlobalCoordinates failed");
            }
            haveCoords = true;
        }
        return gCoords;
    };

    answer.clear();

    // old approach preserved for compatibility

    nLoads = this->giveBodyLoadArray()->giveSize();
    for ( int i = 1; i <= nLoads; i++ ) {
        n = bodyLoadArray.at(i);
        load = domain->giveLoad(n);
        if ( load->giveBCValType() == EigenstrainBVT ) {
            load->computeValueAt(eigenstrain, tStep, giveCoords(), mode);
            answer.add(eigenstrain);
        }
    }

    // new approach using sets
    // add exact end forces due to nonnodal loading applied indirectly (via sets)
    BCTracker *bct = this->domain->giveBCTracker();
    // by reference: copying the list allocated memory for every integration point
    const BCTracker::entryListType &bcList = bct->getElementRecords(this->number);
    
    for (BCTracker::entryListType::const_iterator it = bcList.begin(); it != bcList.end(); ++it) {
      GeneralBoundaryCondition *bc = this->domain->giveBc((*it).bcNumber);
 
        if  ( ( load = dynamic_cast< StructuralEigenstrainLoad * >( bc ) ) ) {
            if  ( bc->giveSetNumber() && bc->isImposed(tStep) ) {
                if ( load->giveBCValType() == EigenstrainBVT ) {
                    load->computeValueAt(eigenstrain, tStep, giveCoords(), mode);
                    answer.add(eigenstrain);
                }
            }
        }
    }
}


void
StructuralElement :: computeField(ValueModeType mode, TimeStep *tStep, const FloatArray &lcoords, FloatArray &answer)
{
    FloatArray u;
    FloatMatrix n;
    this->computeNmatrixAt(lcoords, n);
    this->computeVectorOf(mode, tStep, u);
    answer.beProductOf(n, u);
}

void
StructuralElement :: computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode,
                                            TimeStep *tStep)
// Computes numerically the stiffness matrix of the receiver.
{
    int iStartIndx, iEndIndx, jStartIndx, jEndIndx;
    double dV;
    FloatMatrix d, bi, bj, dbj, dij;
    bool matStiffSymmFlag = this->giveCrossSection()->isCharacteristicMtrxSymmetric(rMode);

    answer.clear();

    if ( !this->isActivated(tStep) ) {
        return;
    }

    if ( integrationRulesArray.size() > 1 ) {
        for ( int i = 0; i < ( int ) integrationRulesArray.size(); i++ ) {
            iStartIndx = integrationRulesArray [ i ]->getStartIndexOfLocalStrainWhereApply();
            iEndIndx   = integrationRulesArray [ i ]->getEndIndexOfLocalStrainWhereApply();
            for ( int j = 0; j < ( int ) integrationRulesArray.size(); j++ ) {
                IntegrationRule *iRule;
                jStartIndx = integrationRulesArray [ j ]->getStartIndexOfLocalStrainWhereApply();
                jEndIndx   = integrationRulesArray [ j ]->getEndIndexOfLocalStrainWhereApply();
                if ( i == j ) {
                    iRule = integrationRulesArray [ i ].get();
                } else if ( integrationRulesArray [ i ]->giveNumberOfIntegrationPoints() < integrationRulesArray [ j ]->giveNumberOfIntegrationPoints() ) {
                    iRule = integrationRulesArray [ i ].get();
                } else {
                    iRule = integrationRulesArray [ j ].get();
                }

                for ( GaussPoint *gp : * iRule ) {
                    this->computeBmatrixAt(gp, bi, iStartIndx, iEndIndx);
                    this->computeConstitutiveMatrixAt(d, rMode, gp, tStep);
                    dij.beSubMatrixOf(d, iStartIndx, iEndIndx, jStartIndx, jEndIndx);
                    if ( i != j ) {
                        this->computeBmatrixAt(gp, bj, jStartIndx, jEndIndx);
                    } else {
                        bj = bi;
                    }

                    dV  = this->computeVolumeAround(gp);
                    dbj.beProductOf(dij, bj);
                    if ( matStiffSymmFlag ) {
                        answer.plusProductSymmUpper(bi, dbj, dV);
                    } else {
                        answer.plusProductUnsym(bi, dbj, dV);
                    }
                }
            }
        }
    } else {
        for ( GaussPoint *gp : * this->giveDefaultIntegrationRulePtr() ) {
            this->computeBmatrixAt(gp, bj);
            this->computeConstitutiveMatrixAt(d, rMode, gp, tStep);
            dV = this->computeVolumeAround(gp);
            dbj.beProductOf(d, bj);
            if ( matStiffSymmFlag ) {
                answer.plusProductSymmUpper(bj, dbj, dV);
            } else {
                answer.plusProductUnsym(bj, dbj, dV);
            }
        }
    }

    if ( matStiffSymmFlag ) {
        answer.symmetrized();
    }
}

void StructuralElement :: computeStiffnessMatrix_withIRulesAsSubcells(FloatMatrix &answer,
                                                                      MatResponseMode rMode, TimeStep *tStep)
{
    FloatMatrix temp, bj, d, dbj;
    int ndofs = this->computeNumberOfDofs();
    bool matStiffSymmFlag = this->giveCrossSection()->isCharacteristicMtrxSymmetric(rMode);
    IntArray irlocnum;

    answer.resize(ndofs, ndofs);
    answer.zero();

    FloatMatrix *m = & answer;
    if ( this->giveInterpolation() && this->giveInterpolation()->hasSubPatchFormulation() ) {
        m = & temp;
    }

    // loop over individual integration rules
    for ( auto &iRule : integrationRulesArray ) {
        // loop over individual integration points
        for ( GaussPoint *gp : * iRule ) {
            double dV = this->computeVolumeAround(gp);
            this->computeBmatrixAt(gp, bj);
            this->computeConstitutiveMatrixAt(d, rMode, gp, tStep);

            dbj.beProductOf(d, bj);
            if ( matStiffSymmFlag ) {
                m->plusProductSymmUpper(bj, dbj, dV);
            } else {
                m->plusProductUnsym(bj, dbj, dV);
            }
        }

        // localize irule contribution into element matrix
        if ( this->giveIntegrationRuleLocalCodeNumbers(irlocnum, * iRule) ) {
            answer.assemble(* m, irlocnum);
            m->clear();
        }
    } // end loop over irules

    if ( matStiffSymmFlag ) {
        answer.symmetrized();
    }
}


void
StructuralElement :: computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep)
// Computes the vector containing the strains at the Gauss point gp of
// the receiver, at time step tStep. The nature of these strains depends
// on the element's type.
{
    FloatMatrix b;
    FloatArray u;

    if ( !this->isActivated(tStep) ) {
        answer.resize(StructuralMaterial :: giveSizeOfVoigtSymVector(gp->giveMaterialMode() ) );
        answer.zero();
        return;
    }

    this->computeBmatrixAt(gp, b);
    this->computeVectorOf(VM_Total, tStep, u);

    // subtract initial displacements, if defined
    if ( initialDisplacements ) {
        u.subtract(* initialDisplacements);
    }
    answer.beProductOf(b, u);
}

#if 0
void
StructuralElement :: computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep)
{
    this->giveStructuralCrossSection()->giveRealStresses(answer, gp, strain, tStep);
}
#endif

void
StructuralElement :: giveInternalForcesVector(FloatArray &answer,
                                              TimeStep *tStep, int useUpdatedGpRecord)
//
// returns nodal representation of real internal forces - necessary only for
// non-linear analysis.
// if useGpRecord == 1 then data stored in gp->giveStressVector() are used
// instead computing stressVector through this->ComputeStressVector();
// this must be done after you want internal forces after element->updateYourself()
// has been called for the same time step.
//
{
    FloatMatrix b;
    FloatArray u, stress, strain;

    // This function can be quite costly to do inside the loops when one has many slave dofs.
    this->computeVectorOf(VM_Total, tStep, u);
    // subtract initial displacements, if defined
    if ( initialDisplacements ) {
        u.subtract(* initialDisplacements);
    }

    // zero answer will resize accordingly when adding first contribution
    answer.clear();

    for ( GaussPoint *gp : * this->giveDefaultIntegrationRulePtr() ) {
        this->computeBmatrixAt(gp, b);

        if ( useUpdatedGpRecord == 1 ) {
            /* TODO: consider unification, reduce dynamic_cast usage */
            auto status = gp->giveMaterialStatus();
            StructuralMaterialStatus *matStat = dynamic_cast< StructuralMaterialStatus * >( status );
            if ( matStat ) {
                stress = matStat->giveStressVector();
            } else   {
#ifdef __LM_MODULE
                LatticeMaterialStatus *lmatStat = dynamic_cast< LatticeMaterialStatus * >( status );
                if ( lmatStat ) {
                    stress = lmatStat->giveLatticeStress();
                } else
#endif
                {
                    StructuralInterfaceMaterialStatus *ms = static_cast< StructuralInterfaceMaterialStatus * >( status );
                    stress = ms->jumpTractionReduced(ms->giveTraction(), gp);
                }
            }
        } else {
            if ( !this->isActivated(tStep) ) {
                strain.resize(StructuralMaterial :: giveSizeOfVoigtSymVector(gp->giveMaterialMode() ) );
                strain.zero();
            }
            strain.beProductOf(b, u);
            this->computeStressVector(stress, strain, gp, tStep);
        }

        // updates gp stress and strain record  acording to current
        // increment of displacement
        if ( stress.giveSize() == 0 ) {
            break;
        }

        // now every gauss point has real stress vector
        // compute nodal representation of internal forces using f = B^T*Sigma dV
        double dV = this->computeVolumeAround(gp);
        if ( stress.giveSize() == 6 ) {
            // It may happen that e.g. plane strain is computed
            // using the default 3D implementation. If so,
            // the stress needs to be reduced.
            // (Note that no reduction will take place if
            //  the simulation is actually 3D.)
            FloatArray stressTemp;
            StructuralMaterial :: giveReducedSymVectorForm(stressTemp, stress, gp->giveMaterialMode() );
            answer.plusProduct(b, stressTemp, dV);
        } else {
            answer.plusProduct(b, stress, dV);
        }
    }

    // if inactive update state, but no contribution to global system
    if ( !this->isActivated(tStep) ) {
        answer.zero();
        return;
    }
}



void
StructuralElement :: giveInternalForcesVector_withIRulesAsSubcells(FloatArray &answer,
                                                                   TimeStep *tStep, int useUpdatedGpRecord)
//
// returns nodal representation of real internal forces - necessary only for
// non-linear analysis.
// if useGpRecord == 1 then data stored in gp->giveStressVector() are used
// instead computing stressVector through this->ComputeStressVector();
// this must be done after you want internal forces after element->updateYourself()
// has been called for the same time step.
//
{
    FloatMatrix b;
    FloatArray temp, u, stress, strain;
    IntArray irlocnum;

    // This function can be quite costly to do inside the loops when one has many slave dofs.
    this->computeVectorOf(VM_Total, tStep, u);
    // subtract initial displacements, if defined
    if ( initialDisplacements ) {
        u.subtract(* initialDisplacements);
    }

    // zero answer will resize accordingly when adding first contribution
    answer.clear();

    FloatArray *m = & answer;
    if ( this->giveInterpolation() && this->giveInterpolation()->hasSubPatchFormulation() ) {
        m = & temp;
    }

    // loop over individual integration rules
    for ( auto &iRule : integrationRulesArray ) {
        for ( GaussPoint *gp : * iRule ) {
            StructuralMaterialStatus *matStat = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() );
            this->computeBmatrixAt(gp, b);

            if ( useUpdatedGpRecord == 1 ) {
                stress = matStat->giveStressVector();
            } else {
                if ( !this->isActivated(tStep) ) {
                    strain.resize(StructuralMaterial :: giveSizeOfVoigtSymVector(gp->giveMaterialMode() ) );
                    strain.zero();
                }
                strain.beProductOf(b, u);
                this->computeStressVector(stress, strain, gp, tStep);
            }

            //
            // updates gp stress and strain record  acording to current
            // increment of displacement
            //
            if ( stress.giveSize() == 0 ) {
                break;
            }

            //
            // now every gauss point has real stress vector
            //
            // compute nodal representation of internal forces using f = B^T*Sigma dV
            //
            double dV = this->computeVolumeAround(gp);
            m->plusProduct(b, stress, dV);

            // localize irule contribution into element matrix
            if ( this->giveIntegrationRuleLocalCodeNumbers(irlocnum, * iRule) ) {
                answer.assemble(* m, irlocnum);
                m->clear();
            }
        }
    }

    // if inactive update state, but no contribution to global system
    if ( !this->isActivated(tStep) ) {
        answer.zero();
        return;
    }
}


void
StructuralElement :: giveCharacteristicMatrix(FloatMatrix &answer,
                                              CharType mtrx, TimeStep *tStep)
//
// returns characteristics matrix of receiver according to mtrx
//
{
    if ( mtrx == TangentStiffnessMatrix ) {
        this->computeStiffnessMatrix(answer, TangentStiffness, tStep);
    } else if ( mtrx == SecantStiffnessMatrix ) {
        this->computeStiffnessMatrix(answer, SecantStiffness, tStep);
    } else if ( mtrx == ElasticStiffnessMatrix ) {
        this->computeStiffnessMatrix(answer, ElasticStiffness, tStep);
    } else if ( mtrx == MassMatrix ) {
        this->computeMassMatrix(answer, tStep);
    } else if ( mtrx == LumpedMassMatrix ) {
        this->computeLumpedMassMatrix(answer, tStep);
    } else if ( mtrx == InitialStressMatrix ) {
        this->computeInitialStressMatrix(answer, tStep);
    } else if ( mtrx == LumpedInitialStressMatrix ) {
        this->computeLumpedInitialStressMatrix(answer, tStep);
    } else {
        OOFEM_ERROR("Unknown Type of characteristic mtrx (%s)", __CharTypeToString(mtrx) );
    }
}



void
StructuralElement :: giveCharacteristicVector(FloatArray &answer, CharType mtrx, ValueModeType mode,
                                              TimeStep *tStep)
//
// returns characteristics vector of receiver according to mtrx
//
{
    if ( mtrx == ExternalForcesVector ) {
        //this->computeForceLoadVector(answer, tStep, mode); // bp: assembled by emodel
        answer.resize(0);
    } else if ( ( mtrx == InternalForcesVector ) && ( mode == VM_Total ) ) {
        this->giveInternalForcesVector(answer, tStep);
    } else if ( ( mtrx == LastEquilibratedInternalForcesVector ) && ( mode == VM_Total ) ) {
        /* here tstep is not relevant, we set useUpdatedGpRecord = 1
         * and this will cause to integrate internal forces using existing (nontemp, equlibrated) stresses in
         * statuses. Mainly used to compute reaction forces */
        this->giveInternalForcesVector(answer, tStep, 1);
    } else if ( mtrx == LumpedMassMatrix ) {
        FloatMatrix M;
        this->computeLumpedMassMatrix(M, tStep);
        answer.resize(M.giveNumberOfColumns() );
        for ( int i = 0; i < M.giveNumberOfColumns(); ++i ) {
            answer [ i ] = M(i, i);
        }
    } else {
        OOFEM_ERROR("Unknown Type of characteristic mtrx (%s)", __CharTypeToString(mtrx) );
    }
}

void
StructuralElement :: updateYourself(TimeStep *tStep)
{
    Element :: updateYourself(tStep);

    // record initial displacement if element not active
    if ( activityTimeFunction && !isActivated(tStep) ) {
        if ( !initialDisplacements ) {
            initialDisplacements = std :: make_unique< FloatArray >();
        }

        this->computeVectorOf(VM_Total, tStep, * initialDisplacements);
    }
}


void
StructuralElement :: updateInternalState(TimeStep *tStep)
// Updates the receiver at end of step.
{
    FloatArray stress, strain;

    // force updating strains & stresses
    for ( auto &iRule : integrationRulesArray ) {
        for ( GaussPoint *gp : * iRule ) {
            this->computeStrainVector(strain, gp, tStep);
            this->computeStressVector(stress, strain, gp, tStep);
        }
    }
}

void
StructuralElement :: updateBeforeNonlocalAverage(TimeStep *tStep)
// Updates the local material quantities before nonlocal averaging
{
    /*
     * Nonlocal material, related to receiver is also passed, because it is not possible to
     * ask receiver  for its material model  pointer using giveMaterial() service (returns Material type)
     * and then to cast this Material pointer into NonlocalMaterial pointer type,
     * because it is possible to cast only the pointer of derived class to pointer to base class.
     */
    FloatArray epsilon, rotated;

    if ( this->giveParallelMode() == Element_remote ) {
        return;
    }

    // force updating local quantities
    for ( auto &iRule : integrationRulesArray ) {
        for ( GaussPoint *gp : * iRule ) {
            this->computeStrainVector(epsilon, gp, tStep);
            // provide material local strain increment - as is provided to computeRealStresVector
            // allows to update internal vars to be averaged to new state

            // not possible - produces wrong result
            StructuralNonlocalMaterialExtensionInterface *materialExt;
            materialExt =  static_cast< StructuralNonlocalMaterialExtensionInterface * >( this->giveStructuralCrossSection()->
                                                                                          giveMaterialInterface(NonlocalMaterialExtensionInterfaceType, gp) );

            if ( !materialExt ) {
                return;             //_error("updateBeforeNonlocalAverage: material with no StructuralNonlocalMaterial support");
            }
            // the material is evaluated in its axes (matcs), as in computeStressVector
            const bool inMaterialAxes = this->giveStrainInMaterialAxes(rotated, epsilon, gp);
            materialExt->updateBeforeNonlocAverage(inMaterialAxes ? rotated : epsilon, gp, tStep);
        }
    }
}


int
StructuralElement :: checkConsistency()
//
// check internal consistency
// mainly tests, whether crossSection data
// are safe for conversion to "Structural" version
//
{
    int result = 1;
    if ( !this->giveCrossSection()->testCrossSectionExtension(CS_StructuralCapability) ) {
        OOFEM_WARNING("cross-section %s without structural support", this->giveCrossSection()->giveClassName() );
        result = 0;
    }

    return result;
}

void
StructuralElement :: computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer)
{
    int numNodes = this->giveNumberOfDofManagers();
    FloatArray N(numNodes);

    int dim = this->giveSpatialDimension();

    answer.resize(dim, dim * numNodes);
    answer.zero();
    giveInterpolation()->evalN(N, iLocCoord, FEIElementGeometryWrapper(this) );

    answer.beNMatrixOf(N, dim);
}

void
StructuralElement :: condense(FloatMatrix *stiff, FloatMatrix *mass, FloatArray *load, IntArray *what)
{
    /*
     * function for condensation of stiffness matrix and if requested of load vector and
     * initial stress or mass matrices (if mass and load arguments are nonzero (not NULL) then
     * their condensation is done).
     * Based on Rayleigh-Ritz method
     */
    int i, ii, j, k;
    int nkon = what->giveSize();
    int size = stiff->giveNumberOfRows();
    double coeff, dii, lii = 0;
    FloatArray gaussCoeff;
    // stored gauss coefficient
    // for mass condensation

    // check
    if ( !stiff->isSquare() ) {
        OOFEM_ERROR("stiffness size mismatch");
    }

    if ( mass ) {
        if ( !( mass->isSquare() && mass->giveNumberOfRows() == size ) ) {
            OOFEM_ERROR("mass size mismatch");
        }
    }

    if ( load ) {
        if ( !( load->giveSize() == size ) ) {
            OOFEM_ERROR("load size mismatch");
        }
    }

    // create gauss coeff array if mass condensation requested
    if ( mass ) {
        gaussCoeff.resize(size);
    }

    for ( i = 1; i <= nkon; i++ ) {
        ii  = what->at(i);
        if ( ( ii > size ) || ( ii <= 0 ) ) {
            OOFEM_ERROR("wrong dof number");
        }

        dii = stiff->at(ii, ii);
        if ( load ) {
            lii = load->at(ii);
        }

        // stiffness matrix condensation
        for ( j = 1; j <= size; j++ ) {
            coeff = -stiff->at(j, ii) / dii;
            if ( ii != j ) {
                for ( k = 1; k <= size; k++ ) {
                    stiff->at(j, k) += stiff->at(ii, k) * coeff;
                }
            }

            if ( load ) {
                load->at(j) += coeff * lii;
            }

            if ( mass ) {
                gaussCoeff.at(j) = coeff;
            }
        }

        for ( k = 1; k <= size; k++ ) {
            stiff->at(ii, k) = 0.;
            stiff->at(k, ii) = 0.;
        }

        // mass or initial stress matrix condensation
        // uses gauss coefficients stored in gaussCoeff.
        if ( mass ) {
            for ( j = 1; j <= size; j++ ) {
                for ( k = 1; k <= size; k++ ) {
                    if ( ( ii != j ) && ( ii != k ) ) {
                        mass->at(j, k) += mass->at(j, ii) * gaussCoeff.at(k) +
                                          mass->at(ii, k) * gaussCoeff.at(j) +
                                          mass->at(ii, ii) * gaussCoeff.at(j) * gaussCoeff.at(k);
                    }
                }
            }

            for ( k = 1; k <= size; k++ ) {
                mass->at(ii, k) = 0.;
                mass->at(k, ii) = 0.;
            }
        }
    }
}


StructuralElement :: IPValueRotation
StructuralElement :: giveIPValueRotationType(InternalStateType type) const
{
    switch ( type ) {
    // tensors in their own frames (cylindrical axes, shell and beam sections) and principal values
    case IST_CylindricalStressTensor:
    case IST_CylindricalStrainTensor:
    case IST_ShellForceTensor:
    case IST_ShellForceTensorTemp:
    case IST_ShellMomentTensor:
    case IST_ShellStrainTensor:
    case IST_CurvatureTensor:
    case IST_CurvatureTensorTemp:
    case IST_MomentTensor:
    case IST_MomentTensorTemp:
    case IST_PrincipalDamageTensor:
    case IST_PrincipalDamageTempTensor:
    // materials store other data in the damage tensors (damage parameters per component or per mode, sizes other
    // than 6, e.g. CompoDamageMat, ConcreteDPM2, MisesMat, MDM in 2D)
    case IST_DamageTensor:
    case IST_DamageTensorTemp:
    case IST_DamageInvTensor:
    case IST_DamageInvTensorTemp:
        return IPValueRotation :: None;
    // directions in the frame of the material status (IST_CrackDirs is not: its layout differs between materials)
    case IST_CrackVector:
    case IST_2ndCrackVector:
    case IST_3rdCrackVector:
    case IST_PrincStressVector1:
    case IST_PrincStressVector2:
    case IST_PrincStressVector3:
        return IPValueRotation :: Vector;
    default:
        break;
    }
    InternalStateValueType valType = giveInternalStateValueType(type);
    if ( valType == ISVT_TENSOR_S3 ) {
        return IPValueRotation :: Tensor;
    } else if ( valType == ISVT_TENSOR_S3E ) {
        return IPValueRotation :: StrainTensor;
    }
    return IPValueRotation :: None;
}


bool
StructuralElement :: giveIPValueRotationAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp, IPValueFrame frame)
{
    if ( frame == IPValueFrame :: Material ) {
        return false;
    }
    FloatMatrixF< 3, 3 >E; // rows: the element axes in global components
    bool hasE = this->giveElementAxesAt(E, gp);
    if ( this->matRotation ) {
        // the status is in the material axes, whose columns are given in global components
        answer = this->giveMaterialAxesAt(gp);
        if ( frame == IPValueFrame :: Element && hasE ) {
            answer = dot(E, answer);
        }
        return true;
    }
    // the status is in the element axes
    if ( frame == IPValueFrame :: Global && hasE ) {
        answer = transpose(E);
        return true;
    }
    return false;
}


bool
StructuralElement :: giveIPValueFrameAxesAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp, IPValueFrame frame)
{
    if ( !this->hasIPValueFrames() ) {
        return false;
    }
    if ( frame == IPValueFrame :: Material && this->matRotation ) {
        answer = transpose( this->giveMaterialAxesAt(gp) ); // columns -> rows
        return true;
    }
    if ( frame == IPValueFrame :: Global || !this->giveElementAxesAt(answer, gp) ) {
        answer = eye< 3 >();
    }
    return true;
}


bool
StructuralElement :: giveMaterialOrientationAxesAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp)
{
    if ( !this->matRotation ) {
        return false;
    }
    answer = transpose( this->giveMaterialAxesAt(gp) ); // columns -> rows
    return true;
}


int
StructuralElement :: giveIPValueInFrame(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep, IPValueFrame frame)
{
    if ( !this->giveIPValue(answer, gp, type, tStep) ) {
        return 0;
    }
    if ( frame == IPValueFrame :: Material || !this->hasIPValueFrames() ) {
        return 1;
    }
    IPValueRotation rotation = this->giveIPValueRotationType(type);
    if ( rotation == IPValueRotation :: Vector ) {
        // a direction in the xy plane (2D material modes) as a vector in 3D, in the element and global frames alike
        if ( answer.giveSize() == 2 ) {
            answer.resizeWithValues(3);
        } else if ( answer.giveSize() != 3 ) {
            answer.clear();
            return 0;
        }
    }
    FloatMatrixF< 3, 3 >R;
    if ( rotation == IPValueRotation :: None || !this->giveIPValueRotationAt(R, gp, frame) ) {
        return 1;
    }
    if ( rotation == IPValueRotation :: Vector ) {
        answer = FloatArray( dot( R, FloatArrayF< 3 >(answer) ) );
        return 1;
    }
    if ( answer.giveSize() != 6 ) {
        answer.clear();
        return 0;
    }
    // tensor components (engineering shear strains halved), rotated by R t R^T
    double c = rotation == IPValueRotation :: StrainTensor ? 0.5 : 1.;
    FloatMatrixF< 3, 3 >t = {
        answer [ 0 ], c * answer [ 5 ], c * answer [ 4 ],
        c * answer [ 5 ], answer [ 1 ], c * answer [ 3 ],
        c * answer [ 4 ], c * answer [ 3 ], answer [ 2 ]
    };
    t = dot( dot(R, t), transpose(R) );
    c = 1. / c;
    answer = FloatArray :: fromIniList({ t(0, 0), t(1, 1), t(2, 2), c * t(1, 2), c * t(0, 2), c * t(0, 1) });
    return 1;
}


int
StructuralElement :: giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep)
{
    if ( type == IST_DisplacementVector ) {
        FloatArray u;
        FloatMatrix N;
        this->computeVectorOf(VM_Total, tStep, u);
        this->computeNmatrixAt(gp->giveSubPatchCoordinates(), N);
        answer.beProductOf(N, u);
        return 1;
    }
    return Element :: giveIPValue(answer, gp, type, tStep);
}


void
StructuralElement :: giveNonlocalLocationArray(IntArray &locationArray, const UnknownNumberingScheme &s)
{
    IntArray elemLocArry;

    locationArray.clear();
    // loop over element IP
    for ( IntegrationPoint *ip : * this->giveDefaultIntegrationRulePtr() ) {
        auto interface =  static_cast< NonlocalMaterialStiffnessInterface * >( this->giveStructuralCrossSection()->
                                                                               giveMaterialInterface(NonlocalMaterialStiffnessInterfaceType, ip) );


        if ( interface == NULL ) {
            locationArray.clear();
            return;
        }

        auto integrationDomainList = interface->
                                     NonlocalMaterialStiffnessInterface_giveIntegrationDomainList(ip);
        // loop over IP influencing IPs, extract corresponding element numbers and their code numbers
        for ( auto &lir : * integrationDomainList ) {
            lir.nearGp->giveElement()->giveLocationArray(elemLocArry, s);
            /*
             * Currently no care given to multiple occurences of code number in locationArray.
             */
            locationArray.followedBy(elemLocArry, 20);
        }
    } // end loop over IPs
}


void
StructuralElement :: addNonlocalStiffnessContributions(SparseMtrx &dest, const UnknownNumberingScheme &s, TimeStep *tStep)
{
    ///@todo Take into account cross section model (slaves)

    if ( !this->isActivated(tStep) ) {
        return;
    }

    // loop over element IP
    for ( IntegrationPoint *ip : * this->giveDefaultIntegrationRulePtr() ) {
        auto interface = static_cast< NonlocalMaterialStiffnessInterface * >( this->giveStructuralCrossSection()->
                                                                              giveMaterialInterface(NonlocalMaterialStiffnessInterfaceType, ip) );
        if ( interface == NULL ) {
            return;
        }

        interface->NonlocalMaterialStiffnessInterface_addIPContribution(dest, s, ip, tStep);
    }
}


int
StructuralElement :: adaptiveUpdate(TimeStep *tStep)
{
    int result = 1;
    FloatArray strain;

    for ( auto &iRule : integrationRulesArray ) {
        for ( IntegrationPoint *ip : * iRule ) {
            auto interface = static_cast< MaterialModelMapperInterface * >( this->giveStructuralCrossSection()->
                                                                            giveMaterialInterface(MaterialModelMapperInterfaceType, ip) );

            if ( interface == NULL ) {
                return 0;
            }
            this->computeStrainVector(strain, ip, tStep);
            result &= interface->MMI_update(ip, tStep, & strain);
        }
    }

    return result;
}

void StructuralElement :: giveInputRecord(DynamicInputRecord &input)
{
    Element :: giveInputRecord(input);
    if ( this->matRotation ) {
        input.setField(_IFT_StructuralElement_materialCoordinateSystem);
    }

    /// TODO: Should initialDisplacements be stored? /ES
}


StructuralCrossSection *StructuralElement :: giveStructuralCrossSection()
{
    return static_cast< StructuralCrossSection * >( this->giveCrossSection() );
}

void StructuralElement :: createMaterialStatus()
{
    StructuralCrossSection *cs = giveStructuralCrossSection();
    for ( auto &iRule : integrationRulesArray ) {
        for ( GaussPoint *gp : * iRule ) {
            cs->createMaterialStatus(* gp);
        }
    }
}


#ifdef __OOFEG

//
int
StructuralElement :: giveInternalStateAtNode(FloatArray &answer, InternalStateType type, InternalStateMode mode, int node, TimeStep *tStep)
{
    if ( type == IST_DisplacementVector ) {
        Node *n = this->giveNode(node);
        answer.resize(3);
        answer.at(1) = n->giveUpdatedCoordinate(1, tStep) - n->giveCoordinate(1);
        answer.at(2) = n->giveUpdatedCoordinate(2, tStep) - n->giveCoordinate(2);
        answer.at(3) = n->giveUpdatedCoordinate(3, tStep) - n->giveCoordinate(3);
        return 1;
    } else {
        return Element :: giveInternalStateAtNode(answer, type, mode, node, tStep);
    }
}



void
StructuralElement :: showSparseMtrxStructure(CharType mtrx, oofegGraphicContext &gc, TimeStep *tStep)
{
    if ( mtrx == TangentStiffnessMatrix ||
         mtrx == SecantStiffnessMatrix || mtrx == ElasticStiffnessMatrix ) {
        int i, j, n;
        IntArray loc;
        this->giveLocationArray(loc, EModelDefaultEquationNumbering() );

        WCRec p [ 4 ];
        GraphicObj *go;

        EASValsSetLineWidth(OOFEG_SPARSE_PROFILE_WIDTH);
        EASValsSetColor(gc.getStandardSparseProfileColor() );
        EASValsSetLayer(OOFEG_SPARSE_PROFILE_LAYER);
        EASValsSetFillStyle(FILL_SOLID);

        n = loc.giveSize();
        for ( i = 1; i <= n; i++ ) {
            if ( loc.at(i) == 0 ) {
                continue;
            }

            for ( j = i; j <= n; j++ ) {
                if ( loc.at(j) == 0 ) {
                    continue;
                }

                if ( gc.getSparseProfileMode() == 0 ) {
                    p [ 0 ].x = ( FPNum ) loc.at(i) - 0.5;
                    p [ 0 ].y = ( FPNum ) loc.at(j) - 0.5;
                    p [ 0 ].z = 0.;
                    p [ 1 ].x = ( FPNum ) loc.at(i) + 0.5;
                    p [ 1 ].y = ( FPNum ) loc.at(j) - 0.5;
                    p [ 1 ].z = 0.;
                    p [ 2 ].x = ( FPNum ) loc.at(i) + 0.5;
                    p [ 2 ].y = ( FPNum ) loc.at(j) + 0.5;
                    p [ 2 ].z = 0.;
                    p [ 3 ].x = ( FPNum ) loc.at(i) - 0.5;
                    p [ 3 ].y = ( FPNum ) loc.at(j) + 0.5;
                    p [ 3 ].z = 0.;
                    go =  CreateQuad3D(p);
                    EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | LAYER_MASK, go);
                    EMAddGraphicsToModel(ESIModel(), go);

                    p [ 0 ].x = ( FPNum ) loc.at(j) - 0.5;
                    p [ 0 ].y = ( FPNum ) loc.at(i) - 0.5;
                    p [ 0 ].z = 0.;
                    p [ 1 ].x = ( FPNum ) loc.at(j) + 0.5;
                    p [ 1 ].y = ( FPNum ) loc.at(i) - 0.5;
                    p [ 1 ].z = 0.;
                    p [ 2 ].x = ( FPNum ) loc.at(j) + 0.5;
                    p [ 2 ].y = ( FPNum ) loc.at(i) + 0.5;
                    p [ 2 ].z = 0.;
                    p [ 3 ].x = ( FPNum ) loc.at(j) - 0.5;
                    p [ 3 ].y = ( FPNum ) loc.at(i) + 0.5;
                    p [ 3 ].z = 0.;
                    go =  CreateQuad3D(p);
                    EGWithMaskChangeAttributes(WIDTH_MASK | FILL_MASK | COLOR_MASK | LAYER_MASK, go);
                    EMAddGraphicsToModel(ESIModel(), go);
                } else {
                    p [ 0 ].x = ( FPNum ) loc.at(i);
                    p [ 0 ].y = ( FPNum ) loc.at(j);
                    p [ 0 ].z = 0.;

                    EASValsSetMType(SQUARE_MARKER);
                    go = CreateMarker3D(p);
                    EGWithMaskChangeAttributes(COLOR_MASK | LAYER_MASK | VECMTYPE_MASK, go);
                    EMAddGraphicsToModel(ESIModel(), go);

                    p [ 0 ].x = ( FPNum ) loc.at(j);
                    p [ 0 ].y = ( FPNum ) loc.at(i);
                    p [ 0 ].z = 0.;

                    EASValsSetMType(SQUARE_MARKER);
                    go = CreateMarker3D(p);
                    EGWithMaskChangeAttributes(COLOR_MASK | LAYER_MASK | VECMTYPE_MASK, go);
                    EMAddGraphicsToModel(ESIModel(), go);
                }
            }
        }
    }
}

void
StructuralElement :: showExtendedSparseMtrxStructure(CharType mtrx, oofegGraphicContext &gc, TimeStep *tStep)
{
    if ( mtrx == TangentStiffnessMatrix ) {
        // loop over element IP
        for ( IntegrationPoint *ip : * this->giveDefaultIntegrationRulePtr() ) {
            auto interface = static_cast< NonlocalMaterialStiffnessInterface * >( this->giveStructuralCrossSection()->
                                                                                  giveMaterialInterface(NonlocalMaterialStiffnessInterfaceType, ip) );

            if ( interface == NULL ) {
                return;
            }
            interface->NonlocalMaterialStiffnessInterface_showSparseMtrxStructure(ip, gc, tStep);
        }
    }
}

#endif
} // end namespace oofem
