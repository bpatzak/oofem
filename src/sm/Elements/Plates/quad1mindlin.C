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

#include "sm/Elements/Plates/quad1mindlin.h"
#include "sm/Materials/structuralms.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "node.h"
#include "material.h"
#include "crosssection.h"
#include "gausspoint.h"
#include "gaussintegrationrule.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "intarray.h"
#include "load.h"
#include "mathfem.h"
#include "fei2dquadlin.h"
#include "classfactory.h"
#include "parametermanager.h"
#include "paramkey.h"
#include "dynamicinputrecord.h"

namespace oofem {
REGISTER_Element(Quad1Mindlin);
ParamKey Quad1Mindlin::IPK_Quad1Mindlin_reducedIntegration(_IFT_Quad1Mindlin_ReducedIntegration);
ParamKey Quad1Mindlin::IPK_Quad1Mindlin_fullIntegration(_IFT_Quad1Mindlin_FullIntegration);

FEI2dQuadLin Quad1Mindlin::interp_lin(1, 2);

Quad1Mindlin::Quad1Mindlin(int n, Domain *aDomain) :
    StructuralElement(n, aDomain), ZZNodalRecoveryModelInterface(this),
    SPRNodalRecoveryModelInterface()
{
    numberOfGaussPoints = 4;
    numberOfDofMans = 4;
}

FEInterpolation *
Quad1Mindlin::giveInterpolation() const
{
    return & interp_lin;
}

FEInterpolation *
Quad1Mindlin::giveInterpolation(DofIDItem id) const
{
    return & interp_lin;
}

void
Quad1Mindlin::computeGaussPoints()
{
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 5);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], numberOfGaussPoints, this);
    }
}


void
Quad1Mindlin::computeBodyLoadVectorAt(FloatArray &answer, Load *forLoad, TimeStep *tStep, ValueModeType mode)
{
    // Only gravity load
    FloatArray gravity;

    if ( ( forLoad->giveBCGeoType() != BodyLoadBGT ) || ( forLoad->giveBCValType() != ForceLoadBVT ) ) {
        OOFEM_ERROR("unknown load type");
    }

    // the components for the DOFs w, theta_x, theta_y (or by the load's dofs): the acceleration in w is the first
    // (it was the third, which is theta_y)
    this->computeBodyLoadComponents(gravity, forLoad, tStep, mode);

    if ( gravity.giveSize() ) {
        FloatArrayF< 4 >force;
        ///@todo Other/higher integration for lumped mass matrices perhaps?
        for ( auto &gp: * integrationRulesArray [ 0 ] ) {
            auto n = this->interp_lin.evalN( gp->giveNaturalCoordinates() );
            double dV = this->computeVolumeAround(gp) * this->giveCrossSection()->give(CS_Thickness, gp);
            double load = this->giveStructuralCrossSection()->give('d', gp) * gravity.at(1) * dV;
            force += load * n;
        }

        answer.resize(12);
        answer.zero();
        answer.at(1)  = force.at(1);
        answer.at(4)  = force.at(2);
        answer.at(7)  = force.at(3);
        answer.at(10) = force.at(4);
    } else {
        answer.clear();
    }
}


void
Quad1Mindlin::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int li, int ui)
// Returns the [5x12] strain-displacement matrix {B} of the receiver,
// evaluated at gp.
{
    const auto &lc = gp->giveNaturalCoordinates();
    auto dn = this->interp_lin.evaldNdx( lc, FEIElementGeometryWrapper(this) ).second;
    auto n = this->interp_lin.evalN(lc);

    answer.resize(5, 12);
    answer.zero();

    // the bending strains (the DOFs of a node: w, fi_x, fi_y)
    for ( int i = 0; i < 4; ++i ) {
        answer(0, 2 + i * 3) =  dn(0, i);// kappa_x = d(fi_y)/dx
        answer(1, 1 + i * 3) = -dn(1, i); // kappa_y = -d(fi_x)/dy
        answer(2, 2 + i * 3) =  dn(1, i);// kappa_xy=d(fi_y)/dy-d(fi_x)/dx
        answer(2, 1 + i * 3) = -dn(0, i);
    }

    if ( this->fullIntegrationFlag ) {
        // the shear strains of the displacements at the point
        for ( int i = 0; i < 4; ++i ) {
            answer(3, 0 + i * 3) = dn(0, i); // gamma_xz = fi_y+dw/dx
            answer(3, 2 + i * 3) = n [ i ];
            answer(4, 0 + i * 3) = dn(1, i);// gamma_yz = -fi_x+dw/dy
            answer(4, 1 + i * 3) = -n [ i ];
        }
        return;
    }

    // MITC4 (Bathe and Dvorkin 1985): the covariant shear strains gamma_xi = x_,xi . gamma (gamma = grad w + psi,
    // psi = (fi_y, -fi_x)) taken at the midpoints of the edges eta = +-1 and interpolated linearly in eta, gamma_eta
    // at the midpoints of the edges xi = +-1 interpolated in xi, transformed to x, y with the inverse Jacobian at the
    // point: no shear locking and no spurious zero energy modes
    FloatArrayF< 4 >x, y;
    for ( int i = 0; i < 4; ++i ) {
        x [ i ] = this->giveNode(i + 1)->giveCoordinate(1);
        y [ i ] = this->giveNode(i + 1)->giveCoordinate(2);
    }
    // the covariant shear strain along the natural direction dir (0: xi, 1: eta) at the natural point p
    auto covariantShear = [ & ] (const FloatArrayF< 2 > &p, int dir) {
        auto np = this->interp_lin.evalN(p);
        auto dnp = this->interp_lin.evaldNdxi(p);
        double xd = 0., yd = 0.; // x_,dir and y_,dir
        for ( int i = 0; i < 4; ++i ) {
            xd += dnp(dir, i) * x [ i ];
            yd += dnp(dir, i) * y [ i ];
        }
        FloatArrayF< 12 >row;
        for ( int i = 0; i < 4; ++i ) {
            row [ 0 + i * 3 ] = dnp(dir, i); // w_,dir
            row [ 2 + i * 3 ] = np [ i ] * xd; // psi_x = fi_y
            row [ 1 + i * 3 ] = -np [ i ] * yd; // psi_y = -fi_x
        }
        return row;
    };
    const double xi = lc.at(1), eta = lc.at(2);
    auto gxi = 0.5 * ( 1. + eta ) * covariantShear({ 0., 1. }, 0) + 0.5 * ( 1. - eta ) * covariantShear({ 0., -1. }, 0);
    auto geta = 0.5 * ( 1. + xi ) * covariantShear({ 1., 0. }, 1) + 0.5 * ( 1. - xi ) * covariantShear({ -1., 0. }, 1);
    // gamma_nat = J gamma_cart with J = [x_,xi y_,xi; x_,eta y_,eta] at the point
    auto dnxi = this->interp_lin.evaldNdxi({ xi, eta });
    FloatMatrixF< 2, 2 >J;
    for ( int i = 0; i < 4; ++i ) {
        J(0, 0) += dnxi(0, i) * x [ i ];
        J(0, 1) += dnxi(0, i) * y [ i ];
        J(1, 0) += dnxi(1, i) * x [ i ];
        J(1, 1) += dnxi(1, i) * y [ i ];
    }
    auto Ji = inv(J);
    for ( int k = 0; k < 12; ++k ) {
        answer(3, k) = Ji(0, 0) * gxi [ k ] + Ji(0, 1) * geta [ k ];
        answer(4, k) = Ji(1, 0) * gxi [ k ] + Ji(1, 1) * geta [ k ];
    }
}


void
Quad1Mindlin::computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveGeneralizedStress_Plate(strain, gp, tStep);
}


void
Quad1Mindlin::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->give2dPlateStiffMtrx(rMode, gp, tStep);
}


void
Quad1Mindlin::initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    ParameterManager &ppm = this->giveDomain()->elementPPM;
    PM_CHECK_FLAG_AND_REPORT(ppm, ir, this->number, IPK_Quad1Mindlin_reducedIntegration, priority, reducedIntegrationFlag);
    PM_CHECK_FLAG_AND_REPORT(ppm, ir, this->number, IPK_Quad1Mindlin_fullIntegration, priority, fullIntegrationFlag);
    if ( reducedIntegrationFlag && fullIntegrationFlag ) {
        OOFEM_WARNING("element %d: reducedintegration (the MITC4 shear) and fullintegration given, fullintegration used", this->number);
    }
    StructuralElement::initializeFrom(ir, priority);
}


void
Quad1Mindlin::giveInputRecord(DynamicInputRecord &input)
{
    StructuralElement::giveInputRecord(input);
    if ( fullIntegrationFlag ) {
        input.setField(_IFT_Quad1Mindlin_FullIntegration);
    }
    if ( reducedIntegrationFlag ) {
        input.setField(_IFT_Quad1Mindlin_ReducedIntegration);
    }
}


void
Quad1Mindlin::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = { D_w, R_u, R_v };
}


void
Quad1Mindlin::computeMidPlaneNormal(FloatArray &answer, const GaussPoint *gp)
{
    FloatArrayF< 3 >u = this->giveNode(2)->giveCoordinates() - this->giveNode(1)->giveCoordinates();
    FloatArrayF< 3 >v = this->giveNode(3)->giveCoordinates() - this->giveNode(1)->giveCoordinates();

    auto n = cross(u, v);
    answer = n / norm(n);
}


double
Quad1Mindlin::giveCharacteristicLength(const FloatArray &normalToCrackPlane)
{
    return this->giveCharacteristicLengthForPlaneElements(normalToCrackPlane);
}


double
Quad1Mindlin::computeVolumeAround(GaussPoint *gp)
{
    double weight = gp->giveWeight();
    double detJ = fabs(this->interp_lin.giveTransformationJacobian(gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) ) );
    return detJ * weight;
}


void
Quad1Mindlin::computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep)
// Returns the lumped mass matrix of the receiver.
{
    ///@todo Other/higher integration for lumped mass matrices perhaps?
    double mass = 0.;
    for ( GaussPoint *gp: * integrationRulesArray [ 0 ] ) {
        double dV = this->computeVolumeAround(gp)*this->giveCrossSection()->give(CS_Thickness, gp);
        mass += dV * this->giveStructuralCrossSection()->give('d', gp);
    }

    answer.resize(12, 12);
    answer.zero();
    answer.at(1, 1) = mass * 0.25;
    answer.at(4, 4) = mass * 0.25;
    answer.at(7, 7) = mass * 0.25;
    answer.at(10, 10) = mass * 0.25;
}


int
Quad1Mindlin::giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep)
{
    answer.resize(6);
    auto ms = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() );
    if ( type == IST_ShellForceTensor || type == IST_ShellStrainTensor ) {
        const auto &s = type == IST_ShellForceTensor ? ms->giveStressVector() : ms->giveStrainVector();
        answer.at(1) = 0.0; // nx
        answer.at(2) = 0.0; // ny
        answer.at(3) = 0.0; // nz
        answer.at(4) = s.at(5); // vyz
        answer.at(5) = s.at(4); // vxz
        answer.at(6) = 0.0; // vxy
        return 1;
    } else if ( type == IST_ShellMomentTensor || type == IST_CurvatureTensor ) {
        const auto &s = type == IST_ShellMomentTensor ? ms->giveStressVector() : ms->giveStrainVector();
        answer.at(1) = s.at(1); // mx
        answer.at(2) = s.at(2); // my
        answer.at(3) = 0.0;     // mz
        answer.at(4) = 0.0;     // myz
        answer.at(5) = 0.0;     // mxz
        answer.at(6) = s.at(3); // mxy
        return 1;
    } else {
        return StructuralElement::giveIPValue(answer, gp, type, tStep);
    }
}

void
Quad1Mindlin::giveEdgeDofMapping(IntArray &answer, int iEdge) const
{
    if ( iEdge == 1 ) { // edge between nodes 1 2
        answer = { 1, 2, 3, 4, 5, 6 };
    } else if ( iEdge == 2 ) { // edge between nodes 2 3
        answer = { 4, 5, 6, 7, 8, 9 };
    } else if ( iEdge == 3 ) { // edge between nodes 3 4
        answer = { 7, 8, 9, 10, 11, 12 };
    } else if ( iEdge == 4 ) { // edge between nodes 4 1
        answer = { 10, 11, 12, 1, 2, 3 };
    } else {
        OOFEM_ERROR("wrong edge number");
    }
}


double
Quad1Mindlin::computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    double detJ = this->interp_lin.edgeGiveTransformationJacobian(iEdge, gp->giveNaturalCoordinates(), FEIElementGeometryWrapper(this) );
    return detJ * gp->giveWeight();
}


int
Quad1Mindlin::computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp)
{
    const auto &edgeNodes = this->interp_lin.computeLocalEdgeMapping(iEdge);

    auto nodeA = this->giveNode(edgeNodes.at(1) );
    auto nodeB = this->giveNode(edgeNodes.at(2) );

    double dx = nodeB->giveCoordinate(1) - nodeA->giveCoordinate(1);
    double dy = nodeB->giveCoordinate(2) - nodeA->giveCoordinate(2);
    double length = sqrt(dx * dx + dy * dy);

    answer.resize(3, 3);
    answer.zero();
    answer.at(1, 1) = 1.0;
    answer.at(2, 2) = dx / length;
    answer.at(2, 3) = -dy / length;
    answer.at(3, 2) = -answer.at(2, 3);
    answer.at(3, 3) = answer.at(2, 2);

    return 1;
}
Interface *
Quad1Mindlin::giveInterface(InterfaceType interface)
{
    if ( interface == ZZNodalRecoveryModelInterfaceType ) {
        return static_cast< ZZNodalRecoveryModelInterface * >( this );
    } else if ( interface == SPRNodalRecoveryModelInterfaceType ) {
        return static_cast< SPRNodalRecoveryModelInterface * >( this );
    }

    return nullptr;
}



void
Quad1Mindlin::SPRNodalRecoveryMI_giveSPRAssemblyPoints(IntArray &pap)
{
    pap.resize(4);
    for ( int i = 1; i < 5; i++ ) {
        pap.at(i) = this->giveNode(i)->giveNumber();
    }
}

void
Quad1Mindlin::SPRNodalRecoveryMI_giveDofMansDeterminedByPatch(IntArray &answer, int pap)
{
    int found = 0;
    answer.resize(1);

    for ( int i = 1; i < 5; i++ ) {
        if ( pap == this->giveNode(i)->giveNumber() ) {
            found = 1;
        }
    }

    if ( found ) {
        answer.at(1) = pap;
    } else {
        OOFEM_ERROR("node unknown");
    }
}
} // end namespace oofem
