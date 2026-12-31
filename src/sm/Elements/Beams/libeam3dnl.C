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

#include "sm/Elements/Beams/libeam3dnl.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "sm/Materials/structuralms.h"
#include "node.h"
#include "material.h"
#include "contextioerr.h"
#include "gausspoint.h"
#include "gaussintegrationrule.h"
#include "floatmatrix.h"
#include "intarray.h"
#include "floatarray.h"
#include "mathfem.h"
#include "timestep.h"
#include "classfactory.h"
#include "parametermanager.h"
#include "paramkey.h"

#ifdef __OOFEG
 #include "oofeggraphiccontext.h"
#endif

namespace oofem {
REGISTER_Element(LIBeam3dNL);
ParamKey LIBeam3dNL::IPK_LIBeam3dNL_refnode("refnode");

LIBeam3dNL::LIBeam3dNL(int n, Domain *aDomain) : NLStructuralElement(n, aDomain), tc(3, 3), tempTc(3, 3)   //, kappa (3)
{
    numberOfDofMans    = 2;
    l0                 = 0.;
    tempTcCounter      = 0;
    referenceNode      = 0;
    // init kappa vector at centre
    // kappa.zero();
}


void
LIBeam3dNL::computeSMtrx(FloatMatrix &answer, FloatArray &vec)
{
    if ( vec.giveSize() != 3 ) {
        OOFEM_ERROR("vec param size mismatch");
    }

    answer.resize(3, 3);

    answer.at(1, 1) = answer.at(2, 2) = answer.at(3, 3) = 0.;
    answer.at(1, 2) = -vec.at(3);
    answer.at(1, 3) =  vec.at(2);
    answer.at(2, 1) =  vec.at(3);
    answer.at(2, 3) = -vec.at(1);
    answer.at(3, 1) = -vec.at(2);
    answer.at(3, 2) =  vec.at(1);
}


void
LIBeam3dNL::computeRotMtrx(FloatMatrix &answer, FloatArray &psi)
{
    FloatMatrix S(3, 3), SS(3, 3);
    double psiSize;

    if ( psi.giveSize() != 3 ) {
        OOFEM_ERROR("psi param size mismatch");
    }

    answer.resize(3, 3);
    answer.zero();

    psiSize = psi.computeNorm();
    answer.at(1, 1) = answer.at(2, 2) = answer.at(3, 3) = 1.;

    if ( psiSize <= 1.e-40 ) {
        return;
    }

    this->computeSMtrx(S, psi);
    SS.beProductOf(S, S);
    S.times(sin(psiSize) / psiSize);
    SS.times( ( 1. - cos(psiSize) ) / ( psiSize * psiSize ) );

    answer.add(S);
    answer.add(SS);
}


void
LIBeam3dNL::updateTempTriad(TimeStep *tStep)
{
    // test if not previously done
    if ( tStep->giveSolutionStateCounter() == tempTcCounter ) {
        return;
    }

    FloatArray u, centreSpin(3);
    FloatMatrix dR(3, 3);

    // ask element's displacement increments
    this->computeVectorOf(VM_Incremental, tStep, u);

    // interpolate spin at the centre
    centreSpin.at(1) = 0.5 * ( u.at(4) + u.at(10) );
    centreSpin.at(2) = 0.5 * ( u.at(5) + u.at(11) );
    centreSpin.at(3) = 0.5 * ( u.at(6) + u.at(12) );

    // compute rotation matrix from centreSpin pseudovector
    this->computeRotMtrx(dR, centreSpin);

    // update triad
    tempTc.beProductOf(dR, tc);
    // remember timestamp
    tempTcCounter = tStep->giveSolutionStateCounter();
}


void
LIBeam3dNL::computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep)
{
    FloatArray xd(3), eps(3), curv(3);

    // update temp triad
    this->updateTempTriad(tStep);

    this->computeXdVector(xd, tStep);

    // compute eps_xl, gamma_l2, gamma_l3
    eps.beTProductOf(tempTc, xd);
    eps.times(1. / this->l0);
    eps.at(1) -= 1.0;

    // update curvature at midpoint
    this->computeTempCurv(curv, tStep);

    answer.resize(6);
    answer.at(1) = eps.at(1); // eps_xl
    answer.at(2) = eps.at(2); // gamma_l2
    answer.at(3) = eps.at(3); // gamma_l3
    answer.at(4) = curv.at(1); // kappa_1
    answer.at(5) = curv.at(2); // kappa_2
    answer.at(6) = curv.at(3); // kappa_3
}


void
LIBeam3dNL::computeXMtrx(FloatMatrix &answer, TimeStep *tStep)
{
    FloatArray xd(3);
    FloatMatrix s(3, 3);

    this->computeXdVector(xd, tStep);
    this->computeSMtrx(s, xd);

    answer.resize(12, 6);
    answer.zero();

    for ( int i = 1; i < 4; i++ ) {
        answer.at(i, i)      = -1.0;
        answer.at(i + 6, i)   =  1.0;
        answer.at(i + 3, i + 3) = -1.0;
        answer.at(i + 9, i + 3) =  1.0;

        for ( int j = 1; j < 4; j++ ) {
            answer.at(i + 3, j) = answer.at(i + 9, j) = 0.5 * s.at(j, i);
        }
    }
}


void
LIBeam3dNL::giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord)
{
    GaussPoint *gp = this->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0);
    FloatArray nm(6), stress, strain;
    FloatMatrix x;
    double s1, s2;

    // update temp triad
    this->updateTempTriad(tStep);

    if ( useUpdatedGpRecord == 1 ) {
        stress = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() )->giveStressVector();
    } else {
        this->computeStrainVector(strain, gp, tStep);
        this->computeStressVector(stress, strain, gp, tStep);
    }

    for ( int i = 1; i <= 3; i++ ) {
        s1 = s2 = 0.0;
        for ( int j = 1; j <= 3; j++ ) {
            s1 += tempTc.at(i, j) * stress.at(j);
            s2 += tempTc.at(i, j) * stress.at(j + 3);
        }

        nm.at(i)   = s1;
        nm.at(i + 3) = s2;
    }

    this->computeXMtrx(x, tStep);
    answer.beProductOf(x, nm);
}


void
LIBeam3dNL::computeXdVector(FloatArray &answer, TimeStep *tStep)
{
    FloatArray u(3);

    answer.resize(3);
    // ask element's displacements
    this->computeVectorOf(VM_Total, tStep, u);

    answer.at(1) = ( this->giveNode(2)->giveCoordinate(1) + u.at(7) ) -
                   ( this->giveNode(1)->giveCoordinate(1) + u.at(1) );
    answer.at(2) = ( this->giveNode(2)->giveCoordinate(2) + u.at(8) ) -
                   ( this->giveNode(1)->giveCoordinate(2) + u.at(2) );
    answer.at(3) = ( this->giveNode(2)->giveCoordinate(3) + u.at(9) ) -
                   ( this->giveNode(1)->giveCoordinate(3) + u.at(3) );
}


namespace {
/// The skew matrix S(v) of the cross product, S(v) a = v x a.
FloatMatrixF< 3, 3 >skewMatrix(const FloatArrayF< 3 > &v)
{
    FloatMatrixF< 3, 3 >S;
    S(0, 1) = -v [ 2 ];
    S(0, 2) = v [ 1 ];
    S(1, 0) = v [ 2 ];
    S(1, 2) = -v [ 0 ];
    S(2, 0) = -v [ 1 ];
    S(2, 1) = v [ 0 ];
    return S;
}

/// Writes the 3x3 block b at the rows 3 r and columns 3 c (0-based block indices) of a.
template< std::size_t N, std::size_t M >
void setBlock(FloatMatrixF< N, M > &a, int r, int c, const FloatMatrixF< 3, 3 > &b)
{
    for ( int i = 0; i < 3; i++ ) {
        for ( int j = 0; j < 3; j++ ) {
            a(3 * r + i, 3 * c + j) = b(i, j);
        }
    }
}
}


FloatMatrixF< 3, 3 >
LIBeam3dNL::computeLeftJacobian(const FloatArrayF< 3 > &psi)
{
    // J_l = I + (1 - cos t) / t^2 S + (t - sin t) / t^3 S^2, t = |psi| (series for a small t)
    const double t = norm(psi);
    double a, b;
    if ( t < 1.e-3 ) {
        a = 0.5 - t * t / 24.;
        b = 1. / 6. - t * t / 120.;
    } else {
        const double sh = std::sin(0.5 * t);
        a = 2. * sh * sh / ( t * t ); // (1 - cos t) / t^2, without the cancellation of 1 - cos t
        b = ( t - std::sin(t) ) / ( t * t * t );
    }
    auto S = skewMatrix(psi);
    return eye< 3 >() + a * S + b * dot(S, S);
}


FloatMatrixF< 3, 3 >
LIBeam3dNL::computeRightJacobianDerivative(const FloatArrayF< 3 > &psi, const FloatArrayF< 3 > &a)
{
    // J_r a = a - alpha psi x a + beta (psi (psi . a) - a t^2), alpha = (1 - cos t) / t^2, beta = (t - sin t) / t^3:
    // d/dpsi = alpha S(a) - (psi x a) alpha'/t psi^T + beta ((psi . a) I + psi a^T - 2 a psi^T)
    //          + (psi (psi . a) - a t^2) beta'/t psi^T
    const double t = norm(psi);
    double alpha, beta, dalpha, dbeta; // dalpha = alpha'(t) / t, dbeta = beta'(t) / t
    if ( t < 1.e-3 ) {
        alpha = 0.5 - t * t / 24.;
        beta = 1. / 6. - t * t / 120.;
        dalpha = -1. / 12. + t * t / 180.;
        dbeta = -1. / 60. + t * t / 1260.;
    } else {
        const double sn = std::sin(t), sh = std::sin(0.5 * t), t2 = t * t;
        const double omc = 2. * sh * sh; // 1 - cos t, without the cancellation
        alpha = omc / t2;
        beta = ( t - sn ) / ( t2 * t );
        dalpha = ( t * sn - 2. * omc ) / ( t2 * t2 );
        dbeta = omc / ( t2 * t2 ) - 3. * ( t - sn ) / ( t2 * t2 * t );
    }
    const double pa = dot(psi, a);
    auto psixa = cross(psi, a);
    auto C = alpha * skewMatrix(a) - dalpha * dyad(psixa, psi) +
             beta * ( pa * eye< 3 >() + dyad(psi, a) - 2. * dyad(a, psi) ) +
             dbeta * dyad(pa * psi - ( t * t ) * a, psi);
    return C;
}


FloatMatrixF< 12, 12 >
LIBeam3dNL::computeConsistentTangent(const FloatArrayF< 3 > &xd, const FloatMatrixF< 3, 3 > &T, const FloatMatrixF< 3, 3 > &Tn,
                                     const FloatArrayF< 3 > &psi, const FloatArrayF< 3 > &psip, double l0,
                                     const FloatArrayF< 6 > &stress, const FloatMatrixF< 6, 6 > &D, bool exactCurvature)
{
    // the derivatives of the chord, of the rotation of the centre and of psi' with respect to (u1, r1, u2, r2)
    const auto I = eye< 3 >();
    FloatMatrixF< 3, 12 >Gx, Gpsi, Gpsip;
    setBlock(Gx, 0, 0, -1. * I);
    setBlock(Gx, 0, 2, I);
    setBlock(Gpsi, 0, 1, 0.5 * I);
    setBlock(Gpsi, 0, 3, 0.5 * I);
    setBlock(Gpsip, 0, 1, ( -1. / l0 ) * I);
    setBlock(Gpsip, 0, 3, ( 1. / l0 ) * I);
    // the triad rotates by d(phi) = J_l(psi) d(psi): dT = S(d phi) T
    auto Gphi = dot(computeLeftJacobian(psi), Gpsi);

    // the strains: d(eps) = T^T (d xd + xd x d(phi)) / l0, d(kappa) = Tn^T (J_r d(psi') + dJ_r/dpsi psi' d(psi))
    auto Bn = ( 1. / l0 ) * Tdot(T, Gx + dot(skewMatrix(xd), Gphi) );
    FloatMatrixF< 3, 12 >Bk;
    if ( exactCurvature ) {
        auto Jr = computeLeftJacobian(-1. * psi);
        Bk = Tdot(Tn, dot(Jr, Gpsip) + dot(computeRightJacobianDerivative(psi, psip), Gpsi) );
    } else {
        Bk = Tdot(Tn, Gpsip);
    }
    FloatMatrixF< 6, 12 >B;
    for ( int j = 0; j < 12; j++ ) {
        for ( int i = 0; i < 3; i++ ) {
            B(i, j) = Bn(i, j);
            B(i + 3, j) = Bk(i, j);
        }
    }
    auto dS = dot(D, B); // d(n_l, m_l)

    // n = T n_l, m = T m_l: dn = T dn_l + d(phi) x n = T dn_l - S(n) d(phi)
    FloatArrayF< 3 >nl = { stress [ 0 ], stress [ 1 ], stress [ 2 ] }, ml = { stress [ 3 ], stress [ 4 ], stress [ 5 ] };
    auto n = dot(T, nl), m = dot(T, ml);
    FloatMatrixF< 3, 12 >dnl, dml;
    for ( int j = 0; j < 12; j++ ) {
        for ( int i = 0; i < 3; i++ ) {
            dnl(i, j) = dS(i, j);
            dml(i, j) = dS(i + 3, j);
        }
    }
    auto dn = dot(T, dnl) - dot(skewMatrix(n), Gphi);
    auto dm = dot(T, dml) - dot(skewMatrix(m), Gphi);

    // f = (-n, -xd x n / 2 - m, n, -xd x n / 2 + m); d(xd x n) = -S(n) d(xd) + S(xd) dn
    auto dxn = dot(skewMatrix(n), Gx) * -1. + dot(skewMatrix(xd), dn);
    FloatMatrixF< 12, 12 >K;
    for ( int j = 0; j < 12; j++ ) {
        for ( int i = 0; i < 3; i++ ) {
            K(i, j) = -dn(i, j);
            K(i + 3, j) = -0.5 * dxn(i, j) - dm(i, j);
            K(i + 6, j) = dn(i, j);
            K(i + 9, j) = -0.5 * dxn(i, j) + dm(i, j);
        }
    }
    return K;
}


void
LIBeam3dNL::computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep)
{
    // the consistent tangent of the internal forces (the former tangent had the geometric terms of the rotation of the
    // triad twice, and the material part used the current triad for the curvatures, measured in the triad of the
    // last equilibrium): Newton-Raphson converged only linearly
    GaussPoint *gp = this->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0);
    this->updateTempTriad(tStep);

    FloatArray xd, strain, stress, u;
    FloatMatrix d;
    this->computeXdVector(xd, tStep);
    this->computeStrainVector(strain, gp, tStep);
    this->computeStressVector(stress, strain, gp, tStep);
    this->computeConstitutiveMatrixAt(d, rMode, gp, tStep);
    this->computeVectorOf(VM_Incremental, tStep, u);
    FloatArrayF< 3 >psi, psip;
    for ( int i = 0; i < 3; i++ ) {
        psi [ i ] = 0.5 * ( u [ 3 + i ] + u [ 9 + i ] );
        psip [ i ] = ( u [ 9 + i ] - u [ 3 + i ] ) / this->l0;
    }
    answer = computeConsistentTangent(FloatArrayF< 3 >(xd), FloatMatrixF< 3, 3 >(tempTc), FloatMatrixF< 3, 3 >(tc), psi, psip,
                                      this->l0, FloatArrayF< 6 >(stress), FloatMatrixF< 6, 6 >(d), false);
}


void
LIBeam3dNL::computeGaussPoints()
// Sets up the array of Gauss Points of the receiver.
{
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 2);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], 1, this);
    }
}


void
LIBeam3dNL::initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    // first call parent
    NLStructuralElement::initializeFrom(ir, priority);
    ParameterManager &ppm = this->giveDomain()->elementPPM;
    PM_UPDATE_PARAMETER(referenceNode, ppm, ir, this->number, IPK_LIBeam3dNL_refnode, priority);
}

void
LIBeam3dNL::postInitialize()
{
    NLStructuralElement::postInitialize();
    ParameterManager &ppm = this->giveDomain()->elementPPM;
    PM_ELEMENT_ERROR_IFNOTSET(ppm, this->number, IPK_LIBeam3dNL_refnode);
    if ( referenceNode == 0 ) {
        OOFEM_ERROR("wrong reference node specified");
    }
    // compute initial triad at centre - requires nodal coordinates
    FloatMatrix lcs;
    this->giveLocalCoordinateSystem(lcs);
    this->tc.beTranspositionOf(lcs);

}

double
LIBeam3dNL::computeLength()
// Returns the original length (l0) of the receiver.
{
    double dx, dy, dz;
    Node *nodeA, *nodeB;

    if ( l0 == 0. ) {
        nodeA   = this->giveNode(1);
        nodeB   = this->giveNode(2);
        dx      = nodeB->giveCoordinate(1) - nodeA->giveCoordinate(1);
        dy      = nodeB->giveCoordinate(2) - nodeA->giveCoordinate(2);
        dz      = nodeB->giveCoordinate(3) - nodeA->giveCoordinate(3);
        l0      = sqrt(dx * dx + dy * dy + dz * dz);
    }

    return l0;
}


void
LIBeam3dNL::computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep)
// Returns the lumped mass matrix of the receiver in global axes: half of the mass and of the rotary inertia of the
// element at each node.
{
    GaussPoint *gp = integrationRulesArray [ 0 ]->getIntegrationPoint(0);
    double density = this->giveStructuralCrossSection()->give('d', gp);
    double halfMass   = density * this->giveCrossSection()->give(CS_Area, gp) * this->computeLength() / 2.;
    answer.resize(12, 12);
    answer.zero();
    answer.at(1, 1) = answer.at(2, 2) = answer.at(3, 3) = halfMass;
    answer.at(7, 7) = answer.at(8, 8) = answer.at(9, 9) = halfMass;

    // the rotary inertia rho l / 2 (Iy + Iz, Iy, Iz) about the local axes, which the global rotations see as T J T^T
    // (T = tc, the triad of the last equilibrium, columns the local axes); J on the global rotations as they are holds
    // only for a beam along the global axes
    const double Iy = this->giveCrossSection()->give(CS_InertiaMomentY, gp);
    const double Iz = this->giveCrossSection()->give(CS_InertiaMomentZ, gp);
    const double J[ 3 ] = { ( Iy + Iz ), Iy, Iz };
    const double halfRotMass = density * this->computeLength() / 2.;
    for ( int i = 1; i <= 3; i++ ) {
        for ( int j = 1; j <= 3; j++ ) {
            double m = 0.;
            for ( int k = 1; k <= 3; k++ ) {
                m += tc.at(i, k) * J [ k - 1 ] * tc.at(j, k);
            }
            answer.at(3 + i, 3 + j) = answer.at(9 + i, 9 + j) = halfRotMass * m;
        }
    }
}


void
LIBeam3dNL::computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer)
// Returns the displacement interpolation matrix {N} of the receiver, eva-
// luated at gp.
{
    double ksi, n1, n2;

    ksi = iLocCoord.at(1);
    n1  = ( 1. - ksi ) * 0.5;
    n2  = ( 1. + ksi ) * 0.5;

    answer.resize(6, 12);
    answer.zero();

    // u
    answer.at(1, 1) = n1;
    answer.at(1, 7) = n2;
    // v
    answer.at(2, 2) = n1;
    answer.at(2, 8) = n2;
    // w
    answer.at(3, 3) = n1;
    answer.at(3, 9) = n2;
    // fi_x
    answer.at(4, 4)  = n1;
    answer.at(4, 10) = n2;
    // fi_y
    answer.at(5, 5)  = n1;
    answer.at(5, 11) = n2;
    // fi_z
    answer.at(6, 6)  = n1;
    answer.at(6, 12) = n2;
}


double
LIBeam3dNL::computeVolumeAround(GaussPoint *gp)
// Returns the length of the receiver. This method is valid only if 1
// Gauss point is used.
{
    double weight  = gp->giveWeight();
    return weight * 0.5 * this->computeLength();
}


int
LIBeam3dNL::giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep)
{
    ///@todo This should be a common inheritance for all 3d beams (and a similar one for 2D beams)
    /// to support all the sensible moment/force tensors.
    if ( type == IST_BeamForceMomentTensor ) {
        answer = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() )->giveStressVector();
        return 1;
    } else if ( type == IST_BeamStrainCurvatureTensor ) {
        answer = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() )->giveStrainVector();
        return 1;
    } else {
        return StructuralElement::giveIPValue(answer, gp, type, tStep);
    }
}


void
LIBeam3dNL::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = { D_u, D_v, D_w, R_u, R_v, R_w };
}


int
LIBeam3dNL::computeGlobalCoordinates(Coordinates &answer, const FloatArray &lcoords)
{
    double ksi, n1, n2;

    ksi = lcoords.at(1);
    n1  = ( 1. - ksi ) * 0.5;
    n2  = ( 1. + ksi ) * 0.5;

    //answer.resize(3);
    answer.at(1) = n1 * this->giveNode(1)->giveCoordinate(1) + n2 * this->giveNode(2)->giveCoordinate(1);
    answer.at(2) = n1 * this->giveNode(1)->giveCoordinate(2) + n2 * this->giveNode(2)->giveCoordinate(2);
    answer.at(3) = n1 * this->giveNode(1)->giveCoordinate(3) + n2 * this->giveNode(2)->giveCoordinate(3);

    return 1;
}


void
LIBeam3dNL::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->give3dBeamStiffMtrx(rMode, gp, tStep);
}

void
LIBeam3dNL::computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    OOFEM_ERROR("computeConstitutiveMatrix_dPdF_At Not implemented for libeam2dnl");
}


void
LIBeam3dNL::computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveGeneralizedStress_Beam3d(strain, gp, tStep);
}


void
LIBeam3dNL::giveEdgeDofMapping(IntArray &answer, int iEdge) const
{
    /*
     * provides dof mapping of local edge dofs (only nonzero are taken into account)
     * to global element dofs
     */
    if ( iEdge != 1 ) {
        OOFEM_ERROR("wrong edge number");
    }

    answer.resize(12);
    for ( int i = 1; i <= 12; i++ ) {
        answer.at(i) = i;
    }
}


double
LIBeam3dNL::computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    if ( iEdge != 1 ) { // edge between nodes 1 2
        OOFEM_ERROR("wrong egde number");
    }

    double weight  = gp->giveWeight();
    return 0.5 * this->computeLength() * weight;
}


int
LIBeam3dNL::giveLocalCoordinateSystem(FloatMatrix &answer)
//
// returns a unit vectors of local coordinate system at element
// stored rowwise (mainly used by some materials with ortho and anisotrophy)
//
{
    FloatArray lx(3), ly(3), lz(3), help(3);
    double length = this->computeLength();
    Node *nodeA, *nodeB, *refNode;

    answer.resize(3, 3);
    answer.zero();
    nodeA  = this->giveNode(1);
    nodeB  = this->giveNode(2);
    refNode = this->giveDomain()->giveNode(this->referenceNode);

    for ( int i = 1; i <= 3; i++ ) {
        lx.at(i) = ( nodeB->giveCoordinate(i) - nodeA->giveCoordinate(i) ) / length;
        help.at(i) = ( refNode->giveCoordinate(i) - nodeA->giveCoordinate(i) );
    }

    lz.beVectorProductOf(lx, help);
    lz.normalize();
    ly.beVectorProductOf(lz, lx);
    ly.normalize();

    for ( int i = 1; i <= 3; i++ ) {
        answer.at(1, i) = lx.at(i);
        answer.at(2, i) = ly.at(i);
        answer.at(3, i) = lz.at(i);
    }

    return 1;
}


/*
 * int
 * LIBeam3dNL :: computeGtoLRotationMatrix (FloatMatrix& answer)
 * // Returns the rotation matrix of the receiver.
 * // rotation matrix is computed for original configuration only
 * {
 * FloatMatrix lcs;
 * int i,j;
 *
 * answer.resize(12,12);
 * answer.zero();
 *
 * this->giveLocalCoordinateSystem (lcs);
 *
 * for (i=1; i <= 3; i++)
 * for (j=1; j <= 3; j++) {
 * answer.at(i,j) = lcs.at(i,j);
 * answer.at(i+3, j+3) = lcs.at(i,j);
 * answer.at(i+6, j+6) = lcs.at(i,j);
 * answer.at(i+9, j+9) = lcs.at(i,j);
 * }
 *
 * return 1 ;
 * }
 */

int
LIBeam3dNL::computeLoadGToLRotationMtrx(FloatMatrix &answer)
{
    /*
     * Returns transformation matrix from global coordinate system to local
     * element coordinate system for element load vector components.
     * If no transformation is necessary, answer is empty matrix (default);
     *
     * Does not support follower load
     */

    FloatMatrix lcs;

    answer.resize(6, 6);
    answer.zero();

    this->giveLocalCoordinateSystem(lcs);

    for ( int i = 1; i <= 3; i++ ) {
        for ( int j = 1; j <= 3; j++ ) {
            answer.at(i, j) = lcs.at(i, j);
            answer.at(3 + i, 3 + j) = lcs.at(i, j);
        }
    }

    return 1;
}


int
LIBeam3dNL::computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp)
{
    // returns transformation matrix from
    // edge local coordinate system
    // to element local c.s
    // (same as global c.s in this case)
    //
    // i.e. f(element local) = T * f(edge local)
    //
    answer.clear();
    return 0;
}


void
LIBeam3dNL::computeBodyLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode)
{
    FloatArray lc(1);
    NLStructuralElement::computeBodyLoadVectorAt(answer, load, tStep, mode);
    answer.times(this->giveCrossSection()->give(CS_Area, lc, this) );
}



void LIBeam3dNL::updateYourself(TimeStep *tStep)
// Updates the receiver at end of step.
{
    NLStructuralElement::updateYourself(tStep);

    // update triad
    this->updateTempTriad(tStep);
    tc = tempTc;

    // update curvature
    //FloatArray curv;
    //this->computeTempCurv (curv, tStep);
    //kappa = curv;
}

void
LIBeam3dNL::initForNewStep()
// initializes receiver to new time step or can be used
// if current time step must be restarted
{
    NLStructuralElement::initForNewStep();
    tempTc = tc;
}


void
LIBeam3dNL::saveContext(DataStream &stream, ContextMode mode)
{
    NLStructuralElement::saveContext(stream, mode);
    // the triad is the rotational state of the element, accumulated over the steps (postInitialize gives only the
    // initial one)
    contextIOResultType iores;
    if ( ( iores = tc.storeYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }
}


void
LIBeam3dNL::restoreContext(DataStream &stream, ContextMode mode)
{
    NLStructuralElement::restoreContext(stream, mode);
    contextIOResultType iores;
    if ( ( iores = tc.restoreYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }
    tempTc = tc;
    tempTcCounter = 0;
}


void
LIBeam3dNL::computeTempCurv(FloatArray &answer, TimeStep *tStep)
{
    IntegrationRule *iRule = this->giveDefaultIntegrationRulePtr();
    GaussPoint *gp = iRule->getIntegrationPoint(0);

    FloatArray ui(3), ac(3), PrevEpsilon;
    FloatMatrix sc(3, 3), tmid(3, 3);

    // update curvature at midpoint
    // first, compute Tmid
    // ask increments
    this->computeVectorOf(VM_Incremental, tStep, ui);

    ac.at(1) = 0.5 * ( ui.at(10) - ui.at(4) );
    ac.at(2) = 0.5 * ( ui.at(11) - ui.at(5) );
    ac.at(3) = 0.5 * ( ui.at(12) - ui.at(6) );
    this->computeSMtrx(sc, ac);
    sc.times(1. / 2.);
    // compute I+sc
    sc.at(1, 1) += 1.0;
    sc.at(2, 2) += 1.0;
    sc.at(3, 3) += 1.0;
    tmid.beProductOf(sc, this->tc);

    // update curvature at centre
    ac.at(1) = ( ui.at(10) - ui.at(4) );
    ac.at(2) = ( ui.at(11) - ui.at(5) );
    ac.at(3) = ( ui.at(12) - ui.at(6) );

    answer.beTProductOf(tmid, ac);
    answer.times(1 / this->l0);

    // ask for previous kappa
    StructuralMaterialStatus *matStat = static_cast< StructuralMaterialStatus * >( this->giveCrossSection()->giveMaterial(gp)->giveStatus(gp) );
    if ( matStat ) {
        PrevEpsilon = matStat->giveStrainVector();
    }
    if ( PrevEpsilon.giveSize() ) {
        answer.at(1) += PrevEpsilon.at(4);
        answer.at(2) += PrevEpsilon.at(5);
        answer.at(3) += PrevEpsilon.at(6);
    }
}

void
LIBeam3dNL :: NodalAveragingRecoveryMI_computeNodalValue(FloatArray &answer, int node,
                                                              InternalStateType type, TimeStep *tStep, IPValueFrame frame)
{
    GaussPoint* gp = integrationRulesArray[0]->getIntegrationPoint(0);
    this->giveIPValueInFrame(answer, gp, type, tStep, frame);
}

Interface *
LIBeam3dNL :: giveInterface(InterfaceType interface)
{
    if ( interface == NodalAveragingRecoveryModelInterfaceType ) {
        return static_cast< NodalAveragingRecoveryModelInterface * >(this);
    }

    return NULL;
}



#ifdef __OOFEG
void LIBeam3dNL::drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep)
{
    GraphicObj *go;

    if ( !gc.testElementGraphicActivity(this) ) {
        return;
    }

    //  if (!go) { // create new one
    WCRec p[ 2 ];    /* poin */
    EASValsSetLineWidth(OOFEG_RAW_GEOMETRY_WIDTH);
    EASValsSetColor(gc.getElementColor() );
    EASValsSetLayer(OOFEG_RAW_GEOMETRY_LAYER);
    p [ 0 ].x = ( FPNum ) this->giveNode(1)->giveCoordinate(1);
    p [ 0 ].y = ( FPNum ) this->giveNode(1)->giveCoordinate(2);
    p [ 0 ].z = ( FPNum ) this->giveNode(1)->giveCoordinate(3);
    p [ 1 ].x = ( FPNum ) this->giveNode(2)->giveCoordinate(1);
    p [ 1 ].y = ( FPNum ) this->giveNode(2)->giveCoordinate(2);
    p [ 1 ].z = ( FPNum ) this->giveNode(2)->giveCoordinate(3);
    go = CreateLine3D(p);
    EGWithMaskChangeAttributes(WIDTH_MASK | COLOR_MASK | LAYER_MASK, go);
    EGAttachObject(go, ( EObjectP ) this);
    EMAddGraphicsToModel(ESIModel(), go);
}


void LIBeam3dNL::drawDeformedGeometry(oofegGraphicContext &gc, TimeStep *tStep, UnknownType type)
{
    GraphicObj *go;

    if ( !gc.testElementGraphicActivity(this) ) {
        return;
    }

    double defScale = gc.getDefScale();
    //  if (!go) { // create new one
    WCRec p[ 2 ];  /* poin */
    EASValsSetLineWidth(OOFEG_DEFORMED_GEOMETRY_WIDTH);
    EASValsSetColor(gc.getDeformedElementColor() );
    EASValsSetLayer(OOFEG_DEFORMED_GEOMETRY_LAYER);
    p [ 0 ].x = ( FPNum ) this->giveNode(1)->giveUpdatedCoordinate(1, tStep, defScale);
    p [ 0 ].y = ( FPNum ) this->giveNode(1)->giveUpdatedCoordinate(2, tStep, defScale);
    p [ 0 ].z = ( FPNum ) this->giveNode(1)->giveUpdatedCoordinate(3, tStep, defScale);

    p [ 1 ].x = ( FPNum ) this->giveNode(2)->giveUpdatedCoordinate(1, tStep, defScale);
    p [ 1 ].y = ( FPNum ) this->giveNode(2)->giveUpdatedCoordinate(2, tStep, defScale);
    p [ 1 ].z = ( FPNum ) this->giveNode(2)->giveUpdatedCoordinate(3, tStep, defScale);
    go = CreateLine3D(p);
    EGWithMaskChangeAttributes(WIDTH_MASK | COLOR_MASK | LAYER_MASK, go);
    EMAddGraphicsToModel(ESIModel(), go);
}
#endif
} // end namespace oofem
