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

#include "sm/Elements/Beams/libeam2dnl.h"
#include "sm/Materials/structuralms.h"
#include "node.h"
#include "material.h"
#include "crosssection.h"
#include "gausspoint.h"
#include "gaussintegrationrule.h"
#include "floatmatrix.h"
#include "intarray.h"
#include "floatarray.h"
#include "mathfem.h"
#include "classfactory.h"
#include "floatarrayf.h"

#ifdef __OOFEG
 #include "oofeggraphiccontext.h"
#endif

namespace oofem {
REGISTER_Element(LIBeam2dNL);

LIBeam2dNL::LIBeam2dNL(int n, Domain *aDomain) : NLStructuralElement(n, aDomain), LayeredCrossSectionInterface()
{
    numberOfDofMans     = 2;
    length              = 0.;
    pitch               = 10.;   // a dummy value
}

Interface *
LIBeam2dNL::giveInterface(InterfaceType interface)
{
    if ( interface == LayeredCrossSectionInterfaceType ) {
        return static_cast< LayeredCrossSectionInterface * >( this );
    }

    return NULL;
}


void
LIBeam2dNL::computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer, int li, int ui)
// Returns the strain matrix of the receiver.
{
    double l, ksi, n1, n2, n1x, n2x, n3x;

    l    = this->computeLength();
    ksi  = gp->giveNaturalCoordinate(1);

    n1    = 0.5 * ( 1.0 - ksi );
    n2    = 0.5 * ( 1.0 + ksi );
    n1x   = -1.0 / l;
    n2x   =  1.0 / l;
    n3x   = -4.0 * ksi / l;

    answer.resize(3, 6);
    answer.zero();

    // eps_x
    answer.at(1, 1) =  n1x;
    answer.at(1, 4) =  n2x;
    // kappa
    answer.at(2, 3) =  n1x;
    answer.at(2, 6) =  n2x;
    // gamma_xz
    answer.at(3, 2) =  n1x;
    answer.at(3, 3) =  n1 - n3x * l / 8.0;
    answer.at(3, 5) =  n2x;
    answer.at(3, 6) =  n2 + n3x * l / 8.0;
}


void
LIBeam2dNL::computeNLBMatrixAt(FloatMatrix &answer, GaussPoint *gp, int i)
{
    //
    // Returns nonlinear part of geometrical equations of the receiver at gp.
    //
    // Returns A matrix (see Bittnar & Sejnoha Num. Met. Mech. part II, chap 9)
    double l, l8, ll88, ksi, n1x, n2x, n3x;

    l    = this->computeLength();
    ksi  = gp->giveNaturalCoordinate(1);

    //n1    = 0.5*(1.0 - ksi);
    //n2    = 0.5*(1.0 + ksi);
    n1x   = -1.0 / l;
    n2x   =  1.0 / l;
    n3x   = -4.0 * ksi / l;
    l8    = l / 8.;
    ll88  = l8 * l8;

    answer.resize(6, 6);
    answer.zero();
    /*
     * if (i==1){
     * answer.at(1,1)= n1x*n1x;
     * answer.at(1,4)= n1x*n2x;
     * answer.at(2,2)= n1x*n1x;
     * answer.at(2,3)=-n1x*n3x*l8;
     * answer.at(2,5)= n1x*n2x;
     * answer.at(2,6)= n1x*n3x*l8;
     * answer.at(3,2)=-n3x*l8*n1x;
     * answer.at(3,3)= n3x*n3x*ll88;
     * answer.at(3,5)=-n3x*l8*n2x;
     * answer.at(3,6)=-n3x*n3x*ll88;
     *
     * answer.at(4,1)= n2x*n1x;
     * answer.at(4,4)= n2x*n2x;
     * answer.at(5,2)= n2x*n1x;
     * answer.at(5,3)=-n2x*n3x*l8;
     * answer.at(5,5)= n2x*n2x;
     * answer.at(5,6)= n2x*n3x*l8;
     * answer.at(6,2)= n3x*l8*n1x;
     * answer.at(6,3)=-n3x*n3x*ll88;
     * answer.at(6,5)= n3x*l8*n2x;
     * answer.at(6,2)= n3x*n3x*ll88;
     *
     * }
     *
     * if (i==2){
     * answer.at(1,2)=n1x*n1x;
     * answer.at(1,5)=n1x*n2x;
     * answer.at(2,1)=n1x*n1x;
     * answer.at(2,4)=n1x*n2x;
     * answer.at(4,2)=n2x*n1x;
     * answer.at(4,5)=n2x*n2x;
     * answer.at(5,1)=n2x*n1x;
     * answer.at(5,4)=n2x*n2x;
     *
     * }
     *
     * if (i==3){
     * answer.at(1,3)=n1x*n1;
     * answer.at(1,6)=n1x*n2;
     * answer.at(3,1)=n1*n1x;
     * answer.at(3,4)=n1*n2x;
     * answer.at(4,3)=n2x*n1;
     * answer.at(4,6)=n2x*n2;
     * answer.at(6,1)=n2*n1x;
     * answer.at(6,4)=n2*n2x;
     * }
     */

    /* Working
     *
     * // large deflection
     * // based on von Karman equation
     *
     * if (i==1) {
     * answer.at(2,2)= n1x*n1x;
     * answer.at(2,3)=-n1x*n3x*l8;
     * answer.at(2,5)= n1x*n2x;
     * answer.at(2,6)= n1x*n3x*l8;
     * answer.at(3,2)=-n3x*l8*n1x;
     * answer.at(3,3)= n3x*n3x*ll88;
     * answer.at(3,5)=-n3x*l8*n2x;
     * answer.at(3,6)=-n3x*n3x*ll88;
     *
     * answer.at(5,2)= n2x*n1x;
     * answer.at(5,3)=-n2x*n3x*l8;
     * answer.at(5,5)= n2x*n2x;
     * answer.at(5,6)= n2x*n3x*l8;
     * answer.at(6,2)= n3x*l8*n1x;
     * answer.at(6,3)=-n3x*n3x*ll88;
     * answer.at(6,5)= n3x*l8*n2x;
     * answer.at(6,2)= n3x*n3x*ll88;
     *
     * }
     */

    if ( i == 1 ) {
        //  answer.at(1,1)= n1x*n1x;
        //  answer.at(1,4)= n1x*n2x;
        answer.at(2, 2) = n1x * n1x;
        answer.at(2, 3) = -n1x * n3x * l8;
        answer.at(2, 5) = n1x * n2x;
        answer.at(2, 6) = n1x * n3x * l8;
        answer.at(3, 2) = -n3x * l8 * n1x;
        answer.at(3, 3) = n3x * n3x * ll88;
        answer.at(3, 5) = -n3x * l8 * n2x;
        answer.at(3, 6) = -n3x * n3x * ll88;

        //  answer.at(4,1)= n2x*n1x;
        //  answer.at(4,4)= n2x*n2x;
        answer.at(5, 2) = n2x * n1x;
        answer.at(5, 3) = -n2x * n3x * l8;
        answer.at(5, 5) = n2x * n2x;
        answer.at(5, 6) = n2x * n3x * l8;
        answer.at(6, 2) = n3x * l8 * n1x;
        answer.at(6, 3) = -n3x * n3x * ll88;
        answer.at(6, 5) = n3x * l8 * n2x;
        answer.at(6, 2) = n3x * n3x * ll88;
    }

    /*
     * if (i==2){
     * answer.at(1,2)=n1x*n1x;
     * answer.at(1,5)=n1x*n2x;
     * answer.at(2,1)=n1x*n1x;
     * answer.at(2,4)=n1x*n2x;
     * answer.at(4,2)=n2x*n1x;
     * answer.at(4,5)=n2x*n2x;
     * answer.at(5,1)=n2x*n1x;
     * answer.at(5,4)=n2x*n2x;
     *
     * }
     *
     * if (i==3){
     * answer.at(1,3)=n1x*n1;
     * answer.at(1,6)=n1x*n2;
     * answer.at(3,1)=n1*n1x;
     * answer.at(3,4)=n1*n2x;
     * answer.at(4,3)=n2x*n1;
     * answer.at(4,6)=n2x*n2;
     * answer.at(6,1)=n2*n1x;
     * answer.at(6,4)=n2*n2x;
     * }
     */
}


void
LIBeam2dNL::computeInitialStressMatrix(FloatMatrix &answer, TimeStep *tStep)
{
    double dV;
    FloatArray stress;
    FloatMatrix A;

    answer.resize(6, 6);
    answer.zero();

    // assemble initial stress matrix
    for ( GaussPoint *gp: * this->giveDefaultIntegrationRulePtr() ) {
        dV = this->computeVolumeAround(gp);
        stress = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() )->giveStressVector();
        if ( stress.giveSize() ) {
            for ( int j = 1; j <= stress.giveSize(); j++ ) {
                // loop over each component of strain vector
                this->computeNLBMatrixAt(A, gp, j);
                if ( A.isNotEmpty() ) {
                    A.times(stress.at(j) * dV);
                    answer.add(A);
                }
            }
        }
    }
}


LIBeam2dNL::CorotationalState
LIBeam2dNL::computeCorotationalState(TimeStep *tStep)
{
    // the displacements of the element in global axes (computeVectorOf gives them in the element axes)
    FloatArray u, uLocal, u0(6);
    FloatMatrix R;
    this->computeVectorOf(VM_Total, tStep, uLocal);
    this->computeGtoLRotationMatrix(R);
    u.beTProductOf(R, uLocal);
    // the reference configuration: the initial one, or the one where the element became active (initial
    // displacements), possibly rotated by much (a rigid motion of the nodes before is then no deformation)
    if ( initialDisplacements ) {
        u0.beTProductOf(R, * initialDisplacements);
    }

    CorotationalState st;
    const auto &X1 = this->giveNode(1)->giveCoordinates();
    const auto &X2 = this->giveNode(2)->giveCoordinates();
    // the reference and the current chords, in the x-z plane (the DOFs u, w, r_v of a node: 1, 2, 3)
    const double dx0 = X2.at(1) - X1.at(1) + u0.at(4) - u0.at(1);
    const double dz0 = X2.at(3) - X1.at(3) + u0.at(5) - u0.at(2);
    const double dx = X2.at(1) - X1.at(1) + u.at(4) - u.at(1);
    const double dz = X2.at(3) - X1.at(3) + u.at(5) - u.at(2);
    const double l0 = std::sqrt(dx0 * dx0 + dz0 * dz0);
    st.ln = std::sqrt(dx * dx + dz * dz);
    if ( st.ln <= 1.e-12 * this->computeLength() ) {
        OOFEM_ERROR("element %d: the chord of the element collapsed", this->giveNumber() );
    }
    const double c = dx / st.ln, s = dz / st.ln;
    st.r = { -c, -s, 0., c, s, 0. };
    st.z = { s, -c, 0., -s, c, 0. };
    // the rotation of the chord from its reference direction, beta - beta0 (beta from x towards z); a rotation r_v of
    // a node about y turns z towards x, so a rigid rotation r_v = psi turns the chord by beta - beta0 = -psi, and the
    // rotations of the nodes relative to the chord are r_v - r_v0 + (beta - beta0)
    const double c0 = dx0 / l0, s0 = dz0 / l0;
    const double sinD = s * c0 - c * s0, cosD = c * c0 + s * s0;
    // relative to the chord, the rotations are small: computed from their sine and cosine, so that the total rotations
    // of the nodes (any number of turns) and the chord angle (wrapped to (-pi, pi]) combine for any rotation (an
    // element bent by more than pi relative to its chord is beyond this, and beyond small strains)
    auto relative = [ sinD, cosD ](double rot) {
        return std::atan2(std::sin(rot) * cosD + std::cos(rot) * sinD, std::cos(rot) * cosD - std::sin(rot) * sinD);
    };
    st.pl = { 0., 0., relative( u.at(3) - u0.at(3) ), st.ln - l0, 0., relative( u.at(6) - u0.at(6) ) };
    return st;
}


void
LIBeam2dNL::computeCorotationalB(FloatMatrix &answer, const CorotationalState &st)
{
    // d(u_l, r_l1, r_l2) = Bc dp: du_l = r . dp, dr_li = dr_vi + d(beta) with d(beta) = z . dp / l
    answer.resize(3, 6);
    for ( int j = 1; j <= 6; j++ ) {
        answer.at(1, j) = st.r [ j - 1 ];
        answer.at(2, j) = st.z [ j - 1 ] / st.ln;
        answer.at(3, j) = st.z [ j - 1 ] / st.ln;
    }
    answer.at(2, 3) += 1.;
    answer.at(3, 6) += 1.;
}


void
LIBeam2dNL::computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep)
{
    if ( nlGeometry == 0 ) {
        NLStructuralElement::computeStrainVector(answer, gp, tStep);
        return;
    }
    // the strains of the linear element in the corotated axes (length L0), of the local displacements
    // (0, 0, r_l1, u_l, 0, r_l2)
    FloatMatrix B;
    this->computeBmatrixAt(gp, B);
    auto st = this->computeCorotationalState(tStep);
    answer.beProductOf(B, FloatArray(st.pl) );
}


void
LIBeam2dNL::giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord)
{
    if ( nlGeometry == 0 ) {
        NLStructuralElement::giveInternalForcesVector(answer, tStep, useUpdatedGpRecord);
        return;
    }
    // the forces of the linear element in the corotated axes, conjugate to (u_l, r_l1, r_l2), then f = Bc^T f_l in
    // global axes (Crisfield, Non-linear finite element analysis of solids and structures 1, chapter 7)
    auto st = this->computeCorotationalState(tStep);
    FloatArray fl(6), strain, stress;
    FloatMatrix B;
    for ( GaussPoint *gp : * this->giveDefaultIntegrationRulePtr() ) {
        this->computeBmatrixAt(gp, B);
        if ( useUpdatedGpRecord ) {
            stress = static_cast< StructuralMaterialStatus * >( this->giveCrossSection()->giveMaterial(gp)->giveStatus(gp) )->giveStressVector();
        } else {
            strain.beProductOf(B, FloatArray(st.pl) );
            this->computeStressVector(stress, strain, gp, tStep);
        }
        if ( stress.giveSize() ) {
            fl.plusProduct(B, stress, this->computeVolumeAround(gp) );
        }
    }
    FloatArray fc = Vec3(fl.at(4), fl.at(3), fl.at(6) ), fg;
    FloatMatrix Bc, R;
    this->computeCorotationalB(Bc, st);
    fg.beTProductOf(Bc, fc);
    // to the element axes of the DOFs (the framework rotates the vector back)
    this->computeGtoLRotationMatrix(R);
    answer.beProductOf(R, fg);
}


void
LIBeam2dNL::computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep)
{
    if ( nlGeometry == 0 ) {
        NLStructuralElement::computeStiffnessMatrix(answer, rMode, tStep);
        return;
    }
    // K = Bc^T Kl Bc + N / l z z^T - (M1 + M2) / l^2 (r z^T + z r^T), the derivative of f = Bc^T (N, M1, M2) (the
    // last two terms from the derivatives of r and z / l with the chord); Kl the tangent of the linear element in the
    // corotated axes, for (u_l, r_l1, r_l2)
    auto st = this->computeCorotationalState(tStep);
    FloatMatrix B, D, DB, Kl(6, 6);
    FloatArray fl(6);
    for ( GaussPoint *gp : * this->giveDefaultIntegrationRulePtr() ) {
        this->computeBmatrixAt(gp, B);
        this->computeConstitutiveMatrixAt(D, rMode, gp, tStep);
        DB.beProductOf(D, B);
        const double dV = this->computeVolumeAround(gp);
        Kl.plusProductUnsym(B, DB, dV);
        // the forces of the current state (of the last internal forces)
        const auto &stress = static_cast< StructuralMaterialStatus * >( this->giveCrossSection()->giveMaterial(gp)->giveStatus(gp) )->giveTempStressVector();
        if ( stress.giveSize() ) {
            fl.plusProduct(B, stress, dV);
        }
    }
    const IntArray idx = { 4, 3, 6 }; // u_l, r_l1, r_l2 among the local DOFs
    FloatMatrix Kc(3, 3), Bc, KcBc, Kg;
    for ( int i = 1; i <= 3; i++ ) {
        for ( int j = 1; j <= 3; j++ ) {
            Kc.at(i, j) = Kl.at(idx.at(i), idx.at(j) );
        }
    }
    this->computeCorotationalB(Bc, st);
    KcBc.beProductOf(Kc, Bc);
    Kg.beTProductOf(Bc, KcBc);
    const double N = fl.at(4), M = fl.at(3) + fl.at(6);
    for ( int i = 1; i <= 6; i++ ) {
        for ( int j = 1; j <= 6; j++ ) {
            const double ri = st.r [ i - 1 ], rj = st.r [ j - 1 ], zi = st.z [ i - 1 ], zj = st.z [ j - 1 ];
            Kg.at(i, j) += N / st.ln * zi * zj - M / ( st.ln * st.ln ) * ( ri * zj + zi * rj );
        }
    }
    // to the element axes of the DOFs
    FloatMatrix R, RK;
    this->computeGtoLRotationMatrix(R);
    RK.beProductOf(R, Kg);
    answer.beProductTOf(RK, R);
}


void
LIBeam2dNL::updateInternalState(TimeStep *tStep)
{
    if ( nlGeometry == 0 ) {
        NLStructuralElement::updateInternalState(tStep);
        return;
    }
    // the statuses of the integration points: the stresses of the corotational strains
    FloatArray strain, stress;
    for ( GaussPoint *gp : * this->giveDefaultIntegrationRulePtr() ) {
        this->computeStrainVector(strain, gp, tStep);
        this->computeStressVector(stress, strain, gp, tStep);
    }
}


void LIBeam2dNL::computeGaussPoints()
// Sets up the array of Gauss Points of the receiver.
{
    if ( integrationRulesArray.size() == 0 ) {
        integrationRulesArray.resize(1);
        integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this, 1, 2);
        this->giveCrossSection()->setupIntegrationPoints(* integrationRulesArray [ 0 ], 1, this);
    }
}


void
LIBeam2dNL::computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep)
// Returns the lumped mass matrix of the receiver. This expression is
// valid in both local and global axes.
{
    GaussPoint *gp = integrationRulesArray [ 0 ]->getIntegrationPoint(0);
    double density = this->giveStructuralCrossSection()->give('d', gp);
    double halfMass   = density * this->giveCrossSection()->give(CS_Area, gp) * this->computeLength() / 2.;
    answer.resize(6, 6);
    answer.zero();
    answer.at(1, 1) = halfMass;
    answer.at(2, 2) = halfMass;
    answer.at(4, 4) = halfMass;
    answer.at(5, 5) = halfMass;
}


void
LIBeam2dNL::computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer)
// Returns the displacement interpolation matrix {N} of the receiver, eva-
// luated at gp.
{
    double ksi, n1, n2, n3;
    double l = this->computeLength();

    ksi = iLocCoord.at(1);
    n1  = ( 1. - ksi ) * 0.5;
    n2  = ( 1. + ksi ) * 0.5;
    n3  = ( 1. - ksi * ksi );

    answer.resize(3, 6);
    answer.zero();

    // us
    answer.at(1, 1) = n1;
    answer.at(1, 4) = n2;
    // w
    answer.at(2, 2) = n1;
    answer.at(2, 3) = -n3 * l / 8.;
    answer.at(2, 5) = n2;
    answer.at(2, 6) = n3 * l / 8.;
    // fi_y
    answer.at(3, 3) = n1;
    answer.at(3, 6) = n2;
}


bool
LIBeam2dNL::computeGtoLRotationMatrix(FloatMatrix &answer)
{
    double sine, cosine;

    sine = sin(this->givePitch() );
    cosine = cos(pitch);

    answer.resize(6, 6);
    answer.zero();

    answer.at(1, 1) =  cosine;
    answer.at(1, 2) =  sine;
    answer.at(2, 1) = -sine;
    answer.at(2, 2) =  cosine;
    answer.at(3, 3) =  1.;
    answer.at(4, 4) =  cosine;
    answer.at(4, 5) =  sine;
    answer.at(5, 4) = -sine;
    answer.at(5, 5) =  cosine;
    answer.at(6, 6) =  1.;

    return true;
}


double LIBeam2dNL::computeVolumeAround(GaussPoint *gp)
// Returns the length of the receiver. This method is valid only if 1
// Gauss point is used.
{
    double weight  = gp->giveWeight();
    return weight * 0.5 * this->computeLength();
}


int
LIBeam2dNL::giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep)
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
LIBeam2dNL::computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->giveGeneralizedStress_Beam2d(strain, gp, tStep);
}


void
LIBeam2dNL::computeConstitutiveMatrixAt(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    answer = this->giveStructuralCrossSection()->give2dBeamStiffMtrx(rMode, gp, tStep);
}

void
LIBeam2dNL::computeConstitutiveMatrix_dPdF_At(FloatMatrix &answer, MatResponseMode rMode, GaussPoint *gp, TimeStep *tStep)
{
    OOFEM_ERROR("computeConstitutiveMatrix_dPdF_At Not implemented for libeam2dnl");
}


void
LIBeam2dNL::computeStrainVectorInLayer(FloatArray &answer, const FloatArray &masterGpStrain, GaussPoint *masterGp, GaussPoint *slaveGp, TimeStep *tStep)
//
// returns full 3d strain vector of given layer (whose z-coordinate from center-line is
// stored in slaveGp) for given tStep
//
{
    double layerZeta, layerZCoord, top, bottom;

    top    = this->giveCrossSection()->give(CS_TopZCoord, masterGp);
    bottom = this->giveCrossSection()->give(CS_BottomZCoord, masterGp);
    layerZeta = slaveGp->giveNaturalCoordinate(3);
    layerZCoord = 0.5 * ( ( 1. - layerZeta ) * bottom + ( 1. + layerZeta ) * top );

    answer.resize(2); // {Exx,GMzx}

    answer.at(1) = masterGpStrain.at(1) + masterGpStrain.at(2) * layerZCoord;
    answer.at(2) = masterGpStrain.at(3);
}


void
LIBeam2dNL::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = { D_u, D_w, R_v };
}


int
LIBeam2dNL::computeGlobalCoordinates(Coordinates &answer, const FloatArray &lcoords)
{
    double ksi, n1, n2;

    ksi = lcoords.at(1);
    n1  = ( 1. - ksi ) * 0.5;
    n2  = ( 1. + ksi ) * 0.5;

    //answer.resize(3);
    answer.at(1) = n1 * this->giveNode(1)->giveCoordinate(1) + n2 * this->giveNode(2)->giveCoordinate(1);
    answer.at(3) = n1 * this->giveNode(1)->giveCoordinate(3) + n2 * this->giveNode(2)->giveCoordinate(3);
    answer.at(2) = 0.;

    return 1;
}


double LIBeam2dNL::computeLength()
// Returns the length of the receiver.
{
    double dx, dy;
    Node *nodeA, *nodeB;

    if ( length == 0. ) {
        nodeA   = this->giveNode(1);
        nodeB   = this->giveNode(2);
        dx      = nodeB->giveCoordinate(1) - nodeA->giveCoordinate(1);
        dy      = nodeB->giveCoordinate(3) - nodeA->giveCoordinate(3);
        length  = sqrt(dx * dx + dy * dy);
    }

    return length;
}


double LIBeam2dNL::givePitch()
// Returns the pitch of the receiver.
{
    double xA, xB, yA, yB;
    Node *nodeA, *nodeB;

    if ( pitch == 10. ) {             // 10. : dummy initialization value
        nodeA  = this->giveNode(1);
        nodeB  = this->giveNode(2);
        xA     = nodeA->giveCoordinate(1);
        xB     = nodeB->giveCoordinate(1);
        yA     = nodeA->giveCoordinate(3);
        yB     = nodeB->giveCoordinate(3);
        pitch  = atan2(yB - yA, xB - xA);
    }

    return pitch;
}


void
LIBeam2dNL::initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    NLStructuralElement::initializeFrom(ir, priority);
}


void
LIBeam2dNL::giveEdgeDofMapping(IntArray &answer, int iEdge) const
{
    /*
     * provides dof mapping of local edge dofs (only nonzero are taken into account)
     * to global element dofs
     */

    if ( iEdge != 1 ) {
        OOFEM_ERROR("wrong edge number");
    }


    answer.resize(6);
    answer.at(1) = 1;
    answer.at(2) = 2;
    answer.at(3) = 3;
    answer.at(4) = 4;
    answer.at(5) = 5;
    answer.at(6) = 6;
}

double
LIBeam2dNL::computeEdgeVolumeAround(GaussPoint *gp, int iEdge)
{
    if ( iEdge != 1 ) { // edge between nodes 1 2
        OOFEM_ERROR("wrong egde number");
    }

    double weight  = gp->giveWeight();
    return 0.5 * this->computeLength() * weight;
}


int
LIBeam2dNL::computeLoadGToLRotationMtrx(FloatMatrix &answer)
{
    /*
     * Returns transformation matrix from global coordinate system to local
     * element coordinate system for element load vector components.
     * If no transformation is necessary, answer is empty matrix (default);
     */

    // f(elemLocal) = T * f (global)
    double sine, cosine;

    answer.resize(3, 3);
    answer.zero();

    sine           = sin(this->givePitch() );
    cosine         = cos(pitch);

    answer.at(1, 1) = cosine;
    answer.at(1, 2) = -sine;
    answer.at(2, 1) = sine;
    answer.at(2, 2) = cosine;
    answer.at(3, 3) = 1.0;

    return 1;
}

int
LIBeam2dNL::computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp)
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
LIBeam2dNL::computeBodyLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode)
{
    FloatArray lc(1);
    StructuralElement::computeBodyLoadVectorAt(answer, load, tStep, mode);
    answer.times(this->giveCrossSection()->give(CS_Area, lc, this) );
}


#ifdef __OOFEG
void LIBeam2dNL::drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep)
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
    p [ 0 ].y = 0.;
    p [ 0 ].z = ( FPNum ) this->giveNode(1)->giveCoordinate(3);
    p [ 1 ].x = ( FPNum ) this->giveNode(2)->giveCoordinate(1);
    p [ 1 ].y = 0.;
    p [ 1 ].z = ( FPNum ) this->giveNode(2)->giveCoordinate(3);
    go = CreateLine3D(p);
    EGWithMaskChangeAttributes(WIDTH_MASK | COLOR_MASK | LAYER_MASK, go);
    EGAttachObject(go, ( EObjectP ) this);
    EMAddGraphicsToModel(ESIModel(), go);
}


void LIBeam2dNL::drawDeformedGeometry(oofegGraphicContext &gc, TimeStep *tStep, UnknownType type)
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
    p [ 0 ].y = 0.;
    p [ 0 ].z = ( FPNum ) this->giveNode(1)->giveUpdatedCoordinate(3, tStep, defScale);

    p [ 1 ].x = ( FPNum ) this->giveNode(2)->giveUpdatedCoordinate(1, tStep, defScale);
    p [ 1 ].y = 0.;
    p [ 1 ].z = ( FPNum ) this->giveNode(2)->giveUpdatedCoordinate(3, tStep, defScale);
    go = CreateLine3D(p);
    EGWithMaskChangeAttributes(WIDTH_MASK | COLOR_MASK | LAYER_MASK, go);
    EMAddGraphicsToModel(ESIModel(), go);
}
#endif
} // end namespace oofem
