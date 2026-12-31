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


/*
 * Unit tests of LIBeam3dNL and LIBeam3dNL2 (the 3D beams of Simo and Vu-Quoc, in the form of Crisfield): the tangent
 * stiffness is the derivative of the internal forces (central differences) in the first step, for increments of the
 * nodal rotations from zero to about 1.2 rad. The former tangent had the geometric terms of the rotation of the triad
 * twice (and LIBeam3dNL2 a wrong update of the curvature), so that Newton-Raphson converged only linearly.
 */
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "timestep.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "chartype.h"
#include "valuemodetype.h"
#include "util.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "sm/Materials/structuralms.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"

#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <system_error>

using namespace oofem;

namespace {
/// A model; its input and output files are removed with it (after the problem, which keeps them open).
struct Model {
    std::unique_ptr< EngngModel >problem;
    std::filesystem::path in, out;
    ~Model()
    {
        problem.reset();
        std::error_code ec;
        std::filesystem::remove(in, ec);
        std::filesystem::remove(out, ec);
    }
};

using Dofs = std::array< double, 12 >; // u, v, w, r_u, r_v, r_w of node 1, then of node 2 (global)

/**
 * The internal forces f and the tangent K of one beam (element keyword) from (0, 0, 0) to (1.2, 0.3, 0.5) with the
 * given nodal displacements prescribed in the first step (the increments of the step are the displacements; f
 * before K).
 */
void forcesAndTangent(const std::string &element, const Dofs &d, FloatArray &f, FloatMatrix &K, FloatArray *strain = nullptr)
{
    std::ostringstream s;
    s.precision(17);
    s << "libeam3dnl\nLinearStatic nsteps 1\ndomain 3d\nOutputManager\n"
      << "ndofman 3 nelem 1 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 1 nset 3\n"
      << "node 1 coords 3 0. 0. 0.\nnode 2 coords 3 1.2 0.3 0.5\nnode 3 coords 3 0. 1. 0.\n"
      << element << " 1 nodes 2 1 2 refnode 3\n"
      << "SimpleCS 1 area 0.01 Iy 8.e-6 Iz 5.e-6 Ik 1.e-5 beamShearCoeff 0.833333 material 1 set 1\n"
      << "IsoLE 1 d 0. E 210e9 n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6";
    for ( int i = 0; i < 6; i++ ) {
        s << " " << d [ i ];
    }
    s << " set 2\nBoundaryCondition 2 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6";
    for ( int i = 6; i < 12; i++ ) {
        s << " " << d [ i ];
    }
    // a function from 0 at t = 0 to 1 at t = 1: the increments of the step are the prescribed values
    s << " set 3\nPiecewiseLinFunction 1 t 2 0. 1. f(t) 2 0. 1.\nSet 1 elements 1 1\nSet 2 nodes 1 1\nSet 3 nodes 1 2\n";
    Model m;
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_libeam3dnl_" + std::to_string(processTag) + "_" + std::to_string(++count);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << s.str();
    }
    OOFEMTXTDataReader dr(m.in.string() );
    m.problem = InstanciateProblem(dr, _processor, 0);
    m.problem->checkProblemConsistency();
    m.problem->init();
    TimeStep *tStep = m.problem->giveNextStep();
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    e->giveCharacteristicVector(f, InternalForcesVector, VM_Total, tStep);
    e->giveCharacteristicMatrix(K, TangentStiffnessMatrix, tStep);
    if ( strain ) {
        GaussPoint *gp = e->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0);
        *strain = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() )->giveTempStrainVector();
    }
}

/// The rotation matrix exp(S(t)) (Rodrigues).
FloatMatrixF< 3, 3 >rotation(const FloatArrayF< 3 > &t)
{
    const double a = norm(t);
    FloatMatrixF< 3, 3 >S;
    S(0, 1) = -t [ 2 ];
    S(0, 2) = t [ 1 ];
    S(1, 0) = t [ 2 ];
    S(1, 2) = -t [ 0 ];
    S(2, 0) = -t [ 1 ];
    S(2, 1) = t [ 0 ];
    if ( a < 1.e-14 ) {
        return eye< 3 >();
    }
    return eye< 3 >() + ( std::sin(a) / a ) * S + ( ( 1. - std::cos(a) ) / ( a * a ) ) * dot(S, S);
}

/// The largest difference of K from the central differences of f, relative to the largest entry of K.
double tangentError(const std::string &element, double scale)
{
    // stretching, shear and the rotations of the nodes (times scale)
    const Dofs d = { 0.001, -0.002, 0.0005, 0.3 * scale, -0.2 * scale, 0.25 * scale,
                     -0.01, 0.004, 0.008, 0.5 * scale, 0.1 * scale, -0.35 * scale };
    FloatArray f0;
    FloatMatrix K;
    forcesAndTangent(element, d, f0, K);
    double kmax = 0., err = 0.;
    for ( int i = 1; i <= 12; i++ ) {
        for ( int j = 1; j <= 12; j++ ) {
            kmax = std::max( kmax, std::fabs( K.at(i, j) ) );
        }
    }
    REQUIRE(f0.computeNorm() > 1.e-3 * kmax); // a deformed state
    const double h = 1.e-7;
    for ( int j = 0; j < 12; j++ ) {
        Dofs dp = d, dm = d;
        dp [ j ] += h;
        dm [ j ] -= h;
        FloatArray fp, fm;
        FloatMatrix Kp, Km;
        forcesAndTangent(element, dp, fp, Kp);
        forcesAndTangent(element, dm, fm, Km);
        for ( int i = 0; i < 12; i++ ) {
            err = std::max( err, std::fabs( K(i, j) - ( fp [ i ] - fm [ i ] ) / ( 2. * h ) ) );
        }
    }
    return err / kmax;
}
}

TEST_CASE("LIBeam3dNL: the tangent is the derivative of the internal forces", "[libeam3dnl]")
{
    for ( double scale : { 0., 0.1, 1., 2. } ) {
        INFO("rotations times " << scale);
        CHECK(tangentError("libeam3dnl", scale) < 1.e-7);
    }
}

TEST_CASE("LIBeam3dNL2: the tangent is the derivative of the internal forces", "[libeam3dnl]")
{
    for ( double scale : { 0., 0.1, 1., 2. } ) {
        INFO("rotations times " << scale);
        CHECK(tangentError("libeam3dnl2", scale) < 1.e-7);
    }
}

TEST_CASE("LIBeam3dNL2: the curvature is that of the rotations exp(S(theta(s)))", "[libeam3dnl]")
{
    // in the first step, nodal rotations theta1, theta2 in different directions: the rotation field
    // R(s) = exp(S(theta(s))) T0, theta linear along the element, has at the centre the curvature (in the local axes)
    // kappa = (R^T R')^vec; computed here by central differences of R(s), compared with the element
    const FloatArrayF< 3 >t1 = { 0.4, -0.3, 0.2 }, t2 = { -0.1, 0.5, 0.6 };
    const Dofs d = { 0., 0., 0., t1 [ 0 ], t1 [ 1 ], t1 [ 2 ], 0., 0., 0., t2 [ 0 ], t2 [ 1 ], t2 [ 2 ] };
    FloatArray f, strain;
    FloatMatrix K;
    forcesAndTangent("libeam3dnl2", d, f, K, & strain);
    REQUIRE(strain.giveSize() == 6);

    // the initial triad T0 of the element (columns: x along the element, z = x times (refnode - node 1), y = z x x)
    const FloatArrayF< 3 >X2 = { 1.2, 0.3, 0.5 }, ref = { 0., 1., 0. };
    const double l0 = norm(X2);
    auto ex = X2 / l0;
    auto ez = cross(ex, ref);
    ez = ez / norm(ez);
    auto ey = cross(ez, ex);
    FloatMatrixF< 3, 3 >T0;
    for ( int i = 0; i < 3; i++ ) {
        T0(i, 0) = ex [ i ];
        T0(i, 1) = ey [ i ];
        T0(i, 2) = ez [ i ];
    }
    auto R = [ & ](double s) { return dot(rotation( t1 + ( s / l0 ) * ( t2 - t1 ) ), T0); };
    const double h = 1.e-5, sc = 0.5 * l0;
    auto dR = ( 1. / ( 2. * h ) ) * ( R(sc + h) - R(sc - h) );
    auto W = Tdot(R(sc), dR); // skew: W = S(kappa)
    FloatArrayF< 3 >kappa = { W(2, 1), W(0, 2), W(1, 0) };
    for ( int i = 0; i < 3; i++ ) {
        INFO("component " << i + 1);
        CHECK(std::fabs(strain [ 3 + i ] - kappa [ i ]) < 1.e-8);
    }
}

namespace {
/**
 * The lumped mass matrix of one beam (element keyword) from (0, 0, 0) to (1.2, 0.3, 0.5), density 7800, and its local
 * coordinate system (rows the local axes), in the initial state.
 */
void lumpedMass(const std::string &element, FloatMatrix &M, FloatMatrix &lcs)
{
    std::ostringstream s;
    s << "libeam3dnl mass\nLinearStatic nsteps 1\ndomain 3d\nOutputManager\n"
      << "ndofman 3 nelem 1 ncrosssect 1 nmat 1 nbc 0 nic 0 nltf 1 nset 1\n"
      << "node 1 coords 3 0. 0. 0.\nnode 2 coords 3 1.2 0.3 0.5\nnode 3 coords 3 0. 1. 0.\n"
      << element << " 1 nodes 2 1 2 refnode 3\n"
      << "SimpleCS 1 area 0.01 Iy 8.e-6 Iz 5.e-6 Ik 1.e-5 beamShearCoeff 0.833333 material 1 set 1\n"
      << "IsoLE 1 d 7800. E 210e9 n 0.3 tAlpha 0.\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\n";
    Model m;
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_libeam3dnl_mass_" + std::to_string(processTag) + "_" + std::to_string(++count);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << s.str();
    }
    OOFEMTXTDataReader dr(m.in.string() );
    m.problem = InstanciateProblem(dr, _processor, 0);
    m.problem->checkProblemConsistency();
    m.problem->init();
    TimeStep *tStep = m.problem->giveNextStep();
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    e->giveCharacteristicMatrix(M, LumpedMassMatrix, tStep);
    e->giveLocalCoordinateSystem(lcs);
}
}

TEST_CASE("The rotational mass of libeam3dnl and libeam3dnl2 in global axes", "[libeam3dnl]")
{
    // half of the element: the translational mass rho A l / 2 at each node, and the rotary inertia rho l / 2 times
    // (Iy + Iz, Iy, Iz) about the local axes, which the global rotations see as T J T^T (T the triad, columns the
    // local axes). libeam3dnl put J on the global rotations as they were (right for a beam along the global axes
    // only), libeam3dnl2 had no rotary inertia
    const double l = std::sqrt(1.2 * 1.2 + 0.3 * 0.3 + 0.5 * 0.5), rho = 7800.;
    const double mt = rho * 0.01 * l / 2., mr = rho * l / 2.;
    const FloatArrayF< 3 > J = { 8.e-6 + 5.e-6, 8.e-6, 5.e-6 };
    for ( const std::string element : { "libeam3dnl", "libeam3dnl2" } ) {
        CAPTURE(element);
        FloatMatrix M, lcs;
        lumpedMass(element, M, lcs);
        REQUIRE(M.giveNumberOfRows() == 12);
        for ( int node = 0; node < 2; node++ ) {
            const int t = 6 * node, r = 6 * node + 3;
            for ( int i = 1; i <= 3; i++ ) {
                for ( int j = 1; j <= 3; j++ ) {
                    double expected = 0.;
                    for ( int k = 1; k <= 3; k++ ) {
                        expected += lcs.at(k, i) * J.at(k) * lcs.at(k, j);
                    }
                    CHECK(std::fabs(M.at(r + i, r + j) - mr * expected) <= 1.e-12 * mr * J.at(1) );
                    CHECK(std::fabs(M.at(t + i, t + j) - ( i == j ? mt : 0. ) ) <= 1.e-14 * mt);
                    // no coupling of translations and rotations
                    CHECK(M.at(t + i, r + j) == 0.);
                }
            }
        }
    }
}
