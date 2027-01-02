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
 *  License along with this library; if not, write to the Free Software
 *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 */

/*
 * Unit tests of the stiffness of MITC4Shell on warped elements (nodes out of a common plane, as in a mesh of a curved
 * shell). The rigid motions (three translations, three rotations) must be strain free: with the directors normal to the
 * element (directortype 0), with a tilted director given at the cross section, and with directors and a thickness that
 * differ from node to node (directortype 2 with a VariableCS). The element used to project its nodes onto the element
 * plane, so that a rigid rotation of a warped element strained it, and its transverse shear used the director and the
 * thickness of node 1 for all nodes. The stiffness has exactly the ten zero energy modes of the rigid motions and the
 * four drilling rotations (no drilling spring), and does not depend on which node is the first one.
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
#include "util.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "sprnodalrecoverymodel.h"
#include "error.h"
#include "nodalaveragingrecoverymodel.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "dynamicinputrecord.h"
#include "oofemtxtinputrecord.h"
#include "sm/Materials/structuralms.h"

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
#include <tuple>
#include <vector>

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

using Coords = std::vector< std::array< double, 3 > >;

/// An element: its nodes, the option of the element and the cross section record (number 1, material 1).
struct Case {
    std::string name;
    Coords xyz;
    std::string option, cs;
};

/// The stiffness of one mitc4shell in the global DOFs u, v, w, r_x, r_y, r_z of its nodes (K_global = R^T K R).
FloatMatrix globalStiffness(const Case &c)
{
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << c.xyz [ i ] [ 0 ] << " " << c.xyz [ i ] [ 1 ] << " " << c.xyz [ i ] [ 2 ] << "\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4 " << c.option << "\n" << c.cs << " set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n";
    Model m;
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_mitc4shell_" + std::to_string(processTag) + "_" + std::to_string(++count);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << f.str();
    }
    OOFEMTXTDataReader dr(m.in.string() );
    m.problem = InstanciateProblem(dr, _processor, 0);
    m.problem->checkProblemConsistency();
    m.problem->init();
    m.problem->solveYourself();

    Element *e = m.problem->giveDomain(1)->giveElement(1);
    FloatMatrix K, R, KR, Kg;
    e->giveCharacteristicMatrix(K, TangentStiffnessMatrix, m.problem->giveCurrentStep() );
    REQUIRE(e->giveRotationMatrix(R) );
    KR.beProductOf(K, R);
    Kg.beTProductOf(R, KR);
    return Kg;
}

/// The largest ratio |K u| / (|K| |u|) over the six rigid motions (translations, and rotations u = q x X).
double rigidMotionResidual(const Case &c, const FloatMatrix &K)
{
    double worst = 0.;
    for ( int mode = 0; mode < 6; mode++ ) {
        std::array< double, 3 >t = { 0., 0., 0. }, q = { 0., 0., 0. };
        ( mode < 3 ? t : q ) [ mode % 3 ] = 1.;
        FloatArray u(24), r;
        for ( int i = 0; i < 4; i++ ) {
            const auto &x = c.xyz [ i ];
            u [ 6 * i + 0 ] = t [ 0 ] + q [ 1 ] * x [ 2 ] - q [ 2 ] * x [ 1 ];
            u [ 6 * i + 1 ] = t [ 1 ] + q [ 2 ] * x [ 0 ] - q [ 0 ] * x [ 2 ];
            u [ 6 * i + 2 ] = t [ 2 ] + q [ 0 ] * x [ 1 ] - q [ 1 ] * x [ 0 ];
            u [ 6 * i + 3 ] = q [ 0 ];
            u [ 6 * i + 4 ] = q [ 1 ];
            u [ 6 * i + 5 ] = q [ 2 ];
        }
        r.beProductOf(K, u);
        worst = std::max(worst, r.computeNorm() / ( K.computeFrobeniusNorm() * u.computeNorm() ) );
    }
    return worst;
}

/// The number of eigenvalues of K below 1e-10 times the largest one.
int zeroModes(FloatMatrix K)
{
    FloatMatrix v;
    FloatArray lambda;
    K.symmetrized();
    REQUIRE(K.jaco_(lambda, v, 20) );
    double lmax = 0.;
    for ( double l : lambda ) {
        lmax = std::max( lmax, std::fabs(l) );
    }
    return std::count_if(lambda.begin(), lambda.end(), [lmax](double l) { return std::fabs(l) < 1.e-10 * lmax; });
}

/// The largest difference of the stiffness of the element with its nodes renumbered cyclically (2 3 4 1) from K.
double renumberingDifference(const Case &c, const FloatMatrix &K)
{
    Case r = c;
    for ( int i = 0; i < 4; i++ ) {
        r.xyz [ i ] = c.xyz [ ( i + 1 ) % 4 ];
    }
    FloatMatrix Kr = globalStiffness(r);
    double diff = 0., kmax = 0.;
    for ( int i = 0; i < 24; i++ ) {
        for ( int j = 0; j < 24; j++ ) {
            // node n of the renumbered element is node n + 1 of the original one
            int io = ( i + 6 ) % 24, jo = ( j + 6 ) % 24;
            diff = std::max( diff, std::fabs( Kr(i, j) - K(io, jo) ) );
            kmax = std::max( kmax, std::fabs( K(io, jo) ) );
        }
    }
    return diff / kmax;
}

// a warped element (the nodes alternate 0.08 above and below a plane), not aligned with the global axes
const Coords warped = { { { 0.1, 0.0, 0.08 } }, { { 1.0, 0.2, -0.08 } }, { { 1.1, 1.0, 0.08 } }, { { -0.1, 0.9, -0.08 } } };
// a piece of a sphere of radius 2 about the origin (its four nodes are not coplanar)
const Coords spherical = [] {
    Coords c;
    for ( auto [ th, ph ] : { std::array< double, 2 > { 0.0, 0.1 }, { 0.45, 0.0 }, { 0.5, 0.5 }, { -0.05, 0.4 } } ) {
        c.push_back({ { 2. * std::cos(ph) * std::cos(th), 2. * std::cos(ph) * std::sin(th), 2. * std::sin(ph) } });
    }
    return c;
}();
const Coords flat = { { { 0.1, 0.0, 0.0 } }, { { 1.0, 0.2, 0.0 } }, { { 1.1, 1.0, 0.0 } }, { { -0.1, 0.9, 0.0 } } };

const std::string simple = "SimpleCS 1 thick 0.05 material 1";
// a director tilted from the normal of the element (about z), the same at all nodes
const std::string tilted = "SimpleCS 1 thick 0.05 directorx 0.2 directory -0.1 directorz 1. material 1";
// directors and a thickness that differ from node to node: tilted with the position (about z), and the normals of the
// sphere (radial)
const std::string varying = "VariableCS 1 thick $0.04+0.02*x1$ directorX $0.2*x1$ directorY $-0.15*x2$ directorZ 1. material 1";
const std::string radial = "VariableCS 1 thick $0.04+0.02*x2$ directorX $x1$ directorY $x2$ directorZ $x3$ material 1";

const std::vector< Case >cases = {
    { "flat", flat, "", simple },
    { "warped", warped, "", simple },
    { "spherical", spherical, "", simple },
    { "flat, tilted director", flat, "directortype 2", tilted },
    { "warped, tilted director", warped, "directortype 2", tilted },
    { "warped, directors and thickness of the nodes", warped, "directortype 2", varying },
    { "spherical, radial directors, thickness of the nodes", spherical, "directortype 2", radial },
};
}

TEST_CASE("MITC4Shell: rigid motions of warped elements are strain free", "[mitc4shell]")
{
    for ( const auto &c : cases ) {
        INFO(c.name);
        CHECK(rigidMotionResidual(c, globalStiffness(c) ) < 1.e-12);
    }
}

TEST_CASE("MITC4Shell: ten zero energy modes, independent of the first node", "[mitc4shell]")
{
    for ( const auto &c : cases ) {
        INFO(c.name);
        FloatMatrix K = globalStiffness(c);
        // six rigid motions and the four drilling rotations (no drilling spring)
        CHECK(zeroModes(K) == 10);
        CHECK(renumberingDifference(c, K) < 1.e-12);
    }
}

TEST_CASE("MITC4Shell: computeLocalCoordinates finds the points of the element", "[mitc4shell]")
{
    // the element "flat" (distorted) with SimpleCS thick 0.05; computeLocalCoordinates checks that a point lies in the
    // element and within the thickness (its list of the four nodes had room for three)
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << flat [ i ] [ 0 ] << " " << flat [ i ] [ 1 ] << " " << flat [ i ] [ 2 ] << "\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4\n" << simple << " set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n";
    Model m;
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_mitc4shell_lc_" + std::to_string(processTag);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << f.str();
    }
    OOFEMTXTDataReader dr(m.in.string() );
    m.problem = InstanciateProblem(dr, _processor, 0);
    m.problem->checkProblemConsistency();
    m.problem->init();
    Element *e = m.problem->giveDomain(1)->giveElement(1);

    FloatArray lc;
    // the center of the element (the mean of its nodes)
    Coordinates centre = { 0.525, 0.525, 0. };
    CHECK(e->computeLocalCoordinates(lc, centre) );
    // in the plane, but outside of the element
    CHECK_FALSE(e->computeLocalCoordinates(lc, Coordinates { 2.5, 0.5, 0. }) );
    // above the element, beyond half of the thickness
    CHECK_FALSE(e->computeLocalCoordinates(lc, Coordinates { 0.525, 0.525, 0.2 }) );
}

TEST_CASE("MITC4Shell: computeLocalCoordinates gives the natural coordinates on a warped element", "[mitc4shell]")
{
    // the element "warped" (its local z axis is the global z, the nodes alternate 0.08 above and below z = 0) with
    // SimpleCS thick 0.05: the natural coordinates r1, r2 of the projection onto the mid-surface and r3 the distance from
    // the mid-surface in units of half the thickness (the element measured it from the plane through node 1 and returned
    // the local x, y)
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << warped [ i ] [ 0 ] << " " << warped [ i ] [ 1 ] << " " << warped [ i ] [ 2 ] << "\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4\n" << simple << " set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n";
    Model m;
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_mitc4shell_lcw_" + std::to_string(processTag);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << f.str();
    }
    OOFEMTXTDataReader dr(m.in.string() );
    m.problem = InstanciateProblem(dr, _processor, 0);
    m.problem->checkProblemConsistency();
    m.problem->init();
    Element *e = m.problem->giveDomain(1)->giveElement(1);

    FloatArray lc;
    // points of the mid-surface: back to their natural coordinates, r3 = 0
    for ( auto [ r1, r2 ] : { std::array< double, 2 > { 0., 0. }, { 0.3, -0.4 }, { -0.9, 0.8 } } ) {
        INFO("r1 " << r1 << ", r2 " << r2);
        Coordinates x;
        e->computeGlobalCoordinates(x, Vec3(r1, r2, 0.) );
        CHECK(e->computeLocalCoordinates(lc, x) );
        REQUIRE(lc.giveSize() == 3);
        CHECK(std::fabs(lc [ 0 ] - r1) < 1.e-10);
        CHECK(std::fabs(lc [ 1 ] - r2) < 1.e-10);
        CHECK(std::fabs(lc [ 2 ]) < 1.e-10);
    }
    // the center (mid-surface at z = 0), 0.02 above it (r3 = 0.8) and 0.03 above it (r3 = 1.2, outside)
    CHECK(e->computeLocalCoordinates(lc, Coordinates { 0.525, 0.525, 0. }) );
    CHECK(e->computeLocalCoordinates(lc, Coordinates { 0.525, 0.525, 0.02 }) );
    CHECK(std::fabs(lc [ 2 ] - 0.8) < 1.e-10);
    CHECK_FALSE(e->computeLocalCoordinates(lc, Coordinates { 0.525, 0.525, 0.03 }) );
    CHECK(std::fabs(lc [ 2 ] - 1.2) < 1.e-10);
}

TEST_CASE("MITC4Shell: the drilling spring of drilltype 1 acts on the deviations from the element mean", "[mitc4shell]")
{
    // a flat element in the plane z = 0 with drilltype 1: the drilling rotations are the global r_z (DOFs 6, 12, 18,
    // 24); the spring is c on their deviations from the mean and 1e-3 c on the mean, so the energy of the uniform
    // drilling rotation (1, 1, 1, 1) is 1e-3 of that of the same rotation norm in a deviation, (1, -1, 1, -1)
    const Case c = { "flat, drilltype 1", flat, "", "SimpleCS 1 thick 0.05 drilltype 1 material 1" };
    FloatMatrix K = globalStiffness(c);
    auto energy = [ &K ](const std::array< double, 4 > &g) {
        FloatArray u(24), Ku;
        for ( int i = 0; i < 4; i++ ) {
            u [ 6 * i + 5 ] = g [ i ];
        }
        Ku.beProductOf(K, u);
        return u.dotProduct(Ku);
    };
    double uniform = energy({ { 1., 1., 1., 1. } });
    double deviation = energy({ { 1., -1., 1., -1. } });
    CHECK(deviation > 0.);
    CHECK(std::fabs(uniform / deviation - 1.e-3) < 1.e-12);
    // the six rigid motions with the drilling rotations zero (the drilling rotations are not coupled to the
    // displacements): three translations, two rotations about in-plane axes, the in-plane rotation with u, v only
    CHECK(zeroModes(K) == 6);
}

namespace {
/**
 * Instantiates and initializes (does not solve) the model of the input deck (without its line of the output file) in
 * m; tag names its temporary files.
 */
void initModel(Model &m, const std::string &deck, const std::string &tag)
{
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_mitc4shell_" + tag + "_" + std::to_string(processTag);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << deck;
    }
    OOFEMTXTDataReader dr(m.in.string() );
    m.problem = InstanciateProblem(dr, _processor, 0);
    m.problem->checkProblemConsistency();
    m.problem->init();
}

/// The input of one element "warped" with SimpleCS thick 0.05 (its directors are the global z), all DOFs fixed.
std::string warpedDeck()
{
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << warped [ i ] [ 0 ] << " " << warped [ i ] [ 1 ] << " " << warped [ i ] [ 2 ] << "\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4\n" << simple << " set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n";
    return f.str();
}
}

TEST_CASE("MITC4Shell: computeGlobalCoordinates includes the coordinate through the thickness", "[mitc4shell]")
{
    // the point with the natural coordinates (r1, r2, r3) is r3 times half the thickness above the mid-surface, and
    // computeLocalCoordinates gives (r1, r2, r3) back (computeGlobalCoordinates ignored r3)
    Model m;
    initModel(m, warpedDeck(), "gc");
    Element *e = m.problem->giveDomain(1)->giveElement(1);

    for ( auto [ r1, r2, r3 ] : { std::array< double, 3 > { 0., 0., 0.6 }, { 0.3, -0.4, -0.9 }, { -0.9, 0.8, 1. } } ) {
        INFO("r1 " << r1 << ", r2 " << r2 << ", r3 " << r3);
        Coordinates mid, x;
        e->computeGlobalCoordinates(mid, Vec2(r1, r2) );
        e->computeGlobalCoordinates(x, Vec3(r1, r2, r3) );
        // the director is the global z, the thickness 0.05
        CHECK(std::fabs(x [ 0 ] - mid [ 0 ]) < 1.e-14);
        CHECK(std::fabs(x [ 1 ] - mid [ 1 ]) < 1.e-14);
        CHECK(std::fabs(x [ 2 ] - mid [ 2 ] - r3 * 0.025) < 1.e-14);
        FloatArray lc;
        CHECK(e->computeLocalCoordinates(lc, x) );
        CHECK(std::fabs(lc [ 0 ] - r1) < 1.e-10);
        CHECK(std::fabs(lc [ 1 ] - r2) < 1.e-10);
        CHECK(std::fabs(lc [ 2 ] - r3) < 1.e-10);
    }
}

TEST_CASE("MITC4Shell: the SPR recovery fits the points of the mid-surface", "[mitc4shell]")
{
    // the integration points through the thickness enter the fit of the SPR patch at the point of the mid-surface
    // below them (with their points in the thickness, the patch fitted the variation through the thickness)
    Model m;
    initModel(m, warpedDeck(), "spr");
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    auto spr = dynamic_cast< SPRNodalRecoveryModelInterface * >( e->giveInterface(SPRNodalRecoveryModelInterfaceType) );
    REQUIRE(spr);
    for ( GaussPoint *gp : * e->giveDefaultIntegrationRulePtr() ) {
        const auto &lc = gp->giveNaturalCoordinates();
        INFO("point " << gp->giveNumber() );
        REQUIRE(std::fabs(lc.at(3) ) > 0.1); // a point through the thickness
        Coordinates fit, mid;
        spr->SPRNodalRecoveryMI_computeIPGlobalCoordinates(fit, e, gp);
        e->computeGlobalCoordinates(mid, Vec2(lc.at(1), lc.at(2) ) );
        for ( int i = 0; i < 3; i++ ) {
            CHECK(std::fabs(fit [ i ] - mid [ i ]) < 1.e-14);
        }
    }
}

TEST_CASE("MITC4Shell: the internal forces of drilltype 1 before the first stiffness", "[mitc4shell]")
{
    // a flat element with drilltype 1 and all DOFs prescribed (rotations about z, the drilling rotations, among
    // them): the internal forces computed before any stiffness are K u, the drilling spring included (its coefficient
    // was set only by the stiffness, the internal forces used zero before)
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 4 nic 0 nltf 1 nset 5\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << flat [ i ] [ 0 ] << " " << flat [ i ] [ 1 ] << " " << flat [ i ] [ 2 ] << "\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4\nSimpleCS 1 thick 0.05 drilltype 1 material 1 set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n";
    const std::array< double, 4 >drill = { { 0.01, 0.05, -0.02, 0.03 } }; // all different from their mean
    for ( int i = 0; i < 4; i++ ) {
        f << "BoundaryCondition " << i + 1 << " loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 " << 0.001 * i << " 0. "
          << -0.002 * i << " 0.003 " << 0.001 * ( i % 2 ) << " " << drill [ i ] << " set " << i + 2 << "\n";
    }
    f << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "Set " << i + 2 << " nodes 1 " << i + 1 << "\n";
    }
    Model m;
    initModel(m, f.str(), "drill");
    TimeStep *tStep = m.problem->giveNextStep();
    Element *e = m.problem->giveDomain(1)->giveElement(1);

    FloatArray fint, u, Ku;
    e->giveCharacteristicVector(fint, InternalForcesVector, VM_Total, tStep);
    FloatMatrix K;
    e->giveCharacteristicMatrix(K, TangentStiffnessMatrix, tStep);
    e->computeVectorOf(VM_Total, tStep, u);
    Ku.beProductOf(K, u);
    REQUIRE(fint.giveSize() == 24);
    double fmax = 0.;
    for ( double v : Ku ) {
        fmax = std::max( fmax, std::fabs(v) );
    }
    for ( int i : { 5, 11, 17, 23 } ) { // the drilling DOFs
        INFO("DOF " << i + 1);
        CHECK(std::fabs(Ku [ i ]) > 1.e-6 * fmax);
        CHECK(std::fabs(fint [ i ] - Ku [ i ]) < 1.e-10 * fmax);
    }
}

TEST_CASE("MITC4Shell: computeLocalCoordinates inverts computeGlobalCoordinates with tilted directors", "[mitc4shell]")
{
    // the elements with directors not along the local z axis (directortype 2): a point off the mid-surface, x(r1, r2,
    // r3) = sum_k h_k (X_k + r3 a_k / 2 V_k), back to (r1, r2, r3) (the projection along z was approximate there)
    for ( const auto &c : cases ) {
        if ( c.option.empty() ) {
            continue;
        }
        INFO(c.name);
        std::ostringstream f;
        f.precision(17);
        f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
          << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
        for ( int i = 0; i < 4; i++ ) {
            f << "node " << i + 1 << " coords 3 " << c.xyz [ i ] [ 0 ] << " " << c.xyz [ i ] [ 1 ] << " " << c.xyz [ i ] [ 2 ] << "\n";
        }
        f << "mitc4shell 1 nodes 4 1 2 3 4 " << c.option << "\n" << c.cs << " set 1\n"
          << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
          << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
          << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n";
        Model m;
        initModel(m, f.str(), "tilt");
        Element *e = m.problem->giveDomain(1)->giveElement(1);
        for ( auto [ r1, r2, r3 ] : { std::array< double, 3 > { 0., 0., 0.9 }, { 0.3, -0.4, -0.7 }, { -0.9, 0.8, 1. },
                                      { 0.6, 0.5, -1. } } ) {
            INFO("r1 " << r1 << ", r2 " << r2 << ", r3 " << r3);
            Coordinates x;
            e->computeGlobalCoordinates(x, Vec3(r1, r2, r3) );
            FloatArray lc;
            CHECK(e->computeLocalCoordinates(lc, x) );
            REQUIRE(lc.giveSize() == 3);
            CHECK(std::fabs(lc [ 0 ] - r1) < 1.e-10);
            CHECK(std::fabs(lc [ 1 ] - r2) < 1.e-10);
            CHECK(std::fabs(lc [ 2 ] - r3) < 1.e-10);
        }
    }
}

TEST_CASE("MITC4Shell: computeLocalCoordinates with tilted directors finds only the points of the element", "[mitc4shell]")
{
    // the piece of the sphere with radial directors and a large thickness (0.8 and 1.5 on the radius 2): where the
    // geometry x(r) of the element folds over, the Newton iterations did not converge, and their last iterate, inside
    // [-1, 1]^3 by chance, reported points up to 3.3 away as in the element; a point reported in the element must be
    // the point of its natural coordinates
    for ( double t : { 0.8, 1.5 } ) {
        INFO("thickness " << t);
        std::ostringstream f;
        f.precision(17);
        f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
          << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
        for ( int i = 0; i < 4; i++ ) {
            f << "node " << i + 1 << " coords 3 " << spherical [ i ] [ 0 ] << " " << spherical [ i ] [ 1 ] << " " << spherical [ i ] [ 2 ] << "\n";
        }
        f << "mitc4shell 1 nodes 4 1 2 3 4 directortype 2\n"
          << "VariableCS 1 thick " << t << " directorX $x1$ directorY $x2$ directorZ $x3$ material 1 set 1\n"
          << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
          << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
          << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n";
        Model m;
        initModel(m, f.str(), "far");
        Element *e = m.problem->giveDomain(1)->giveElement(1);
        // points that the unchecked iterations reported in the element, then random ones
        std::vector< Coordinates >points = { { 2.6000347372225256, -0.14443429537725327, -1.2671570626478377 },
                                             { 2.4863427412276486, -0.22828378170792307, -1.5275833250509927 },
                                             { 2.5722736639673975, 0.12768450497791806, -1.7128973546157025 },
                                             { 3.037186252493572, -0.45927426718291997, -2.4705577673882804 } };
        std::mt19937 gen(12345);
        std::uniform_real_distribution< double >u(-3., 3.);
        for ( int i = 0; i < 4000; i++ ) {
            points.push_back({ 1. + u(gen), 0.5 + u(gen), 0.5 + u(gen) });
        }
        int inside = 0, wrong = 0;
        for ( const auto &x : points ) {
            FloatArray lc;
            if ( e->computeLocalCoordinates(lc, x) ) {
                inside++;
                Coordinates xr;
                e->computeGlobalCoordinates(xr, lc);
                if ( distance(xr, x) > 1.e-8 ) {
                    wrong++;
                }
            }
        }
        CHECK(inside > 0);
        CHECK(wrong == 0);
    }
}

TEST_CASE("MITC4Shell: computeLocalCoordinates inverts computeGlobalCoordinates with averaged directors", "[mitc4shell]")
{
    // four elements on a cylinder of radius 2 with the nodal averages of their normals as directors (directortype 1):
    // the directors of the middle nodes are tilted against the normals of the elements
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman 9 nelem 4 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
    for ( int j = 0; j < 3; j++ ) {
        for ( int i = 0; i < 3; i++ ) {
            const double phi = 0.3 * i;
            f << "node " << 3 * j + i + 1 << " coords 3 " << 2. * std::sin(phi) << " " << 0.5 * j << " " << 2. * std::cos(phi) << "\n";
        }
    }
    for ( int j = 0; j < 2; j++ ) {
        for ( int i = 0; i < 2; i++ ) {
            const int n = 3 * j + i + 1;
            f << "mitc4shell " << 2 * j + i + 1 << " nodes 4 " << n + 4 << " " << n + 3 << " " << n << " " << n + 1
              << " directortype 1\n";
        }
    }
    f << "SimpleCS 1 thick 0.2 material 1 set 1\nIsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 allElements\nSet 2 nodes 1 1\n";
    Model m;
    initModel(m, f.str(), "avg");
    for ( int el = 1; el <= 4; el++ ) {
        Element *e = m.problem->giveDomain(1)->giveElement(el);
        for ( auto [ r1, r2, r3 ] : { std::array< double, 3 > { 0., 0., 0.9 }, { 0.7, -0.6, -0.8 }, { -0.9, 0.9, 1. } } ) {
            INFO("element " << el << ", r1 " << r1 << ", r2 " << r2 << ", r3 " << r3);
            Coordinates x;
            e->computeGlobalCoordinates(x, Vec3(r1, r2, r3) );
            FloatArray lc;
            CHECK(e->computeLocalCoordinates(lc, x) );
            REQUIRE(lc.giveSize() == 3);
            CHECK(std::fabs(lc [ 0 ] - r1) < 1.e-10);
            CHECK(std::fabs(lc [ 1 ] - r2) < 1.e-10);
            CHECK(std::fabs(lc [ 2 ] - r3) < 1.e-10);
        }
    }
}

TEST_CASE("MITC4Shell: the moments of a membrane stretch with a thickness given by an expression", "[mitc4shell]")
{
    // a flat element at z = 0 stretched in x (u = 0.001 x, all other dofs fixed) with a VariableCS thickness 0.1 +
    // 0.5 z: 0.1 on the mid-surface. giveMidplaneIPValue took the thickness at the (off-mid-surface) points through the
    // thickness, so a pure stretch gave moments; with the thickness of the geometry (the nodal ones interpolated on the
    // mid-surface) there are none
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1 nmodules 0\ndomain 3dShell\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 5 nic 0 nltf 1 nset 6\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << flat [ i ] [ 0 ] << " " << flat [ i ] [ 1 ] << " " << flat [ i ] [ 2 ] << "\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4\nVariableCS 1 thick $0.1+0.5*x3$ material 1 set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 5 2 3 4 5 6 values 5 0. 0. 0. 0. 0. set 2\n";
    // the stretch: u = 0.001 x prescribed at each node
    for ( int i = 0; i < 4; i++ ) {
        f << "BoundaryCondition " << i + 2 << " loadTimeFunction 1 dofs 1 1 values 1 " << 0.001 * flat [ i ] [ 0 ]
          << " set " << i + 3 << "\n";
    }
    f << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n"
      << "Set 3 nodes 1 1\nSet 4 nodes 1 2\nSet 5 nodes 1 3\nSet 6 nodes 1 4\n";
    const std::string deck = f.str();
    Model m;
    initModel(m, deck, "mstretch");
    m.problem->solveYourself();
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    TimeStep *tStep = m.problem->giveCurrentStep();
    for ( auto &gp : *e->giveDefaultIntegrationRulePtr() ) {
        FloatArray mom, force;
        e->giveIPValue(mom, gp, IST_ShellMomentTensor, tStep);
        e->giveIPValue(force, gp, IST_ShellForceTensor, tStep);
        REQUIRE(force.giveSize() == 6);
        const double scale = force.computeNorm() * 0.1;
        REQUIRE(scale > 0.);
        CHECK(mom.computeNorm() <= 1.e-12 * scale);
    }
}

namespace {
/**
 * The forces and moments (global axes) at all integration points of the element "flat" stretched in x (u = 0.001 x,
 * the other DOFs fixed: a uniform eps_x = 0.001, eps_y = 0), with the given option of the element and cross section
 * record (number 1, set 1; material 1 IsoLE E 1000, material 2 IsoLE E 3000, both n 0.3).
 */
std::vector< std::pair< FloatArray, FloatArray > >stretchResultants(const std::string &option, const std::string &cs, const std::string &tag)
{
    std::ostringstream f;
    f.precision(17);
    f << "mitc4shell\nLinearStatic nsteps 1 nmodules 0\ndomain 3dShell\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 2 nbc 5 nic 0 nltf 1 nset 6\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << flat [ i ] [ 0 ] << " " << flat [ i ] [ 1 ] << " " << flat [ i ] [ 2 ] << "\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4 " << option << "\n" << cs << " set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\nIsoLE 2 d 1. E 3000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 5 2 3 4 5 6 values 5 0. 0. 0. 0. 0. set 2\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "BoundaryCondition " << i + 2 << " loadTimeFunction 1 dofs 1 1 values 1 " << 0.001 * flat [ i ] [ 0 ]
          << " set " << i + 3 << "\n";
    }
    f << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n"
      << "Set 3 nodes 1 1\nSet 4 nodes 1 2\nSet 5 nodes 1 3\nSet 6 nodes 1 4\n";
    Model m;
    initModel(m, f.str(), tag);
    m.problem->solveYourself();
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    TimeStep *tStep = m.problem->giveCurrentStep();
    std::vector< std::pair< FloatArray, FloatArray > >answer;
    for ( auto &gp : *e->giveDefaultIntegrationRulePtr() ) {
        FloatArray force, moment;
        e->giveIPValue(force, gp, IST_ShellForceTensor, tStep);
        e->giveIPValue(moment, gp, IST_ShellMomentTensor, tStep);
        answer.emplace_back(force, moment);
    }
    return answer;
}

/**
 * Checks the forces N_xx, N_yy = 0.3 N_xx and the moment M_xx at all points (the other components vanish, except the
 * transverse shear forces when shear is true).
 */
void checkStretch(const std::vector< std::pair< FloatArray, FloatArray > > &r, double nxx, double mxx, bool shear = false)
{
    REQUIRE(!r.empty() );
    for ( const auto &[ force, moment ] : r ) {
        REQUIRE(force.giveSize() == 6);
        REQUIRE(moment.giveSize() == 6);
        CHECK(std::fabs(force.at(1) - nxx) <= 1.e-10 * nxx);
        CHECK(std::fabs(force.at(2) - 0.3 * nxx) <= 1.e-10 * nxx);
        CHECK(std::fabs(moment.at(1) - mxx) <= 1.e-10 * nxx * 0.05);
        CHECK(std::fabs(moment.at(2) - 0.3 * mxx) <= 1.e-10 * nxx * 0.05);
        for ( int i : { 3, 4, 5, 6 } ) {
            if ( !shear || i == 3 || i == 6 ) {
                CHECK(std::fabs(force.at(i) ) <= 1.e-10 * nxx);
            }
            CHECK(std::fabs(moment.at(i) ) <= 1.e-10 * nxx * 0.05);
        }
    }
}
}

TEST_CASE("MITC4Shell: the forces of a membrane stretch with 1, 4 and 9 in-plane points", "[mitc4shell]")
{
    // N_xx = E t eps_x / (1 - nu^2) at every point, whatever the rule: the resultants were weighted with the in-plane
    // Gauss weight (4 with one point, 25/81 to 64/81 with nine), right only for 2 x 2 points (weights 1)
    const double nxx = 1000. * 0.05 * 0.001 / 0.91;
    for ( const char *nip : { "nip 1", "nip 4", "nip 9", "nip 9 nipz 3" } ) {
        INFO(nip);
        checkStretch(stretchResultants(nip, "SimpleCS 1 thick 0.05 material 1", "nip"), nxx, 0.);
    }
}

TEST_CASE("MITC4Shell: the forces and moments of a membrane stretch of a layered element", "[mitc4shell]")
{
    // two layers, E 1000 and t 0.02 at the bottom, E 3000 and t 0.03 at the top: N_xx = sum E_i t_i eps_x / (1 - nu^2)
    // and M_xx = sum E_i t_i z_i eps_x / (1 - nu^2) about the mid-surface (layer centroids z = -0.015 and 0.01); the
    // resultants took only the first points of the rule, which are those of the bottom layer
    const double nxx = ( 1000. * 0.02 + 3000. * 0.03 ) * 0.001 / 0.91;
    const double mxx = ( 1000. * 0.02 * -0.015 + 3000. * 0.03 * 0.01 ) * 0.001 / 0.91;
    for ( const char *nip : { "nip 1", "nip 4", "nip 9" } ) {
        INFO(nip);
        checkStretch(stretchResultants(nip, "LayeredCS 1 nLayers 2 LayerMaterials 2 1 2 Thicks 2 0.02 0.03 Widths 2 1. 1. nintegrationpoints 2",
                                       "layered"), nxx, mxx);
    }
}

TEST_CASE("MITC4Shell: the forces of a membrane stretch with a tilted director", "[mitc4shell]")
{
    // the geometry x = sum h_k (X_k + r3 a_k / 2 V_k) has the thickness a V_z normal to the element (as in det J and the
    // stiffness), so N_xx = E a V_z eps_x / (1 - nu^2); the resultants used the thickness a along the director. The
    // fibres along the tilted director do not rotate, so the stretch also gives transverse shear forces
    const double vz = 1. / std::sqrt(0.2 * 0.2 + 0.1 * 0.1 + 1.);
    const double nxx = 1000. * 0.05 * vz * 0.001 / 0.91;
    checkStretch(stretchResultants("directortype 2", tilted, "tilted"), nxx, 0., true);
}

TEST_CASE("MITC4Shell: the forces and moments of a membrane stretch of a layered element with a rotated layer", "[mitc4shell]")
{
    // the stretch of the layered element above with the top layer rotated by 90 degrees (isotropic layers: the same
    // resultants); the status of a rotated layer holds its stress in the axes of the layer, and the layered cross
    // section gave it without the rotation back for the points of the shells (it took the rule as the layer)
    const double nxx = ( 1000. * 0.02 + 3000. * 0.03 ) * 0.001 / 0.91;
    const double mxx = ( 1000. * 0.02 * -0.015 + 3000. * 0.03 * 0.01 ) * 0.001 / 0.91;
    checkStretch(stretchResultants("nip 4", "LayeredCS 1 nLayers 2 LayerMaterials 2 1 2 Thicks 2 0.02 0.03 Widths 2 1. 1. "
                                   "nintegrationpoints 2 rotations 2 0. 90.", "rotlayer"), nxx, mxx);
}

TEST_CASE("MITC4Shell: the output leaves the temporary state of the material statuses", "[mitc4shell]")
{
    // the stresses, forces and moments are those of the statuses; they were recomputed from the strains, which
    // overwrote the temporary state (and added one more time increment for a creep material after the update)
    Model m;
    initModel(m, warpedDeck(), "tempstate");
    TimeStep *tStep = m.problem->giveNextStep();
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    FloatArray v;
    for ( GaussPoint *gp : *e->giveDefaultIntegrationRulePtr() ) {
        e->giveIPValue(v, gp, IST_StressTensor, tStep); // creates the statuses
    }
    const auto marker = FloatArray::fromIniList({ 1., 2., 3., 4., 5., 6. });
    for ( GaussPoint *gp : *e->giveDefaultIntegrationRulePtr() ) {
        auto status = dynamic_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() );
        REQUIRE(status);
        status->letTempStressVectorBe(marker);
    }
    for ( GaussPoint *gp : *e->giveDefaultIntegrationRulePtr() ) {
        for ( auto type : { IST_StressTensor, IST_ShellForceTensor, IST_ShellMomentTensor } ) {
            e->giveIPValue(v, gp, type, tStep);
        }
    }
    for ( GaussPoint *gp : *e->giveDefaultIntegrationRulePtr() ) {
        INFO("point " << gp->giveNumber() );
        auto status = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() );
        const auto &temp = status->giveTempStressVector();
        REQUIRE(temp.giveSize() == 6);
        for ( int i = 1; i <= 6; i++ ) {
            CHECK(temp.at(i) == marker.at(i) );
        }
    }
}

namespace {
/// The text record (giveInputRecord) of the element of warpedDeck with the given options of the element.
std::string warpedRecord(const std::string &option, const std::string &tag)
{
    std::string deck = warpedDeck();
    const std::string nodes = "mitc4shell 1 nodes 4 1 2 3 4";
    deck.replace(deck.find(nodes), nodes.size(), nodes + " " + option);
    Model m;
    initModel(m, deck, tag);
    DynamicInputRecord dyn;
    m.problem->giveDomain(1)->giveElement(1)->giveInputRecord(dyn);
    return dyn.giveRecordInTXTFormat();
}
}

TEST_CASE("MITC4Shell: the record gives nip, nipz and directortype", "[mitc4shell]")
{
    // nip was written as nip times nipz (8 by default, which reads back as 8 in-plane points), nipz and directortype
    // were not written
    for ( const auto &[ option, nip, nipz, directortype ] : { std::tuple< std::string, int, int, int > { "", 4, 2, 0 },
                                                              { "nip 9 nipz 3 directortype 1", 9, 3, 1 } } ) {
        INFO(option);
        auto ir = std::make_shared< OOFEMTXTInputRecord >(1, warpedRecord(option, "record") );
        int value = -1;
        ir->giveField(value, "nip");
        CHECK(value == nip);
        ir->giveField(value, "nipz");
        CHECK(value == nipz);
        ir->giveField(value, "directortype");
        CHECK(value == directortype);
    }
}

TEST_CASE("MITC4Shell: the nodal averaging of a uniform membrane stretch", "[mitc4shell]")
{
    // the nodal values of the least-squares plane through the values of the points are the uniform forces (the fit
    // wrote past its array and left the first component zero; one in-plane point gave a singular fit)
    const double nxx = 1000. * 0.05 * 0.001 / 0.91;
    for ( const char *nip : { "nip 1", "nip 4", "nip 9" } ) {
        INFO(nip);
        std::ostringstream f;
        f.precision(17);
        f << "mitc4shell\nLinearStatic nsteps 1 nmodules 0\ndomain 3dShell\nOutputManager\n"
          << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 5 nic 0 nltf 1 nset 6\n";
        for ( int i = 0; i < 4; i++ ) {
            f << "node " << i + 1 << " coords 3 " << flat [ i ] [ 0 ] << " " << flat [ i ] [ 1 ] << " " << flat [ i ] [ 2 ] << "\n";
        }
        f << "mitc4shell 1 nodes 4 1 2 3 4 " << nip << "\nSimpleCS 1 thick 0.05 material 1 set 1\n"
          << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
          << "BoundaryCondition 1 loadTimeFunction 1 dofs 5 2 3 4 5 6 values 5 0. 0. 0. 0. 0. set 2\n";
        for ( int i = 0; i < 4; i++ ) {
            f << "BoundaryCondition " << i + 2 << " loadTimeFunction 1 dofs 1 1 values 1 " << 0.001 * flat [ i ] [ 0 ]
              << " set " << i + 3 << "\n";
        }
        f << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n"
          << "Set 3 nodes 1 1\nSet 4 nodes 1 2\nSet 5 nodes 1 3\nSet 6 nodes 1 4\n";
        Model m;
        initModel(m, f.str(), "nodalavg");
        m.problem->solveYourself();
        Element *e = m.problem->giveDomain(1)->giveElement(1);
        auto na = dynamic_cast< NodalAveragingRecoveryModelInterface * >( e->giveInterface(NodalAveragingRecoveryModelInterfaceType) );
        REQUIRE(na);
        for ( int node = 1; node <= 4; node++ ) {
            FloatArray v;
            na->NodalAveragingRecoveryMI_computeNodalValue(v, node, IST_ShellForceTensor, m.problem->giveCurrentStep(), IPValueFrame::Global);
            REQUIRE(v.giveSize() == 6);
            CHECK(std::fabs(v.at(1) - nxx) <= 1.e-10 * nxx);
            CHECK(std::fabs(v.at(2) - 0.3 * nxx) <= 1.e-10 * nxx);
        }
    }
}

TEST_CASE("MITC4Shell: the points of a layered element take the density of their layer", "[mitc4shell]")
{
    // the layered cross section gave the points of the shells the thickness average of the layer densities (the
    // same total mass, but not its distribution through the thickness)
    std::string deck = warpedDeck();
    const std::string cs = simple + " set 1\nIsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n";
    REQUIRE(deck.find(cs) != std::string::npos);
    deck.replace(deck.find(cs), cs.size(), "LayeredCS 1 nLayers 2 LayerMaterials 2 1 2 Thicks 2 0.02 0.03 Widths 2 1. 1. "
                 "nintegrationpoints 2 set 1\nIsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\nIsoLE 2 d 3. E 1000. n 0.3 tAlpha 0.\n");
    const std::string counts = "ncrosssect 1 nmat 1";
    deck.replace(deck.find(counts), counts.size(), "ncrosssect 1 nmat 2");
    Model m;
    initModel(m, deck, "density");
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    auto cross = dynamic_cast< StructuralCrossSection * >( e->giveCrossSection() );
    REQUIRE(cross);
    int bottom = 0, top = 0;
    for ( GaussPoint *gp : *e->giveDefaultIntegrationRulePtr() ) {
        // the bottom layer (t 0.02) has the natural coordinates r3 in [-1, -0.2]
        const bool inBottom = gp->giveNaturalCoordinates().at(3) < -0.2;
        ( inBottom ? bottom : top )++;
        INFO("point " << gp->giveNumber() );
        CHECK(cross->give('d', gp) == ( inBottom ? 1. : 3. ) );
    }
    CHECK(bottom == 8);
    CHECK(top == 8);
}

TEST_CASE("MITC4Shell: a shell stress control that does not converge stops with an error", "[mitc4shell]")
{
    // the element of warpedDeck with all nodes rotated about x (bending strains, sigma_z != 0 in the first iterate)
    // and the iteration for sigma_z = 0 limited to one iteration: it returned an empty array, which the cross section
    // converted to 6 components
    std::string deck = warpedDeck();
    const std::string bc = "values 6 0. 0. 0. 0. 0. 0.";
    REQUIRE(deck.find(bc) != std::string::npos);
    deck.replace(deck.find(bc), bc.size(), "values 6 0. 0. 0. 0.01 0. 0.");
    const std::string mat = "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.";
    REQUIRE(deck.find(mat) != std::string::npos);
    deck.replace(deck.find(mat), mat.size(), mat + " maxiter 1");
    Model m;
    initModel(m, deck, "scmaxiter");
    std::string message;
    try {
        m.problem->solveYourself();
    } catch ( const RuntimeException &e ) {
        message = e.what();
    }
    INFO(message);
    CHECK(message.find("sigma_z = 0 did not converge in 1 iterations") != std::string::npos);
}

namespace {
/**
 * The message of the error of a StaticStructural analysis (analysis record options) of the element of warpedDeck with
 * all nodes rotated about x and a material allowing one iteration of the stress control (which does not converge).
 */
std::string stressControlFailure(const std::string &options, const std::string &tag)
{
    std::string deck = warpedDeck();
    const std::string analysis = "LinearStatic nsteps 1";
    REQUIRE(deck.find(analysis) != std::string::npos);
    deck.replace(deck.find(analysis), analysis.size(), "StaticStructural finalt 1 deltat 1 rtolf 1.e-8 " + options);
    const std::string bc = "values 6 0. 0. 0. 0. 0. 0.";
    deck.replace(deck.find(bc), bc.size(), "values 6 0. 0. 0. 0.01 0. 0.");
    const std::string mat = "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.";
    deck.replace(deck.find(mat), mat.size(), mat + " maxiter 1");
    Model m;
    initModel(m, deck, tag);
    std::string message;
    try {
        m.problem->solveYourself();
    } catch ( const RuntimeException &e ) {
        message = e.what();
    }
    return message;
}
}

TEST_CASE("MITC4Shell: a stress control that does not converge cuts the step", "[mitc4shell]")
{
    // the failure of the stress control is a ConvergenceException: a time step reduction strategy cuts the step (here
    // up to its limit, the failure does not depend on the step), without one the analysis stops with an error that
    // names the strategy (the state reached cannot be evaluated, so it cannot go on with it as after a non-converged
    // global iteration); before, the analysis stopped at the first failure
    auto message = stressControlFailure("treductiontype \"SimpleReduction\" dtmax 1. dtmin 1.e-3 nmaxrestarts 2", "screduce");
    INFO(message);
    CHECK(message.find("Maximum number of time step reductions has been reached") != std::string::npos);
    message = stressControlFailure("", "scnoreduce");
    INFO(message);
    CHECK(message.find("sigma_z = 0 did not converge in 1 iterations") != std::string::npos);
    CHECK(message.find("a time step reduction strategy") != std::string::npos);
}

TEST_CASE("MITC4Shell: a stress control that does not converge in a slave of a staggered problem is an error", "[mitc4shell]")
{
    // a staggered problem does not reduce its step, so the failure of a local algorithm in a slave (whose state cannot
    // be evaluated again) is an error (the exception escaped the staggered problem)
    static const auto processTag = std::random_device {}();
    const auto dir = std::filesystem::temp_directory_path() / ( "oofem_test_mitc4shell_staggered_" + std::to_string(processTag) );
    std::filesystem::create_directories(dir);
    struct Scope {
        std::filesystem::path dir;
        ~Scope()
        {
            std::error_code ec;
            std::filesystem::remove_all(dir, ec);
        }
    } scope { dir };
    auto slave = [](bool failing) {
        std::string deck = warpedDeck();
        const std::string analysis = "LinearStatic nsteps 1";
        deck.replace(deck.find(analysis), analysis.size(), "StaticStructural nsteps 1 deltat 1 rtolf 1.e-8");
        const std::string bc = "values 6 0. 0. 0. 0. 0. 0.";
        deck.replace(deck.find(bc), bc.size(), "values 6 0. 0. 0. 0.01 0. 0.");
        if ( failing ) {
            const std::string mat = "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.";
            deck.replace(deck.find(mat), mat.size(), mat + " maxiter 1");
        }
        return deck;
    };
    std::ofstream( dir / "slave1.in" ) << ( dir / "slave1.out" ).string() << "\n" << slave(false);
    std::ofstream( dir / "slave2.in" ) << ( dir / "slave2.out" ).string() << "\n" << slave(true);
    std::ofstream( dir / "master.in" ) << ( dir / "master.out" ).string() << "\nstaggered\nStaggeredProblem nsteps 1 deltat 1. prob1 \""
                                       << ( dir / "slave1.in" ).string() << "\" prob2 \"" << ( dir / "slave2.in" ).string() << "\"\n";
    std::string message;
    try {
        OOFEMTXTDataReader dr( ( dir / "master.in" ).string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        problem->solveYourself();
    } catch ( const RuntimeException &e ) {
        message = e.what();
    }
    INFO(message);
    CHECK(message.find("sigma_z = 0 did not converge in 1 iterations") != std::string::npos);
    CHECK(message.find("The state reached cannot be evaluated") != std::string::npos);
}
