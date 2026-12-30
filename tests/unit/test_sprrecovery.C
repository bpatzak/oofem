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
 * Unit tests of SPRNodalRecoveryModel (stype 2) on the 8- and 9-node quadrilaterals (SPRQuadraticQuadInterface:
 * corner patches with the quadratic polynomial): QPlaneStress2d, QPlaneStrain, Q9PlaneStress2d and Q4Axisymm had no
 * SPR interface, and the recovery stopped with "unable to determine region patchtype".
 *
 * The models are 3x3 meshes over [0, 1]^2 (for Q4Axisymm r in [1, 2]) with all nodes prescribed by u = a x + b x y,
 * v = 0 (Q4Axisymm: u_r = a r, u_z = c z), E = 1000, nu = 0: the field lies in the space of the elements, so the
 * integration point stresses are exact, sxx = E (a + b y), sxy = E/2 b x (a constant stress for Q4Axisymm). The
 * quadratic patch polynomial reproduces them, so the recovered values are exact at every node a patch determines.
 * The same on thin (aspect ratios 300 and 1000) and rotated meshes of qplanestress2d and of the 6-node triangle
 * qtrplstr, whose patches were rejected as singular by a fit in coordinates scaled by one factor, and on flat and
 * inclined mitc4shell patches (the 3D linear polynomial in the plane of the patch).
 */
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "node.h"
#include "set.h"
#include "timestep.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "intarray.h"
#include "nodalrecoverymodel.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "internalstatetype.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

using namespace oofem;
using Catch::Matchers::WithinAbs;

namespace {
const double E = 1000.;

/// A solved model; its input and output files are removed with it (after the problem, which keeps them open).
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
    Domain *domain() const { return problem->giveDomain(1); }
};

std::unique_ptr< Model > solveDeck(const std::string &tag, const std::string &deck);

/**
 * Solves a 3x3 mesh of the element ("qplanestress2d", "qplanestrain", "q9planestress2d", "q4axisymm", or "qtrplstr"
 * with two triangles per cell) with the prescribed field (see the file description). The mesh over [0, 1]^2 may be
 * shrunk in y by the aspect ratio and rotated by the angle (radians) about the origin (not for q4axisymm); the field
 * is in the global coordinates.
 */
std::unique_ptr< Model > solveMesh(const std::string &element, double a, double b, double aspect = 1., double angle = 0.)
{
    const bool nine = element == "q9planestress2d", axi = element == "q4axisymm", tri = element == "qtrplstr";
    const int ne = 3, n = 2 * ne + 1;
    const double h = 1. / ( n - 1 ), r0 = axi ? 1. : 0.;
    const double c = std::cos(angle), sn = std::sin(angle);
    // grid points (i, j) of a 7 x 7 grid; the cell centers only for the 9-node element
    std::map< std::pair< int, int >, int >ids;
    auto used = [nine, tri] (int i, int j) { return nine || tri || !( i % 2 == 1 && j % 2 == 1 ); };
    std::ostringstream nodes, els, bcs, sets;
    nodes.precision(17);
    bcs.precision(17);
    int nn = 0;
    for ( int j = 0; j < n; j++ ) {
        for ( int i = 0; i < n; i++ ) {
            if ( !used(i, j) ) {
                continue;
            }
            const int k = ids [ { i, j } ] = ++nn;
            const double x0 = r0 + h * i, y0 = h * j / aspect;
            const double x = c * x0 - sn * y0, y = sn * x0 + c * y0;
            nodes << "node " << k << " coords 3 " << x << " " << y << " 0.\n";
            const double ux = axi ? a * x : a * x + b * x * y, uy = axi ? b * y : 0.;
            bcs << "BoundaryCondition " << k << " loadTimeFunction 1 dofs 2 1 2 values 2 " << ux << " " << uy << " set " << k + 1
                << "\n";
            sets << "Set " << k + 1 << " nodes 1 " << k << "\n";
        }
    }
    int e = 0;
    for ( int cj = 0; cj < ne; cj++ ) {
        for ( int ci = 0; ci < ne; ci++ ) {
            const int i = 2 * ci, j = 2 * cj;
            if ( tri ) {
                // corners counterclockwise, then the midpoints of the edges 1-2, 2-3, 3-1
                els << element << " " << ++e << " nodes 6 " << ids [ { i, j } ] << " " << ids [ { i + 2, j } ] << " "
                    << ids [ { i + 2, j + 2 } ] << " " << ids [ { i + 1, j } ] << " " << ids [ { i + 2, j + 1 } ] << " "
                    << ids [ { i + 1, j + 1 } ] << "\n";
                els << element << " " << ++e << " nodes 6 " << ids [ { i, j } ] << " " << ids [ { i + 2, j + 2 } ] << " "
                    << ids [ { i, j + 2 } ] << " " << ids [ { i + 1, j + 1 } ] << " " << ids [ { i + 1, j + 2 } ] << " "
                    << ids [ { i, j + 1 } ] << "\n";
                continue;
            }
            els << element << " " << ++e << " nodes " << ( nine ? 9 : 8 ) << " " << ids [ { i, j } ] << " " << ids [ { i + 2, j } ] << " "
                << ids [ { i + 2, j + 2 } ] << " " << ids [ { i, j + 2 } ] << " " << ids [ { i + 1, j } ] << " " << ids [ { i + 2, j + 1 } ]
                << " " << ids [ { i + 1, j + 2 } ] << " " << ids [ { i, j + 1 } ];
            if ( nine ) {
                els << " " << ids [ { i + 1, j + 1 } ];
            }
            els << "\n";
        }
    }
    std::ostringstream f;
    f << "spr\nLinearStatic nsteps 1\ndomain "
      << ( axi ? "3dAxisymm" : element == "qplanestrain" ? "PlaneStrain" : "2dPlaneStress" ) << "\nOutputManager\n"
      << "ndofman " << nn << " nelem " << e << " ncrosssect 1 nmat 1 nbc " << nn << " nic 0 nltf 1 nset " << nn + 1 << "\n"
      << nodes.str() << els.str() << "SimpleCS 1 thick 1.0 material 1 set 1\nIsoLE 1 d 0. E " << E << " n 0. tAlpha 0.\n"
      << bcs.str() << "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 " << e << ")}\n" << sets.str();
    return solveDeck(element + "_" + std::to_string(e) + "_" + std::to_string( ( int ) aspect ) + "_" + std::to_string( ( int ) ( angle * 1000 ) ), f.str() );
}

/// Solves the input (without its output file line) in a temporary file named after the tag.
std::unique_ptr< Model > solveDeck(const std::string &tag, const std::string &deck)
{
    auto m = std::make_unique< Model >();
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_sprrecovery_" + tag + "_" + std::to_string(processTag);
    m->in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m->out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m->in);
        file << m->out.string() << "\n" << deck;
    }
    OOFEMTXTDataReader dr(m->in.string() );
    m->problem = InstanciateProblem(dr, _processor, 0);
    m->problem->checkProblemConsistency();
    m->problem->init();
    m->problem->solveYourself();
    return m;
}

/// SPR of the stress over all elements; the exact stress at a node: from the field, or the constant of element 1.
void checkRecovery(const Model &m, bool constant, double a, double b)
{
    Set region(0, m.domain() );
    IntArray elements;
    elements.enumerate(m.domain()->giveNumberOfElements() );
    region.setElementList(elements);
    auto nrm = GiveClassFactory().createNodalRecoveryModel(NodalRecoveryModel::NRM_SPR, m.domain() );
    REQUIRE(nrm);
    REQUIRE_NOTHROW(nrm->recoverValues(region, IST_StressTensor, m.problem->giveCurrentStep() ) );
    FloatArray uniform;
    Element *el = m.domain()->giveElement(1);
    el->giveIPValue(uniform, el->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0), IST_StressTensor, m.problem->giveCurrentStep() );
    int determined = 0;
    for ( int n = 1; n <= m.domain()->giveNumberOfDofManagers(); n++ ) {
        const FloatArray *val;
        if ( !nrm->giveNodalVector(val, n) ) {
            continue;
        }
        determined++;
        INFO("node " << n);
        const int nc = val->giveSize();
        if ( constant ) {
            REQUIRE(nc == uniform.giveSize() );
            for ( int k = 1; k <= nc; k++ ) {
                CHECK_THAT(val->at(k), WithinAbs(uniform.at(k), 1.e-8) );
            }
        } else {
            const double x = m.domain()->giveNode(n)->giveCoordinate(1), y = m.domain()->giveNode(n)->giveCoordinate(2);
            CHECK_THAT(val->at(1), WithinAbs(E * ( a + b * y ), 1.e-8) );
            CHECK_THAT(val->at(nc), WithinAbs(0.5 * E * b * x, 1.e-8) );
            for ( int k = 2; k < nc; k++ ) {
                CHECK_THAT(val->at(k), WithinAbs(0., 1.e-8) );
            }
        }
    }
    // every node is determined by a patch (boundary nodes by the patches of their interior neighbours)
    CHECK(determined == m.domain()->giveNumberOfDofManagers() );
}
}

TEST_CASE("SPR recovery on 8- and 9-node quadrilaterals: a linear stress", "[sprrecovery]")
{
    for ( const char *element : { "qplanestress2d", "qplanestrain", "q9planestress2d" } ) {
        INFO(element);
        auto m = solveMesh(element, 1.e-3, 2.e-3);
        checkRecovery(*m, false, 1.e-3, 2.e-3);
    }
}

TEST_CASE("SPR recovery on Q4Axisymm: a constant stress", "[sprrecovery]")
{
    auto m = solveMesh("q4axisymm", 1.e-3, 2.e-3);
    checkRecovery(*m, true, 0., 0.);
}

TEST_CASE("SPR recovery on a region without SPR elements", "[sprrecovery]")
{
    // no element of the region has the SPR interface: the recovery stopped with "unable to determine region
    // patchtype"; now it warns and leaves all nodal values undetermined
    auto m = solveDeck("beam2d", "spr\nLinearStatic nsteps 1\ndomain 2dBeam\nOutputManager\n"
                       "ndofman 3 nelem 2 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 1 nset 3\n"
                       "node 1 coords 3 0. 0. 0.\nnode 2 coords 3 1. 0. 0.\nnode 3 coords 3 2. 0. 0.\n"
                       "Beam2d 1 nodes 2 1 2\nBeam2d 2 nodes 2 2 3\n"
                       "SimpleCS 1 area 1. Iy 1. beamShearCoeff 1.e18 thick 1. material 1 set 1\n"
                       "IsoLE 1 d 0. E 1000. n 0.2 tAlpha 0.\n"
                       "BoundaryCondition 1 loadTimeFunction 1 dofs 3 1 3 5 values 3 0. 0. 0. set 2\n"
                       "NodalLoad 2 loadTimeFunction 1 dofs 3 1 3 5 components 3 0. 1. 0. set 3\n"
                       "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 2)}\nSet 2 nodes 1 1\nSet 3 nodes 1 3\n");
    Set region(0, m->domain() );
    region.setElementList({ 1, 2 });
    auto nrm = GiveClassFactory().createNodalRecoveryModel(NodalRecoveryModel::NRM_SPR, m->domain() );
    REQUIRE(nrm);
    REQUIRE_NOTHROW(nrm->recoverValues(region, IST_BeamForceMomentTensor, m->problem->giveCurrentStep() ) );
    for ( int n = 1; n <= 3; n++ ) {
        const FloatArray *val;
        if ( nrm->giveNodalVector(val, n) ) {
            INFO("node " << n);
            CHECK(val->computeNorm() == 0.);
        }
    }
}

TEST_CASE("SPR recovery on elongated and rotated patches", "[sprrecovery]")
{
    // the patch fit in the principal axes of the points, each scaled by their extent, with the least squares matrix
    // scaled by its diagonal: thin elements (aspect ratios 300 and 1000) are recovered as square ones, also rotated
    for ( const char *element : { "qplanestress2d", "qtrplstr" } ) {
        for ( double aspect : { 300., 1000. } ) {
            for ( double angle : { 0., 0.5235987755982988 } ) {
                INFO(element << ", aspect ratio " << aspect << ", angle " << angle);
                auto m = solveMesh(element, 1.e-3, 2.e-3, aspect, angle);
                checkRecovery(*m, false, 1.e-3, 2.e-3);
            }
        }
    }
}

namespace {
/**
 * Solves a 3x3 mesh of mitc4shell elements over [0, 3]^2 in the plane of the local coordinates (x, y), mapped to the
 * global ones by X = offset + R (x, y, 0) with R = Rz(rz) Rx(rx), under the membrane field u = a x + b x y, v = w = 0
 * in the local coordinates (all nodes prescribed, the drilling rotation -b x / 2 about the normal). Returns the
 * model; the exact global stress is R s R^T with the local sxx = E (a + b y), sxy = E/2 b x (nu = 0).
 */
std::unique_ptr< Model > solveShell(const FloatMatrix &R, const FloatArray &offset, double a, double b, const std::string &tag)
{
    std::ostringstream nodes, els, bcs, sets;
    nodes.precision(17);
    bcs.precision(17);
    const int n = 4;
    for ( int j = 0; j < n; j++ ) {
        for ( int i = 0; i < n; i++ ) {
            const int k = j * n + i + 1;
            const FloatArray xl = FloatArray::fromIniList({ double( i ), double( j ), 0. });
            FloatArray X;
            X.beProductOf(R, xl);
            X.add(offset);
            nodes << "node " << k << " coords 3 " << X.at(1) << " " << X.at(2) << " " << X.at(3) << "\n";
            FloatArray u, r;
            u.beProductOf(R, FloatArray::fromIniList({ a * xl.at(1) + b * xl.at(1) * xl.at(2), 0., 0. }));
            r.beProductOf(R, FloatArray::fromIniList({ 0., 0., -0.5 * b * xl.at(1) }));
            bcs << "BoundaryCondition " << k << " loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 " << u.at(1) << " " << u.at(2) << " "
                << u.at(3) << " " << r.at(1) << " " << r.at(2) << " " << r.at(3) << " set " << k + 1 << "\n";
            sets << "Set " << k + 1 << " nodes 1 " << k << "\n";
        }
    }
    int e = 0;
    for ( int j = 0; j < n - 1; j++ ) {
        for ( int i = 0; i < n - 1; i++ ) {
            const int k = j * n + i + 1;
            els << "mitc4shell " << ++e << " nodes 4 " << k << " " << k + 1 << " " << k + n + 1 << " " << k + n << "\n";
        }
    }
    std::ostringstream f;
    f << "spr\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman " << n * n << " nelem " << e << " ncrosssect 1 nmat 1 nbc " << n * n << " nic 0 nltf 1 nset " << n * n + 1 << "\n"
      << nodes.str() << els.str() << "SimpleCS 1 thick 0.1 material 1 set 1 drillType 1 relDrillStiffness 0.01\n"
      << "IsoLE 1 d 0. E " << E << " n 0. tAlpha 0.\n" << bcs.str() << "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 "
      << e << ")}\n" << sets.str();
    return solveDeck(tag, f.str() );
}

FloatMatrix rotationMatrix(double rx, double rz)
{
    FloatMatrix Rx(3, 3), Rz(3, 3), R;
    Rx.at(1, 1) = 1.;
    Rx.at(2, 2) = Rx.at(3, 3) = std::cos(rx);
    Rx.at(3, 2) = std::sin(rx);
    Rx.at(2, 3) = -std::sin(rx);
    Rz.at(3, 3) = 1.;
    Rz.at(1, 1) = Rz.at(2, 2) = std::cos(rz);
    Rz.at(2, 1) = std::sin(rz);
    Rz.at(1, 2) = -std::sin(rz);
    R.beProductOf(Rz, Rx);
    return R;
}
}

TEST_CASE("SPR recovery on flat and inclined MITC4 shell patches", "[sprrecovery]")
{
    // the integration points of a flat shell patch lie in a plane: the 3D linear patch polynomial of MITC4 is fitted
    // in that plane (the axis normal to it, with only rounding noise, is dropped), wherever the plane lies
    const double a = 1.e-3, b = 2.e-3;
    struct Case {
        const char *name;
        double rx, rz;
        FloatArray offset;
    };
    const std::vector< Case >cases = {
        { "flat at z = 0", 0., 0., FloatArray::fromIniList({ 0., 0., 0. }) },
        { "flat at z = 0.1", 0., 0., FloatArray::fromIniList({ 0., 0., 0.1 }) },
        { "inclined", 0.5, 0.3, FloatArray::fromIniList({ 0., 0., 0. }) },
        { "inclined, offset", 0.5, 0.3, FloatArray::fromIniList({ 10., 20., 5. }) },
    };
    int icase = 0;
    for ( const auto &c : cases ) {
        INFO(c.name);
        const FloatMatrix R = rotationMatrix(c.rx, c.rz);
        auto m = solveShell(R, c.offset, a, b, "mitc4_" + std::to_string(++icase) );
        Set region(0, m->domain() );
        IntArray elements;
        elements.enumerate(m->domain()->giveNumberOfElements() );
        region.setElementList(elements);
        auto nrm = GiveClassFactory().createNodalRecoveryModel(NodalRecoveryModel::NRM_SPR, m->domain() );
        REQUIRE(nrm);
        REQUIRE_NOTHROW(nrm->recoverValues(region, IST_StressTensor, m->problem->giveCurrentStep() ) );
        int determined = 0;
        for ( int k = 1; k <= m->domain()->giveNumberOfDofManagers(); k++ ) {
            const FloatArray *val;
            if ( !nrm->giveNodalVector(val, k) ) {
                continue;
            }
            determined++;
            // the local coordinates of the node and the exact global stress
            FloatArray X = m->domain()->giveNode(k)->giveCoordinates(), xl;
            X.subtract(c.offset);
            xl.beTProductOf(R, X);
            FloatMatrix sl(3, 3), tmp, sg;
            sl.at(1, 1) = E * ( a + b * xl.at(2) );
            sl.at(1, 2) = sl.at(2, 1) = 0.5 * E * b * xl.at(1);
            tmp.beProductOf(R, sl);
            sg.beProductTOf(tmp, R);
            const FloatArray exact = FloatArray::fromIniList({ sg.at(1, 1), sg.at(2, 2), sg.at(3, 3), sg.at(2, 3), sg.at(1, 3), sg.at(1, 2) });
            INFO("node " << k);
            REQUIRE(val->giveSize() == 6);
            for ( int i = 1; i <= 6; i++ ) {
                CHECK_THAT(val->at(i), WithinAbs(exact.at(i), 1.e-8) );
            }
        }
        CHECK(determined == m->domain()->giveNumberOfDofManagers() );
    }
}
