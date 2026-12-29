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
 * Unit tests of NodalAveragingRecoveryModel (stype 0) for elements without NodalAveragingRecoveryModelInterface
 * (PlaneStress2d, Quad1PlaneStrain, QTrPlStr): their nodal values were silently missing (zero in the output).
 * Such an element now gives the linear least squares fit of its integration point values in its natural
 * coordinates at the node (NodalAveragingRecoveryModel::fitIPValues).
 *
 * The models are 2x2 patches over [0, 1]^2 with all nodes prescribed by u = a x + b x y, v = 0, E = 1000, nu = 0:
 * the field lies in the space of the elements, so the integration point stresses are exact, sxx = E (a + b y),
 * sxy = E/2 b x, other components zero. Both are linear, so the fitted nodal values are exact and so is their
 * average. PlaneStress2d takes the shear strain at the element center (PlaneStress2d_reducedShearIntegration): its
 * integration point shear is the constant E/2 b x_c of the element, and the recovered shear the average of these
 * over the elements of the node.
 *
 * Further cases: axisymmetric L4Axisymm and Q4Axisymm under a constant stress; brick1ht and tetrah1ht (nip 4) under a
 * linear temperature (3D, the temperature at the integration points recovered at the nodes); planestress2d with one
 * integration point (the average of the element values); a region of elements with and without the interface;
 * beam2d, a line element in 2D, which is not a continuum element and is ignored as before.
 */
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "node.h"
#include "set.h"
#include "timestep.h"
#include "floatarray.h"
#include "intarray.h"
#include "nodalrecoverymodel.h"
#include "nodalaveragingrecoverymodel.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "internalstatetype.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <array>
#include <filesystem>
#include <fstream>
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

std::unique_ptr< Model > solveDeck(const std::string &name, const std::string &records);

/**
 * Solves the patch of the element type: "planestress2d", "quad1planestrain" (4-node quadrilaterals) or "qtrplstr"
 * (6-node triangles, two per cell).
 */
std::unique_ptr< Model > solvePatch(const std::string &element, double a, double b, const std::string &extra = "",
                                  bool mixed = false)
{
    const bool quadratic = element == "qtrplstr";
    const int n = quadratic ? 5 : 3; // nodes per side
    const double h = 1. / ( n - 1 );
    auto node = [n] (int i, int j) { return 1 + i + n * j; };
    std::ostringstream f;
    f.precision(17);
    f << "nodal averaging\nLinearStatic nsteps 1\ndomain " << ( element == "quad1planestrain" ? "PlaneStrain" : "2dPlaneStress" )
      << "\nOutputManager\n";
    std::ostringstream els;
    int ne = 0;
    if ( quadratic ) {
        for ( int cj = 0; cj < 2; cj++ ) {
            for ( int ci = 0; ci < 2; ci++ ) {
                int i = 2 * ci, j = 2 * cj;
                els << "qtrplstr " << ++ne << " nodes 6 " << node(i, j) << " " << node(i + 2, j) << " " << node(i + 2, j + 2) << " "
                    << node(i + 1, j) << " " << node(i + 2, j + 1) << " " << node(i + 1, j + 1) << "\n";
                els << "qtrplstr " << ++ne << " nodes 6 " << node(i, j) << " " << node(i + 2, j + 2) << " " << node(i, j + 2) << " "
                    << node(i + 1, j + 1) << " " << node(i + 1, j + 2) << " " << node(i, j + 1) << "\n";
            }
        }
    } else {
        for ( int j = 0; j < 2; j++ ) {
            for ( int i = 0; i < 2; i++ ) {
                if ( mixed && i == 1 && j == 1 ) {
                    els << "trplanestress2d " << ++ne << " nodes 3 " << node(i, j) << " " << node(i + 1, j) << " " << node(i + 1, j + 1)
                        << "\n";
                    els << "trplanestress2d " << ++ne << " nodes 3 " << node(i, j) << " " << node(i + 1, j + 1) << " " << node(i, j + 1)
                        << "\n";
                    continue;
                }
                els << element << " " << ++ne << " nodes 4 " << node(i, j) << " " << node(i + 1, j) << " " << node(i + 1, j + 1)
                    << " " << node(i, j + 1) << extra << "\n";
            }
        }
    }
    const int nn = n * n;
    f << "ndofman " << nn << " nelem " << ne << " ncrosssect 1 nmat 1 nbc " << nn << " nic 0 nltf 1 nset " << nn + 1 << "\n";
    std::ostringstream bcs, sets;
    for ( int j = 0; j < n; j++ ) {
        for ( int i = 0; i < n; i++ ) {
            const double x = h * i, y = h * j;
            const int k = node(i, j);
            f << "node " << k << " coords 3 " << x << " " << y << " 0.\n";
            bcs << "BoundaryCondition " << k << " loadTimeFunction 1 dofs 2 1 2 values 2 " << a * x + b * x * y << " 0. set "
                << k + 1 << "\n";
            sets << "Set " << k + 1 << " nodes 1 " << k << "\n";
        }
    }
    f << els.str() << "SimpleCS 1 thick 1.0 material 1 set 1\nIsoLE 1 d 0. E " << E << " n 0. tAlpha 0.\n" << bcs.str()
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 " << ne << ")}\n" << sets.str();

    return solveDeck(element + ( mixed ? "_mixed" : "" ) + ( extra.empty() ? "" : "_nip1" ), f.str() );
}

/// Writes the deck (records after the output file name), solves it and returns the model.
std::unique_ptr< Model > solveDeck(const std::string &name, const std::string &records)
{
    auto m = std::make_unique< Model >();
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_nodalaveraging_" + name + "_" + std::to_string(processTag);
    m->in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m->out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m->in);
        file << m->out.string() << "\n" << records;
    }
    OOFEMTXTDataReader dr(m->in.string() );
    m->problem = InstanciateProblem(dr, _processor, 0);
    m->problem->checkProblemConsistency();
    m->problem->init();
    m->problem->solveYourself();
    return m;
}

/// The nodal averaging of the variable over all elements of the model.
std::unique_ptr< NodalRecoveryModel > recoverAll(const Model &m, InternalStateType type)
{
    Set region(0, m.domain() );
    IntArray elements;
    elements.enumerate(m.domain()->giveNumberOfElements() );
    region.setElementList(elements);
    auto nrm = GiveClassFactory().createNodalRecoveryModel(NodalRecoveryModel::NRM_NodalAveraging, m.domain() );
    REQUIRE(nrm);
    REQUIRE_NOTHROW(nrm->recoverValues(region, type, m.problem->giveCurrentStep() ) );
    return nrm;
}

/// A 2x2 patch of axisymmetric quadrilaterals ("l4axisymm" or "q4axisymm") over r in [1, 2], z in [0, 1] with
/// u_r = a r, u_z = c z prescribed at all nodes: a constant strain and stress.
std::unique_ptr< Model > solveAxisymmetric(const std::string &element, double a, double c)
{
    const bool quadratic = element == "q4axisymm";
    const int n = quadratic ? 5 : 3;
    const double h = 1. / ( n - 1 );
    auto node = [n] (int i, int j) { return 1 + i + n * j; };
    std::ostringstream f, els, bcs, sets;
    f.precision(17);
    int ne = 0;
    for ( int cj = 0; cj < 2; cj++ ) {
        for ( int ci = 0; ci < 2; ci++ ) {
            if ( quadratic ) {
                int i = 2 * ci, j = 2 * cj;
                els << "q4axisymm " << ++ne << " nodes 8 " << node(i, j) << " " << node(i + 2, j) << " " << node(i + 2, j + 2) << " "
                    << node(i, j + 2) << " " << node(i + 1, j) << " " << node(i + 2, j + 1) << " " << node(i + 1, j + 2) << " "
                    << node(i, j + 1) << "\n";
            } else {
                els << "l4axisymm " << ++ne << " nodes 4 " << node(ci, cj) << " " << node(ci + 1, cj) << " " << node(ci + 1, cj + 1)
                    << " " << node(ci, cj + 1) << "\n";
            }
        }
    }
    // the nodes used by the elements (the cell centres of the quadratic patch are not)
    std::vector< bool >used(n * n + 1, !quadratic);
    if ( quadratic ) {
        for ( int j = 0; j < n; j++ ) {
            for ( int i = 0; i < n; i++ ) {
                used [ node(i, j) ] = !( i % 2 == 1 && j % 2 == 1 );
            }
        }
    }
    int nn = 0;
    std::ostringstream nodes;
    std::vector< int >renum(n * n + 1, 0);
    for ( int j = 0; j < n; j++ ) {
        for ( int i = 0; i < n; i++ ) {
            if ( used [ node(i, j) ] ) {
                renum [ node(i, j) ] = ++nn;
            }
        }
    }
    for ( int j = 0; j < n; j++ ) {
        for ( int i = 0; i < n; i++ ) {
            const int k = renum [ node(i, j) ];
            if ( !k ) {
                continue;
            }
            const double r = 1. + h * i, z = h * j;
            nodes << "node " << k << " coords 3 " << r << " " << z << " 0.\n";
            bcs << "BoundaryCondition " << k << " loadTimeFunction 1 dofs 2 1 2 values 2 " << a * r << " " << c * z << " set "
                << k + 1 << "\n";
            sets << "Set " << k + 1 << " nodes 1 " << k << "\n";
        }
    }
    // renumber the element nodes
    std::string e = els.str(), out;
    std::istringstream es(e);
    std::string line;
    while ( std::getline(es, line) ) {
        std::istringstream ls(line);
        std::string name, w;
        int num, cnt;
        ls >> name >> num >> w >> cnt;
        out += name + " " + std::to_string(num) + " nodes " + std::to_string(cnt);
        for ( int k = 0; k < cnt; k++ ) {
            int id;
            ls >> id;
            out += " " + std::to_string(renum [ id ]);
        }
        out += "\n";
    }
    f << "axisymmetric\nLinearStatic nsteps 1\ndomain 3dAxisymm\nOutputManager\n";
    f << "ndofman " << nn << " nelem " << ne << " ncrosssect 1 nmat 1 nbc " << nn << " nic 0 nltf 1 nset " << nn + 1 << "\n";
    f << nodes.str() << out << "SimpleCS 1 thick 1.0 material 1 set 1\nIsoLE 1 d 0. E " << E << " n 0. tAlpha 0.\n" << bcs.str()
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 " << ne << ")}\n" << sets.str();
    return solveDeck(element, f.str() );
}

/// Heat transfer: two brick1ht (a 1 x 1 x 2 column) or six tetrah1ht (nip 4) of a unit cube, all nodes prescribed by
/// the linear temperature T = 1 + 2 x + 3 y + 4 z.
std::unique_ptr< Model > solveHeat(const std::string &element)
{
    auto T = [] (double x, double y, double z) { return 1. + 2. * x + 3. * y + 4. * z; };
    std::ostringstream f, nodes, els, bcs, sets;
    f.precision(17);
    std::vector< std::array< double, 3 > >xyz;
    if ( element == "brick1ht" ) {
        for ( int k = 0; k <= 2; k++ ) {
            for ( int j = 0; j <= 1; j++ ) {
                for ( int i = 0; i <= 1; i++ ) {
                    xyz.push_back({ ( double ) i, ( double ) j, 0.5 * k });
                }
            }
        }
        auto id = [] (int i, int j, int k) { return 1 + i + 2 * j + 4 * k; };
        for ( int k = 0; k < 2; k++ ) {
            els << "brick1ht " << k + 1 << " nodes 8 " << id(0, 0, k) << " " << id(1, 0, k) << " " << id(1, 1, k) << " "
                << id(0, 1, k) << " " << id(0, 0, k + 1) << " " << id(1, 0, k + 1) << " " << id(1, 1, k + 1) << " " << id(0, 1, k + 1) << "\n";
        }
    } else {
        // the cube split into six tetrahedra around the diagonal from node 1 (0,0,0) to node 8 (1,1,1)
        for ( int k = 0; k <= 1; k++ ) {
            for ( int j = 0; j <= 1; j++ ) {
                for ( int i = 0; i <= 1; i++ ) {
                    xyz.push_back({ ( double ) i, ( double ) j, ( double ) k });
                }
            }
        }
        const int tets [ 6 ] [ 4 ] = { { 1, 2, 4, 8 }, { 1, 4, 3, 8 }, { 1, 3, 7, 8 }, { 1, 7, 5, 8 }, { 1, 5, 6, 8 }, { 1, 6, 2, 8 } };
        for ( int e = 0; e < 6; e++ ) {
            // the node order of each tetrahedron gives a positive volume for FEI3dTetLin
            els << "tetrah1ht " << e + 1 << " nodes 4 " << tets [ e ] [ 0 ] << " " << tets [ e ] [ 1 ] << " " << tets [ e ] [ 2 ] << " "
                << tets [ e ] [ 3 ] << " nip 4\n";
        }
    }
    const int nn = ( int ) xyz.size(), ne = element == "brick1ht" ? 2 : 6;
    for ( int k = 0; k < nn; k++ ) {
        nodes << "node " << k + 1 << " coords 3 " << xyz [ k ] [ 0 ] << " " << xyz [ k ] [ 1 ] << " " << xyz [ k ] [ 2 ] << "\n";
        bcs << "BoundaryCondition " << k + 1 << " loadTimeFunction 1 dofs 1 10 values 1 " << T(xyz [ k ] [ 0 ], xyz [ k ] [ 1 ], xyz [ k ] [ 2 ])
            << " set " << k + 2 << "\n";
        sets << "Set " << k + 2 << " nodes 1 " << k + 1 << "\n";
    }
    f << "heat\nStationaryProblem nsteps 1\ndomain HeatTransfer\nOutputManager\n";
    f << "ndofman " << nn << " nelem " << ne << " ncrosssect 1 nmat 1 nbc " << nn << " nic 0 nltf 1 nset " << nn + 1 << "\n";
    f << nodes.str() << els.str() << "SimpleTransportCS 1 mat 1 set 1\nIsoHeat 1 d 1. k 1. c 1.\n" << bcs.str()
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 " << ne << ")}\n" << sets.str();
    return solveDeck(element, f.str() );
}

/// Recovers the stress over all elements by nodal averaging and compares it with the exact field at every node
/// (the shear with the element centers if centerShear, see the file description).
void checkExact(const Model &m, double a, double b, bool centerShear = false)
{
    Set region(0, m.domain() );
    IntArray elements;
    elements.enumerate(m.domain()->giveNumberOfElements() );
    region.setElementList(elements);
    auto nrm = GiveClassFactory().createNodalRecoveryModel(NodalRecoveryModel::NRM_NodalAveraging, m.domain() );
    REQUIRE(nrm);
    REQUIRE(nrm->recoverValues(region, IST_StressTensor, m.problem->giveCurrentStep() ) );
    for ( int n = 1; n <= m.domain()->giveNumberOfDofManagers(); n++ ) {
        const FloatArray *val;
        INFO("node " << n);
        REQUIRE(nrm->giveNodalVector(val, n) );
        const double x = m.domain()->giveNode(n)->giveCoordinate(1), y = m.domain()->giveNode(n)->giveCoordinate(2);
        // the stress in the Voigt order of the element (xx, yy, [zz,] xy last)
        const int nc = val->giveSize();
        REQUIRE(nc >= 3);
        CHECK_THAT(val->at(1), WithinAbs(E * ( a + b * y ), 1.e-9) );
        double xs = x;
        if ( centerShear ) {
            // the average of the x of the centers of the elements of the node
            double sum = 0.;
            int count = 0;
            for ( auto &el : m.domain()->giveElements() ) {
                if ( !el->giveDofManArray().contains(n) ) {
                    continue;
                }
                double xc = 0.;
                for ( int k = 1; k <= el->giveNumberOfDofManagers(); k++ ) {
                    xc += el->giveNode(k)->giveCoordinate(1) / el->giveNumberOfDofManagers();
                }
                sum += xc;
                count++;
            }
            xs = sum / count;
        }
        CHECK_THAT(val->at(nc), WithinAbs(0.5 * E * b * xs, 1.e-9) );
        for ( int k = 2; k < nc; k++ ) {
            CHECK_THAT(val->at(k), WithinAbs(0., 1.e-9) );
        }
    }
}
}

TEST_CASE("nodal averaging of elements without the interface: a constant stress", "[nodalaveraging]")
{
    for ( const char *element : { "planestress2d", "quad1planestrain", "qtrplstr" } ) {
        INFO(element);
        auto m = solvePatch(element, 1.e-3, 0.);
        checkExact(*m, 1.e-3, 0.);
    }
}

TEST_CASE("nodal averaging of elements without the interface: a linear stress", "[nodalaveraging]")
{
    for ( const char *element : { "planestress2d", "quad1planestrain", "qtrplstr" } ) {
        INFO(element);
        auto m = solvePatch(element, 1.e-3, 2.e-3);
        checkExact(*m, 1.e-3, 2.e-3, std::string(element) == "planestress2d");
    }
}

TEST_CASE("nodal averaging of a variable no element provides", "[nodalaveraging]")
{
    auto m = solvePatch("planestress2d", 1.e-3, 0.);
    Set region(0, m->domain() );
    IntArray elements;
    elements.enumerate(m->domain()->giveNumberOfElements() );
    region.setElementList(elements);
    auto nrm = GiveClassFactory().createNodalRecoveryModel(NodalRecoveryModel::NRM_NodalAveraging, m->domain() );
    REQUIRE_NOTHROW(nrm->recoverValues(region, IST_MoistureContent, m->problem->giveCurrentStep() ) );
    const FloatArray *val;
    CHECK_FALSE(nrm->giveNodalVector(val, 1) );
}

TEST_CASE("nodal averaging of axisymmetric elements without the interface: a constant stress", "[nodalaveraging]")
{
    for ( const char *element : { "l4axisymm", "q4axisymm" } ) {
        INFO(element);
        auto m = solveAxisymmetric(element, 1.e-3, 2.e-3);
        // the constant stress of the integration points
        FloatArray exact;
        Element *el = m->domain()->giveElement(1);
        el->giveIPValue(exact, el->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0), IST_StressTensor, m->problem->giveCurrentStep() );
        REQUIRE(exact.giveSize() > 0);
        CHECK_THAT(exact.at(1), WithinAbs(E * 1.e-3, 1.e-9) );
        auto nrm = recoverAll(*m, IST_StressTensor);
        for ( int n = 1; n <= m->domain()->giveNumberOfDofManagers(); n++ ) {
            const FloatArray *val;
            INFO("node " << n);
            REQUIRE(nrm->giveNodalVector(val, n) );
            REQUIRE(val->giveSize() == exact.giveSize() );
            for ( int k = 1; k <= exact.giveSize(); k++ ) {
                CHECK_THAT(val->at(k), WithinAbs(exact.at(k), 1.e-9) );
            }
        }
    }
}

TEST_CASE("nodal averaging of 3D elements without the interface: a linear temperature", "[nodalaveraging]")
{
    for ( const char *element : { "brick1ht", "tetrah1ht" } ) {
        INFO(element);
        auto m = solveHeat(element);
        auto nrm = recoverAll(*m, IST_Temperature);
        for ( int n = 1; n <= m->domain()->giveNumberOfDofManagers(); n++ ) {
            const FloatArray *val;
            INFO("node " << n);
            REQUIRE(nrm->giveNodalVector(val, n) );
            const auto &c = m->domain()->giveNode(n)->giveCoordinates();
            CHECK_THAT(val->at(1), WithinAbs(1. + 2. * c.at(1) + 3. * c.at(2) + 4. * c.at(3), 1.e-9) );
        }
    }
}

TEST_CASE("nodal averaging with one integration point: the average of the element values", "[nodalaveraging]")
{
    // planestress2d with one point: the fit is the constant value of the element, a node gets the average over its
    // elements
    auto m = solvePatch("planestress2d", 1.e-3, 2.e-3, " nip 1");
    auto nrm = recoverAll(*m, IST_StressTensor);
    for ( int n = 1; n <= m->domain()->giveNumberOfDofManagers(); n++ ) {
        FloatArray sum;
        int count = 0;
        for ( auto &el : m->domain()->giveElements() ) {
            if ( !el->giveDofManArray().contains(n) ) {
                continue;
            }
            FloatArray v;
            el->giveIPValue(v, el->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0), IST_StressTensor, m->problem->giveCurrentStep() );
            sum.add(v);
            count++;
        }
        sum.times(1. / count);
        const FloatArray *val;
        INFO("node " << n);
        REQUIRE(nrm->giveNodalVector(val, n) );
        for ( int k = 1; k <= sum.giveSize(); k++ ) {
            CHECK_THAT(val->at(k), WithinAbs(sum.at(k), 1.e-9) );
        }
    }
}

TEST_CASE("nodal averaging over elements with and without the interface", "[nodalaveraging]")
{
    // the patch of planestress2d with its upper right cell split into two trplanestress2d (which have the interface)
    auto m = solvePatch("planestress2d", 1.e-3, 0., "", true);
    auto nrm = recoverAll(*m, IST_StressTensor);
    for ( int n = 1; n <= m->domain()->giveNumberOfDofManagers(); n++ ) {
        const FloatArray *val;
        INFO("node " << n);
        REQUIRE(nrm->giveNodalVector(val, n) );
        CHECK_THAT(val->at(1), WithinAbs(E * 1.e-3, 1.e-9) );
        for ( int k = 2; k <= val->giveSize(); k++ ) {
            CHECK_THAT(val->at(k), WithinAbs(0., 1.e-9) );
        }
    }
}

TEST_CASE("nodal averaging ignores line elements in 2D", "[nodalaveraging]")
{
    // beam2d is not a continuum element (its natural coordinate does not span the plane): ignored, no failure
    std::ostringstream f;
    f << "beams\nLinearStatic nsteps 1\ndomain 2dBeam\nOutputManager\n"
         "ndofman 3 nelem 2 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n"
         "node 1 coords 3 0. 0. 0. bc 3 1 1 1\nnode 2 coords 3 1. 0. 0.\nnode 3 coords 3 2. 0. 0.\n"
         "beam2d 1 nodes 2 1 2\nbeam2d 2 nodes 2 2 3\n"
         "SimpleCS 1 area 1. Iy 1. beamshearcoeff 1.e18 material 1 set 1\nIsoLE 1 d 0. E 1000. n 0.2 tAlpha 0.\n"
         "BoundaryCondition 1 loadTimeFunction 1 dofs 3 1 3 5 values 3 0. 0. 0. set 2\n"
         "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 2)}\nSet 2 nodes 1 1\n";
    auto m = solveDeck("beam2d", f.str() );
    auto nrm = recoverAll(*m, IST_BeamForceMomentTensor);
    const FloatArray *val;
    CHECK_FALSE(nrm->giveNodalVector(val, 2) );
}
