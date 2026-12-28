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
 * Unit tests of ZZNodalRecoveryModel, lumped (stype 1) and consistent (stype 3), on quadratic elements.
 *
 * The models are loaded by prescribing the displacement field
 *   u = a x + b x y,  v = -b x^2 / 2,  w = 0,
 * which with E = 1000 and nu = 0 gives the exact solution sxx = E (a + b y), all other stresses zero, without
 * body force. The field lies in the space of the quadratic elements, so the integration point stresses are exact.
 *  - Two 2x2 square patches, of 8-node quadrilaterals and of 6-node triangles, prescribed on the boundary.
 *    A constant stress (b = 0) must be reproduced by both projections; row-sum lumping gave zero (6-node
 *    triangle) or negative (8-node quadrilateral) weights at the corners, the lumped projection now uses HRZ.
 *    For a linear stress (a = 0) the consistent projection must be exact, and the lumped one, a positive
 *    weighted average, must stay within the range of the integration point values around each node.
 *  - A single 15-node wedge and a single MITC4 shell under a constant stress, with all dofs prescribed except
 *    one whose boundary traction vanishes (so the exact field is still the finite element solution). The
 *    consistent wedge matrix needs the interpolation order 2 of FEI3dWedgeQuad; the shell is integrated through
 *    the thickness and contributes its lumped matrix to the consistent projection.
 *  - A variable that no element provides must not fail.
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
#include "intarray.h"
#include "nodalrecoverymodel.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "internalstatetype.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <set>
#include <sstream>
#include <string>

using namespace oofem;
using Catch::Matchers::WithinAbs;

namespace {
const double E = 1000.;
const auto lumped = NodalRecoveryModel::NRM_ZienkiewiczZhu;
const auto consistent = NodalRecoveryModel::NRM_ZienkiewiczZhuConsistent;

/// Prescribed displacement field and its exact stress sxx.
struct ImposedField {
    double a, b;
    double u(double x, double y) const { return a * x + b * x * y; }
    double v(double x) const { return -0.5 * b * x * x; }
    double sxx(double y) const { return E * ( a + b * y ); }
};

/// A solved model; its input and output files are removed with it.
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

/// Writes the input records (everything after the output file name) and solves the problem.
std::unique_ptr< Model > solve(const std::string &name, const std::string &records)
{
    auto m = std::make_unique< Model >();
    auto dir = std::filesystem::temp_directory_path();
    m->in = dir / ( name + ".in" );
    m->out = dir / ( name + ".out" );
    {
        std::ofstream f(m->in);
        f << m->out.string() << "\n" << records;
    }
    OOFEMTXTDataReader dr(m->in.string() );
    m->problem = InstanciateProblem(dr, _processor, 0);
    m->problem->checkProblemConsistency();
    m->problem->init();
    m->problem->solveYourself();
    return m;
}

/// Grid node of a patch: 5 x 5 nodes with spacing 0.5; the second patch is shifted by 3 in x.
int gridNode(int patch, int i, int j) { return 1 + 25 * patch + i + 5 * j; }

/// Elements 1-4 are QPlaneStress2d, elements 5-12 QTrPlaneStress2d.
std::unique_ptr< Model > solvePatches(const std::string &name, const ImposedField &fld)
{
    std::ostringstream f;
    f.precision(17);
    f << "ZZ recovery on quadratic elements\nLinearStatic nsteps 1\ndomain 2dPlaneStress\nOutputManager\n";

    // nodes that are not prescribed: those inside the patches (the cell centres of the quadrilateral
    // patch are not used by any element and are prescribed as well)
    std::set< int >freeNodes = { gridNode(0, 2, 2), gridNode(0, 2, 1), gridNode(0, 1, 2), gridNode(0, 3, 2), gridNode(0, 2, 3) };
    for ( int i = 1; i <= 3; i++ ) {
        for ( int j = 1; j <= 3; j++ ) {
            freeNodes.insert(gridNode(1, i, j) );
        }
    }
    int nbc = 50 - ( int ) freeNodes.size();
    f << "ndofman 50 nelem 12 ncrosssect 1 nmat 1 nbc " << nbc << " nic 0 nltf 1 nset " << nbc + 1 << "\n";
    for ( int patch = 0; patch < 2; patch++ ) {
        for ( int j = 0; j <= 4; j++ ) {
            for ( int i = 0; i <= 4; i++ ) {
                f << "Node " << gridNode(patch, i, j) << " coords 3 " << 3. * patch + 0.5 * i << " " << 0.5 * j << " 0.\n";
            }
        }
    }
    int e = 1;
    for ( int cj = 0; cj < 2; cj++ ) {
        for ( int ci = 0; ci < 2; ci++ ) {
            int i = 2 * ci, j = 2 * cj;
            f << "qplanestress2d " << e++ << " nodes 8 " << gridNode(0, i, j) << " " << gridNode(0, i + 2, j) << " "
              << gridNode(0, i + 2, j + 2) << " " << gridNode(0, i, j + 2) << " " << gridNode(0, i + 1, j) << " "
              << gridNode(0, i + 2, j + 1) << " " << gridNode(0, i + 1, j + 2) << " " << gridNode(0, i, j + 1) << "\n";
        }
    }
    for ( int cj = 0; cj < 2; cj++ ) {
        for ( int ci = 0; ci < 2; ci++ ) {
            int i = 2 * ci, j = 2 * cj;
            f << "qtrplstr " << e++ << " nodes 6 " << gridNode(1, i, j) << " " << gridNode(1, i + 2, j) << " "
              << gridNode(1, i + 2, j + 2) << " " << gridNode(1, i + 1, j) << " " << gridNode(1, i + 2, j + 1) << " "
              << gridNode(1, i + 1, j + 1) << "\n";
            f << "qtrplstr " << e++ << " nodes 6 " << gridNode(1, i, j) << " " << gridNode(1, i + 2, j + 2) << " "
              << gridNode(1, i, j + 2) << " " << gridNode(1, i + 1, j + 1) << " " << gridNode(1, i + 1, j + 2) << " "
              << gridNode(1, i, j + 1) << "\n";
        }
    }
    f << "SimpleCS 1 thick 1.0 material 1 set 1\n";
    f << "IsoLE 1 d 0. E " << E << " n 0. tAlpha 0.\n";
    std::ostringstream sets;
    int bc = 1;
    for ( int patch = 0; patch < 2; patch++ ) {
        for ( int j = 0; j <= 4; j++ ) {
            for ( int i = 0; i <= 4; i++ ) {
                if ( freeNodes.count(gridNode(patch, i, j) ) ) {
                    continue;
                }
                double x = 3. * patch + 0.5 * i, y = 0.5 * j;
                f << "BoundaryCondition " << bc << " loadTimeFunction 1 dofs 2 1 2 values 2 " << fld.u(x, y) << " "
                  << fld.v(x) << " set " << bc + 1 << "\n";
                sets << "Set " << bc + 1 << " nodes 1 " << gridNode(patch, i, j) << "\n";
                bc++;
            }
        }
    }
    f << "ConstantFunction 1 f(t) 1.0\nSet 1 elementranges {(1 12)}\n" << sets.str();
    return solve(name, f.str() );
}

/**
 * One QWedge element (geometry of the regression test qwedge_01). All dofs are prescribed except w of
 * node 14, a mid-side node of the side faces, where the traction of the field has no z component.
 */
std::unique_ptr< Model > solveWedge(const std::string &name, const ImposedField &fld)
{
    const double xyz[ 15 ][ 3 ] = {
        { 0, 0, 0 }, { 2, -2, 0 }, { 4, 0, 0 }, { 0, 0, 6 }, { 2, -2, 6 }, { 4, 0, 6 }, { 1, -1, 0 }, { 3, -1, 0 },
        { 2, 0, 0 }, { 1, -1, 6 }, { 3, -1, 6 }, { 2, 0, 6 }, { 0, 0, 3 }, { 2, -2, 3 }, { 4, 0, 3 }
    };
    std::ostringstream f, sets;
    f.precision(17);
    f << "ZZ recovery on a quadratic wedge\nLinearStatic nsteps 1\ndomain 3d\nOutputManager\n";
    f << "ndofman 15 nelem 1 ncrosssect 1 nmat 1 nbc 15 nic 0 nltf 1 nset 16\n";
    for ( int i = 0; i < 15; i++ ) {
        f << "Node " << i + 1 << " coords 3 " << xyz [ i ] [ 0 ] << " " << xyz [ i ] [ 1 ] << " " << xyz [ i ] [ 2 ] << "\n";
    }
    f << "qwedge 1 nodes 15 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15\n";
    f << "SimpleCS 1 material 1 set 1\nIsoLE 1 d 0. E " << E << " n 0. tAlpha 0.\n";
    for ( int i = 0; i < 15; i++ ) {
        double x = xyz [ i ] [ 0 ], y = xyz [ i ] [ 1 ];
        if ( i + 1 == 14 ) {
            f << "BoundaryCondition " << i + 1 << " loadTimeFunction 1 dofs 2 1 2 values 2 " << fld.u(x, y) << " " << fld.v(x);
        } else {
            f << "BoundaryCondition " << i + 1 << " loadTimeFunction 1 dofs 3 1 2 3 values 3 " << fld.u(x, y) << " " << fld.v(x) << " 0.";
        }
        f << " set " << i + 2 << "\n";
        sets << "Set " << i + 2 << " nodes 1 " << i + 1 << "\n";
    }
    f << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\n" << sets.str();
    return solve(name, f.str() );
}

/// One MITC4 shell in the xy plane under membrane stretch; all dofs prescribed except w of node 4.
std::unique_ptr< Model > solveShell(const std::string &name, const ImposedField &fld)
{
    const double xy[ 4 ][ 2 ] = { { 0, 0 }, { 2, 0 }, { 2, 1 }, { 0, 1 } };
    std::ostringstream f, sets;
    f.precision(17);
    f << "ZZ recovery on a MITC4 shell\nLinearStatic nsteps 1\ndomain 3dshell\nOutputManager\n";
    f << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 4 nic 0 nltf 1 nset 5\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "Node " << i + 1 << " coords 3 " << xy [ i ] [ 0 ] << " " << xy [ i ] [ 1 ] << " 0.\n";
    }
    f << "mitc4shell 1 nodes 4 1 2 3 4\n";
    f << "SimpleCS 1 thick 0.1 material 1 set 1 drillType 1 relDrillStiffness 0.01\n";
    f << "IsoLE 1 d 0. E " << E << " n 0. tAlpha 0.\n";
    for ( int i = 0; i < 4; i++ ) {
        double x = xy [ i ] [ 0 ], y = xy [ i ] [ 1 ];
        if ( i + 1 == 4 ) {
            f << "BoundaryCondition " << i + 1 << " loadTimeFunction 1 dofs 5 1 2 4 5 6 values 5 " << fld.u(x, y) << " "
              << fld.v(x) << " 0. 0. 0.";
        } else {
            f << "BoundaryCondition " << i + 1 << " loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 " << fld.u(x, y) << " "
              << fld.v(x) << " 0. 0. 0. 0.";
        }
        f << " set " << i + 2 << "\n";
        sets << "Set " << i + 2 << " nodes 1 " << i + 1 << "\n";
    }
    f << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\n" << sets.str();
    return solve(name, f.str() );
}

/// Recovers the stress over the elements and returns the recovery model.
std::unique_ptr< NodalRecoveryModel > recover(const Model &m, NodalRecoveryModel::NodalRecoveryModelType type,
                                             const IntArray &elements, InternalStateType ist = IST_StressTensor)
{
    Set region(0, m.domain() );
    region.setElementList(elements);
    auto nrm = GiveClassFactory().createNodalRecoveryModel(type, m.domain() );
    REQUIRE(nrm);
    REQUIRE(nrm->recoverValues(region, ist, m.problem->giveCurrentStep() ) );
    return nrm;
}

/// Nodes of the elements.
std::set< int > nodesOf(const Model &m, const IntArray &elements)
{
    std::set< int >nodes;
    for ( int e : elements ) {
        for ( int n : m.domain()->giveElement(e)->giveDofManArray() ) {
            nodes.insert(n);
        }
    }
    return nodes;
}

/// Compares the recovered stress at the nodes of the elements with sxx of the field, other components zero.
void checkExact(const Model &m, NodalRecoveryModel::NodalRecoveryModelType type, const IntArray &elements, const ImposedField &fld)
{
    auto nrm = recover(m, type, elements);
    for ( int n : nodesOf(m, elements) ) {
        const FloatArray *val;
        INFO("recovery type " << ( int ) type << ", node " << n);
        REQUIRE(nrm->giveNodalVector(val, n) );
        double y = m.domain()->giveNode(n)->giveCoordinate(2);
        CHECK_THAT(val->at(1), WithinAbs(fld.sxx(y), 1.e-8) );
        for ( int k = 2; k <= val->giveSize(); k++ ) {
            CHECK_THAT(val->at(k), WithinAbs(0., 1.e-8) );
        }
    }
}

const IntArray quads = { 1, 2, 3, 4 };
const IntArray triangles = { 5, 6, 7, 8, 9, 10, 11, 12 };
}

TEST_CASE("ZZ recovery reproduces a constant stress on quadratic elements", "[zzrecovery]")
{
    const ImposedField fld { 1.e-3, 0. };
    auto m = solvePatches("test_zzrecovery_constant", fld);
    for ( auto type : { lumped, consistent } ) {
        checkExact(*m, type, quads, fld);
        checkExact(*m, type, triangles, fld);
    }
}

TEST_CASE("Consistent ZZ projection reproduces a linear stress on quadratic elements", "[zzrecovery]")
{
    const ImposedField fld { 0., 1.e-3 };
    auto m = solvePatches("test_zzrecovery_linear", fld);
    checkExact(*m, consistent, quads, fld);
    checkExact(*m, consistent, triangles, fld);
}

TEST_CASE("Lumped ZZ recovery stays within the integration point values on quadratic elements", "[zzrecovery]")
{
    const ImposedField fld { 0., 1.e-3 };
    auto m = solvePatches("test_zzrecovery_range", fld);
    for ( const IntArray &elements : { quads, triangles } ) {
        auto nrm = recover(*m, lumped, elements);
        for ( int n : nodesOf(*m, elements) ) {
            // range of sxx over the integration points of the elements sharing the node
            double lo = 1.e30, hi = -1.e30;
            for ( int e : elements ) {
                Element *el = m->domain()->giveElement(e);
                if ( !el->giveDofManArray().contains(n) ) {
                    continue;
                }
                for ( GaussPoint *gp : *el->giveDefaultIntegrationRulePtr() ) {
                    FloatArray s;
                    el->giveIPValue(s, gp, IST_StressTensor, m->problem->giveCurrentStep() );
                    lo = std::min(lo, s.at(1) );
                    hi = std::max(hi, s.at(1) );
                }
            }
            const FloatArray *val;
            INFO("node " << n << ", integration point range [" << lo << ", " << hi << "]");
            REQUIRE(nrm->giveNodalVector(val, n) );
            CHECK(val->at(1) >= lo - 1.e-9);
            CHECK(val->at(1) <= hi + 1.e-9);
        }
    }
}

TEST_CASE("ZZ recovery on a quadratic wedge", "[zzrecovery]")
{
    // Only a constant stress: the default 9-point rule of QWedge (3-point triangle rule) integrates the
    // right-hand side int N_i sigma exactly only for a constant sigma.
    const IntArray wedge = { 1 };
    const ImposedField constant { 1.e-3, 0. };
    auto m = solveWedge("test_zzrecovery_wedge", constant);
    checkExact(*m, lumped, wedge, constant);
    checkExact(*m, consistent, wedge, constant);
}

TEST_CASE("ZZ recovery on a shell integrated through the thickness", "[zzrecovery]")
{
    const IntArray shell = { 1 };
    const ImposedField constant { 1.e-3, 0. };
    auto m = solveShell("test_zzrecovery_shell", constant);
    checkExact(*m, lumped, shell, constant);
    checkExact(*m, consistent, shell, constant);
}

TEST_CASE("ZZ recovery of a variable no element provides", "[zzrecovery]")
{
    auto m = solvePatches("test_zzrecovery_none", ImposedField { 1.e-3, 0. });
    for ( auto type : { lumped, consistent } ) {
        Set region(0, m->domain() );
        region.setElementList(quads);
        auto nrm = GiveClassFactory().createNodalRecoveryModel(type, m->domain() );
        REQUIRE_NOTHROW(nrm->recoverValues(region, IST_MoistureContent, m->problem->giveCurrentStep() ) );
        const FloatArray *val;
        CHECK_FALSE(nrm->giveNodalVector(val, gridNode(0, 0, 0) ) );
    }
}
