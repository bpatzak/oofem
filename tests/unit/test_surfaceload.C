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
 * Unit tests of StructuralElement::computeBoundarySurfaceLoadVector for the shells in 3D: a surface load given in
 * global coordinates (formulation FT_Global) is evaluated at the point of the integration point in 3D. The boundary
 * mapping of a 2D interpolation is that of an edge, in x, y only, so the load got a point on an edge with z = 0.
 * The test load is the global z coordinate of the point, in the global z direction, on inclined elements: the load
 * vector is the exact consistent one, int N_i z dA (A/12 (2 z_i + z_j + z_k) for the triangle, A/36 (4 z_i +
 * 2 z_adjacent + z_opposite) for the parallelogram).
 */
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "node.h"
#include "timestep.h"
#include "floatarray.h"
#include "intarray.h"
#include "boundaryload.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <array>
#include <cmath>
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
/// The global z coordinate of the point as a force per unit area in z (six components: forces and moments).
class ZSurfaceLoad : public SurfaceLoad
{
public:
    ZSurfaceLoad(int n, Domain *d) : SurfaceLoad(n, d) { }
    void computeValueAt(FloatArray &answer, TimeStep *tStep, const FloatArray &coords, ValueModeType mode) override
    {
        answer = FloatArray::fromIniList({ 0., 0., coords.at(3), 0., 0., 0. });
    }
    int giveApproxOrder() override { return 1; }
    FormulationType giveFormulationType() override { return FT_Global; }
    bcGeomType giveBCGeoType() const override { return SurfaceLoadBGT; }
    const char *giveClassName() const override { return "ZSurfaceLoad"; }
    const char *giveInputRecordName() const override { return "zsurfaceload"; }

protected:
    void computeNArray(FloatArray &answer, const FloatArray &coords) const override { answer.clear(); }
};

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
};

/// Element `keyword` with the nodes `coords` (3 or 4), all DOFs fixed, solved for the time step.
std::unique_ptr< Model > solveElement(const std::string &keyword, const std::vector< std::array< double, 3 > > &coords)
{
    std::ostringstream f;
    f.precision(17);
    const int nn = ( int ) coords.size();
    f << "surfaceload\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman " << nn << " nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
    for ( int i = 0; i < nn; i++ ) {
        f << "node " << i + 1 << " coords 3 " << coords [ i ] [ 0 ] << " " << coords [ i ] [ 1 ] << " " << coords [ i ] [ 2 ] << "\n";
    }
    f << keyword << " 1 nodes " << nn;
    for ( int i = 1; i <= nn; i++ ) {
        f << " " << i;
    }
    f << "\nSimpleCS 1 thick 0.01 material 1 set 1 drillstiffness 1.\nIsoLE 1 d 1. E 1000. n 0.2 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes " << nn;
    for ( int i = 1; i <= nn; i++ ) {
        f << " " << i;
    }
    f << "\n";

    auto m = std::make_unique< Model >();
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_surfaceload_" + keyword + "_" + std::to_string(processTag);
    m->in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m->out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m->in);
        file << m->out.string() << "\n" << f.str();
    }
    OOFEMTXTDataReader dr(m->in.string() );
    m->problem = InstanciateProblem(dr, _processor, 0);
    m->problem->checkProblemConsistency();
    m->problem->init();
    m->problem->solveYourself();
    return m;
}

/// The nodes rotated by 30 degrees about x and 0.4 about z and shifted, so that z varies over the element.
std::vector< std::array< double, 3 > > incline(const std::vector< std::array< double, 3 > > &pts)
{
    const double c = std::cos(M_PI / 6), s = std::sin(M_PI / 6), cz = std::cos(0.4), sz = std::sin(0.4);
    std::vector< std::array< double, 3 > > answer;
    for ( const auto &p : pts ) {
        const double y = c * p [ 1 ] - s * p [ 2 ], z = s * p [ 1 ] + c * p [ 2 ];
        answer.push_back({ cz * p [ 0 ] - sz * y + 1., sz * p [ 0 ] + cz * y + 2., z + 3. });
    }
    return answer;
}

/// The z components of the surface load vector of element 1 against the exact values.
void checkZLoads(Model &m, const std::vector< double > &exact)
{
    Domain *d = m.problem->giveDomain(1);
    ZSurfaceLoad load(1, d);
    FloatArray f;
    d->giveElement(1)->computeBoundarySurfaceLoadVector(f, & load, 1, ExternalForcesVector, VM_Total, m.problem->giveCurrentStep() );
    REQUIRE(f.giveSize() == 6 * ( int ) exact.size() );
    for ( int i = 0; i < ( int ) exact.size(); i++ ) {
        INFO("node " << i + 1);
        CHECK_THAT(f.at(6 * i + 3), WithinAbs(exact [ i ], 1.e-12) );
        for ( int k : { 1, 2, 4, 5, 6 } ) {
            CHECK_THAT(f.at(6 * i + k), WithinAbs(0., 1.e-12) );
        }
    }
}
}

TEST_CASE("Surface load in global coordinates on an inclined triangular shell", "[surfaceload]")
{
    auto x = incline({ { 0., 0., 0. }, { 1., 0., 0. }, { 0., 1., 0. } });
    auto m = solveElement("tr_shell02", x);
    const double A = 0.5; // a rotation and a translation keep the area
    std::vector< double > exact;
    for ( int i = 0; i < 3; i++ ) {
        exact.push_back(A / 12. * ( 2. * x [ i ] [ 2 ] + x [ ( i + 1 ) % 3 ] [ 2 ] + x [ ( i + 2 ) % 3 ] [ 2 ] ) );
    }
    checkZLoads(*m, exact);
}

TEST_CASE("Surface load in global coordinates on an inclined quadrilateral shell", "[surfaceload]")
{
    auto x = incline({ { 0., 0., 0. }, { 1., 0., 0. }, { 1., 1., 0. }, { 0., 1., 0. } });
    auto m = solveElement("quad1mindlinshell3d", x);
    const double A = 1.;
    std::vector< double > exact;
    for ( int i = 0; i < 4; i++ ) {
        exact.push_back(A / 36. * ( 4. * x [ i ] [ 2 ] + 2. * x [ ( i + 1 ) % 4 ] [ 2 ] + 2. * x [ ( i + 3 ) % 4 ] [ 2 ] + x [ ( i + 2 ) % 4 ] [ 2 ] ) );
    }
    checkZLoads(*m, exact);
}
