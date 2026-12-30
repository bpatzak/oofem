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
 * Unit tests of the stiffness of Quad1Mindlin: with the MITC4 transverse shear (the default, also for the former
 * reducedintegration keyword) and with fullintegration a free element has exactly the three zero energy modes of a
 * plate (w, and the rotations about x and y); the former reducedintegration (the shear at the element center) had two
 * more, spurious ones. A square and a distorted element, thin and moderately thick. The flags are written back by
 * giveInputRecord.
 */
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "timestep.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "dynamicinputrecord.h"
#include "chartype.h"
#include "util.h"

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

/// Builds and solves a model of one quad1mindlin with the given element option (all DOFs fixed in the analysis).
void buildModel(Model &m, const std::string &option, const std::vector< std::array< double, 2 > > &xy, double thick)
{
    std::ostringstream f;
    f.precision(17);
    f << "quad1mindlin\nLinearStatic nsteps 1\ndomain 2dMindlinPlate\nOutputManager\n"
      << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 1 nic 0 nltf 1 nset 2\n";
    for ( int i = 0; i < 4; i++ ) {
        f << "node " << i + 1 << " coords 3 " << xy [ i ] [ 0 ] << " " << xy [ i ] [ 1 ] << " 0.\n";
    }
    f << "quad1mindlin 1 nodes 4 1 2 3 4 " << option << "\nSimpleCS 1 thick " << thick << " material 1 set 1\n"
      << "IsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 3 3 4 5 values 3 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 4 1 2 3 4\n";
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_quad1mindlin_" + std::to_string(processTag) + "_" + std::to_string(++count);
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
}

/// The number of zero eigenvalues of the stiffness of one quad1mindlin.
int zeroModes(const std::string &option, const std::vector< std::array< double, 2 > > &xy, double thick)
{
    Model m;
    buildModel(m, option, xy, thick);
    FloatMatrix K, v;
    FloatArray lambda;
    m.problem->giveDomain(1)->giveElement(1)->giveCharacteristicMatrix(K, TangentStiffnessMatrix, m.problem->giveCurrentStep() );
    K.symmetrized();
    REQUIRE(K.jaco_(lambda, v, 14) );
    double lmax = 0.;
    for ( double l : lambda ) {
        lmax = std::max( lmax, std::fabs(l) );
    }
    int nzero = 0;
    for ( double l : lambda ) {
        if ( std::fabs(l) < 1.e-8 * lmax ) {
            nzero++;
        }
    }
    return nzero;
}

const std::vector< std::array< double, 2 > >square = { { { 0., 0. } }, { { 1., 0. } }, { { 1., 1. } }, { { 0., 1. } } };
const std::vector< std::array< double, 2 > >distorted = { { { 0., 0. } }, { { 1.2, 0.1 } }, { { 1., 0.9 } }, { { 0.1, 1.1 } } };
}

TEST_CASE("Quad1Mindlin: three zero energy modes with the MITC4 shear", "[quad1mindlin]")
{
    for ( const char *option : { "", "reducedintegration" } ) {
        for ( double thick : { 0.01, 0.5 } ) {
            INFO("option '" << option << "', thickness " << thick);
            CHECK(zeroModes(option, square, thick) == 3);
            CHECK(zeroModes(option, distorted, thick) == 3);
        }
    }
}

TEST_CASE("Quad1Mindlin: three zero energy modes with fullintegration", "[quad1mindlin]")
{
    for ( double thick : { 0.01, 0.5 } ) {
        INFO("thickness " << thick);
        CHECK(zeroModes("fullintegration", square, thick) == 3);
        CHECK(zeroModes("fullintegration", distorted, thick) == 3);
    }
}

TEST_CASE("Quad1Mindlin: giveInputRecord writes the integration flags back", "[quad1mindlin]")
{
    for ( const std::string option : { "", "reducedintegration", "fullintegration", "reducedintegration fullintegration" } ) {
        INFO("option '" << option << "'");
        Model m;
        buildModel(m, option, square, 0.01);
        DynamicInputRecord ir;
        m.problem->giveDomain(1)->giveElement(1)->giveInputRecord(ir);
        CHECK(ir.hasField("reducedintegration") == ( option.find("reduced") != std::string::npos ) );
        CHECK(ir.hasField("fullintegration") == ( option.find("full") != std::string::npos ) );
    }
}
