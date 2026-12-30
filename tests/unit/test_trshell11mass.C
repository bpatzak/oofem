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
 * Unit tests of the mass of TR_SHELL11: it used the default consistent mass, which integrates the density over
 * computeVolumeAround, the area of the element, without the thickness. The mass is now lumped: rho t A / 3 on the
 * translations of each node (rho the density, averaged over the layers of a layered section, t the thickness), no
 * rotary inertia, as the plate elements. An inclined element with a simple and with a two-layer cross section.
 */
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "timestep.h"
#include "floatmatrix.h"
#include "classfactory.h"
#include "oofemtxtdatareader.h"
#include "chartype.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <system_error>

using namespace oofem;
using Catch::Matchers::WithinAbs;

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

/// One inclined tr_shell11 (area 0.5) with the cross section `cs`, solved with all DOFs fixed.
std::unique_ptr< Model > solveShell(const std::string &tag, const std::string &cs, int nmat, const std::string &materials)
{
    std::ostringstream f;
    f << "trshell11mass\nLinearStatic nsteps 1\ndomain 3dShell\nOutputManager\n"
      << "ndofman 3 nelem 1 ncrosssect 1 nmat " << nmat << " nbc 1 nic 0 nltf 1 nset 2\n"
      << "node 1 coords 3 0. 0. 0.\nnode 2 coords 3 1. 0. 0.\nnode 3 coords 3 0. 0.8660254037844386 0.5\n"
      << "tr_shell11 1 nodes 3 1 2 3\n" << cs << "\n" << materials
      << "BoundaryCondition 1 loadTimeFunction 1 dofs 6 1 2 3 4 5 6 values 6 0. 0. 0. 0. 0. 0. set 2\n"
      << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 3 1 2 3\n";
    auto m = std::make_unique< Model >();
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_trshell11mass_" + tag + "_" + std::to_string(processTag);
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

/// The mass and lumped mass matrices: rho t A / 3 on the translations, zero elsewhere.
void checkMass(Model &m, double rhot)
{
    const double A = 0.5;
    Element *e = m.problem->giveDomain(1)->giveElement(1);
    for ( CharType type : { MassMatrix, LumpedMassMatrix } ) {
        FloatMatrix M;
        e->giveCharacteristicMatrix(M, type, m.problem->giveCurrentStep() );
        REQUIRE(M.giveNumberOfRows() == 18);
        REQUIRE(M.giveNumberOfColumns() == 18);
        for ( int i = 1; i <= 18; i++ ) {
            for ( int j = 1; j <= 18; j++ ) {
                const bool translation = ( i - 1 ) % 6 < 3;
                const double expected = ( i == j && translation ) ? rhot * A / 3. : 0.;
                INFO("type " << ( int ) type << ", entry " << i << ", " << j);
                CHECK_THAT(M.at(i, j), WithinAbs(expected, 1.e-12) );
            }
        }
    }
}
}

TEST_CASE("TR_SHELL11 mass with a simple cross section", "[trshell11]")
{
    auto m = solveShell("simple", "SimpleCS 1 thick 0.1 material 1 set 1", 1, "IsoLE 1 d 2.5 E 1000. n 0.2 tAlpha 0.\n");
    checkMass(*m, 2.5 * 0.1);
}

TEST_CASE("TR_SHELL11 mass with a layered cross section", "[trshell11]")
{
    // layers 0.04 (density 1) and 0.06 (density 3): rho t = 0.04 + 0.18 = 0.22
    auto m = solveShell("layered", "LayeredCS 1 nlayers 2 layermaterials 2 1 2 thicks 2 0.04 0.06 widths 2 1. 1. nintegrationpoints 2 set 1", 2,
                        "IsoLE 1 d 1. E 1000. n 0.2 tAlpha 0.\nIsoLE 2 d 3. E 1000. n 0.2 tAlpha 0.\n");
    checkMass(*m, 0.22);
}
