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
 *               Copyright (C) 1993 - 2026   Borek Patzak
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
 * Unit test of NLStructuralElement::updateInternalState at large deformations (nlgeo 1): the update of the material
 * statuses to the current unknowns keeps the state of the deformation gradient (Green-Lagrange strain, second and
 * first Piola-Kirchhoff stress), which the internal forces computed; StructuralElement::updateInternalState gave the
 * statuses the strain and stress of the small strains.
 */

#include "util.h"
#include "oofemtxtdatareader.h"
#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "timestep.h"
#include "floatarray.h"
#include "sm/Materials/structuralms.h"
#include "sm/Elements/structuralelement.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <string>
#include <system_error>
#include <vector>

using namespace oofem;

namespace {
/**
 * Removes the file at the end of the program, when the problems that keep their output file open are gone: Windows
 * cannot remove an open file (Linux can, so removing it right after the solution passed there). Errors are ignored.
 */
void removeAtExit(const std::filesystem::path &path)
{
    static struct Files {
        std::vector< std::filesystem::path >paths;
        ~Files()
        {
            for ( const auto &p : paths ) {
                std::error_code ec;
                std::filesystem::remove(p, ec);
            }
        }
    } files;
    files.paths.push_back(path);
}

/// Whether a and b have the same size and values (exactly).
bool same(const FloatArray &a, const FloatArray &b)
{
    if ( a.giveSize() != b.giveSize() ) {
        return false;
    }
    for ( int k = 0; k < a.giveSize(); k++ ) {
        if ( a [ k ] != b [ k ] ) {
            return false;
        }
    }
    return true;
}

/// One LSpace (unit cube) with nlgeo 1 and isole (Saint Venant-Kirchhoff through the default first Piola-Kirchhoff
/// stress of StructuralMaterial), stretched by 20 % in x in two steps.
std::string giveDeck(const std::string &outputFile)
{
    return outputFile + "\n" "a stretched cube at large deformations\n"
           "StaticStructural nsteps 2 deltat 1.0 rtolf 1e-10 nmodules 0\n"
           "domain 3d\n"
           "OutputManager\n"
           "ndofman 8 nelem 1 ncrosssect 1 nmat 1 nbc 4 nic 0 nltf 2 nset 5\n"
           "node 1 coords 3 0.0 0.0 0.0\n"
           "node 2 coords 3 1.0 0.0 0.0\n"
           "node 3 coords 3 1.0 1.0 0.0\n"
           "node 4 coords 3 0.0 1.0 0.0\n"
           "node 5 coords 3 0.0 0.0 1.0\n"
           "node 6 coords 3 1.0 0.0 1.0\n"
           "node 7 coords 3 1.0 1.0 1.0\n"
           "node 8 coords 3 0.0 1.0 1.0\n"
           "lspace 1 nodes 8 1 2 3 4 5 6 7 8 nlgeo 1\n"
           "SimpleCS 1 material 1 set 1\n"
           "isole 1 d 1. E 100. n 0.3 tAlpha 0.\n"
           "BoundaryCondition 1 loadTimeFunction 1 dofs 1 1 values 1 0. set 2\n"
           "BoundaryCondition 2 loadTimeFunction 1 dofs 1 2 values 1 0. set 3\n"
           "BoundaryCondition 3 loadTimeFunction 1 dofs 1 3 values 1 0. set 4\n"
           "BoundaryCondition 4 loadTimeFunction 2 dofs 1 1 values 1 0.1 set 5\n"
           "ConstantFunction 1 f(t) 1.0\n"
           "PiecewiseLinFunction 2 t 2 0. 2. f(t) 2 0. 2.\n"
           "Set 1 elements 1 1\n"
           "Set 2 nodes 4 1 4 5 8\n"
           "Set 3 nodes 4 1 2 5 6\n"
           "Set 4 nodes 4 1 2 3 4\n"
           "Set 5 nodes 4 2 3 6 7\n";
}
} // end anonymous namespace

TEST_CASE("updateInternalState keeps the finite strain state of the statuses (nlgeo 1)", "[sm][nlgeo]")
{
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_nlstructuralelement_" + std::to_string(processTag);
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream f(in);
        f << giveDeck(out.string() );
    }
    OOFEMTXTDataReader reader(in.string() );
    auto problem = InstanciateProblem(reader, _processor, 0);
    std::filesystem::remove(in);
    problem->checkProblemConsistency();
    problem->init();
    problem->solveYourself();
    // the problem keeps its output file open (see removeAtExit)
    removeAtExit(out);

    TimeStep *tStep = problem->giveCurrentStep();
    Element *element = problem->giveDomain(1)->giveElement(1);
    IntegrationRule *ir = element->giveDefaultIntegrationRulePtr();
    std::vector< FloatArray > strain, stress, P;
    for ( GaussPoint *gp : * ir ) {
        auto status = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() );
        strain.push_back(status->giveTempStrainVector() );
        stress.push_back(status->giveTempStressVector() );
        P.push_back(status->giveTempPVector() );
    }
    // the Green-Lagrange strain xx of the 20 % stretch (1.2^2 - 1) / 2 = 0.22, not the small strain 0.2
    REQUIRE(strain [ 0 ].giveSize() == 6);
    REQUIRE(std::fabs(strain [ 0 ] [ 0 ] - 0.22) < 1e-10);

    static_cast< StructuralElement * >( element )->updateInternalState(tStep);

    int i = 0;
    for ( GaussPoint *gp : * ir ) {
        auto status = static_cast< StructuralMaterialStatus * >( gp->giveMaterialStatus() );
        CHECK(same(status->giveTempStrainVector(), strain [ i ]) );
        CHECK(same(status->giveTempStressVector(), stress [ i ]) );
        CHECK(same(status->giveTempPVector(), P [ i ]) );
        i++;
    }
}
