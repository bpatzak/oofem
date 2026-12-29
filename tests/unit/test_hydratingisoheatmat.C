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
 * Unit tests of the internal source of HydratingIsoHeatMaterial (hisoheat with the hydration model): the heat
 * transfer material gives one source component, the rate of the hydration heat. The hydration model also computes
 * the water consumption (a second component, used by the coupled heat and moisture material hhemotk); passed on by
 * hisoheat, it did not fit the one-unknown element (TransportElement::computeInternalForcesVector: a dimension
 * mismatch error in the builds with debug checks).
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
#include "floatarrayf.h"
#include "tm/Materials/hydratingisoheatmat.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <string>
#include <system_error>
#include <vector>

using namespace oofem;
using Catch::Matchers::WithinRel;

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

/// Latent heat of the hydration of the deck [J/m3] (hheat).
const double latentHeat = 1.5e8;

/**
 * NLTransientTransportProblem, four quad1ht elements in a row with hisoheat with the hydration model and its heat
 * (hheat; cv gives a nonzero water consumption), the left edge kept at 298 K, the rest starting at 313 K. The heat
 * is left out of the matrix (nolhs): its tangent, HydratingIsoHeatMaterial::giveCharacteristicValue(IntSource), reads
 * the status as a HeMoTransportMaterialStatus and gives NaN (plan O25).
 */
std::string giveDeck(const std::string &outputFile)
{
    std::string deck = outputFile + "\n" "hisoheat with the hydration heat\n"
                       "NLTransientTransportProblem nsteps 2 deltat 3600.0 alpha 0.5 rtol 1e-8 nsmax 100 nmodules 0\n"
                       "domain HeatTransfer\n"
                       "OutputManager\n"
                       "ndofman 10 nelem 4 ncrosssect 1 nmat 1 nbc 1 nic 1 nltf 1 nset 3\n";
    for ( int i = 0; i < 5; i++ ) {
        deck += "node " + std::to_string(i + 1) + " coords 3 " + std::to_string(0.1 * i) + " 0.0 0.0\n";
        deck += "node " + std::to_string(i + 6) + " coords 3 " + std::to_string(0.1 * i) + " 0.1 0.0\n";
    }
    for ( int e = 1; e <= 4; e++ ) {
        deck += "quad1ht " + std::to_string(e) + " nodes 4 " + std::to_string(e) + " " + std::to_string(e + 1) + " " +
                std::to_string(e + 6) + " " + std::to_string(e + 5) + "\n";
    }
    return deck +
           "SimpleTransportCS 1 thickness 0.15 mat 1 set 1\n"
           "hisoheat 1 d 2458. k 1.7 c 870.0 hydration 0.05 mix 1 hheat " + std::to_string(latentHeat) + " cv 350 nolhs\n"
           "BoundaryCondition 1 loadTimeFunction 1 dofs 1 10 values 1 298.0 set 3\n"
           "InitialCondition 1 Conditions 1 u 313.0 dofs 1 10 set 2\n"
           "ConstantFunction 1 f(t) 1.0\n"
           "Set 1 elementranges {(1 4)}\n"
           "Set 2 noderanges {(1 10)}\n"
           "Set 3 nodes 2 1 6\n";
}

/// Reads the deck and solves the problem; the files are removed.
std::unique_ptr< EngngModel > solve()
{
    // catch_discover_tests runs every TEST_CASE in its own process, and ctest --parallel runs them at the same time:
    // a per-process random tag keeps the files of concurrent tests apart
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_hydratingisoheatmat_" + std::to_string(processTag);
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
    return problem;
}
} // end anonymous namespace

TEST_CASE("hisoheat gives one source component, the rate of the hydration heat", "[tm][hydration]")
{
    auto problem = solve();
    TimeStep *tStep = problem->giveCurrentStep();
    Element *element = problem->giveDomain(1)->giveElement(1);
    auto *mat = dynamic_cast< HydratingIsoHeatMaterial * >( element->giveMaterial() );
    REQUIRE(mat);
    REQUIRE(mat->hasInternalSource() );
    GaussPoint *gp = element->giveDefaultIntegrationRulePtr()->getIntegrationPoint(0);

    // a new temperature in the last step: the hydration advances from the converged degree
    mat->updateInternalState(Vec1(310.0), gp, tStep);
    const double dksi = mat->giveHydrationDegree(gp, tStep, VM_Incremental);
    REQUIRE(dksi > 0.);

    FloatArray val;
    mat->computeInternalSourceVector(val, gp, tStep, VM_TotalIntrinsic);
    REQUIRE(val.giveSize() == 1);
    CHECK_THAT(val [ 0 ], WithinRel(latentHeat * dksi / tStep->giveTimeIncrement(), 1e-12) );
}

TEST_CASE("the internal forces of an element with hisoheat take its hydration heat", "[tm][hydration]")
{
    auto problem = solve();
    TimeStep *tStep = problem->giveCurrentStep();
    Element *element = problem->giveDomain(1)->giveElement(1);
    auto *mat = dynamic_cast< HydratingIsoHeatMaterial * >( element->giveMaterial() );
    REQUIRE(mat);
    // a new temperature in the last step: the hydration advances at every integration point
    for ( auto &gp : *element->giveDefaultIntegrationRulePtr() ) {
        mat->updateInternalState(Vec1(310.0), gp, tStep);
    }

    // TransportElement::computeInternalForcesVector (TransientTransport): B^T q dV - N^T s dV; in Debug builds it is
    // also checked against the general loop (N^T val with N of one row)
    FloatArray f;
    REQUIRE_NOTHROW(element->giveCharacteristicVector(f, InternalForcesVector, VM_Total, tStep) );
    REQUIRE(f.giveSize() == 4);

    // the shape functions sum to one and their derivatives to zero: the conduction part sums to zero over the nodes,
    // the sum is the source integrated over the element
    double expected = 0.;
    for ( auto &gp : *element->giveDefaultIntegrationRulePtr() ) {
        FloatArray val;
        mat->computeInternalSourceVector(val, gp, tStep, VM_TotalIntrinsic);
        expected -= val [ 0 ] * element->computeVolumeAround(gp);
    }
    REQUIRE(expected < 0.);
    CHECK_THAT(f.sum(), WithinRel(expected, 1e-10) );
}
