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
 * Unit test of a FluidStructureProblem: the dam of the benchmark fmpfem/pfemStructureInteraction (PFEM fluid,
 * DIIDynamic structure), one step, without its errorcheck module. InteractionPFEMParticle wrote the interface
 * velocities beyond their array, and the elements of the remeshed fluid had uninitialised labels: the run ended with a
 * heap corruption. Its interface iteration that does not converge in maxiter iterations: the check after the loop
 * (iterationNumber > maxiter) never held, so the step passed silently; now a warning, and an error with
 * stoponnonconvergence. The dam needs about 25 iterations, so maxiter 2 does not converge.
 */
#include "engngm.h"
#include "oofemtxtdatareader.h"
#include "util.h"
#include "logger.h"
#include "error.h"
#include "convergenceexception.h"

#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <system_error>

using namespace oofem;

namespace {
/// How the run ended: normally (with the number of warnings issued), or by the error of the non-convergence report.
struct End {
    bool normal = false, error = false;
    int warnings = 0;
};

/// Copies a sub-problem of the benchmark into dir without its export modules (errorcheck).
void copyWithoutModules(const std::string &name, const std::filesystem::path &dir)
{
    std::ifstream in(std::string(OOFEM_TEST_SOURCE_DIR) + "/tests/regression/benchmark/fmpfem/" + name);
    REQUIRE(in.good() );
    std::ofstream out(dir / name);
    std::string line;
    for ( int i = 1; std::getline(in, line); i++ ) {
        if ( i == 3 ) {
            const auto p = line.find("nmodules 1");
            REQUIRE(p != std::string::npos);
            line.replace(p, 10, "nmodules 0");
        } else if ( i == 4 ) {
            REQUIRE(line == "errorcheck");
            continue;
        }
        out << line << "\n";
    }
}

/// Runs one step of the dam with the given maxiter and flag of the FluidStructureProblem.
End runDam(int maxiter, const std::string &flag)
{
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const auto dir = std::filesystem::temp_directory_path() / ( "oofem_test_fsinonconv_" + std::to_string(processTag) + "_" + std::to_string(++count) );
    std::filesystem::create_directories(dir);
    copyWithoutModules("pfemStructureInteraction.in.pfem", dir);
    copyWithoutModules("pfemStructureInteraction.in.sm", dir);
    {
        std::ofstream f(dir / "dam.in");
        f << "dam.out\ndam\nFluidStuctureProblem nsteps 1 deltaT 1.e-2 prob1 \"pfemStructureInteraction.in.pfem\" "
          << "prob2 \"pfemStructureInteraction.in.sm\" maxiter " << maxiter << " rtolv 1.e-5 rtolp 1.e-5 " << flag << "\n";
    }
    // the sub-problems are found and write their output relative to the working directory; restored and removed
    // also when the run ends by another exception
    struct Scope {
        std::filesystem::path cwd, dir;
        ~Scope()
        {
            std::filesystem::current_path(cwd);
            std::error_code ec;
            std::filesystem::remove_all(dir, ec);
        }
    } scope { std::filesystem::current_path(), dir };
    std::filesystem::current_path(dir);
    End end;
    int w0, e0, w1, e1;
    oofem_logger.getNumberOfWarningsAndErrors(w0, e0);
    try {
        OOFEMTXTDataReader dr("dam.in");
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        problem->solveYourself();
        end.normal = true;
        oofem_logger.getNumberOfWarningsAndErrors(w1, e1);
        end.warnings = w1 - w0;
    } catch ( const RuntimeException &e ) {
        // only the error of the non-convergence report counts
        end.error = std::string( e.what() ).find("stoponnonconvergence") != std::string::npos;
    }
    return end;
}
}

TEST_CASE("A FluidStructureProblem with the remeshed fluid and the coupled velocities", "[pfem]")
{
    CHECK(runDam(100, "").normal);
}

TEST_CASE("The interface iteration of a FluidStructureProblem that does not converge", "[nonconvergence]")
{
    const auto converged = runDam(100, "");
    REQUIRE(converged.normal);
    auto end = runDam(2, "");
    CHECK(end.normal);
    CHECK(end.warnings > converged.warnings);
    end = runDam(2, "stoponnonconvergence");
    CHECK(end.error);
    end = runDam(100, "stoponnonconvergence");
    CHECK(end.normal);
}
