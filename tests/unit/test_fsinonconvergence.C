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
#include "domain.h"
#include "dofmanager.h"
#include "dof.h"
#include "timestep.h"
#include "staggeredproblem.h"
#include "pfem/interactionload.h"
#include "dynamicinputrecord.h"
#include "oofemtxtinputrecord.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <random>
#include <regex>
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

namespace {
/// Rewrites a copied sub-problem (copyWithoutModules) line by line.
void rewrite(const std::filesystem::path &file, std::string (*f)(const std::string &) )
{
    std::ifstream in(file);
    std::ostringstream out;
    std::string line;
    while ( std::getline(in, line) ) {
        out << f(line) << "\n";
    }
    in.close();
    std::ofstream(file) << out.str();
}

/// The label n of a structural node written as n + 100.
std::string shifted(int n) { return std::to_string(n + 100); }

/**
 * The horizontal displacement of the structural node at place 22 (the top of the dam) after one step, with the labels
 * of the structural nodes as in the benchmark or shifted by 100 (in the structural problem and in coupledNode of the
 * interaction particles).
 */
double damTop(bool relabel)
{
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const auto dir = std::filesystem::temp_directory_path() / ( "oofem_test_fsilabels_" + std::to_string(processTag) + "_" + std::to_string(++count) );
    std::filesystem::create_directories(dir);
    copyWithoutModules("pfemStructureInteraction.in.pfem", dir);
    copyWithoutModules("pfemStructureInteraction.in.sm", dir);
    if ( relabel ) {
        rewrite(dir / "pfemStructureInteraction.in.sm", [](const std::string &l) {
            std::smatch m;
            if ( std::regex_match(l, m, std::regex(R"(node (\d+)( .*))") ) ) {
                return "node " + shifted(std::stoi(m [ 1 ]) ) + m [ 2 ].str();
            }
            if ( std::regex_match(l, m, std::regex(R"((quad1planestrain \d+ nodes 4) (\d+) (\d+) (\d+) (\d+)( .*))") ) ) {
                return m [ 1 ].str() + " " + shifted(std::stoi(m [ 2 ]) ) + " " + shifted(std::stoi(m [ 3 ]) ) + " " +
                       shifted(std::stoi(m [ 4 ]) ) + " " + shifted(std::stoi(m [ 5 ]) ) + m [ 6 ].str();
            }
            return l;
        });
        rewrite(dir / "pfemStructureInteraction.in.pfem", [](const std::string &l) {
            std::smatch m;
            if ( std::regex_match(l, m, std::regex(R"((.* coupledNode) (\d+)(.*))") ) ) {
                return m [ 1 ].str() + " " + shifted(std::stoi(m [ 2 ]) ) + m [ 3 ].str();
            }
            return l;
        });
    }
    {
        std::ofstream f(dir / "dam.in");
        f << "dam.out\ndam\nFluidStuctureProblem nsteps 1 deltaT 1.e-2 prob1 \"pfemStructureInteraction.in.pfem\" "
          << "prob2 \"pfemStructureInteraction.in.sm\" maxiter 100 rtolv 1.e-5 rtolp 1.e-5\n";
    }
    // the working directory is restored and the directory removed also when the run ends by an exception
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
    OOFEMTXTDataReader dr("dam.in");
    auto problem = InstanciateProblem(dr, _processor, 0);
    problem->checkProblemConsistency();
    problem->init();
    problem->solveYourself();
    auto *fsi = dynamic_cast< StaggeredProblem * >( problem.get() );
    REQUIRE(fsi);
    EngngModel *sm = fsi->giveSlaveProblem(2);
    return sm->giveDomain(1)->giveDofManager(22)->giveDofWithID(D_u)->giveUnknown(VM_Total, sm->giveCurrentStep() );
}
}

TEST_CASE("FluidStructureProblem: the coupled node is the label of the structural node", "[pfem]")
{
    // coupledNode of the interaction particles was used as the place of the structural node; with labels other than
    // the places the particles followed other nodes or none
    const double u = damTop(false);
    CHECK(u != 0.);
    // the same up to rounding (the order of the equations follows the labels)
    CHECK(std::fabs(damTop(true) - u) <= 1.e-10 * std::fabs(u) );
}

namespace {
/// Rewrites a copied sub-problem line by line (as rewrite, with a function that may capture).
void rewriteWith(const std::filesystem::path &file, const std::function< std::string(const std::string &) > &f)
{
    std::ifstream in(file);
    std::ostringstream out;
    std::string line;
    while ( std::getline(in, line) ) {
        out << f(line) << "\n";
    }
    in.close();
    std::ofstream(file) << out.str();
}

/**
 * The horizontal displacement of the structural node at place 22 (the top of the dam) after one step, with the labels
 * of the PFEM particles shifted by shift (in the fluid problem and in coupledparticles of the interaction loads of the
 * structural problem).
 */
double damTopParticlesShifted(int shift)
{
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const auto dir = std::filesystem::temp_directory_path() / ( "oofem_test_fsiparticles_" + std::to_string(processTag) + "_" + std::to_string(++count) );
    std::filesystem::create_directories(dir);
    copyWithoutModules("pfemStructureInteraction.in.pfem", dir);
    copyWithoutModules("pfemStructureInteraction.in.sm", dir);
    rewriteWith(dir / "pfemStructureInteraction.in.pfem", [ shift ](const std::string &l) {
        std::smatch m;
        if ( std::regex_match(l, m, std::regex(R"(((Interaction)?PFEMParticle) (\d+)( .*))") ) ) {
            return m [ 1 ].str() + " " + std::to_string(std::stoi(m [ 3 ]) + shift) + m [ 4 ].str();
        }
        return l;
    });
    rewriteWith(dir / "pfemStructureInteraction.in.sm", [ shift ](const std::string &l) {
        std::smatch m;
        if ( std::regex_match(l, m, std::regex(R"((.* coupledparticles 2) (\d+) (\d+)(.*))") ) ) {
            return m [ 1 ].str() + " " + std::to_string(std::stoi(m [ 2 ]) + shift) + " " +
                   std::to_string(std::stoi(m [ 3 ]) + shift) + m [ 4 ].str();
        }
        return l;
    });
    {
        std::ofstream f(dir / "dam.in");
        f << "dam.out\ndam\nFluidStuctureProblem nsteps 1 deltaT 1.e-2 prob1 \"pfemStructureInteraction.in.pfem\" "
          << "prob2 \"pfemStructureInteraction.in.sm\" maxiter 100 rtolv 1.e-5 rtolp 1.e-5\n";
    }
    // the working directory is restored and the directory removed also when the run ends by an exception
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
    OOFEMTXTDataReader dr("dam.in");
    auto problem = InstanciateProblem(dr, _processor, 0);
    problem->checkProblemConsistency();
    problem->init();
    problem->solveYourself();
    auto *fsi = dynamic_cast< StaggeredProblem * >( problem.get() );
    REQUIRE(fsi);
    EngngModel *sm = fsi->giveSlaveProblem(2);
    return sm->giveDomain(1)->giveDofManager(22)->giveDofWithID(D_u)->giveUnknown(VM_Total, sm->giveCurrentStep() );
}
}

TEST_CASE("FluidStructureProblem: the coupled particles of an interaction load are labels", "[pfem]")
{
    // coupledparticles of InteractionLoad were used as the places of the particles in the fluid problem; with labels
    // other than the places the loads read the pressure of other particles or none. Shifted by 1, the coupled particle
    // 232 has the label that the first corner node of the triangulation (place 232) took, and lost its entry
    const double u = damTop(false);
    CHECK(u != 0.);
    CHECK(std::fabs(damTopParticlesShifted(1000) - u) <= 1.e-10 * std::fabs(u) );
    CHECK(std::fabs(damTopParticlesShifted(1) - u) <= 1.e-10 * std::fabs(u) );
}

TEST_CASE("InteractionLoad: its record gives the coupled particles", "[pfem]")
{
    // giveInputRecord did not write coupledparticles, so the record did not read back
    auto ir = std::make_shared< OOFEMTXTInputRecord >(1, "interactionload 1 loadtimefunction 1 components 4 1. 0. 1. 0. "
                                                          "loadtype 3 ndofs 2 coupledparticles 2 1042 1021");
    InteractionLoad load(1, nullptr);
    load.initializeFrom(ir);
    DynamicInputRecord dyn;
    load.giveInputRecord(dyn);
    auto back = std::make_shared< OOFEMTXTInputRecord >(1, dyn.giveRecordInTXTFormat() );
    IntArray particles;
    back->giveField(particles, _IFT_InteractionLoad_CoupledParticles);
    REQUIRE(particles.giveSize() == 2);
    CHECK(particles.at(1) == 1042);
    CHECK(particles.at(2) == 1021);
}
