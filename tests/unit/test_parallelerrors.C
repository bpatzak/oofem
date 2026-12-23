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
 * Unit tests of the errors raised in OpenMP parallel regions (ParallelErrorGuard): an OOFEM_ERROR thrown by an element
 * or a material evaluated by a thread of the assembly reaches the caller as a RuntimeException, as in a serial run,
 * instead of ending the program through std::terminate. In a build without OpenMP the loops are serial and the tests
 * check the same behaviour.
 */

#include "util.h"
#include "error.h"
#include "oofemtxtdatareader.h"
#include "engngm.h"
#include "domain.h"
#include "parallelerrorguard.h"
#include "batch/batchmanager.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#ifdef _OPENMP
 #include <omp.h>
#endif

using namespace oofem;
using Catch::Matchers::ContainsSubstring;

namespace {
/// Several threads in the parallel regions (the default may be one, e.g. with OMP_NUM_THREADS=1).
void useThreads()
{
#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
}

/// Four quad1ht/quad1mt elements in a row (nodes 1-10), with the given element type and element 1 record suffix.
std::string giveMesh(const char *elementType, const char *element1Suffix)
{
    std::string mesh;
    char line [ 256 ];
    for ( int i = 0; i < 5; i++ ) {
        std::snprintf(line, sizeof( line ), "node %d coords 3 %g 0.0 0.0\n", i + 1, 0.1 * i);
        mesh += line;
        std::snprintf(line, sizeof( line ), "node %d coords 3 %g 0.1 0.0\n", i + 6, 0.1 * i);
        mesh += line;
    }
    for ( int e = 1; e <= 4; e++ ) {
        std::snprintf(line, sizeof( line ), "%s %d nodes 4 %d %d %d %d%s\n", elementType, e, e, e + 1, e + 6, e + 5,
                      e == 1 ? element1Suffix : "");
        mesh += line;
    }
    return mesh;
}

/**
 * NonStationaryProblem with an edge load in the record of element 1 that refers to a nodal load, which fails in two
 * loops of EngngModel::assembleVectorFromElements run at the same time (nowait): the element raises "unsupported bc
 * type" when its vector is assembled, the loop of the boundary loads "Unsupported element boundary load type". With
 * several threads either can be the first one captured.
 */
std::string giveBoundaryLoadDeck(const std::string &outputFile)
{
    return outputFile + "\n" "error in the element loop of a vector\n"
           "NonStationaryProblem nsteps 2 deltat 0.5 alpha 0.5 nmodules 0\n"
           "domain HeatTransfer\n"
           "OutputManager\n"
           "ndofman 10 nelem 4 ncrosssect 1 nmat 1 nbc 2 nic 1 nltf 1 nset 3\n" +
           giveMesh("quad1ht", " boundaryloads 2 2 1") +
           "SimpleTransportCS 1 mat 1 thickness 0.1 set 1\n"
           "IsoHeat 1 d 2.0 k 1.5 c 3.0\n"
           "BoundaryCondition 1 loadTimeFunction 1 dofs 1 10 values 1 1.0 set 2\n"
           "NodalLoad 2 loadTimeFunction 1 dofs 1 10 components 1 0.7\n"
           "InitialCondition 1 Conditions 1 u 0.0 dofs 1 10 set 3\n"
           "ConstantFunction 1 f(t) 1.0\n"
           "Set 1 elementranges {(1 4)}\n"
           "Set 2 nodes 2 1 6\n"
           "Set 3 noderanges {(1 10)}\n";
}

/**
 * NLTransientTransportProblem with nlisomoisturemat and an initial humidity above one: the material raises "Relative
 * humidity ... is out of range" when the matrix is assembled (EngngModel::assemble, element loop, or the batch with
 * batched 1, ElementBatch::assembleTangent).
 */
std::string giveHumidityDeck(const std::string &outputFile, int batched)
{
    char header [ 256 ];
    std::snprintf(header, sizeof( header ),
                  "NLTransientTransportProblem nsteps 2 deltat 1.0 alpha 0.5 rtol 1e-8 nsmax 20 batched %d "
                  "nmodules 0\n",
                  batched);
    return outputFile + "\n" "error in the matrix of a material\n" + header +
           "domain mass1transfer\n"
           "OutputManager\n"
           "ndofman 10 nelem 4 ncrosssect 1 nmat 1 nbc 1 nic 1 nltf 1 nset 3\n" +
           giveMesh("quad1mt", "") +
           "SimpleTransportCS 1 mat 1 thickness 0.1 set 1\n"
           "nlisomoisturemat 1 d 2400. isothermtype 0 permeabilitytype 1 capa 100. C1 15.e-4 alpha0 0.1 hC 0.75 n 10.\n"
           "BoundaryCondition 1 loadTimeFunction 1 dofs 1 14 values 1 0.8 set 2\n"
           "InitialCondition 1 Conditions 1 u 1.5 dofs 1 14 set 3\n"
           "ConstantFunction 1 f(t) 1.0\n"
           "Set 1 elementranges {(1 4)}\n"
           "Set 2 nodes 2 1 6\n"
           "Set 3 noderanges {(1 10)}\n";
}

/// Reads the deck (written for the given output file) and initializes the problem; the files are removed.
std::unique_ptr< EngngModel > instanciate(const std::string &name,
                                           const std::function< std::string(const std::string &) > &deck)
{
    // catch_discover_tests runs every TEST_CASE in its own process, and ctest --parallel runs them at the same time:
    // a per-process random tag keeps the files of concurrent tests apart
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_parallelerrors_" + std::to_string(processTag) + "_" + name;
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream f(in);
        f << deck(out.string() );
    }
    OOFEMTXTDataReader reader(in.string() );
    auto problem = InstanciateProblem(reader, _processor, 0);
    std::filesystem::remove(in);
    problem->checkProblemConsistency();
    problem->init();
    return problem;
}

/// Solves the problem, which must raise an OOFEM_ERROR; returns its message.
std::string solveExpectingError(EngngModel &problem)
{
    std::string message;
    try {
        problem.solveYourself();
    } catch ( const RuntimeException &e ) {
        message = e.what();
    }
    return message;
}
} // end anonymous namespace

TEST_CASE("ParallelErrorGuard carries the first exception out of a parallel loop", "[parallel]")
{
    useThreads();
    ParallelErrorGuard errors;
    int evaluated = 0;
#ifdef _OPENMP
 #pragma omp parallel for schedule(static) reduction(+:evaluated)
#endif
    for ( int i = 0; i < 64; i++ ) {
        if ( errors.failed() ) {
            continue;
        }
        try {
            evaluated++;
            if ( i % 16 == 5 ) {
                throw std::runtime_error("iteration " + std::to_string(i) );
            }
        } catch ( ... ) {
            errors.capture();
        }
    }
    REQUIRE(evaluated > 0);
    std::string message;
    try {
        errors.rethrow();
    } catch ( const std::runtime_error &e ) {
        message = e.what();
    }
    // one of the failing iterations
    CHECK( ( message == "iteration 5" || message == "iteration 21" || message == "iteration 37" ||
             message == "iteration 53" ) );
    // the guard is reset
    CHECK_FALSE(errors.failed() );
    REQUIRE_NOTHROW(errors.rethrow() );
}

TEST_CASE("an error of an element in the vector assembly reaches the caller", "[parallel][tm]")
{
    useThreads();
    auto problem = instanciate("bload", giveBoundaryLoadDeck);
    CHECK_THAT(solveExpectingError(* problem),
               ContainsSubstring("unsupported bc type") ||
               ContainsSubstring("Unsupported element boundary load type") );
}

TEST_CASE("an error of a material in the matrix assembly reaches the caller", "[parallel][tm]")
{
    useThreads();
    auto problem = instanciate("humidity0", [] (const std::string &out) { return giveHumidityDeck(out, 0); });
    CHECK_THAT(solveExpectingError(* problem), ContainsSubstring("out of range") );
}

TEST_CASE("an error of a material in a batch reaches the caller and is cleared", "[parallel][batch][tm]")
{
    useThreads();
    auto problem = instanciate("humidity1", [] (const std::string &out) { return giveHumidityDeck(out, 1); });
    BatchManager *bm = problem->giveDomain(1)->giveBatchManager();
    REQUIRE(bm);
    REQUIRE(bm->isBatched(1) );
    CHECK_THAT(solveExpectingError(* problem), ContainsSubstring("out of range") );
    // raised once: nothing stays recorded in the batches
    REQUIRE_NOTHROW(bm->raiseFailures() );
}

#ifdef _OPENMP
TEST_CASE("OmpLockGuard releases its lock when an exception leaves the scope", "[parallel]")
{
    omp_lock_t lock;
    omp_init_lock(& lock);
    // the pattern of the lazy updates (e.g. the update before the nonlocal averaging): the first thread takes the
    // lock and fails, the others must still be able to take it
    ParallelErrorGuard errors;
    int entered = 0, team = 0;
 #pragma omp parallel num_threads(4) reduction(+:entered)
    {
 #pragma omp single
        team = omp_get_num_threads();
        try {
            OmpLockGuard guard(& lock);
            entered++;
            throw std::runtime_error("update failed");
        } catch ( ... ) {
            errors.capture();
        }
    }
    // every thread got the lock (a lock left set would have blocked the others forever)
    CHECK(entered == team);
    CHECK_THROWS_AS(errors.rethrow(), std::runtime_error);
    REQUIRE(omp_test_lock(& lock) );
    omp_unset_lock(& lock);
    omp_destroy_lock(& lock);
    // no lock: does nothing
    REQUIRE_NOTHROW(OmpLockGuard(nullptr) );
}
#endif
