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
 * Unit test of the batched transport elements: the internal source term of the matrix of
 * NLTransientTransportProblem (BO_SourceTangent) assembled by the batches equals the one of the elements, in any
 * build type (the regression decks cannot see it: the converged results do not depend on the matrix, and the exact
 * comparison of the batches with the elements runs in Debug builds only).
 */

#include "util.h"
#include "oofemtxtdatareader.h"
#include "engngm.h"
#include "domain.h"
#include "timestep.h"
#include "classfactory.h"
#include "sparsemtrx.h"
#include "floatmatrix.h"
#include "unknownnumberingscheme.h"
#include "batch/batchmanager.h"
#include "tm/EngineeringModels/nonstationarytransportproblem.h"

#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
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

/**
 * NLTransientTransportProblem with 6 brick1ht elements of a hydrating concrete (HydratingConcreteMat, an internal
 * source), as tests/regression/tm/transportbatch15, with the given batched mode.
 */
std::string giveDeck(const std::string &outputFile, int batched)
{
    std::string deck = outputFile + "\n" "source tangent of the batched transport elements\n";
    const char *records =
        "NLTransientTransportProblem nsteps 4 deltat 3600.0 alpha 0.5 rtol 1e-8 nsmax 100 batched %d nmodules 0\n"
        "domain HeatTransfer\n"
        "OutputManager tstep_all dofman_all element_all\n"
        "ndofman 24 nelem 6 ncrosssect 1 nmat 1 nbc 1 nic 1 nltf 1 nset 3\n"
        "node 1 coords 3 0.0000 0.0000 0.0000\n"
        "node 2 coords 3 1.0000 0.0300 0.0000\n"
        "node 3 coords 3 2.0000 0.0600 0.0000\n"
        "node 4 coords 3 3.0000 0.0900 0.0000\n"
        "node 5 coords 3 0.0000 0.8000 0.0000\n"
        "node 6 coords 3 1.0000 0.8300 0.0200\n"
        "node 7 coords 3 2.0000 0.8600 0.0400\n"
        "node 8 coords 3 3.0000 0.8900 0.0600\n"
        "node 9 coords 3 0.0000 1.6000 0.0000\n"
        "node 10 coords 3 1.0000 1.6300 0.0400\n"
        "node 11 coords 3 2.0000 1.6600 0.0800\n"
        "node 12 coords 3 3.0000 1.6900 0.1200\n"
        "node 13 coords 3 0.0000 0.0000 0.6000\n"
        "node 14 coords 3 1.0000 0.0300 0.6000\n"
        "node 15 coords 3 2.0000 0.0600 0.6000\n"
        "node 16 coords 3 3.0000 0.0900 0.6000\n"
        "node 17 coords 3 0.0500 0.8000 0.6000\n"
        "node 18 coords 3 1.0500 0.8300 0.6200\n"
        "node 19 coords 3 2.0500 0.8600 0.6400\n"
        "node 20 coords 3 3.0500 0.8900 0.6600\n"
        "node 21 coords 3 0.1000 1.6000 0.6000\n"
        "node 22 coords 3 1.1000 1.6300 0.6400\n"
        "node 23 coords 3 2.1000 1.6600 0.6800\n"
        "node 24 coords 3 3.1000 1.6900 0.7200\n"
        "brick1ht 1 nodes 8 1 13 14 2 5 17 18 6\n"
        "brick1ht 2 nodes 8 2 14 15 3 6 18 19 7\n"
        "brick1ht 3 nodes 8 3 15 16 4 7 19 20 8\n"
        "brick1ht 4 nodes 8 5 17 18 6 9 21 22 10\n"
        "brick1ht 5 nodes 8 6 18 19 7 10 22 23 11\n"
        "brick1ht 6 nodes 8 7 19 20 8 11 23 24 12\n"
        "SimpleTransportCS 1 mat 1 set 1\n"
        "HydratingConcreteMat 1 d 2458. k 1.7 c 870.0 hydrationmodeltype 1 Qpot 509. masscement 409. referenceTemperature 25. tau 48600. beta 0.9 dohinf 0.85 activationenergy 38300 castingTime 0.\n"
        "BoundaryCondition 1 loadTimeFunction 1 dofs 1 10 values 1 25.0 set 3\n"
        "InitialCondition 1 Conditions 1 u 25.0 dofs 1 10 set 2\n"
        "ConstantFunction 1 f(t) 1.0\n"
        "Set 1 elementranges {(1 6)}\n"
        "Set 2 noderanges {(1 24)}\n"
        "Set 3 nodes 12 1 2 3 4 5 6 7 8 9 10 11 12\n";
    char buff [ 8192 ];
    std::snprintf(buff, sizeof( buff ), records, batched);
    return deck + buff;
}

/// Solves the deck with the given batched mode and returns the problem (its output file removed).
std::unique_ptr< EngngModel > solve(int batched)
{
    // catch_discover_tests runs every TEST_CASE in its own process, and ctest --parallel runs them at the same time:
    // a per-process random tag keeps the files of concurrent tests apart
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_transportbatch_" + std::to_string(processTag) + "_" + std::to_string(batched);
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream f(in);
        f << giveDeck(out.string(), batched);
    }
    OOFEMTXTDataReader reader(in.string() );
    auto problem = InstanciateProblem(reader, _processor, 0);
    std::filesystem::remove(in);
    problem->checkProblemConsistency();
    problem->init();
    problem->solveYourself();
    problem->terminateAnalysis();
    // the problem keeps its output file open (see removeAtExit)
    removeAtExit(out);
    return problem;
}

/// The internal source term of the matrix (IntSourceLHSAssembler) at the last step of the problem.
std::unique_ptr< SparseMtrx > assembleSourceTangent(EngngModel &problem)
{
    EModelDefaultEquationNumbering s;
    auto mtrx = classFactory.createSparseMtrx(SMT_Skyline);
    mtrx->buildInternalStructure(& problem, 1, s);
    mtrx->zero();
    problem.assemble(* mtrx, problem.giveCurrentStep(), IntSourceLHSAssembler(), s, problem.giveDomain(1) );
    return mtrx;
}
} // end anonymous namespace

TEST_CASE("transport batch: source tangent of a hydrating material equals the elements'", "[batch][tm]")
{
    // the same converged states with both paths, then the matrix of each path
    auto oo = solve(0);
    auto batched = solve(1);
    BatchManager *bm = batched->giveDomain(1)->giveBatchManager();
    REQUIRE(bm);
    REQUIRE(bm->isBatched(1, BO_SourceTangent) );

    FloatMatrix a, b;
    assembleSourceTangent(* oo)->toFloatMatrix(a);
    assembleSourceTangent(* batched)->toFloatMatrix(b);
    const int neq = a.giveNumberOfRows();
    REQUIRE(neq > 0);
    REQUIRE(b.giveNumberOfRows() == neq);
    REQUIRE(b.giveNumberOfColumns() == a.giveNumberOfColumns() );
    double scale = 0.;
    for ( int i = 1; i <= neq; i++ ) {
        for ( int j = 1; j <= neq; j++ ) {
            scale = std::max(scale, std::fabs(a.at(i, j) ) );
        }
    }
    // a nonzero matrix (the source depends on the temperature)
    REQUIRE(scale > 0.);
    // the same sums (equal up to the contraction of products and sums into fused multiply-adds)
    for ( int i = 1; i <= neq; i++ ) {
        for ( int j = 1; j <= neq; j++ ) {
            INFO("entry " << i << ", " << j);
            CHECK(std::fabs(a.at(i, j) - b.at(i, j) ) <= 1e-12 * scale);
        }
    }
}
