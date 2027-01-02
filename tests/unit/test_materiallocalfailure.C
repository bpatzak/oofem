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
// Unit tests of the failures of local algorithms of materials (StructuralMaterial::reportLocalFailure): the state
// reached cannot be evaluated again, so a step cannot go on with it

#include "engngm.h"
#include "oofemtxtdatareader.h"
#include "error.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <system_error>

using namespace oofem;

namespace {
/**
 * The message of the error of a StaticStructural analysis (analysis record options) of a quad1planestrain element
 * (nlgeo 1, MooneyRivlinCompressibleMat) whose top is pushed down by 1.5 times its height in one step: the deformation
 * inverts the element (non-positive deformation Jacobian).
 */
std::string invertedElementError(const std::string &options)
{
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_localfailure_" + std::to_string(processTag) + "_" + std::to_string(++count);
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream f(in);
        f << out.string() << "\ninverted element\nStaticStructural nsteps 1 deltat 1 rtolf 1.e-8 " << options << " nmodules 0\n"
          << "domain 2dPlaneStress\nOutputManager\n"
          << "ndofman 4 nelem 1 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 1 nset 3\n"
          << "node 1 coords 2 0. 0.\nnode 2 coords 2 1. 0.\nnode 3 coords 2 1. 1.\nnode 4 coords 2 0. 1.\n"
          << "quad1planestrain 1 nodes 4 1 2 3 4 nlgeo 1\nSimpleCS 1 thick 1. material 1 set 1\n"
          << "MooneyRivlinCompressibleMat 1 d 1. C1 10. C2 0. K 10.\n"
          << "BoundaryCondition 1 loadTimeFunction 1 dofs 2 1 2 values 2 0. 0. set 2\n"
          << "BoundaryCondition 2 loadTimeFunction 1 dofs 2 1 2 values 2 0. -1.5 set 3\n"
          << "ConstantFunction 1 f(t) 1.0\nSet 1 elements 1 1\nSet 2 nodes 2 1 2\nSet 3 nodes 2 3 4\n";
    }
    std::string message;
    try {
        OOFEMTXTDataReader dr(in.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        problem->solveYourself();
    } catch ( const RuntimeException &e ) {
        message = e.what();
    }
    std::error_code ec;
    std::filesystem::remove(in, ec);
    std::filesystem::remove(out, ec);
    return message;
}
}

TEST_CASE("MooneyRivlinCompressibleMat: an inverted element cuts the step or stops with an error", "[localfailure]")
{
    // the non-positive deformation Jacobian was a ConvergenceException whose state counted as usable: without a time
    // step reduction the analysis went on with it (a warning) and the update of the step evaluated it again, outside
    // any handler; now an error that names the reduction strategy, and with one the step is cut (here up to its
    // limit, the final state stays inverted)
    auto message = invertedElementError("");
    INFO(message);
    CHECK(message.find("non-positive deformation Jacobian -5.000000e-01 at integration point") != std::string::npos);
    CHECK(message.find("of element 1") != std::string::npos);
    CHECK(message.find("a time step reduction strategy") != std::string::npos);
    message = invertedElementError("treductiontype \"SimpleReduction\" dtmax 1. dtmin 1.e-3 nmaxrestarts 2");
    INFO(message);
    CHECK(message.find("Maximum number of time step reductions has been reached") != std::string::npos);
}
