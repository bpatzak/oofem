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
 * Unit test of an AdditiveManufacturingProblem whose slave does not converge: the ConvergenceException of the slave's
 * NRSolver ended the run (the slaves were solved without catching it); now a warning and the analysis goes on, or an
 * error with stoponnonconvergence of the problem or of the slave. A small square printed by a G-code (the voxels are
 * activated from the first step), the thermal slave (TransientTransport) with maxiter 0, so that its steps with
 * unknowns do not converge.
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
#include <memory>
#include <random>
#include <string>
#include <system_error>
#include <vector>

using namespace oofem;

namespace {
/// How the run ended: normally (with the number of warnings issued), by the non-convergence error, or by the
/// ConvergenceException of the slave escaping.
struct End {
    bool normal = false, error = false, escaped = false;
    int warnings = 0;
};

/// Runs the printed square with the given flags of the problem and of the thermal slave.
End runPrint(const std::string &masterFlag, const std::string &slaveFlag)
{
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const auto dir = std::filesystem::temp_directory_path() / ( "oofem_test_amnonconv_" + std::to_string(processTag) + "_" + std::to_string(++count) );
    std::filesystem::create_directories(dir);
    const auto master = dir / "am.in", tm = dir / "am.in.tm", sm = dir / "am.in.sm", gcode = dir / "square.gcode";
    {
        std::ofstream f(gcode);
        f << "G90\nM83\nG92 E0\nG1 Z0.28 F6000\nG1 X2 Y2 F6000\nG1 X6 Y2 E0.5 F600\nG1 X6 Y6 E0.5 F600\n"
          << "G1 X2 Y6 E0.5 F600\nG1 X2 Y2 E0.5 F600\n";
    }
    {
        std::ofstream f(tm);
        f << ( dir / "am.tm.out" ).string() << "\nheat transfer\n"
          << "TransientTransport nsteps 4 deltat 0.5 alpha 0.5 maxiter 0 lumped exportfields 1 5 nmodules 0 " << slaveFlag << "\n"
          << "domain heattransfer\nOutputManager\nndofman 0 nelem 0 ncrosssect 1 nmat 3 nbc 0 nic 0 nltf 1 nset 0\n"
          << "SimpleTransportCS 1 thickness 1.0 mat 1\nTwoPhaseMat 1 mat 2 2 3\nIsoHeat 2 d 1250. k 0.2 c 1300.0\n"
          << "IsoHeat 3 d 1250. k $0.0002*te+0.1708$ c $5.09*te+974$\nConstantFunction 1 f(t) 1.0\n";
    }
    {
        std::ofstream f(sm);
        f << ( dir / "am.sm.out" ).string() << "\nmechanics\nstaticstructural nsteps 1 nmodules 0\n"
          << "domain 3d\nOutputManager\nndofman 0 nelem 0 ncrosssect 1 nmat 1 nbc 0 nic 0 nltf 1 nset 0\n"
          << "SimpleCS 1 thick 1.0 material 1\nIsoLe 1 d 1250. E 3.5e9 n 0.35 talpha 9.0e-5\nConstantFunction 1 f(t) 1.0\n";
    }
    {
        std::ofstream f(master);
        f << ( dir / "am.out" ).string() << "\nprinted square\nAdditiveManufacturingProblem nsteps 1 timedefinedbyprob 1 prob1 \""
          << tm.string() << "\" prob2 \"" << sm.string() << "\" gcode \"" << gcode.string()
          << "\" stepx 1 stepy 1 stepz 1 minvof 0.1 " << masterFlag << "\n";
    }
    End end;
    // AdditiveManufacturingProblem writes voxel_vof.vtk into the working directory: keep it in the temporary one
    const auto cwd = std::filesystem::current_path();
    std::filesystem::current_path(dir);
    int w0, e0, w1, e1;
    oofem_logger.getNumberOfWarningsAndErrors(w0, e0);
    try {
        OOFEMTXTDataReader dr(master.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        problem->solveYourself();
        end.normal = true;
        oofem_logger.getNumberOfWarningsAndErrors(w1, e1);
        end.warnings = w1 - w0;
    } catch ( const ConvergenceException & ) {
        end.escaped = true;
    } catch ( const RuntimeException &e ) {
        // only the error of reportNonConvergence counts, not e.g. an input error
        end.error = std::string( e.what() ).find("stoponnonconvergence") != std::string::npos;
    }
    std::filesystem::current_path(cwd);
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
    return end;
}
}

TEST_CASE("A slave of an AdditiveManufacturingProblem that does not converge", "[nonconvergence]")
{
    auto end = runPrint("", "");
    CHECK(end.normal);
    CHECK(end.warnings > 0);
    end = runPrint("stoponnonconvergence", "");
    CHECK(end.error);
    CHECK_FALSE(end.escaped);
    end = runPrint("", "stoponnonconvergence");
    CHECK(end.error);
    CHECK_FALSE(end.escaped);
}
