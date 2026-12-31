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
 * Unit tests of the flag stoponnonconvergence of the engineering models: a solution step whose nonlinear solver does
 * not converge gives a warning and the analysis goes on with the state reached (the default), or an error with the
 * flag. A cantilever of four corotational beams (libeam2dNL nlgeo 1) rolled up into a circle by an end moment in one
 * step, with too few iterations: StaticStructural with NRSolver (the solver throws a ConvergenceException) and with
 * CALM (the solver returns the status; it was reported as converged), and NonLinearStatic with CALM (it said
 * "Equilibrium reached").
 */
#include "engngm.h"
#include "oofemtxtdatareader.h"
#include "util.h"
#include "logger.h"
#include "convergenceexception.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <system_error>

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

/// Runs the cantilever with the given analysis record (reference: the end moment is the reference load of the arc
/// length); true when it ends normally, false when it stops with an error. warnings: the number of warnings issued.
bool runs(const std::string &analysis, bool reference = false, int *warnings = nullptr)
{
    const double M = 2. * M_PI * 210e9 * 8.33333333333e-06 / 3.2;
    std::ostringstream s;
    s.precision(17);
    s << "nonconvergence\n" << analysis << "\ndomain 2dBeam\nOutputManager\n"
      << "ndofman 5 nelem 4 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 2 nset 3\n";
    for ( int i = 0; i < 5; i++ ) {
        s << "node " << i + 1 << " coords 3 " << 0.8 * i << " 0. 0.\n";
    }
    for ( int i = 0; i < 4; i++ ) {
        s << "libeam2dNL " << i + 1 << " nodes 2 " << i + 1 << " " << i + 2 << " nlgeo 1\n";
    }
    s << "SimpleCS 1 area 0.01 Iy 8.33333333333e-06 beamShearCoeff 0.833333 material 1 set 1\n"
      << "IsoLE 1 d 0. E 210e9 n 0. tAlpha 0.\n"
      << "BoundaryCondition 1 loadTimeFunction 2 dofs 3 1 3 5 values 3 0. 0. 0. set 2\n"
      << "NodalLoad 2 loadTimeFunction 1 dofs 1 5 components 1 " << M << " set 3" << ( reference ? " reference" : "" ) << "\n"
      << "PiecewiseLinFunction 1 t 2 0. 1. f(t) 2 0. 1.\nConstantFunction 2 f(t) 1.0\n"
      << "Set 1 allElements\nSet 2 nodes 1 1\nSet 3 nodes 1 5\n";
    Model m;
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_nonconvergence_" + std::to_string(processTag) + "_" + std::to_string(++count);
    m.in = std::filesystem::temp_directory_path() / ( base + ".in" );
    m.out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream file(m.in);
        file << m.out.string() << "\n" << s.str();
    }
    int w0, e0, w1, e1;
    oofem_logger.getNumberOfWarningsAndErrors(w0, e0);
    try {
        OOFEMTXTDataReader dr(m.in.string() );
        m.problem = InstanciateProblem(dr, _processor, 0);
        m.problem->checkProblemConsistency();
        m.problem->init();
        m.problem->solveYourself();
    } catch ( const std::exception & ) {
        return false;
    }
    oofem_logger.getNumberOfWarningsAndErrors(w1, e1);
    if ( warnings ) {
        *warnings = w1 - w0;
    }
    return true;
}

const std::string nr = "StaticStructural nsteps 1 deltat 1.0 rtolf 1e-10 maxiter 3 manrmsteps 1 nmodules 0";
const std::string calm = "StaticStructural nsteps 1 deltat 1.0 solverType \"calm\" stepLength 10. minStepLength 5. maxiter 3 "
                         "reqiterations 2 rtolv 1e-10 Psi 0.0 manrmsteps 1 nmodules 0";
const std::string nlscalm = "NonLinearStatic nsteps 1 controlmode 0 rtolv 1e-10 maxiter 3 stepLength 10. minsteplength 5. "
                            "Psi 0.0 manrmsteps 1 reqiterations 2 nmodules 0";
}

TEST_CASE("A step that does not converge gives a warning by default", "[nonconvergence]")
{
    // the analysis ends normally, with a warning (CALM warns itself too)
    int warnings = 0;
    CHECK(runs(nr, false, & warnings) );
    CHECK(warnings >= 1);
    CHECK(runs(calm, true, & warnings) );
    CHECK(warnings >= 1);
    CHECK(runs(nlscalm, true, & warnings) );
    CHECK(warnings >= 1);
}

TEST_CASE("A step that does not converge is an error with stoponnonconvergence", "[nonconvergence]")
{
    CHECK_FALSE(runs(nr + " stoponnonconvergence") );
    CHECK_FALSE(runs(calm + " stoponnonconvergence", true) );
    CHECK_FALSE(runs(nlscalm + " stoponnonconvergence", true) );
    // a step that converges is no error with the flag
    CHECK(runs("StaticStructural nsteps 8 deltat 1.0 rtolf 1e-6 atolf 1e-3 maxiter 30 manrmsteps 1 nmodules 0 stoponnonconvergence") );
}

namespace {
/// How a staggered run ended: normally (and whether the second slave was solved), by an error, or by the
/// ConvergenceException of the first slave escaping.
struct StaggeredEnd {
    bool normal = false, error = false, escaped = false, secondSolved = false;
};

/**
 * Runs a staggered problem whose first slave is the cantilever of runs (StaticStructural with NRSolver, too few
 * iterations) and whose second slave is the same cantilever under a small moment (it converges), with the given flags
 * of the staggered problem and of the first slave.
 */
StaggeredEnd runStaggered(const std::string &masterFlag, const std::string &slaveFlag)
{
    const double M = 2. * M_PI * 210e9 * 8.33333333333e-06 / 3.2;
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_nonconvergence_st_" + std::to_string(processTag) + "_" + std::to_string(++count);
    const auto dir = std::filesystem::temp_directory_path();
    const auto master = dir / ( base + ".in" ), slave = dir / ( base + "_slave.in" ), slave2 = dir / ( base + "_slave2.in" );
    const auto masterOut = dir / ( base + ".out" ), slaveOut = dir / ( base + "_slave.out" ), slave2Out = dir / ( base + "_slave2.out" );
    // the slaves: the cantilever with the end moment (too few iterations, and its flag) and with a small one
    auto writeSlave = [ & ](const std::filesystem::path &file, const std::filesystem::path &out, int maxiter,
                            double moment, const std::string &flag) {
        std::ofstream f(file);
        f.precision(17);
        f << out.string() << "\nslave\nStaticStructural nsteps 1 deltat 1.0 rtolf 1e-10 maxiter " << maxiter
          << " manrmsteps 1 nmodules 0 " << flag << "\ndomain 2dBeam\nOutputManager tstep_all dofman_all\n"
          << "ndofman 5 nelem 4 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 2 nset 3\n";
        for ( int i = 0; i < 5; i++ ) {
            f << "node " << i + 1 << " coords 3 " << 0.8 * i << " 0. 0.\n";
        }
        for ( int i = 0; i < 4; i++ ) {
            f << "libeam2dNL " << i + 1 << " nodes 2 " << i + 1 << " " << i + 2 << " nlgeo 1\n";
        }
        f << "SimpleCS 1 area 0.01 Iy 8.33333333333e-06 beamShearCoeff 0.833333 material 1 set 1\n"
          << "IsoLE 1 d 0. E 210e9 n 0. tAlpha 0.\n"
          << "BoundaryCondition 1 loadTimeFunction 2 dofs 3 1 3 5 values 3 0. 0. 0. set 2\n"
          << "NodalLoad 2 loadTimeFunction 1 dofs 1 5 components 1 " << moment << " set 3\n"
          << "PiecewiseLinFunction 1 t 2 0. 1. f(t) 2 0. 1.\nConstantFunction 2 f(t) 1.0\n"
          << "Set 1 allElements\nSet 2 nodes 1 1\nSet 3 nodes 1 5\n";
    };
    writeSlave(slave, slaveOut, 3, M, slaveFlag);
    writeSlave(slave2, slave2Out, 30, 1000., "");
    {
        std::ofstream f(master);
        f << masterOut.string() << "\nstaggered\nStaggeredProblem nsteps 1 deltat 1. prob1 \"" << slave.string() << "\" prob2 \""
          << slave2.string() << "\" " << masterFlag << "\n";
    }
    StaggeredEnd end;
    try {
        OOFEMTXTDataReader dr(master.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        problem->solveYourself();
        end.normal = true;
    } catch ( const ConvergenceException & ) {
        end.escaped = true;
    } catch ( const std::exception & ) {
        end.error = true;
    }
    {
        // the output of the second slave has its step (the slaves after the one that failed are solved too)
        std::ifstream f(slave2Out);
        std::stringstream text;
        text << f.rdbuf();
        end.secondSolved = text.str().find("Output for time") != std::string::npos;
    }
    std::error_code ec;
    for ( const auto &p : { master, slave, slave2, masterOut, slaveOut, slave2Out } ) {
        std::filesystem::remove(p, ec);
    }
    return end;
}
}

TEST_CASE("A slave of a staggered problem that does not converge", "[nonconvergence]")
{
    // the exception of the slave's NRSolver escaped and ended the run; now a warning, and the second slave is solved,
    // or an error with the flag of the staggered problem or of the slave
    auto end = runStaggered("", "");
    CHECK(end.normal);
    CHECK(end.secondSolved);
    end = runStaggered("stoponnonconvergence", "");
    CHECK(end.error);
    CHECK_FALSE(end.escaped);
    end = runStaggered("", "stoponnonconvergence");
    CHECK(end.error);
    CHECK_FALSE(end.escaped);
}

namespace {
/**
 * Runs a staggered problem whose time steps are those of its first slave (timeDefinedByProb 1; EngngModel's
 * initializeFrom is not called then, and its stoponnonconvergence was ignored) and whose slaves are the cantilever of
 * runs with too few iterations and under a small moment; true when it ends normally, false when it stops with an
 * error of the non-convergence report.
 */
bool runsStaggeredTimeDefinedByProb(const std::string &masterFlag)
{
    const double M = 2. * M_PI * 210e9 * 8.33333333333e-06 / 3.2;
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_nonconvergence_tp_" + std::to_string(processTag) + "_" + std::to_string(++count);
    const auto dir = std::filesystem::temp_directory_path();
    const auto master = dir / ( base + ".in" ), slave = dir / ( base + "_slave.in" ), slave2 = dir / ( base + "_slave2.in" );
    const auto masterOut = dir / ( base + ".out" ), slaveOut = dir / ( base + "_slave.out" ), slave2Out = dir / ( base + "_slave2.out" );
    auto writeSlave = [ & ](const std::filesystem::path &file, const std::filesystem::path &out, int maxiter, double moment) {
        std::ofstream f(file);
        f.precision(17);
        f << out.string() << "\nslave\nStaticStructural nsteps 1 deltat 1.0 rtolf 1e-10 maxiter " << maxiter
          << " manrmsteps 1 nmodules 0\ndomain 2dBeam\nOutputManager\n"
          << "ndofman 5 nelem 4 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 2 nset 3\n";
        for ( int i = 0; i < 5; i++ ) {
            f << "node " << i + 1 << " coords 3 " << 0.8 * i << " 0. 0.\n";
        }
        for ( int i = 0; i < 4; i++ ) {
            f << "libeam2dNL " << i + 1 << " nodes 2 " << i + 1 << " " << i + 2 << " nlgeo 1\n";
        }
        f << "SimpleCS 1 area 0.01 Iy 8.33333333333e-06 beamShearCoeff 0.833333 material 1 set 1\n"
          << "IsoLE 1 d 0. E 210e9 n 0. tAlpha 0.\n"
          << "BoundaryCondition 1 loadTimeFunction 2 dofs 3 1 3 5 values 3 0. 0. 0. set 2\n"
          << "NodalLoad 2 loadTimeFunction 1 dofs 1 5 components 1 " << moment << " set 3\n"
          << "PiecewiseLinFunction 1 t 2 0. 1. f(t) 2 0. 1.\nConstantFunction 2 f(t) 1.0\n"
          << "Set 1 allElements\nSet 2 nodes 1 1\nSet 3 nodes 1 5\n";
    };
    writeSlave(slave, slaveOut, 3, M);
    writeSlave(slave2, slave2Out, 30, 1000.);
    {
        std::ofstream f(master);
        f << masterOut.string() << "\nstaggered\nStaggeredProblem nsteps 1 timeDefinedByProb 1 prob1 \"" << slave.string()
          << "\" prob2 \"" << slave2.string() << "\" " << masterFlag << "\n";
    }
    bool normal = false;
    try {
        OOFEMTXTDataReader dr(master.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        problem->solveYourself();
        normal = true;
    } catch ( const RuntimeException &e ) {
        // only the error of the non-convergence report counts as the expected end
        CHECK(std::string( e.what() ).find("stoponnonconvergence") != std::string::npos);
    }
    std::error_code ec;
    for ( const auto &p : { master, slave, slave2, masterOut, slaveOut, slave2Out } ) {
        std::filesystem::remove(p, ec);
    }
    return normal;
}
}

TEST_CASE("stoponnonconvergence of a staggered problem with the time steps of a slave", "[nonconvergence]")
{
    CHECK(runsStaggeredTimeDefinedByProb("") );
    CHECK_FALSE(runsStaggeredTimeDefinedByProb("stoponnonconvergence") );
}
