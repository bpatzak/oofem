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
