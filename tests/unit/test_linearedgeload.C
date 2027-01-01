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


// Unit test of LinearEdgeLoad in global coordinates (formulation 1): the load along the segment sc-ec, none off it

#include "engngm.h"
#include "domain.h"
#include "timestep.h"
#include "boundaryload.h"
#include "floatarray.h"
#include "oofemtxtdatareader.h"
#include "util.h"
#include "logger.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <system_error>

using namespace oofem;

TEST_CASE("LinearEdgeLoad in global coordinates gives no load off its segment", "[loads]")
{
    // a bar from (1, 0) to (3, 0) and a load from -1 at sc = (1, 0) to -3 at ec = (2, 0) in z: its first half
    static const auto processTag = std::random_device {}();
    const std::string base = "oofem_test_linearedgeload_" + std::to_string(processTag);
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    {
        std::ofstream f(in);
        f << out.string() << "\nlinear edge load\nLinearStatic nsteps 1 nmodules 0\ndomain 2dTruss\nOutputManager\n"
          << "ndofman 2 nelem 1 ncrosssect 1 nmat 1 nbc 2 nic 0 nltf 1 nset 3\n"
          << "node 1 coords 3 1. 0. 0.\nnode 2 coords 3 3. 0. 0.\ntruss2d 1 nodes 2 1 2\n"
          << "SimpleCS 1 area 1. material 1 set 1\nIsoLE 1 d 1. E 1000. n 0.3 tAlpha 0.\n"
          << "BoundaryCondition 1 loadTimeFunction 1 dofs 2 1 3 values 2 0 0 set 2\n"
          << "LinearEdgeLoad 2 loadTimeFunction 1 dofs 2 1 3 components 4 0 -1 0 -3 formulation 1 sc 3 1 0 0 ec 3 2 0 0 set 3\n"
          << "ConstantFunction 1 f(t) 1.0\nSet 1 allElements\nSet 2 nodes 2 1 2\nSet 3 elementedges 2 1 1\n";
    }
    {
        OOFEMTXTDataReader dr(in.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        TimeStep *tStep = problem->giveNextStep();
        auto *load = dynamic_cast< BoundaryLoad * >( problem->giveDomain(1)->giveLoad(2) );
        REQUIRE(load);
        FloatArray value;
        // on the segment: linear between the values at sc and ec
        load->computeValueAt(value, tStep, FloatArray::fromIniList( { 1.5, 0., 0. } ), VM_Total);
        REQUIRE(value.giveSize() == 2);
        CHECK(std::fabs(value.at(2) + 2.) < 1.e-12);
        // beyond ec on its line, and off the line: no load (it was extrapolated, -5 at x = 3)
        load->computeValueAt(value, tStep, FloatArray::fromIniList( { 3., 0., 0. } ), VM_Total);
        CHECK(value.at(1) == 0.);
        CHECK(value.at(2) == 0.);
        load->computeValueAt(value, tStep, FloatArray::fromIniList( { 1.5, 0.5, 0. } ), VM_Total);
        CHECK(value.at(1) == 0.);
        CHECK(value.at(2) == 0.);
        // more points off the segment: no more warnings (one was given above; it came at every evaluation, i.e. at
        // every integration point of every assembly)
        int w0, e0, w1, e1;
        oofem_logger.getNumberOfWarningsAndErrors(w0, e0);
        for ( int i = 0; i < 3; i++ ) {
            load->computeValueAt(value, tStep, FloatArray::fromIniList( { 3., 0., 0. } ), VM_Total);
        }
        oofem_logger.getNumberOfWarningsAndErrors(w1, e1);
        CHECK(w1 == w0);
    }
    std::error_code ec;
    std::filesystem::remove(in, ec);
    std::filesystem::remove(out, ec);
}
