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


// Unit test of the transport elements: computeNumberOfDofs gives the number of unknowns of the element (the size of its
// location array), which the legacy load paths use to size the element vectors

#include "engngm.h"
#include "domain.h"
#include "element.h"
#include "oofemtxtdatareader.h"
#include "unknownnumberingscheme.h"
#include "intarray.h"
#include "util.h"

#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <system_error>
#include <tuple>
#include <utility>

using namespace oofem;

namespace {
/// The number of unknowns of one element (keyword, domain type, number of nodes: 4 or 8 for a quadrilateral in the plane
/// z = 0, 20 for a brick whose nodes are only distinct points: the location array needs no geometry) and its
/// computeNumberOfDofs.
std::pair< int, int >dofs(const std::string &element, const std::string &domainType, int nnodes)
{
    static const auto processTag = std::random_device {}();
    static int count = 0;
    const std::string base = "oofem_test_transportdofs_" + std::to_string(processTag) + "_" + std::to_string(++count);
    const auto in = std::filesystem::temp_directory_path() / ( base + ".in" );
    const auto out = std::filesystem::temp_directory_path() / ( base + ".out" );
    const double xy[ 8 ][ 2 ] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 }, { 0.5, 0 }, { 1, 0.5 }, { 0.5, 1 }, { 0, 0.5 } };
    {
        std::ofstream f(in);
        f << out.string() << "\ndofs\nStationaryProblem nsteps 1 nmodules 0\ndomain " << domainType << "\nOutputManager\n"
          << "ndofman " << nnodes << " nelem 1 ncrosssect 1 nmat 1 nbc 0 nic 0 nltf 1 nset 1\n";
        for ( int i = 0; i < nnodes; i++ ) {
            if ( nnodes <= 8 ) {
                f << "node " << i + 1 << " coords 3 " << xy [ i ] [ 0 ] << " " << xy [ i ] [ 1 ] << " 0\n";
            } else {
                f << "node " << i + 1 << " coords 3 " << 0.1 * i << " " << 0.2 * ( i % 3 ) << " " << 0.3 * ( i % 5 ) << "\n";
            }
        }
        f << element << " 1 nodes " << nnodes;
        for ( int i = 1; i <= nnodes; i++ ) {
            f << " " << i;
        }
        f << "\nSimpleTransportCS 1 thickness 1. mat 1 set 1\nIsoHeat 1 d 1. k 1. c 1.\nConstantFunction 1 f(t) 1.0\n"
          << "Set 1 allElements\n";
    }
    std::pair< int, int >answer;
    {
        OOFEMTXTDataReader dr(in.string() );
        auto problem = InstanciateProblem(dr, _processor, 0);
        problem->checkProblemConsistency();
        problem->init();
        Element *e = problem->giveDomain(1)->giveElement(1);
        IntArray loc;
        e->giveLocationArray(loc, EModelDefaultEquationNumbering() );
        answer = { loc.giveSize(), e->computeNumberOfDofs() };
    }
    std::error_code ec;
    std::filesystem::remove(in, ec);
    std::filesystem::remove(out, ec);
    return answer;
}
}

TEST_CASE("Transport elements: computeNumberOfDofs is the number of unknowns", "[transport]")
{
    // qquad1ht, qquad1mt gave 4 and qquad1hmt 8 (the numbers of the linear element), qbrick1mt 40
    for ( auto [ element, domainType, nnodes ] : { std::tuple< std::string, std::string, int > { "quad1ht", "heattransfer", 4 },
                                                  { "quad1mt", "mass1transfer", 4 }, { "quad1hmt", "hema1", 4 },
                                                  { "qquad1ht", "heattransfer", 8 }, { "qquad1mt", "mass1transfer", 8 },
                                                  { "qquad1hmt", "hema1", 8 }, { "qbrick1ht", "heattransfer", 20 },
                                                  { "qbrick1mt", "mass1transfer", 20 }, { "qbrick1hmt", "hema1", 20 } } ) {
        INFO(element);
        auto [ unknowns, count ] = dofs(element, domainType, nnodes);
        CHECK(count == unknowns);
    }
}
