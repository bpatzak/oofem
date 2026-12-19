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


// Unit tests of BCTracker: the records of the loads of the elements are built once and must be rebuilt
// (reset) when the elements of the domain change, e.g. after a load balancing migration

#include "bctracker.h"
#include "domain.h"
#include "dummyengngm.h"

#include <catch2/catch_test_macros.hpp>
#include <stdexcept>

using namespace oofem;

TEST_CASE("BCTracker rebuilds its element records after reset", "[bctracker]")
{
    DummyEngngModel model(1);
    Domain domain(1, 0, & model);
    domain.resizeElements(2);
    BCTracker *tracker = domain.giveBCTracker();

    // records for the two elements, without any load
    REQUIRE( tracker->getElementRecords(2).empty() );
    REQUIRE_THROWS_AS( tracker->getElementRecords(3), std :: out_of_range );

    // a third element: the records built before do not know it
    domain.resizeElements(3);
    REQUIRE_THROWS_AS( tracker->getElementRecords(3), std :: out_of_range );

    // after reset the records are built again for the current elements
    tracker->reset();
    REQUIRE( tracker->getElementRecords(3).empty() );
}
