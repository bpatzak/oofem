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


// Unit tests of elements made in the code, not read from the input (as by the remeshing of PFEM): their label and
// parallel mode, and the maps of the element and dof manager labels of the domain when the lists shrink

#include "domain.h"
#include "dummyengngm.h"
#include "element.h"
#include "dofmanager.h"
#include "classfactory.h"
#include "error.h"

#include <catch2/catch_test_macros.hpp>
#include <memory>

using namespace oofem;

TEST_CASE("An element made in the code has its number as label and is local", "[domain]")
{
    DummyEngngModel model(1);
    Domain domain(1, 0, & model);
    auto elem = classFactory.createElement("truss1d", 7, & domain);
    REQUIRE(elem);
    // both were left uninitialised (initializeFrom sets them): Domain::setElement filed the element under a random
    // label, and the assembly skipped it as remote at random
    CHECK(elem->giveGlobalNumber() == 7);
    CHECK(elem->giveParallelMode() == Element_local);
}

TEST_CASE("The labels of the elements removed by resizeElements are forgotten", "[domain]")
{
    DummyEngngModel model(1);
    Domain domain(1, 0, & model);
    domain.resizeElements(3);
    for ( int i = 1; i <= 3; i++ ) {
        domain.setElement(i, classFactory.createElement("truss1d", i, & domain) );
    }
    CHECK(domain.giveElementPlaceInArray(3) == 3);
    // a new mesh of fewer elements (as PFEM makes in each step): the label 3 pointed beyond the list
    domain.resizeElements(2);
    for ( int i = 1; i <= 2; i++ ) {
        domain.setElement(i, classFactory.createElement("truss1d", i, & domain) );
    }
    CHECK(domain.giveElementPlaceInArray(2) == 2);
    CHECK_THROWS_AS(domain.giveElementPlaceInArray(3), RuntimeException);
}

TEST_CASE("The labels of the dof managers removed by resizeDofManagers are forgotten", "[domain]")
{
    DummyEngngModel model(1);
    Domain domain(1, 0, & model);
    domain.resizeDofManagers(3);
    for ( int i = 1; i <= 3; i++ ) {
        domain.setDofManager(i, classFactory.createDofManager("node", i, & domain) );
    }
    CHECK(domain.giveDofManPlaceInArray(3) == 3);
    // as PFEM removes the corner nodes of the bounding box after the triangulation
    domain.resizeDofManagers(2);
    CHECK(domain.giveDofManPlaceInArray(2) == 2);
    CHECK_THROWS_AS(domain.giveDofManPlaceInArray(3), RuntimeException);
}

TEST_CASE("The label of a component replaced by one of another label is forgotten", "[domain]")
{
    // setElement and setDofManager filed the label of the new component and kept the one of the component it replaced,
    // which then led to a place that holds another component
    DummyEngngModel model(1);
    Domain domain(1, 0, & model);
    domain.resizeElements(2);
    domain.resizeDofManagers(2);
    for ( int i = 1; i <= 2; i++ ) {
        domain.setElement(i, classFactory.createElement("truss1d", i, & domain) );
        domain.setDofManager(i, classFactory.createDofManager("node", i, & domain) );
    }
    // place 2: an element and a node labelled 5 (made with the number 5, their label)
    domain.setElement(2, classFactory.createElement("truss1d", 5, & domain) );
    domain.setDofManager(2, classFactory.createDofManager("node", 5, & domain) );
    CHECK(domain.giveElementPlaceInArray(5) == 2);
    CHECK(domain.giveDofManPlaceInArray(5) == 2);
    CHECK_THROWS_AS(domain.giveElementPlaceInArray(2), RuntimeException);
    CHECK_THROWS_AS(domain.giveDofManPlaceInArray(2), RuntimeException);
    CHECK(domain.giveElementPlaceInArray(1) == 1);
}
