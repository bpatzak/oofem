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


// Unit test of PiecewiseLinFunction: the values between, at and outside its dates

#include "piecewiselinfunction.h"
#include "domain.h"
#include "dummyengngm.h"
#include "dynamicinputrecord.h"
#include "floatarray.h"
#include "classfactory.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>

using namespace oofem;

TEST_CASE("PiecewiseLinFunction outside its dates gives the closest value", "[functions]")
{
    DummyEngngModel model(1);
    Domain domain(1, 0, & model);
    auto f = classFactory.createFunction(_IFT_PiecewiseLinFunction_Name, 1, & domain);
    REQUIRE(f);
    auto ir = std::make_shared< DynamicInputRecord >();
    ir->setField(FloatArray::fromIniList({ 1., 3. }), _IFT_PiecewiseLinFunction_t);
    ir->setField(FloatArray::fromIniList({ 10., 30. }), _IFT_PiecewiseLinFunction_ft);
    f->initializeFrom(ir);
    CHECK(std::fabs(f->evaluateAtTime(2.) - 20.) < 1.e-12);
    CHECK(f->evaluateAtTime(3.) == 30.);
    // before the first date the value at it (the first date itself, 1, was returned), after the last one the last
    // value; both with a warning
    CHECK(f->evaluateAtTime(0.) == 10.);
    CHECK(f->evaluateAtTime(5.) == 30.);
    CHECK(f->evaluateVelocityAtTime(0.) == 0.);
}
