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
 * Unit tests of FloatMatrix::solveForRhs (vector and matrix right-hand sides): regular systems are solved,
 * singular ones are refused (false). The singular cases have the zero pivot in the last row, which the
 * elimination loop of the built-in solver (used without LAPACK) does not check, or are 1x1. The tolerance of the
 * pivots of the built-in solver is relative to the largest coefficient of the matrix.
 */
#include "floatmatrix.h"
#include "floatarray.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

using namespace oofem;
using Catch::Matchers::WithinAbs;

namespace {
FloatMatrix matrix(int n, std::initializer_list< double > rowwise)
{
    FloatMatrix a(n, n);
    auto v = rowwise.begin();
    for ( int i = 1; i <= n; i++ ) {
        for ( int j = 1; j <= n; j++ ) {
            a.at(i, j) = * v++;
        }
    }
    return a;
}
}

TEST_CASE("solveForRhs solves a regular system", "[floatmatrix]")
{
    // x = (1, -2, 3)
    FloatMatrix a = matrix(3, { 4., 1., 0., 1., 3., 1., 0., 1., 2. });
    FloatArray b = FloatArray::fromIniList({ 2., -2., 4. });
    FloatArray x;
    FloatMatrix a1 = a;
    REQUIRE(a1.solveForRhs(b, x));
    CHECK_THAT(x.at(1), WithinAbs(1., 1.e-12));
    CHECK_THAT(x.at(2), WithinAbs(-2., 1.e-12));
    CHECK_THAT(x.at(3), WithinAbs(3., 1.e-12));

    FloatMatrix bm(3, 2), xm;
    for ( int i = 1; i <= 3; i++ ) {
        bm.at(i, 1) = b.at(i);
        bm.at(i, 2) = 2. * b.at(i);
    }
    FloatMatrix a2 = a;
    REQUIRE(a2.solveForRhs(bm, xm));
    CHECK_THAT(xm.at(3, 1), WithinAbs(3., 1.e-12));
    CHECK_THAT(xm.at(2, 2), WithinAbs(-4., 1.e-12));
}

TEST_CASE("solveForRhs refuses a matrix singular in the last pivot", "[floatmatrix]")
{
    // the second row is twice the first one: the elimination leaves an exact zero in the last pivot
    FloatMatrix a = matrix(2, { 1., 2., 2., 4. });
    FloatArray b = FloatArray::fromIniList({ 1., 1. }), x;
    FloatMatrix a1 = a;
    CHECK_FALSE(a1.solveForRhs(b, x));

    FloatMatrix bm(2, 1), xm;
    bm.at(1, 1) = 1.;
    bm.at(2, 1) = 1.;
    FloatMatrix a2 = a;
    CHECK_FALSE(a2.solveForRhs(bm, xm));

    // the same in 3x3: the third row is the sum of the first two (exact arithmetic, factors 1/2 and -1)
    FloatMatrix c = matrix(3, { 1., 1., 0., 1., 0., 1., 2., 1., 1. });
    FloatArray d = FloatArray::fromIniList({ 1., 2., 3. });
    CHECK_FALSE(c.solveForRhs(d, x));
}

TEST_CASE("solveForRhs refuses a zero 1x1 matrix", "[floatmatrix]")
{
    FloatMatrix a(1, 1);
    a.zero();
    FloatArray b = FloatArray::fromIniList({ 1. }), x;
    CHECK_FALSE(a.solveForRhs(b, x));

    FloatMatrix c(1, 1);
    c.at(1, 1) = 4.;
    REQUIRE(c.solveForRhs(b, x));
    CHECK_THAT(x.at(1), WithinAbs(0.25, 1.e-15));
}

TEST_CASE("solveForRhs: the pivot tolerance is relative to the largest coefficient", "[floatmatrix]")
{
    // a regular system with coefficients of order 1e-25 (an absolute tolerance of 1e-20 refused it): x = (1, -2, 3)
    const double s = 1.e-25;
    FloatMatrix a = matrix(3, { 4. * s, 1. * s, 0., 1. * s, 3. * s, 1. * s, 0., 1. * s, 2. * s });
    FloatArray b = FloatArray::fromIniList({ 2. * s, -2. * s, 4. * s }), x;
    REQUIRE(a.solveForRhs(b, x));
    CHECK_THAT(x.at(1), WithinAbs(1., 1.e-12));
    CHECK_THAT(x.at(2), WithinAbs(-2., 1.e-12));
    CHECK_THAT(x.at(3), WithinAbs(3., 1.e-12));

    FloatMatrix bm(3, 1), xm;
    for ( int i = 1; i <= 3; i++ ) {
        bm.at(i, 1) = b.at(i);
    }
    FloatMatrix a2 = matrix(3, { 4. * s, 1. * s, 0., 1. * s, 3. * s, 1. * s, 0., 1. * s, 2. * s });
    REQUIRE(a2.solveForRhs(bm, xm));
    CHECK_THAT(xm.at(2, 1), WithinAbs(-2., 1.e-12));

#ifndef __LAPACK_MODULE
    // a last pivot of 1e-10 next to a coefficient of 1e12 (a ratio of 1e-22, below the relative tolerance 1e-20):
    // refused by the built-in solver (an absolute tolerance of 1e-20 accepted it); LAPACK refuses exact zero
    // pivots only and solves this diagonal system, hence the condition
    FloatMatrix c = matrix(2, { 1.e12, 0., 0., 1.e-10 });
    FloatArray d = FloatArray::fromIniList({ 1., 1. });
    CHECK_FALSE(c.solveForRhs(d, x));
    FloatMatrix dm(2, 1);
    dm.at(1, 1) = 1.;
    dm.at(2, 1) = 1.;
    FloatMatrix c2 = matrix(2, { 1.e12, 0., 0., 1.e-10 });
    CHECK_FALSE(c2.solveForRhs(dm, xm));
#endif
}
