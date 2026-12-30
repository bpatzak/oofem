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
 * Unit tests of FloatMatrix::jaco_ (eigenvalues and eigenvectors of a symmetric matrix by the Jacobi method): it
 * returned 0 (false) also on success, so a caller could not use its result to detect a failure. It returns true
 * now, also for the zero matrix (zero eigenvalues, unit eigenvectors); A v = lambda v with orthonormal v, the
 * matrix is preserved. A matrix with an entry that is not finite gives false.
 */
#include "floatmatrix.h"
#include "floatarray.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <limits>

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

/// A v_i = lambda_i v_i and v^T v = I, the matrix unchanged.
void checkEigen(const FloatMatrix &a)
{
    FloatMatrix copy(a), v;
    FloatArray lambda;
    REQUIRE(copy.jaco_(lambda, v, 12) );
    const int n = a.giveNumberOfRows();
    REQUIRE(lambda.giveSize() == n);
    REQUIRE(v.giveNumberOfRows() == n);
    REQUIRE(v.giveNumberOfColumns() == n);
    for ( int i = 1; i <= n; i++ ) {
        for ( int j = 1; j <= n; j++ ) {
            CHECK(copy.at(i, j) == a.at(i, j) );
            double av = 0., vtv = 0.;
            for ( int k = 1; k <= n; k++ ) {
                av += a.at(i, k) * v.at(k, j);
                vtv += v.at(k, i) * v.at(k, j);
            }
            CHECK_THAT(av, WithinAbs(lambda.at(j) * v.at(i, j), 1.e-10) );
            CHECK_THAT(vtv, WithinAbs(i == j ? 1. : 0., 1.e-12) );
        }
    }
}
}

TEST_CASE("FloatMatrix::jaco_ returns true and the eigenpairs", "[floatmatrix]")
{
    SECTION("2x2") {
        checkEigen(matrix(2, { 2., 1., 1., 3. }) );
    }
    SECTION("3x3") {
        checkEigen(matrix(3, { 4., 1., -2., 1., 2., 0.5, -2., 0.5, 3. }) );
    }
    SECTION("singular 3x3 (a covariance of points in a plane)") {
        checkEigen(matrix(3, { 1., 1., 0., 1., 1., 0., 0., 0., 2. }) );
    }
    SECTION("diagonal") {
        checkEigen(matrix(3, { 1., 0., 0., 0., 5., 0., 0., 0., -2. }) );
    }
    SECTION("not finite") {
        FloatMatrix a = matrix(2, { 1., std::numeric_limits< double >::quiet_NaN(), std::numeric_limits< double >::quiet_NaN(), 1. }), v;
        FloatArray lambda;
        CHECK_FALSE(a.jaco_(lambda, v, 12) );
        FloatMatrix b = matrix(2, { std::numeric_limits< double >::infinity(), 0., 0., 1. });
        CHECK_FALSE(b.jaco_(lambda, v, 12) );
    }
    SECTION("zero matrix") {
        FloatMatrix z(3, 3), v;
        FloatArray lambda;
        REQUIRE(z.jaco_(lambda, v, 12) );
        for ( int i = 1; i <= 3; i++ ) {
            CHECK(lambda.at(i) == 0.);
            for ( int j = 1; j <= 3; j++ ) {
                CHECK(v.at(i, j) == ( i == j ? 1. : 0. ) );
            }
        }
    }
}
