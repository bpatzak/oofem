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
 *               Copyright (C) 1993 - 2026   Borek Patzak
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
 * The large deformation kinematics of Solid3d (src/sm/Elements/elementtraits.h: defGrad, addForcesF, stiffnessF; the
 * total Lagrangian formulation of the fixed size loops, Solid3dLoop) against the dense displacement gradient matrix BH
 * of Structural3DElement::computeBHmatrixAt (rows du/dx, dv/dy, dw/dz, dv/dz, du/dz, du/dy, dw/dy, dw/dx, dv/dx),
 * written out here independently, and with the number type Lanes<4> against double exactly (the batched path will
 * evaluate them with Lanes). Built with the vector extension types of Lanes and with its plain arrays
 * (OOFEM_LANES_NO_VECTOR_EXT), without FMA contraction (-ffp-contract=off, see CMakeLists.txt) for the exact
 * comparisons.
 */
#include <catch2/catch_test_macros.hpp>

#include "sm/Elements/elementtraits.h"

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

using namespace oofem;

namespace {
constexpr int W = 4;
typedef Lanes< W >R;

/// Random dN/dx, unknowns, first Piola-Kirchhoff stresses and dP/dF at NIP points of W elements with NN nodes.
template< int NN, int NIP >
struct Data {
    static constexpr int NDOF = 3 * NN;
    double d [ W ] [ NIP ] [ 3 ] [ NN ], u [ W ] [ NDOF ], P [ W ] [ NIP ] [ 9 ], A [ W ] [ NIP ] [ 81 ], dV [ W ] [ NIP ];

    explicit Data(bool symmetricA)
    {
        std::mt19937 gen(7);
        std::uniform_real_distribution< double >r(-1., 1.);
        for ( int e = 0; e < W; e++ ) {
            for ( int k = 0; k < NDOF; k++ ) {
                u [ e ] [ k ] = 0.3 * r(gen);
            }
            for ( int ip = 0; ip < NIP; ip++ ) {
                dV [ e ] [ ip ] = 0.5 + 0.25 * r(gen);
                for ( int j = 0; j < 3; j++ ) {
                    for ( int a = 0; a < NN; a++ ) {
                        d [ e ] [ ip ] [ j ] [ a ] = r(gen);
                    }
                }
                for ( int k = 0; k < 9; k++ ) {
                    P [ e ] [ ip ] [ k ] = r(gen);
                }
                for ( int i = 0; i < 9; i++ ) {
                    for ( int j = 0; j < 9; j++ ) {
                        A [ e ] [ ip ] [ 9 * i + j ] = r(gen);
                    }
                }
                if ( symmetricA ) {
                    for ( int i = 0; i < 9; i++ ) {
                        for ( int j = 0; j < i; j++ ) {
                            A [ e ] [ ip ] [ 9 * i + j ] = A [ e ] [ ip ] [ 9 * j + i ];
                        }
                    }
                }
            }
        }
    }
};

/// The dense BH (9 x NDOF, row major) of Structural3DElement::computeBHmatrixAt from dN/dx.
template< int NN >
std::vector< double >denseBH(const double d [ 3 ] [ NN ])
{
    const int ndof = 3 * NN;
    std::vector< double >B(9 * ndof, 0.);
    auto at = [ & ] (int row, int col) -> double & { return B [ ( row - 1 ) * ndof + col - 1 ]; };
    for ( int i = 1; i <= NN; i++ ) {
        const double dx = d [ 0 ] [ i - 1 ], dy = d [ 1 ] [ i - 1 ], dz = d [ 2 ] [ i - 1 ];
        at(1, 3 * i - 2) = dx; // du/dx
        at(2, 3 * i - 1) = dy; // dv/dy
        at(3, 3 * i - 0) = dz; // dw/dz
        at(4, 3 * i - 1) = dz; // dv/dz
        at(7, 3 * i - 0) = dy; // dw/dy
        at(5, 3 * i - 2) = dz; // du/dz
        at(8, 3 * i - 0) = dx; // dw/dx
        at(6, 3 * i - 2) = dy; // du/dy
        at(9, 3 * i - 1) = dx; // dv/dx
    }
    return B;
}

/// |a - b| <= tol * max(1, |b|).
bool close(double a, double b, double tol = 1e-12)
{
    return std::fabs(a - b) <= tol * std::max(1., std::fabs(b) );
}

template< int NN, int NIP >
void checkAgainstDense(bool symmetric)
{
    typedef Solid3d< NN >K;
    constexpr int NDOF = 3 * NN;
    Data< NN, NIP >t(symmetric);
    for ( int e = 0; e < W; e++ ) {
        double Kf [ NDOF * NDOF ], f [ NDOF ] = { 0. };
        K :: template stiffnessF< NIP >(NIP, t.d [ e ], t.dV [ e ], & t.A [ e ] [ 0 ] [ 0 ], symmetric, Kf);
        std::vector< double >Kd(NDOF * NDOF, 0.), fd(NDOF, 0.);
        for ( int ip = 0; ip < NIP; ip++ ) {
            const auto B = denseBH< NN >(t.d [ e ] [ ip ]);
            // F = I + BH u
            double F [ 9 ];
            K :: defGrad(t.d [ e ] [ ip ], t.u [ e ], F);
            for ( int r = 0; r < 9; r++ ) {
                double h = r < 3 ? 1. : 0.;
                for ( int c = 0; c < NDOF; c++ ) {
                    h += B [ r * NDOF + c ] * t.u [ e ] [ c ];
                }
                CHECK(close(F [ r ], h) );
            }
            // f += BH^T P dV
            K :: addForcesF(t.d [ e ] [ ip ], t.P [ e ] [ ip ], t.dV [ e ] [ ip ], f);
            for ( int c = 0; c < NDOF; c++ ) {
                for ( int r = 0; r < 9; r++ ) {
                    fd [ c ] += B [ r * NDOF + c ] * t.P [ e ] [ ip ] [ r ] * t.dV [ e ] [ ip ];
                }
            }
            // K += BH^T A BH dV
            for ( int i = 0; i < NDOF; i++ ) {
                for ( int j = 0; j < NDOF; j++ ) {
                    double s = 0.;
                    for ( int r = 0; r < 9; r++ ) {
                        for ( int q = 0; q < 9; q++ ) {
                            s += B [ r * NDOF + i ] * t.A [ e ] [ ip ] [ 9 * r + q ] * B [ q * NDOF + j ];
                        }
                    }
                    Kd [ i * NDOF + j ] += s * t.dV [ e ] [ ip ];
                }
            }
        }
        for ( int c = 0; c < NDOF; c++ ) {
            CHECK(close(f [ c ], fd [ c ]) );
        }
        for ( int k = 0; k < NDOF * NDOF; k++ ) {
            CHECK(close(Kf [ k ], Kd [ k ], 1e-11) );
        }
    }
}

template< int NN, int NIP >
void checkLanes(bool symmetric)
{
    typedef Solid3d< NN >K;
    constexpr int NDOF = 3 * NN;
    Data< NN, NIP >t(symmetric);
    // interleaved: the W elements in the lanes
    R d [ NIP ] [ 3 ] [ NN ], u [ NDOF ], P [ NIP ] [ 9 ], A [ NIP * 81 ], dV [ NIP ];
    for ( int l = 0; l < W; l++ ) {
        for ( int k = 0; k < NDOF; k++ ) {
            u [ k ].v [ l ] = t.u [ l ] [ k ];
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            dV [ ip ].v [ l ] = t.dV [ l ] [ ip ];
            for ( int j = 0; j < 3; j++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    d [ ip ] [ j ] [ a ].v [ l ] = t.d [ l ] [ ip ] [ j ] [ a ];
                }
            }
            for ( int k = 0; k < 9; k++ ) {
                P [ ip ] [ k ].v [ l ] = t.P [ l ] [ ip ] [ k ];
            }
            for ( int k = 0; k < 81; k++ ) {
                A [ 81 * ip + k ].v [ l ] = t.A [ l ] [ ip ] [ k ];
            }
        }
    }
    R Fl [ NIP ] [ 9 ], fl [ NDOF ], Kl [ NDOF * NDOF ];
    for ( int k = 0; k < NDOF; k++ ) {
        fl [ k ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        K :: defGrad(d [ ip ], u, Fl [ ip ]);
        K :: addForcesF(d [ ip ], P [ ip ], dV [ ip ], fl);
    }
    K :: template stiffnessF< NIP >(NIP, d, dV, A, symmetric, Kl);
    for ( int l = 0; l < W; l++ ) {
        double F [ 9 ], f [ NDOF ] = { 0. }, Kd [ NDOF * NDOF ];
        for ( int ip = 0; ip < NIP; ip++ ) {
            K :: defGrad(t.d [ l ] [ ip ], t.u [ l ], F);
            for ( int k = 0; k < 9; k++ ) {
                CHECK(Fl [ ip ] [ k ] [ l ] == F [ k ]);
            }
            K :: addForcesF(t.d [ l ] [ ip ], t.P [ l ] [ ip ], t.dV [ l ] [ ip ], f);
        }
        K :: template stiffnessF< NIP >(NIP, t.d [ l ], t.dV [ l ], & t.A [ l ] [ 0 ] [ 0 ], symmetric, Kd);
        for ( int k = 0; k < NDOF; k++ ) {
            CHECK(fl [ k ] [ l ] == f [ k ]);
        }
        for ( int k = 0; k < NDOF * NDOF; k++ ) {
            CHECK(Kl [ k ] [ l ] == Kd [ k ]);
        }
    }
}
} // end anonymous namespace

TEST_CASE("Solid3d large deformations agree with the dense BH matrix", "[sm][nlgeo]")
{
    checkAgainstDense< 8, 8 >(false);
    checkAgainstDense< 8, 8 >(true);
    checkAgainstDense< 4, 1 >(false);
    checkAgainstDense< 20, 27 >(true);
}

TEST_CASE("Solid3d large deformations: Lanes<4> gives the double results lane by lane", "[sm][nlgeo]")
{
    checkLanes< 8, 8 >(false);
    checkLanes< 8, 8 >(true);
    checkLanes< 4, 1 >(true);
}

TEST_CASE("Solid3d large deformations: the symmetric stiffness equals the full one for a symmetric dP/dF", "[sm][nlgeo]")
{
    typedef Solid3d< 8 >K;
    constexpr int NDOF = 24;
    Data< 8, 8 >t(true);
    double Ks [ NDOF * NDOF ], Ku [ NDOF * NDOF ];
    K :: stiffnessF< 8 >(8, t.d [ 0 ], t.dV [ 0 ], & t.A [ 0 ] [ 0 ] [ 0 ], true, Ks);
    K :: stiffnessF< 8 >(8, t.d [ 0 ], t.dV [ 0 ], & t.A [ 0 ] [ 0 ] [ 0 ], false, Ku);
    for ( int i = 0; i < NDOF; i++ ) {
        for ( int j = 0; j < NDOF; j++ ) {
            // the upper blocks are the same sums; the lower ones mirrored from the upper (equal up to rounding)
            CHECK(close(Ks [ i * NDOF + j ], Ku [ i * NDOF + j ]) );
        }
    }
}
