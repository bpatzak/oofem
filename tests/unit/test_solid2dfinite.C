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
 * The large deformation kinematics of the 2D families Solid2dFinite (src/sm/Elements/elementtraits.h; the total
 * Lagrangian formulation of the fixed size 2D loops, Solid2dLoop) against the dense displacement gradient matrices BH
 * of PlaneStressElement, PlaneStrainElement and AxisymElement::computeBHmatrixAt, written out here independently, with
 * the shear (and hoop) rows at the integration point or at another point (the reduced integration of PlaneStress2d),
 * and with the number type Lanes<4> against double exactly. Built with the vector extension types of Lanes and with
 * its plain arrays (OOFEM_LANES_NO_VECTOR_EXT), without FMA contraction (-ffp-contract=off, see CMakeLists.txt).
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

/// The dense BH (NF x 2 NN, row major) of the 2D families: d the derivatives of the normal rows, s those of the
/// shear (and hoop) rows; in axisymmetry the third row of d and s is N / r.
template< int NN, int NS >
std::vector< double >denseBH(const double ( *d ) [ NN ], const double ( *s ) [ NN ], int &nf)
{
    const int ndof = 2 * NN;
    nf = NS == 3 ? 4 : ( NS == 4 ? 5 : 9 );
    std::vector< double >B(nf * ndof, 0.);
    auto at = [ & ] (int row, int col) -> double & { return B [ ( row - 1 ) * ndof + col - 1 ]; };
    for ( int i = 1; i <= NN; i++ ) {
        if ( NS == 3 ) { // PlaneStressElement (PlaneStress2d: the rows 3, 4 at the center)
            at(1, 2 * i - 1) = d [ 0 ] [ i - 1 ]; // du/dx
            at(2, 2 * i - 0) = d [ 1 ] [ i - 1 ]; // dv/dy
            at(3, 2 * i - 1) = s [ 1 ] [ i - 1 ]; // du/dy
            at(4, 2 * i - 0) = s [ 0 ] [ i - 1 ]; // dv/dx
        } else if ( NS == 4 ) { // PlaneStrainElement, row 3 (dw/dz) zero
            at(1, 2 * i - 1) = d [ 0 ] [ i - 1 ];
            at(2, 2 * i - 0) = d [ 1 ] [ i - 1 ];
            at(4, 2 * i - 1) = s [ 1 ] [ i - 1 ];
            at(5, 2 * i - 0) = s [ 0 ] [ i - 1 ];
        } else { // AxisymElement: rows xx, yy, zz = u/r, yz, xz, xy, zy, zx, yx
            at(1, 2 * i - 1) = d [ 0 ] [ i - 1 ];
            at(2, 2 * i - 0) = d [ 1 ] [ i - 1 ];
            at(6, 2 * i - 1) = s [ 1 ] [ i - 1 ];
            at(9, 2 * i - 0) = s [ 0 ] [ i - 1 ];
            at(3, 2 * i - 1) = s [ 2 ] [ i - 1 ];
        }
    }
    return B;
}

/// |a - b| <= tol * max(1, |b|).
bool close(double a, double b, double tol = 1e-12)
{
    return std::fabs(a - b) <= tol * std::max(1., std::fabs(b) );
}

/// Random data of W elements: dN/dx at NIP points, the values at the center (sc), unknowns, P, dP/dF and dV.
template< int NN, int NS, int NIP >
struct Data {
    typedef Solid2dFinite< NN, NS >K;
    static constexpr int ND = K :: ND, NF = K :: NF, NDOF = 2 * NN;
    double d [ W ] [ NIP ] [ ND ] [ NN ], sc [ W ] [ 1 ] [ ND ] [ NN ], u [ W ] [ NDOF ], P [ W ] [ NIP ] [ NF ];
    double A [ W ] [ NIP ] [ NF * NF ], dV [ W ] [ NIP ];

    explicit Data(bool symmetricA)
    {
        std::mt19937 gen(11);
        std::uniform_real_distribution< double >r(-1., 1.);
        for ( int e = 0; e < W; e++ ) {
            for ( int k = 0; k < NDOF; k++ ) {
                u [ e ] [ k ] = 0.3 * r(gen);
            }
            for ( int j = 0; j < ND; j++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    sc [ e ] [ 0 ] [ j ] [ a ] = r(gen);
                }
            }
            for ( int ip = 0; ip < NIP; ip++ ) {
                dV [ e ] [ ip ] = 0.5 + 0.25 * r(gen);
                for ( int j = 0; j < ND; j++ ) {
                    for ( int a = 0; a < NN; a++ ) {
                        d [ e ] [ ip ] [ j ] [ a ] = r(gen);
                    }
                }
                for ( int k = 0; k < NF; k++ ) {
                    P [ e ] [ ip ] [ k ] = r(gen);
                }
                for ( int i = 0; i < NF; i++ ) {
                    for ( int j = 0; j < NF; j++ ) {
                        A [ e ] [ ip ] [ NF * i + j ] = ( symmetricA && j < i ) ? A [ e ] [ ip ] [ NF * j + i ] : r(gen);
                    }
                }
            }
        }
    }
};

template< int NN, int NS, int NIP, bool OneSet >
void checkAgainstDense(bool symmetric)
{
    typedef Data< NN, NS, NIP >D;
    typedef typename D :: K K;
    constexpr int NF = D :: NF, NDOF = D :: NDOF;
    D t(symmetric);
    for ( int e = 0; e < W; e++ ) {
        double Kf [ NDOF * NDOF ], f [ NDOF ] = { 0. };
        K :: template stiffnessF< NIP, OneSet, double >(NIP, t.d [ e ], OneSet ? t.sc [ e ] : nullptr, t.dV [ e ],
                                                         & t.A [ e ] [ 0 ] [ 0 ], symmetric, Kf);
        std::vector< double >Kd(NDOF * NDOF, 0.), fd(NDOF, 0.);
        for ( int ip = 0; ip < NIP; ip++ ) {
            const auto s = OneSet ? t.sc [ e ] [ 0 ] : t.d [ e ] [ ip ];
            int nf;
            const auto B = denseBH< NN, NS >(t.d [ e ] [ ip ], s, nf);
            REQUIRE(nf == NF);
            // F = I + BH u (identity on the diagonal components 11, 22 and, in plane strain and axisymmetry, 33)
            double F [ NF ];
            K :: defGrad(t.d [ e ] [ ip ], s, t.u [ e ], F);
            for ( int r = 0; r < NF; r++ ) {
                double h = r < ( NS == 3 ? 2 : 3 ) ? 1. : 0.;
                for ( int c = 0; c < NDOF; c++ ) {
                    h += B [ r * NDOF + c ] * t.u [ e ] [ c ];
                }
                CHECK(close(F [ r ], h) );
            }
            K :: addForcesF(t.d [ e ] [ ip ], s, t.P [ e ] [ ip ], t.dV [ e ] [ ip ], f);
            for ( int c = 0; c < NDOF; c++ ) {
                for ( int r = 0; r < NF; r++ ) {
                    fd [ c ] += B [ r * NDOF + c ] * t.P [ e ] [ ip ] [ r ] * t.dV [ e ] [ ip ];
                }
            }
            for ( int i = 0; i < NDOF; i++ ) {
                for ( int j = 0; j < NDOF; j++ ) {
                    double v = 0.;
                    for ( int r = 0; r < NF; r++ ) {
                        for ( int q = 0; q < NF; q++ ) {
                            v += B [ r * NDOF + i ] * t.A [ e ] [ ip ] [ NF * r + q ] * B [ q * NDOF + j ];
                        }
                    }
                    Kd [ i * NDOF + j ] += v * t.dV [ e ] [ ip ];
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

template< int NN, int NS, int NIP >
void checkLanes(bool symmetric)
{
    typedef Data< NN, NS, NIP >D;
    typedef typename D :: K K;
    constexpr int ND = D :: ND, NF = D :: NF, NDOF = D :: NDOF;
    D t(symmetric);
    R d [ NIP ] [ ND ] [ NN ], u [ NDOF ], P [ NIP ] [ NF ], A [ NIP * NF * NF ], dV [ NIP ];
    for ( int l = 0; l < W; l++ ) {
        for ( int k = 0; k < NDOF; k++ ) {
            u [ k ].v [ l ] = t.u [ l ] [ k ];
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            dV [ ip ].v [ l ] = t.dV [ l ] [ ip ];
            for ( int j = 0; j < ND; j++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    d [ ip ] [ j ] [ a ].v [ l ] = t.d [ l ] [ ip ] [ j ] [ a ];
                }
            }
            for ( int k = 0; k < NF; k++ ) {
                P [ ip ] [ k ].v [ l ] = t.P [ l ] [ ip ] [ k ];
            }
            for ( int k = 0; k < NF * NF; k++ ) {
                A [ NF * NF * ip + k ].v [ l ] = t.A [ l ] [ ip ] [ k ];
            }
        }
    }
    R Fl [ NIP ] [ NF ], fl [ NDOF ], Kl [ NDOF * NDOF ];
    for ( int k = 0; k < NDOF; k++ ) {
        fl [ k ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        K :: defGrad(d [ ip ], d [ ip ], u, Fl [ ip ]);
        K :: addForcesF(d [ ip ], d [ ip ], P [ ip ], dV [ ip ], fl);
    }
    K :: template stiffnessF< NIP, false, R >(NIP, d, nullptr, dV, A, symmetric, Kl);
    for ( int l = 0; l < W; l++ ) {
        double F [ NF ], f [ NDOF ] = { 0. }, Kd [ NDOF * NDOF ];
        for ( int ip = 0; ip < NIP; ip++ ) {
            K :: defGrad(t.d [ l ] [ ip ], t.d [ l ] [ ip ], t.u [ l ], F);
            for ( int k = 0; k < NF; k++ ) {
                CHECK(Fl [ ip ] [ k ] [ l ] == F [ k ]);
            }
            K :: addForcesF(t.d [ l ] [ ip ], t.d [ l ] [ ip ], t.P [ l ] [ ip ], t.dV [ l ] [ ip ], f);
        }
        K :: template stiffnessF< NIP, false, double >(NIP, t.d [ l ], nullptr, t.dV [ l ], & t.A [ l ] [ 0 ] [ 0 ],
                                                        symmetric, Kd);
        for ( int k = 0; k < NDOF; k++ ) {
            CHECK(fl [ k ] [ l ] == f [ k ]);
        }
        for ( int k = 0; k < NDOF * NDOF; k++ ) {
            CHECK(Kl [ k ] [ l ] == Kd [ k ]);
        }
    }
}
} // end namespace

TEST_CASE("Solid2dFinite plane stress agrees with the dense BH matrix", "[sm][nlgeo]")
{
    checkAgainstDense< 4, 3, 4, false >(false);
    checkAgainstDense< 4, 3, 4, true >(true); // PlaneStress2d: the shear rows at the center
    checkAgainstDense< 8, 3, 9, false >(true);
}

TEST_CASE("Solid2dFinite plane strain agrees with the dense BH matrix", "[sm][nlgeo]")
{
    checkAgainstDense< 4, 4, 4, false >(false);
    checkAgainstDense< 3, 4, 1, false >(true);
    checkAgainstDense< 6, 4, 3, false >(false);
}

TEST_CASE("Solid2dFinite axisymmetric agrees with the dense BH matrix", "[sm][nlgeo]")
{
    checkAgainstDense< 4, 6, 4, false >(false);
    checkAgainstDense< 8, 6, 9, false >(true);
    checkAgainstDense< 4, 6, 4, true >(false);
}

TEST_CASE("Solid2dFinite: Lanes<4> gives the double results lane by lane", "[sm][nlgeo]")
{
    checkLanes< 4, 3, 4 >(false);
    checkLanes< 4, 4, 4 >(true);
    checkLanes< 8, 6, 9 >(false);
}
