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
 * The kinematics of element families (src/sm/Elements/elementtraits.h) with the number type Lanes<4> give exactly the
 * results of the double version element by element (the property the object oriented and the batched paths rely on),
 * and the geometry is that of the fixed size interpolation kernel. Built twice: with the vector extension types of
 * Lanes and with the plain arrays of the other compilers (OOFEM_LANES_NO_VECTOR_EXT).
 */
#include <catch2/catch_test_macros.hpp>

#include "sm/Elements/elementtraits.h"
#include "fei3dhexalin.h"
#include "feinterpol.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"

#include <random>
#include <vector>

using namespace oofem;

namespace {
constexpr int W = 4, NN = 8, NIP = 8, NDOF = 24;
typedef Solid3d< NN >K;
typedef Lanes< W >R;

/// Test data: W distorted hexahedra, their unknowns, stresses and material stiffness.
struct Data {
    double dNdxi [ NIP ] [ 3 ] [ NN ], w [ NIP ], xi [ NIP ] [ 3 ];
    double x [ W ] [ 3 * NN ], u [ W ] [ NDOF ], sig [ W ] [ NIP ] [ 6 ], D [ W ] [ NIP ] [ 36 ];

    explicit Data(bool symmetricD)
    {
        std::mt19937 gen(42);
        std::uniform_real_distribution< double >r(-1., 1.);
        const double g = 1. / std::sqrt(3.);
        for ( int ip = 0; ip < NIP; ip++ ) {
            xi [ ip ] [ 0 ] = ( ip & 1 ) ? g : -g;
            xi [ ip ] [ 1 ] = ( ip & 2 ) ? g : -g;
            xi [ ip ] [ 2 ] = ( ip & 4 ) ? g : -g;
            w [ ip ] = 1.;
            auto n = FEI3dHexaLin :: evaldNdxi(FloatArrayF< 3 > { xi [ ip ] [ 0 ], xi [ ip ] [ 1 ], xi [ ip ] [ 2 ] });
            for ( int i = 0; i < 3; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    dNdxi [ ip ] [ i ] [ a ] = n(i, a);
                }
            }
        }
        // the vertices of the element of FEI3dHexaLin (top face 1-4, bottom face 5-8), distorted
        const double c [ NN ] [ 3 ] = { { 0, 0, 1 }, { 0, 1, 1 }, { 1, 1, 1 }, { 1, 0, 1 }, { 0, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 }, { 1, 0, 0 } };
        for ( int e = 0; e < W; e++ ) {
            for ( int a = 0; a < NN; a++ ) {
                for ( int j = 0; j < 3; j++ ) {
                    x [ e ] [ 3 * a + j ] = ( 1. + e ) * c [ a ] [ j ] + 0.1 * r(gen);
                }
            }
            for ( int k = 0; k < NDOF; k++ ) {
                u [ e ] [ k ] = 1e-3 * r(gen);
            }
            for ( int ip = 0; ip < NIP; ip++ ) {
                for ( int k = 0; k < 6; k++ ) {
                    sig [ e ] [ ip ] [ k ] = r(gen);
                }
                for ( int i = 0; i < 6; i++ ) {
                    for ( int j = 0; j < 6; j++ ) {
                        D [ e ] [ ip ] [ 6 * i + j ] = ( i == j ? 10. : 0. ) + r(gen);
                    }
                }
                if ( symmetricD ) {
                    for ( int i = 0; i < 6; i++ ) {
                        for ( int j = 0; j < i; j++ ) {
                            D [ e ] [ ip ] [ 6 * i + j ] = D [ e ] [ ip ] [ 6 * j + i ];
                        }
                    }
                }
            }
        }
    }
};

/// Element e evaluated with double: geometry, strains, forces and stiffness.
struct Scalar {
    double g [ NIP ] [ K :: NGEO ], eps [ NIP ] [ 6 ], f [ NDOF ], Ke [ NDOF * NDOF ];

    Scalar(const Data &t, int e, bool symmetric)
    {
        double dN [ NIP ] [ 3 ] [ NN ], dV [ NIP ];
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            K :: geometry(t.dNdxi [ ip ], t.w [ ip ], t.x [ e ], g [ ip ]);
            K :: dNdx(t.dNdxi [ ip ], g [ ip ], dN [ ip ]);
            K :: strain(dN [ ip ], t.u [ e ], eps [ ip ]);
            K :: addForces(dN [ ip ], t.sig [ e ] [ ip ], g [ ip ] [ 9 ], f);
            dV [ ip ] = g [ ip ] [ 9 ];
        }
        K :: stiffness< NIP >(NIP, dN, dV, & t.D [ e ] [ 0 ] [ 0 ], symmetric, Ke);
    }
};

/// The W elements evaluated together with Lanes<W> on interleaved arrays; checks every lane against Scalar.
void checkLanes(bool symmetric)
{
    Data t(symmetric);
    std::vector< double >x(3 * NN * W), u(NDOF * W), sig(NIP * 6 * W), D(NIP * 36 * W);
    for ( int e = 0; e < W; e++ ) {
        for ( int k = 0; k < 3 * NN; k++ ) {
            x [ k * W + e ] = t.x [ e ] [ k ];
        }
        for ( int k = 0; k < NDOF; k++ ) {
            u [ k * W + e ] = t.u [ e ] [ k ];
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            for ( int k = 0; k < 6; k++ ) {
                sig [ ( ip * 6 + k ) * W + e ] = t.sig [ e ] [ ip ] [ k ];
            }
            for ( int k = 0; k < 36; k++ ) {
                D [ ( ip * 36 + k ) * W + e ] = t.D [ e ] [ ip ] [ k ];
            }
        }
    }
    std::vector< double >g(NIP * K :: NGEO * W), eps(NIP * 6 * W), f(NDOF * W), Ke(NDOF * NDOF * W);
    R dN [ NIP ] [ 3 ] [ NN ], dV [ NIP ];
    R *fl = asLanes< W >(f.data() );
    for ( int k = 0; k < NDOF; k++ ) {
        fl [ k ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        R *gl = asLanes< W >(g.data() ) + ip * K :: NGEO;
        K :: geometry(t.dNdxi [ ip ], t.w [ ip ], asLanes< W >(x.data() ), gl);
        K :: dNdx(t.dNdxi [ ip ], gl, dN [ ip ]);
        K :: strain(dN [ ip ], asLanes< W >(u.data() ), asLanes< W >(eps.data() ) + 6 * ip);
        K :: addForces(dN [ ip ], asLanes< W >(sig.data() ) + 6 * ip, gl [ 9 ], fl);
        dV [ ip ] = gl [ 9 ];
    }
    K :: stiffness< NIP >(NIP, dN, dV, asLanes< W >(D.data() ), symmetric, asLanes< W >(Ke.data() ) );

    for ( int e = 0; e < W; e++ ) {
        Scalar s(t, e, symmetric);
        bool same = true;
        for ( int ip = 0; ip < NIP; ip++ ) {
            for ( int k = 0; k < K :: NGEO; k++ ) {
                same = same && s.g [ ip ] [ k ] == g [ ( ip * K :: NGEO + k ) * W + e ];
            }
            for ( int k = 0; k < 6; k++ ) {
                same = same && s.eps [ ip ] [ k ] == eps [ ( ip * 6 + k ) * W + e ];
            }
        }
        for ( int k = 0; k < NDOF; k++ ) {
            same = same && s.f [ k ] == f [ k * W + e ];
        }
        for ( int k = 0; k < NDOF * NDOF; k++ ) {
            same = same && s.Ke [ k ] == Ke [ k * W + e ];
        }
        INFO("lane " << e);
        REQUIRE(same);
    }
}
} // end anonymous namespace


TEST_CASE("Solid3d<8>: Lanes<4> gives the double results lane by lane (symmetric D)")
{
    checkLanes(true);
}


TEST_CASE("Solid3d<8>: Lanes<4> gives the double results lane by lane (unsymmetric D)")
{
    checkLanes(false);
}


TEST_CASE("Solid3d<8>: geometry is that of FEI3dHexaLin::evaldNdx")
{
    Data t(true);
    for ( int e = 0; e < W; e++ ) {
        std::vector< Coordinates >c(NN);
        for ( int a = 0; a < NN; a++ ) {
            c [ a ] = Coordinates { t.x [ e ] [ 3 * a ], t.x [ e ] [ 3 * a + 1 ], t.x [ e ] [ 3 * a + 2 ] };
        }
        FEIVertexListGeometryWrapper cellgeo(c, EGT_hexa_1);
        for ( int ip = 0; ip < NIP; ip++ ) {
            auto jd = FEI3dHexaLin :: evaldNdx(FloatArrayF< 3 > { t.xi [ ip ] [ 0 ], t.xi [ ip ] [ 1 ], t.xi [ ip ] [ 2 ] }, cellgeo);
            double g [ K :: NGEO ], d [ 3 ] [ NN ];
            K :: geometry(t.dNdxi [ ip ], t.w [ ip ], t.x [ e ], g);
            K :: dNdx(t.dNdxi [ ip ], g, d);
            REQUIRE(g [ 9 ] == std::fabs(jd.first) * t.w [ ip ]);
            for ( int i = 0; i < 3; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    REQUIRE(d [ i ] [ a ] == jd.second(i, a) );
                }
            }
        }
    }
}
