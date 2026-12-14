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
 * The geometry and kinematics of src/sm/Elements/elementtraits.h with the number type Lanes<4> give exactly the
 * results of the double version element by element (the property the object oriented and the batched paths rely on),
 * and the geometry is that of the fixed size interpolation kernel. Built twice: with the vector extension types of
 * Lanes and with the plain arrays of the other compilers (OOFEM_LANES_NO_VECTOR_EXT). The comparisons are exact: the
 * test is compiled without FMA contraction (-ffp-contract=off, see CMakeLists.txt), which the compiler could apply to
 * one version and not the other; the library builds the batch drivers without FMA as well (OOFEM_BATCH_CLONES).
 */
#include <catch2/catch_test_macros.hpp>

#include "sm/Elements/elementtraits.h"
#include "fei3dhexalin.h"
#include "fei3dtetlin.h"
#include "feinterpol.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"

#include <cmath>
#include <iomanip>
#include <cstring>
#include <limits>
#include <random>
#include <vector>

using namespace oofem;

namespace {
constexpr int W = 4;
typedef Lanes< W >R;

/// Integration points, vertices and dN/dxi of the hexahedron (2x2x2 Gauss points) and the tetrahedron (1 point).
struct Hexa {
    typedef IsoGeometry3d< 8 >G;
    static constexpr int NIP = 8;
    static void point(int ip, double xi [ 3 ], double &w)
    {
        const double g = 1. / std::sqrt(3.);
        xi [ 0 ] = ( ip & 1 ) ? g : -g;
        xi [ 1 ] = ( ip & 2 ) ? g : -g;
        xi [ 2 ] = ( ip & 4 ) ? g : -g;
        w = 1.;
    }
    // the vertices of FEI3dHexaLin (top face 1-4, bottom face 5-8)
    static constexpr double vertices [ 8 ] [ 3 ] = { { 0, 0, 1 }, { 0, 1, 1 }, { 1, 1, 1 }, { 1, 0, 1 }, { 0, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 }, { 1, 0, 0 } };
    static FloatMatrixF< 3, 8 >dNdxi(const double xi [ 3 ]) { return FEI3dHexaLin :: evaldNdxi(FloatArrayF< 3 > { xi [ 0 ], xi [ 1 ], xi [ 2 ] }); }
    static std::pair< double, FloatMatrixF< 3, 8 > >evaldNdx(const double xi [ 3 ], const FEICellGeometry &c)
    {
        return FEI3dHexaLin :: evaldNdx(FloatArrayF< 3 > { xi [ 0 ], xi [ 1 ], xi [ 2 ] }, c);
    }
    static constexpr Element_Geometry_Type egt = EGT_hexa_1;
};

struct Tet {
    typedef Tet4Geometry G;
    static constexpr int NIP = 1;
    static void point(int, double xi [ 3 ], double &w)
    {
        xi [ 0 ] = xi [ 1 ] = xi [ 2 ] = 0.25;
        w = 1. / 6.;
    }
    // positive det J of FEI3dTetLin
    static constexpr double vertices [ 4 ] [ 3 ] = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
    static FloatMatrixF< 3, 4 >dNdxi(const double xi [ 3 ]) { return FEI3dTetLin :: evaldNdxi(FloatArrayF< 3 > { xi [ 0 ], xi [ 1 ], xi [ 2 ] }); }
    static std::pair< double, FloatMatrixF< 3, 4 > >evaldNdx(const double *, const FEICellGeometry &c) { return FEI3dTetLin :: evaldNdx(c); }
    static constexpr Element_Geometry_Type egt = EGT_tetra_1;
};

/// Test data: W distorted elements, their unknowns, stresses and material stiffness.
template< class E >
struct Data {
    typedef typename E :: G G;
    static constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 3 * NN;
    double dNdxi [ NIP ] [ 3 ] [ NN ], w [ NIP ], xi [ NIP ] [ 3 ];
    double x [ W ] [ 3 * NN ], u [ W ] [ NDOF ], sig [ W ] [ NIP ] [ 6 ], D [ W ] [ NIP ] [ 36 ];

    explicit Data(bool symmetricD)
    {
        std::mt19937 gen(42);
        std::uniform_real_distribution< double >r(-1., 1.);
        for ( int ip = 0; ip < NIP; ip++ ) {
            E :: point(ip, xi [ ip ], w [ ip ]);
            auto n = E :: dNdxi(xi [ ip ]);
            for ( int i = 0; i < 3; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    dNdxi [ ip ] [ i ] [ a ] = n(i, a);
                }
            }
        }
        for ( int e = 0; e < W; e++ ) {
            for ( int a = 0; a < NN; a++ ) {
                for ( int j = 0; j < 3; j++ ) {
                    x [ e ] [ 3 * a + j ] = ( 1. + e ) * E :: vertices [ a ] [ j ] + 0.1 * r(gen);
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
template< class E >
struct Scalar {
    typedef typename E :: G G;
    typedef Solid3d< G :: NN >K;
    static constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 3 * NN;
    double g [ NIP ] [ G :: NGEO ], eps [ NIP ] [ 6 ], f [ NDOF ], Ke [ NDOF * NDOF ];

    Scalar(const Data< E > &t, int e, bool symmetric)
    {
        double dN [ NIP ] [ 3 ] [ NN ], dV [ NIP ];
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            G :: geometry(t.dNdxi [ ip ], t.w [ ip ], t.x [ e ], g [ ip ]);
            G :: dNdx(t.dNdxi [ ip ], g [ ip ], dN [ ip ]);
            K :: strain(dN [ ip ], t.u [ e ], eps [ ip ]);
            dV [ ip ] = G :: dV(g [ ip ]);
            K :: addForces(dN [ ip ], t.sig [ e ] [ ip ], dV [ ip ], f);
        }
        K :: template stiffness< NIP >(NIP, dN, dV, & t.D [ e ] [ 0 ] [ 0 ], symmetric, Ke);
    }
};

/// The W elements evaluated together with Lanes<W> on interleaved arrays; checks every lane against Scalar.
template< class E >
void checkLanes(bool symmetric)
{
    typedef typename E :: G G;
    typedef Solid3d< G :: NN >K;
    constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 3 * NN, NGEO = G :: NGEO;
    Data< E >t(symmetric);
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
    std::vector< double >g(NIP * NGEO * W), eps(NIP * 6 * W), f(NDOF * W), Ke(NDOF * NDOF * W);
    R dN [ NIP ] [ 3 ] [ NN ], dV [ NIP ];
    R *fl = asLanes< W >(f.data() );
    for ( int k = 0; k < NDOF; k++ ) {
        fl [ k ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        R *gl = asLanes< W >(g.data() ) + ip * NGEO;
        G :: geometry(t.dNdxi [ ip ], t.w [ ip ], asLanes< W >(x.data() ), gl);
        G :: dNdx(t.dNdxi [ ip ], gl, dN [ ip ]);
        K :: strain(dN [ ip ], asLanes< W >(u.data() ), asLanes< W >(eps.data() ) + 6 * ip);
        dV [ ip ] = G :: dV(gl);
        K :: addForces(dN [ ip ], asLanes< W >(sig.data() ) + 6 * ip, dV [ ip ], fl);
    }
    K :: template stiffness< NIP >(NIP, dN, dV, asLanes< W >(D.data() ), symmetric, asLanes< W >(Ke.data() ) );

    for ( int e = 0; e < W; e++ ) {
        Scalar< E >s(t, e, symmetric);
        bool same = true;
        for ( int ip = 0; ip < NIP; ip++ ) {
            for ( int k = 0; k < NGEO; k++ ) {
                same = same && s.g [ ip ] [ k ] == g [ ( ip * NGEO + k ) * W + e ];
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

/**
 * Whether a geometry value of the traits (a) is that of the interpolation (b). The library, where the interpolation
 * computes it, is compiled with the default floating point contraction, this test with -ffp-contract=off (for the
 * bitwise comparisons of Lanes and double). Where the compiler can contract a * b + c into a fused multiply-add
 * (__FMA__, e.g. -march=x86-64-v3 or a compiler targeting it by default, or aarch64), the two may differ in the last
 * bits: there within a few rounding errors (a wrong geometry differs by order 1), elsewhere exactly.
 */
bool sameGeometryValue(double a, double b)
{
#if defined( __FMA__ ) || defined( __aarch64__ ) || defined( __ARM_FEATURE_FMA )
    return std::fabs(a - b) <= 1e-14 * ( 1. + std::fabs(b) );
#else
    return a == b;
#endif
}

/// The geometry of the element is that of its fixed size interpolation kernel (see sameGeometryValue).
template< class E >
void checkGeometry()
{
    typedef typename E :: G G;
    constexpr int NN = G :: NN, NIP = E :: NIP;
    Data< E >t(true);
    for ( int e = 0; e < W; e++ ) {
        std::vector< Coordinates >c(NN);
        for ( int a = 0; a < NN; a++ ) {
            c [ a ] = Coordinates { t.x [ e ] [ 3 * a ], t.x [ e ] [ 3 * a + 1 ], t.x [ e ] [ 3 * a + 2 ] };
        }
        FEIVertexListGeometryWrapper cellgeo(c, E :: egt);
        for ( int ip = 0; ip < NIP; ip++ ) {
            auto jd = E :: evaldNdx(t.xi [ ip ], cellgeo);
            double g [ G :: NGEO ], d [ 3 ] [ NN ];
            G :: geometry(t.dNdxi [ ip ], t.w [ ip ], t.x [ e ], g);
            G :: dNdx(t.dNdxi [ ip ], g, d);
            INFO(std::setprecision(17) << "dV " << G :: dV(g) << " " << std::fabs(jd.first) * t.w [ ip ]);
            REQUIRE(sameGeometryValue(G :: dV(g), std::fabs(jd.first) * t.w [ ip ]) );
            for ( int i = 0; i < 3; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    INFO(std::setprecision(17) << "dN/dx(" << i << ", " << a << ") " << d [ i ] [ a ] << " " << jd.second(i, a) );
                    REQUIRE(sameGeometryValue(d [ i ] [ a ], jd.second(i, a) ) );
                }
            }
        }
    }
}
} // end anonymous namespace


TEST_CASE("Solid3d, hexahedron: Lanes<4> gives the double results lane by lane")
{
    checkLanes< Hexa >(true);
    checkLanes< Hexa >(false);
}


TEST_CASE("Solid3d, tetrahedron: Lanes<4> gives the double results lane by lane")
{
    checkLanes< Tet >(true);
    checkLanes< Tet >(false);
}


TEST_CASE("IsoGeometry3d<8> is the geometry of FEI3dHexaLin::evaldNdx")
{
    checkGeometry< Hexa >();
}


TEST_CASE("Tet4Geometry is the geometry of FEI3dTetLin::evaldNdx")
{
    checkGeometry< Tet >();
}


TEST_CASE("Lanes<4>: fabs is std::fabs bitwise (signed zeros, NaN)")
{
    const double v [ 8 ] = { -0., 0., -1.5, 2.25, -1e-300, std::numeric_limits< double >::infinity(),
                             -std::numeric_limits< double >::quiet_NaN(), 3. };
    for ( int b = 0; b < 2; b++ ) {
        R a;
        for ( int l = 0; l < W; l++ ) {
            a.v [ l ] = v [ 4 * b + l ];
        }
        const R r = fabs(a);
        for ( int l = 0; l < W; l++ ) {
            const double x = std::fabs(v [ 4 * b + l ]), y = r [ l ];
            REQUIRE(std::memcmp(& x, & y, sizeof( double ) ) == 0);
        }
    }
}
