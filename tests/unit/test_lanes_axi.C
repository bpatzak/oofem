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
 * The axisymmetric geometry and kinematics of src/sm/Elements/elementtraits.h (AxiGeometry2d on IsoGeometry2d and
 * Tri3Geometry, Axisym2d), as test_lanes2d.C does for the plane ones: with the number type Lanes<4> they give exactly
 * the results of the double version element by element; the double results are B u, sum B^T sig dV and sum B^T D B dV
 * of the dense B matrix of AxisymElement::computeBmatrixAt (6 rows: rr, zz, hoop N / r, 0, 0, rz), with the hoop and
 * shear rows at the integration point or at the element center (the reduced integration of L4Axisymm, Q4Axisymm); and
 * the geometry is that of the Axi interpolations (dV = |det J| r w, FEI2d*Axi::giveTransformationJacobian), with the
 * hoop row N / r formed as the generic B. Built twice and without FMA contraction as test_lanes.C.
 */

#include <catch2/catch_test_macros.hpp>

#include "sm/Elements/elementtraits.h"
#include "fei2dquadlin.h"
#include "fei2dtrlin.h"
#include "fei2dquadquad.h"
#include "feinterpol.h"
#include "floatarray.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <random>
#include <utility>
#include <vector>

using namespace oofem;

namespace {
constexpr int W = 4;
typedef Lanes< W >R;

/// Gauss points of a quadrilateral (n x n, n = 2 or 3).
void quadPoint(int n, int ip, double xi [ 2 ], double &w)
{
    const double g2 = 1. / std::sqrt(3.), g3 = std::sqrt(0.6);
    const double p2 [ 2 ] = { -g2, g2 }, w2 [ 2 ] = { 1., 1. };
    const double p3 [ 3 ] = { -g3, 0., g3 }, w3 [ 3 ] = { 5. / 9., 8. / 9., 5. / 9. };
    const int i = ip % n, j = ip / n;
    xi [ 0 ] = n == 2 ? p2 [ i ] : p3 [ i ];
    xi [ 1 ] = n == 2 ? p2 [ j ] : p3 [ j ];
    w = n == 2 ? w2 [ i ] * w2 [ j ] : w3 [ i ] * w3 [ j ];
}

/// The element types: geometry, integration points, nodes, the interpolation (plane, for the shape data) and its Axi.
struct Quad4 {
    typedef IsoGeometry2d< 4 >P;
    typedef FEI2dQuadLin I;
    typedef FEI2dQuadLinAxi IAxi;
    static constexpr int NIP = 4;
    static void point(int ip, double xi [ 2 ], double &w) { quadPoint(2, ip, xi, w); }
    static constexpr double vertices [ 4 ] [ 2 ] = { { 1, 1 }, { -1, 1 }, { -1, -1 }, { 1, -1 } };
    static std::pair< double, FloatMatrixF< 2, 4 > >evaldNdx(const double xi [ 2 ], const FEICellGeometry &c)
    {
        return FEI2dQuadLin(1, 2).evaldNdx(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }, c);
    }
    static constexpr Element_Geometry_Type egt = EGT_quad_1;
};

struct Quad8 {
    typedef IsoGeometry2d< 8 >P;
    typedef FEI2dQuadQuad I;
    typedef FEI2dQuadQuadAxi IAxi;
    static constexpr int NIP = 9;
    static void point(int ip, double xi [ 2 ], double &w) { quadPoint(3, ip, xi, w); }
    static constexpr double vertices [ 8 ] [ 2 ] = { { 1, 1 }, { -1, 1 }, { -1, -1 }, { 1, -1 }, { 0, 1 }, { -1, 0 }, { 0, -1 }, { 1, 0 } };
    static std::pair< double, FloatMatrixF< 2, 8 > >evaldNdx(const double xi [ 2 ], const FEICellGeometry &c)
    {
        return FEI2dQuadQuad(1, 2).evaldNdx(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }, c);
    }
    static constexpr Element_Geometry_Type egt = EGT_quad_2;
};

struct Tri3 {
    typedef Tri3Geometry P;
    typedef FEI2dTrLin I;
    typedef FEI2dTrLinAxi IAxi;
    // 3 points (Axisymm3d with nip 4 or 7 has several points too): the radius differs between them
    static constexpr int NIP = 3;
    static void point(int ip, double xi [ 2 ], double &w)
    {
        xi [ 0 ] = ip == 1 ? 2. / 3. : 1. / 6.;
        xi [ 1 ] = ip == 2 ? 2. / 3. : 1. / 6.;
        w = 1. / 6.;
    }
    static constexpr double vertices [ 3 ] [ 2 ] = { { 1, 0 }, { 0, 1 }, { 0, 0 } };
    static std::pair< double, FloatMatrixF< 2, 3 > >evaldNdx(const double *, const FEICellGeometry &c) { return FEI2dTrLin(1, 2).evaldNdx(c); }
    static constexpr Element_Geometry_Type egt = EGT_triangle_1;
};

/// Shape data (dN/dxi, dN/deta, N) of the element type at the natural coordinates xi.
template< class E >
void shapeData(const double xi [ 2 ], double n [ 3 ] [ E :: P :: NN ])
{
    auto d = E :: I :: evaldNdxi(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] });
    auto N = E :: I :: evalN(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] });
    for ( int a = 0; a < E :: P :: NN; a++ ) {
        n [ 0 ] [ a ] = d(0, a);
        n [ 1 ] [ a ] = d(1, a);
        n [ 2 ] [ a ] = N [ a ];
    }
}

/// Test data: W distorted elements at radii 2 to 6, their unknowns, stresses and material stiffness (6 x 6).
template< class E >
struct Data {
    typedef AxiGeometry2d< typename E :: P >G;
    static constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 2 * NN, NS = 6;
    double n [ NIP ] [ 3 ] [ NN ], nc [ 3 ] [ NN ], w [ NIP ], xi [ NIP ] [ 2 ];
    double x [ W ] [ 2 * NN ], u [ W ] [ NDOF ], sig [ W ] [ NIP ] [ NS ], D [ W ] [ NIP ] [ NS * NS ];

    explicit Data(bool symmetricD)
    {
        std::mt19937 gen(42);
        std::uniform_real_distribution< double >r(-1., 1.);
        for ( int ip = 0; ip < NIP; ip++ ) {
            E :: point(ip, xi [ ip ], w [ ip ]);
            shapeData< E >(xi [ ip ], n [ ip ]);
        }
        const double c [ 2 ] = { 0., 0. };
        shapeData< E >(c, nc);
        for ( int e = 0; e < W; e++ ) {
            for ( int a = 0; a < NN; a++ ) {
                x [ e ] [ 2 * a ] = 3. + e + ( 1. + 0.2 * e ) * E :: vertices [ a ] [ 0 ] + 0.05 * r(gen);
                x [ e ] [ 2 * a + 1 ] = ( 1. + 0.2 * e ) * E :: vertices [ a ] [ 1 ] + 0.05 * r(gen);
            }
            for ( int k = 0; k < NDOF; k++ ) {
                u [ e ] [ k ] = 1e-3 * r(gen);
            }
            for ( int ip = 0; ip < NIP; ip++ ) {
                for ( int k = 0; k < NS; k++ ) {
                    sig [ e ] [ ip ] [ k ] = r(gen);
                }
                for ( int i = 0; i < NS; i++ ) {
                    for ( int j = 0; j < NS; j++ ) {
                        D [ e ] [ ip ] [ NS * i + j ] = ( i == j ? 10. : 0. ) + r(gen);
                    }
                }
                if ( symmetricD ) {
                    for ( int i = 0; i < NS; i++ ) {
                        for ( int j = 0; j < i; j++ ) {
                            D [ e ] [ ip ] [ NS * i + j ] = D [ e ] [ ip ] [ NS * j + i ];
                        }
                    }
                }
            }
        }
    }
};

/// Element e evaluated with double; reduced: the hoop and shear rows at the element center (natural (0, 0)).
template< class E >
struct Scalar {
    typedef AxiGeometry2d< typename E :: P >G;
    typedef Axisym2d< G :: NN >K;
    static constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 2 * NN, NS = 6;
    double g [ NIP ] [ G :: NGEO ], dN [ NIP ] [ 3 ] [ NN ], sc [ 3 ] [ NN ], dV [ NIP ];
    double eps [ NIP ] [ NS ], f [ NDOF ], Ke [ NDOF * NDOF ];

    Scalar(const Data< E > &t, int e, bool symmetric, bool reduced)
    {
        double gc [ G :: NGEO ];
        G :: geometry(t.nc, 1., 1., t.x [ e ], gc);
        G :: dNdx(t.nc, gc, sc);
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            G :: geometry(t.n [ ip ], t.w [ ip ], 1., t.x [ e ], g [ ip ]);
            G :: dNdx(t.n [ ip ], g [ ip ], dN [ ip ]);
            dV [ ip ] = G :: dV(g [ ip ]);
            const double ( *s ) [ NN ] = reduced ? sc : dN [ ip ];
            K :: strain(dN [ ip ], s, t.u [ e ], eps [ ip ]);
            K :: addForces(dN [ ip ], s, t.sig [ e ] [ ip ], dV [ ip ], f);
        }
        if ( reduced ) {
            K :: template stiffness< NIP, true >(NIP, dN, & sc, dV, & t.D [ e ] [ 0 ] [ 0 ], symmetric, Ke);
        } else {
            K :: template stiffness< NIP >(NIP, dN, dV, & t.D [ e ] [ 0 ] [ 0 ], symmetric, Ke);
        }
    }
};

/// The W elements evaluated together with Lanes<W> on interleaved arrays; checks every lane against Scalar.
template< class E >
void checkLanes(bool symmetric, bool reduced)
{
    typedef AxiGeometry2d< typename E :: P >G;
    typedef Axisym2d< G :: NN >K;
    constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 2 * NN, NGEO = G :: NGEO, NS = 6;
    Data< E >t(symmetric);
    std::vector< double >x(2 * NN * W), u(NDOF * W), sig(NIP * NS * W), D(NIP * NS * NS * W);
    for ( int e = 0; e < W; e++ ) {
        for ( int k = 0; k < 2 * NN; k++ ) {
            x [ k * W + e ] = t.x [ e ] [ k ];
        }
        for ( int k = 0; k < NDOF; k++ ) {
            u [ k * W + e ] = t.u [ e ] [ k ];
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            for ( int k = 0; k < NS; k++ ) {
                sig [ ( ip * NS + k ) * W + e ] = t.sig [ e ] [ ip ] [ k ];
            }
            for ( int k = 0; k < NS * NS; k++ ) {
                D [ ( ip * NS * NS + k ) * W + e ] = t.D [ e ] [ ip ] [ k ];
            }
        }
    }
    std::vector< double >g(NIP * NGEO * W), eps(NIP * NS * W), f(NDOF * W), Ke(NDOF * NDOF * W), gc(NGEO * W);
    R dN [ NIP ] [ 3 ] [ NN ], dV [ NIP ], sc [ 3 ] [ NN ];
    G :: geometry(t.nc, 1., R(1.), asLanes< W >(x.data() ), asLanes< W >(gc.data() ) );
    G :: dNdx(t.nc, asLanes< W >(gc.data() ), sc);
    R *fl = asLanes< W >(f.data() );
    for ( int k = 0; k < NDOF; k++ ) {
        fl [ k ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        R *gl = asLanes< W >(g.data() ) + ip * NGEO;
        G :: geometry(t.n [ ip ], t.w [ ip ], R(1.), asLanes< W >(x.data() ), gl);
        G :: dNdx(t.n [ ip ], gl, dN [ ip ]);
        dV [ ip ] = G :: dV(gl);
        R *epsl = asLanes< W >(eps.data() ) + NS * ip, *sigl = asLanes< W >(sig.data() ) + NS * ip;
        const R ( *s ) [ NN ] = reduced ? sc : dN [ ip ];
        K :: strain(dN [ ip ], s, asLanes< W >(u.data() ), epsl);
        K :: addForces(dN [ ip ], s, sigl, dV [ ip ], fl);
    }
    if ( reduced ) {
        K :: template stiffness< NIP, true >(NIP, dN, & sc, dV, asLanes< W >(D.data() ), symmetric, asLanes< W >(Ke.data() ) );
    } else {
        K :: template stiffness< NIP >(NIP, dN, dV, asLanes< W >(D.data() ), symmetric, asLanes< W >(Ke.data() ) );
    }

    for ( int e = 0; e < W; e++ ) {
        Scalar< E >s(t, e, symmetric, reduced);
        bool same = true;
        for ( int ip = 0; ip < NIP; ip++ ) {
            for ( int k = 0; k < NGEO; k++ ) {
                same = same && s.g [ ip ] [ k ] == g [ ( ip * NGEO + k ) * W + e ];
            }
            for ( int k = 0; k < NS; k++ ) {
                same = same && s.eps [ ip ] [ k ] == eps [ ( ip * NS + k ) * W + e ];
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
 * The double results are those of the dense B (6 x NDOF, the rows of AxisymElement::computeBmatrixAt; the hoop and
 * shear rows from the center with reduced, as L4Axisymm): eps = B u, f = sum B^T sig dV, K = sum B^T D B dV, up to
 * rounding.
 */
template< class E >
void checkDense(bool symmetric, bool reduced)
{
    constexpr int NN = E :: P :: NN, NIP = E :: NIP, NDOF = 2 * NN, NS = 6;
    Data< E >t(symmetric);
    for ( int e = 0; e < W; e++ ) {
        Scalar< E >s(t, e, symmetric, reduced);
        std::vector< double >f(NDOF, 0.), Ke(NDOF * NDOF, 0.);
        double scale = 0.;
        for ( int ip = 0; ip < NIP; ip++ ) {
            double B [ NS ] [ NDOF ] = {};
            const double ( *sh ) [ NN ] = reduced ? s.sc : s.dN [ ip ];
            for ( int a = 0; a < NN; a++ ) {
                B [ 0 ] [ 2 * a ] = s.dN [ ip ] [ 0 ] [ a ];
                B [ 1 ] [ 2 * a + 1 ] = s.dN [ ip ] [ 1 ] [ a ];
                B [ 2 ] [ 2 * a ] = sh [ 2 ] [ a ];
                B [ 5 ] [ 2 * a ] = sh [ 1 ] [ a ];
                B [ 5 ] [ 2 * a + 1 ] = sh [ 0 ] [ a ];
            }
            for ( int k = 0; k < NS; k++ ) {
                double ek = 0.;
                for ( int j = 0; j < NDOF; j++ ) {
                    ek += B [ k ] [ j ] * t.u [ e ] [ j ];
                }
                REQUIRE(std::fabs(ek - s.eps [ ip ] [ k ]) <= 1e-12 * ( 1e-3 + std::fabs(ek) ) );
            }
            const double *D = t.D [ e ] [ ip ];
            for ( int i = 0; i < NDOF; i++ ) {
                for ( int k = 0; k < NS; k++ ) {
                    f [ i ] += B [ k ] [ i ] * t.sig [ e ] [ ip ] [ k ] * s.dV [ ip ];
                }
                for ( int j = 0; j < NDOF; j++ ) {
                    double c = 0.;
                    for ( int k = 0; k < NS; k++ ) {
                        for ( int l = 0; l < NS; l++ ) {
                            c += B [ k ] [ i ] * D [ NS * k + l ] * B [ l ] [ j ];
                        }
                    }
                    Ke [ i * NDOF + j ] += c * s.dV [ ip ];
                }
            }
        }
        for ( double v : Ke ) {
            scale = std::max(scale, std::fabs(v) );
        }
        for ( int i = 0; i < NDOF; i++ ) {
            REQUIRE(std::fabs(f [ i ] - s.f [ i ]) <= 1e-12 * ( 1. + std::fabs(f [ i ]) ) );
            for ( int j = 0; j < NDOF; j++ ) {
                INFO("lane " << e << " K(" << i << "," << j << ")");
                REQUIRE(std::fabs(Ke [ i * NDOF + j ] - s.Ke [ i * NDOF + j ]) <= 1e-12 * scale);
            }
        }
    }
}

/// Both checks for all variants: symmetric and unsymmetric D, hoop and shear rows at the point or at the center.
template< class E >
void checkAll()
{
    for ( bool symmetric : { true, false } ) {
        for ( bool reduced : { false, true } ) {
            INFO("symmetric " << symmetric << ", reduced " << reduced);
            checkLanes< E >(symmetric, reduced);
            checkDense< E >(symmetric, reduced);
        }
    }
}

/// A geometry value of the traits (a) against that of the interpolation (b): see test_lanes2d.C (FMA contraction).
bool sameGeometryValue(double a, double b)
{
#if defined( __FMA__ ) || defined( __aarch64__ ) || defined( __ARM_FEATURE_FMA )
    return std::fabs(a - b) <= 1e-14 * ( 1. + std::fabs(b) );
#else
    return a == b;
#endif
}

/**
 * The geometry is that of the Axi interpolation at the integration points and at the center: dV = |det J r| w
 * (giveTransformationJacobian of FEI2d*Axi, as AxisymElement::computeVolumeAround), dN/dx of the plane interpolation,
 * and the hoop row N / r with r = sum x_a N_a (AxisymElement::computeBmatrixAt).
 */
template< class E >
void checkGeometry()
{
    typedef AxiGeometry2d< typename E :: P >G;
    constexpr int NN = G :: NN, NIP = E :: NIP;
    Data< E >t(true);
    typename E :: IAxi axi(1, 2);
    for ( int e = 0; e < W; e++ ) {
        std::vector< Coordinates >c(NN);
        for ( int a = 0; a < NN; a++ ) {
            c [ a ] = Coordinates { t.x [ e ] [ 2 * a ], t.x [ e ] [ 2 * a + 1 ], 0. };
        }
        FEIVertexListGeometryWrapper cellgeo(c, E :: egt);
        for ( int ip = 0; ip <= NIP; ip++ ) {
            // the integration points, then the center (weight 1)
            const double c0 [ 2 ] = { 0., 0. };
            const double *xi = ip < NIP ? t.xi [ ip ] : c0;
            const double w = ip < NIP ? t.w [ ip ] : 1.;
            const double ( *n ) [ NN ] = ip < NIP ? t.n [ ip ] : t.nc;
            double g [ G :: NGEO ], d [ 3 ] [ NN ];
            G :: geometry(* reinterpret_cast< const double ( * ) [ 3 ] [ NN ] >( n ), w, 1., t.x [ e ], g);
            G :: dNdx(* reinterpret_cast< const double ( * ) [ 3 ] [ NN ] >( n ), g, d);
            FloatArray lc = Vec2(xi [ 0 ], xi [ 1 ]), N;
            const double dVaxi = std::fabs(axi.giveTransformationJacobian(lc, cellgeo) ) * w;
            INFO(std::setprecision(17) << "point " << ip << " dV " << G :: dV(g) << " " << dVaxi);
            REQUIRE(sameGeometryValue(G :: dV(g), dVaxi) );
            auto jd = E :: evaldNdx(xi, cellgeo);
            axi.evalN(N, lc, cellgeo);
            double r = 0.;
            for ( int a = 0; a < NN; a++ ) {
                r += t.x [ e ] [ 2 * a ] * N [ a ];
            }
            for ( int a = 0; a < NN; a++ ) {
                for ( int i = 0; i < 2; i++ ) {
                    INFO(std::setprecision(17) << "dN/dx(" << i << ", " << a << ") " << d [ i ] [ a ] << " " << jd.second(i, a) );
                    REQUIRE(sameGeometryValue(d [ i ] [ a ], jd.second(i, a) ) );
                }
                INFO(std::setprecision(17) << "N/r(" << a << ") " << d [ 2 ] [ a ] << " " << N [ a ] / r);
                REQUIRE(d [ 2 ] [ a ] == N [ a ] / r);
            }
        }
    }
}
} // end anonymous namespace


TEST_CASE("Axisym2d: Lanes<4> gives the double results, which are those of the dense B")
{
    SECTION("4-node quad") { checkAll< Quad4 >(); }
    SECTION("8-node quad") { checkAll< Quad8 >(); }
    SECTION("3-node triangle") { checkAll< Tri3 >(); }
}


TEST_CASE("AxiGeometry2d is the geometry of the Axi interpolations and of the axisymmetric B")
{
    SECTION("IsoGeometry2d<4>, FEI2dQuadLinAxi") { checkGeometry< Quad4 >(); }
    SECTION("IsoGeometry2d<8>, FEI2dQuadQuadAxi") { checkGeometry< Quad8 >(); }
    SECTION("Tri3Geometry, FEI2dTrLinAxi") { checkGeometry< Tri3 >(); }
}
