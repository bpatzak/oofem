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
 * The 2D geometry and kinematics of src/sm/Elements/elementtraits.h (IsoGeometry2d, Tri3Geometry, Solid2d for plane
 * stress and plane strain, with the shear row at the integration point or at another point as the reduced shear
 * integration of PlaneStress2d): with the number type Lanes<4> they give exactly the results of the double version
 * element by element, the geometry is exactly that of the fixed size interpolation kernels (with the thickness), and
 * the double results are B u, sum B^T sig dV and sum B^T D B dV of the dense B matrix (up to rounding). Built twice
 * and without FMA contraction as test_lanes.C (see there and CMakeLists.txt).
 */

#include <catch2/catch_test_macros.hpp>

#include "sm/Elements/elementtraits.h"
#include "fei2dquadlin.h"
#include "fei2dtrlin.h"
#include "fei2dquadquad.h"
#include "fei2dtrquad.h"
#include "fei2dquadbiquad.h"
#include "feinterpol.h"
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

/// The element types: geometry, integration points, nodes (their natural coordinates) and the interpolation.
struct Quad4 {
    typedef IsoGeometry2d< 4 >G;
    static constexpr int NIP = 4;
    static void point(int ip, double xi [ 2 ], double &w) { quadPoint(2, ip, xi, w); }
    static constexpr double vertices [ 4 ] [ 2 ] = { { 1, 1 }, { -1, 1 }, { -1, -1 }, { 1, -1 } };
    static FloatMatrixF< 2, 4 >dNdxi(const double xi [ 2 ]) { return FEI2dQuadLin :: evaldNdxi(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }); }
    static std::pair< double, FloatMatrixF< 2, 4 > >evaldNdx(const double xi [ 2 ], const FEICellGeometry &c)
    {
        return FEI2dQuadLin(1, 2).evaldNdx(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }, c);
    }
    static constexpr Element_Geometry_Type egt = EGT_quad_1;
};

struct Quad8 {
    typedef IsoGeometry2d< 8 >G;
    static constexpr int NIP = 9;
    static void point(int ip, double xi [ 2 ], double &w) { quadPoint(3, ip, xi, w); }
    static constexpr double vertices [ 8 ] [ 2 ] = { { 1, 1 }, { -1, 1 }, { -1, -1 }, { 1, -1 }, { 0, 1 }, { -1, 0 }, { 0, -1 }, { 1, 0 } };
    static FloatMatrixF< 2, 8 >dNdxi(const double xi [ 2 ]) { return FEI2dQuadQuad :: evaldNdxi(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }); }
    static std::pair< double, FloatMatrixF< 2, 8 > >evaldNdx(const double xi [ 2 ], const FEICellGeometry &c)
    {
        return FEI2dQuadQuad(1, 2).evaldNdx(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }, c);
    }
    static constexpr Element_Geometry_Type egt = EGT_quad_2;
};

struct Quad9 {
    typedef IsoGeometry2d< 9 >G;
    static constexpr int NIP = 9;
    static void point(int ip, double xi [ 2 ], double &w) { quadPoint(3, ip, xi, w); }
    static constexpr double vertices [ 9 ] [ 2 ] = { { -1, -1 }, { 1, -1 }, { 1, 1 }, { -1, 1 }, { 0, -1 }, { 1, 0 }, { 0, 1 }, { -1, 0 }, { 0, 0 } };
    static FloatMatrixF< 2, 9 >dNdxi(const double xi [ 2 ]) { return FEI2dQuadBiQuad :: evaldNdxi(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }); }
    static std::pair< double, FloatMatrixF< 2, 9 > >evaldNdx(const double xi [ 2 ], const FEICellGeometry &c)
    {
        return FEI2dQuadBiQuad(1, 2)._evaldNdx(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }, c);
    }
    static constexpr Element_Geometry_Type egt = EGT_quad9_2;
};

struct Tri3 {
    typedef Tri3Geometry G;
    static constexpr int NIP = 1;
    static void point(int, double xi [ 2 ], double &w)
    {
        xi [ 0 ] = xi [ 1 ] = 1. / 3.;
        w = 0.5;
    }
    static constexpr double vertices [ 3 ] [ 2 ] = { { 1, 0 }, { 0, 1 }, { 0, 0 } };
    static FloatMatrixF< 2, 3 >dNdxi(const double xi [ 2 ]) { return FEI2dTrLin :: evaldNdxi(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }); }
    static std::pair< double, FloatMatrixF< 2, 3 > >evaldNdx(const double *, const FEICellGeometry &c) { return FEI2dTrLin(1, 2).evaldNdx(c); }
    static constexpr Element_Geometry_Type egt = EGT_triangle_1;
};

struct Tri6 {
    typedef IsoGeometry2d< 6 >G;
    static constexpr int NIP = 3;
    static void point(int ip, double xi [ 2 ], double &w)
    {
        xi [ 0 ] = ip == 1 ? 2. / 3. : 1. / 6.;
        xi [ 1 ] = ip == 2 ? 2. / 3. : 1. / 6.;
        w = 1. / 6.;
    }
    static constexpr double vertices [ 6 ] [ 2 ] = { { 1, 0 }, { 0, 1 }, { 0, 0 }, { 0.5, 0.5 }, { 0, 0.5 }, { 0.5, 0 } };
    static FloatMatrixF< 2, 6 >dNdxi(const double xi [ 2 ]) { return FEI2dTrQuad :: evaldNdxi(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }); }
    static std::pair< double, FloatMatrixF< 2, 6 > >evaldNdx(const double xi [ 2 ], const FEICellGeometry &c)
    {
        return FEI2dTrQuad(1, 2).evaldNdx(FloatArrayF< 2 > { xi [ 0 ], xi [ 1 ] }, c);
    }
    static constexpr Element_Geometry_Type egt = EGT_triangle_2;
};

/// Test data: W distorted elements with thickness, their unknowns, stresses and material stiffness (NS components).
template< class E, int NS >
struct Data {
    typedef typename E :: G G;
    static constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 2 * NN;
    double dNdxi [ NIP ] [ 2 ] [ NN ], w [ NIP ], xi [ NIP ] [ 2 ];
    double x [ W ] [ 2 * NN ], t [ W ] [ NIP ], u [ W ] [ NDOF ], sig [ W ] [ NIP ] [ NS ], D [ W ] [ NIP ] [ NS * NS ];

    explicit Data(bool symmetricD)
    {
        std::mt19937 gen(42);
        std::uniform_real_distribution< double >r(-1., 1.);
        for ( int ip = 0; ip < NIP; ip++ ) {
            E :: point(ip, xi [ ip ], w [ ip ]);
            auto n = E :: dNdxi(xi [ ip ]);
            for ( int i = 0; i < 2; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    dNdxi [ ip ] [ i ] [ a ] = n(i, a);
                }
            }
        }
        for ( int e = 0; e < W; e++ ) {
            for ( int a = 0; a < NN; a++ ) {
                for ( int j = 0; j < 2; j++ ) {
                    x [ e ] [ 2 * a + j ] = ( 1. + e ) * E :: vertices [ a ] [ j ] + 0.05 * r(gen);
                }
            }
            for ( int k = 0; k < NDOF; k++ ) {
                u [ e ] [ k ] = 1e-3 * r(gen);
            }
            for ( int ip = 0; ip < NIP; ip++ ) {
                t [ e ] [ ip ] = 0.5 + 0.25 * r(gen);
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

    /// dN/dxi at the natural coordinates (0, 0) for the shear row of the reduced shear integration (the center of the
    /// quadrilaterals as in PlaneStress2d; for the triangles a vertex, which serves as well as another point).
    void centerDNdxi(double n [ 2 ] [ NN ]) const
    {
        const double c [ 2 ] = { 0., 0. };
        auto m = E :: dNdxi(c);
        for ( int i = 0; i < 2; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                n [ i ] [ a ] = m(i, a);
            }
        }
    }
};

/**
 * Element e evaluated with double: geometry, strains, forces and stiffness; reducedShear takes the shear row at the
 * element center (as PlaneStress2d).
 */
template< class E, int NS >
struct Scalar {
    typedef typename E :: G G;
    typedef Solid2d< G :: NN, NS >K;
    static constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 2 * NN;
    double g [ NIP ] [ G :: NGEO ], dN [ NIP ] [ 2 ] [ NN ], sc [ 2 ] [ NN ], dV [ NIP ];
    double eps [ NIP ] [ NS ], f [ NDOF ], Ke [ NDOF * NDOF ];

    Scalar(const Data< E, NS > &t, int e, bool symmetric, bool reducedShear)
    {
        double nc [ 2 ] [ NN ], gc [ G :: NGEO ];
        t.centerDNdxi(nc);
        G :: geometry(nc, 1., 1., t.x [ e ], gc);
        G :: dNdx(nc, gc, sc);
        for ( int k = 0; k < NDOF; k++ ) {
            f [ k ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            G :: geometry(t.dNdxi [ ip ], t.w [ ip ], t.t [ e ] [ ip ], t.x [ e ], g [ ip ]);
            G :: dNdx(t.dNdxi [ ip ], g [ ip ], dN [ ip ]);
            dV [ ip ] = G :: dV(g [ ip ]);
            if ( reducedShear ) {
                K :: strain(dN [ ip ], sc, t.u [ e ], eps [ ip ]);
                K :: addForces(dN [ ip ], sc, t.sig [ e ] [ ip ], dV [ ip ], f);
            } else {
                K :: strain(dN [ ip ], t.u [ e ], eps [ ip ]);
                K :: addForces(dN [ ip ], t.sig [ e ] [ ip ], dV [ ip ], f);
            }
        }
        if ( reducedShear ) {
            K :: template stiffness< NIP, true >(NIP, dN, & sc, dV, & t.D [ e ] [ 0 ] [ 0 ], symmetric, Ke);
        } else {
            K :: template stiffness< NIP >(NIP, dN, dV, & t.D [ e ] [ 0 ] [ 0 ], symmetric, Ke);
        }
    }
};

/// The W elements evaluated together with Lanes<W> on interleaved arrays; checks every lane against Scalar.
template< class E, int NS >
void checkLanes(bool symmetric, bool reducedShear)
{
    typedef typename E :: G G;
    typedef Solid2d< G :: NN, NS >K;
    constexpr int NN = G :: NN, NIP = E :: NIP, NDOF = 2 * NN, NGEO = G :: NGEO;
    Data< E, NS >t(symmetric);
    std::vector< double >x(2 * NN * W), th(NIP * W), u(NDOF * W), sig(NIP * NS * W), D(NIP * NS * NS * W);
    for ( int e = 0; e < W; e++ ) {
        for ( int k = 0; k < 2 * NN; k++ ) {
            x [ k * W + e ] = t.x [ e ] [ k ];
        }
        for ( int k = 0; k < NDOF; k++ ) {
            u [ k * W + e ] = t.u [ e ] [ k ];
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            th [ ip * W + e ] = t.t [ e ] [ ip ];
            for ( int k = 0; k < NS; k++ ) {
                sig [ ( ip * NS + k ) * W + e ] = t.sig [ e ] [ ip ] [ k ];
            }
            for ( int k = 0; k < NS * NS; k++ ) {
                D [ ( ip * NS * NS + k ) * W + e ] = t.D [ e ] [ ip ] [ k ];
            }
        }
    }
    std::vector< double >g(NIP * NGEO * W), eps(NIP * NS * W), f(NDOF * W), Ke(NDOF * NDOF * W), gc(NGEO * W);
    R dN [ NIP ] [ 2 ] [ NN ], dV [ NIP ], sc [ 2 ] [ NN ];
    double nc [ 2 ] [ NN ];
    t.centerDNdxi(nc);
    G :: geometry(nc, 1., R(1.), asLanes< W >(x.data() ), asLanes< W >(gc.data() ) );
    G :: dNdx(nc, asLanes< W >(gc.data() ), sc);
    R *fl = asLanes< W >(f.data() );
    for ( int k = 0; k < NDOF; k++ ) {
        fl [ k ] = 0.;
    }
    for ( int ip = 0; ip < NIP; ip++ ) {
        R *gl = asLanes< W >(g.data() ) + ip * NGEO;
        G :: geometry(t.dNdxi [ ip ], t.w [ ip ], asLanes< W >(th.data() ) [ ip ], asLanes< W >(x.data() ), gl);
        G :: dNdx(t.dNdxi [ ip ], gl, dN [ ip ]);
        dV [ ip ] = G :: dV(gl);
        R *epsl = asLanes< W >(eps.data() ) + NS * ip, *sigl = asLanes< W >(sig.data() ) + NS * ip;
        if ( reducedShear ) {
            K :: strain(dN [ ip ], sc, asLanes< W >(u.data() ), epsl);
            K :: addForces(dN [ ip ], sc, sigl, dV [ ip ], fl);
        } else {
            K :: strain(dN [ ip ], asLanes< W >(u.data() ), epsl);
            K :: addForces(dN [ ip ], sigl, dV [ ip ], fl);
        }
    }
    if ( reducedShear ) {
        K :: template stiffness< NIP, true >(NIP, dN, & sc, dV, asLanes< W >(D.data() ), symmetric, asLanes< W >(Ke.data() ) );
    } else {
        K :: template stiffness< NIP >(NIP, dN, dV, asLanes< W >(D.data() ), symmetric, asLanes< W >(Ke.data() ) );
    }

    for ( int e = 0; e < W; e++ ) {
        Scalar< E, NS >s(t, e, symmetric, reducedShear);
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
 * The double results are those of the dense B matrix (NS x NDOF; plane strain with the zero zz row, the shear row
 * from the center derivatives with reducedShear): eps = B u, f = sum B^T sig dV, K = sum B^T D B dV, up to rounding.
 */
template< class E, int NS >
void checkDense(bool symmetric, bool reducedShear)
{
    constexpr int NN = E :: G :: NN, NIP = E :: NIP, NDOF = 2 * NN, XY = NS - 1;
    Data< E, NS >t(symmetric);
    for ( int e = 0; e < W; e++ ) {
        Scalar< E, NS >s(t, e, symmetric, reducedShear);
        std::vector< double >f(NDOF, 0.), Ke(NDOF * NDOF, 0.);
        double scale = 0.;
        for ( int ip = 0; ip < NIP; ip++ ) {
            double B [ NS ] [ NDOF ] = {};
            const double ( *sh ) [ NN ] = reducedShear ? s.sc : s.dN [ ip ];
            for ( int a = 0; a < NN; a++ ) {
                B [ 0 ] [ 2 * a ] = s.dN [ ip ] [ 0 ] [ a ];
                B [ 1 ] [ 2 * a + 1 ] = s.dN [ ip ] [ 1 ] [ a ];
                B [ XY ] [ 2 * a ] = sh [ 1 ] [ a ];
                B [ XY ] [ 2 * a + 1 ] = sh [ 0 ] [ a ];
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

/// Both checks for all variants of an element type: symmetric and unsymmetric D, shear row at the point or center.
template< class E, int NS >
void checkAll()
{
    for ( bool symmetric : { true, false } ) {
        for ( bool reducedShear : { false, true } ) {
            INFO("symmetric " << symmetric << ", reduced shear " << reducedShear);
            checkLanes< E, NS >(symmetric, reducedShear);
            checkDense< E, NS >(symmetric, reducedShear);
        }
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

/**
 * The geometry of the element is that of its fixed size interpolation kernel (see sameGeometryValue), dV = |det J| t w,
 * at the integration points and at the natural coordinates (0, 0), where PlaneStress2d evaluates its shear row.
 */
template< class E >
void checkGeometry()
{
    typedef typename E :: G G;
    constexpr int NN = G :: NN, NIP = E :: NIP;
    Data< E, 3 >t(true);
    for ( int e = 0; e < W; e++ ) {
        std::vector< Coordinates >c(NN);
        for ( int a = 0; a < NN; a++ ) {
            c [ a ] = Coordinates { t.x [ e ] [ 2 * a ], t.x [ e ] [ 2 * a + 1 ], 0. };
        }
        FEIVertexListGeometryWrapper cellgeo(c, E :: egt);
        for ( int ip = 0; ip < NIP; ip++ ) {
            auto jd = E :: evaldNdx(t.xi [ ip ], cellgeo);
            double g [ G :: NGEO ], d [ 2 ] [ NN ];
            G :: geometry(t.dNdxi [ ip ], t.w [ ip ], t.t [ e ] [ ip ], t.x [ e ], g);
            G :: dNdx(t.dNdxi [ ip ], g, d);
            INFO(std::setprecision(17) << "dV " << G :: dV(g) << " " << std::fabs(jd.first) * t.t [ e ] [ ip ] * t.w [ ip ]);
            REQUIRE(sameGeometryValue(G :: dV(g), std::fabs(jd.first) * t.t [ e ] [ ip ] * t.w [ ip ]) );
            for ( int i = 0; i < 2; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    INFO(std::setprecision(17) << "dN/dx(" << i << ", " << a << ") " << d [ i ] [ a ] << " " << jd.second(i, a) );
                    REQUIRE(sameGeometryValue(d [ i ] [ a ], jd.second(i, a) ) );
                }
            }
        }
        const double xi0 [ 2 ] = { 0., 0. };
        double nc [ 2 ] [ NN ], gc [ G :: NGEO ], dc [ 2 ] [ NN ];
        t.centerDNdxi(nc);
        auto jc = E :: evaldNdx(xi0, cellgeo);
        G :: geometry(nc, 1., 1., t.x [ e ], gc);
        G :: dNdx(nc, gc, dc);
        for ( int i = 0; i < 2; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                INFO(std::setprecision(17) << "center dN/dx(" << i << ", " << a << ") " << dc [ i ] [ a ] << " " << jc.second(i, a) );
                REQUIRE(sameGeometryValue(dc [ i ] [ a ], jc.second(i, a) ) );
            }
        }
    }
}
} // end anonymous namespace


TEST_CASE("Solid2d, plane stress: Lanes<4> gives the double results, which are those of the dense B")
{
    SECTION("4-node quad") { checkAll< Quad4, 3 >(); }
    SECTION("8-node quad") { checkAll< Quad8, 3 >(); }
    SECTION("9-node quad") { checkAll< Quad9, 3 >(); }
    SECTION("3-node triangle") { checkAll< Tri3, 3 >(); }
    SECTION("6-node triangle") { checkAll< Tri6, 3 >(); }
}


TEST_CASE("Solid2d, plane strain: Lanes<4> gives the double results, which are those of the dense B")
{
    SECTION("4-node quad") { checkAll< Quad4, 4 >(); }
    SECTION("8-node quad") { checkAll< Quad8, 4 >(); }
    SECTION("3-node triangle") { checkAll< Tri3, 4 >(); }
    SECTION("6-node triangle") { checkAll< Tri6, 4 >(); }
}


TEST_CASE("IsoGeometry2d and Tri3Geometry are the geometry of the 2D interpolations' evaldNdx")
{
    SECTION("IsoGeometry2d<4>, FEI2dQuadLin") { checkGeometry< Quad4 >(); }
    SECTION("IsoGeometry2d<8>, FEI2dQuadQuad") { checkGeometry< Quad8 >(); }
    SECTION("IsoGeometry2d<9>, FEI2dQuadBiQuad") { checkGeometry< Quad9 >(); }
    SECTION("Tri3Geometry, FEI2dTrLin") { checkGeometry< Tri3 >(); }
    SECTION("IsoGeometry2d<6>, FEI2dTrQuad") { checkGeometry< Tri6 >(); }
}
