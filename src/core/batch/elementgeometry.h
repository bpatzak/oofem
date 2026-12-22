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


#ifndef elementgeometry_h
#define elementgeometry_h

#include "batch/lanes.h"

/**
 * @file
 * Point-wise geometry of isoparametric element interpolations (dN/dx and the volume of an integration point from
 * dN/dxi and the node coordinates), written once as templates on the number type R: R = double evaluates one element
 * (the fixed size object oriented loops), R = Lanes<W> evaluates W elements at once (the batched path, see
 * src/core/batch). Used by the kinematics of the structural (src/sm/Elements/elementtraits.h) and transport elements.
 */

namespace oofem {
/**
 * Geometry of an isoparametric 3D interpolation with NN nodes, from the derivatives dN/dxi at the integration points.
 *
 * Geometry data of an integration point (NGEO values): the inverse of the transposed Jacobian (3 x 3, row by row) and
 * dV = |det J| w. The Jacobian, its determinant and inverse are formed by the steps of the fixed size interpolation
 * kernels (FEInterpolation3d::giveJacobianTransposed, FloatMatrixF det and inv_33, e.g. FEI3dHexaLin::evaldNdx), so
 * they are the same; dN/dx = J^-T dN/dxi as FloatMatrixF dot.
 */
template< int NN_ >
struct IsoGeometry3d {
    static constexpr int NN = NN_, NGEO = 10;
    /// dN/dxi at an integration point (rows d/dxi, d/deta, d/dzeta).
    typedef double DNdxi[ 3 ] [ NN ];

    /**
     * Named view of the geometry data of an integration point (NGEO values of the number type R, const R to read):
     * with double those of one element, with Lanes those of the lanes of a group of the batch (interleaved).
     */
    template< class R >
    struct Data {
        R *v;
        /// Inverse of the transposed Jacobian, J^-T (row i, column j).
        OOFEM_FORCE_INLINE R &invJT(int i, int j) const { return v [ 3 * i + j ]; }
        /// Volume of the integration point, |det J| w.
        OOFEM_FORCE_INLINE R &dV() const { return v [ 9 ]; }
    };

    /**
     * Geometry data g (NGEO values) at an integration point.
     * @param n dN/dxi at the point.
     * @param w Integration weight.
     * @param x Node coordinates (x, y, z of node 1, node 2, ...).
     */
    template< class R >
    static OOFEM_FORCE_INLINE void geometry(const DNdxi &n, double w, const R *x, R *gv)
    {
        const Data< R >g { gv };
        R m [ 3 ] [ 3 ];
        for ( int i = 0; i < 3; i++ ) {
            for ( int j = 0; j < 3; j++ ) {
                m [ i ] [ j ] = 0.;
            }
        }
        for ( int a = 0; a < NN; a++ ) {
            for ( int i = 0; i < 3; i++ ) {
                const double ni = n [ i ] [ a ];
                for ( int j = 0; j < 3; j++ ) {
                    m [ i ] [ j ] += ni * x [ 3 * a + j ];
                }
            }
        }
        const R m00 = m [ 0 ] [ 0 ], m01 = m [ 0 ] [ 1 ], m02 = m [ 0 ] [ 2 ];
        const R m10 = m [ 1 ] [ 0 ], m11 = m [ 1 ] [ 1 ], m12 = m [ 1 ] [ 2 ];
        const R m20 = m [ 2 ] [ 0 ], m21 = m [ 2 ] [ 1 ], m22 = m [ 2 ] [ 2 ];
        const R d = m00 * m11 * m22 + m01 * m12 * m20 +
                    m02 * m10 * m21 - m02 * m11 * m20 -
                    m12 * m21 * m00 - m22 * m01 * m10;
        g.invJT(0, 0) = ( m11 * m22 - m12 * m21 ) / d;
        g.invJT(1, 0) = ( m12 * m20 - m10 * m22 ) / d;
        g.invJT(2, 0) = ( m10 * m21 - m11 * m20 ) / d;
        g.invJT(0, 1) = ( m02 * m21 - m01 * m22 ) / d;
        g.invJT(1, 1) = ( m00 * m22 - m02 * m20 ) / d;
        g.invJT(2, 1) = ( m01 * m20 - m00 * m21 ) / d;
        g.invJT(0, 2) = ( m01 * m12 - m02 * m11 ) / d;
        g.invJT(1, 2) = ( m02 * m10 - m00 * m12 ) / d;
        g.invJT(2, 2) = ( m00 * m11 - m01 * m10 ) / d;
        g.dV() = fabs(d) * w;
    }

    /// dN/dx (rows d/dx, d/dy, d/dz) at an integration point from dN/dxi there and its geometry data g.
    template< class R >
    static OOFEM_FORCE_INLINE void dNdx(const DNdxi &n, const R *gv, R d [ 3 ] [ NN ])
    {
        const Data< const R >g { gv };
        for ( int i = 0; i < 3; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                R c = 0.;
                for ( int k = 0; k < 3; k++ ) {
                    c += g.invJT(i, k) * n [ k ] [ a ];
                }
                d [ i ] [ a ] = c;
            }
        }
    }

    /// The volume dV of an integration point from its geometry data.
    template< class R >
    static OOFEM_FORCE_INLINE const R &dV(const R *g) { return Data< const R > { g }.dV(); }
};


/**
 * Geometry of the linear tetrahedron (FEI3dTetLin): dN/dx is constant and given in closed form by the vertex
 * coordinates, with the expressions of FEI3dTetLin::evaldNdx, so it is the same; det J (positive for valid elements,
 * see FEI3dTetLin::evaldNdxi) is that of evaldNdx and giveTransformationJacobian.
 *
 * Geometry data of an integration point (NGEO values): dN/dx (node by node: d/dx, d/dy, d/dz) and dV = |det J| w.
 */
struct Tet4Geometry {
    static constexpr int NN = 4, NGEO = 13;
    /// dN/dxi (not used: constant, the closed form does not need it).
    typedef double DNdxi[ 3 ] [ NN ];

    /// Named view of the geometry data of an integration point (see IsoGeometry3d::Data).
    template< class R >
    struct Data {
        R *v;
        /// dN/dx of node a, derivative i (d/dx, d/dy, d/dz).
        OOFEM_FORCE_INLINE R &dNdx(int a, int i) const { return v [ 3 * a + i ]; }
        /// Volume of the integration point, |det J| w.
        OOFEM_FORCE_INLINE R &dV() const { return v [ 12 ]; }
    };

    /// det J of the closed form of FEI3dTetLin::evaldNdx from the node coordinates x.
    template< class R >
    static OOFEM_FORCE_INLINE R detJ(const R *x)
    {
        const R &x1 = x [ 0 ], &y1 = x [ 1 ], &z1 = x [ 2 ], &x2 = x [ 3 ], &y2 = x [ 4 ], &z2 = x [ 5 ];
        const R &x3 = x [ 6 ], &y3 = x [ 7 ], &z3 = x [ 8 ], &x4 = x [ 9 ], &y4 = x [ 10 ], &z4 = x [ 11 ];
        return ( ( x4 - x1 ) * ( y2 - y1 ) * ( z3 - z1 ) - ( x4 - x1 ) * ( y3 - y1 ) * ( z2 - z1 ) +
                 ( x3 - x1 ) * ( y4 - y1 ) * ( z2 - z1 ) - ( x2 - x1 ) * ( y4 - y1 ) * ( z3 - z1 ) +
                 ( x2 - x1 ) * ( y3 - y1 ) * ( z4 - z1 ) - ( x3 - x1 ) * ( y2 - y1 ) * ( z4 - z1 ) );
    }

    /// Geometry data g (NGEO values) at an integration point of weight w from the node coordinates x.
    template< class R >
    static OOFEM_FORCE_INLINE void geometry(const DNdxi & /*n*/, double w, const R *x, R *gv)
    {
        const Data< R >g { gv };
        const R &x1 = x [ 0 ], &y1 = x [ 1 ], &z1 = x [ 2 ], &x2 = x [ 3 ], &y2 = x [ 4 ], &z2 = x [ 5 ];
        const R &x3 = x [ 6 ], &y3 = x [ 7 ], &z3 = x [ 8 ], &x4 = x [ 9 ], &y4 = x [ 10 ], &z4 = x [ 11 ];
        const R d = detJ(x);
        // ans * (1. / detJ) of FEI3dTetLin::evaldNdx
        const R s = 1. / d;
        g.dNdx(0, 0) = -( ( y3 - y2 ) * ( z4 - z2 ) - ( y4 - y2 ) * ( z3 - z2 ) ) * s;
        g.dNdx(0, 1) = -( ( x4 - x2 ) * ( z3 - z2 ) - ( x3 - x2 ) * ( z4 - z2 ) ) * s;
        g.dNdx(0, 2) = -( ( x3 - x2 ) * ( y4 - y2 ) - ( x4 - x2 ) * ( y3 - y2 ) ) * s;
        g.dNdx(1, 0) = ( ( y4 - y3 ) * ( z1 - z3 ) - ( y1 - y3 ) * ( z4 - z3 ) ) * s;
        g.dNdx(1, 1) = ( ( x1 - x3 ) * ( z4 - z3 ) - ( x4 - x3 ) * ( z1 - z3 ) ) * s;
        g.dNdx(1, 2) = ( ( x4 - x3 ) * ( y1 - y3 ) - ( x1 - x3 ) * ( y4 - y3 ) ) * s;
        g.dNdx(2, 0) = -( ( y1 - y4 ) * ( z2 - z4 ) - ( y2 - y4 ) * ( z1 - z4 ) ) * s;
        g.dNdx(2, 1) = -( ( x2 - x4 ) * ( z1 - z4 ) - ( x1 - x4 ) * ( z2 - z4 ) ) * s;
        g.dNdx(2, 2) = -( ( x1 - x4 ) * ( y2 - y4 ) - ( x2 - x4 ) * ( y1 - y4 ) ) * s;
        g.dNdx(3, 0) = ( ( y2 - y1 ) * ( z3 - z1 ) - ( y3 - y1 ) * ( z2 - z1 ) ) * s;
        g.dNdx(3, 1) = ( ( x3 - x1 ) * ( z2 - z1 ) - ( x2 - x1 ) * ( z3 - z1 ) ) * s;
        g.dNdx(3, 2) = ( ( x2 - x1 ) * ( y3 - y1 ) - ( x3 - x1 ) * ( y2 - y1 ) ) * s;
        g.dV() = fabs(d) * w;
    }

    /// dN/dx (rows d/dx, d/dy, d/dz) from the geometry data g.
    template< class R >
    static OOFEM_FORCE_INLINE void dNdx(const DNdxi & /*n*/, const R *gv, R d [ 3 ] [ NN ])
    {
        const Data< const R >g { gv };
        for ( int a = 0; a < NN; a++ ) {
            for ( int i = 0; i < 3; i++ ) {
                d [ i ] [ a ] = g.dNdx(a, i);
            }
        }
    }

    /// The volume dV of an integration point from its geometry data.
    template< class R >
    static OOFEM_FORCE_INLINE const R &dV(const R *g) { return Data< const R > { g }.dV(); }
};


/**
 * Geometry of an isoparametric 2D interpolation with NN nodes in the x-y plane, from the derivatives dN/dxi at the
 * integration points (2D counterpart of IsoGeometry3d).
 *
 * Geometry data of an integration point (Data, NGEO values): the inverse of the transposed Jacobian and dV =
 * |det J| t w with the thickness t. The Jacobian, its determinant and inverse are formed by the steps of the fixed
 * size interpolation kernels (FEInterpolation2d::giveJacobianTransposed, FloatMatrixF det and inv_22, dot; e.g.
 * FEI2dQuadLin::evaldNdx), and dV as Structural2DElement::computeVolumeAround, so they are the same.
 */
template< int NN_ >
struct IsoGeometry2d {
    /// NN nodes; ND rows of the shape data at a point (dN/dxi, dN/deta) and of dN/dx; NGEO geometry values.
    static constexpr int NN = NN_, ND = 2, NGEO = 5;
    /// dN/dxi at an integration point (rows d/dxi, d/deta).
    typedef double DNdxi[ 2 ] [ NN ];

    /// Named view of the geometry data of an integration point (see IsoGeometry3d::Data).
    template< class R >
    struct Data {
        R *v;
        /// Inverse of the transposed Jacobian, J^-T (row i, column j).
        OOFEM_FORCE_INLINE R &invJT(int i, int j) const { return v [ 2 * i + j ]; }
        /// Volume of the integration point, |det J| t w.
        OOFEM_FORCE_INLINE R &dV() const { return v [ 4 ]; }
    };

    /**
     * Geometry data g (NGEO values) at an integration point.
     * @param n dN/dxi at the point.
     * @param w Integration weight.
     * @param t Thickness at the point.
     * @param x Node coordinates (x, y of node 1, node 2, ...).
     */
    template< class R >
    static OOFEM_FORCE_INLINE void geometry(const DNdxi &n, double w, const R &t, const R *x, R *gv)
    {
        const Data< R >g { gv };
        R m00 = 0., m01 = 0., m10 = 0., m11 = 0.;
        for ( int a = 0; a < NN; a++ ) {
            const R &xa = x [ 2 * a ], &ya = x [ 2 * a + 1 ];
            m00 += n [ 0 ] [ a ] * xa;
            m01 += n [ 0 ] [ a ] * ya;
            m10 += n [ 1 ] [ a ] * xa;
            m11 += n [ 1 ] [ a ] * ya;
        }
        const R d = m00 * m11 - m01 * m10;
        g.invJT(0, 0) = m11 / d;
        g.invJT(1, 0) = -m10 / d;
        g.invJT(0, 1) = -m01 / d;
        g.invJT(1, 1) = m00 / d;
        g.dV() = fabs(d) * t * w;
    }

    /// dN/dx (rows d/dx, d/dy) at an integration point from dN/dxi there and its geometry data g.
    template< class R >
    static OOFEM_FORCE_INLINE void dNdx(const DNdxi &n, const R *gv, R d [ 2 ] [ NN ])
    {
        const Data< const R >g { gv };
        for ( int i = 0; i < 2; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                R c = 0.;
                for ( int k = 0; k < 2; k++ ) {
                    c += g.invJT(i, k) * n [ k ] [ a ];
                }
                d [ i ] [ a ] = c;
            }
        }
    }

    /// The volume dV of an integration point from its geometry data.
    template< class R >
    static OOFEM_FORCE_INLINE const R &dV(const R *g) { return Data< const R > { g }.dV(); }
};


/**
 * Geometry of the linear triangle (FEI2dTrLin) in the x-y plane: dN/dx is constant and given in closed form by the
 * vertex coordinates, with the expressions of FEI2dTrLin::evaldNdx; dV = |det J| t w with det J of
 * FEI2dTrLin::giveTransformationJacobian (the same value), as Structural2DElement::computeVolumeAround.
 *
 * Geometry data of an integration point (Data, NGEO values): dN/dx node by node and dV.
 */
struct Tri3Geometry {
    /// See IsoGeometry2d.
    static constexpr int NN = 3, ND = 2, NGEO = 7;
    /// dN/dxi (not used: constant, the closed form does not need it).
    typedef double DNdxi[ 2 ] [ NN ];

    /// Named view of the geometry data of an integration point (see IsoGeometry3d::Data).
    template< class R >
    struct Data {
        R *v;
        /// dN/dx of node a, derivative i (d/dx, d/dy).
        OOFEM_FORCE_INLINE R &dNdx(int a, int i) const { return v [ 2 * a + i ]; }
        /// Volume of the integration point, |det J| t w.
        OOFEM_FORCE_INLINE R &dV() const { return v [ 6 ]; }
    };

    /// Geometry data g at an integration point of weight w, thickness t, from the node coordinates x.
    template< class R >
    static OOFEM_FORCE_INLINE void geometry(const DNdxi & /*n*/, double w, const R &t, const R *x, R *gv)
    {
        const Data< R >g { gv };
        const R &x1 = x [ 0 ], &y1 = x [ 1 ], &x2 = x [ 2 ], &y2 = x [ 3 ], &x3 = x [ 4 ], &y3 = x [ 5 ];
        const R d = x1 * ( y2 - y3 ) + x2 * ( y3 - y1 ) + x3 * ( y1 - y2 );
        // ans * (1. / detJ) of FEI2dTrLin::evaldNdx
        const R s = 1. / d;
        g.dNdx(0, 0) = ( y2 - y3 ) * s;
        g.dNdx(0, 1) = ( x3 - x2 ) * s;
        g.dNdx(1, 0) = ( y3 - y1 ) * s;
        g.dNdx(1, 1) = ( x1 - x3 ) * s;
        g.dNdx(2, 0) = ( y1 - y2 ) * s;
        g.dNdx(2, 1) = ( x2 - x1 ) * s;
        g.dV() = fabs(d) * t * w;
    }

    /// dN/dx (rows d/dx, d/dy) from the geometry data g.
    template< class R >
    static OOFEM_FORCE_INLINE void dNdx(const DNdxi & /*n*/, const R *gv, R d [ 2 ] [ NN ])
    {
        const Data< const R >g { gv };
        for ( int a = 0; a < NN; a++ ) {
            for ( int i = 0; i < 2; i++ ) {
                d [ i ] [ a ] = g.dNdx(a, i);
            }
        }
    }

    /// The volume dV of an integration point from its geometry data.
    template< class R >
    static OOFEM_FORCE_INLINE const R &dV(const R *g) { return Data< const R > { g }.dV(); }
};


/**
 * Geometry of an axisymmetric element (x the radius r, y the axis), built on the geometry P of its plane
 * interpolation (IsoGeometry2d, Tri3Geometry): the shape data at a point have a third row, the shape functions N, from
 * which the radius r = sum N_a x_a is formed; dV = |det J| r w (the Axi interpolations multiply det J by r, no 2 pi;
 * AxisymElement::computeVolumeAround), and dN/dx has a third row, N / r, the hoop row of B
 * (AxisymElement::computeBmatrixAt). r is formed in the order of the generic B and of the Axi interpolations
 * (FEI2dTrLinAxi::giveTransformationJacobian), and |det J| r w equals |r det J| w for r > 0, so the values are the
 * same as there.
 *
 * Geometry data of a point (NGEO values): those of P, with r in place of the thickness in dV, and r.
 */
template< class P >
struct AxiGeometry2d {
    /// See IsoGeometry2d; ND = 3 rows: dN/dxi, dN/deta, N (shape data), and d/dx, d/dy, N / r (dN/dx).
    static constexpr int NN = P :: NN, ND = 3, NGEO = P :: NGEO + 1;
    /// Shape data at a point: dN/dxi, dN/deta and N.
    typedef double DNdxi[ ND ] [ NN ];

    /// Named view of the geometry data of a point (see IsoGeometry3d::Data): those of P and the radius.
    template< class R >
    struct Data {
        R *v;
        /// Radius of the point, r = sum N_a x_a.
        OOFEM_FORCE_INLINE R &r() const { return v [ P :: NGEO ]; }
    };

    /// The rows dN/dxi, dN/deta of the shape data n (the shape data of P).
    static OOFEM_FORCE_INLINE const typename P :: DNdxi &planar(const DNdxi &n)
    { return * reinterpret_cast< const typename P :: DNdxi * >( & n ); }

    /**
     * Geometry data g (NGEO values) at a point.
     * @param n Shape data at the point (dN/dxi, dN/deta, N).
     * @param w Integration weight.
     * @param t Not used (the thickness of the plane elements).
     * @param x Node coordinates (r, z of node 1, node 2, ...).
     */
    template< class R >
    static OOFEM_FORCE_INLINE void geometry(const DNdxi &n, double w, const R & /*t*/, const R *x, R *gv)
    {
        R r = 0.;
        for ( int a = 0; a < NN; a++ ) {
            r += x [ 2 * a ] * n [ 2 ] [ a ];
        }
        // |det J| |r| w: the generic |r det J| w for any sign of r (IEEE: |d| |r| == |r d|)
        P :: geometry(planar(n), w, R(fabs(r) ), x, gv);
        Data< R > { gv }.r() = r;
    }

    /// dN/dx (rows d/dx, d/dy) and the hoop row N / r at a point from its shape data n and geometry data g.
    template< class R >
    static OOFEM_FORCE_INLINE void dNdx(const DNdxi &n, const R *gv, R d [ ND ] [ NN ])
    {
        P :: dNdx(planar(n), gv, d);
        const R r = Data< const R > { gv }.r();
        for ( int a = 0; a < NN; a++ ) {
            d [ 2 ] [ a ] = n [ 2 ] [ a ] / r;
        }
    }

    /// The volume dV of a point from its geometry data.
    template< class R >
    static OOFEM_FORCE_INLINE const R &dV(const R *g) { return P :: dV(g); }
};
} // end namespace oofem
#endif // elementgeometry_h
