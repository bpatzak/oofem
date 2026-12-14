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


#ifndef elementtraits_h
#define elementtraits_h

#include "batch/lanes.h"

/**
 * @file
 * Point-wise kinematics of element families, written once as templates on the number type R: R = double evaluates one
 * element (the object oriented path), R = Lanes<W> evaluates W elements at once (the batched path, see
 * src/sm/Batch). Both make the same operations in the same order, so their results are the same.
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
 * Small strain kinematics of a 3D solid element with NN nodes (3 displacement dofs per node, u v w of node 1, node 2,
 * ...), given dN/dx at an integration point (from a geometry, IsoGeometry3d or Tet4Geometry). Strains in Voigt order
 * xx, yy, zz, yz, xz, xy with engineering shear strains (the B matrix of Structural3DElement::computeBmatrixAt), used
 * through its structure: three nonzeros per column.
 */
template< int NN >
struct Solid3d {
    static constexpr int NDOF = 3 * NN, NSTRAIN = 6;

    /// Strains eps = B u (NSTRAIN values) from dN/dx and the element unknowns u (NDOF values).
    template< class R >
    static OOFEM_FORCE_INLINE void strain(const R d [ 3 ] [ NN ], const R *u, R *eps)
    {
        R exx = 0., eyy = 0., ezz = 0., gyz = 0., gxz = 0., gxy = 0.;
        for ( int a = 0; a < NN; a++ ) {
            const R &dx = d [ 0 ] [ a ], &dy = d [ 1 ] [ a ], &dz = d [ 2 ] [ a ];
            const R &ux = u [ 3 * a ], &uy = u [ 3 * a + 1 ], &uz = u [ 3 * a + 2 ];
            exx += dx * ux;
            eyy += dy * uy;
            ezz += dz * uz;
            gyz += dz * uy + dy * uz;
            gxz += dz * ux + dx * uz;
            gxy += dy * ux + dx * uy;
        }
        eps [ 0 ] = exx;
        eps [ 1 ] = eyy;
        eps [ 2 ] = ezz;
        eps [ 3 ] = gyz;
        eps [ 4 ] = gxz;
        eps [ 5 ] = gxy;
    }

    /// Adds B^T sig dV to the element forces f (NDOF values).
    template< class R >
    static OOFEM_FORCE_INLINE void addForces(const R d [ 3 ] [ NN ], const R *sig, const R &dV, R *f)
    {
        const R sxx = sig [ 0 ] * dV, syy = sig [ 1 ] * dV, szz = sig [ 2 ] * dV;
        const R syz = sig [ 3 ] * dV, sxz = sig [ 4 ] * dV, sxy = sig [ 5 ] * dV;
        for ( int a = 0; a < NN; a++ ) {
            const R &dx = d [ 0 ] [ a ], &dy = d [ 1 ] [ a ], &dz = d [ 2 ] [ a ];
            f [ 3 * a ] += dx * sxx + dz * sxz + dy * sxy;
            f [ 3 * a + 1 ] += dy * syy + dz * syz + dx * sxy;
            f [ 3 * a + 2 ] += dz * szz + dy * syz + dx * sxz;
        }
    }

    /**
     * Element stiffness K = sum_ip B^T D B dV (NDOF x NDOF, row major) by 3 x 3 node blocks
     * K_ab = sum_ip B_a^T (D B_b dV), each summed over the integration points from zero, ip by ip (the same sums as
     * adding the contributions of the integration points one after another). B_a (6 x 3) has three nonzeros per
     * column: u: rows xx (dN/dx), xz (dN/dz), xy (dN/dy); v: yy (dN/dy), yz (dN/dz), xy (dN/dx); w: zz (dN/dz),
     * yz (dN/dy), xz (dN/dx).
     * @param nip Number of integration points (at most NIPMAX).
     * @param dN dN/dx at the integration points.
     * @param dV Volumes of the integration points.
     * @param D Material stiffness at the integration points (6 x 6 each, row major).
     * @param symmetric The material stiffness matrices are symmetric: the blocks a <= b are computed and mirrored.
     */
    template< int NIPMAX, class R >
    static OOFEM_FORCE_INLINE void stiffness(int nip, const R ( *dN ) [ 3 ] [ NN ], const R *dV, const R *D,
                                             bool symmetric, R *K)
    {
        for ( int b = 0; b < NN; b++ ) {
            // D B_b dV at all integration points
            R DB [ NIPMAX ] [ 6 ] [ 3 ];
            for ( int ip = 0; ip < nip; ip++ ) {
                const R x = dN [ ip ] [ 0 ] [ b ] * dV [ ip ], y = dN [ ip ] [ 1 ] [ b ] * dV [ ip ],
                        z = dN [ ip ] [ 2 ] [ b ] * dV [ ip ];
                for ( int r = 0; r < 6; r++ ) {
                    const R *Dr = D + 36 * ip + 6 * r;
                    DB [ ip ] [ r ] [ 0 ] = Dr [ 0 ] * x + Dr [ 4 ] * z + Dr [ 5 ] * y;
                    DB [ ip ] [ r ] [ 1 ] = Dr [ 1 ] * y + Dr [ 3 ] * z + Dr [ 5 ] * x;
                    DB [ ip ] [ r ] [ 2 ] = Dr [ 2 ] * z + Dr [ 3 ] * y + Dr [ 4 ] * x;
                }
            }
            const int aEnd = symmetric ? b + 1 : NN;
            for ( int a = 0; a < aEnd; a++ ) {
                R k [ 3 ] [ 3 ];
                for ( int r = 0; r < 3; r++ ) {
                    for ( int c = 0; c < 3; c++ ) {
                        k [ r ] [ c ] = 0.;
                    }
                }
                for ( int ip = 0; ip < nip; ip++ ) {
                    const R &xa = dN [ ip ] [ 0 ] [ a ], &ya = dN [ ip ] [ 1 ] [ a ], &za = dN [ ip ] [ 2 ] [ a ];
                    const R ( *g ) [ 3 ] = DB [ ip ];
                    for ( int c = 0; c < 3; c++ ) {
                        k [ 0 ] [ c ] += xa * g [ 0 ] [ c ] + za * g [ 4 ] [ c ] + ya * g [ 5 ] [ c ];
                        k [ 1 ] [ c ] += ya * g [ 1 ] [ c ] + za * g [ 3 ] [ c ] + xa * g [ 5 ] [ c ];
                        k [ 2 ] [ c ] += za * g [ 2 ] [ c ] + ya * g [ 3 ] [ c ] + xa * g [ 4 ] [ c ];
                    }
                }
                for ( int r = 0; r < 3; r++ ) {
                    for ( int c = 0; c < 3; c++ ) {
                        K [ ( 3 * a + r ) * NDOF + 3 * b + c ] = k [ r ] [ c ];
                        if ( symmetric && a != b ) {
                            K [ ( 3 * b + c ) * NDOF + 3 * a + r ] = k [ r ] [ c ];
                        }
                    }
                }
            }
        }
    }
};
} // end namespace oofem
#endif // elementtraits_h
