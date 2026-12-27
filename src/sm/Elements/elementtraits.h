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
#include "batch/elementgeometry.h"

/**
 * @file
 * Point-wise kinematics of element families, written once as templates on the number type R: R = double evaluates one
 * element (the object oriented path), R = Lanes<W> evaluates W elements at once (the batched path, see
 * src/sm/Batch). Both make the same operations in the same order, so their results are the same. The geometries
 * (IsoGeometry3d, Tet4Geometry, IsoGeometry2d, Tri3Geometry, AxiGeometry2d) are in src/core/batch/elementgeometry.h.
 */

namespace oofem {
/**
 * Kinematics of a 3D solid element with NN nodes (3 displacement dofs per node, u v w of node 1, node 2, ...), given
 * dN/dx at an integration point (from a geometry, IsoGeometry3d or Tet4Geometry). Small strains: strains in Voigt
 * order xx, yy, zz, yz, xz, xy with engineering shear strains (the B matrix of Structural3DElement::computeBmatrixAt),
 * used through its structure: three nonzeros per column. Large deformations (total Lagrangian): the deformation
 * gradient F = I + BH u, the forces BH^T P dV and the stiffness BH^T (dP/dF) BH dV (defGrad, addForcesF, stiffnessF).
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

    // --- large deformations (nlgeo 1, total Lagrangian: the first Piola-Kirchhoff stress P and dP/dF) ---

    /**
     * The row of the displacement gradient H (Voigt order 11, 22, 33, 23, 13, 12, 32, 31, 21; the BH matrix of
     * Structural3DElement::computeBHmatrixAt) of H(i, j) = du_i/dx_j: the dof i (u, v, w) of a node enters through its
     * derivative j (x, y, z) the rows hrow[i][j] (three nonzeros per column of BH).
     */
    static constexpr int hrow [ 3 ] [ 3 ] = { { 0, 5, 4 }, { 8, 1, 3 }, { 7, 6, 2 } };

    /// Deformation gradient F = I + BH u (9 values, the Voigt order of hrow) from dN/dx (with respect to the reference
    /// configuration) and the element unknowns u (NDOF values).
    template< class R >
    static OOFEM_FORCE_INLINE void defGrad(const R d [ 3 ] [ NN ], const R *u, R *F)
    {
        R H [ 9 ];
        for ( int k = 0; k < 9; k++ ) {
            H [ k ] = 0.;
        }
        for ( int a = 0; a < NN; a++ ) {
            for ( int i = 0; i < 3; i++ ) {
                const R &ui = u [ 3 * a + i ];
                for ( int j = 0; j < 3; j++ ) {
                    H [ hrow [ i ] [ j ] ] += d [ j ] [ a ] * ui;
                }
            }
        }
        for ( int k = 0; k < 9; k++ ) {
            F [ k ] = H [ k ];
        }
        for ( int k = 0; k < 3; k++ ) {
            F [ k ] = H [ k ] + R(1.);
        }
    }

    /// Adds BH^T P dV to the element forces f (NDOF values), P the first Piola-Kirchhoff stress (9 values, the Voigt
    /// order of hrow).
    template< class R >
    static OOFEM_FORCE_INLINE void addForcesF(const R d [ 3 ] [ NN ], const R *P, const R &dV, R *f)
    {
        R p [ 9 ];
        for ( int k = 0; k < 9; k++ ) {
            p [ k ] = P [ k ] * dV;
        }
        for ( int a = 0; a < NN; a++ ) {
            const R &dx = d [ 0 ] [ a ], &dy = d [ 1 ] [ a ], &dz = d [ 2 ] [ a ];
            for ( int i = 0; i < 3; i++ ) {
                f [ 3 * a + i ] += dx * p [ hrow [ i ] [ 0 ] ] + dy * p [ hrow [ i ] [ 1 ] ] + dz * p [ hrow [ i ] [ 2 ] ];
            }
        }
    }

    /**
     * Element stiffness K = sum_ip BH^T A BH dV (NDOF x NDOF, row major), A = dP/dF, by 3 x 3 node blocks summed over
     * the integration points from zero, ip by ip (as stiffness).
     * @param nip Number of integration points (at most NIPMAX).
     * @param dN dN/dx at the integration points.
     * @param dV Volumes of the integration points.
     * @param A dP/dF at the integration points (9 x 9 each, row major, the Voigt order of hrow).
     * @param symmetric The matrices A are symmetric: the blocks a <= b are computed and mirrored.
     */
    template< int NIPMAX, class R >
    static OOFEM_FORCE_INLINE void stiffnessF(int nip, const R ( *dN ) [ 3 ] [ NN ], const R *dV, const R *A,
                                              bool symmetric, R *K)
    {
        for ( int b = 0; b < NN; b++ ) {
            // A BH_b dV at all integration points
            R AB [ NIPMAX ] [ 9 ] [ 3 ];
            for ( int ip = 0; ip < nip; ip++ ) {
                const R x = dN [ ip ] [ 0 ] [ b ] * dV [ ip ], y = dN [ ip ] [ 1 ] [ b ] * dV [ ip ],
                        z = dN [ ip ] [ 2 ] [ b ] * dV [ ip ];
                for ( int r = 0; r < 9; r++ ) {
                    const R *Ar = A + 81 * ip + 9 * r;
                    for ( int c = 0; c < 3; c++ ) {
                        AB [ ip ] [ r ] [ c ] = Ar [ hrow [ c ] [ 0 ] ] * x + Ar [ hrow [ c ] [ 1 ] ] * y +
                                                Ar [ hrow [ c ] [ 2 ] ] * z;
                    }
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
                    const R ( *g ) [ 3 ] = AB [ ip ];
                    for ( int r = 0; r < 3; r++ ) {
                        for ( int c = 0; c < 3; c++ ) {
                            k [ r ] [ c ] += xa * g [ hrow [ r ] [ 0 ] ] [ c ] + ya * g [ hrow [ r ] [ 1 ] ] [ c ] +
                                             za * g [ hrow [ r ] [ 2 ] ] [ c ];
                        }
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


/**
 * Small strain kinematics of a 2D solid element with NN nodes in the x-y plane (2 displacement dofs per node, u v of
 * node 1, node 2, ...), given dN/dx at an integration point (IsoGeometry2d, Tri3Geometry). NS strain components:
 * plane stress 3 (xx, yy, xy; the B matrix of PlaneStressElement::computeBmatrixAt) or plane strain 4 (xx, yy,
 * zz = 0, xy; PlaneStrainElement::computeBmatrixAt), engineering shear strain; used through the structure of B.
 *
 * The shear row xy of B takes its own derivatives s (dN/dx, same layout as d): s = d at the integration point, or,
 * for a reduced (selective) integration of the shear term, dN/dx at another point (PlaneStress2d: the element
 * center).
 */
template< int NN, int NS >
struct Solid2d {
    static_assert(NS == 3 || NS == 4, "plane stress (3) or plane strain (4) strains");
    static constexpr int NDOF = 2 * NN, NSTRAIN = NS;
    /// Index of the shear strain xy.
    static constexpr int XY = NS - 1;

    /**
     * Strains eps = B u (NSTRAIN values; zz = 0 in plane strain) from dN/dx and the element unknowns u.
     * @param d dN/dx for the normal strains (rows d/dx, d/dy).
     * @param s dN/dx for the shear strain (d, or those of the reduced shear integration).
     */
    template< class R >
    static OOFEM_FORCE_INLINE void strain(const R d [ 2 ] [ NN ], const R s [ 2 ] [ NN ], const R *u, R *eps)
    {
        R exx = 0., eyy = 0., gxy = 0.;
        for ( int a = 0; a < NN; a++ ) {
            const R &ux = u [ 2 * a ], &uy = u [ 2 * a + 1 ];
            exx += d [ 0 ] [ a ] * ux;
            eyy += d [ 1 ] [ a ] * uy;
            gxy += s [ 1 ] [ a ] * ux + s [ 0 ] [ a ] * uy;
        }
        eps [ 0 ] = exx;
        eps [ 1 ] = eyy;
        if constexpr ( NS == 4 ) {
            eps [ 2 ] = 0.;
        }
        eps [ XY ] = gxy;
    }

    /// Strains with the shear row at the integration point (s = d).
    template< class R >
    static OOFEM_FORCE_INLINE void strain(const R d [ 2 ] [ NN ], const R *u, R *eps) { strain(d, d, u, eps); }

    /**
     * Adds B^T sig dV to the element forces f (NDOF values; the zz stress of plane strain has no B row).
     * @param d, s dN/dx for the normal and the shear rows (see strain).
     */
    template< class R >
    static OOFEM_FORCE_INLINE void addForces(const R d [ 2 ] [ NN ], const R s [ 2 ] [ NN ], const R *sig, const R &dV, R *f)
    {
        const R sxx = sig [ 0 ] * dV, syy = sig [ 1 ] * dV, sxy = sig [ XY ] * dV;
        for ( int a = 0; a < NN; a++ ) {
            f [ 2 * a ] += d [ 0 ] [ a ] * sxx + s [ 1 ] [ a ] * sxy;
            f [ 2 * a + 1 ] += d [ 1 ] [ a ] * syy + s [ 0 ] [ a ] * sxy;
        }
    }

    /// Forces with the shear row at the integration point (s = d).
    template< class R >
    static OOFEM_FORCE_INLINE void addForces(const R d [ 2 ] [ NN ], const R *sig, const R &dV, R *f) { addForces(d, d, sig, dV, f); }

    /**
     * Element stiffness K = sum_ip B^T D B dV (NDOF x NDOF, row major) by 2 x 2 node blocks, as Solid3d::stiffness.
     * B_a has two nonzeros per column: u: rows xx (dN/dx), xy (dN/dy of s); v: yy (dN/dy), xy (dN/dx of s).
     * @param dN dN/dx for the normal rows at the integration points.
     * @param dS dN/dx for the shear row with OneShearSet: dS[0] at all points (the reduced shear integration);
     * without it the shear row takes dN[ip] and dS is not used.
     * @param D Material stiffness at the integration points (NS x NS each, row major).
     * @see Solid3d::stiffness for the other parameters.
     */
    template< int NIPMAX, bool OneShearSet, class R >
    static OOFEM_FORCE_INLINE void stiffness(int nip, const R ( *dN ) [ 2 ] [ NN ], const R ( *dS ) [ 2 ] [ NN ],
                                             const R *dV, const R *D, bool symmetric, R *K)
    {
        for ( int b = 0; b < NN; b++ ) {
            // D B_b dV at all integration points
            R DB [ NIPMAX ] [ NS ] [ 2 ];
            for ( int ip = 0; ip < nip; ip++ ) {
                const R x = dN [ ip ] [ 0 ] [ b ] * dV [ ip ], y = dN [ ip ] [ 1 ] [ b ] * dV [ ip ];
                // the shear row (the same as the normal rows unless OneShearSet)
                R xs = x, ys = y;
                if constexpr ( OneShearSet ) {
                    xs = dS [ 0 ] [ 0 ] [ b ] * dV [ ip ];
                    ys = dS [ 0 ] [ 1 ] [ b ] * dV [ ip ];
                }
                for ( int r = 0; r < NS; r++ ) {
                    const R *Dr = D + NS * NS * ip + NS * r;
                    DB [ ip ] [ r ] [ 0 ] = Dr [ 0 ] * x + Dr [ XY ] * ys;
                    DB [ ip ] [ r ] [ 1 ] = Dr [ 1 ] * y + Dr [ XY ] * xs;
                }
            }
            const int aEnd = symmetric ? b + 1 : NN;
            for ( int a = 0; a < aEnd; a++ ) {
                R k [ 2 ] [ 2 ];
                for ( int r = 0; r < 2; r++ ) {
                    for ( int c = 0; c < 2; c++ ) {
                        k [ r ] [ c ] = 0.;
                    }
                }
                for ( int ip = 0; ip < nip; ip++ ) {
                    const R &xa = dN [ ip ] [ 0 ] [ a ], &ya = dN [ ip ] [ 1 ] [ a ];
                    const R &xsa = OneShearSet ? dS [ 0 ] [ 0 ] [ a ] : xa, &ysa = OneShearSet ? dS [ 0 ] [ 1 ] [ a ] : ya;
                    const R ( *g ) [ 2 ] = DB [ ip ];
                    for ( int c = 0; c < 2; c++ ) {
                        k [ 0 ] [ c ] += xa * g [ 0 ] [ c ] + ysa * g [ XY ] [ c ];
                        k [ 1 ] [ c ] += ya * g [ 1 ] [ c ] + xsa * g [ XY ] [ c ];
                    }
                }
                for ( int r = 0; r < 2; r++ ) {
                    for ( int c = 0; c < 2; c++ ) {
                        K [ ( 2 * a + r ) * NDOF + 2 * b + c ] = k [ r ] [ c ];
                        if ( symmetric && a != b ) {
                            K [ ( 2 * b + c ) * NDOF + 2 * a + r ] = k [ r ] [ c ];
                        }
                    }
                }
            }
        }
    }

    /// Stiffness with the shear rows at the integration points (dS = dN).
    template< int NIPMAX, class R >
    static OOFEM_FORCE_INLINE void stiffness(int nip, const R ( *dN ) [ 2 ] [ NN ], const R *dV, const R *D,
                                             bool symmetric, R *K)
    {
        stiffness< NIPMAX, false, R >(nip, dN, nullptr, dV, D, symmetric, K);
    }
};


/**
 * Small strain kinematics of an axisymmetric solid element with NN nodes (AxiGeometry2d; u radial, v axial of node 1,
 * node 2, ...): 6 strain components in the 3D Voigt order (rr, zz, hoop, 0, 0, rz with x = r, y = z; the B matrix of
 * AxisymElement::computeBmatrixAt), so the material is evaluated in its 3D mode. dN/dx has 3 rows: d/dr, d/dz and the
 * hoop row N / r.
 *
 * The hoop and shear rows of B take their own values s (same layout as d): s = d at the integration point, or for the
 * reduced integration of these terms (L4Axisymm, Q4Axisymm) those of the element center.
 */
template< int NN >
struct Axisym2d {
    static constexpr int NDOF = 2 * NN, NSTRAIN = 6;
    /// Indices of the hoop and the shear strain.
    static constexpr int HOOP = 2, XY = 5;

    /// Strains eps = B u (6 values, yz = xz = 0); d for the rows rr, zz, s for the hoop and shear rows.
    template< class R >
    static OOFEM_FORCE_INLINE void strain(const R d [ 3 ] [ NN ], const R s [ 3 ] [ NN ], const R *u, R *eps)
    {
        R exx = 0., eyy = 0., ett = 0., gxy = 0.;
        for ( int a = 0; a < NN; a++ ) {
            const R &ux = u [ 2 * a ], &uy = u [ 2 * a + 1 ];
            exx += d [ 0 ] [ a ] * ux;
            eyy += d [ 1 ] [ a ] * uy;
            ett += s [ 2 ] [ a ] * ux;
            gxy += s [ 1 ] [ a ] * ux + s [ 0 ] [ a ] * uy;
        }
        eps [ 0 ] = exx;
        eps [ 1 ] = eyy;
        eps [ HOOP ] = ett;
        eps [ 3 ] = 0.;
        eps [ 4 ] = 0.;
        eps [ XY ] = gxy;
    }

    /// Adds B^T sig dV to the element forces f (NDOF values); d, s as in strain.
    template< class R >
    static OOFEM_FORCE_INLINE void addForces(const R d [ 3 ] [ NN ], const R s [ 3 ] [ NN ], const R *sig, const R &dV, R *f)
    {
        const R sxx = sig [ 0 ] * dV, syy = sig [ 1 ] * dV, stt = sig [ HOOP ] * dV, sxy = sig [ XY ] * dV;
        for ( int a = 0; a < NN; a++ ) {
            f [ 2 * a ] += d [ 0 ] [ a ] * sxx + s [ 2 ] [ a ] * stt + s [ 1 ] [ a ] * sxy;
            f [ 2 * a + 1 ] += d [ 1 ] [ a ] * syy + s [ 0 ] [ a ] * sxy;
        }
    }

    /// The values of the hoop and shear rows at the integration point ip: dS[0] with OneSet, else dN[ip].
    template< bool OneSet, class R >
    static OOFEM_FORCE_INLINE const R ( *rowsAt(const R ( *dN ) [ 3 ] [ NN ], const R ( *dS ) [ 3 ] [ NN ], int ip) ) [ NN ]
    {
        if constexpr ( OneSet ) {
            ( void ) dN;
            ( void ) ip;
            return dS [ 0 ];
        } else {
            ( void ) dS;
            return dN [ ip ];
        }
    }

    /**
     * Element stiffness K = sum_ip B^T D B dV (NDOF x NDOF, row major) by 2 x 2 node blocks, as Solid2d::stiffness.
     * B_a has the nonzeros u: rows rr (dN/dr), hoop (N / r of s), rz (dN/dz of s); v: zz (dN/dz), rz (dN/dr of s).
     * @param dN dN/dx and N / r at the integration points.
     * @param dS The values of the hoop and shear rows with OneSet: dS[0] at all points (the reduced integration);
     * without it these rows take dN[ip] and dS is not used.
     * @param D Material stiffness at the integration points (6 x 6 each, row major).
     * @see Solid3d::stiffness for the other parameters.
     */
    template< int NIPMAX, bool OneSet, class R >
    static OOFEM_FORCE_INLINE void stiffness(int nip, const R ( *dN ) [ 3 ] [ NN ], const R ( *dS ) [ 3 ] [ NN ],
                                             const R *dV, const R *D, bool symmetric, R *K)
    {
        // the nonzero rows of B: rr, zz, hoop, rz
        constexpr int rows [ 4 ] = { 0, 1, HOOP, XY };
        for ( int b = 0; b < NN; b++ ) {
            // D B_b dV at all integration points (the rows rr, zz, hoop, rz of D B)
            R DB [ NIPMAX ] [ 4 ] [ 2 ];
            for ( int ip = 0; ip < nip; ip++ ) {
                const R ( *sb ) [ NN ] = rowsAt< OneSet >(dN, dS, ip), ( *db ) [ NN ] = dN [ ip ];
                const R x = db [ 0 ] [ b ] * dV [ ip ], y = db [ 1 ] [ b ] * dV [ ip ];
                const R xs = sb [ 0 ] [ b ] * dV [ ip ], ys = sb [ 1 ] [ b ] * dV [ ip ], h = sb [ 2 ] [ b ] * dV [ ip ];
                for ( int k = 0; k < 4; k++ ) {
                    const R *Dr = D + 36 * ip + 6 * rows [ k ];
                    DB [ ip ] [ k ] [ 0 ] = Dr [ 0 ] * x + Dr [ HOOP ] * h + Dr [ XY ] * ys;
                    DB [ ip ] [ k ] [ 1 ] = Dr [ 1 ] * y + Dr [ XY ] * xs;
                }
            }
            const int aEnd = symmetric ? b + 1 : NN;
            for ( int a = 0; a < aEnd; a++ ) {
                R k [ 2 ] [ 2 ];
                for ( int r = 0; r < 2; r++ ) {
                    for ( int c = 0; c < 2; c++ ) {
                        k [ r ] [ c ] = 0.;
                    }
                }
                for ( int ip = 0; ip < nip; ip++ ) {
                    const R ( *sa ) [ NN ] = rowsAt< OneSet >(dN, dS, ip);
                    const R ( *da ) [ NN ] = dN [ ip ];
                    const R &xa = da [ 0 ] [ a ], &ya = da [ 1 ] [ a ];
                    const R &xsa = sa [ 0 ] [ a ], &ysa = sa [ 1 ] [ a ], &ha = sa [ 2 ] [ a ];
                    const R ( *g ) [ 2 ] = DB [ ip ];
                    for ( int c = 0; c < 2; c++ ) {
                        k [ 0 ] [ c ] += xa * g [ 0 ] [ c ] + ha * g [ 2 ] [ c ] + ysa * g [ 3 ] [ c ];
                        k [ 1 ] [ c ] += ya * g [ 1 ] [ c ] + xsa * g [ 3 ] [ c ];
                    }
                }
                for ( int r = 0; r < 2; r++ ) {
                    for ( int c = 0; c < 2; c++ ) {
                        K [ ( 2 * a + r ) * NDOF + 2 * b + c ] = k [ r ] [ c ];
                        if ( symmetric && a != b ) {
                            K [ ( 2 * b + c ) * NDOF + 2 * a + r ] = k [ r ] [ c ];
                        }
                    }
                }
            }
        }
    }

    /// Stiffness with the hoop and shear rows at the integration points (dS = dN).
    template< int NIPMAX, class R >
    static OOFEM_FORCE_INLINE void stiffness(int nip, const R ( *dN ) [ 3 ] [ NN ], const R *dV, const R *D,
                                             bool symmetric, R *K)
    {
        stiffness< NIPMAX, false, R >(nip, dN, nullptr, dV, D, symmetric, K);
    }
};


/**
 * Large deformation kinematics (total Lagrangian) of a 2D solid element with NN nodes (2 displacement dofs per node),
 * as the BH matrices of the 2D element families: plane stress NS = 3 (F with 4 components 11, 22, 12, 21;
 * PlaneStressElement::computeBHmatrixAt), plane strain NS = 4 (5 components 11, 22, 33, 12, 21, the row 33 zero, so
 * F33 = 1; PlaneStrainElement::computeBHmatrixAt), axisymmetric NS = 6 (9 components in the 3D order 11, 22, 33, 23,
 * 13, 12, 32, 31, 21 with x = r, y = z: the hoop row 33 = u / r, the rows 23, 13, 32, 31 zero;
 * AxisymElement::computeBHmatrixAt). dN/dx d has the rows d/dx, d/dy (and N / r in axisymmetry), as for the small
 * strains (Solid2d, Axisym2d); the rows du/dy, dv/dx (and the hoop row) take s, which is d at the integration point or
 * the values at the element center of a reduced integration (PlaneStress2d builds its BH so, like its B).
 */
template< int NN, int NS >
struct Solid2dFinite {
    static_assert(NS == 3 || NS == 4 || NS == 6, "plane stress (3), plane strain (4) or axisymmetric (6)");
    static constexpr int NDOF = 2 * NN, ND = NS == 6 ? 3 : 2;
    /// Number of components of F (and of the first Piola-Kirchhoff stress P).
    static constexpr int NF = NS == 3 ? 4 : ( NS == 4 ? 5 : 9 );
    /// Rows of F of du/dx, dv/dy, du/dy, dv/dx, and the hoop row u / r (-1: none).
    static constexpr int UX = 0, VY = 1, UY = NS == 3 ? 2 : ( NS == 4 ? 3 : 5 ), VX = NS == 3 ? 3 : ( NS == 4 ? 4 : 8 );
    static constexpr int HOOP = NS == 6 ? 2 : -1;
    /// Number of diagonal components of F (rows 0 .. NDIAG-1, to which the identity is added).
    static constexpr int NDIAG = NS == 3 ? 2 : 3;

    /// Deformation gradient F = I + BH u (NF values) from d, s (see the class) and the element unknowns u.
    template< class R >
    static OOFEM_FORCE_INLINE void defGrad(const R d [ ND ] [ NN ], const R s [ ND ] [ NN ], const R *u, R *F)
    {
        R ux = 0., vy = 0., uy = 0., vx = 0., hoop = 0.;
        for ( int a = 0; a < NN; a++ ) {
            const R &ua = u [ 2 * a ], &va = u [ 2 * a + 1 ];
            ux += d [ 0 ] [ a ] * ua;
            vy += d [ 1 ] [ a ] * va;
            uy += s [ 1 ] [ a ] * ua;
            vx += s [ 0 ] [ a ] * va;
            if constexpr ( HOOP >= 0 ) {
                hoop += s [ ND - 1 ] [ a ] * ua;
            }
        }
        for ( int k = 0; k < NF; k++ ) {
            F [ k ] = 0.;
        }
        F [ UX ] = ux;
        F [ VY ] = vy;
        F [ UY ] = uy;
        F [ VX ] = vx;
        if constexpr ( HOOP >= 0 ) {
            F [ HOOP ] = hoop;
        }
        for ( int k = 0; k < NDIAG; k++ ) {
            F [ k ] = F [ k ] + R(1.);
        }
    }

    /// Adds BH^T P dV to the element forces f (NDOF values), P the first Piola-Kirchhoff stress (NF values).
    template< class R >
    static OOFEM_FORCE_INLINE void addForcesF(const R d [ ND ] [ NN ], const R s [ ND ] [ NN ], const R *P, const R &dV,
                                              R *f)
    {
        const R pux = P [ UX ] * dV, pvy = P [ VY ] * dV, puy = P [ UY ] * dV, pvx = P [ VX ] * dV;
        R phoop = 0.;
        if constexpr ( HOOP >= 0 ) {
            phoop = P [ HOOP ] * dV;
        }
        for ( int a = 0; a < NN; a++ ) {
            R fu = d [ 0 ] [ a ] * pux + s [ 1 ] [ a ] * puy;
            if constexpr ( HOOP >= 0 ) {
                fu = fu + s [ ND - 1 ] [ a ] * phoop;
            }
            f [ 2 * a ] += fu;
            f [ 2 * a + 1 ] += d [ 1 ] [ a ] * pvy + s [ 0 ] [ a ] * pvx;
        }
    }

    /// The values s at the integration point ip: dS[0] with OneSet, else dN[ip] (dS not used).
    template< bool OneSet, class R >
    static OOFEM_FORCE_INLINE const R ( *valuesAt(const R ( *dN ) [ ND ] [ NN ], const R ( *dS ) [ ND ] [ NN ], int ip) ) [ NN ]
    {
        if constexpr ( OneSet ) {
            ( void ) dN;
            ( void ) ip;
            return dS [ 0 ];
        } else {
            ( void ) dS;
            return dN [ ip ];
        }
    }

    /**
     * Element stiffness K = sum_ip BH^T A BH dV (NDOF x NDOF, row major), A = dP/dF, by 2 x 2 node blocks as
     * Solid2d::stiffness. BH_a has the nonzeros u: rows UX (dN/dx), UY (dN/dy of s), HOOP (N / r of s); v: rows VY
     * (dN/dy), VX (dN/dx of s).
     * @param dN dN/dx (and N / r) at the integration points.
     * @param dS The values s with OneSet: dS[0] at all points (the reduced integration); without it s = dN[ip] and dS
     * is not used.
     * @param A dP/dF at the integration points (NF x NF each, row major).
     * @see Solid3d::stiffnessF for the other parameters.
     */
    template< int NIPMAX, bool OneSet, class R >
    static OOFEM_FORCE_INLINE void stiffnessF(int nip, const R ( *dN ) [ ND ] [ NN ], const R ( *dS ) [ ND ] [ NN ],
                                              const R *dV, const R *A, bool symmetric, R *K)
    {
        for ( int b = 0; b < NN; b++ ) {
            // A BH_b dV at all integration points
            R AB [ NIPMAX ] [ NF ] [ 2 ];
            for ( int ip = 0; ip < nip; ip++ ) {
                const R ( *sv ) [ NN ] = valuesAt< OneSet >(dN, dS, ip);
                const R ( *dp ) [ NN ] = dN [ ip ];
                const R x = dp [ 0 ] [ b ] * dV [ ip ], y = dp [ 1 ] [ b ] * dV [ ip ];
                const R xs = sv [ 0 ] [ b ] * dV [ ip ], ys = sv [ 1 ] [ b ] * dV [ ip ];
                R hs = 0.;
                if constexpr ( HOOP >= 0 ) {
                    hs = sv [ ND - 1 ] [ b ] * dV [ ip ];
                }
                for ( int r = 0; r < NF; r++ ) {
                    const R *Ar = A + NF * NF * ip + NF * r;
                    R u = Ar [ UX ] * x + Ar [ UY ] * ys;
                    if constexpr ( HOOP >= 0 ) {
                        u = u + Ar [ HOOP ] * hs;
                    }
                    AB [ ip ] [ r ] [ 0 ] = u;
                    AB [ ip ] [ r ] [ 1 ] = Ar [ VY ] * y + Ar [ VX ] * xs;
                }
            }
            const int aEnd = symmetric ? b + 1 : NN;
            for ( int a = 0; a < aEnd; a++ ) {
                R k [ 2 ] [ 2 ];
                for ( int r = 0; r < 2; r++ ) {
                    for ( int c = 0; c < 2; c++ ) {
                        k [ r ] [ c ] = 0.;
                    }
                }
                for ( int ip = 0; ip < nip; ip++ ) {
                    const R ( *sv ) [ NN ] = valuesAt< OneSet >(dN, dS, ip);
                    const R ( *dp ) [ NN ] = dN [ ip ];
                    const R &xa = dp [ 0 ] [ a ], &ya = dp [ 1 ] [ a ];
                    const R &xsa = sv [ 0 ] [ a ], &ysa = sv [ 1 ] [ a ];
                    const R ( *g ) [ 2 ] = AB [ ip ];
                    for ( int c = 0; c < 2; c++ ) {
                        R ku = xa * g [ UX ] [ c ] + ysa * g [ UY ] [ c ];
                        if constexpr ( HOOP >= 0 ) {
                            ku = ku + sv [ ND - 1 ] [ a ] * g [ HOOP ] [ c ];
                        }
                        k [ 0 ] [ c ] += ku;
                        k [ 1 ] [ c ] += ya * g [ VY ] [ c ] + xsa * g [ VX ] [ c ];
                    }
                }
                for ( int r = 0; r < 2; r++ ) {
                    for ( int c = 0; c < 2; c++ ) {
                        K [ ( 2 * a + r ) * NDOF + 2 * b + c ] = k [ r ] [ c ];
                        if ( symmetric && a != b ) {
                            K [ ( 2 * b + c ) * NDOF + 2 * a + r ] = k [ r ] [ c ];
                        }
                    }
                }
            }
        }
    }
};
} // end namespace oofem
#endif // elementtraits_h
