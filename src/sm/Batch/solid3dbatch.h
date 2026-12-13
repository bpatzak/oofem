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


#ifndef solid3dbatch_h
#define solid3dbatch_h

#include "batch/batchkernels.h"
#include "batch/lanes.h"
#include "sm/Elements/elementtraits.h"

namespace oofem {
/**
 * The evaluation of a group of BatchLanes 3D solid elements with the geometry G (IsoGeometry3d, Tet4Geometry) and NIP
 * integration points (an element kernel, see ElementKernel), built from the geometry and the kinematics
 * Solid3d<G::NN> with the number type Lanes<BatchLanes>: the interleaved arrays of the batch are viewed as arrays of
 * Lanes. Every lane computes what G and Solid3d with double compute for one element.
 *
 * The functions are inlined into the drivers of an element kernel, which are marked OOFEM_BATCH_CLONES (see
 * Solid3dKernel).
 */
template< class G, int NIP >
struct Solid3dBatch {
    static constexpr int NN = G :: NN;
    typedef Solid3d< NN >K;
    typedef Lanes< BatchLanes >R;
    static constexpr int NDOF = K :: NDOF, NGEO = G :: NGEO;
    /// dN/dxi at the integration points.
    typedef double DNdxi[ NIP ] [ 3 ] [ NN ];

    /// Geometry data (NIP x NGEO per lane) from the node coordinates x (3 NN per lane).
    static OOFEM_FORCE_INLINE void geometry(const DNdxi &dNdxi, const double *weights, const double *x, double *geo)
    {
        const R *xl = asLanes< BatchLanes >(x);
        R *g = asLanes< BatchLanes >(geo);
        for ( int ip = 0; ip < NIP; ip++ ) {
            G :: geometry(dNdxi [ ip ], weights [ ip ], xl, g + ip * NGEO);
        }
    }

    /// Strains at the integration points (NIP x 6 per lane) from the element unknowns.
    static OOFEM_FORCE_INLINE void gradients(const DNdxi &dNdxi, const double *geo, const double *ue, double *grad)
    {
        const R *g = asLanes< BatchLanes >(geo), *u = asLanes< BatchLanes >(ue);
        R *eps = asLanes< BatchLanes >(grad);
        for ( int ip = 0; ip < NIP; ip++ ) {
            R d [ 3 ] [ NN ];
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, d);
            K :: strain(d, u, eps + 6 * ip);
        }
    }

    /// Element forces f = sum B^T sigma dV from the stresses at the integration points.
    static OOFEM_FORCE_INLINE void forces(const DNdxi &dNdxi, const double *geo, const double *stress, double *fe)
    {
        const R *g = asLanes< BatchLanes >(geo), *sig = asLanes< BatchLanes >(stress);
        R *f = asLanes< BatchLanes >(fe);
        for ( int i = 0; i < NDOF; i++ ) {
            f [ i ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            R d [ 3 ] [ NN ];
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, d);
            K :: addForces(d, sig + 6 * ip, G :: dV(g + ip * NGEO), f);
        }
    }

    /// Element stiffness (NDOF x NDOF per lane, row major) from the material stiffness at the integration points.
    static OOFEM_FORCE_INLINE void stiffness(const DNdxi &dNdxi, const double *geo, const double *D, bool symmetric,
                                             double *Ke)
    {
        const R *g = asLanes< BatchLanes >(geo);
        R dN [ NIP ] [ 3 ] [ NN ], dV [ NIP ];
        for ( int ip = 0; ip < NIP; ip++ ) {
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, dN [ ip ]);
            dV [ ip ] = G :: dV(g + ip * NGEO);
        }
        K :: template stiffness< NIP >(NIP, dN, dV, asLanes< BatchLanes >(D), symmetric, asLanes< BatchLanes >(Ke) );
    }
};
} // end namespace oofem
#endif // solid3dbatch_h
