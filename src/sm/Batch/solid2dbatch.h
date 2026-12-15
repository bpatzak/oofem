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


#ifndef solid2dbatch_h
#define solid2dbatch_h

#include "batch/batchkernels.h"
#include "batch/lanes.h"
#include "sm/Elements/elementtraits.h"

#include <type_traits>

namespace oofem {
/**
 * The evaluation of a group of BatchLanes 2D solid elements with the geometry G (IsoGeometry2d, Tri3Geometry;
 * AxiGeometry2d in axisymmetry), NS strain components (3: plane stress, 4: plane strain, 6: axisymmetry) and NIP
 * integration points (an element kernel, see ElementKernel), built from the geometry and the kinematics of
 * Solid2dLoop (Solid2d<G::NN, NS>, Axisym2d<G::NN>) with the number type Lanes<BatchLanes>: the 2D counterpart of
 * Solid3dBatch. Every lane computes what Solid2dLoop computes with double for one element.
 *
 * Geometry data of an element: NIP x NGEO values (G::Data, with the thickness or the radius in dV), and with
 * ReducedShear (the reduced integration of the shear term of PlaneStress2d, of the hoop and shear terms of L4Axisymm
 * and Q4Axisymm) NGEO more, the geometry at the element center, of which these rows take their values (as
 * Solid2dLoopFor::shearDerivatives).
 *
 * The functions are inlined into the drivers of an element kernel, which are marked OOFEM_BATCH_CLONES (see
 * Solid2dKernel).
 */
template< class G, int NS, int NIP, bool ReducedShear >
struct Solid2dBatch {
    static constexpr int NN = G :: NN, ND = G :: ND;
    /// The kinematics of Solid2dLoop.
    typedef std :: conditional_t< NS == 6, Axisym2d< NN >, Solid2d< NN, NS > >K;
    typedef Lanes< BatchLanes >R;
    static constexpr int NDOF = K :: NDOF, NGEO = G :: NGEO;
    /// Number of geometry values of an element (per lane).
    static constexpr int GEO_SIZE = ( NIP + ( ReducedShear ? 1 : 0 ) ) * NGEO;
    /// Shape data (G::DNdxi) at the integration points, and with ReducedShear at the center (the last one).
    typedef double DNdxi[ NIP + 1 ] [ ND ] [ NN ];

    /**
     * Geometry data (GEO_SIZE per lane) from the node coordinates x (2 NN per lane) and the thickness t at the
     * integration points (NIP per lane).
     */
    static OOFEM_FORCE_INLINE void geometry(const DNdxi &dNdxi, const double *weights, const double *t, const double *x,
                                            double *geo)
    {
        const R *xl = asLanes< BatchLanes >(x), *tl = asLanes< BatchLanes >(t);
        R *g = asLanes< BatchLanes >(geo);
        for ( int ip = 0; ip < NIP; ip++ ) {
            G :: geometry(dNdxi [ ip ], weights [ ip ], tl [ ip ], xl, g + ip * NGEO);
        }
        if constexpr ( ReducedShear ) {
            // weight and thickness: only dN/dx is used (as Solid2dLoopFor::shearDerivatives)
            G :: geometry(dNdxi [ NIP ], 1., R(1.), xl, g + NIP * NGEO);
        }
    }

    /// dN/dx (and N / r) of the shear (and hoop) rows into s with ReducedShear (at the center); nothing otherwise.
    static OOFEM_FORCE_INLINE void shearRows(const DNdxi &dNdxi, const R *g, R s [ ND ] [ NN ])
    {
        if constexpr ( ReducedShear ) {
            G :: dNdx(dNdxi [ NIP ], g + NIP * NGEO, s);
        } else {
            ( void ) dNdxi;
            ( void ) g;
            ( void ) s;
        }
    }

    /// Strains at the integration points (NIP x NS per lane) from the element unknowns.
    static OOFEM_FORCE_INLINE void gradients(const DNdxi &dNdxi, const double *geo, const double *ue, double *grad)
    {
        const R *g = asLanes< BatchLanes >(geo), *u = asLanes< BatchLanes >(ue);
        R *eps = asLanes< BatchLanes >(grad);
        R s [ ND ] [ NN ];
        shearRows(dNdxi, g, s);
        for ( int ip = 0; ip < NIP; ip++ ) {
            R d [ ND ] [ NN ];
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, d);
            K :: strain(d, ReducedShear ? s : d, u, eps + NS * ip);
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
        R s [ ND ] [ NN ];
        shearRows(dNdxi, g, s);
        for ( int ip = 0; ip < NIP; ip++ ) {
            R d [ ND ] [ NN ];
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, d);
            K :: addForces(d, ReducedShear ? s : d, sig + NS * ip, G :: dV(g + ip * NGEO), f);
        }
    }

    /// Element stiffness (NDOF x NDOF per lane, row major) from the material stiffness at the integration points.
    static OOFEM_FORCE_INLINE void stiffness(const DNdxi &dNdxi, const double *geo, const double *D, bool symmetric,
                                             double *Ke)
    {
        const R *g = asLanes< BatchLanes >(geo);
        R dN [ NIP ] [ ND ] [ NN ], dV [ NIP ];
        for ( int ip = 0; ip < NIP; ip++ ) {
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, dN [ ip ]);
            dV [ ip ] = G :: dV(g + ip * NGEO);
        }
        if constexpr ( ReducedShear ) {
            R s [ 1 ] [ ND ] [ NN ];
            shearRows(dNdxi, g, s [ 0 ]);
            K :: template stiffness< NIP, true >(NIP, dN, s, dV, asLanes< BatchLanes >(D), symmetric,
                                                 asLanes< BatchLanes >(Ke) );
        } else {
            K :: template stiffness< NIP >(NIP, dN, dV, asLanes< BatchLanes >(D), symmetric, asLanes< BatchLanes >(Ke) );
        }
    }
};
} // end namespace oofem
#endif // solid2dbatch_h
