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


#ifndef transportbatch_h
#define transportbatch_h

#include "batch/batchkernels.h"
#include "batch/lanes.h"
#include "batch/elementgeometry.h"
#include "tm/Elements/transportloop.h"

namespace oofem {
/**
 * The evaluation of a group of BatchLanes transport elements with one unknown per node (an element kernel, see
 * TransportKernel), with the geometry G (IsoGeometry3d, Tet4Geometry, IsoGeometry2d, Tri3Geometry), NIP integration
 * points and the volume factor V (TransportVolume), built from G and ScalarField<ND, NN> with the number type
 * Lanes<BatchLanes>: every lane computes what the fixed size loop of the element (TransportLoopFor) computes with
 * double, in the same order, so the results are the same.
 *
 * Gradient measure ScalarField3d/2d: at an integration point the gradient and the field (ND + 1 values), the flux and
 * the internal source (ND + 1 values), the material stiffness (ND + 1)^2 values of which the gradient block is used.
 *
 * The functions are inlined into the drivers of the element kernel, which are marked OOFEM_BATCH_CLONES. They are plain
 * loops over flat arrays without calls, as a device kernel needs them.
 */
template< class G, int NIP, TransportVolume V >
struct TransportBatch {
    static constexpr int NN = G :: NN;
    /// Spatial dimension (rows of dN/dxi).
    static constexpr int ND = sizeof( typename G :: DNdxi ) / sizeof( double ) / NN;
    /// Values of the gradient measure at a point (gradient and field), of the flux and source.
    static constexpr int NG = ND + 1;
    static constexpr int NGEO = G :: NGEO;
    typedef ScalarField< ND, NN >K;
    typedef Lanes< BatchLanes >R;
    /// dN/dxi at the integration points.
    typedef double DNdxi[ NIP ] [ ND ] [ NN ];
    /// N at the integration points.
    typedef double Shape[ NIP ] [ NN ];

    /**
     * Geometry data (NIP x NGEO per lane) from the node coordinates x (ND NN per lane) and, for
     * TransportVolume::Thickness, the thickness at the integration points t (NIP per lane): |det J| w, then times the
     * thickness or the radius, as TransportLoopFor::point.
     */
    static OOFEM_FORCE_INLINE void geometry(const DNdxi &dNdxi, const Shape &N, const double *weights, const double *t,
                                            const double *x, double *geo)
    {
        const R *xl = asLanes< BatchLanes >(x);
        R *g = asLanes< BatchLanes >(geo);
        for ( int ip = 0; ip < NIP; ip++ ) {
            R *gi = g + ip * NGEO;
            if constexpr ( V == TransportVolume :: Plain ) {
                G :: geometry(dNdxi [ ip ], weights [ ip ], xl, gi);
            } else {
                G :: geometry(dNdxi [ ip ], weights [ ip ], R(1.), xl, gi);
                R f;
                if constexpr ( V == TransportVolume :: Thickness ) {
                    f = asLanes< BatchLanes >(t) [ ip ];
                } else {
                    f = 0.;
                    for ( int a = 0; a < NN; a++ ) {
                        f += N [ ip ] [ a ] * xl [ ND * a ];
                    }
                }
                R &dV = typename G :: template Data< R > { gi }.dV();
                dV = dV * f;
            }
        }
    }

    /// Gradients and fields at the integration points (NIP x NG per lane) from the element unknowns.
    static OOFEM_FORCE_INLINE void gradients(const DNdxi &dNdxi, const Shape &N, const double *geo, const double *ue,
                                             double *grad)
    {
        const R *g = asLanes< BatchLanes >(geo), *u = asLanes< BatchLanes >(ue);
        R *gr = asLanes< BatchLanes >(grad);
        for ( int ip = 0; ip < NIP; ip++ ) {
            R d [ ND ] [ NN ];
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, d);
            K :: gradient(d, u, gr + NG * ip);
            gr [ NG * ip + ND ] = K :: field(N [ ip ], u);
        }
    }

    /// Field values N.u at the integration points (NIP per lane) from the element unknowns.
    static OOFEM_FORCE_INLINE void fields(const Shape &N, const double *ue, double *values)
    {
        const R *u = asLanes< BatchLanes >(ue);
        R *v = asLanes< BatchLanes >(values);
        for ( int ip = 0; ip < NIP; ip++ ) {
            v [ ip ] = K :: field(N [ ip ], u);
        }
    }

    /// Element forces -(B^T q + N s) dV from the fluxes and sources at the integration points (NIP x NG per lane).
    static OOFEM_FORCE_INLINE void forces(const DNdxi &dNdxi, const Shape &N, const double *geo, const double *stress,
                                          double *fe)
    {
        const R *g = asLanes< BatchLanes >(geo), *q = asLanes< BatchLanes >(stress);
        R *f = asLanes< BatchLanes >(fe);
        for ( int a = 0; a < NN; a++ ) {
            f [ a ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            R d [ ND ] [ NN ];
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, d);
            const R c = -G :: dV(g + ip * NGEO);
            K :: addForces(d, q + NG * ip, c, f);
            // a zero source adds zeros: the sums are those of the fixed size loop without a source
            K :: addSource(N [ ip ], q [ NG * ip + ND ], c, f);
        }
    }

    /// Conductivity matrix (NN x NN per lane, row major) from the gradient blocks of the material stiffness.
    static OOFEM_FORCE_INLINE void stiffness(const DNdxi &dNdxi, const double *geo, const double *D, double *Ke)
    {
        const R *g = asLanes< BatchLanes >(geo), *Dl = asLanes< BatchLanes >(D);
        R Kc [ NN * NN ];
        for ( int k = 0; k < NN * NN; k++ ) {
            Kc [ k ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            R d [ ND ] [ NN ];
            G :: dNdx(dNdxi [ ip ], g + ip * NGEO, d);
            K :: template addConductivityUpper< NG >(d, Dl + NG * NG * ip, G :: dV(g + ip * NGEO), Kc);
        }
        symmetric(Kc, asLanes< BatchLanes >(Ke) );
    }

    /// Capacity terms N (c N.v) dV from the capacities at the integration points (NIP per lane) and the velocities.
    static OOFEM_FORCE_INLINE void massTerms(const Shape &N, const double *geo, const double *rho, const double *ve,
                                             double *fe)
    {
        const R *g = asLanes< BatchLanes >(geo), *c = asLanes< BatchLanes >(rho), *v = asLanes< BatchLanes >(ve);
        R *f = asLanes< BatchLanes >(fe);
        for ( int a = 0; a < NN; a++ ) {
            f [ a ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            K :: addCapacityTerms(N [ ip ], v, c [ ip ], G :: dV(g + ip * NGEO), f);
        }
    }

    /// Capacity matrix (NN x NN per lane, row major) from the capacities at the integration points.
    static OOFEM_FORCE_INLINE void massMatrix(const Shape &N, const double *geo, const double *rho, double *Me)
    {
        const R *g = asLanes< BatchLanes >(geo), *c = asLanes< BatchLanes >(rho);
        R Kc [ NN * NN ];
        for ( int k = 0; k < NN * NN; k++ ) {
            Kc [ k ] = 0.;
        }
        for ( int ip = 0; ip < NIP; ip++ ) {
            K :: addCapacityUpper(N [ ip ], G :: dV(g + ip * NGEO) * c [ ip ], Kc);
        }
        symmetric(Kc, asLanes< BatchLanes >(Me) );
    }

    /// The upper triangle of Kc mirrored into M (as TransportLoopFor::symmetricMatrix).
    static OOFEM_FORCE_INLINE void symmetric(const R *Kc, R *M)
    {
        for ( int a = 0; a < NN; a++ ) {
            for ( int b = a; b < NN; b++ ) {
                M [ NN * a + b ] = Kc [ NN * a + b ];
                M [ NN * b + a ] = Kc [ NN * a + b ];
            }
        }
    }
};
} // end namespace oofem
#endif // transportbatch_h
