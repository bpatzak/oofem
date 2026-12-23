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


#ifndef transportloop_h
#define transportloop_h

#include "batch/elementgeometry.h"
#include "tm/Elements/transportelement.h"
#include "tm/Materials/transportmaterial.h"
#include "crosssection.h"
#include "feinterpol.h"
#include "floatarray.h"
#include "floatarrayf.h"
#include "floatmatrix.h"
#include "floatmatrixf.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "node.h"
#include "error.h"

#include <cmath>
#include <type_traits>

namespace oofem {
/**
 * Point-wise terms of a scalar field (one unknown per node: temperature or a concentration) of an element with NN nodes
 * in ND dimensions, given the shape functions N and their derivatives dN/dx (rows d/dx, d/dy, d/dz) at an integration
 * point, written as templates on the number type R like the kinematics of src/sm/Elements/elementtraits.h. The sums
 * are those of the products of the general TransportElement loops, in the same order (FloatArray and FloatMatrix
 * without LAPACK and Eigen), so with R = double the results are the same.
 */
template< int ND, int NN >
struct ScalarField {
    /// The field N.u at a point.
    template< class R >
    static OOFEM_FORCE_INLINE R field(const double *n, const R *u)
    {
        R s = 0.;
        for ( int a = 0; a < NN; a++ ) {
            s += n [ a ] * u [ a ];
        }
        return s;
    }

    /// The gradient g = dN/dx u (ND values).
    template< class R >
    static OOFEM_FORCE_INLINE void gradient(const R d [ ND ] [ NN ], const R *u, R *g)
    {
        for ( int i = 0; i < ND; i++ ) {
            R s = 0.;
            for ( int a = 0; a < NN; a++ ) {
                s += d [ i ] [ a ] * u [ a ];
            }
            g [ i ] = s;
        }
    }

    /// Adds B^T q c to f (the internal forces: c = -dV).
    template< class R >
    static OOFEM_FORCE_INLINE void addForces(const R d [ ND ] [ NN ], const R *q, const R &c, R *f)
    {
        for ( int a = 0; a < NN; a++ ) {
            R s = 0.;
            for ( int i = 0; i < ND; i++ ) {
                s += d [ i ] [ a ] * q [ i ];
            }
            f [ a ] += s * c;
        }
    }

    /// Adds N s c to f (an internal source s: c = -dV).
    template< class R >
    static OOFEM_FORCE_INLINE void addSource(const double *n, const R &s, const R &c, R *f)
    {
        for ( int a = 0; a < NN; a++ ) {
            f [ a ] += ( n [ a ] * s ) * c;
        }
    }

    /// Adds the capacity terms N (cap N.v) dV to f.
    template< class R >
    static OOFEM_FORCE_INLINE void addCapacityTerms(const double *n, const R *v, const R &cap, const R &dV, R *f)
    {
        const R s = field(n, v) * cap * dV;
        for ( int a = 0; a < NN; a++ ) {
            f [ a ] += n [ a ] * s;
        }
    }

    /**
     * Adds the upper triangle of B^T D B dV to K (NN x NN, row major), D the conductivity (ND x ND, row major, rows LD
     * apart: the gradient block of a larger matrix): DB as FloatMatrix::beProductOf, the sum as
     * FloatMatrix::plusProductSymmUpper.
     */
    template< int LD = ND, class R >
    static OOFEM_FORCE_INLINE void addConductivityUpper(const R d [ ND ] [ NN ], const R *D, const R &dV, R *K)
    {
        R db [ ND ] [ NN ];
        for ( int i = 0; i < ND; i++ ) {
            for ( int b = 0; b < NN; b++ ) {
                R s = 0.;
                for ( int k = 0; k < ND; k++ ) {
                    s += D [ LD * i + k ] * d [ k ] [ b ];
                }
                db [ i ] [ b ] = s;
            }
        }
        for ( int a = 0; a < NN; a++ ) {
            for ( int b = a; b < NN; b++ ) {
                R s = 0.;
                for ( int i = 0; i < ND; i++ ) {
                    s += d [ i ] [ a ] * db [ i ] [ b ];
                }
                K [ NN * a + b ] += s * dV;
            }
        }
    }

    /// Adds the upper triangle of N N^T c to K (the capacity: c = cap dV), as FloatMatrix::plusDyadSymmUpper.
    template< class R >
    static OOFEM_FORCE_INLINE void addCapacityUpper(const double *n, const R &c, R *K)
    {
        for ( int a = 0; a < NN; a++ ) {
            for ( int b = a; b < NN; b++ ) {
                K [ NN * a + b ] += n [ a ] * n [ b ] * c;
            }
        }
    }
};


/// Factor of the volume of an integration point of TransportLoopFor (after |det J| w).
enum class TransportVolume {
    Plain,     ///< None (3D elements).
    Thickness, ///< The thickness of the cross section at the point (2D plane elements).
    Radius,    ///< The radius r = sum N_a x_a at the point, x the first coordinate (2D axisymmetric elements, no 2 pi).
};


/**
 * The fixed size loops of a transport element with one unknown per node (HeatTransferEM, Mass1TransferEM), returned by
 * TransportElement::giveScalarLoop: internal forces, capacity terms, conductivity and capacity matrices. A loop answers
 * false when it cannot evaluate the element (the element then takes its general loops).
 */
class OOFEM_EXPORT TransportScalarLoop
{
public:
    virtual ~TransportScalarLoop() { }
    /// Internal forces (conduction and internal source), as TransportElement::computeGeneralInternalForcesVector.
    virtual bool internalForces(TransportElement &e, FloatArray &answer, TimeStep *tStep) const = 0;
    /// Capacity terms C v from the element velocities v, as TransportElement::computeScalarInertiaForcesVector.
    virtual bool capacityTerms(TransportElement &e, FloatArray &answer, const FloatArray &v, TimeStep *tStep) const = 0;
    /// Conductivity matrix (Conductivity_hh), as TransportElement::computeConductivitySubMatrix.
    virtual bool conductivityMatrix(TransportElement &e, FloatMatrix &answer, TimeStep *tStep) const = 0;
    /// Capacity matrix (Capacity), as TransportElement::computeCapacitySubMatrix.
    virtual bool capacityMatrix(TransportElement &e, FloatMatrix &answer, TimeStep *tStep) const = 0;
};


/**
 * The loops of TransportScalarLoop for an element with the geometry G (IsoGeometry3d, Tet4Geometry, IsoGeometry2d,
 * Tri3Geometry of src/core/batch/elementgeometry.h) and the interpolation Interp (its static evalN and evaldNdxi), with
 * fixed size arrays: the node coordinates are read once per element, dN/dx and the volume of a point come from G, the
 * sums from ScalarField. The results are the same as those of the general loops (Debug builds check dN/dx, N and dV
 * at every point, and the element vectors and matrices).
 *
 * The volume of a point is |det J| w times the factor V (TransportVolume) in this order, as the elements compute it
 * (e.g. Quad1_ht::computeVolumeAroundFromJacobian).
 */
template< class G, class Interp, TransportVolume V = TransportVolume :: Plain >
class TransportLoopFor : public TransportScalarLoop
{
public:
    static constexpr int NN = G :: NN;
    typedef typename G :: DNdxi DNdxi;
    /// Spatial dimension (rows of dN/dxi).
    static constexpr int ND = sizeof( DNdxi ) / sizeof( double ) / NN;
    static constexpr int NGEO = G :: NGEO;
    typedef ScalarField< ND, NN >K;
    static_assert(ND == 2 || ND == 3, "2D or 3D geometry");
    static_assert( ( V == TransportVolume :: Plain ) == ( ND == 3 ), "a thickness or radius in 2D only");

private:
    /**
     * Node coordinates (ND per node): the first ND coordinates of each node, as the interpolations of the elements
     * using these loops take them (the 2D ones are built with xind 1, yind 2; another plane would need its own
     * indices here).
     */
    static void coordinates(Element &e, double *x)
    {
        for ( int a = 0; a < NN; a++ ) {
            const auto &c = e.giveNode(a + 1)->giveCoordinates();
            for ( int j = 0; j < ND; j++ ) {
                x [ ND * a + j ] = c [ j ];
            }
        }
        if constexpr ( std :: is_same< G, Tet4Geometry > :: value ) {
            if ( Tet4Geometry :: detJ(x) <= 0. ) {
                OOFEM_ERROR("negative volume (element %d)", e.giveNumber() );
            }
        }
    }

    /// The element vector of a mode (VM_TotalIntrinsic, VM_Velocity) into u; false if it has not NN values.
    static bool unknowns(TransportElement &e, ValueModeType mode, TimeStep *tStep, double *u)
    {
        static thread_local FloatArray v; // only until the copy (no material call in between)
        e.computeVectorOf(mode, tStep, v);
        if ( v.giveSize() != NN ) {
            return false;
        }
        for ( int a = 0; a < NN; a++ ) {
            u [ a ] = v [ a ];
        }
        return true;
    }

    /**
     * Shape functions n, dN/dx d and volume dV at gp from the node coordinates x. Debug builds compare them with the
     * general ones (exact equality: the same steps are evaluated) and stop with an error if they differ. The equality
     * holds as long as the compiler contracts both alike; the Debug builds of the project (-O0) form no FMA, an
     * optimized build with FMA contraction (e.g. -O2 -march=x86-64-v3) may differ in the last bits.
     */
    static void point(TransportElement &e, GaussPoint *gp, const double *x, double *n, double d [ ND ] [ NN ], double &dV)
    {
        const FloatArray &lc = gp->giveNaturalCoordinates();
        FloatArrayF< ND >xi;
        for ( int i = 0; i < ND; i++ ) {
            xi [ i ] = lc [ i ];
        }
        const auto nf = Interp :: evalN(xi);
        for ( int a = 0; a < NN; a++ ) {
            n [ a ] = nf [ a ];
        }
        DNdxi dn;
        if constexpr ( !std :: is_same< G, Tet4Geometry > :: value && !std :: is_same< G, Tri3Geometry > :: value ) {
            const auto df = Interp :: evaldNdxi(xi);
            for ( int i = 0; i < ND; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    dn [ i ] [ a ] = df(i, a);
                }
            }
        }
        double g [ NGEO ];
        if constexpr ( V == TransportVolume :: Thickness ) {
            // |det J| 1 w, then t: the order of the elements (|det J| w t)
            G :: geometry(dn, gp->giveWeight(), 1., x, g);
            dV = G :: dV(g) * e.giveCrossSection()->give(CS_Thickness, gp);
        } else if constexpr ( V == TransportVolume :: Radius ) {
            // |det J| w r, r = sum N_a x_a (FEInterpolation::local2global at the point)
            double r = 0.;
            for ( int a = 0; a < NN; a++ ) {
                r += n [ a ] * x [ ND * a ];
            }
            G :: geometry(dn, gp->giveWeight(), 1., x, g);
            dV = G :: dV(g) * r;
        } else {
            G :: geometry(dn, gp->giveWeight(), x, g);
            dV = G :: dV(g);
        }
        G :: dNdx(dn, g, d);
#ifdef DEBUG
        static thread_local FloatArray ng;
        static thread_local FloatMatrix dg;
        FEInterpolation *interp = e.giveInterpolation();
        interp->evalN(ng, lc, FEIElementGeometryWrapper(& e) );
        interp->evaldNdx(dg, lc, FEIElementGeometryWrapper(& e) );
        bool same = ng.giveSize() == NN && dg.giveNumberOfRows() == NN && dg.giveNumberOfColumns() == ND &&
                    e.computeVolumeAround(gp) == dV;
        for ( int a = 0; same && a < NN; a++ ) {
            same = ng [ a ] == n [ a ];
            for ( int i = 0; same && i < ND; i++ ) {
                same = dg(a, i) == d [ i ] [ a ];
            }
        }
        if ( !same ) {
            OOFEM_ERROR("element %d: fixed size N, dN/dx or volume differs from the interpolation", e.giveNumber() );
        }
#endif
    }

    /// The flux q (ND values) of the material at gp, as TransportMaterial::giveFluxVector for one field.
    static void flux(TransportMaterial *mat, const double *grad, double field, GaussPoint *gp, TimeStep *tStep, double *q)
    {
        if constexpr ( ND == 3 ) {
            auto f = mat->computeFlux3D(FloatArrayF< 3 > { grad [ 0 ], grad [ 1 ], grad [ 2 ] }, field, gp, tStep);
            q [ 0 ] = f [ 0 ];
            q [ 1 ] = f [ 1 ];
            q [ 2 ] = f [ 2 ];
        } else {
            auto f = mat->computeFlux2D(FloatArrayF< 2 > { grad [ 0 ], grad [ 1 ] }, field, gp, tStep);
            q [ 0 ] = f [ 0 ];
            q [ 1 ] = f [ 1 ];
        }
    }

    /// The upper triangle of K (NN x NN) into answer, mirrored (FloatMatrix::symmetrized).
    static void symmetricMatrix(const double *K, FloatMatrix &answer)
    {
        answer.resize(NN, NN);
        for ( int a = 0; a < NN; a++ ) {
            for ( int b = a; b < NN; b++ ) {
                answer(a, b) = K [ NN * a + b ];
                answer(b, a) = K [ NN * a + b ];
            }
        }
    }

public:
    bool internalForces(TransportElement &e, FloatArray &answer, TimeStep *tStep) const override
    {
        double u [ NN ];
        if ( !unknowns(e, VM_TotalIntrinsic, tStep, u) ) {
            return false;
        }
        double x [ ND * NN ];
        coordinates(e, x);
        TransportMaterial *mat = static_cast< TransportMaterial * >( e.giveMaterial() );
        const bool hasSource = mat->hasInternalSource();
        // the internal source: scratch kept per thread (no transport material evaluates other elements)
        static thread_local FloatArray val;

        double f [ NN ];
        for ( int a = 0; a < NN; a++ ) {
            f [ a ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            double n [ NN ], d [ ND ] [ NN ], dV;
            point(e, gp, x, n, d, dV);
            const double field = K :: field(n, u);
            double grad [ ND ], q [ ND ];
            K :: gradient(d, u, grad);
            flux(mat, grad, field, gp, tStep, q);
            const double c = -dV;
            K :: addForces(d, q, c, f);
            if ( hasSource ) {
                mat->computeInternalSourceVector(val, gp, tStep, VM_TotalIntrinsic);
                K :: addSource(n, val [ 0 ], c, f);
            }
        }
        answer.resize(NN);
        for ( int a = 0; a < NN; a++ ) {
            answer [ a ] = f [ a ];
        }
        return true;
    }

    bool capacityTerms(TransportElement &e, FloatArray &answer, const FloatArray &v, TimeStep *tStep) const override
    {
        if ( v.giveSize() != NN ) {
            return false;
        }
        double x [ ND * NN ];
        coordinates(e, x);
        TransportMaterial *mat = static_cast< TransportMaterial * >( e.giveMaterial() );
        double f [ NN ];
        for ( int a = 0; a < NN; a++ ) {
            f [ a ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            double n [ NN ], d [ ND ] [ NN ], dV;
            point(e, gp, x, n, d, dV);
            const double cap = mat->giveCharacteristicValue(Capacity, gp, tStep);
            K :: addCapacityTerms(n, v.givePointer(), cap, dV, f);
        }
        answer.resize(NN);
        for ( int a = 0; a < NN; a++ ) {
            answer [ a ] = f [ a ];
        }
        return true;
    }

    bool conductivityMatrix(TransportElement &e, FloatMatrix &answer, TimeStep *tStep) const override
    {
        double x [ ND * NN ];
        coordinates(e, x);
        // the material matrix through the element, as the general loop (scratch kept per thread)
        static thread_local FloatMatrix dm;
        double Kc [ NN * NN ];
        for ( int k = 0; k < NN * NN; k++ ) {
            Kc [ k ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            double n [ NN ], d [ ND ] [ NN ], dV;
            point(e, gp, x, n, d, dV);
            e.computeConstitutiveMatrixAt(dm, Conductivity_hh, gp, tStep);
            if ( dm.giveNumberOfRows() != ND || dm.giveNumberOfColumns() != ND ) {
                return false;
            }
            double D [ ND * ND ];
            for ( int i = 0; i < ND; i++ ) {
                for ( int k = 0; k < ND; k++ ) {
                    D [ ND * i + k ] = dm(i, k);
                }
            }
            K :: addConductivityUpper(d, D, dV, Kc);
        }
        symmetricMatrix(Kc, answer);
        return true;
    }

    bool capacityMatrix(TransportElement &e, FloatMatrix &answer, TimeStep *tStep) const override
    {
        double x [ ND * NN ];
        coordinates(e, x);
        TransportMaterial *mat = static_cast< TransportMaterial * >( e.giveMaterial() );
        double Kc [ NN * NN ];
        for ( int k = 0; k < NN * NN; k++ ) {
            Kc [ k ] = 0.;
        }
        for ( auto &gp : * e.giveDefaultIntegrationRulePtr() ) {
            double n [ NN ], d [ ND ] [ NN ], dV;
            point(e, gp, x, n, d, dV);
            const double cap = mat->giveCharacteristicValue(Capacity, gp, tStep);
            K :: addCapacityUpper(n, dV * cap, Kc);
        }
        symmetricMatrix(Kc, answer);
        return true;
    }
};
} // end namespace oofem
#endif // transportloop_h
