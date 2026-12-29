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


#ifndef transportkernel_h
#define transportkernel_h

#include "batch/batchkernels.h"
#include "tm/Batch/transportbatch.h"
#include "tm/Batch/transportmaterialkernels.h"
#include "tm/Elements/transportelement.h"
#include "crosssection.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarrayf.h"
#include "floatmatrix.h"
#include "node.h"

#include <string>
#include <type_traits>
#include <typeinfo>
#include <vector>

namespace oofem {
/**
 * Element kernel of the batched path (see ElementKernel) for a transport element class Elem with one unknown per node
 * (HeatTransferEM, Mass1TransferEM), the interpolation Interp (its static evalN and evaldNdxi give N and dN/dxi at the
 * integration points), the geometry G (IsoGeometry3d, Tet4Geometry, IsoGeometry2d, Tri3Geometry), NIP integration
 * points and the volume factor V, with the gradient measure ScalarField3d or ScalarField2d.
 *
 * It evaluates what the fixed size loop of the element (TransportLoopFor, TransportElement::giveScalarLoop) evaluates,
 * with the same functions (TransportBatch: G and ScalarField with Lanes), so the results are the same: the internal
 * forces (BO_InternalForces, from the unknowns at the intermediate time, VM_TotalIntrinsic), the conductivity matrix
 * (BO_Tangent, TangentStiffness), the capacity terms (BO_InertiaForces), the lumped capacity (BO_LumpedMass), the
 * effective tangent (BO_EffectiveTangent), the products of the conductivity and capacity matrices with element vectors
 * (BO_MatrixProduct) the field values given to the material statuses (BO_FieldState) and the internal source term of
 * the matrix N^T (ds/du) N (BO_SourceTangent, by computeMassMatrix with the source derivative). It accepts the elements
 * that use the fixed size loop, with one integration rule of NIP points, without an activity time function, a local
 * coordinate system of the dofs, or boundary and body loads given in the element record (the element tangent includes
 * them; loads given by sets are assembled apart), and for the linear tetrahedron with a positive volume.
 *
 * Data of the elements (node coordinates, the thickness at the integration points) are copied at the initialization,
 * so the evaluation reads only flat arrays. The drivers are compiled also for AVX2 (OOFEM_BATCH_CLONES).
 *
 * With NCAP_ > 0 (the linear simplex elements with one material point, see
 * TransportElement::giveCapacityIntegrationRule) the capacity terms, the capacity matrix and the lumped capacity are
 * integrated over the NCAP_ points of the capacity rule of the element, with the capacity of the one material point;
 * their geometry data follow those of the material point. The internal source term of the matrix stays on the
 * material point (computeSourceMatrix: the derivative of the source vector integrated there).
 *
 * An element type gets a kernel by a class derived from an instance of the template (with its name) and the
 * registration REGISTER_ElementKernel, see src/tm/Batch/transportkernels.C.
 */
template< class Elem, class Interp, class G, int NIP_, TransportVolume V, int NCAP_ = 0 >
class TransportKernel : public ElementKernel
{
public:
    typedef TransportBatch< G, NIP_, V >Batch;
    static constexpr int NN = G :: NN, NIP = NIP_, ND = Batch :: ND, GEO_IP = G :: NGEO;
    /// Points of the capacity rule (0: the capacity on the NIP material points).
    static constexpr int NCAP = NCAP_;
    /// The capacity evaluation over NCAP points (one point unused for NCAP 0, to keep the arrays nonempty).
    typedef TransportBatch< G, ( NCAP_ > 0 ? NCAP_ : 1 ), V >CapBatch;
    static constexpr int NC = NCAP_ > 0 ? NCAP_ : 1;

protected:
    /// Name of the element class (for messages).
    const char *name;
    /// Node coordinates of the elements (ND NN per element).
    std :: vector< double >coords;
    /// Thickness at the integration points of the elements (NIP per element; TransportVolume::Thickness only).
    std :: vector< double >thickness;
    /// Weights of the integration points (taken from the first element).
    double ipWeights [ NIP ];
    /// dN/dxi at the integration points.
    typename Batch :: DNdxi dNdxi;
    /// N at the integration points.
    typename Batch :: Shape N;
    /// Weights, dN/dxi and N at the points of the capacity rule (NCAP > 0).
    double capWeights [ NC ];
    typename CapBatch :: DNdxi capdNdxi;
    typename CapBatch :: Shape capN;
    /// Thickness at the points of the capacity rule of the elements (NCAP per element; TransportVolume::Thickness).
    std :: vector< double >capThickness;

    // the drivers: the geometry and the scalar field terms are inlined into them
    OOFEM_BATCH_CLONES static void geometryDriver(const typename Batch :: DNdxi &dn, const typename Batch :: Shape &n,
                                                  const double *w, const double *t, const double *x, double *geo)
    { Batch :: geometry(dn, n, w, t, x, geo); }
    OOFEM_BATCH_CLONES static void gradientsDriver(const typename Batch :: DNdxi &dn, const typename Batch :: Shape &n,
                                                   const double *geo, const double *ue, double *grad)
    { Batch :: gradients(dn, n, geo, ue, grad); }
    OOFEM_BATCH_CLONES static void forcesDriver(const typename Batch :: DNdxi &dn, const typename Batch :: Shape &n,
                                                const double *geo, const double *stress, double *fe)
    { Batch :: forces(dn, n, geo, stress, fe); }
    OOFEM_BATCH_CLONES static void stiffnessDriver(const typename Batch :: DNdxi &dn, const double *geo, const double *D,
                                                   double *Ke)
    { Batch :: stiffness(dn, geo, D, Ke); }
    OOFEM_BATCH_CLONES static void massTermsDriver(const typename Batch :: Shape &n, const double *geo, const double *rho,
                                                   const double *v, double *fe)
    { Batch :: massTerms(n, geo, rho, v, fe); }
    OOFEM_BATCH_CLONES static void fieldsDriver(const typename Batch :: Shape &n, const double *ue, double *values)
    { Batch :: fields(n, ue, values); }
    OOFEM_BATCH_CLONES static void massMatrixDriver(const typename Batch :: Shape &n, const double *geo, const double *rho,
                                                    double *Me)
    { Batch :: massMatrix(n, geo, rho, Me); }
    OOFEM_BATCH_CLONES static void capGeometryDriver(const typename CapBatch :: DNdxi &dn, const typename CapBatch :: Shape &n,
                                                     const double *w, const double *t, const double *x, double *geo)
    { CapBatch :: geometry(dn, n, w, t, x, geo); }
    OOFEM_BATCH_CLONES static void capMassTermsDriver(const typename CapBatch :: Shape &n, const double *geo, const double *rho,
                                                      const double *v, double *fe)
    { CapBatch :: massTerms(n, geo, rho, v, fe); }
    OOFEM_BATCH_CLONES static void capMassMatrixDriver(const typename CapBatch :: Shape &n, const double *geo,
                                                       const double *rho, double *Me)
    { CapBatch :: massMatrix(n, geo, rho, Me); }

    /// The capacity of the one material point at every capacity point (NCAP per lane), from rho (NIP = 1 per lane).
    static void capacityAtCapPoints(const double *rho, double *rhoCap)
    {
        for ( int ip = 0; ip < NC; ip++ ) {
            for ( int l = 0; l < BatchLanes; l++ ) {
                rhoCap [ ip * BatchLanes + l ] = rho [ l ];
            }
        }
    }

    /// Node coordinates of an element (ND per node, as TransportLoopFor takes them).
    static void nodeCoordinates(Element &e, double *x)
    {
        for ( int a = 0; a < NN; a++ ) {
            const auto &c = e.giveNode(a + 1)->giveCoordinates();
            for ( int j = 0; j < ND; j++ ) {
                x [ ND * a + j ] = c [ j ];
            }
        }
    }

public:
    explicit TransportKernel(const char *name) : name(name) { }

    const char *giveName() const override { return this->name; }
    GradientMeasure giveGradientMeasure() const override
    { return ND == 3 ? GradientMeasure::ScalarField3d : GradientMeasure::ScalarField2d; }
    int giveNumberOfIPs() const override { return NIP; }
    int giveNumberOfDofs() const override { return NN; }
    /// The geometry data of the material points, then those of the capacity points (NCAP > 0).
    int giveGeometrySize() const override { return ( NIP + NCAP ) * GEO_IP; }
    bool supports(BatchOperation op) const override { return isTransportBatchOperation(op); }
    ValueModeType giveUnknownMode() const override { return VM_TotalIntrinsic; }

    bool accepts(Element &e, std :: string &reason) const override
    {
        if ( typeid( e ) != typeid( Elem ) ) {
            reason = std :: string("class derived from ") + this->name;
            return false;
        }
        Elem &el = static_cast< Elem & >( e );
        if ( !el.giveScalarLoop() ) {
            reason = "element without the fixed size loop";
            return false;
        }
        if ( el.giveNumberOfIntegrationRules() != 1 ||
             el.giveDefaultIntegrationRulePtr()->giveNumberOfIntegrationPoints() != NIP ) {
            reason = "integration other than " + std :: to_string(NIP) + " points";
            return false;
        }
        if constexpr ( NCAP > 0 ) {
            static_assert( NIP == 1, "a capacity rule goes with one material point" );
            IntegrationRule *cr = el.giveCapacityIntegrationRule();
            if ( !cr || cr->giveNumberOfIntegrationPoints() != NCAP ) {
                reason = "capacity integration other than " + std :: to_string(NCAP) + " points";
                return false;
            }
        }
        if ( el.getActivityTimeFunctionNumber() ) {
            reason = "activity time function";
            return false;
        }
        FloatMatrix R;
        if ( el.giveRotationMatrix(R) ) {
            reason = "local coordinate system of the dofs";
            return false;
        }
        if ( el.giveBoundaryLoadList().giveSize() || el.giveBodyLoadList().giveSize() ) {
            reason = "boundary or body loads in the element record";
            return false;
        }
        if constexpr ( std :: is_same< G, Tet4Geometry > :: value ) {
            double x [ ND * NN ];
            nodeCoordinates(el, x);
            if ( Tet4Geometry :: detJ(x) <= 0. ) {
                reason = "negative volume";
                return false;
            }
        }
        return true;
    }

    void initialize(const std :: vector< Element * > &elements) override
    {
        this->coords.resize(elements.size() * ND * NN);
        for ( std :: size_t e = 0; e < elements.size(); e++ ) {
            nodeCoordinates(* elements [ e ], this->coords.data() + e * ND * NN);
        }
        if constexpr ( V == TransportVolume :: Thickness ) {
            // the thickness of the cross section at the points, as TransportLoopFor::point asks for it
            this->thickness.resize(elements.size() * NIP);
            for ( std :: size_t e = 0; e < elements.size(); e++ ) {
                IntegrationRule *ir = elements [ e ]->giveDefaultIntegrationRulePtr();
                for ( int ip = 0; ip < NIP; ip++ ) {
                    this->thickness [ e * NIP + ip ] = elements [ e ]->giveCrossSection()->give(CS_Thickness,
                                                                                                ir->getIntegrationPoint(ip) );
                }
            }
        }
        // the integration points (the same rule in all elements, see accepts)
        IntegrationRule *ir = elements.front()->giveDefaultIntegrationRulePtr();
        for ( int ip = 0; ip < NIP; ip++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(ip);
            const FloatArray &lc = gp->giveNaturalCoordinates();
            FloatArrayF< ND >xi;
            for ( int i = 0; i < ND; i++ ) {
                xi [ i ] = lc [ i ];
            }
            const auto n = Interp :: evalN(xi);
            const auto d = Interp :: evaldNdxi(xi);
            for ( int a = 0; a < NN; a++ ) {
                this->N [ ip ] [ a ] = n [ a ];
                for ( int i = 0; i < ND; i++ ) {
                    this->dNdxi [ ip ] [ i ] [ a ] = d(i, a);
                }
            }
            this->ipWeights [ ip ] = gp->giveWeight();
        }
        if constexpr ( NCAP > 0 ) {
            // the points of the capacity rule (the same in all elements, see accepts), and their thickness
            IntegrationRule *cr = static_cast< Elem * >( elements.front() )->giveCapacityIntegrationRule();
            for ( int ip = 0; ip < NCAP; ip++ ) {
                GaussPoint *gp = cr->getIntegrationPoint(ip);
                const FloatArray &lc = gp->giveNaturalCoordinates();
                FloatArrayF< ND >xi;
                for ( int i = 0; i < ND; i++ ) {
                    xi [ i ] = lc [ i ];
                }
                const auto n = Interp :: evalN(xi);
                const auto d = Interp :: evaldNdxi(xi);
                for ( int a = 0; a < NN; a++ ) {
                    this->capN [ ip ] [ a ] = n [ a ];
                    for ( int i = 0; i < ND; i++ ) {
                        this->capdNdxi [ ip ] [ i ] [ a ] = d(i, a);
                    }
                }
                this->capWeights [ ip ] = gp->giveWeight();
            }
            if constexpr ( V == TransportVolume :: Thickness ) {
                this->capThickness.resize(elements.size() * NCAP);
                for ( std :: size_t e = 0; e < elements.size(); e++ ) {
                    IntegrationRule *ce = static_cast< Elem * >( elements [ e ] )->giveCapacityIntegrationRule();
                    for ( int ip = 0; ip < NCAP; ip++ ) {
                        this->capThickness [ e * NCAP + ip ] = elements [ e ]->giveCrossSection()->give(CS_Thickness,
                                                                                                       ce->getIntegrationPoint(ip) );
                    }
                }
            }
        }
    }

    void computeGeometry(const int *elements, double *geo) const override
    {
        // the node coordinates (and thicknesses) of the lanes, interleaved
        const int W = BatchLanes;
        double x [ ND * NN * BatchLanes ], t [ V == TransportVolume :: Thickness ? NIP * BatchLanes : 1 ];
        for ( int l = 0; l < W; l++ ) {
            const double *xe = this->coords.data() + ( std :: size_t ) elements [ l ] * ND * NN;
            for ( int k = 0; k < ND * NN; k++ ) {
                x [ k * W + l ] = xe [ k ];
            }
            if constexpr ( V == TransportVolume :: Thickness ) {
                const double *te = this->thickness.data() + ( std :: size_t ) elements [ l ] * NIP;
                for ( int ip = 0; ip < NIP; ip++ ) {
                    t [ ip * W + l ] = te [ ip ];
                }
            }
        }
        geometryDriver(this->dNdxi, this->N, this->ipWeights, V == TransportVolume :: Thickness ? t : nullptr, x, geo);
        if constexpr ( NCAP > 0 ) {
            double tc [ V == TransportVolume :: Thickness ? NC * BatchLanes : 1 ];
            if constexpr ( V == TransportVolume :: Thickness ) {
                for ( int l = 0; l < W; l++ ) {
                    const double *te = this->capThickness.data() + ( std :: size_t ) elements [ l ] * NCAP;
                    for ( int ip = 0; ip < NCAP; ip++ ) {
                        tc [ ip * W + l ] = te [ ip ];
                    }
                }
            }
            capGeometryDriver(this->capdNdxi, this->capN, this->capWeights, V == TransportVolume :: Thickness ? tc : nullptr,
                              x, geo + NIP * GEO_IP * W);
        }
    }
    void computeGradients(const double *geo, const double *ue, double *grad) const override
    { gradientsDriver(this->dNdxi, this->N, geo, ue, grad); }
    void computeForces(const double *geo, const double *stress, double *fe) const override
    { forcesDriver(this->dNdxi, this->N, geo, stress, fe); }
    /// The conductivity matrix (always from the upper triangle, as the object oriented path; symmetric is not used).
    void computeStiffness(const double *geo, const double *D, bool /*symmetric*/, double *Ke) const override
    { stiffnessDriver(this->dNdxi, geo, D, Ke); }
    void computeMassTerms(const double *geo, const double *rho, const double *v, double *fe) const override
    {
        if constexpr ( NCAP > 0 ) {
            double rc [ NC * BatchLanes ];
            capacityAtCapPoints(rho, rc);
            capMassTermsDriver(this->capN, geo + NIP * GEO_IP * BatchLanes, rc, v, fe);
        } else {
            massTermsDriver(this->N, geo, rho, v, fe);
        }
    }
    void computeMassMatrix(const double *geo, const double *rho, double *Me) const override
    {
        if constexpr ( NCAP > 0 ) {
            double rc [ NC * BatchLanes ];
            capacityAtCapPoints(rho, rc);
            capMassMatrixDriver(this->capN, geo + NIP * GEO_IP * BatchLanes, rc, Me);
        } else {
            massMatrixDriver(this->N, geo, rho, Me);
        }
    }
    /// The internal source term on the material points (not on the capacity points).
    void computeSourceMatrix(const double *geo, const double *s, double *Ke) const override
    { massMatrixDriver(this->N, geo, s, Ke); }
    /// N.u at the integration points, as TransportElement::updateInternalState (N of the interpolation, see initialize).
    void computeFieldValues(const double *ue, double *values) const override
    { fieldsDriver(this->N, ue, values); }
};
} // end namespace oofem
#endif // transportkernel_h
