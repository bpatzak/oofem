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


#ifndef solid3dkernel_h
#define solid3dkernel_h

#include "batch/batchkernels.h"
#include "sm/Batch/solid3dbatch.h"
#include "sm/Elements/structural3delement.h"
#include "sm/CrossSections/simplecrosssection.h"
#include "domain.h"
#include "engngm.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarrayf.h"
#include "floatmatrix.h"
#include "floatmatrixf.h"
#include "node.h"

#include <string>
#include <type_traits>
#include <typeinfo>
#include <vector>

namespace oofem {
/**
 * Element kernel of the batched path (see ElementKernel) for a 3D solid element class Elem with the interpolation
 * Interp (its static evaldNdxi gives dN/dxi at the integration points), the geometry G (IsoGeometry3d, Tet4Geometry)
 * and NIP integration points, at small strains (GradientMeasure::SmallStrain3d).
 *
 * It accepts the elements whose object oriented evaluation is the fixed size loop of the element
 * (Structural3DElement::giveSmallStrainLoop, which also refuses derived classes and element variants with another B):
 * small strains, one integration rule of NIP points, and in addition no material orientation, no activity time
 * function, no local coordinate system of the dofs, no AL formulation and, for the linear tetrahedron, a positive
 * volume (the object oriented path stops with an error otherwise).
 *
 * The geometry and kinematics are those of the object oriented loop (Solid3dLoop), evaluated with the number type
 * Lanes<BatchLanes> by Solid3dBatch, so the results are the same on both paths. The drivers are compiled also for AVX2
 * (OOFEM_BATCH_CLONES). Geometry data of an element: G::NGEO values per integration point.
 *
 * An element type gets a kernel by a class derived from an instance of the template (with its name) and the
 * registration REGISTER_ElementKernel, see src/sm/Batch/solid3dkernels.C.
 */
template< class Elem, class Interp, class G, int NIP_ >
class Solid3dKernel : public ElementKernel
{
public:
    static constexpr int NN = G :: NN, NIP = NIP_, NDOF = 3 * NN, GEO_IP = G :: NGEO;

protected:
    typedef Solid3dBatch< G, NIP >Batch;
    /// Name of the element class (for messages).
    const char *name;
    /// Node coordinates of the elements (3 NN per element).
    std :: vector< double >coords;
    /// Weights of the integration points (taken from the first element).
    double ipWeights [ NIP ];
    /// dN/dxi at the integration points (rows d/dxi, d/deta, d/dzeta).
    double dNdxi [ NIP ] [ 3 ] [ NN ];

    // the drivers: the geometry and kinematics are inlined into them
    OOFEM_BATCH_CLONES static void geometryDriver(const typename Batch :: DNdxi &n, const double *w, const double *x,
                                                  double *geo)
    { Batch :: geometry(n, w, x, geo); }
    OOFEM_BATCH_CLONES static void gradientsDriver(const typename Batch :: DNdxi &n, const double *geo,
                                                   const double *ue, double *grad)
    { Batch :: gradients(n, geo, ue, grad); }
    OOFEM_BATCH_CLONES static void forcesDriver(const typename Batch :: DNdxi &n, const double *geo,
                                                const double *stress, double *fe)
    { Batch :: forces(n, geo, stress, fe); }
    OOFEM_BATCH_CLONES static void stiffnessDriver(const typename Batch :: DNdxi &n, const double *geo, const double *D,
                                                   bool symmetric, double *Ke)
    { Batch :: stiffness(n, geo, D, symmetric, Ke); }

public:
    explicit Solid3dKernel(const char *name) : name(name) { }

    const char *giveName() const override { return this->name; }
    GradientMeasure giveGradientMeasure() const override { return GradientMeasure::SmallStrain3d; }
    int giveNumberOfIPs() const override { return NIP; }
    int giveNumberOfDofs() const override { return NDOF; }
    int giveGeometrySize() const override { return NIP * GEO_IP; }

    bool accepts(Element &e, std :: string &reason) const override
    {
        if ( typeid( e ) != typeid( Elem ) ) {
            reason = std :: string("class derived from ") + this->name;
            return false;
        }
        Elem &el = static_cast< Elem & >( e );
        if ( el.giveGeometryMode() != 0 ) {
            reason = "nonlinear geometry";
            return false;
        }
        if ( !el.giveSmallStrainLoop() ) {
            reason = "element variant without the fixed size loop (e.g. reduced shear integration)";
            return false;
        }
        // a material: the batch asks the cross section for it (BatchManager::build); elements of a model without one
        // (the interpolation elements of the quasicontinuum method) stay on their usual path
        if ( !el.giveCrossSectionNumber() ) {
            reason = "no cross section";
            return false;
        }
        if ( auto scs = dynamic_cast< SimpleCrossSection * >( el.giveCrossSection() ) ) {
            if ( !scs->giveMaterialNumber() && !el.giveMaterialNumber() ) {
                reason = "no material";
                return false;
            }
        }
        if ( el.hasMaterialOrientation() ) {
            reason = "material orientation";
            return false;
        }
        if ( el.giveNumberOfIntegrationRules() != 1 ||
             el.giveDefaultIntegrationRulePtr()->giveNumberOfIntegrationPoints() != NIP ) {
            reason = "integration other than " + std :: to_string(NIP) + " points";
            return false;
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
        if ( el.giveDomain()->giveEngngModel()->giveFormulation() == AL ) {
            reason = "AL formulation";
            return false;
        }
        if constexpr ( std :: is_same< G, Tet4Geometry > :: value ) {
            double x [ 3 * NN ];
            for ( int a = 0; a < NN; a++ ) {
                const auto &c = el.giveNode(a + 1)->giveCoordinates();
                for ( int i = 0; i < 3; i++ ) {
                    x [ 3 * a + i ] = c [ i ];
                }
            }
            if ( Tet4Geometry :: detJ(x) <= 0. ) {
                reason = "negative volume";
                return false;
            }
        }
        return true;
    }

    void initialize(const std :: vector< Element * > &elements) override
    {
        this->coords.resize(elements.size() * 3 * NN);
        for ( std :: size_t e = 0; e < elements.size(); e++ ) {
            for ( int a = 0; a < NN; a++ ) {
                const auto &x = elements [ e ]->giveNode(a + 1)->giveCoordinates();
                for ( int i = 0; i < 3; i++ ) {
                    this->coords [ e * 3 * NN + 3 * a + i ] = x [ i ];
                }
            }
        }
        // the integration points (the same rule in all elements, see accepts)
        IntegrationRule *ir = elements.front()->giveDefaultIntegrationRulePtr();
        for ( int ip = 0; ip < NIP; ip++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(ip);
            const FloatArray &lc = gp->giveNaturalCoordinates();
            auto d = Interp :: evaldNdxi(FloatArrayF< 3 > { lc [ 0 ], lc [ 1 ], lc [ 2 ] });
            for ( int i = 0; i < 3; i++ ) {
                for ( int a = 0; a < NN; a++ ) {
                    this->dNdxi [ ip ] [ i ] [ a ] = d(i, a);
                }
            }
            this->ipWeights [ ip ] = gp->giveWeight();
        }
    }

    void computeGeometry(const int *elements, double *geo) const override
    {
        // the node coordinates of the lanes (as the object oriented path takes them)
        const int W = BatchLanes;
        double x [ 3 * NN * BatchLanes ];
        for ( int l = 0; l < W; l++ ) {
            const double *xe = this->coords.data() + ( std :: size_t ) elements [ l ] * 3 * NN;
            for ( int k = 0; k < 3 * NN; k++ ) {
                x [ k * W + l ] = xe [ k ];
            }
        }
        geometryDriver(this->dNdxi, this->ipWeights, x, geo);
    }
    void computeGradients(const double *geo, const double *ue, double *grad) const override
    { gradientsDriver(this->dNdxi, geo, ue, grad); }
    void computeForces(const double *geo, const double *stress, double *fe) const override
    { forcesDriver(this->dNdxi, geo, stress, fe); }
    void computeStiffness(const double *geo, const double *D, bool symmetric, double *Ke) const override
    { stiffnessDriver(this->dNdxi, geo, D, symmetric, Ke); }
};
} // end namespace oofem
#endif // solid3dkernel_h
