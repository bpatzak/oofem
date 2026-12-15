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


#ifndef solid2dkernel_h
#define solid2dkernel_h

#include "batch/batchkernels.h"
#include "sm/Batch/solid2dbatch.h"
#include "sm/Elements/structural2delement.h"
#include "domain.h"
#include "engngm.h"
#include "crosssection.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarrayf.h"
#include "floatmatrix.h"
#include "node.h"

#include <string>
#include <typeinfo>
#include <vector>

namespace oofem {
/**
 * Element kernel of the batched path (see ElementKernel) for a 2D solid element class Elem with the interpolation
 * Interp (its static evaldNdxi gives dN/dxi at the integration points), the geometry G (IsoGeometry2d, Tri3Geometry),
 * NS strain components and NIP integration points, at small strains: plane stress (NS = 3,
 * GradientMeasure::PlaneStress) or plane strain (NS = 4, GradientMeasure::PlaneStrain; the strain zz is zero, the
 * material gives the stress zz): the 2D counterpart of Solid3dKernel. ReducedShear: the shear rows of B take dN/dx at
 * the element center (PlaneStress2d with PlaneStress2d_reducedShearIntegration, Quad1PlaneStrain with
 * Quad1PlaneStrain_reducedShearIntegration), as the object oriented loop of the element.
 *
 * It accepts the elements whose object oriented evaluation is the fixed size loop of the element
 * (Structural2DElement::giveSmallStrainLoop, which also refuses derived classes): small strains, one integration rule
 * of NIP points, and in addition no material orientation, no activity time function, no local coordinate system of
 * the dofs and no AL formulation.
 *
 * The geometry and kinematics are those of the object oriented loop (Solid2dLoop), evaluated with the number type
 * Lanes<BatchLanes> by Solid2dBatch, so the results are the same on both paths. The thickness at the integration
 * points (CrossSection::give(CS_Thickness, gp), independent of time) is read once, in initialize.
 *
 * An element type gets a kernel by a class derived from an instance of the template (with its name) and the
 * registration REGISTER_ElementKernel, see src/sm/Batch/solid2dkernels.C.
 */
template< class Elem, class Interp, class G, int NS, int NIP_, bool ReducedShear = false >
class Solid2dKernel : public ElementKernel
{
    static_assert(NS == 3 || NS == 4, "plane stress (3) or plane strain (4) strain components");

public:
    typedef Solid2dBatch< G, NS, NIP_, ReducedShear >Batch;
    static constexpr int NN = G :: NN, NIP = NIP_, NDOF = 2 * NN;

protected:
    /// Name of the element class (for messages).
    const char *name;
    /// Node coordinates of the elements (2 NN per element: x, y of node 1, node 2, ...).
    std :: vector< double >coords;
    /// Thickness at the integration points of the elements (NIP per element).
    std :: vector< double >thickness;
    /// Weights of the integration points (taken from the first element).
    double ipWeights [ NIP ];
    /// dN/dxi at the integration points (rows d/dxi, d/deta), and at the element center (the last one).
    typename Batch :: DNdxi dNdxi;

    // the drivers: the geometry and kinematics are inlined into them
    OOFEM_BATCH_CLONES static void geometryDriver(const typename Batch :: DNdxi &n, const double *w, const double *t,
                                                  const double *x, double *geo)
    { Batch :: geometry(n, w, t, x, geo); }
    OOFEM_BATCH_CLONES static void gradientsDriver(const typename Batch :: DNdxi &n, const double *geo,
                                                   const double *ue, double *grad)
    { Batch :: gradients(n, geo, ue, grad); }
    OOFEM_BATCH_CLONES static void forcesDriver(const typename Batch :: DNdxi &n, const double *geo,
                                                const double *stress, double *fe)
    { Batch :: forces(n, geo, stress, fe); }
    OOFEM_BATCH_CLONES static void stiffnessDriver(const typename Batch :: DNdxi &n, const double *geo, const double *D,
                                                   bool symmetric, double *Ke)
    { Batch :: stiffness(n, geo, D, symmetric, Ke); }

    /// dN/dxi of the interpolation at the natural coordinates xi, eta into n (not used by Tri3Geometry).
    static void dNdxiAt(double xi, double eta, double n [ 2 ] [ NN ])
    {
        auto d = Interp :: evaldNdxi(FloatArrayF< 2 > { xi, eta });
        for ( int i = 0; i < 2; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                n [ i ] [ a ] = d(i, a);
            }
        }
    }

public:
    explicit Solid2dKernel(const char *name) : name(name) { }

    const char *giveName() const override { return this->name; }
    GradientMeasure giveGradientMeasure() const override
    { return NS == 3 ? GradientMeasure::PlaneStress : GradientMeasure::PlaneStrain; }
    int giveNumberOfIPs() const override { return NIP; }
    int giveNumberOfDofs() const override { return NDOF; }
    int giveGeometrySize() const override { return Batch :: GEO_SIZE; }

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
            reason = "element variant without the fixed size loop";
            return false;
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
        return true;
    }

    void initialize(const std :: vector< Element * > &elements) override
    {
        this->coords.resize(elements.size() * 2 * NN);
        this->thickness.resize(elements.size() * NIP);
        for ( std :: size_t e = 0; e < elements.size(); e++ ) {
            Element *el = elements [ e ];
            // the node coordinates and thickness as Solid2dLoop takes them
            for ( int a = 0; a < NN; a++ ) {
                const auto &x = el->giveNode(a + 1)->giveCoordinates();
                this->coords [ e * 2 * NN + 2 * a ] = x [ 0 ];
                this->coords [ e * 2 * NN + 2 * a + 1 ] = x [ 1 ];
            }
            IntegrationRule *ir = el->giveDefaultIntegrationRulePtr();
            for ( int ip = 0; ip < NIP; ip++ ) {
                this->thickness [ e * NIP + ip ] = el->giveCrossSection()->give(CS_Thickness, ir->getIntegrationPoint(ip) );
            }
        }
        // the integration points (the same rule in all elements, see accepts)
        IntegrationRule *ir = elements.front()->giveDefaultIntegrationRulePtr();
        for ( int ip = 0; ip < NIP; ip++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(ip);
            const FloatArray &lc = gp->giveNaturalCoordinates();
            dNdxiAt(lc [ 0 ], lc [ 1 ], this->dNdxi [ ip ]);
            this->ipWeights [ ip ] = gp->giveWeight();
        }
        // the element center (natural coordinates 0, 0) of the reduced shear integration
        dNdxiAt(0., 0., this->dNdxi [ NIP ]);
    }

    void computeGeometry(const int *elements, double *geo) const override
    {
        // the node coordinates and thicknesses of the lanes
        const int W = BatchLanes;
        double x [ 2 * NN * BatchLanes ], t [ NIP * BatchLanes ];
        for ( int l = 0; l < W; l++ ) {
            const double *xe = this->coords.data() + ( std :: size_t ) elements [ l ] * 2 * NN;
            for ( int k = 0; k < 2 * NN; k++ ) {
                x [ k * W + l ] = xe [ k ];
            }
            const double *te = this->thickness.data() + ( std :: size_t ) elements [ l ] * NIP;
            for ( int ip = 0; ip < NIP; ip++ ) {
                t [ ip * W + l ] = te [ ip ];
            }
        }
        geometryDriver(this->dNdxi, this->ipWeights, t, x, geo);
    }
    void computeGradients(const double *geo, const double *ue, double *grad) const override
    { gradientsDriver(this->dNdxi, geo, ue, grad); }
    void computeForces(const double *geo, const double *stress, double *fe) const override
    { forcesDriver(this->dNdxi, geo, stress, fe); }
    void computeStiffness(const double *geo, const double *D, bool symmetric, double *Ke) const override
    { stiffnessDriver(this->dNdxi, geo, D, symmetric, Ke); }
};
} // end namespace oofem
#endif // solid2dkernel_h
