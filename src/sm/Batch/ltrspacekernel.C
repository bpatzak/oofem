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


#include "sm/Batch/ltrspacekernel.h"
#include "sm/Batch/solid3dbatch.h"
#include "sm/Elements/3D/ltrspace.h"
#include "domain.h"
#include "engngm.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatmatrix.h"
#include "node.h"
#include "classfactory.h"

#include <typeinfo>

namespace oofem {
REGISTER_ElementKernel(LTRSpaceKernel, "LTRSpace")

bool
LTRSpaceKernel :: accepts(Element &e, std::string &reason) const
{
    if ( typeid( e ) != typeid( LTRSpace ) ) {
        reason = "class derived from LTRSpace";
        return false;
    }
    LTRSpace &lt = static_cast< LTRSpace & >( e );
    if ( lt.giveGeometryMode() != 0 ) {
        reason = "nonlinear geometry";
        return false;
    }
    if ( lt.matRotation ) {
        reason = "material orientation";
        return false;
    }
    if ( lt.giveNumberOfIntegrationRules() != 1 ||
         lt.giveDefaultIntegrationRulePtr()->giveNumberOfIntegrationPoints() != NIP ) {
        reason = "integration other than 1 point";
        return false;
    }
    if ( lt.getActivityTimeFunctionNumber() ) {
        reason = "activity time function";
        return false;
    }
    FloatMatrix R;
    if ( lt.giveRotationMatrix(R) ) {
        reason = "local coordinate system of the dofs";
        return false;
    }
    if ( lt.giveDomain()->giveEngngModel()->giveFormulation() == AL ) {
        reason = "AL formulation";
        return false;
    }
    double x [ 3 * NN ];
    for ( int a = 0; a < NN; a++ ) {
        const auto &c = lt.giveNode(a + 1)->giveCoordinates();
        for ( int i = 0; i < 3; i++ ) {
            x [ 3 * a + i ] = c [ i ];
        }
    }
    if ( Tet4Geometry :: detJ(x) <= 0. ) {
        reason = "negative volume";
        return false;
    }
    return true;
}


void
LTRSpaceKernel :: initialize(const std::vector< Element * > &elements)
{
    this->coords.resize(elements.size() * 3 * NN);
    for ( std::size_t e = 0; e < elements.size(); e++ ) {
        for ( int a = 0; a < NN; a++ ) {
            const auto &x = elements [ e ]->giveNode(a + 1)->giveCoordinates();
            for ( int i = 0; i < 3; i++ ) {
                this->coords [ e * 3 * NN + 3 * a + i ] = x [ i ];
            }
        }
    }
    // the integration point (the same rule in all elements, see accepts); dN/dxi is not used by Tet4Geometry
    IntegrationRule *ir = elements.front()->giveDefaultIntegrationRulePtr();
    for ( int ip = 0; ip < NIP; ip++ ) {
        this->ipWeights [ ip ] = ir->getIntegrationPoint(ip)->giveWeight();
        for ( int i = 0; i < 3; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                this->dNdxi [ ip ] [ i ] [ a ] = 0.;
            }
        }
    }
}


/*
 * The drivers of the kernel, compiled also for AVX2 (OOFEM_BATCH_CLONES); the geometry and kinematics
 * (Tet4Geometry, Solid3d<4>, see Solid3dBatch) are inlined into them.
 */
namespace {
typedef Solid3dBatch< Tet4Geometry, LTRSpaceKernel :: NIP >Batch;

OOFEM_BATCH_CLONES void
ltrspaceGeometry(const Batch :: DNdxi &dNdxi, const double *weights, const double *x, double *geo)
{
    Batch :: geometry(dNdxi, weights, x, geo);
}

OOFEM_BATCH_CLONES void
ltrspaceGradients(const Batch :: DNdxi &dNdxi, const double *geo, const double *ue, double *grad)
{
    Batch :: gradients(dNdxi, geo, ue, grad);
}

OOFEM_BATCH_CLONES void
ltrspaceForces(const Batch :: DNdxi &dNdxi, const double *geo, const double *stress, double *fe)
{
    Batch :: forces(dNdxi, geo, stress, fe);
}

OOFEM_BATCH_CLONES void
ltrspaceStiffness(const Batch :: DNdxi &dNdxi, const double *geo, const double *D, bool symmetric, double *Ke)
{
    Batch :: stiffness(dNdxi, geo, D, symmetric, Ke);
}
} // end anonymous namespace


void
LTRSpaceKernel :: computeGeometry(const int *elements, double *geo) const
{
    // the node coordinates of the lanes (as the object oriented path takes them)
    const int W = BatchLanes;
    double x [ 3 * NN * BatchLanes ];
    for ( int l = 0; l < W; l++ ) {
        const double *xe = this->coords.data() + ( std::size_t ) elements [ l ] * 3 * NN;
        for ( int k = 0; k < 3 * NN; k++ ) {
            x [ k * W + l ] = xe [ k ];
        }
    }
    ltrspaceGeometry(this->dNdxi, this->ipWeights, x, geo);
}


void
LTRSpaceKernel :: computeGradients(const double *geo, const double *ue, double *grad) const
{
    ltrspaceGradients(this->dNdxi, geo, ue, grad);
}


void
LTRSpaceKernel :: computeForces(const double *geo, const double *stress, double *fe) const
{
    ltrspaceForces(this->dNdxi, geo, stress, fe);
}


void
LTRSpaceKernel :: computeStiffness(const double *geo, const double *D, bool symmetric, double *Ke) const
{
    ltrspaceStiffness(this->dNdxi, geo, D, symmetric, Ke);
}
} // end namespace oofem
