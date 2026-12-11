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

#include "sm/Batch/lspacekernel.h"
#include "sm/Batch/solid3dbatch.h"
#include "sm/Elements/3D/lspace.h"
#include "fei3dhexalin.h"
#include "feinterpol.h"
#include "node.h"
#include "domain.h"
#include "engngm.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatmatrix.h"
#include "classfactory.h"

#include <cmath>
#include <typeinfo>

namespace oofem {
REGISTER_ElementKernel(LSpaceKernel, "LSpace")

bool
LSpaceKernel :: accepts(Element &e, std::string &reason) const
{
    if ( typeid( e ) != typeid( LSpace ) ) {
        reason = "class derived from LSpace";
        return false;
    }
    LSpace &ls = static_cast< LSpace & >( e );
    if ( ls.giveGeometryMode() != 0 ) {
        reason = "nonlinear geometry";
        return false;
    }
    if ( ls.matRotation ) {
        reason = "material orientation";
        return false;
    }
    if ( ls.reducedShearIntegration ) {
        reason = "reduced shear integration";
        return false;
    }
    if ( ls.giveNumberOfIntegrationRules() != 1 || ls.giveDefaultIntegrationRulePtr()->giveNumberOfIntegrationPoints() != NIP ) {
        reason = "integration other than 2x2x2 points";
        return false;
    }
    if ( ls.getActivityTimeFunctionNumber() ) {
        reason = "activity time function";
        return false;
    }
    FloatMatrix R;
    if ( ls.giveRotationMatrix(R) ) {
        reason = "local coordinate system of the dofs";
        return false;
    }
    if ( ls.giveDomain()->giveEngngModel()->giveFormulation() == AL ) {
        reason = "AL formulation";
        return false;
    }
    return true;
}


void
LSpaceKernel :: initialize(const std::vector< Element * > &elements)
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
    // the integration points (the same rule in all elements, see accepts)
    IntegrationRule *ir = elements.front()->giveDefaultIntegrationRulePtr();
    for ( int ip = 0; ip < NIP; ip++ ) {
        GaussPoint *gp = ir->getIntegrationPoint(ip);
        const FloatArray &lc = gp->giveNaturalCoordinates();
        auto d = FEI3dHexaLin :: evaldNdxi(FloatArrayF< 3 > { lc [ 0 ], lc [ 1 ], lc [ 2 ] });
        for ( int i = 0; i < 3; i++ ) {
            for ( int a = 0; a < NN; a++ ) {
                this->dNdxi [ ip ] [ i ] [ a ] = d(i, a);
            }
        }
        this->ipWeights [ ip ] = gp->giveWeight();
    }
}


/*
 * The drivers of the kernel, compiled also for AVX2 (OOFEM_BATCH_CLONES); the geometry and kinematics
 * (IsoGeometry3d<8>, Solid3d<8>, see Solid3dBatch) are inlined into them.
 */
namespace {
typedef Solid3dBatch< IsoGeometry3d< LSpaceKernel :: NN >, LSpaceKernel :: NIP >Batch;

OOFEM_BATCH_CLONES void
lspaceGeometry(const Batch :: DNdxi &dNdxi, const double *weights, const double *x, double *geo)
{
    Batch :: geometry(dNdxi, weights, x, geo);
}

OOFEM_BATCH_CLONES void
lspaceGradients(const Batch :: DNdxi &dNdxi, const double *geo, const double *ue, double *grad)
{
    Batch :: gradients(dNdxi, geo, ue, grad);
}

OOFEM_BATCH_CLONES void
lspaceForces(const Batch :: DNdxi &dNdxi, const double *geo, const double *stress, double *fe)
{
    Batch :: forces(dNdxi, geo, stress, fe);
}

OOFEM_BATCH_CLONES void
lspaceStiffness(const Batch :: DNdxi &dNdxi, const double *geo, const double *D, bool symmetric, double *Ke)
{
    Batch :: stiffness(dNdxi, geo, D, symmetric, Ke);
}
} // end anonymous namespace


void
LSpaceKernel :: computeGeometry(const int *elements, double *geo) const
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
    lspaceGeometry(this->dNdxi, this->ipWeights, x, geo);
}


void
LSpaceKernel :: computeGradients(const double *geo, const double *ue, double *grad) const
{
    lspaceGradients(this->dNdxi, geo, ue, grad);
}


void
LSpaceKernel :: computeForces(const double *geo, const double *stress, double *fe) const
{
    lspaceForces(this->dNdxi, geo, stress, fe);
}


void
LSpaceKernel :: computeStiffness(const double *geo, const double *D, bool symmetric, double *Ke) const
{
    lspaceStiffness(this->dNdxi, geo, D, symmetric, Ke);
}
} // end namespace oofem
