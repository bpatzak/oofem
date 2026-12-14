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

#include "sm/Batch/structuralmaterialkernel.h"
#include "sm/Materials/structuralmaterial.h"
#include "sm/CrossSections/structuralcrosssection.h"
#include "sm/CrossSections/simplecrosssection.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"
#include "classfactory.h"

#include <string>

namespace oofem {
REGISTER_MaterialKernel(StructuralMaterialKernel, giveGenericMaterialKernelKey(GradientMeasure::SmallStrain3d) )


void
StructuralMaterialKernel :: initialize(Material *m)
{
    this->mat = dynamic_cast< StructuralMaterial * >( m );
    this->name = std::string( m->giveClassName() ) + " (object oriented material)";
}


bool
StructuralMaterialKernel :: accepts(Element &e, std::string &reason) const
{
    if ( !this->mat ) {
        reason = "not a structural material";
        return false;
    }
    if ( !this->mat->supportsConcurrentEvaluation() ) {
        reason = "material not evaluated concurrently (e.g. a python material)";
        return false;
    }
    if ( this->mat->giveInterface(NonlocalMaterialExtensionInterfaceType) ) {
        reason = "nonlocal material";
        return false;
    }
    if ( !dynamic_cast< StructuralCrossSection * >( e.giveCrossSection() ) ) {
        reason = "not a structural cross section";
        return false;
    }
    IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
    for ( int i = 0; i < ir->giveNumberOfIntegrationPoints(); i++ ) {
        if ( ir->getIntegrationPoint(i)->giveMaterialMode() != _3dMat ) {
            reason = "material mode other than 3D";
            return false;
        }
    }
    return true;
}


void
StructuralMaterialKernel :: integrate(int nblocks, const double *grad, const double * /*stateC*/, double * /*stateT*/,
                                      double *stress, TimeStep *tStep, const BatchGroupLanes &lanes) const
{
    // Solid3dLoop::stress (without material orientation, refused by the element kernels), lane by lane
    const int W = BatchLanes;
    for ( int l = 0; l < W; l++ ) {
        if ( !lanes.active [ l ] ) {
            // not evaluated: the status of the element stays as it is
            for ( int b = 0; b < nblocks; b++ ) {
                for ( int k = 0; k < 6; k++ ) {
                    stress [ ( 6 * b + k ) * W + l ] = 0.;
                }
            }
            continue;
        }
        Element *e = lanes.elements [ l ];
        auto cs = static_cast< StructuralCrossSection * >( e->giveCrossSection() );
        IntegrationRule *ir = e->giveDefaultIntegrationRulePtr();
        for ( int b = 0; b < nblocks; b++ ) {
            const double *eps = grad + 6 * W * b;
            FloatArrayF< 6 >strain;
            for ( int k = 0; k < 6; k++ ) {
                strain [ k ] = eps [ k * W + l ];
            }
            auto s = cs->giveRealStress_3d(strain, ir->getIntegrationPoint(b), tStep);
            for ( int k = 0; k < 6; k++ ) {
                stress [ ( 6 * b + k ) * W + l ] = s [ k ];
            }
        }
    }
}


bool
StructuralMaterialKernel :: computeStiffness(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                             double *D, MatResponseMode rmode, TimeStep *tStep,
                                             const BatchGroupLanes &lanes) const
{
    // Solid3dLoop::stiffness (the material stiffness at the integration points), lane by lane
    const int W = BatchLanes;
    bool symmetric = true, first = true;
    for ( int l = 0; l < W; l++ ) {
        if ( !lanes.active [ l ] ) {
            for ( int b = 0; b < nblocks; b++ ) {
                for ( int k = 0; k < 36; k++ ) {
                    D [ ( 36 * b + k ) * W + l ] = 0.;
                }
            }
            continue;
        }
        Element *e = lanes.elements [ l ];
        auto cs = static_cast< StructuralCrossSection * >( e->giveCrossSection() );
        IntegrationRule *ir = e->giveDefaultIntegrationRulePtr();
        if ( first ) {
            // as Solid3dLoop::isSymmetric: the flag of the material of the first integration point for a
            // SimpleCrossSection (which answers false without its own material number), otherwise of the cross
            // section; the elements of a batch share both
            GaussPoint *gp = ir->getIntegrationPoint(0);
            symmetric = dynamic_cast< SimpleCrossSection * >( cs ) ? cs->giveMaterial(gp)->isCharacteristicMtrxSymmetric(rmode) :
                        cs->isCharacteristicMtrxSymmetric(rmode);
            first = false;
        }
        for ( int b = 0; b < nblocks; b++ ) {
            auto d = cs->giveStiffnessMatrix_3d(rmode, ir->getIntegrationPoint(b), tStep);
            for ( int i = 0; i < 6; i++ ) {
                for ( int j = 0; j < 6; j++ ) {
                    D [ ( 36 * b + 6 * i + j ) * W + l ] = d(i, j);
                }
            }
        }
    }
    return symmetric;
}
} // end namespace oofem
