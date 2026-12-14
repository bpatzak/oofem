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

#include "sm/Batch/isolekernel.h"
#include "sm/Batch/smbatchutil.h"
#include "sm/Materials/isolinearelasticmaterial.h"
#include "sm/Materials/structuralms.h"
#include "sm/CrossSections/simplecrosssection.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarrayf.h"
#include "classfactory.h"

#include <typeinfo>

namespace oofem {
REGISTER_MaterialKernel(IsotropicLinearElasticKernel, "IsotropicLinearElasticMaterial")

IsotropicLinearElasticKernel :: IsotropicLinearElasticKernel() :
    variables { { "strain", IST_StrainTensor, 6, T_Strain }, { "stress", IST_StressTensor, 6, T_Stress } }
{ }


void
IsotropicLinearElasticKernel :: initialize(Material *m)
{
    this->mat = static_cast< LinearElasticMaterial * >( m );
    const auto &t = this->mat->giveTangent();
    for ( int i = 0; i < 6; i++ ) {
        for ( int j = 0; j < 6; j++ ) {
            this->D [ 6 * i + j ] = t(i, j);
        }
    }
}


bool
IsotropicLinearElasticKernel :: accepts(Element &e, std::string &reason) const
{
    // the kernel is registered by class name: a derived material keeping the name would be taken for this one
    if ( typeid( * this->mat ) != typeid( IsotropicLinearElasticMaterial ) ) {
        reason = "class derived from IsotropicLinearElasticMaterial";
        return false;
    }
    if ( typeid( * e.giveCrossSection() ) != typeid( SimpleCrossSection ) ) {
        reason = "cross section other than SimpleCrossSection";
        return false;
    }
    if ( this->mat->giveCastingTime() >= 0. ) {
        reason = "casting time (incremental formulation)";
        return false;
    }
    IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
    for ( int i = 0; i < ir->giveNumberOfIntegrationPoints(); i++ ) {
        if ( ir->getIntegrationPoint(i)->giveMaterialMode() != _3dMat ) {
            reason = "material mode other than 3D";
            return false;
        }
    }
    return !hasStressIndependentStrain(e, reason);
}


bool
IsotropicLinearElasticKernel :: isApplicable(TimeStep * /*tStep*/) const
{
    return !hasStressIndependentStrainField(this->mat->giveDomain() );
}


void
IsotropicLinearElasticKernel :: integrate(int nblocks, const double *grad, const double * /*stateC*/, double *stateT,
                                          double *stress, TimeStep * /*tStep*/, const BatchGroupLanes & /*lanes*/) const
{
    // the total formulation of LinearElasticMaterial::giveRealStressVector_3d (without stress independent strain), in
    // each lane: sigma_i = sum_k D_ik eps_k summed from k = 0
    const int W = BatchLanes;
    for ( int b = 0; b < nblocks; b++ ) {
        const double *eps = grad + 6 * W * b;
        double *sig = stress + 6 * W * b;
        double *st = stateT + T_Size * W * b;
        for ( int i = 0; i < 6; i++ ) {
            double s [ W ] = { };
            for ( int k = 0; k < 6; k++ ) {
                const double d = this->D [ 6 * i + k ];
                for ( int l = 0; l < W; l++ ) {
                    s [ l ] += d * eps [ k * W + l ];
                }
            }
            for ( int l = 0; l < W; l++ ) {
                sig [ i * W + l ] = s [ l ];
            }
        }
        // the 6 strain and 6 stress values of all lanes, block by block
        for ( int k = 0; k < 6 * W; k++ ) {
            st [ T_Strain * W + k ] = eps [ k ];
            st [ T_Stress * W + k ] = sig [ k ];
        }
    }
}


bool
IsotropicLinearElasticKernel :: computeStiffness(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                                 double *Dout, MatResponseMode rmode, TimeStep * /*tStep*/,
                                                 const BatchGroupLanes & /*lanes*/) const
{
    const int W = BatchLanes;
    for ( int b = 0; b < nblocks; b++ ) {
        for ( int i = 0; i < 36; i++ ) {
            for ( int l = 0; l < W; l++ ) {
                Dout [ ( 36 * b + i ) * W + l ] = this->D [ i ];
            }
        }
    }
    // the flag of the material, as the object oriented path takes it (Solid3dLoop::isSymmetric)
    return this->mat->isCharacteristicMtrxSymmetric(rmode);
}


void
IsotropicLinearElasticKernel :: pushToStatus(GaussPoint *gp, const double *stateT, int stride) const
{
    auto status = static_cast< StructuralMaterialStatus * >( this->mat->giveStatus(gp) );
    const Temp< const double >t { stateT, stride };
    FloatArrayF< 6 >strain, stress;
    for ( int k = 0; k < 6; k++ ) {
        strain [ k ] = t.strain(k);
        stress [ k ] = t.stress(k);
    }
    status->letTempStrainVectorBe(strain);
    status->letTempStressVectorBe(stress);
}
} // end namespace oofem
