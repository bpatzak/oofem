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
    variables { { "strain", IST_StrainTensor, 6, 0 }, { "stress", IST_StressTensor, 6, 6 } }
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
IsotropicLinearElasticKernel :: integrate(int nip, const double *grad, const double * /*stateC*/, double *stateT, double *stress,
                                          TimeStep * /*tStep*/) const
{
    // the total formulation of LinearElasticMaterial::giveRealStressVector_3d (without stress independent strain)
    for ( int ip = 0; ip < nip; ip++ ) {
        const double *eps = grad + 6 * ip;
        double *sig = stress + 6 * ip;
        for ( int i = 0; i < 6; i++ ) {
            double s = 0.;
            for ( int k = 0; k < 6; k++ ) {
                s += this->D [ 6 * i + k ] * eps [ k ];
            }
            sig [ i ] = s;
        }
        double *st = stateT + 12 * ip;
        for ( int i = 0; i < 6; i++ ) {
            st [ i ] = eps [ i ];
            st [ 6 + i ] = sig [ i ];
        }
    }
}


bool
IsotropicLinearElasticKernel :: computeStiffness(int nip, const double * /*stateC*/, const double * /*stateT*/, double *Dout,
                                                 MatResponseMode /*rmode*/, TimeStep * /*tStep*/) const
{
    for ( int ip = 0; ip < nip; ip++ ) {
        for ( int i = 0; i < 36; i++ ) {
            Dout [ 36 * ip + i ] = this->D [ i ];
        }
    }
    return true;
}


void
IsotropicLinearElasticKernel :: pushToStatus(GaussPoint *gp, const double *stateT) const
{
    auto status = static_cast< StructuralMaterialStatus * >( this->mat->giveStatus(gp) );
    status->letTempStrainVectorBe(FloatArrayF< 6 > { stateT [ 0 ], stateT [ 1 ], stateT [ 2 ], stateT [ 3 ], stateT [ 4 ], stateT [ 5 ] });
    status->letTempStressVectorBe(FloatArrayF< 6 > { stateT [ 6 ], stateT [ 7 ], stateT [ 8 ], stateT [ 9 ], stateT [ 10 ], stateT [ 11 ] });
}
} // end namespace oofem
