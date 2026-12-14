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

#include "sm/Batch/misesmatkernel.h"
#include "sm/Batch/smbatchutil.h"
#include "sm/Materials/misesmat.h"
#include "sm/CrossSections/simplecrosssection.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarrayf.h"
#include "classfactory.h"

#include <typeinfo>

namespace oofem {
REGISTER_MaterialKernel(MisesMatKernel, "MisesMat")

MisesMatKernel :: MisesMatKernel() :
    variables { { "strain", IST_StrainTensor, 6, T_Strain }, { "stress", IST_StressTensor, 6, T_Stress },
                { "plastic strain", IST_PlasticStrainTensor, 6, T_PlasticStrain },
                { "kappa", IST_MaxEquivalentStrainLevel, 1, T_Kappa }, { "damage", IST_DamageScalar, 1, T_Damage } }
{ }


void
MisesMatKernel :: initialize(Material *m)
{
    this->mat = static_cast< MisesMat * >( m );
    // the elastic stiffness of the total formulation (accepts refuses a casting time)
    this->De = this->mat->giveLinearElasticMaterial().giveTangent();
    this->sig0 = this->mat->hasConstantYieldStress() ? this->mat->giveConstantInitialYieldStress() : 0.;
}


bool
MisesMatKernel :: accepts(Element &e, std::string &reason) const
{
    // the kernel is registered by class name: a derived material keeping the name would be taken for this one
    if ( typeid( * this->mat ) != typeid( MisesMat ) ) {
        reason = "class derived from MisesMat";
        return false;
    }
    if ( typeid( * e.giveCrossSection() ) != typeid( SimpleCrossSection ) ) {
        reason = "cross section other than SimpleCrossSection";
        return false;
    }
    if ( this->mat->giveLinearElasticMaterial().giveCastingTime() >= 0. ) {
        reason = "casting time (incremental formulation)";
        return false;
    }
    if ( !this->mat->hasConstantYieldStress() ) {
        reason = "sig0 given as an expression or a function (may depend on time and temperature)";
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
MisesMatKernel :: isApplicable(TimeStep * /*tStep*/) const
{
    return !hasStressIndependentStrainField(this->mat->giveDomain() );
}


void
MisesMatKernel :: raiseFailure(int code) const
{
    if ( code == MisesMatCore::KappaOutOfRange ) {
        OOFEM_ERROR("kappa outside range of specified hardening law (batched MisesMat)");
    }
    MaterialKernel::raiseFailure(code);
}


void
MisesMatKernel :: integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                            TimeStep * /*tStep*/, const BatchGroupLanes & /*lanes*/) const
{
    // MisesMat::giveRealStressVector_3d without stress independent strain, lane by lane
    const int W = BatchLanes;
    const MisesMatCore &core = this->mat->giveCore();
    for ( int b = 0; b < nblocks; b++ ) {
        const double *eps = grad + 6 * W * b;
        const double *sc = stateC + C_Size * W * b;
        double *st = stateT + T_Size * W * b;
        double *sig = stress + 6 * W * b;
        for ( int l = 0; l < W; l++ ) {
            FloatArrayF< 6 >strain, plasticStrain;
            for ( int k = 0; k < 6; k++ ) {
                strain [ k ] = eps [ k * W + l ];
                plasticStrain [ k ] = sc [ ( C_PlasticStrain + k ) * W + l ];
            }
            auto r = core.computeReturn3d(strain, plasticStrain, sc [ C_Kappa * W + l ], this->sig0);
            if ( r.error ) {
                this->recordFailure(r.error);
            }
            double omega = core.computeDamage(r.kappa, sc [ C_Damage * W + l ]);
            auto s = r.effStress * ( 1 - omega );
            for ( int k = 0; k < 6; k++ ) {
                sig [ k * W + l ] = s [ k ];
                st [ ( T_Strain + k ) * W + l ] = strain [ k ];
                st [ ( T_Stress + k ) * W + l ] = s [ k ];
                st [ ( T_EffStress + k ) * W + l ] = r.effStress [ k ];
                st [ ( T_PlasticStrain + k ) * W + l ] = r.plasticStrain [ k ];
                st [ ( T_TrialStressDev + k ) * W + l ] = r.trialStressDev [ k ];
            }
            st [ T_TrialStressVol * W + l ] = r.trialStressVol;
            st [ T_Kappa * W + l ] = r.kappa;
            st [ T_Damage * W + l ] = omega;
        }
    }
}


bool
MisesMatKernel :: computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D,
                                   MatResponseMode rmode, TimeStep * /*tStep*/, const BatchGroupLanes & /*lanes*/) const
{
    // MisesMat::give3dMaterialStiffnessMatrix, lane by lane
    const int W = BatchLanes;
    const MisesMatCore &core = this->mat->giveCore();
    for ( int b = 0; b < nblocks; b++ ) {
        const double *sc = stateC + C_Size * W * b;
        const double *st = stateT + T_Size * W * b;
        double *d = D + 36 * W * b;
        for ( int l = 0; l < W; l++ ) {
            FloatArrayF< 6 >trialStressDev, effStress;
            for ( int k = 0; k < 6; k++ ) {
                trialStressDev [ k ] = st [ ( T_TrialStressDev + k ) * W + l ];
                effStress [ k ] = st [ ( T_EffStress + k ) * W + l ];
            }
            int error = MisesMatCore::Ok;
            auto t = core.computeTangent3d(rmode, this->De, sc [ C_Kappa * W + l ], st [ T_Kappa * W + l ], trialStressDev,
                                           effStress, st [ T_Damage * W + l ], this->sig0, error);
            if ( error ) {
                this->recordFailure(error);
            }
            for ( int i = 0; i < 6; i++ ) {
                for ( int j = 0; j < 6; j++ ) {
                    d [ ( 6 * i + j ) * W + l ] = t(i, j);
                }
            }
        }
    }
    // the flag of the material, as the object oriented path takes it (Solid3dLoop::isSymmetric)
    return this->mat->isCharacteristicMtrxSymmetric(rmode);
}


void
MisesMatKernel :: pullFromStatus(GaussPoint *gp, double *stateC, int stride) const
{
    auto status = static_cast< MisesMatStatus * >( this->mat->giveStatus(gp) );
    const FloatArray &p = status->givePlasticStrain();
    for ( int k = 0; k < 6; k++ ) {
        stateC [ ( C_PlasticStrain + k ) * stride ] = p [ k ];
    }
    stateC [ C_Kappa * stride ] = status->giveCumulativePlasticStrain();
    stateC [ C_Damage * stride ] = status->giveDamage();
}


void
MisesMatKernel :: initTempState(const double *stateC, double *stateT, int stride) const
{
    // as MisesMatStatus::initTempStatus: the temp plastic strain, kappa and damage are the committed ones
    for ( int k = 0; k < T_Size; k++ ) {
        stateT [ k * stride ] = 0.;
    }
    for ( int k = 0; k < 6; k++ ) {
        stateT [ ( T_PlasticStrain + k ) * stride ] = stateC [ ( C_PlasticStrain + k ) * stride ];
    }
    stateT [ T_Kappa * stride ] = stateC [ C_Kappa * stride ];
    stateT [ T_Damage * stride ] = stateC [ C_Damage * stride ];
}


void
MisesMatKernel :: pushToStatus(GaussPoint *gp, const double *stateT, int stride) const
{
    auto status = static_cast< MisesMatStatus * >( this->mat->giveStatus(gp) );
    FloatArrayF< 6 >strain, stress, effStress, plasticStrain, trialStressDev;
    for ( int k = 0; k < 6; k++ ) {
        strain [ k ] = stateT [ ( T_Strain + k ) * stride ];
        stress [ k ] = stateT [ ( T_Stress + k ) * stride ];
        effStress [ k ] = stateT [ ( T_EffStress + k ) * stride ];
        plasticStrain [ k ] = stateT [ ( T_PlasticStrain + k ) * stride ];
        trialStressDev [ k ] = stateT [ ( T_TrialStressDev + k ) * stride ];
    }
    status->letTempStrainVectorBe(strain);
    status->letTempStressVectorBe(stress);
    status->letTempEffectiveStressBe(effStress);
    status->letTempPlasticStrainBe(plasticStrain);
    status->letTrialStressDevBe(trialStressDev);
    status->setTrialStressVol(stateT [ T_TrialStressVol * stride ]);
    status->setTempCumulativePlasticStrain(stateT [ T_Kappa * stride ]);
    status->setTempDamage(stateT [ T_Damage * stride ]);
}


void
MisesMatKernel :: commit(const double *stateT, double *stateC, int stride) const
{
    for ( int k = 0; k < 6; k++ ) {
        stateC [ ( C_PlasticStrain + k ) * stride ] = stateT [ ( T_PlasticStrain + k ) * stride ];
    }
    stateC [ C_Kappa * stride ] = stateT [ T_Kappa * stride ];
    stateC [ C_Damage * stride ] = stateT [ T_Damage * stride ];
}
} // end namespace oofem
