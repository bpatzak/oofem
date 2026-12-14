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
REGISTER_MaterialKernel(MisesMatPlaneStressKernel, giveMaterialKernelKey("MisesMat", GradientMeasure::PlaneStress).c_str() )


void
MisesMatKernelBase :: initialize(Material *m)
{
    this->mat = static_cast< MisesMat * >( m );
    this->sig0 = this->mat->hasConstantYieldStress() ? this->mat->giveConstantInitialYieldStress() : 0.;
}


bool
MisesMatKernelBase :: acceptsMode(Element &e, MaterialMode mode, const char *modeName, std::string &reason) const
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
        if ( ir->getIntegrationPoint(i)->giveMaterialMode() != mode ) {
            reason = std::string("material mode other than ") + modeName;
            return false;
        }
    }
    return !hasStressIndependentStrain(e, reason);
}


bool
MisesMatKernelBase :: isApplicable(TimeStep * /*tStep*/) const
{
    return !hasStressIndependentStrainField(this->mat->giveDomain() );
}


void
MisesMatKernelBase :: raiseFailure(int code) const
{
    if ( code == MisesMatCore::KappaOutOfRange ) {
        OOFEM_ERROR("kappa outside range of specified hardening law (batched MisesMat)");
    }
    MaterialKernel::raiseFailure(code);
}


void
MisesMatKernelBase :: pullFromStatus(GaussPoint *gp, double *stateC, int stride) const
{
    auto status = static_cast< MisesMatStatus * >( this->mat->giveStatus(gp) );
    const Committed< double >c { stateC, stride };
    const FloatArray &p = status->givePlasticStrain();
    for ( int k = 0; k < 6; k++ ) {
        c.plasticStrain(k) = p [ k ];
    }
    c.kappa() = status->giveCumulativePlasticStrain();
    c.damage() = status->giveDamage();
}


// --- 3D ---

MisesMatKernel :: MisesMatKernel() :
    MisesMatKernelBase({ { "strain", IST_StrainTensor, 6, T_Strain }, { "stress", IST_StressTensor, 6, T_Stress },
                         { "plastic strain", IST_PlasticStrainTensor, 6, T_PlasticStrain },
                         { "kappa", IST_MaxEquivalentStrainLevel, 1, T_Kappa }, { "damage", IST_DamageScalar, 1, T_Damage } })
{ }


void
MisesMatKernel :: initialize(Material *m)
{
    MisesMatKernelBase :: initialize(m);
    // the elastic stiffness of the total formulation (accepts refuses a casting time)
    this->De = this->mat->giveLinearElasticMaterial().giveTangent();
}


bool
MisesMatKernel :: accepts(Element &e, std::string &reason) const
{
    return this->acceptsMode(e, _3dMat, "3D", reason);
}


void
MisesMatKernel :: integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                            TimeStep * /*tStep*/, const BatchGroupLanes &lanes) const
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
            // the state of the IP of lane l in the block
            const Committed< const double >c { sc + l, W };
            const Temp< double >t { st + l, W };
            FloatArrayF< 6 >strain, plasticStrain;
            for ( int k = 0; k < 6; k++ ) {
                strain [ k ] = eps [ k * W + l ];
                plasticStrain [ k ] = c.plasticStrain(k);
            }
            auto r = core.computeReturn3d(strain, plasticStrain, c.kappa(), this->sig0);
            // the lanes not evaluated (padding, inactive elements) are computed but not used: no failure from them
            if ( r.error && lanes.active [ l ] ) {
                this->recordFailure(r.error);
            }
            double omega = core.computeDamage(r.kappa, c.damage() );
            auto s = r.effStress * ( 1 - omega );
            for ( int k = 0; k < 6; k++ ) {
                sig [ k * W + l ] = s [ k ];
                t.strain(k) = strain [ k ];
                t.stress(k) = s [ k ];
                t.effStress(k) = r.effStress [ k ];
                t.plasticStrain(k) = r.plasticStrain [ k ];
                t.trialStressDev(k) = r.trialStressDev [ k ];
            }
            t.trialStressVol() = r.trialStressVol;
            t.kappa() = r.kappa;
            t.damage() = omega;
        }
    }
}


bool
MisesMatKernel :: computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D,
                                   MatResponseMode rmode, TimeStep * /*tStep*/, const BatchGroupLanes &lanes) const
{
    // MisesMat::give3dMaterialStiffnessMatrix, lane by lane
    const int W = BatchLanes;
    const MisesMatCore &core = this->mat->giveCore();
    for ( int b = 0; b < nblocks; b++ ) {
        const double *sc = stateC + C_Size * W * b;
        const double *st = stateT + T_Size * W * b;
        double *d = D + 36 * W * b;
        for ( int l = 0; l < W; l++ ) {
            const Committed< const double >c { sc + l, W };
            const Temp< const double >t { st + l, W };
            FloatArrayF< 6 >trialStressDev, effStress;
            for ( int k = 0; k < 6; k++ ) {
                trialStressDev [ k ] = t.trialStressDev(k);
                effStress [ k ] = t.effStress(k);
            }
            int error = MisesMatCore::Ok;
            auto dt = core.computeTangent3d(rmode, this->De, c.kappa(), t.kappa(), trialStressDev, effStress, t.damage(),
                                            this->sig0, error);
            if ( error && lanes.active [ l ] ) {
                this->recordFailure(error);
            }
            for ( int i = 0; i < 6; i++ ) {
                for ( int j = 0; j < 6; j++ ) {
                    d [ ( 6 * i + j ) * W + l ] = dt(i, j);
                }
            }
        }
    }
    // the flag of the material, as the object oriented path takes it (Solid3dLoop::isSymmetric)
    return this->mat->isCharacteristicMtrxSymmetric(rmode);
}


void
MisesMatKernel :: initTempState(const double *stateC, double *stateT, int stride) const
{
    // as MisesMatStatus::initTempStatus: the temp plastic strain, kappa and damage are the committed ones
    const Committed< const double >c { stateC, stride };
    const Temp< double >t { stateT, stride };
    for ( int k = 0; k < T_Size; k++ ) {
        stateT [ k * stride ] = 0.;
    }
    for ( int k = 0; k < 6; k++ ) {
        t.plasticStrain(k) = c.plasticStrain(k);
    }
    t.kappa() = c.kappa();
    t.damage() = c.damage();
}


void
MisesMatKernel :: pushToStatus(GaussPoint *gp, const double *stateT, int stride) const
{
    auto status = static_cast< MisesMatStatus * >( this->mat->giveStatus(gp) );
    const Temp< const double >t { stateT, stride };
    FloatArrayF< 6 >strain, stress, effStress, plasticStrain, trialStressDev;
    for ( int k = 0; k < 6; k++ ) {
        strain [ k ] = t.strain(k);
        stress [ k ] = t.stress(k);
        effStress [ k ] = t.effStress(k);
        plasticStrain [ k ] = t.plasticStrain(k);
        trialStressDev [ k ] = t.trialStressDev(k);
    }
    status->letTempStrainVectorBe(strain);
    status->letTempStressVectorBe(stress);
    status->letTempEffectiveStressBe(effStress);
    status->letTempPlasticStrainBe(plasticStrain);
    status->letTrialStressDevBe(trialStressDev);
    status->setTrialStressVol(t.trialStressVol() );
    status->setTempCumulativePlasticStrain(t.kappa() );
    status->setTempDamage(t.damage() );
}


void
MisesMatKernel :: commit(const double *stateT, double *stateC, int stride) const
{
    const Temp< const double >t { stateT, stride };
    const Committed< double >c { stateC, stride };
    for ( int k = 0; k < 6; k++ ) {
        c.plasticStrain(k) = t.plasticStrain(k);
    }
    c.kappa() = t.kappa();
    c.damage() = t.damage();
}


// --- plane stress ---

MisesMatPlaneStressKernel :: MisesMatPlaneStressKernel() :
    MisesMatKernelBase({ { "strain", IST_StrainTensor, 3, T_Strain }, { "stress", IST_StressTensor, 3, T_Stress },
                         { "plastic strain", IST_PlasticStrainTensor, 6, T_PlasticStrain },
                         { "kappa", IST_MaxEquivalentStrainLevel, 1, T_Kappa }, { "damage", IST_DamageScalar, 1, T_Damage } })
{ }


void
MisesMatPlaneStressKernel :: initialize(Material *m)
{
    MisesMatKernelBase :: initialize(m);
    // the elastic plane stress stiffness of the total formulation (givePlaneStressStiffMtrx without casting time)
    this->De = this->mat->giveLinearElasticMaterial().giveTangentPlaneStress();
}


bool
MisesMatPlaneStressKernel :: accepts(Element &e, std::string &reason) const
{
    return this->acceptsMode(e, _PlaneStress, "plane stress", reason);
}


void
MisesMatPlaneStressKernel :: integrate(int nblocks, const double *grad, const double *stateC, double *stateT,
                                       double *stress, TimeStep * /*tStep*/, const BatchGroupLanes &lanes) const
{
    // MisesMat::giveRealStressVector_PlaneStress without stress independent strain, lane by lane
    const int W = BatchLanes;
    const MisesMatCore &core = this->mat->giveCore();
    for ( int b = 0; b < nblocks; b++ ) {
        const double *eps = grad + 3 * W * b;
        const double *sc = stateC + C_Size * W * b;
        double *st = stateT + T_Size * W * b;
        double *sig = stress + 3 * W * b;
        for ( int l = 0; l < W; l++ ) {
            const Committed< const double >c { sc + l, W };
            const Temp< double >t { st + l, W };
            FloatArrayF< 3 >strain;
            FloatArrayF< 6 >plasticStrain;
            for ( int k = 0; k < 3; k++ ) {
                strain [ k ] = eps [ k * W + l ];
            }
            for ( int k = 0; k < 6; k++ ) {
                plasticStrain [ k ] = c.plasticStrain(k);
            }
            auto r = core.computeReturnPlaneStress(strain, plasticStrain, c.kappa(), this->sig0);
            // the lanes not evaluated (padding, inactive elements) are computed but not used: no warning or failure
            // from them
            if ( lanes.active [ l ] ) {
                if ( !r.converged ) {
                    // as MisesMat::performPlasticityReturn_PlaneStress (a warning, also from the threads there)
                    OOFEM_WARNING("No convergence of the stress return algorithm in MisesMat :: performPlasticityReturn_PlaneStress\n");
                }
                if ( r.error ) {
                    this->recordFailure(r.error);
                }
            }
            double omega = core.computeDamage(r.kappa, c.damage() );
            auto s = r.effStress * ( 1 - omega );
            for ( int k = 0; k < 3; k++ ) {
                sig [ k * W + l ] = s [ k ];
                t.strain(k) = strain [ k ];
                t.stress(k) = s [ k ];
                t.effStress(k) = r.effStress [ k ];
            }
            for ( int k = 0; k < 6; k++ ) {
                t.plasticStrain(k) = r.plasticStrain [ k ];
            }
            t.kappa() = r.kappa;
            t.damage() = omega;
        }
    }
}


bool
MisesMatPlaneStressKernel :: computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D,
                                              MatResponseMode rmode, TimeStep * /*tStep*/,
                                              const BatchGroupLanes &lanes) const
{
    // MisesMat::givePlaneStressStiffMtrx, lane by lane
    const int W = BatchLanes;
    const MisesMatCore &core = this->mat->giveCore();
    for ( int b = 0; b < nblocks; b++ ) {
        const double *sc = stateC + C_Size * W * b;
        const double *st = stateT + T_Size * W * b;
        double *d = D + 9 * W * b;
        for ( int l = 0; l < W; l++ ) {
            const Committed< const double >c { sc + l, W };
            const Temp< const double >t { st + l, W };
            // the temporary effective stress is read only after a plastic return
            FloatArrayF< 3 >effStress;
            if ( rmode == TangentStiffness && t.kappa() - c.kappa() > 0.0 ) {
                for ( int k = 0; k < 3; k++ ) {
                    effStress [ k ] = t.effStress(k);
                }
            }
            int error = MisesMatCore::Ok;
            auto dt = core.computeTangentPlaneStress(rmode, this->De, c.kappa(), t.kappa(), effStress, t.damage(), error);
            if ( error && lanes.active [ l ] ) {
                this->recordFailure(error);
            }
            for ( int i = 0; i < 3; i++ ) {
                for ( int j = 0; j < 3; j++ ) {
                    d [ ( 3 * i + j ) * W + l ] = dt(i, j);
                }
            }
        }
    }
    // the flag of the material, as the object oriented path takes it (Solid2dLoop::isSymmetric)
    return this->mat->isCharacteristicMtrxSymmetric(rmode);
}


void
MisesMatPlaneStressKernel :: initTempState(const double *stateC, double *stateT, int stride) const
{
    // as MisesMatStatus::initTempStatus: the temp plastic strain, kappa and damage are the committed ones
    const Committed< const double >c { stateC, stride };
    const Temp< double >t { stateT, stride };
    for ( int k = 0; k < T_Size; k++ ) {
        stateT [ k * stride ] = 0.;
    }
    for ( int k = 0; k < 6; k++ ) {
        t.plasticStrain(k) = c.plasticStrain(k);
    }
    t.kappa() = c.kappa();
    t.damage() = c.damage();
}


void
MisesMatPlaneStressKernel :: pushToStatus(GaussPoint *gp, const double *stateT, int stride) const
{
    // the temp values MisesMat::giveRealStressVector_PlaneStress sets
    auto status = static_cast< MisesMatStatus * >( this->mat->giveStatus(gp) );
    const Temp< const double >t { stateT, stride };
    FloatArrayF< 3 >strain, stress, effStress;
    FloatArrayF< 6 >plasticStrain;
    for ( int k = 0; k < 3; k++ ) {
        strain [ k ] = t.strain(k);
        stress [ k ] = t.stress(k);
        effStress [ k ] = t.effStress(k);
    }
    for ( int k = 0; k < 6; k++ ) {
        plasticStrain [ k ] = t.plasticStrain(k);
    }
    status->letTempStrainVectorBe(strain);
    status->letTempStressVectorBe(stress);
    status->letTempEffectiveStressBe(effStress);
    status->letTempPlasticStrainBe(plasticStrain);
    status->setTempCumulativePlasticStrain(t.kappa() );
    status->setTempDamage(t.damage() );
}


void
MisesMatPlaneStressKernel :: commit(const double *stateT, double *stateC, int stride) const
{
    const Temp< const double >t { stateT, stride };
    const Committed< double >c { stateC, stride };
    for ( int k = 0; k < 6; k++ ) {
        c.plasticStrain(k) = t.plasticStrain(k);
    }
    c.kappa() = t.kappa();
    c.damage() = t.damage();
}
} // end namespace oofem
