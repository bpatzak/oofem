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

#include "misesmat.h"
#include "sm/Materials/isolinearelasticmaterial.h"
#include "gausspoint.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "function.h"
#include "intarray.h"
#include "mathfem.h"
#include "contextioerr.h"
#include "datastream.h"
#include "classfactory.h"
#include "fieldmanager.h"
#include "sm/Elements/structuralelement.h"
#include "engngm.h"

namespace oofem {
REGISTER_Material(MisesMat);


MisesMat::MisesMat(int n, Domain *d) : StructuralMaterial(n, d),
    linearElasticMaterial(n, d)
{}


void
MisesMat::initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    StructuralMaterial::initializeFrom(ir);
    linearElasticMaterial.initializeFrom(ir); // takes care of elastic constants

    G = linearElasticMaterial.giveShearModulus();
    K = linearElasticMaterial.giveBulkModulus();


    hType = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, hType, _IFT_MisesMat_htype); //hardening type

    if ( hType == 0 ) {
        IR_GIVE_FIELD(ir, sig0, _IFT_MisesMat_sig0); // uniaxial yield stress
        H = 0.;
        IR_GIVE_OPTIONAL_FIELD(ir, H, _IFT_MisesMat_h); // hardening modulus
    } else if ( hType == 1 ) {     //user defined hardening function
        IR_GIVE_FIELD(ir, h_eps, _IFT_MisesMat_h_eps);
        IR_GIVE_FIELD(ir, h_function_eps, _IFT_MisesMat_h_function_eps);

        if ( h_eps.at(1) != 0. ) {
            throw ValueInputException(ir, _IFT_MisesMat_h_eps, "The first entry in h_eps must be 0.");
        }

        if ( h_eps.giveSize() != h_function_eps.giveSize() ) {
            throw ValueInputException(ir, _IFT_MisesMat_h_function_eps, "the size of 'h_eps' and 'h(eps)' must be the same");
        }
    } else {
        throw ValueInputException(ir, _IFT_MisesMat_htype, "Unknown htype. Should be either 0 or 1.\n");
    }

    omega_crit = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, omega_crit, _IFT_MisesMat_omega_crit); // critical damage

    a = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, a, _IFT_MisesMat_a); // exponent in damage law

    yieldTol = 1.e-6;
    IR_GIVE_OPTIONAL_FIELD(ir, yieldTol, _IFT_MisesMat_yieldTol); // tolerance in the yield condition

    core.E = linearElasticMaterial.giveYoungsModulus();
    core.nu = linearElasticMaterial.givePoissonsRatio();
    core.G = G;
    core.K = K;
    core.H = H;
    core.hType = hType;
    core.hEps = h_eps;
    core.hSig = h_function_eps;
    core.omegaCrit = omega_crit;
    core.a = a;
    core.yieldTol = yieldTol;
}


void
MisesMat::raiseCoreError(int error) const
{
    if ( error == MisesMatCore::KappaOutOfRange ) {
        OOFEM_ERROR("kappa outside range of specified hardening law");
    }
}

// creates a new material status  corresponding to this class
std::unique_ptr<MaterialStatus> 
MisesMat::CreateStatus(GaussPoint *gp) const
{
    return std::make_unique<MisesMatStatus>(gp);
}

FloatArrayF< 1 >
MisesMat::giveRealStressVector_1d(const FloatArrayF< 1 > &totalStrain,
                                  GaussPoint *gp,
                                  TimeStep *tStep) const
{
    /// @note: One should obtain the same answer using the iterations in the default implementation (this is verified for this model).
#if 1
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );

    // subtract stress independent part
    FloatArray strainR;
    this->giveStressDependentPartOfStrainVector(strainR, gp, totalStrain, tStep, VM_Total);
    this->performPlasticityReturn(strainR, gp, tStep);
    double omega = computeDamage(gp, tStep);
    FloatArrayF< 6 >stress = status->giveTempEffectiveStress() * ( 1 - omega );

    // Compute the other components of the strain:
    double E = linearElasticMaterial.give('E', gp), nu = linearElasticMaterial.give('n', gp);

    auto strain = status->getTempPlasticStrain();
    strain [ 0 ] = totalStrain [ 0 ];
    strain [ 1 ] -= nu / E * status->giveTempEffectiveStress() [ 0 ];
    strain [ 2 ] -= nu / E * status->giveTempEffectiveStress() [ 0 ];

    status->letTempStrainVectorBe(strain);
    status->setTempDamage(omega);
    status->letTempStressVectorBe(stress);
    return stress [ 0 ];

#else
    return StructuralMaterial::giveRealStressVector_1d(totalStrain, gp, tStep);

#endif
}


FloatArrayF< 3 >
MisesMat::giveRealStressVector_PlaneStress(const FloatArrayF< 3 > &totalStrain,
                                           GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    // initialization
    const_cast< MisesMat * >( this )->initTempStatus(gp);
    // subtract the stress independent part (e.g. thermal strain), as in 3D
    FloatArray strainR;
    this->giveStressDependentPartOfStrainVector(strainR, gp, totalStrain, tStep, VM_Total);
    this->performPlasticityReturn_PlaneStress(FloatArrayF< 3 >(strainR), gp, tStep);
    double omega = computeDamage(gp, tStep);
    FloatArrayF< 3 >stress = status->giveTempEffectiveStress() * ( 1 - omega );
    status->setTempDamage(omega);
    status->letTempStrainVectorBe(totalStrain);
    status->letTempStressVectorBe(stress);
    return stress;
}


FloatArrayF< 6 >
MisesMat::giveRealStressVector_3d(const FloatArrayF< 6 > &strain, GaussPoint *gp,
                                  TimeStep *tStep) const
{
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    // subtract stress independent part
    FloatArray strainR(6);
    this->giveStressDependentPartOfStrainVector(strainR, gp, strain, tStep, VM_Total);

    this->performPlasticityReturn(strainR, gp, tStep);
    double omega = computeDamage(gp, tStep);
    auto stress = status->giveTempEffectiveStress() * ( 1 - omega );
    status->setTempDamage(omega);
    status->letTempStrainVectorBe(strain);
    status->letTempStressVectorBe(stress);
    return stress;
}


void
MisesMat::performPlasticityReturn(const FloatArray &totalStrain, GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    double kappa;
    FloatArray plStrain;
    FloatArray fullStress;
    // get the initial plastic strain and initial kappa from the status
    plStrain = status->givePlasticStrain();
    kappa = status->giveCumulativePlasticStrain();

    double dKappa = 0.;
    // === radial return algorithm ===
    if ( totalStrain.giveSize() == 1 ) {
        double E = linearElasticMaterial.give('E', gp);
        /*trial stress*/
        fullStress.resize(6);
        fullStress.at(1) = E * ( totalStrain.at(1) - plStrain.at(1) );
        double trialS = fabs(fullStress.at(1) );
        /*yield function*/
        double yieldValue = trialS - computeYieldStress(kappa, gp, tStep);
        // === radial return algorithm ===
        if ( yieldValue > 0 ) {
            if ( hType == 0 ) {
                dKappa = yieldValue / ( computeYieldStressPrime(kappa) + E );
            }
            if ( hType == 1 ) {
                dKappa += yieldValue / ( computeYieldStressPrime(kappa) + E );
                yieldValue = trialS - checkYieldStress(dKappa, kappa, gp, tStep);
                yieldValue -= E * dKappa;
                if ( yieldValue > 1.e-10 ) {
                    dKappa += yieldValue / ( computeYieldStressPrime(kappa + dKappa) + E );
                }
            }

            kappa += dKappa;
            plStrain.at(1) += dKappa * signum(fullStress.at(1) );
            plStrain.at(2) -= 0.5 * dKappa * signum(fullStress.at(1) );
            plStrain.at(3) -= 0.5 * dKappa * signum(fullStress.at(1) );
            fullStress.at(1) -= dKappa * E * signum(fullStress.at(1) );
        }
    } else {
        double sig0 = hType == 0 ? this->giveS(gp, tStep) : 0.;
        auto r = core.computeReturn3d(FloatArrayF< 6 >(totalStrain), FloatArrayF< 6 >(plStrain), kappa, sig0);
        raiseCoreError(r.error);
        // store the deviatoric and trial stress (reused by algorithmic stiffness)
        status->letTrialStressDevBe(r.trialStressDev);
        status->setTrialStressVol(r.trialStressVol);
        fullStress = r.effStress;
        plStrain = r.plasticStrain;
        kappa = r.kappa;
    }

    // store the effective stress in status
    status->letTempEffectiveStressBe(fullStress);
    // store the plastic strain and cumulative plastic strain
    status->letTempPlasticStrainBe(plStrain);
    status->setTempCumulativePlasticStrain(kappa);
}

void
MisesMat::performPlasticityReturn_PlaneStress(const FloatArrayF< 3 > &totalStrain, GaussPoint *gp, TimeStep *tStep) const
{
    MisesMatStatus *status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    double sig0 = hType == 0 ? this->giveS(gp, tStep) : 0.;
    auto r = core.computeReturnPlaneStress(totalStrain, FloatArrayF< 6 >(status->givePlasticStrain() ),
                                           status->giveCumulativePlasticStrain(), sig0);
    if ( !r.converged ) {
        OOFEM_WARNING("No convergence of the stress return algorithm in MisesMat :: performPlasticityReturn_PlaneStress\n");
    }
    raiseCoreError(r.error);

    // storing into the status
    status->letTempPlasticStrainBe(r.plasticStrain);
    status->setTempCumulativePlasticStrain(r.kappa);
    status->letTempEffectiveStressBe(r.effStress);
}


double
MisesMat::checkYieldStress(double &dKappa, double kappa, GaussPoint *gp, TimeStep *tStep) const
{
    double yieldStress = 0.;
    if ( hType == 1 ) {
        if ( kappa + dKappa > h_eps.at(h_eps.giveSize() ) ) {
            OOFEM_ERROR("kappa outside range of specified hardening law/n");
        }

        for ( int i = 1; i < h_eps.giveSize(); i++ ) {
            if ( kappa + dKappa >= h_eps.at(i) && kappa + dKappa < h_eps.at(i + 1) && kappa < h_eps.at(i) ) {
                yieldStress = h_function_eps.at(i);
                dKappa = h_eps.at(i) - kappa;
                return yieldStress;
            } else if ( kappa >= h_eps.at(i) && kappa < h_eps.at(i + 1) && kappa + dKappa >= h_eps.at(i) && kappa + dKappa < h_eps.at(i + 1) ) {
                yieldStress = h_function_eps.at(i) + ( kappa + dKappa - h_eps.at(i) ) / ( h_eps.at(i + 1) - h_eps.at(i) ) * ( h_function_eps.at(i + 1) - h_function_eps.at(i) );
                return yieldStress;
            }
        }
    } else {
        OOFEM_ERROR("MisesMat: Should not check yield stress for htype = 0\n");
    }
    return yieldStress;
}

double
MisesMat::computeYieldStress(double kappa, GaussPoint *gp, TimeStep *tStep) const
{
    int error = MisesMatCore::Ok;
    double sig0 = hType == 0 ? this->giveS(gp, tStep) : 0.;
    double yieldStress = core.computeYieldStress(kappa, sig0, error);
    raiseCoreError(error);
    return yieldStress;
}


double
MisesMat::computeYieldStressPrime(double kappa) const
{
    int error = MisesMatCore::Ok;
    double yieldStressPrime = core.computeYieldStressPrime(kappa, error);
    raiseCoreError(error);
    return yieldStressPrime;
}



double
MisesMat::computeDamageParam(double tempKappa) const
{
    return core.computeDamageParam(tempKappa);
}

double
MisesMat::computeDamageParamPrime(double tempKappa) const
{
    return core.computeDamageParamPrime(tempKappa);
}


double
MisesMat::computeDamage(GaussPoint *gp,  TimeStep *tStep) const
{
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    double dam = status->giveDamage();
    double tempKappa = computeCumPlastStrain(gp, tStep);
    double tempDam = computeDamageParam(tempKappa);
    if ( dam > tempDam ) {
        tempDam = dam;
    }

    return tempDam;
}


double MisesMat::computeCumPlastStrain(GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    return status->giveTempCumulativePlasticStrain();
}



// returns the consistent (algorithmic) tangent stiffness matrix
FloatMatrixF< 6, 6 >
MisesMat::give3dMaterialStiffnessMatrix(MatResponseMode mode,
                                        GaussPoint *gp,
                                        TimeStep *tStep) const
{
    auto de = this->linearElasticMaterial.give3dMaterialStiffnessMatrix(mode, gp, tStep);
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    double kappa = status->giveCumulativePlasticStrain();
    double tempKappa = status->giveTempCumulativePlasticStrain();
    // the trial and effective stresses are defined (and read) only after a plastic return
    FloatArrayF< 6 >trialStressDev, effStress;
    double sig0 = 0.;
    if ( mode == TangentStiffness && tempKappa - kappa > 0.0 ) {
        trialStressDev = status->giveTrialStressDev();
        effStress = status->giveTempEffectiveStress();
        sig0 = hType == 0 ? this->giveS(gp, tStep) : 0.;
    }
    int error = MisesMatCore::Ok;
    auto d = core.computeTangent3d(mode, de, kappa, tempKappa, trialStressDev, effStress, status->giveTempDamage(), sig0, error);
    raiseCoreError(error);
    return d;
}


FloatMatrixF< 3, 3 >
MisesMat::givePlaneStressStiffMtrx(MatResponseMode mmode, GaussPoint *gp, TimeStep *tStep) const
{
    auto status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    auto de = linearElasticMaterial.givePlaneStressStiffMtrx(mmode, gp, tStep);
    double kappa = status->giveCumulativePlasticStrain();
    double tempKappa = status->giveTempCumulativePlasticStrain();
    // the temporary effective stress is read only after a plastic return
    FloatArrayF< 3 >effStress;
    if ( mmode == TangentStiffness && tempKappa - kappa > 0.0 ) {
        effStress = status->giveTempEffectiveStress();
    }
    int error = MisesMatCore::Ok;
    auto d = core.computeTangentPlaneStress(mmode, de, kappa, tempKappa, effStress, status->giveTempDamage(), error);
    raiseCoreError(error);
    return d;
}


FloatMatrixF< 1, 1 >
MisesMat::give1dStressStiffMtrx(MatResponseMode mode,
                                GaussPoint *gp,
                                TimeStep *tStep) const
{
    MisesMatStatus *status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    double kappa = status->giveCumulativePlasticStrain();
    // increment of cumulative plastic strain as an indicator of plastic loading
    double tempKappa = status->giveTempCumulativePlasticStrain();
    double omega = status->giveTempDamage();
    auto elastic = this->linearElasticMaterial.give1dStressStiffMtrx(mode, gp, tStep);
    double E = elastic.at(1, 1);
    // the elastic mode is undamaged, the secant mode damaged (as in 3D and plane stress)
    if ( mode == ElasticStiffness ) {
        return elastic;
    }
    if ( mode != TangentStiffness ) {
        return elastic * ( 1 - omega );
    }

    if ( tempKappa <= kappa ) { // elastic loading - elastic stiffness plays the role of tangent stiffness
        return elastic * ( 1 - omega );
    }

    // === plastic loading ===
    const FloatArray &stressVector = status->giveTempEffectiveStress();
    double stress = stressVector.at(1);
    return {
               ( 1 - omega ) * E * computeYieldStressPrime(kappa) / ( E + computeYieldStressPrime(kappa) ) - computeDamageParamPrime(tempKappa) * E / ( E + computeYieldStressPrime(kappa) ) * stress * signum(stress)
    };
}

#ifdef __OOFEG
#endif

int
MisesMat::giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep)
{
    MisesMatStatus *status = static_cast< MisesMatStatus * >( this->giveStatus(gp) );
    if ( type == IST_PlasticStrainTensor ) {
        answer = status->givePlasDef();
        return 1;
    } else if ( type == IST_MaxEquivalentStrainLevel ) {
        answer.resize(1);
        answer.at(1) = status->giveCumulativePlasticStrain();
        return 1;
    } else if ( ( type == IST_DamageScalar ) || ( type == IST_DamageTensor ) ) {
        answer.resize(1);
        answer.at(1) = status->giveDamage();
        return 1;
    } else if ( type == IST_YieldStrength ) {
        answer.resize(1);
        answer.at(1) = this->giveS(gp, tStep);
        return 1;
    } else {
        return StructuralMaterial::giveIPValue(answer, gp, type, tStep);
    }
}

//=============================================================================

MisesMatStatus::MisesMatStatus(GaussPoint *g) :
    StructuralMaterialStatus(g), plasticStrain(6), tempPlasticStrain(), trialStressD()
{
    stressVector.resize(6);
    strainVector.resize(6);
    effStress.resize(6);
    tempEffStress.resize(6);
}


void
MisesMatStatus::printOutputAt(FILE *file, TimeStep *tStep) const
{
    StructuralMaterialStatus::printOutputAt(file, tStep);

    fprintf(file, "              plastic  ");
    for ( auto &val : this->plasticStrain ) {
        fprintf(file, "%.4e ", val);
    }
    fprintf(file, "\n");

    fprintf(file, "status { ");
    // print damage
    fprintf(file, "damage %.4e", tempDamage);
    // print the cumulative plastic strain
    fprintf(file, ", kappa ");
    fprintf(file, " %.4e", kappa);

    fprintf(file, "}\n");

    fprintf(file, "}\n");
}


// initializes temporary variables based on their values at the previous equlibrium state
void MisesMatStatus::initTempStatus()
{
    StructuralMaterialStatus::initTempStatus();

    tempDamage = damage;
    tempPlasticStrain = plasticStrain;
    tempKappa = kappa;
    trialStressD.clear(); // to indicate that it is not defined yet
}


// updates internal variables when equilibrium is reached
void
MisesMatStatus::updateYourself(TimeStep *tStep)
{
    StructuralMaterialStatus::updateYourself(tStep);

    plasticStrain = tempPlasticStrain;
    kappa = tempKappa;
    damage = tempDamage;
    trialStressD.clear(); // to indicate that it is not defined any more
}


double
MisesMat::giveS(GaussPoint *gp, TimeStep *tStep) const
{
    // a constant without the argument map of eval and the temperature lookups (evaluated per integration point)
    if ( sig0.isConstant() ) {
        return sig0.giveConstantValue();
    }
    return sig0.eval({ { "te", giveTemperature(gp, tStep) }, { "t", tStep->giveIntrinsicTime() } }, this->giveDomain(), gp, giveTemperature(gp, tStep) );
}

double MisesMat::giveTemperature(GaussPoint *gp, TimeStep *tStep) const
{
    FieldManager *fm = this->domain->giveEngngModel()->giveContext()->giveFieldManager();
    FieldPtr tf;
    int err;
    if ( ( tf = fm->giveField(FT_Temperature) ) ) {
        // temperature field registered
        FloatArray answer;
        Coordinates gcoords;
        static_cast< StructuralElement * >( gp->giveElement() )->computeGlobalCoordinates(gcoords, gp->giveNaturalCoordinates() );
        if ( ( err = tf->evaluateAt(answer, gcoords, VM_Total, tStep) ) ) {
            OOFEM_ERROR("tf->evaluateAt failed, element %d, error code %d", gp->giveElement()->giveNumber(), err);
        }
        return answer.at(1);
    }
    return 0.;
}


void
MisesMatStatus::saveContext(DataStream &stream, ContextMode mode)
{
    StructuralMaterialStatus::saveContext(stream, mode);

    contextIOResultType iores;
    if ( ( iores = plasticStrain.storeYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }

    if ( !stream.write(kappa) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.write(damage) ) {
        THROW_CIOERR(CIO_IOERR);
    }
}


void
MisesMatStatus::restoreContext(DataStream &stream, ContextMode mode)
{
    StructuralMaterialStatus::restoreContext(stream, mode);

    contextIOResultType iores;
    if ( ( iores = plasticStrain.restoreYourself(stream) ) != CIO_OK ) {
        THROW_CIOERR(iores);
    }

    if ( !stream.read(kappa) ) {
        THROW_CIOERR(CIO_IOERR);
    }

    if ( !stream.read(damage) ) {
        THROW_CIOERR(CIO_IOERR);
    }
}
} // end namespace oofem
