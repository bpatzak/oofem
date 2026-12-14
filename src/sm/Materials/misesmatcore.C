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

#include "sm/Materials/misesmatcore.h"
#include "sm/Materials/structuralmaterial.h"

#include <cmath>

namespace oofem {
// The arithmetic below reproduces the former MisesMat methods operation by operation, so
// that results stay bitwise unchanged (default build, without __LAPACK_MODULE or _USE_EIGEN);
// keep the order of operations when editing.

double
MisesMatCore::computeYieldStress(double kappa, double sig0, int &error) const
{
    if ( hType == 0 ) {
        return sig0 + this->H * kappa;
    }
    if ( kappa > hEps.at(hEps.giveSize() ) ) {
        error = KappaOutOfRange;
        return 0.;
    }
    for ( int i = 1; i < hEps.giveSize(); i++ ) {
        if ( kappa >= hEps.at(i) && kappa < hEps.at(i + 1) ) {
            return hSig.at(i) + ( kappa - hEps.at(i) ) / ( hEps.at(i + 1) - hEps.at(i) ) * ( hSig.at(i + 1) - hSig.at(i) );
        }
    }
    return 0.;
}


double
MisesMatCore::computeYieldStressPrime(double kappa, int &error) const
{
    if ( hType == 0 ) {
        return this->H;
    }
    if ( kappa > hEps.at(hEps.giveSize() ) ) {
        error = KappaOutOfRange;
        return 0.;
    }
    for ( int i = 1; i < hEps.giveSize(); i++ ) {
        if ( kappa >= hEps.at(i) && kappa < hEps.at(i + 1) ) {
            return ( hSig.at(i + 1) - hSig.at(i) ) / ( hEps.at(i + 1) - hEps.at(i) );
        }
    }
    return 0.;
}


int
MisesMatCore::giveHardeningSegment(double kappa) const
{
    for ( int i = 1; i < hEps.giveSize(); i++ ) {
        if ( kappa >= hEps.at(i) && kappa < hEps.at(i + 1) ) {
            return i;
        }
    }
    return 0;
}


double
MisesMatCore::computeMultilinearReturn(double kappa, double q, int &error) const
{
    int first = giveHardeningSegment(kappa);
    if ( first == 0 ) {
        error = KappaOutOfRange;
        return 0.;
    }
    // in the segment of kappa, the closed form of the linear hardening
    double dKappa = ( q - computeYieldStress(kappa, 0., error) ) / ( computeYieldStressPrime(kappa, error) + 3. * G );
    if ( kappa + dKappa < hEps.at(first + 1) ) {
        return dKappa;
    }
    // beyond: in segment i, sigma_y = hSig(i) + slope (kappa + dKappa - hEps(i))
    for ( int i = first + 1; i < hEps.giveSize(); i++ ) {
        double slope = ( hSig.at(i + 1) - hSig.at(i) ) / ( hEps.at(i + 1) - hEps.at(i) );
        dKappa = ( q - hSig.at(i) - slope * ( kappa - hEps.at(i) ) ) / ( 3. * G + slope );
        if ( kappa + dKappa < hEps.at(i + 1) ) {
            return dKappa;
        }
    }
    error = KappaOutOfRange;
    return 0.;
}


double
MisesMatCore::computeDamageParam(double kappa) const
{
    if ( kappa > 0. ) {
        return omegaCrit * ( 1.0 - std::exp(-a * kappa) );
    } else {
        return 0.;
    }
}


double
MisesMatCore::computeDamageParamPrime(double kappa) const
{
    if ( kappa >= 0. ) {
        return omegaCrit * a * std::exp(-a * kappa);
    } else {
        return 0.;
    }
}


double
MisesMatCore::computeDamage(double tempKappa, double damage) const
{
    double tempDamage = computeDamageParam(tempKappa);
    return damage > tempDamage ? damage : tempDamage;
}


MisesMatCore::Return3d
MisesMatCore::computeReturn3d(const FloatArrayF< 6 > &strain, const FloatArrayF< 6 > &plasticStrain,
                              double kappa, double sig0) const
{
    Return3d r;
    r.plasticStrain = plasticStrain;
    r.kappa = kappa;

    // elastic predictor
    auto elStrain = strain - plasticStrain;
    auto split = StructuralMaterial::computeDeviatoricVolumetricSplit(elStrain);
    auto trialStressDev = StructuralMaterial::applyDeviatoricElasticStiffness(split.first, G);
    double trialStressVol = 3 * K * split.second;
    // the deviatoric and volumetric trial stress are reused by the consistent tangent
    r.trialStressDev = trialStressDev;
    r.trialStressVol = trialStressVol;

    // yield condition at the trial state
    double trialS = StructuralMaterial::computeStressNorm(trialStressDev);
    double yieldValue = std::sqrt(3. / 2.) * trialS - ( computeYieldStress(kappa, sig0, r.error) );
    if ( yieldValue > 0. ) {
        // increment of the cumulative plastic strain
        double dKappa = hType == 1 ?
                        computeMultilinearReturn(kappa, std::sqrt(3. / 2.) * trialS, r.error) :
                        yieldValue / ( computeYieldStressPrime(kappa, r.error) + 3. * G );
        r.kappa += dKappa;
        // equivalent to the multiplication by the scaling matrix P
        auto dPlStrain = StructuralMaterial::applyDeviatoricElasticCompliance(trialStressDev, 0.5);
        r.plasticStrain += ( std::sqrt(3. / 2.) * dKappa / trialS ) * dPlStrain;
        // radial scaling of the deviatoric trial stress
        trialStressDev *= 1. - std::sqrt(6.) * G * dKappa / trialS;
    }

    // the volumetric part is elastic, the deviatoric part scaled
    r.effStress = StructuralMaterial::computeDeviatoricVolumetricSum(trialStressDev, trialStressVol);
    return r;
}


FloatMatrixF< 6, 6 >
MisesMatCore::computeTangent3d(MatResponseMode mode, const FloatMatrixF< 6, 6 > &De, double kappa, double tempKappa,
                               const FloatArrayF< 6 > &trialStressDev, const FloatArrayF< 6 > &effStress,
                               double tempDamage, double sig0, int &error) const
{
    // the elastic mode is the undamaged stiffness (the initial and fallback matrix, as in the other
    // damage models); the secant mode and elastic loading the damaged elastic stiffness
    if ( mode == ElasticStiffness ) {
        return De;
    }
    if ( mode != TangentStiffness ) {
        return De * ( 1. - tempDamage );
    }

    // the increment of the cumulative plastic strain indicates plastic loading
    double dKappa = tempKappa - kappa;
    if ( dKappa <= 0.0 ) { // elastic loading: the damaged elastic stiffness is the tangent
        return De * ( 1. - tempDamage );
    }

    auto d = De;

    // yield stress at the beginning of the step and the hardening slope; with linear hardening
    // sigmaY = sigma_y(tempKappa) - H' dKappa
    double sigmaY, hPrime;
    if ( hType == 1 && giveHardeningSegment(tempKappa) != giveHardeningSegment(kappa) ) {
        // a kink of the multilinear hardening was crossed: the slope at the end of the step
        hPrime = computeYieldStressPrime(tempKappa, error);
        sigmaY = computeYieldStress(tempKappa, sig0, error) - hPrime * dKappa;
    } else {
        sigmaY = computeYieldStress(kappa, sig0, error);
        hPrime = computeYieldStressPrime(kappa, error);
    }
    double trialS = StructuralMaterial::computeStressNorm(trialStressDev);

    // first correction term
    double factor = -2. * std::sqrt(6.) * G * G / trialS;
    double factor1 = factor * sigmaY / ( ( hPrime + 3. * G ) * trialS * trialS );
    d += factor1 * dyad(trialStressDev, trialStressDev);

    // second correction term
    double factor2 = factor * dKappa;
    d += factor2 * I_dev6;

    // damage
    d *= 1. - tempDamage;
    double omegaPrime = computeDamageParamPrime(tempKappa);
    double scalar = -omegaPrime * std::sqrt(6.) * G / ( 3. * G + hPrime ) / trialS;
    d += scalar * dyad(effStress, trialStressDev);
    return d;
}


MisesMatCore::ReturnPlaneStress
MisesMatCore::computeReturnPlaneStress(const FloatArrayF< 3 > &strain, const FloatArrayF< 6 > &plasticStrain,
                                       double kappa, double sig0) const
{
    ReturnPlaneStress r;
    r.plasticStrain = plasticStrain;

    // elastic predictor (plane stress: sigma_zz = 0 gives the elastic eps_zz)
    FloatArrayF< 3 >elStrain = {
        strain [ 0 ] - plasticStrain [ 0 ], strain [ 1 ] - plasticStrain [ 1 ], strain [ 2 ] - plasticStrain [ 5 ]
    };
    double factor = 2. * G / ( K + 4. / 3. * G );
    double elStrainVol = ( elStrain [ 0 ] + elStrain [ 1 ] ) * factor;
    FloatArrayF< 3 >elStrainDev = elStrain;
    elStrainDev [ 0 ] -= elStrainVol / 3.;
    elStrainDev [ 1 ] -= elStrainVol / 3.;
    FloatArrayF< 3 >trialStress = {
        elStrainDev [ 0 ] * ( 2. * G ), elStrainDev [ 1 ] * ( 2. * G ), elStrainDev [ 2 ] * ( 2. * G ) / 2.
    };
    double trialStressVol = 3 * K * elStrainVol;
    trialStress [ 0 ] += trialStressVol / 3.;
    trialStress [ 1 ] += trialStressVol / 3.;

    // yield function at the trial state, written with xi = sigma^T P sigma
    double a1 = ( trialStress [ 0 ] + trialStress [ 1 ] ) * ( trialStress [ 0 ] + trialStress [ 1 ] );
    double a2 = ( trialStress [ 1 ] - trialStress [ 0 ] ) * ( trialStress [ 1 ] - trialStress [ 0 ] );
    double a3 = trialStress [ 2 ] * trialStress [ 2 ];
    double sigmaY = computeYieldStress(kappa, sig0, r.error);
    double xi = 1. / 6. * a1 + 0.5 * a2 + 2. * a3;
    double yieldValue = 0.5 * xi - 1. / 3. * sigmaY * sigmaY;

    if ( yieldValue / sigmaY > yieldTol ) {
        // Newton iteration for the plastic multiplier dKappa (Box 9.5)
        double dKappa = 0;
        int iter = 0;
        double f = yieldValue;
        double denom1 = 1.;
        double denom2 = 1.;
        while ( true ) {
            double HiP = computeYieldStressPrime(kappa + dKappa * std::sqrt(2. * xi / 3.), r.error);
            double dXi = -a1 * E / ( 1. - nu ) / 9. / denom1 / denom1 / denom1 - 2. * G * ( a2 + 4. * a3 ) / denom2 / denom2 / denom2;
            double Hbar = 2. * sigmaY * HiP * std::sqrt(2. / 3.) * ( std::sqrt(xi) + dKappa * dXi / ( 2. * std::sqrt(xi) ) );
            double df = 0.5 * dXi - 1. / 3. * Hbar;
            dKappa -= f / df;
            denom1 = ( 1. + E * dKappa / 3. / ( 1. - nu ) );
            denom2 = ( 1 + 2. * G * dKappa );
            xi = a1 / 6. / denom1 / denom1 + ( 0.5 * a2 + 2. * a3 ) / denom2 / denom2;
            sigmaY = computeYieldStress(kappa + std::sqrt(2. * xi / 3.) * dKappa, sig0, r.error);
            f = 1. / 2. * xi - 1. / 3. * sigmaY * sigmaY;
            if ( std::fabs(f / sigmaY) < yieldTol ) {
                break;
            }
            iter++;
            if ( iter > 400 ) {
                r.converged = false;
                break;
            }
        }
        kappa += std::sqrt(2. * xi / 3.) * dKappa;

        // stress update sigma = A sigma_trial
        double As1 = 3. * ( 1. - nu ) / ( 3 * ( 1 - nu ) + E * dKappa );
        double As2 = 1. / ( 1. + 2. * G * dKappa );
        double A [ 3 ] [ 3 ] = {
            { 0.5 * ( As1 + As2 ), 0.5 * ( As1 - As2 ), 0. },
            { 0.5 * ( As1 - As2 ), 0.5 * ( As1 + As2 ), 0. },
            { 0., 0., As2 }
        };
        // summed from 0. in column order, as FloatArray::beProductOf of the default build (bitwise identical;
        // with __LAPACK_MODULE or _USE_EIGEN the former product may have summed in another order)
        for ( int i = 0; i < 3; i++ ) {
            double sum = 0.;
            for ( int j = 0; j < 3; j++ ) {
                sum += A [ i ] [ j ] * trialStress [ j ];
            }
            r.effStress [ i ] = sum;
        }
        const auto &s = r.effStress;
        // plastic strain = total strain - elastic strain of the returned stress
        double elVol = ( s [ 0 ] + s [ 1 ] ) / 3. / K;
        double p1 = strain [ 0 ] - ( 2. / 3. * s [ 0 ] - 1. / 3. * s [ 1 ] ) / 2. / G - elVol / 3;
        double p2 = strain [ 1 ] - ( 2. / 3. * s [ 1 ] - 1. / 3. * s [ 0 ] ) / 2. / G - elVol / 3;
        double p6 = strain [ 2 ] - s [ 2 ] / G;
        // plastic incompressibility gives the plastic eps_zz
        r.plasticStrain = { p1, p2, -( p1 + p2 ), 0., 0., p6 };
    } else {
        r.effStress = trialStress;
    }
    r.kappa = kappa;
    return r;
}


FloatMatrixF< 3, 3 >
MisesMatCore::computeTangentPlaneStress(MatResponseMode mode, const FloatMatrixF< 3, 3 > &De, double kappa,
                                        double tempKappa, const FloatArrayF< 3 > &effStress, double tempDamage,
                                        int &error) const
{
    // as computeTangent3d: the elastic mode undamaged, the secant mode damaged
    if ( mode == ElasticStiffness ) {
        return De;
    }
    if ( mode != TangentStiffness ) {
        return De * ( 1. - tempDamage );
    }

    // the increment of the cumulative plastic strain indicates plastic loading
    double dKappa = tempKappa - kappa;
    if ( dKappa <= 0.0 ) { // elastic loading: the damaged elastic stiffness is the tangent
        return De * ( 1. - tempDamage );
    }

    // consistent tangent of the effective stress (Box 9.6)
    const auto &s = effStress;
    double xi = 2. / 3. * ( s [ 0 ] * s [ 0 ] + s [ 1 ] * s [ 1 ] - s [ 0 ] * s [ 1 ] ) + 2. * s [ 2 ] * s [ 2 ];
    double dGamma = dKappa * std::sqrt(3. / 2. / xi);
    double HiP = computeYieldStressPrime(tempKappa, error);
    double Es1 = 3. * E / ( 3. * ( 1. - nu ) + E * dGamma );
    double Es2 = 2. * G / ( 1. + 2. * G * dGamma );
    double Es3 = Es2 / 2.;
    // components of the matrix product E P
    double EPs1 = 1. / 3. * Es1;
    double EPs2 = Es2;
    double EPs3 = EPs2;
    double EP [ 3 ] [ 3 ] = {
        { 0.5 * ( EPs1 + EPs2 ), 0.5 * ( EPs1 - EPs2 ), 0. },
        { 0.5 * ( EPs1 - EPs2 ), 0.5 * ( EPs1 + EPs2 ), 0. },
        { 0., 0., EPs3 }
    };
    double n [ 3 ];
    for ( int i = 0; i < 3; i++ ) {
        double sum = 0.;
        for ( int j = 0; j < 3; j++ ) {
            sum += EP [ i ] [ j ] * s [ j ];
        }
        n [ i ] = sum;
    }
    double denom1 = s [ 0 ] * ( 2. / 3. * n [ 0 ] - 1. / 3. * n [ 1 ] ) + s [ 1 ] * ( 2. / 3. * n [ 1 ] - 1. / 3. * n [ 0 ] ) + 2. * s [ 2 ] * n [ 2 ];
    double denom2 = 2. * xi * HiP / ( 3. - 2. * HiP * dGamma );
    double alpha = 1. / ( denom1 + denom2 );

    FloatMatrixF< 3, 3 >answer;
    answer.at(1, 1) = 0.5 * ( Es1 + Es2 );
    answer.at(2, 2) = answer.at(1, 1);
    answer.at(1, 2) = 0.5 * ( Es1 - Es2 );
    answer.at(2, 1) = answer.at(1, 2);
    answer.at(3, 3) = Es3;
    for ( int i = 0; i < 3; i++ ) {
        for ( int j = 0; j < 3; j++ ) {
            answer(i, j) -= n [ i ] * n [ j ] * alpha;
        }
    }

    // damage: sigma = (1 - omega(kappa)) sigma_eff, with
    // d kappa / d eps = sqrt(2/3) (sqrt(xi) alpha n + dGamma / sqrt(xi) D_ep P sigma_eff),
    // from kappa = kappa_n + dGamma sqrt(2 xi / 3), d dGamma / d eps = alpha n and
    // d xi = 2 sigma_eff^T P d sigma_eff (P = diag-block [2/3 -1/3; -1/3 2/3], 2)
    double omegaPrime = computeDamageParamPrime(tempKappa);
    FloatArrayF< 3 >Ps = { 2. / 3. * s [ 0 ] - 1. / 3. * s [ 1 ], 2. / 3. * s [ 1 ] - 1. / 3. * s [ 0 ], 2. * s [ 2 ] };
    auto DPs = dot(answer, Ps);
    double sqrtXi = std::sqrt(xi);
    FloatArrayF< 3 >dKappadEps;
    for ( int i = 0; i < 3; i++ ) {
        dKappadEps [ i ] = std::sqrt(2. / 3.) * ( sqrtXi * alpha * n [ i ] + dGamma / sqrtXi * DPs [ i ] );
    }
    answer *= 1. - tempDamage;
    answer -= omegaPrime * dyad(effStress, dKappadEps);
    return answer;
}
} // end namespace oofem
