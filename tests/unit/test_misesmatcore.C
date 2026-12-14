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

// Unit tests of the MisesMat point-wise core (MisesMatCore): the consistent tangents are
// compared with central finite differences of the stress update, and the return mappings
// with analytic solutions.

#include "sm/Materials/misesmatcore.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <random>

using namespace oofem;

namespace {
MisesMatCore
makeCore(double omegaCrit)
{
    MisesMatCore c;
    c.E = 30000.;
    c.nu = 0.2;
    c.G = c.E / ( 2. * ( 1. + c.nu ) );
    c.K = c.E / ( 3. * ( 1. - 2. * c.nu ) );
    c.H = 3000.;
    c.hType = 0;
    c.omegaCrit = omegaCrit;
    c.a = 200.;
    // tight tolerance of the local Newton iteration, so that the finite differences see the converged stress
    c.yieldTol = 1.e-13;
    return c;
}

FloatMatrixF< 6, 6 >
elastic3d(const MisesMatCore &c)
{
    double l = c.K - 2. / 3. * c.G;
    FloatMatrixF< 6, 6 >d;
    for ( int i = 0; i < 3; i++ ) {
        for ( int j = 0; j < 3; j++ ) {
            d(i, j) = l + ( i == j ? 2. * c.G : 0. );
        }
        d(i + 3, i + 3) = c.G;
    }
    return d;
}

FloatMatrixF< 3, 3 >
elasticPlaneStress(const MisesMatCore &c)
{
    double f = c.E / ( 1. - c.nu * c.nu );
    FloatMatrixF< 3, 3 >d;
    d(0, 0) = d(1, 1) = f;
    d(0, 1) = d(1, 0) = f * c.nu;
    d(2, 2) = f * ( 1. - c.nu ) / 2.;
    return d;
}

/// Committed state of a point.
struct State {
    FloatArrayF< 6 >plasticStrain;
    double kappa = 0.;
    double damage = 0.;
};

FloatArrayF< 6 >
stress3d(const MisesMatCore &c, const FloatArrayF< 6 > &strain, const State &st, MisesMatCore::Return3d &r, double &omega)
{
    r = c.computeReturn3d(strain, st.plasticStrain, st.kappa, 20.);
    omega = c.computeDamage(r.kappa, st.damage);
    return ( 1. - omega ) * r.effStress;
}

FloatArrayF< 3 >
stressPlaneStress(const MisesMatCore &c, const FloatArrayF< 3 > &strain, const State &st, MisesMatCore::ReturnPlaneStress &r, double &omega)
{
    r = c.computeReturnPlaneStress(strain, st.plasticStrain, st.kappa, 20.);
    omega = c.computeDamage(r.kappa, st.damage);
    return ( 1. - omega ) * r.effStress;
}

/// Random committed state with plastic strain of the plane stress form (zz from incompressibility).
State
randomState(std::mt19937 &gen, bool planeStress)
{
    std::uniform_real_distribution< double >u(-1., 1.);
    State st;
    for ( int i = 0; i < 6; i++ ) {
        st.plasticStrain [ i ] = 1.e-3 * u(gen);
    }
    if ( planeStress ) {
        st.plasticStrain [ 3 ] = st.plasticStrain [ 4 ] = 0.;
    }
    st.plasticStrain [ 2 ] = -( st.plasticStrain [ 0 ] + st.plasticStrain [ 1 ] );
    st.kappa = 2.5e-3 * ( 1. + u(gen) );
    st.damage = 0.3 * ( 1. - std::exp(-200. * st.kappa) );
    return st;
}
} // namespace

TEST_CASE("MisesMatCore: 3D consistent tangent with damage equals finite differences", "[MisesMatCore]")
{
    auto c = makeCore(0.3);
    auto de = elastic3d(c);
    std::mt19937 gen(7);
    std::uniform_real_distribution< double >u(-1., 1.);
    int plastic = 0;
    for ( int k = 0; k < 200; k++ ) {
        State st = randomState(gen, false);
        FloatArrayF< 6 >eps;
        for ( int i = 0; i < 6; i++ ) {
            eps [ i ] = 4.e-3 * u(gen);
        }
        MisesMatCore::Return3d r;
        double omega;
        stress3d(c, eps, st, r, omega);
        if ( r.kappa <= st.kappa ) {
            continue; // plastic states only: the elastic tangent is checked in a separate test case
        }
        plastic++;
        int error = MisesMatCore::Ok;
        auto d = c.computeTangent3d(TangentStiffness, de, st.kappa, r.kappa, r.trialStressDev, r.effStress, omega, 20., error);
        REQUIRE(error == MisesMatCore::Ok);
        double h = 1.e-8;
        for ( int j = 0; j < 6; j++ ) {
            auto ep = eps, em = eps;
            ep [ j ] += h;
            em [ j ] -= h;
            MisesMatCore::Return3d rp, rm;
            double op, om;
            auto sp = stress3d(c, ep, st, rp, op);
            auto sm = stress3d(c, em, st, rm, om);
            for ( int i = 0; i < 6; i++ ) {
                double fd = ( sp [ i ] - sm [ i ] ) / ( 2. * h );
                REQUIRE(std::fabs(fd - d(i, j) ) < 1.e-6 * c.E);
            }
        }
    }
    REQUIRE(plastic > 50);
}

TEST_CASE("MisesMatCore: tangent for elastic loading and secant stiffness damaged, elastic stiffness undamaged", "[MisesMatCore]")
{
    auto c = makeCore(0.3);
    auto de = elastic3d(c);
    std::mt19937 gen(17);
    std::uniform_real_distribution< double >u(-1., 1.);
    int elastic = 0;
    for ( int k = 0; k < 100; k++ ) {
        State st = randomState(gen, false);
        // strains close to the plastic strain: elastic states of a damaged point
        auto eps = st.plasticStrain;
        for ( int i = 0; i < 6; i++ ) {
            eps [ i ] += 5.e-4 * u(gen);
        }
        MisesMatCore::Return3d r;
        double omega;
        stress3d(c, eps, st, r, omega);
        if ( r.kappa > st.kappa ) {
            continue;
        }
        elastic++;
        REQUIRE(omega > 0.);
        int error = MisesMatCore::Ok;
        auto d = c.computeTangent3d(TangentStiffness, de, st.kappa, r.kappa, r.trialStressDev, r.effStress, omega, 20., error);
        auto ds = c.computeTangent3d(SecantStiffness, de, st.kappa, r.kappa, r.trialStressDev, r.effStress, omega, 20., error);
        // the elastic mode stays undamaged (initial and fallback stiffness), in 3D and plane stress
        auto dElastic = c.computeTangent3d(ElasticStiffness, de, st.kappa, r.kappa, r.trialStressDev, r.effStress, omega, 20., error);
        auto dePs = elasticPlaneStress(c);
        FloatArrayF< 3 >effPs;
        auto dsPs = c.computeTangentPlaneStress(SecantStiffness, dePs, st.kappa, r.kappa, effPs, omega, error);
        auto dElasticPs = c.computeTangentPlaneStress(ElasticStiffness, dePs, st.kappa, r.kappa, effPs, omega, error);
        REQUIRE(error == MisesMatCore::Ok);
        for ( int i = 0; i < 3; i++ ) {
            for ( int j = 0; j < 3; j++ ) {
                REQUIRE(dElasticPs(i, j) == dePs(i, j) );
                REQUIRE(std::fabs(dsPs(i, j) - ( 1. - omega ) * dePs(i, j) ) < 1.e-12 * c.E);
            }
        }
        double h = 1.e-8;
        for ( int j = 0; j < 6; j++ ) {
            auto ep = eps, em = eps;
            ep [ j ] += h;
            em [ j ] -= h;
            MisesMatCore::Return3d rp, rm;
            double op, om;
            auto sp = stress3d(c, ep, st, rp, op);
            auto sm = stress3d(c, em, st, rm, om);
            for ( int i = 0; i < 6; i++ ) {
                double fd = ( sp [ i ] - sm [ i ] ) / ( 2. * h );
                REQUIRE(std::fabs(fd - d(i, j) ) < 1.e-6 * c.E);
                REQUIRE(std::fabs(ds(i, j) - ( 1. - omega ) * de(i, j) ) < 1.e-12 * c.E);
                REQUIRE(dElastic(i, j) == de(i, j) );
            }
        }
    }
    REQUIRE(elastic > 50);
}

TEST_CASE("MisesMatCore: plane stress return keeps sigma_zz = 0 and the plastic strain incompressible", "[MisesMatCore]")
{
    auto c = makeCore(0.);
    std::mt19937 gen(11);
    std::uniform_real_distribution< double >u(-1., 1.);
    for ( int k = 0; k < 100; k++ ) {
        State st = randomState(gen, true);
        FloatArrayF< 3 >eps = { 4.e-3 * u(gen), 4.e-3 * u(gen), 4.e-3 * u(gen) };
        auto r = c.computeReturnPlaneStress(eps, st.plasticStrain, st.kappa, 20.);
        REQUIRE(r.converged);
        REQUIRE(std::fabs(r.plasticStrain [ 0 ] + r.plasticStrain [ 1 ] + r.plasticStrain [ 2 ]) < 1.e-15);
        if ( r.kappa > st.kappa ) {
            // on the yield surface: sqrt(3/2 xi) = sigma_y(kappa)
            const auto &s = r.effStress;
            double seq = std::sqrt(s [ 0 ] * s [ 0 ] + s [ 1 ] * s [ 1 ] - s [ 0 ] * s [ 1 ] + 3. * s [ 2 ] * s [ 2 ]);
            REQUIRE(std::fabs(seq - ( 20. + c.H * r.kappa ) ) < 1.e-10);
        }
    }
}

TEST_CASE("MisesMatCore: plane stress tangent with damage equals finite differences", "[MisesMatCore]")
{
    auto c = makeCore(0.3);
    auto de = elasticPlaneStress(c);
    std::mt19937 gen(13);
    std::uniform_real_distribution< double >u(-1., 1.);
    int plastic = 0, elastic = 0;
    for ( int k = 0; k < 300; k++ ) {
        State st = randomState(gen, true);
        // every second strain close to the plastic strain, so that elastic states are tested too
        double sc = k % 2 ? 4.e-3 : 3.e-4;
        FloatArrayF< 3 >eps = { st.plasticStrain [ 0 ] + sc * u(gen), st.plasticStrain [ 1 ] + sc * u(gen), st.plasticStrain [ 5 ] + sc * u(gen) };
        MisesMatCore::ReturnPlaneStress r;
        double omega;
        stressPlaneStress(c, eps, st, r, omega);
        ( r.kappa > st.kappa ? plastic : elastic )++;
        int error = MisesMatCore::Ok;
        auto d = c.computeTangentPlaneStress(TangentStiffness, de, st.kappa, r.kappa, r.effStress, omega, error);
        REQUIRE(error == MisesMatCore::Ok);
        double h = 1.e-8;
        for ( int j = 0; j < 3; j++ ) {
            auto ep = eps, em = eps;
            ep [ j ] += h;
            em [ j ] -= h;
            MisesMatCore::ReturnPlaneStress rp, rm;
            double op, om;
            auto sp = stressPlaneStress(c, ep, st, rp, op);
            auto sm = stressPlaneStress(c, em, st, rm, om);
            if ( ( rp.kappa > st.kappa ) != ( rm.kappa > st.kappa ) ) {
                continue; // the perturbation crosses the yield surface
            }
            for ( int i = 0; i < 3; i++ ) {
                double fd = ( sp [ i ] - sm [ i ] ) / ( 2. * h );
                REQUIRE(std::fabs(fd - d(i, j) ) < 1.e-6 * c.E);
            }
        }
    }
    REQUIRE(plastic > 50);
    REQUIRE(elastic > 20);
}

namespace {
/// Core with the multilinear hardening table 0 -> 20, 0.0005 -> 26, 0.002 -> 29, 1 -> 40 (htype 1).
MisesMatCore
makeMultilinearCore()
{
    auto c = makeCore(0.);
    c.hType = 1;
    c.hEps = FloatArray(FloatArrayF< 4 > { 0., 0.0005, 0.002, 1. });
    c.hSig = FloatArray(FloatArrayF< 4 > { 20., 26., 29., 40. });
    return c;
}
} // namespace

TEST_CASE("MisesMatCore: 3D return with multilinear hardening crossing kinks gives the uniaxial solution", "[MisesMatCore]")
{
    auto c = makeMultilinearCore();
    // uniaxial stress in z reaching kappa in the third segment in one step from the virgin state
    for ( double kappa : { 0.0003, 0.001, 0.004, 0.01 } ) {
        int error = MisesMatCore::Ok;
        double sy = c.computeYieldStress(kappa, 0., error);
        FloatArrayF< 6 >eps;
        eps [ 2 ] = sy / c.E + kappa;
        eps [ 0 ] = eps [ 1 ] = -c.nu * sy / c.E - 0.5 * kappa;
        auto r = c.computeReturn3d(eps, FloatArrayF< 6 >(), 0., 20.);
        REQUIRE(r.error == MisesMatCore::Ok);
        REQUIRE(std::fabs(r.kappa - kappa) < 1.e-14);
        REQUIRE(std::fabs(r.effStress [ 2 ] - sy) < 1.e-10);
        for ( int i : { 0, 1, 3, 4, 5 } ) {
            REQUIRE(std::fabs(r.effStress [ i ]) < 1.e-10);
        }
        REQUIRE(std::fabs(r.plasticStrain [ 2 ] - kappa) < 1.e-14);
        REQUIRE(std::fabs(r.plasticStrain [ 0 ] + 0.5 * kappa) < 1.e-14);
    }
}

TEST_CASE("MisesMatCore: 3D tangent with multilinear hardening equals finite differences", "[MisesMatCore]")
{
    auto c = makeMultilinearCore();
    auto de = elastic3d(c);
    std::mt19937 gen(17);
    std::uniform_real_distribution< double >u(-1., 1.);
    int crossed = 0;
    for ( int k = 0; k < 300; k++ ) {
        State st;
        st.kappa = 1.e-3 * ( 1. + u(gen) );
        FloatArrayF< 6 >eps;
        for ( int i = 0; i < 6; i++ ) {
            eps [ i ] = 4.e-3 * u(gen);
        }
        auto r = c.computeReturn3d(eps, st.plasticStrain, st.kappa, 20.);
        REQUIRE(r.error == MisesMatCore::Ok);
        if ( r.kappa <= st.kappa ) {
            continue;
        }
        int segment = c.giveHardeningSegment(r.kappa);
        crossed += segment != c.giveHardeningSegment(st.kappa);
        int error = MisesMatCore::Ok;
        auto d = c.computeTangent3d(TangentStiffness, de, st.kappa, r.kappa, r.trialStressDev, r.effStress, 0., 20., error);
        double h = 1.e-9;
        for ( int j = 0; j < 6; j++ ) {
            auto ep = eps, em = eps;
            ep [ j ] += h;
            em [ j ] -= h;
            auto rp = c.computeReturn3d(ep, st.plasticStrain, st.kappa, 20.);
            auto rm = c.computeReturn3d(em, st.plasticStrain, st.kappa, 20.);
            if ( c.giveHardeningSegment(rp.kappa) != segment || c.giveHardeningSegment(rm.kappa) != segment ) {
                continue; // the perturbation moves kappa over a kink
            }
            for ( int i = 0; i < 6; i++ ) {
                double fd = ( rp.effStress [ i ] - rm.effStress [ i ] ) / ( 2. * h );
                REQUIRE(std::fabs(fd - d(i, j) ) < 1.e-5 * c.E);
            }
        }
    }
    REQUIRE(crossed > 20);
}
