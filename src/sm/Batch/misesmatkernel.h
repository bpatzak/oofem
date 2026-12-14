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

#ifndef misesmatkernel_h
#define misesmatkernel_h

#include "batch/batchkernels.h"
#include "floatmatrixf.h"

namespace oofem {
class MisesMat;

/**
 * Material kernel of the batched path (see MaterialKernel) for MisesMat at small strains in 3D. It evaluates the
 * point-wise core of the material (MisesMatCore::computeReturn3d, computeTangent3d, computeDamage) at every
 * integration point of a block, lane by lane: the same functions as the object oriented methods, so the results are
 * bitwise identical. (The return branches per point, so the core runs on doubles, not on Lanes.)
 *
 * It accepts the integration points where the object oriented material computes the same: MisesMat itself (not the
 * derived nonlocal or gradient models), 3D material mode, a SimpleCrossSection, the total elastic formulation (no
 * casting time), a yield stress independent of time and temperature (sig0 a number, or htype 1), and no stress
 * independent strain (no temperature or eigenstrain load, no temperature or eigenstrain field; a field registered
 * later switches the batches off, isApplicable).
 *
 * Committed state of an IP (8 values): plastic strain (6), cumulative plastic strain kappa, damage.
 * Temp state of an IP (33 values): strain (6), stress (6), effective stress (6), plastic strain (6), deviatoric
 * trial stress (6), volumetric trial stress, kappa, damage.
 * A kappa beyond the hardening table of htype 1 is recorded in the parallel region and raised after it.
 */
class MisesMatKernel : public MaterialKernel
{
protected:
    MisesMat *mat = nullptr;
    /// Elastic stiffness.
    FloatMatrixF< 6, 6 >De;
    /// Initial yield stress (constant, see MisesMat::hasConstantYieldStress).
    double sig0 = 0.;
    std::vector< BatchVariable >variables;

    void raiseFailure(int code) const override;

public:
    /// Offsets of the committed state of an IP.
    enum CommittedState { C_PlasticStrain = 0, C_Kappa = 6, C_Damage = 7, C_Size = 8 };
    /// Offsets of the temp state of an IP.
    enum TempState {
        T_Strain = 0, T_Stress = 6, T_EffStress = 12, T_PlasticStrain = 18, T_TrialStressDev = 24, T_TrialStressVol = 30,
        T_Kappa = 31, T_Damage = 32, T_Size = 33
    };

    /**
     * Named view of the committed state of an IP in a batch array (value k at p[k * stride]; within a block the IP of
     * lane l starts at l with stride BatchLanes). T is double or const double.
     */
    template< class T >
    struct Committed {
        T *p;
        int stride;
        T &plasticStrain(int k) const { return p [ ( C_PlasticStrain + k ) * stride ]; }
        T &kappa() const { return p [ C_Kappa * stride ]; }
        T &damage() const { return p [ C_Damage * stride ]; }
    };
    /// Named view of the temp state of an IP in a batch array (see Committed).
    template< class T >
    struct Temp {
        T *p;
        int stride;
        T &strain(int k) const { return p [ ( T_Strain + k ) * stride ]; }
        T &stress(int k) const { return p [ ( T_Stress + k ) * stride ]; }
        T &effStress(int k) const { return p [ ( T_EffStress + k ) * stride ]; }
        T &plasticStrain(int k) const { return p [ ( T_PlasticStrain + k ) * stride ]; }
        T &trialStressDev(int k) const { return p [ ( T_TrialStressDev + k ) * stride ]; }
        T &trialStressVol() const { return p [ T_TrialStressVol * stride ]; }
        T &kappa() const { return p [ T_Kappa * stride ]; }
        T &damage() const { return p [ T_Damage * stride ]; }
    };

    MisesMatKernel();

    const char *giveName() const override { return "MisesMat"; }
    GradientMeasure giveGradientMeasure() const override { return GradientMeasure::SmallStrain3d; }
    int giveCommittedStateSize() const override { return C_Size; }
    int giveTempStateSize() const override { return T_Size; }
    const std::vector< BatchVariable > &giveVariables() const override { return variables; }

    bool accepts(Element &e, std::string &reason) const override;
    bool isApplicable(TimeStep *tStep) const override;
    void initialize(Material *m) override;

    void integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                   TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    bool computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D, MatResponseMode rmode,
                          TimeStep *tStep, const BatchGroupLanes &lanes) const override;

    void pullFromStatus(GaussPoint *gp, double *stateC, int stride) const override;
    void initTempState(const double *stateC, double *stateT, int stride) const override;
    void pushToStatus(GaussPoint *gp, const double *stateT, int stride) const override;
    void commit(const double *stateT, double *stateC, int stride) const override;
};
} // end namespace oofem
#endif // misesmatkernel_h
