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

#ifndef misesmatcore_h
#define misesmatcore_h

#include "floatarray.h"
#include "floatarrayf.h"
#include "floatmatrixf.h"
#include "matresponsemode.h"

namespace oofem {
/**
 * Point-wise core of MisesMat: the 3D radial return and the plane stress return of the Mises
 * plasticity model with isotropic hardening (linear or multilinear), and the plastic-strain
 * driven damage, written as functions of values only (no GaussPoint, status or time step).
 *
 * MisesMat calls these functions from its object oriented methods (it unpacks the status,
 * calls the core and packs the results back), and the batched material kernel calls the
 * same functions on the states it stores per integration point, so both paths share one
 * implementation of the physics and give bitwise identical results.
 *
 * The 3D algorithm is the radial return of Simo and Hughes, Computational Inelasticity (1998),
 * Box 3.1 (return mapping) and Box 3.2 (consistent tangent). The plane stress algorithm is the
 * plane-stress-projected return of de Souza Neto, Peric and Owen, Computational Methods for
 * Plasticity (2008), Box 9.5 (return mapping) and Box 9.6 (consistent tangent). The damage law is
 * omega = omega_crit (1 - exp(-a kappa)), kappa being the cumulative plastic strain.
 *
 * The constants are set once by MisesMat::initializeFrom. The quantities that may depend on
 * the time step or on the integration point are arguments: the initial yield stress sig0
 * (a ScalarFunction of time and temperature in MisesMat) and the elastic stiffness
 * (reduced before the casting time of the elastic material).
 *
 * Errors are not raised here (the functions may run inside parallel regions); they are
 * returned in an error code and the caller raises them.
 */
class OOFEM_EXPORT MisesMatCore
{
public:
    /// Error codes returned by the core functions.
    enum Error : int {
        Ok = 0,              ///< No error.
        KappaOutOfRange = 1, ///< The cumulative plastic strain is beyond the last point of the user-defined hardening law (htype 1).
    };

    /// Young's modulus E [stress].
    double E = 0.;
    /// Poisson's ratio nu [-].
    double nu = 0.;
    /// Elastic shear modulus G [stress].
    double G = 0.;
    /// Elastic bulk modulus K [stress].
    double K = 0.;
    /// Linear hardening modulus H [stress] (htype 0).
    double H = 0.;
    /// Hardening type: 0 linear (sig0 + H kappa), 1 piecewise linear table (hEps, hSig).
    int hType = 0;
    /// Cumulative plastic strains of the hardening table [-] (htype 1), first entry 0.
    FloatArray hEps;
    /// Yield stresses of the hardening table [stress] (htype 1), at the strains hEps.
    FloatArray hSig;
    /// Critical (maximal) damage omega_crit [-].
    double omegaCrit = 0.;
    /// Exponent a of the damage law [-].
    double a = 0.;
    /// Relative tolerance of the yield condition in the plane stress return [-].
    double yieldTol = 0.;

    /**
     * Result of the 3D return mapping: the temporary state of one integration point.
     */
    struct Return3d {
        /// Effective (undamaged) stress, Voigt order xx, yy, zz, yz, xz, xy [stress].
        FloatArrayF< 6 >effStress;
        /// Plastic strain, engineering shears [-].
        FloatArrayF< 6 >plasticStrain;
        /// Deviatoric trial stress, needed by the consistent tangent [stress].
        FloatArrayF< 6 >trialStressDev;
        /// Volumetric (mean) trial stress [stress].
        double trialStressVol = 0.;
        /// Cumulative plastic strain [-].
        double kappa = 0.;
        /// Error code (Error).
        int error = Ok;
    };

    /**
     * Yield stress at the cumulative plastic strain kappa.
     * @param kappa Cumulative plastic strain [-].
     * @param sig0 Initial yield stress [stress] (used by htype 0 only).
     * @param error Set to KappaOutOfRange if kappa is beyond the hardening table (htype 1); left unchanged otherwise.
     * @return Yield stress [stress].
     */
    double computeYieldStress(double kappa, double sig0, int &error) const;
    /**
     * Derivative of the yield stress with respect to kappa (hardening slope).
     * @param kappa Cumulative plastic strain [-].
     * @param error Set to KappaOutOfRange if kappa is beyond the hardening table (htype 1).
     * @return Hardening slope [stress].
     */
    double computeYieldStressPrime(double kappa, int &error) const;
    /**
     * Index of the segment of the hardening table (htype 1) that contains kappa.
     * @param kappa Cumulative plastic strain [-].
     * @return i (1-based) with hEps(i) <= kappa < hEps(i+1), or 0 if kappa is outside the table.
     */
    int giveHardeningSegment(double kappa) const;
    /**
     * Increment of the cumulative plastic strain of the 3D radial return for the
     * multilinear hardening (htype 1): the solution of
     * q - 3 G dKappa = sigma_y(kappa + dKappa), sought segment by segment from the
     * segment of kappa on (exact for the piecewise linear sigma_y).
     * @param kappa Committed cumulative plastic strain [-].
     * @param q Mises equivalent trial stress sqrt(3/2) |s_trial| [stress].
     * @param error Set to KappaOutOfRange if the solution is beyond the hardening table.
     * @return dKappa [-].
     */
    double computeMultilinearReturn(double kappa, double q, int &error) const;
    /// Damage omega(kappa) = omega_crit (1 - exp(-a kappa)) for kappa > 0, else 0 [-].
    double computeDamageParam(double kappa) const;
    /// Derivative d omega / d kappa for kappa >= 0, else 0 [-].
    double computeDamageParamPrime(double kappa) const;
    /**
     * Damage of the temporary state: omega(tempKappa), never below the committed damage
     * (damage does not decrease).
     * @param tempKappa Temporary cumulative plastic strain [-].
     * @param damage Committed damage [-].
     */
    double computeDamage(double tempKappa, double damage) const;

    /**
     * 3D radial return (Simo and Hughes, Box 3.1): elastic predictor, and if the trial state
     * violates the Mises condition, the plastic corrector with
     * dKappa = f_trial / (H'(kappa) + 3G) for linear hardening (htype 0), and the solution of
     * computeMultilinearReturn for the multilinear hardening (htype 1).
     * @param strain Stress-dependent part of the total strain, engineering shears [-].
     * @param plasticStrain Committed plastic strain [-].
     * @param kappa Committed cumulative plastic strain [-].
     * @param sig0 Initial yield stress at the current time and temperature [stress].
     * @return The temporary state (effective stress, plastic strain, kappa, trial stress).
     */
    Return3d computeReturn3d(const FloatArrayF< 6 > &strain, const FloatArrayF< 6 > &plasticStrain,
                             double kappa, double sig0) const;

    /**
     * 3D material stiffness. For mode TangentStiffness and plastic loading
     * (tempKappa > kappa), the consistent tangent of the radial return (Simo and Hughes,
     * Box 3.2) scaled by (1 - omega), plus the damage term
     * -omega' d kappa / d eps (x) effStress; for elastic loading and the secant mode the
     * damaged elastic stiffness (1 - omega) De; for the elastic mode the undamaged De.
     * If kappa crossed a kink of the multilinear hardening (htype 1) in the step, the
     * tangent takes the slope H' at tempKappa and sigma_y(tempKappa) - H' dKappa.
     * @param mode Response mode; SecantStiffness gives (1 - omega) De, ElasticStiffness De.
     * @param De Elastic stiffness of the current time step [stress].
     * @param kappa Committed cumulative plastic strain [-].
     * @param tempKappa Temporary cumulative plastic strain [-].
     * @param trialStressDev Deviatoric trial stress of the return (read only for plastic loading) [stress].
     * @param effStress Temporary effective stress (read only for plastic loading) [stress].
     * @param tempDamage Temporary damage [-].
     * @param sig0 Initial yield stress at the current time and temperature [stress].
     * @param error Set to KappaOutOfRange on a hardening table overflow.
     */
    FloatMatrixF< 6, 6 >computeTangent3d(MatResponseMode mode, const FloatMatrixF< 6, 6 > &De, double kappa, double tempKappa,
                                         const FloatArrayF< 6 > &trialStressDev, const FloatArrayF< 6 > &effStress,
                                         double tempDamage, double sig0, int &error) const;

    /**
     * Result of the plane stress return mapping: the temporary state of one integration point.
     */
    struct ReturnPlaneStress {
        /// Effective (undamaged) stress, xx, yy, xy [stress].
        FloatArrayF< 3 >effStress;
        /// Plastic strain in the full 3D form, engineering shears; zz from plastic incompressibility [-].
        FloatArrayF< 6 >plasticStrain;
        /// Cumulative plastic strain [-].
        double kappa = 0.;
        /// Error code (Error).
        int error = Ok;
        /// False if the local Newton iteration stopped at its iteration limit without convergence.
        bool converged = true;
    };

    /**
     * Plane stress return mapping (de Souza Neto, Peric and Owen, Computational Methods for
     * Plasticity (2008), Box 9.5): the trial state is elastic plane stress (sigma_zz = 0,
     * the elastic eps_zz follows), and if it violates the Mises condition, the plane stress
     * projected return equation is solved for the plastic multiplier by Newton's method.
     * The plastic eps_zz follows from plastic incompressibility.
     * @param strain Strain xx, yy, xy (engineering shear) [-].
     * @param plasticStrain Committed plastic strain, full 3D form [-].
     * @param kappa Committed cumulative plastic strain [-].
     * @param sig0 Initial yield stress at the current time and temperature [stress].
     * @return The temporary state; converged is false after 400 iterations without convergence.
     */
    ReturnPlaneStress computeReturnPlaneStress(const FloatArrayF< 3 > &strain, const FloatArrayF< 6 > &plasticStrain,
                                               double kappa, double sig0) const;

    /**
     * Plane stress material stiffness. For mode TangentStiffness and plastic loading
     * (tempKappa > kappa), the consistent tangent of the plane stress return
     * (de Souza Neto et al., Box 9.6) of the effective stress, scaled by (1 - omega), plus
     * the damage term -omega'(tempKappa) effStress (x) d kappa / d eps; for elastic loading and
     * the secant mode De (1 - omega); for the elastic mode the undamaged De.
     * @param mode Response mode.
     * @param De Elastic plane stress stiffness of the current time step [stress].
     * @param kappa Committed cumulative plastic strain [-].
     * @param tempKappa Temporary cumulative plastic strain [-].
     * @param effStress Temporary effective stress xx, yy, xy (read only for plastic loading) [stress].
     * @param tempDamage Temporary damage [-].
     * @param error Set to KappaOutOfRange on a hardening table overflow.
     */
    FloatMatrixF< 3, 3 >computeTangentPlaneStress(MatResponseMode mode, const FloatMatrixF< 3, 3 > &De, double kappa,
                                                  double tempKappa, const FloatArrayF< 3 > &effStress, double tempDamage,
                                                  int &error) const;
};
} // end namespace oofem
#endif // misesmatcore_h
