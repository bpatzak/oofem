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

#ifndef isolekernel_h
#define isolekernel_h

#include "batch/batchkernels.h"

namespace oofem {
class LinearElasticMaterial;

/**
 * Material kernel of the batched path (see MaterialKernel) for IsotropicLinearElasticMaterial (isole) at small
 * strains, for the gradient measure M (SmallStrain3d or PlaneStress): stress = D strain with the constant elastic
 * stiffness of the material (the 3D tangent, or the plane stress tangent of LinearElasticMaterial::computesSubTangents),
 * as LinearElasticMaterial::giveRealStressVector_3d and giveRealStressVector_PlaneStress compute it (with the default
 * build options, where the plane stress product FloatArray::beProductOf sums in the same order; with LAPACK or Eigen
 * the plane stress stresses may differ by rounding).
 *
 * It accepts the integration points where the object oriented material computes the same: the total formulation
 * (no casting time), the material mode of M (_3dMat, _PlaneStress), a SimpleCrossSection, and no stress independent
 * strain (no temperature or eigenstrain load acting on the element, no temperature or eigenstrain field). A field
 * registered later switches the batches off (isApplicable).
 *
 * State of an IP: the temp strain and stress (written into the status before it is committed); no committed state.
 */
template< GradientMeasure M >
class IsotropicLinearElasticKernelFor : public MaterialKernel
{
public:
    /// Number of strain and stress components.
    static constexpr int N = M == GradientMeasure::SmallStrain3d ? 6 : 3;
    /// Offsets of the temp state of an IP.
    enum TempState { T_Strain = 0, T_Stress = N, T_Size = 2 * N };
    /// Named view of the temp state of an IP in a batch array (value k at p[k * stride]; T double or const double).
    template< class T >
    struct Temp {
        T *p;
        int stride;
        T &strain(int k) const { return p [ ( T_Strain + k ) * stride ]; }
        T &stress(int k) const { return p [ ( T_Stress + k ) * stride ]; }
    };

protected:
    LinearElasticMaterial *mat = nullptr;
    /// Elastic stiffness (row major).
    double D [ N * N ];
    std::vector< BatchVariable >variables;

public:
    IsotropicLinearElasticKernelFor();

    const char *giveName() const override
    { return M == GradientMeasure::SmallStrain3d ? "IsotropicLinearElasticMaterial" : "IsotropicLinearElasticMaterial (plane stress)"; }
    GradientMeasure giveGradientMeasure() const override { return M; }
    int giveTempStateSize() const override { return T_Size; }
    const std::vector< BatchVariable > &giveVariables() const override { return variables; }

    bool accepts(Element &e, std::string &reason) const override;
    bool isApplicable(TimeStep *tStep) const override;
    void initialize(Material *m) override;

    void integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                   TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    bool computeStiffness(int nblocks, const double *stateC, const double *stateT, double *Dout, MatResponseMode rmode,
                          TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    void pushToStatus(GaussPoint *gp, const double *stateT, int stride) const override;
};

/// The kernel of isole in 3D (GradientMeasure::SmallStrain3d).
class IsotropicLinearElasticKernel : public IsotropicLinearElasticKernelFor< GradientMeasure::SmallStrain3d > { };
/// The kernel of isole in plane stress (GradientMeasure::PlaneStress).
class IsotropicLinearElasticPlaneStressKernel : public IsotropicLinearElasticKernelFor< GradientMeasure::PlaneStress > { };
} // end namespace oofem
#endif // isolekernel_h
