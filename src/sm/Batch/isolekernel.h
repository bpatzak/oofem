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
 * strains, for the gradient measure M (SmallStrain3d, PlaneStress or PlaneStrain), as the object oriented material
 * computes the stresses in the total formulation:
 * - 3D: stress = D strain with the 3D tangent (LinearElasticMaterial::giveRealStressVector_3d);
 * - plane stress: the plane stress tangent of LinearElasticMaterial::computesSubTangents
 *   (giveRealStressVector_PlaneStress; with the default build options, where the product FloatArray::beProductOf sums
 *   in the same order; with LAPACK or Eigen the stresses may differ by rounding);
 * - plane strain: the 3D stress of the strain (xx, yy, zz, 0, 0, xy) with the 3D tangent, of which xx, yy, zz, xy are
 *   the plane strain stresses (StructuralMaterial::giveRealStressVector_PlaneStrain evaluates the 3D material); the
 *   status keeps the 3D strain and stress, as there. The stiffness is the plane strain tangent
 *   (IsotropicLinearElasticMaterial::givePlaneStrainStiffMtrx).
 *
 * It accepts the integration points where the object oriented material computes the same: the total formulation
 * (no casting time), the material mode of M (_3dMat, _PlaneStress, _PlaneStrain), a SimpleCrossSection, and no stress
 * independent strain (no temperature or eigenstrain load acting on the element, no temperature or eigenstrain field).
 * A field registered later switches the batches off (isApplicable).
 *
 * State of an IP: the temp strain and stress (written into the status before it is committed; 6 components each in
 * plane strain, N otherwise); no committed state.
 */
template< GradientMeasure M >
class IsotropicLinearElasticKernelFor : public MaterialKernel
{
public:
    /// Number of strain and stress components of the measure.
    static constexpr int N = giveGradientSize(M);
    /// Number of components of the strain and stress the material evaluates and the status keeps (3D in plane strain).
    static constexpr int NF = M == GradientMeasure::PlaneStrain ? 6 : N;
    /// Offsets of the temp state of an IP.
    enum TempState { T_Strain = 0, T_Stress = NF, T_Size = 2 * NF };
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
    /// Elastic stiffness of the stress evaluation (NF x NF, row major); the same as D except in plane strain (the 3D
    /// tangent there).
    double Ds [ NF * NF ];
    /// Elastic stiffness of the material tangent (N x N, row major).
    double D [ N * N ];
    std::vector< BatchVariable >variables;

public:
    IsotropicLinearElasticKernelFor();

    const char *giveName() const override
    {
        return M == GradientMeasure::SmallStrain3d ? "IsotropicLinearElasticMaterial" :
               ( M == GradientMeasure::PlaneStress ? "IsotropicLinearElasticMaterial (plane stress)" :
                 "IsotropicLinearElasticMaterial (plane strain)" );
    }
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
/// The kernel of isole in plane strain (GradientMeasure::PlaneStrain).
class IsotropicLinearElasticPlaneStrainKernel : public IsotropicLinearElasticKernelFor< GradientMeasure::PlaneStrain > { };
} // end namespace oofem
#endif // isolekernel_h
