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

#ifndef transportmaterialkernels_h
#define transportmaterialkernels_h

#include "batch/batchkernels.h"

#include <string>
#include <vector>

namespace oofem {
class IsotropicHeatTransferMaterial;
class TransportMaterial;

/**
 * Material kernel of the batched path (see MaterialKernel) for IsotropicHeatTransferMaterial (isoheat) with a constant
 * conductivity k, capacity c and density (isTangentIndependentOfState), for the gradient measure M (ScalarField3d or
 * ScalarField2d), as the object oriented material computes it (computeFlux3D, computeTangent3D,
 * giveCharacteristicValue): the flux q = -k grad, no internal source, the conductivity k I, the capacity c times the
 * density. In 2D the material evaluates the 3D flux of the gradient (gx, gy, 0) (TransportMaterial::computeFlux2D);
 * the statuses get the same 3D vectors.
 *
 * The evaluation is arithmetic on flat arrays (no calls), as a device kernel needs it.
 *
 * State of an IP: the temp field, gradient and flux (written into the status before it is committed); no committed
 * state.
 */
/**
 * The operations the transport element and material kernels evaluate (listed, so that an operation added to
 * BatchOperation is not claimed before it is implemented for them).
 */
inline bool isTransportBatchOperation(BatchOperation op)
{
    return op == BO_InternalForces || op == BO_Tangent || op == BO_InertiaForces || op == BO_LumpedMass ||
           op == BO_EffectiveTangent || op == BO_MatrixProduct || op == BO_FieldState || op == BO_SourceTangent;
}


template< GradientMeasure M >
class IsotropicHeatTransferKernelFor : public MaterialKernel
{
public:
    /// Values of the measure at a point (gradient and field), the spatial dimension.
    static constexpr int NG = giveGradientSize(M), ND = NG - 1;
    /// Offsets of the temp state of an IP.
    enum TempState { T_Field = 0, T_Gradient = 1, T_Flux = 1 + ND, T_Size = 1 + 2 * ND };

protected:
    IsotropicHeatTransferMaterial *mat = nullptr;
    /// Conductivity and volumetric capacity (c times the density), when they are constant.
    double k = 0., cap = 0.;
    std::vector< BatchVariable >variables;

public:
    IsotropicHeatTransferKernelFor();
    const char *giveName() const override
    { return M == GradientMeasure::ScalarField3d ? "IsotropicHeatTransferMaterial" : "IsotropicHeatTransferMaterial (2D)"; }
    GradientMeasure giveGradientMeasure() const override { return M; }
    int giveTempStateSize() const override { return T_Size; }
    const std::vector< BatchVariable > &giveVariables() const override { return variables; }
    bool supports(BatchOperation op) const override { return isTransportBatchOperation(op); }
    bool accepts(Element &e, std::string &reason) const override;
    void initialize(Material *m) override;
    void integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                   TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    bool computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D, MatResponseMode rmode,
                          TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    void computeMass(int nblocks, const double *stateC, const double *stateT, double *rho, TimeStep *tStep,
                     const BatchGroupLanes &lanes) const override;
    void pushToStatus(GaussPoint *gp, const double *stateT, int stride) const override;
    /// The field values to the statuses by TransportMaterial::updateInternalState (host only).
    void updateFieldStates(int nblocks, const double *values, TimeStep *tStep,
                           const BatchGroupLanes &lanes) const override;
    /// No internal source: BO_SourceTangent gives nothing.
    bool contributes(BatchOperation op) const override { return op != BO_SourceTangent; }
    void raiseFailure(int code) const override;
};
/// The kernel of isoheat in 3D (GradientMeasure::ScalarField3d).
class IsotropicHeatTransferKernel : public IsotropicHeatTransferKernelFor< GradientMeasure::ScalarField3d > { };
/// The kernel of isoheat in 2D (GradientMeasure::ScalarField2d).
class IsotropicHeatTransferKernel2d : public IsotropicHeatTransferKernelFor< GradientMeasure::ScalarField2d > { };


/**
 * The generic material kernel of the batched transport elements (gradient measure M, ScalarField3d or ScalarField2d):
 * the object oriented TransportMaterial at the integration points, lane by lane, as the fixed size loop of the
 * elements calls it (TransportLoopFor): computeFlux3D/2D and the internal source (computeInternalSourceVector,
 * VM_TotalIntrinsic) for the internal forces, giveCharacteristicMatrix(Conductivity_hh) for the conductivity,
 * giveCharacteristicValue(Capacity) for the capacity, giveCharacteristicValue(IntSource) for the source derivative
 * (BO_SourceTangent, only for a material with an internal source). The batch evaluates the geometry and the element terms of the
 * materials without a kernel of their own (e.g. the hydrating materials, nlisomoisturemat, isoheat with a field
 * dependent property); the material keeps its state in the statuses (updatesStatuses). It runs on the host only.
 */
template< GradientMeasure M >
class TransportMaterialKernelFor : public MaterialKernel
{
public:
    static constexpr int NG = giveGradientSize(M), ND = NG - 1;

protected:
    TransportMaterial *mat = nullptr;
    std::string name;
    std::vector< BatchVariable >variables;

public:
    const char *giveName() const override { return this->name.c_str(); }
    GradientMeasure giveGradientMeasure() const override { return M; }
    int giveTempStateSize() const override { return 0; }
    const std::vector< BatchVariable > &giveVariables() const override { return variables; }
    /// The transport operations; BO_FieldState only for a material whose statuses may be updated concurrently.
    bool supports(BatchOperation op) const override;
    bool updatesStatuses() const override { return true; }
    bool accepts(Element &e, std::string &reason) const override;
    void initialize(Material *m) override;
    void integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                   TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    bool computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D, MatResponseMode rmode,
                          TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    void computeMass(int nblocks, const double *stateC, const double *stateT, double *rho, TimeStep *tStep,
                     const BatchGroupLanes &lanes) const override;
    void pushToStatus(GaussPoint * /*gp*/, const double * /*stateT*/, int /*stride*/) const override { }
    /// The field values to the statuses by TransportMaterial::updateInternalState.
    void updateFieldStates(int nblocks, const double *values, TimeStep *tStep,
                           const BatchGroupLanes &lanes) const override;
    /// BO_SourceTangent only for a material with an internal source (TransportMaterial::hasInternalSource).
    bool contributes(BatchOperation op) const override;
    /// ds/du by TransportMaterial::giveCharacteristicValue(rmode) at the points, as TransportElement::computeIntSourceLHSSubMatrix.
    void computeSourceTangent(int nblocks, const double *stateC, const double *stateT, double *values,
                              MatResponseMode rmode, TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    void raiseFailure(int code) const override;
};
/// The generic transport material kernel in 3D.
class TransportMaterialKernel : public TransportMaterialKernelFor< GradientMeasure::ScalarField3d > { };
/// The generic transport material kernel in 2D.
class TransportMaterialKernel2d : public TransportMaterialKernelFor< GradientMeasure::ScalarField2d > { };
} // end namespace oofem
#endif // transportmaterialkernels_h
