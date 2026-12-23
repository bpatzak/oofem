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

#include "tm/Batch/transportmaterialkernels.h"
#include "tm/Materials/isoheatmat.h"
#include "tm/Materials/transportmaterial.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarray.h"
#include "floatarrayf.h"
#include "floatmatrix.h"
#include "classfactory.h"

#include <typeinfo>

namespace oofem {
REGISTER_MaterialKernel(IsotropicHeatTransferKernel,
                        giveMaterialKernelKey("IsotropicHeatTransferMaterial", GradientMeasure::ScalarField3d).c_str() )
REGISTER_MaterialKernel(IsotropicHeatTransferKernel2d,
                        giveMaterialKernelKey("IsotropicHeatTransferMaterial", GradientMeasure::ScalarField2d).c_str() )
REGISTER_MaterialKernel(TransportMaterialKernel, giveGenericMaterialKernelKey(GradientMeasure::ScalarField3d).c_str() )
REGISTER_MaterialKernel(TransportMaterialKernel2d, giveGenericMaterialKernelKey(GradientMeasure::ScalarField2d).c_str() )

namespace {
/// Failures of the transport material kernels (see MaterialKernel::recordFailure).
enum TransportKernelFailure { TKF_ResponseMode = 1, TKF_ConductivitySize = 2 };

/// The message of a failure of a transport material kernel.
void raiseTransportKernelFailure(const char *name, int code)
{
    if ( code == TKF_ResponseMode ) {
        OOFEM_ERROR("material kernel %s: the transport elements have a conductivity matrix only for TangentStiffness", name);
    } else if ( code == TKF_ConductivitySize ) {
        OOFEM_ERROR("material kernel %s: the conductivity of the material has another size than the gradient", name);
    }
    OOFEM_ERROR("material kernel %s: evaluation failed (code %d)", name, code);
}

/**
 * The field values at the IPs of the active lanes (one per IP and lane) to the statuses by
 * TransportMaterial::updateInternalState, with a state vector of one value, as TransportElement::updateInternalState.
 */
void updateTransportFieldStates(TransportMaterial *mat, int nblocks, const double *values, TimeStep *tStep,
                                const BatchGroupLanes &lanes)
{
    const int W = BatchLanes;
    // per thread scratch (called in parallel regions)
    thread_local FloatArray state(1);
    for ( int l = 0; l < W; l++ ) {
        if ( !lanes.active [ l ] ) {
            continue;
        }
        IntegrationRule *ir = lanes.elements [ l ]->giveDefaultIntegrationRulePtr();
        for ( int ip = 0; ip < nblocks; ip++ ) {
            state [ 0 ] = values [ ip * W + l ];
            mat->updateInternalState(state, ir->getIntegrationPoint(ip), tStep);
        }
    }
}


/// Whether all integration points of e are in the material mode of the measure M.
template< GradientMeasure M >
bool hasMaterialMode(Element &e, std::string &reason)
{
    IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
    for ( int i = 0; i < ir->giveNumberOfIntegrationPoints(); i++ ) {
        if ( ir->getIntegrationPoint(i)->giveMaterialMode() != giveGradientMaterialMode(M) ) {
            reason = giveOtherMaterialModeReason(M);
            return false;
        }
    }
    return true;
}
} // end anonymous namespace


template< GradientMeasure M >
IsotropicHeatTransferKernelFor< M > :: IsotropicHeatTransferKernelFor() :
    variables { { "field", IST_Temperature, 1, T_Field }, { "gradient", IST_Undefined, ND, T_Gradient },
                { "flux", IST_Undefined, ND, T_Flux } }
{ }


template< GradientMeasure M >
void
IsotropicHeatTransferKernelFor< M > :: initialize(Material *m)
{
    this->mat = dynamic_cast< IsotropicHeatTransferMaterial * >( m );
    // the constant properties, as giveIsotropicConductivity and giveCharacteristicValue(Capacity) give them (c times
    // the density; constants need no integration point); accepts refuses the others
    if ( this->mat && this->mat->isTangentIndependentOfState() ) {
        this->k = this->mat->giveProperty('k', nullptr, nullptr);
        this->cap = this->mat->giveProperty('c', nullptr, nullptr) * this->mat->giveProperty('d', nullptr, nullptr);
    }
}


template< GradientMeasure M >
bool
IsotropicHeatTransferKernelFor< M > :: accepts(Element &e, std::string &reason) const
{
    // the kernel is registered by class name: a derived material keeping the name would be taken for this one
    if ( !this->mat || typeid( * this->mat ) != typeid( IsotropicHeatTransferMaterial ) ) {
        reason = "class derived from IsotropicHeatTransferMaterial";
        return false;
    }
    if ( !this->mat->isTangentIndependentOfState() ) {
        reason = "conductivity, capacity or density not constant";
        return false;
    }
    return hasMaterialMode< M >(e, reason);
}


template< GradientMeasure M >
void
IsotropicHeatTransferKernelFor< M > :: integrate(int nblocks, const double *grad, const double * /*stateC*/,
                                                  double *stateT, double *stress, TimeStep * /*tStep*/,
                                                  const BatchGroupLanes & /*lanes*/) const
{
    // IsotropicHeatTransferMaterial::computeFlux3D: q = (-k) g (FloatArrayF times a scalar); the lanes not active
    // are evaluated too, their state is restored by the batch
    const int W = BatchLanes;
    const double mk = -this->k;
    for ( int b = 0; b < nblocks; b++ ) {
        const double *g = grad + NG * W * b;
        double *q = stress + NG * W * b;
        double *st = stateT + T_Size * W * b;
        for ( int l = 0; l < W; l++ ) {
            st [ T_Field * W + l ] = g [ ND * W + l ];
            for ( int i = 0; i < ND; i++ ) {
                const double qi = mk * g [ i * W + l ];
                q [ i * W + l ] = qi;
                st [ ( T_Gradient + i ) * W + l ] = g [ i * W + l ];
                st [ ( T_Flux + i ) * W + l ] = qi;
            }
            q [ ND * W + l ] = 0.; // no internal source
        }
    }
}


template< GradientMeasure M >
bool
IsotropicHeatTransferKernelFor< M > :: computeStiffness(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                                         double *D, MatResponseMode rmode, TimeStep * /*tStep*/,
                                                         const BatchGroupLanes & /*lanes*/) const
{
    // computeTangent3D: k times the identity (FloatMatrixF), the gradient block; zeros elsewhere (not used). The
    // object oriented elements give no other matrix (TransportElement::giveCharacteristicMatrix stops with an error).
    if ( rmode != TangentStiffness ) {
        this->recordFailure(TKF_ResponseMode);
    }
    const int W = BatchLanes;
    for ( int b = 0; b < nblocks; b++ ) {
        for ( int i = 0; i < NG; i++ ) {
            for ( int j = 0; j < NG; j++ ) {
                const double v = i < ND && j < ND ? this->k * ( i == j ? 1. : 0. ) : 0.;
                for ( int l = 0; l < W; l++ ) {
                    D [ ( NG * NG * b + NG * i + j ) * W + l ] = v;
                }
            }
        }
    }
    return true;
}


template< GradientMeasure M >
void
IsotropicHeatTransferKernelFor< M > :: computeMass(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                                    double *rho, TimeStep * /*tStep*/, const BatchGroupLanes & /*lanes*/) const
{
    for ( int k = 0; k < nblocks * BatchLanes; k++ ) {
        rho [ k ] = this->cap;
    }
}


template< GradientMeasure M >
void
IsotropicHeatTransferKernelFor< M > :: pushToStatus(GaussPoint *gp, const double *stateT, int stride) const
{
    // the vectors computeFlux3D sets (in 2D those of the 3D gradient (gx, gy, 0): flux (-k) 0 in z)
    auto status = static_cast< TransportMaterialStatus * >( this->mat->giveStatus(gp) );
    FloatArrayF< 3 >g, q;
    for ( int i = 0; i < 3; i++ ) {
        g [ i ] = i < ND ? stateT [ ( T_Gradient + i ) * stride ] : 0.;
        q [ i ] = i < ND ? stateT [ ( T_Flux + i ) * stride ] : -this->k * 0.;
    }
    status->setTempField(stateT [ T_Field * stride ]);
    status->setTempGradient(g);
    status->setTempFlux(q);
}


template< GradientMeasure M >
void
IsotropicHeatTransferKernelFor< M > :: updateFieldStates(int nblocks, const double *values, TimeStep *tStep,
                                                         const BatchGroupLanes &lanes) const
{
    updateTransportFieldStates(this->mat, nblocks, values, tStep, lanes);
}


template< GradientMeasure M >
void
TransportMaterialKernelFor< M > :: updateFieldStates(int nblocks, const double *values, TimeStep *tStep,
                                                     const BatchGroupLanes &lanes) const
{
    updateTransportFieldStates(this->mat, nblocks, values, tStep, lanes);
}


template< GradientMeasure M >
void
IsotropicHeatTransferKernelFor< M > :: raiseFailure(int code) const
{
    raiseTransportKernelFailure(this->giveName(), code);
}


template< GradientMeasure M >
void
TransportMaterialKernelFor< M > :: raiseFailure(int code) const
{
    raiseTransportKernelFailure(this->giveName(), code);
}


template< GradientMeasure M >
void
TransportMaterialKernelFor< M > :: initialize(Material *m)
{
    this->mat = dynamic_cast< TransportMaterial * >( m );
    this->name = std::string( m->giveClassName() ) + " (object oriented material)";
}


template< GradientMeasure M >
bool
TransportMaterialKernelFor< M > :: supports(BatchOperation op) const
{
    // the field states are given to the statuses of several elements at once
    return isTransportBatchOperation(op) && ( op != BO_FieldState || ( this->mat && this->mat->supportsConcurrentUpdate() ) );
}


template< GradientMeasure M >
bool
TransportMaterialKernelFor< M > :: contributes(BatchOperation op) const
{
    return op != BO_SourceTangent || ( this->mat && this->mat->hasInternalSource() );
}


template< GradientMeasure M >
void
TransportMaterialKernelFor< M > :: computeSourceTangent(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                                        double *values, MatResponseMode rmode, TimeStep *tStep,
                                                        const BatchGroupLanes &lanes) const
{
    const int W = BatchLanes;
    for ( int l = 0; l < W; l++ ) {
        if ( !lanes.active [ l ] ) {
            for ( int ip = 0; ip < nblocks; ip++ ) {
                values [ ip * W + l ] = 0.;
            }
            continue;
        }
        IntegrationRule *ir = lanes.elements [ l ]->giveDefaultIntegrationRulePtr();
        for ( int ip = 0; ip < nblocks; ip++ ) {
            values [ ip * W + l ] = this->mat->giveCharacteristicValue(rmode, ir->getIntegrationPoint(ip), tStep);
        }
    }
}


template< GradientMeasure M >
bool
TransportMaterialKernelFor< M > :: accepts(Element &e, std::string &reason) const
{
    if ( !this->mat ) {
        reason = "not a transport material";
        return false;
    }
    if ( !this->mat->supportsConcurrentEvaluation() ) {
        reason = "material not evaluated concurrently";
        return false;
    }
    return hasMaterialMode< M >(e, reason);
}


template< GradientMeasure M >
void
TransportMaterialKernelFor< M > :: integrate(int nblocks, const double *grad, const double * /*stateC*/,
                                              double * /*stateT*/, double *stress, TimeStep *tStep,
                                              const BatchGroupLanes &lanes) const
{
    // TransportLoopFor::internalForces, lane by lane: the flux, then the internal source, point by point
    const int W = BatchLanes;
    const bool hasSource = this->mat->hasInternalSource();
    static thread_local FloatArray val; // no transport material evaluates other elements
    for ( int l = 0; l < W; l++ ) {
        if ( !lanes.active [ l ] ) {
            // not evaluated: the status of the element stays as it is
            for ( int k = 0; k < nblocks * NG; k++ ) {
                stress [ k * W + l ] = 0.;
            }
            continue;
        }
        IntegrationRule *ir = lanes.elements [ l ]->giveDefaultIntegrationRulePtr();
        for ( int b = 0; b < nblocks; b++ ) {
            GaussPoint *gp = ir->getIntegrationPoint(b);
            const double *g = grad + NG * W * b + l;
            double *q = stress + NG * W * b + l;
            if constexpr ( ND == 3 ) {
                auto f = this->mat->computeFlux3D(FloatArrayF< 3 > { g [ 0 ], g [ W ], g [ 2 * W ] }, g [ 3 * W ], gp, tStep);
                q [ 0 ] = f [ 0 ];
                q [ W ] = f [ 1 ];
                q [ 2 * W ] = f [ 2 ];
            } else {
                auto f = this->mat->computeFlux2D(FloatArrayF< 2 > { g [ 0 ], g [ W ] }, g [ 2 * W ], gp, tStep);
                q [ 0 ] = f [ 0 ];
                q [ W ] = f [ 1 ];
            }
            double s = 0.;
            if ( hasSource ) {
                this->mat->computeInternalSourceVector(val, gp, tStep, VM_TotalIntrinsic);
                s = val [ 0 ];
            }
            q [ ND * W ] = s;
        }
    }
}


template< GradientMeasure M >
bool
TransportMaterialKernelFor< M > :: computeStiffness(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                                     double *D, MatResponseMode rmode, TimeStep *tStep,
                                                     const BatchGroupLanes &lanes) const
{
    // the conductivity as TransportLoopFor::conductivityMatrix asks for it (TransportElement::computeConstitutiveMatrixAt)
    if ( rmode != TangentStiffness ) {
        this->recordFailure(TKF_ResponseMode);
    }
    const int W = BatchLanes;
    static thread_local FloatMatrix dm;
    for ( int l = 0; l < W; l++ ) {
        IntegrationRule *ir = lanes.active [ l ] ? lanes.elements [ l ]->giveDefaultIntegrationRulePtr() : nullptr;
        for ( int b = 0; b < nblocks; b++ ) {
            bool ok = false;
            if ( ir ) {
                this->mat->giveCharacteristicMatrix(dm, Conductivity_hh, ir->getIntegrationPoint(b), tStep);
                ok = dm.giveNumberOfRows() == ND && dm.giveNumberOfColumns() == ND;
                if ( !ok ) {
                    this->recordFailure(TKF_ConductivitySize);
                }
            }
            for ( int i = 0; i < NG; i++ ) {
                for ( int j = 0; j < NG; j++ ) {
                    D [ ( NG * NG * b + NG * i + j ) * W + l ] = ok && i < ND && j < ND ? dm(i, j) : 0.;
                }
            }
        }
    }
    return true;
}


template< GradientMeasure M >
void
TransportMaterialKernelFor< M > :: computeMass(int nblocks, const double * /*stateC*/, const double * /*stateT*/,
                                                double *rho, TimeStep *tStep, const BatchGroupLanes &lanes) const
{
    const int W = BatchLanes;
    for ( int l = 0; l < W; l++ ) {
        IntegrationRule *ir = lanes.active [ l ] ? lanes.elements [ l ]->giveDefaultIntegrationRulePtr() : nullptr;
        for ( int b = 0; b < nblocks; b++ ) {
            rho [ b * W + l ] = ir ? this->mat->giveCharacteristicValue(Capacity, ir->getIntegrationPoint(b), tStep) : 0.;
        }
    }
}


template class IsotropicHeatTransferKernelFor< GradientMeasure::ScalarField3d >;
template class IsotropicHeatTransferKernelFor< GradientMeasure::ScalarField2d >;
template class TransportMaterialKernelFor< GradientMeasure::ScalarField3d >;
template class TransportMaterialKernelFor< GradientMeasure::ScalarField2d >;
} // end namespace oofem
