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

#include "sm/Batch/isolekernel.h"
#include "sm/Batch/smbatchutil.h"
#include "sm/Materials/isolinearelasticmaterial.h"
#include "sm/Materials/structuralms.h"
#include "sm/CrossSections/simplecrosssection.h"
#include "element.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarrayf.h"
#include "classfactory.h"

#include <typeinfo>

namespace oofem {
REGISTER_MaterialKernel(IsotropicLinearElasticKernel, "IsotropicLinearElasticMaterial")
REGISTER_MaterialKernel(IsotropicLinearElasticPlaneStressKernel,
                        giveMaterialKernelKey("IsotropicLinearElasticMaterial", GradientMeasure::PlaneStress).c_str() )
REGISTER_MaterialKernel(IsotropicLinearElasticPlaneStrainKernel,
                        giveMaterialKernelKey("IsotropicLinearElasticMaterial", GradientMeasure::PlaneStrain).c_str() )

namespace {
/// Components xx, yy, zz, xy of plane strain in the 3D strain and stress (Voigt order xx, yy, zz, yz, xz, xy).
constexpr int planeStrainIndex [ 4 ] = { 0, 1, 2, 5 };
}

template< GradientMeasure M >
IsotropicLinearElasticKernelFor< M > :: IsotropicLinearElasticKernelFor() :
    variables { { "strain", IST_StrainTensor, NF, T_Strain }, { "stress", IST_StressTensor, NF, T_Stress } }
{ }


template< GradientMeasure M >
void
IsotropicLinearElasticKernelFor< M > :: initialize(Material *m)
{
    this->mat = static_cast< LinearElasticMaterial * >( m );
    // the stiffness of the stresses in the total formulation (accepts refuses a casting time): that of
    // giveRealStressVector_3d (also for plane strain, see the class), giveRealStressVector_PlaneStress
    const FloatMatrixF< NF, NF > *ts;
    if constexpr ( M == GradientMeasure::PlaneStress ) {
        ts = & this->mat->giveTangentPlaneStress();
    } else {
        ts = & this->mat->giveTangent();
    }
    for ( int i = 0; i < NF; i++ ) {
        for ( int j = 0; j < NF; j++ ) {
            this->Ds [ NF * i + j ] = ( * ts )(i, j);
        }
    }
    // the material tangent: give3dMaterialStiffnessMatrix, givePlaneStressStiffMtrx, givePlaneStrainStiffMtrx
    const FloatMatrixF< N, N > *t;
    if constexpr ( M == GradientMeasure::PlaneStrain ) {
        t = & this->mat->giveTangentPlaneStrain();
    } else {
        t = ts;
    }
    for ( int i = 0; i < N; i++ ) {
        for ( int j = 0; j < N; j++ ) {
            this->D [ N * i + j ] = ( * t )(i, j);
        }
    }
}


template< GradientMeasure M >
bool
IsotropicLinearElasticKernelFor< M > :: accepts(Element &e, std::string &reason) const
{
    // the kernel is registered by class name: a derived material keeping the name would be taken for this one
    if ( typeid( * this->mat ) != typeid( IsotropicLinearElasticMaterial ) ) {
        reason = "class derived from IsotropicLinearElasticMaterial";
        return false;
    }
    if ( typeid( * e.giveCrossSection() ) != typeid( SimpleCrossSection ) ) {
        reason = "cross section other than SimpleCrossSection";
        return false;
    }
    if ( this->mat->giveCastingTime() >= 0. ) {
        reason = "casting time (incremental formulation)";
        return false;
    }
    IntegrationRule *ir = e.giveDefaultIntegrationRulePtr();
    for ( int i = 0; i < ir->giveNumberOfIntegrationPoints(); i++ ) {
        if ( ir->getIntegrationPoint(i)->giveMaterialMode() != giveGradientMaterialMode(M) ) {
            reason = giveOtherMaterialModeReason(M);
            return false;
        }
    }
    return !hasStressIndependentStrain(e, reason);
}


template< GradientMeasure M >
bool
IsotropicLinearElasticKernelFor< M > :: isApplicable(TimeStep * /*tStep*/) const
{
    return !hasStressIndependentStrainField(this->mat->giveDomain() );
}


template< GradientMeasure M >
void
IsotropicLinearElasticKernelFor< M > :: integrate(int nblocks, const double *grad, const double * /*stateC*/,
                                                  double *stateT, double *stress, TimeStep * /*tStep*/,
                                                  const BatchGroupLanes & /*lanes*/) const
{
    // the total formulation of LinearElasticMaterial::giveRealStressVector_3d, _PlaneStress (without stress
    // independent strain), in each lane: sigma_i = sum_k D_ik eps_k summed from k = 0; in plane strain the 3D
    // evaluation of StructuralMaterial::giveRealStressVector_PlaneStrain (the strains yz, xz zero)
    const int W = BatchLanes;
    for ( int b = 0; b < nblocks; b++ ) {
        const double *eps = grad + N * W * b;
        double *sig = stress + N * W * b;
        double *st = stateT + T_Size * W * b;
        if constexpr ( M == GradientMeasure::PlaneStrain ) {
            // the 3D strain (yz, xz zero) and stress of all lanes, kept in the state; the stresses of the measure
            double *ef = st + T_Strain * W, *sf = st + T_Stress * W;
            for ( int k = 0; k < NF * W; k++ ) {
                ef [ k ] = 0.;
            }
            for ( int k = 0; k < N; k++ ) {
                for ( int l = 0; l < W; l++ ) {
                    ef [ planeStrainIndex [ k ] * W + l ] = eps [ k * W + l ];
                }
            }
            for ( int i = 0; i < NF; i++ ) {
                double s [ W ] = { };
                for ( int k = 0; k < NF; k++ ) {
                    const double d = this->Ds [ NF * i + k ];
                    for ( int l = 0; l < W; l++ ) {
                        s [ l ] += d * ef [ k * W + l ];
                    }
                }
                for ( int l = 0; l < W; l++ ) {
                    sf [ i * W + l ] = s [ l ];
                }
            }
            for ( int k = 0; k < N; k++ ) {
                for ( int l = 0; l < W; l++ ) {
                    sig [ k * W + l ] = sf [ planeStrainIndex [ k ] * W + l ];
                }
            }
        } else {
            for ( int i = 0; i < N; i++ ) {
                double s [ W ] = { };
                for ( int k = 0; k < N; k++ ) {
                    const double d = this->D [ N * i + k ];
                    for ( int l = 0; l < W; l++ ) {
                        s [ l ] += d * eps [ k * W + l ];
                    }
                }
                for ( int l = 0; l < W; l++ ) {
                    sig [ i * W + l ] = s [ l ];
                }
            }
            // the N strain and N stress values of all lanes, block by block
            for ( int k = 0; k < N * W; k++ ) {
                st [ T_Strain * W + k ] = eps [ k ];
                st [ T_Stress * W + k ] = sig [ k ];
            }
        }
    }
}


template< GradientMeasure M >
bool
IsotropicLinearElasticKernelFor< M > :: computeStiffness(int nblocks, const double * /*stateC*/,
                                                         const double * /*stateT*/, double *Dout,
                                                         MatResponseMode rmode, TimeStep * /*tStep*/,
                                                         const BatchGroupLanes & /*lanes*/) const
{
    const int W = BatchLanes;
    for ( int b = 0; b < nblocks; b++ ) {
        for ( int i = 0; i < N * N; i++ ) {
            for ( int l = 0; l < W; l++ ) {
                Dout [ ( N * N * b + i ) * W + l ] = this->D [ i ];
            }
        }
    }
    // the flag of the material, as the object oriented path takes it (Solid3dLoop::isSymmetric)
    return this->mat->isCharacteristicMtrxSymmetric(rmode);
}


template< GradientMeasure M >
void
IsotropicLinearElasticKernelFor< M > :: pushToStatus(GaussPoint *gp, const double *stateT, int stride) const
{
    auto status = static_cast< StructuralMaterialStatus * >( this->mat->giveStatus(gp) );
    const Temp< const double >t { stateT, stride };
    FloatArrayF< NF >strain, stress;
    for ( int k = 0; k < NF; k++ ) {
        strain [ k ] = t.strain(k);
        stress [ k ] = t.stress(k);
    }
    status->letTempStrainVectorBe(strain);
    status->letTempStressVectorBe(stress);
}


template class IsotropicLinearElasticKernelFor< GradientMeasure::SmallStrain3d >;
template class IsotropicLinearElasticKernelFor< GradientMeasure::PlaneStress >;
template class IsotropicLinearElasticKernelFor< GradientMeasure::PlaneStrain >;
} // end namespace oofem
