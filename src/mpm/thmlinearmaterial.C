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

#include "material.h"
#include "matstatus.h"
#include "gausspoint.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "classfactory.h"
#include "stateoperator.h"
#include "field.h"

#define _IFT_THMLinearMaterial_Name "thmlin"

namespace oofem {

/**
 * Status of THMLinearMaterial: the stress, computed from the state pushed by the element.
 */
class THMLinearMaterialStatus : public MaterialStatus
{
protected:
    FloatArray stress, tempStress;

public:
    THMLinearMaterialStatus(GaussPoint *g) : MaterialStatus(g) { }

    const FloatArray &giveStress() const { return stress; }
    const FloatArray &giveTempStress() const { return tempStress; }
    void letTempStressBe(const FloatArray &v) { tempStress = v; }

    void initTempStatus() override
    {
        MaterialStatus::initTempStatus();
        tempStress = stress;
    }
    void updateYourself(TimeStep *tStep) override
    {
        MaterialStatus::updateYourself(tStep);
        stress = tempStress;
    }
    void printOutputAt(FILE *file, TimeStep *tStep) const override
    {
        MaterialStatus::printOutputAt(file, tStep);
        fprintf(file, "  stress");
        for ( double s : stress ) {
            fprintf(file, " %+.4e", s);
        }
        fprintf(file, "\n");
    }
    const char *giveClassName() const override { return "THMLinearMaterialStatus"; }
};


/**
 * Thermo-hydro-mechanical material with constant coefficients, for the THM(C) elements in 1d.
 *
 * Every coefficient the THM formulation queries is an input parameter; those not given are zero,
 * except the Bishop parameter of fluid 1, which is one. The stress is e*eps - beta*(T - t0), the
 * thermal part being present when beta is given.
 */
class THMLinearMaterial : public Material
{
protected:
    double e = 0., beta = 0., t0 = 0.;
    double chi1 = 1., chi2 = 0.;
    double k1 = 0., k2 = 0.;
    double c11 = 0., c12 = 0., c21 = 0., c22 = 0.;
    double rho1 = 0., rho2 = 0.;
    double c1t = 0., c2t = 0., rhoc = 0., lambda = 0., rhoc1 = 0., rhoc2 = 0.;
    double cs = 0., dc1 = 0., dc2 = 0.;

public:
    THMLinearMaterial(int n, Domain *d) : Material(n, d) { }

    void initializeFrom(const std::shared_ptr< InputRecord > &ir) override
    {
        Material::initializeFrom(ir);
        IR_GIVE_OPTIONAL_FIELD(ir, e, "e");
        IR_GIVE_OPTIONAL_FIELD(ir, beta, "beta");
        IR_GIVE_OPTIONAL_FIELD(ir, t0, "t0");
        IR_GIVE_OPTIONAL_FIELD(ir, chi1, "chi1");
        IR_GIVE_OPTIONAL_FIELD(ir, chi2, "chi2");
        IR_GIVE_OPTIONAL_FIELD(ir, k1, "k1");
        IR_GIVE_OPTIONAL_FIELD(ir, k2, "k2");
        IR_GIVE_OPTIONAL_FIELD(ir, c11, "c11");
        IR_GIVE_OPTIONAL_FIELD(ir, c12, "c12");
        IR_GIVE_OPTIONAL_FIELD(ir, c21, "c21");
        IR_GIVE_OPTIONAL_FIELD(ir, c22, "c22");
        IR_GIVE_OPTIONAL_FIELD(ir, rho1, "rho1");
        IR_GIVE_OPTIONAL_FIELD(ir, rho2, "rho2");
        IR_GIVE_OPTIONAL_FIELD(ir, c1t, "c1t");
        IR_GIVE_OPTIONAL_FIELD(ir, c2t, "c2t");
        IR_GIVE_OPTIONAL_FIELD(ir, rhoc, "rhoc");
        IR_GIVE_OPTIONAL_FIELD(ir, lambda, "lambda");
        IR_GIVE_OPTIONAL_FIELD(ir, rhoc1, "rhoc1");
        IR_GIVE_OPTIONAL_FIELD(ir, rhoc2, "rhoc2");
        IR_GIVE_OPTIONAL_FIELD(ir, cs, "cs");
        IR_GIVE_OPTIONAL_FIELD(ir, dc1, "dc1");
        IR_GIVE_OPTIONAL_FIELD(ir, dc2, "dc2");
    }

    bool hasMaterialModeCapability(MaterialMode mode) const override { return mode == _1dMat; }

    StateVariableLayout giveStateVariableIDs(MaterialMode mmode) const override
    {
        if ( mmode != _1dMat ) {
            return StateVariableLayout();
        }
        if ( this->beta != 0. ) {
            return { { FT_Displacements, SO_SymmetricGradient }, { FT_Temperature, SO_Value } };
        }
        return { { FT_Displacements, SO_SymmetricGradient } };
    }

    void updateTempState(const FloatArray &state, GaussPoint *gp, TimeStep *tStep) override
    {
        auto status = static_cast< THMLinearMaterialStatus * >( this->giveStatus(gp) );
        FloatArray sig(1);
        sig.at(1) = this->e * state.at(1);
        if ( this->beta != 0. ) {
            sig.at(1) -= this->beta * ( state.at(2) - this->t0 );
        }
        status->letTempStressBe(sig);
    }

    void giveCharacteristicMatrix(FloatMatrix &answer, MatResponseMode type, GaussPoint *gp, TimeStep *tStep) const override
    {
        double v;
        switch ( type ) {
        case TangentStiffness: v = this->e; break;
        case EffectiveStressParameter_1: v = this->chi1; break;
        case EffectiveStressParameter_2: v = this->chi2; break;
        case Permeability: v = this->k1; break;
        case Permeability_2: v = this->k2; break;
        case CompressibilityCoefficient_11:
        case CompressibilityCoefficient_11_Stab: v = this->c11; break;
        case CompressibilityCoefficient_12: v = this->c12; break;
        case CompressibilityCoefficient_21: v = this->c21; break;
        case CompressibilityCoefficient_22:
        case CompressibilityCoefficient_22_Stab: v = this->c22; break;
        case ThermalStressCoupling: v = this->beta; break;
        case CompressibilityCoefficient_1T: v = this->c1t; break;
        case CompressibilityCoefficient_2T: v = this->c2t; break;
        case VolumetricHeatCapacity: v = this->rhoc; break;
        case EffectiveConductivity: v = this->lambda; break;
        case SolventStorage: v = this->cs; break;
        case SolventDiffusivity_1: v = this->dc1; break;
        case SolventDiffusivity_2: v = this->dc2; break;
        case VaporizationCoefficient: v = 0.; break;
        default:
            OOFEM_ERROR("unsupported response mode %s", __MatResponseModeToString(type) );
        }
        answer.resize(1, 1);
        answer.at(1, 1) = v;
    }

    void giveCharacteristicVector(FloatArray &answer, MatResponseMode type, GaussPoint *gp, TimeStep *tStep) const override
    {
        if ( type == Stress ) {
            answer = static_cast< THMLinearMaterialStatus * >( this->giveStatus(gp) )->giveTempStress();
        } else {
            Material::giveCharacteristicVector(answer, type, gp, tStep);
        }
    }

    double giveCharacteristicValue(MatResponseMode type, GaussPoint *gp, TimeStep *tStep) const override
    {
        switch ( type ) {
        case MassDensity_1: return this->rho1;
        case MassDensity_2: return this->rho2;
        case VolumetricHeatCapacity_1: return this->rhoc1;
        case VolumetricHeatCapacity_2: return this->rhoc2;
        case HeatSource:
        case SolventSource_1:
        case SolventSource_2:
        case VaporizationRate: return 0.;
        default:
            OOFEM_ERROR("unsupported response mode %s", __MatResponseModeToString(type) );
        }
        return 0.;
    }

    std::unique_ptr< MaterialStatus > CreateStatus(GaussPoint *gp) const override { return std::make_unique< THMLinearMaterialStatus >(gp); }

    const char *giveClassName() const override { return "THMLinearMaterial"; }
    const char *giveInputRecordName() const override { return _IFT_THMLinearMaterial_Name; }
};

REGISTER_Material(THMLinearMaterial)

} // end namespace oofem
