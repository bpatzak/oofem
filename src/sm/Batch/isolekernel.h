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
 * strains: stress = D strain with the constant elastic stiffness of the material.
 *
 * It accepts the integration points where the object oriented material computes the same: the total formulation
 * (no casting time), 3D material mode, a SimpleCrossSection, and no stress independent strain (no temperature or
 * eigenstrain load acting on the element, no temperature or eigenstrain field). A field registered later switches the
 * batches off (isApplicable).
 *
 * State of an IP: the temp strain and stress (written into the status before it is committed); no committed state.
 */
class IsotropicLinearElasticKernel : public MaterialKernel
{
protected:
    LinearElasticMaterial *mat = nullptr;
    /// Elastic stiffness (row major).
    double D [ 36 ];
    std::vector< BatchVariable >variables;

public:
    /// Offsets of the temp state of an IP.
    enum TempState { T_Strain = 0, T_Stress = 6, T_Size = 12 };
    /// Named view of the temp state of an IP in a batch array (value k at p[k * stride]; T double or const double).
    template< class T >
    struct Temp {
        T *p;
        int stride;
        T &strain(int k) const { return p [ ( T_Strain + k ) * stride ]; }
        T &stress(int k) const { return p [ ( T_Stress + k ) * stride ]; }
    };

    IsotropicLinearElasticKernel();

    const char *giveName() const override { return "IsotropicLinearElasticMaterial"; }
    GradientMeasure giveGradientMeasure() const override { return GradientMeasure::SmallStrain3d; }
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
} // end namespace oofem
#endif // isolekernel_h
