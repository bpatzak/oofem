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

#ifndef structuralmaterialkernel_h
#define structuralmaterialkernel_h

#include "batch/batchkernels.h"

#include <string>
#include <vector>

namespace oofem {
class StructuralMaterial;

/**
 * Generic material kernel of the batched path (see MaterialKernel) for any structural material at small strains, for
 * the gradient measure M (SmallStrain3d, PlaneStress or PlaneStrain): it calls the object oriented material at each
 * integration point, through the cross section of the element (StructuralCrossSection::giveRealStress_3d,
 * giveStiffnessMatrix_3d, or the _PlaneStress, _PlaneStrain pairs), as the object oriented loops of the elements do
 * (Solid3dLoop, Solid2dLoop). The element side of the evaluation (geometry, strains, element forces and stiffness) is
 * that of the element kernel, so the element contributions are bitwise identical to those of the object oriented
 * path (the assembled sums too at one thread; with more threads both paths add them in a varying order).
 *
 * The material statuses keep the whole state (the kernel has no state in the batch arrays): output, context files
 * and giveIPValue read them as usual, and the statuses are up to date after each evaluation. Only the active lanes
 * are evaluated (an inactive element keeps its status).
 *
 * The BatchManager takes this kernel (registered under giveGenericMaterialKernelKey(M)) for a material without a
 * kernel of its own for M (e.g. MisesMat in plane strain), or whose kernel refuses the element (e.g. MisesMat with a
 * temperature load). It accepts a structural material in the material mode of M (_3dMat, _PlaneStress, _PlaneStrain)
 * with a structural cross section, and refuses nonlocal materials (their averaging needs a pass over all elements
 * before the stresses) and materials whose evaluations do not run concurrently (Material::supportsConcurrentEvaluation,
 * the python materials).
 *
 * The material is called from the threads of the parallel regions of the batch, as by the parallel assembly of the
 * object oriented path; an error of the material inside them ends the program as there.
 */
template< GradientMeasure M >
class StructuralMaterialKernelFor : public MaterialKernel
{
protected:
    /// Number of strain and stress components.
    static constexpr int N = giveGradientSize(M);

    StructuralMaterial *mat = nullptr;
    /// Name for messages: the class name of the material, marked as evaluated by the object oriented material.
    std::string name;
    std::vector< BatchVariable >variables;

public:
    StructuralMaterialKernelFor() { }

    const char *giveName() const override { return this->name.c_str(); }
    GradientMeasure giveGradientMeasure() const override { return M; }
    int giveTempStateSize() const override { return 0; }
    const std::vector< BatchVariable > &giveVariables() const override { return this->variables; }

    bool accepts(Element &e, std::string &reason) const override;
    void initialize(Material *mat) override;

    void integrate(int nblocks, const double *grad, const double *stateC, double *stateT, double *stress,
                   TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    bool computeStiffness(int nblocks, const double *stateC, const double *stateT, double *D, MatResponseMode rmode,
                          TimeStep *tStep, const BatchGroupLanes &lanes) const override;
    /// Nothing to write: the material updated the status in integrate (not called, see updatesStatuses).
    void pushToStatus(GaussPoint * /*gp*/, const double * /*stateT*/, int /*stride*/) const override { }
    bool updatesStatuses() const override { return true; }
};

/// The generic material kernel in 3D (GradientMeasure::SmallStrain3d).
class StructuralMaterialKernel : public StructuralMaterialKernelFor< GradientMeasure::SmallStrain3d > { };
/// The generic material kernel of plane stress (GradientMeasure::PlaneStress).
class StructuralMaterialPlaneStressKernel : public StructuralMaterialKernelFor< GradientMeasure::PlaneStress > { };
/// The generic material kernel of plane strain (GradientMeasure::PlaneStrain).
class StructuralMaterialPlaneStrainKernel : public StructuralMaterialKernelFor< GradientMeasure::PlaneStrain > { };
} // end namespace oofem
#endif // structuralmaterialkernel_h
