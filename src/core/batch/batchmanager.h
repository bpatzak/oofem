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

#ifndef batchmanager_h
#define batchmanager_h

#include "batch/elementbatch.h"
#include "intarray.h"

#include <memory>
#include <vector>

namespace oofem {
class Domain;

/**
 * Batched element path of a domain (engineering model keyword batched): finds the elements a registered pair of
 * kernels (ElementKernel for the element class, MaterialKernel for the material class and the gradient measure of the
 * element kernel, see REGISTER_ElementKernel, REGISTER_MaterialKernel, giveMaterialKernelKey) accepts, groups them
 * into ElementBatch objects (by element class, material, cross section, number of integration points and material
 * kernel), and evaluates them in the assembly of the internal forces and of the tangent matrix in place of their
 * object oriented evaluation (see EngngModel::assemble, assembleVectorFromElements). All other elements, and all
 * other assembled quantities of the batched elements, stay on the object oriented path. A material without a kernel
 * for the measure, or whose kernel refuses an element, gets the generic kernel of the gradient measure
 * (giveGenericMaterialKernelKey; StructuralMaterialKernelFor<M>: StructuralMaterialKernel,
 * StructuralMaterialPlaneStressKernel, the object oriented material at the integration points), if that accepts it.
 *
 * Modes: 0 off, 1 all elements, 2 only elements of the given sets. The split is printed after the batches are built.
 * If a batch cannot be used in some evaluation (see ElementBatch::isApplicable), the batched path is switched off for
 * the rest of the analysis, so that the object oriented path computes all elements consistently.
 */
class OOFEM_EXPORT BatchManager
{
protected:
    Domain *domain;
    int mode;
    IntArray sets;
    bool precomputedGeometry;
    std::vector< std::unique_ptr< ElementBatch > >batches;
    /// Whether an element (by its number - 1) belongs to a batch.
    std::vector< char >batched;
    bool disabled = false;

public:
    BatchManager(Domain *d, int mode, const IntArray &sets, bool precomputedGeometry);
    ~BatchManager();
    // not copyable (owns its batches; an exported class with implicit copy members does not compile with MSVC)
    BatchManager(const BatchManager &) = delete;
    BatchManager &operator=(const BatchManager &) = delete;

    /// Finds the batches (called once the domain is initialized).
    void build();

    /**
     * Whether the batches are used in this evaluation: there are some, and all of them can be used (otherwise the
     * batched path is switched off for good). To be called outside of parallel regions.
     */
    bool isActive(TimeStep *tStep);
    /// Whether the element with the given number is evaluated by a batch (when isActive).
    bool isBatched(int elementNumber) const { return !batched.empty() && batched [ elementNumber - 1 ]; }

    /// See ElementBatch::assembleInternalForces (called inside a parallel region by all its threads).
    void assembleInternalForces(FloatArray &answer, FloatArray *eNorms, TimeStep *tStep, const VectorAssembler &va,
                                const UnknownNumberingScheme &s);
    /// See ElementBatch::assembleTangent.
    void assembleTangent(SparseMtrx &answer, MatResponseMode rmode, TimeStep *tStep, const MatrixAssembler &ma,
                         const UnknownNumberingScheme &s);
    /// See ElementBatch::updateInternalState.
    void updateInternalState(TimeStep *tStep);
    /// See ElementBatch::raiseFailures (after the parallel region of assembleInternalForces).
    void raiseFailures();
    /// Writes the temp state of the batches into the statuses, before these are committed (ElementBatch::pushToStatuses).
    void updateYourself(TimeStep *tStep);
    /// Reads the committed state from the statuses again (e.g. after a restart).
    void initForNewStep();
};
} // end namespace oofem
#endif // batchmanager_h
