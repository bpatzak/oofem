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
 * the rest of the analysis, so that the object oriented path computes all elements consistently (a warning if the
 * batched path was requested in the input, an information line if it was on by default).
 */
class OOFEM_EXPORT BatchManager
{
protected:
    Domain *domain;
    int mode;
    IntArray sets;
    bool precomputedGeometry;
    std::vector< std::unique_ptr< ElementBatch > >batches;
    /// The batch of an element (by its number - 1), -1 for none.
    std::vector< int >batchOf;
    /// The position of an element in its batch (by its number - 1), -1 for none.
    std::vector< int >positionOf;
    /// The batched path was requested in the input (not on by default): a switch-off is reported as a warning.
    bool requested;
    bool disabled = false;

public:
    /**
     * @param d Domain of the batches.
     * @param mode 0 off, 1 all elements, 2 elements of sets.
     * @param sets Sets of the batched elements (mode 2).
     * @param precomputedGeometry Store the geometry data of the batches (true) or compute it in each evaluation.
     * @param requested The mode was given in the input (true) or is the default (false).
     */
    BatchManager(Domain *d, int mode, const IntArray &sets, bool precomputedGeometry, bool requested = true);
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
    /**
     * Whether the element with the given number belongs to a batch (when isActive), whose evaluation of the internal
     * forces also updates its state (see updateInternalState).
     */
    bool isBatched(int elementNumber) const { return !batchOf.empty() && batchOf [ elementNumber - 1 ] >= 0; }
    /// Whether the element with the given number is evaluated by a batch for the operation op (when isActive).
    bool isBatched(int elementNumber, BatchOperation op) const
    {
        return !batchOf.empty() && batchOf [ elementNumber - 1 ] >= 0 && batches [ batchOf [ elementNumber - 1 ] ]->supports(op);
    }
    /// Whether some batch evaluates the operation op.
    bool supports(BatchOperation op) const;

    /// See ElementBatch::assembleVector (called inside a parallel region by all its threads), for the batches supporting op.
    void assembleVector(BatchOperation op, FloatArray &answer, FloatArray *eNorms, TimeStep *tStep, const VectorAssembler &va,
                        const UnknownNumberingScheme &s);
    /// See ElementBatch::assembleTangent, for the batches supporting the operation.
    void assembleTangent(SparseMtrx &answer, const BatchMatrixOperation &mop, TimeStep *tStep, const MatrixAssembler &ma,
                         const UnknownNumberingScheme &s);
    /// See ElementBatch::updateInternalState.
    void updateInternalState(TimeStep *tStep);
    /**
     * See ElementBatch::updateFieldStates, for the batches supporting BO_FieldState (the others: isBatched(n,
     * BO_FieldState) is false for their elements, which update their statuses themselves).
     */
    void updateFieldStates(TimeStep *tStep, ValueModeType mode);
    /// See ElementBatch::raiseFailures (after the parallel region of assembleVector). Every batch clears its failures;
    /// the first one is raised.
    void raiseFailures();
    /// Writes the temp state of the batches into the statuses, before these are committed (ElementBatch::pushToStatuses).
    void updateYourself(TimeStep *tStep);
    /**
     * Writes the temp state of the last batched evaluation of the element into its statuses, uncommitted
     * (ElementBatch::pushTempState), before an object oriented evaluation of the element (called by the elements
     * with fixed size loops, Structural3DElement, Structural2DElement); nothing for an element that is not batched.
     */
    void pushTempState(const Element &e) const;
    /// Reads the committed state from the statuses again (e.g. after a restart).
    void initForNewStep();
};
} // end namespace oofem
#endif // batchmanager_h
