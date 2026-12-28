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

#ifndef elementbatch_h
#define elementbatch_h

#include "batch/batchkernels.h"
#include "intarray.h"
#include "parallelerrorguard.h"

#include <atomic>
#include <memory>
#include <string>
#include <vector>

namespace oofem {
class Domain;
class Element;
class EngngModel;
class FloatArray;
class SparseMtrx;
class TimeStep;
class VectorAssembler;
class MatrixAssembler;
class UnknownNumberingScheme;

/**
 * A group of identical elements (one element kernel, one material kernel) evaluated by the batched path: the
 * internal forces and the tangent of its elements replace those of the object oriented path in the assembly (see
 * BatchManager and EngngModel::assemble, assembleVectorFromElements).
 *
 * The integration point state is kept in flat arrays (committed and temp, see MaterialKernel). The object oriented
 * statuses remain the owner of the committed state: it is read at the start (pullFromStatuses) and after a restart,
 * and the temp state is written into the statuses before they are committed (pushToStatuses), so that output,
 * context files and everything that reads statuses see the results of the batch.
 *
 * Geometry data of the elements (e.g. shape function derivatives) are either computed in each evaluation from the
 * element kernel's data (the default, less memory) or computed once and stored (precomputedGeometry).
 *
 * The elements are evaluated in groups of BatchLanes (group g: elements g * BatchLanes + l, lane l), with the arrays
 * of a group interleaving the lanes (see ElementKernel). The lanes of the last group beyond the last element repeat
 * it and are not assembled; elements not assembled (see isElementActive) get zero unknowns. The state arrays and the
 * stored geometry have the layout of the groups: the state of IP ip of group g is the block g * nip + ip of
 * BatchLanes IPs, variable k of lane l at [k * BatchLanes + l] of the block.
 */
class OOFEM_EXPORT ElementBatch
{
protected:
    Domain *domain;
    std::unique_ptr< ElementKernel >ek;
    std::unique_ptr< MaterialKernel >mk;
    std::vector< Element * >elements;
    /// Per element: integration points, dofs, gradient size, geometry size, committed and temp state sizes.
    int nip, ndofe, ngrad, ngeo, ncState, ntState;
    /// Number of groups (the last one may be partly filled).
    int ngroups;
    bool precomputedGeometry;
    std::vector< double >geometry;
    std::vector< double >stateC, stateT;
    /// Whether the temp state was evaluated since the last push to the statuses (set by the threads of a parallel region).
    std::atomic< bool >evaluated { false };
    /// The operations the batch evaluates (both kernels support them), by BatchOperation.
    bool operations [ BO_Count ];

    /// Colours of the groups for the concurrent matrix assembly (group indices).
    struct Colors {
        std::vector< IntArray >colors;
        long epoch = -1;
        int slot = -2;
    } colors;

    /**
     * Scatter map for the compressed column matrices (CompCol, SymCompCol): for each element, the position in the
     * value array of each entry of its stiffness matrix (-1 for an entry not stored), so that the matrices are added
     * without searching the columns. SymCompCol: the upper triangle of the (symmetric) element matrix, column by
     * column (ndofe (ndofe + 1) / 2 positions, each pointing into the stored lower triangle); CompCol: all entries,
     * column by column. An element with a repeated equation number has map[0] = -2 and is assembled by
     * SparseMtrx::assemble. Rebuilt when the sparsity pattern (CompCol::giveStructureStamp, a new value whenever the
     * pattern is built) or the equation numbering changes.
     */
    struct ScatterMap {
        long long stamp = -1;
        long epoch = -1;
        int slot = -2;
        bool lower = false;
        int stride = 0;
        std::vector< int >index;
    } scatter;

    /// Work arrays of a thread at one nesting depth (see WorkScope).
    struct Work;

    /// The scatter map for the matrix (nullptr if it is not CompCol or SymCompCol).
    const ScatterMap *giveScatterMap(SparseMtrx &answer, const MatrixAssembler &ma, const UnknownNumberingScheme &s);

    /**
     * Gather map: for each element, per entry of its location array, the index eq - 1 of the unknown of a free
     * MasterDof in the vector of the free unknowns of the engineering model (EngngModel::giveFreeUnknownVector), or -1
     * for a DOF whose value is asked from the DOF (prescribed) or a missing DOF (zero). index[0] = -2: the element
     * gathers its unknowns by Element::computeVectorOf (DofManagers with a local coordinate system, DOFs other than
     * MasterDof of the domain). Rebuilt when the equation numbering changes (Dof::giveNumberingEpoch).
     */
    struct GatherMap {
        long epoch = -1;
        std::vector< int >index;
    } gather;
    /// What the gather needs from the engineering model, the same for all elements of one evaluation.
    struct GatherContext {
        EngngModel *em = nullptr;
        /// The value mode of the unknowns (VM_Total, VM_TotalIntrinsic, VM_Velocity).
        ValueModeType mode = VM_Total;
        /// MasterDof::giveUnknown of the classic dof handling (EngngModel::newDofHandling false): prescribed values
        /// from the boundary conditions.
        bool classic = true;
        /// The vector of the free unknowns; nullptr: all elements gather by Element::computeVectorOf.
        const FloatArray *u = nullptr;
    };
    /// The gather context of the current evaluation, set by one thread of a parallel region for all of them.
    GatherContext sharedGather;
    /**
     * What an evaluation of BO_MatrixProduct needs, set by one thread of a parallel region for all of them: the
     * operation, the distinct vectors of unknowns its terms use (value mode and step) and, per term, the indices of
     * its vectors x1 and x2 among them (-1: none).
     */
    struct ProductContext {
        BatchProductOperation op;
        int ngathers = 0;
        GatherContext gathers [ 4 ];
        TimeStep *steps [ 4 ];
        int index [ 2 ] [ 2 ];
    } sharedProduct;
    /// The product context of the operation of va at tStep (not thread safe).
    ProductContext giveProductContext(TimeStep *tStep, const VectorAssembler &va) const;
    /// Rebuilds the gather map if the equation numbering changed (not thread safe).
    void updateGatherMap();
    /// The gather context of an evaluation of the unknowns of the given value mode at tStep.
    GatherContext giveGatherContext(TimeStep *tStep, ValueModeType mode) const;
    /**
     * Unknowns of element e (location array order) of the value mode of g into u (value k at u[k * BatchLanes]), with
     * the same values as Element::computeVectorOf. Failures are recorded (recordFailure), as it runs in parallel
     * regions.
     */
    void gatherUnknowns(int e, TimeStep *tStep, const GatherContext &g, double *u, Work &w);

    /// Kinds of failures of an evaluation in a parallel region.
    enum FailureKind { FK_None = 0, FK_NumberOfUnknowns, FK_GatherCheck, FK_MatrixCheck };
    /**
     * The first failure of an evaluation in a parallel region (an error cannot be raised there): recorded by the
     * threads, reported after the region (raiseFailures).
     */
    struct Failure {
        std::atomic< int >element { 0 };
        std::atomic< int >kind { FK_None };
        std::atomic< int >index { 0 };
    } failure;
    /// Records a failure of element number elNum (the first one is kept; thread safe).
    void recordFailure(FailureKind kind, int elNum, int index);
    /// The first exception thrown in a parallel region by an evaluation (the elements, the materials), raised after
    /// the region by raiseFailures or by the method owning the region (see ParallelErrorGuard).
    ParallelErrorGuard errors;

    /**
     * The work arrays of the calling thread at the current nesting depth, held while the object lives. A batch
     * evaluated inside a material call of another batch on the same thread (StructuralFE2Material solves its RVE
     * there) takes the next depth, so it does not overwrite the arrays of the outer group, which are still in use.
     */
    class WorkScope
    {
        /// The work arrays of a thread, one per nesting depth.
        struct Pool;
        static Pool &pool();
        Work *w;
    public:
        WorkScope();
        ~WorkScope();
        WorkScope(const WorkScope &) = delete;
        WorkScope &operator=(const WorkScope &) = delete;
        Work &work() { return * w; }
    };
    /// Whether the engineering model assembles the element (EngngModel::isElementActivated).
    bool isElementActive(Element *el) const;
    /**
     * The lanes of group g: active[l] whether lane l is assembled (an element of the batch, not past the last one,
     * active); returns whether any lane is.
     */
    bool giveActiveLanes(int g, bool *active) const;
    /// The elements of the lanes of group g and whether they are active, for the material kernel.
    BatchGroupLanes giveGroupLanes(int g, const bool *active) const;
    /// Geometry data of group g (stored or computed into the work arrays).
    const double *giveGeometry(int g, Work &w) const;
    /**
     * Gradients of the elements of group g and the constitutive update of their IPs (stresses into the work arrays,
     * temp state); the lanes not active get zero unknowns. Returns the geometry data.
     */
    const double *evaluate(int g, const bool *active, TimeStep *tStep, const GatherContext &gc, Work &w);
    /// Mass matrices of the elements of group g (lanes interleaved, row major) into w.Me, from the mass at the IPs.
    void computeGroupMass(int g, const bool *active, const double *geo, TimeStep *tStep, Work &w);
    /// Replaces the mass matrices in w.Me by the lumped ones (the row sums, summed from zero, on the diagonal).
    void lumpGroupMass(Work &w) const;
    /// Stiffness matrices of the elements of group g (response mode rmode) into w.Ke.
    void computeGroupStiffness(int g, const bool *active, const double *geo, MatResponseMode rmode, TimeStep *tStep,
                               Work &w);
    /// Element vectors of BO_MatrixProduct of group g into w.fe (see BatchProductOperation).
    void computeGroupProduct(int g, const bool *active, TimeStep *tStep, const ProductContext &pc, Work &w);
    /**
     * Element matrices of group g (stiffness, the effective tangent k K + m M, or the source tangent N^T (ds/du) N)
     * into the work arrays, with the location arrays of its active lanes.
     */
    void computeGroupTangent(int g, const bool *active, const BatchMatrixOperation &mop, TimeStep *tStep,
                             const MatrixAssembler &ma, const UnknownNumberingScheme &s, Work &w);
    const std::vector< IntArray > &giveColors(const MatrixAssembler &ma, const UnknownNumberingScheme &s);

public:
    ElementBatch(Domain *d, std::unique_ptr< ElementKernel >ek, std::unique_ptr< MaterialKernel >mk,
                 std::vector< Element * >elements, bool precomputedGeometry);
    ~ElementBatch();
    // not copyable (owns its kernels; an exported class with implicit copy members does not compile with MSVC)
    ElementBatch(const ElementBatch &) = delete;
    ElementBatch &operator=(const ElementBatch &) = delete;

    /// Description for messages: kernels, number of elements and IPs.
    std::string giveDescription() const;
    const std::vector< Element * > &giveElements() const { return elements; }
    /// Whether the batch can be used in this evaluation (see MaterialKernel::isApplicable).
    bool isApplicable(TimeStep *tStep) const { return mk->isApplicable(tStep); }
    /// Whether the batch evaluates the operation (both kernels support it).
    bool supports(BatchOperation op) const { return op > BO_None && op < BO_Count && operations [ op ]; }

    /**
     * Adds the element vectors of the operation op (BO_InternalForces, BO_InertiaForces, BO_LumpedMass,
     * BO_MatrixProduct as va gives it) of the batch elements to answer (and their squared norms by dof id to eNorms).
     * Called inside a parallel region by all its threads, each with its own answer: the elements are distributed by an
     * orphaned static loop (without a barrier at its end).
     */
    void assembleVector(BatchOperation op, FloatArray &answer, FloatArray *eNorms, TimeStep *tStep,
                        const VectorAssembler &va, const UnknownNumberingScheme &s);
    /**
     * Adds the element matrices of the operation (BO_Tangent, BO_EffectiveTangent, BO_SourceTangent) of the batch
     * elements to answer (in parallel by element colours if the matrix allows it); nothing if the material kernel
     * answers MaterialKernel::contributes false for it.
     */
    void assembleTangent(SparseMtrx &answer, const BatchMatrixOperation &mop, TimeStep *tStep, const MatrixAssembler &ma,
                         const UnknownNumberingScheme &s);
    /// Evaluates the temp state of all IPs for the current unknowns (without assembling).
    void updateInternalState(TimeStep *tStep);
    /**
     * Gives the field values at the IPs, from the unknowns of the value mode at tStep, to the material statuses
     * (BO_FieldState, see MaterialKernel::updateFieldStates).
     */
    void updateFieldStates(TimeStep *tStep, ValueModeType mode);
    /**
     * Stops with an error if an evaluation in a parallel region failed (see Failure) or threw (errors, rethrown first);
     * called after the parallel region of assembleVector (by EngngModel::assembleVectorFromElements). Clears all
     * recorded failures, also when it raises one.
     */
    void raiseFailures();

    /// Reads the committed state from the statuses and sets the temp state from it (MaterialKernel::initTempState).
    void pullFromStatuses();
    /// Writes the temp state into the statuses (if evaluated since the last push) and commits it in the batch.
    void pushToStatuses();
    /**
     * Writes the temp state of the last batched evaluation of the element at the position e of the batch into the
     * temp state of its statuses, without committing it, so that its object oriented evaluation between the batched
     * evaluations of a step (e.g. NonLinearDynamic: K v by the elements, EngngModel::timesMtrx) sees the state the
     * batch computed (BatchManager::pushTempState). Nothing to do before the first batched evaluation of the step and
     * for kernels that update the statuses themselves (MaterialKernel::updatesStatuses). Threads may call it for
     * different elements at once.
     */
    void pushTempState(int e) const;
};
} // end namespace oofem
#endif // elementbatch_h
