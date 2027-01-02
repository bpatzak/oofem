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

#ifndef structengngmodel_h
#define structengngmodel_h

#include "engngm.h"
#include "statecountertype.h"
#include "floatarray.h"
#include "floatarrayf.h"

namespace oofem {
class StructuralElement;

/// Assembles the internal forces, without updating the strain.
///@todo The need for this is just due to some other design choices. 
class LastEquilibratedInternalForceAssembler : public InternalForceAssembler
{
    void vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const override;
    /**
     * True: the forces are those of the converged stresses kept in the statuses. Some elements evaluate their material
     * again instead (the interface elements, gradient damage, mixed pressure and slip elements, XFEM cohesive zones),
     * which rewrites only the temporary state, at the converged one; it is computed again in the next step.
     */
    bool isFreeOfSideEffects() const override { return true; }
};

/**
 * Callback class for assembling linearized thermal "loads", useful for computing initial guesses.
 * @author Mikael Öhman
 */
class LinearizedDilationForceAssembler : public VectorAssembler
{
public:
    void vectorFromElement(FloatArray &vec, Element &element, TimeStep *tStep, ValueModeType mode) const override;
};

/**
 * Callback class for assembling initial stress matrices
 * @author Mikael Öhman
 */
class InitialStressMatrixAssembler : public MatrixAssembler
{
public:
    void matrixFromElement(FloatMatrix &mat, Element &element, TimeStep *tStep) const override;
};

/**
 * Callback class for assembling lumped initial stress matrices
 * @author Mikael Öhman
 */
class LumpedInitialStressMatrixAssembler : public MatrixAssembler
{
public:
    void matrixFromElement(FloatMatrix &mat, Element &element, TimeStep *tStep) const override;
};

/**
 * This class implements extension of EngngModel for structural models.
 * Its purpose is to declare and implement general methods for computing reaction forces.
 */
class StructuralEngngModel : public EngngModel
{
protected:
    /**
     * Contains last time stamp of internal variable update.
     * This update is made via various services
     * (like those for computing real internal forces or updating the internal state).
     */
    StateCounterType internalVarUpdateStamp;

    /// Norm of nodal internal forces evaluated on element by element basis (squared)
    FloatArray internalForcesEBENorm;
    /**
     * Computes and prints reaction forces, computed from nodal internal forces. Assumes, that real
     * stresses corresponding to reached state are already computed (uses giveInternalForcesVector
     * structural element service with useUpdatedGpRecord = 1 parameter). Only the dof managers selected for
     * output (OutputManager) are handled.
     * @see StructuralElement::giveInternalForcesVector
     * @see OutputManager
     * @param tStep Time step.
     * @param id Domain number.
     */
    void printReactionForces(TimeStep *tStep, int id, FILE *out);
    /**
     * Computes and reports reaction forces (structured output, counterpart of printReactionForces)
     * as the section "reactions": one record per supported dof manager, with the list "dofs"
     * of its restrained DOFs ("id", "name", reaction "value" and the boundary condition "bc").
     * @param writer Output writer.
     * @param tStep Time step.
     * @param di Domain number.
     * @param nodeSet Set of reported dof managers (0 = all).
     */
    void reportReactionForces(OutputWriter &writer, TimeStep *tStep, int di, int nodeSet);

    /**
     * Computes the contribution external loading to reaction forces in given domain. Default implementations adds the
     * contribution from computeElementLoadReactionContribution and computeElementLoadReactionContribution methods.
     * @param reactions Contains the computed contributions.
     * @param tStep Solution step.
     * @param di Domain number.
     */
    virtual void computeExternalLoadReactionContribution(FloatArray &reactions, TimeStep *tStep, int di);

    /**
     * Updates nodal values
     * (calls also this->updateDofUnknownsDictionary for updating dofs unknowns dictionaries
     * if model supports changes of static system). The element internal state update is also forced using
     * updateInternalState service.
     * @param tStep Solution step.
     */
    void updateInternalState(TimeStep *tStep);

    void printOutputAt(FILE *file, TimeStep *tStep) override;

public:
    /// Reports the reaction forces of the domain (if requested by the filter), see reportReactionForces.
    void reportDomainOutputAt(OutputWriter &writer, Domain *domain, TimeStep *tStep, const OutputFilter &filter) override;

    /// Creates new StructuralEngngModel with number i, associated to domain d.
    StructuralEngngModel(int i, EngngModel *master = nullptr);
    /// Destructor.
    virtual ~StructuralEngngModel();

    /**
     * Updates the dof managers and evaluates and commits the states of the local elements of domain d (strains and
     * stresses of the materials, committed to the statuses) for the solution of step tStep: used by the analyses of
     * modes (EigenValueDynamic, LinearStability), whose outputs read the element values from the statuses. The caller
     * gives tStep a new solution state counter for each solution (caches keyed on it, e.g. nonlocal averaging).
     */
    static void updateElementStatesOf(Domain *d, TimeStep *tStep);
    /**
     * Warns once (warned is then set) that the states of modes include the temperature and eigenstrain loads of
     * domain d (and a registered temperature field of emodel), which the materials subtract from the strains of the
     * mode shapes.
     */
    static void warnOfModeStateLoads(EngngModel *emodel, Domain *d, bool &warned);

    void updateYourself(TimeStep *tStep) override;

    int checkConsistency() override;

    /**
     * Computes reaction forces: the internal forces of the stresses kept in the statuses
     * (LastEquilibratedInternalForceAssembler) minus the loads, in the prescribed equations. To be called after
     * convergence has been reached and the receiver updated (updateYourself).
     * @param answer Reactions, the ordering of individual values follows numbering of prescribed equations.
     * @param tStep Time step.
     * @param di Domain number.
     * @return True.
     */
    bool computeReaction(FloatArray &answer, TimeStep *tStep, int di) override;

    void terminate(TimeStep *tStep) override;

    /**
     * Global components of the reaction of a vector DOF group (forces of D_u, D_v, D_w or moments of R_u, R_v,
     * R_w) of a dof manager. The reactions of the restrained DOFs of the group are in the DOF frame, the local
     * coordinate system of a node that has one; the free DOFs of the group carry no reaction (equilibrium) and
     * count as zero; the vector is rotated to the global coordinate system (Node::giveGlobalVector).
     * @param answer Global components (x, y, z).
     * @param dofMan Number of the dof manager in the domain.
     * @param first First DOF of the group (D_u or R_u).
     * @param reactions Reactions given by computeReaction.
     * @param restrDofMans Restrained dof managers of the reaction table (buildReactionTable, sorted).
     * @param restrDofs Restrained DOFs of the reaction table.
     * @param eqn Prescribed equation numbers of the reaction table.
     * @param di Domain number.
     * @return False if no DOF of the group is restrained at the dof manager (answer is zero).
     */
    bool giveGlobalReaction(FloatArrayF< 3 > &answer, int dofMan, DofIDItem first, const FloatArray &reactions,
                            const IntArray &restrDofMans, const IntArray &restrDofs, const IntArray &eqn, int di);
    /**
     * Value modes of the DOF output for the global components of the vector DOF groups of nodes with a local
     * coordinate system: the total value 'd', as printDofOutputAt.
     */
    void giveDofOutputModes(std :: vector< std :: pair< char, ValueModeType > > &answer) const override { answer = { { 'd', VM_Total } }; }

    void updateInternalRHS(FloatArray &answer, TimeStep *tStep, Domain *d, FloatArray *eNorm) override;

#ifdef __OOFEG
    /**
     * Shows the sparse structure of required matrix, type == 1 stiffness.
     */
    void showSparseMtrxStructure(int type, oofegGraphicContext &gc, TimeStep *tStep) override;
#endif
};
} // end namespace oofem
#endif // structengngmodel_h
