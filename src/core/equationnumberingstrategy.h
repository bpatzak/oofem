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

#ifndef equationnumberingstrategy_h
#define equationnumberingstrategy_h

#include "oofemenv.h"

#include <memory>
#include <vector>

///@name Input fields for EquationNumberingStrategy
//@{
/// Place the Lagrange multipliers before their last coupled dof manager (1, default) or after all dof managers (0)
#define _IFT_EquationNumberingStrategy_placeMultipliers "placemultipliers"
//@}

namespace oofem {
class Domain;
class DofManager;
class TimeStep;
class InputRecord;
class DynamicInputRecord;

/**
 * Strategy of the equation numbering of a domain: the order in which the dof managers of the domain ask their DOFs
 * for new equation numbers (DofManager::askNewEquationNumbers, which numbers the free and the prescribed DOFs of each
 * dof manager in turn). The order covers all dof managers: those of the domain, the internal dof managers of the
 * elements and those of the boundary conditions (Lagrange multipliers, ...).
 *
 * EngngModel::forceEquationNumbering asks the strategy of the analysis for the order, every time the equations are
 * numbered, and checks that it holds every dof manager exactly once. The strategy is selected in the analysis record
 * (keyword eqnumbering, the registered name, see REGISTER_EquationNumberingStrategy) and reads its parameters from
 * the same record; without eqnumbering the analysis takes InputOrderNumbering or SloanNumbering after profileopt.
 * A strategy has no state of the analysis: the order is computed from the domain on each call.
 *
 * The built-in strategies order the dof managers of the domain and the internal dof managers of the elements, and add
 * the internal dof managers of the boundary conditions by addBoundaryConditionDofManagers: each before its last coupled
 * dof manager (placeMultipliers, the default) or after all of them.
 *
 * Analyses that number their equations otherwise (FluidModel, PFEM: their own forceEquationNumbering) do not use it.
 */
class OOFEM_EXPORT EquationNumberingStrategy
{
protected:
    /// Place the boundary condition dof managers before their last coupled dof manager (else after all).
    bool placeMultipliers = true;

public:
    EquationNumberingStrategy() = default;
    virtual ~EquationNumberingStrategy() = default;

    /**
     * All dof managers of domain d in numbering order: each exactly once (the dof managers of the domain, the internal
     * dof managers of the elements and of the boundary conditions).
     * @param d The domain.
     * @param tStep The time step of the numbering (prescribed DOFs may depend on it).
     */
    virtual std :: vector< DofManager * >giveNumberingOrder(Domain *d, TimeStep *tStep) = 0;

    /// Reads the parameters of the strategy from the analysis record (placemultipliers).
    virtual void initializeFrom(const std :: shared_ptr< InputRecord > &ir);
    /**
     * Writes the keyword selecting the strategy (eqnumbering, the registered name) and its parameters, for writing
     * an analysis record (EngngModel does not write its record yet).
     */
    virtual void giveInputRecord(DynamicInputRecord &input);

    /// Name of the class.
    virtual const char *giveClassName() const = 0;
    /// Name of the strategy in the input (the value of eqnumbering).
    virtual const char *giveInputRecordName() const = 0;

    /// The dof managers of the domain followed by the internal dof managers of the elements, in the input order.
    static std :: vector< DofManager * >giveInputOrder(Domain *d);
    /// The internal dof managers of the boundary conditions, in the order of the conditions.
    static std :: vector< DofManager * >giveBoundaryConditionDofManagers(Domain *d);

    /// Sets whether the boundary condition dof managers are placed before their last coupled dof manager.
    void setPlaceMultipliers(bool place) { placeMultipliers = place; }
    /// Whether the boundary condition dof managers are placed before their last coupled dof manager.
    bool givePlaceMultipliers() const { return placeMultipliers; }

    /**
     * Adds the internal dof managers of the boundary conditions (Lagrange multipliers, ...) of domain d to the order of
     * the other dof managers. With place false, or in parallel analyses, after the whole order (in the order of the
     * conditions). With place true, each right before the last dof manager of the order with a free DOF it is coupled
     * to (ActiveBoundaryCondition::giveLocationArrays), when the check below passes; the others (coupled to fewer than
     * two dof managers, failing the check) after the whole order.
     *
     * The diagonal entries of the multipliers are zero and the skyline factorization does not pivot, so every leading
     * block of the reordered matrix must be nonsingular. Numbered after all its coupled DOFs, a multiplier that removes
     * a zero energy mode (e.g. PrescribedMean on an unsupported body) comes too late: the DOFs eliminated before it are
     * singular. Numbered after only the first coupled dof manager, a multiplier with more components than that dof
     * manager has DOFs, or whose coupling to it is zero in value (a corner node of a quadratic triangle has a zero mean
     * of its shape function), gets a zero pivot. Before the last coupled dof manager, the DOFs eliminated before the
     * multiplier hold all its couplings but that dof manager's, and a translation-like mode, nonzero at that dof
     * manager, is not a mode of the DOFs before it. The couplings of the multipliers placed up to a position,
     * restricted to the DOFs before it, must also be independent: the check requires a matching of each multiplier
     * DOF to a distinct coupled free DOF before its place (structural rank, kept by augmenting paths). Several
     * multipliers sharing their last dof manager with too few couplings before it (two constraints on the same two
     * DOFs) fail it and stay last.
     *
     * Not covered (a pivoting solver, e.g. lstype 6 (MKL PARDISO) or 9 (MUMPS), handles them, or placemultipliers 0):
     * couplings that are dependent in value though structurally independent (which numbering them last handles for a
     * supported body), and a zero energy mode that vanishes at the last coupled dof manager and at all dof managers
     * after it (a rotation about it), which numbering them last does not handle either. The check proves less for
     * conditions whose location arrays couple every multiplier component with whole element location arrays
     * (PrescribedGradientBCNeumann, PrescribedDispSlipBCNeumannRC, TransverseReinfConstraint): many of those
     * couplings are zero in value.
     * @param d The domain.
     * @param tStep The time step of the numbering (prescribed DOFs are not counted as couplings).
     * @param order The dof managers of the domain and the internal dof managers of the elements, in numbering order.
     * @param place Place the boundary condition dof managers (true) or put them after the order (false).
     * @return The complete numbering order.
     */
    static std :: vector< DofManager * >addBoundaryConditionDofManagers(Domain *d, TimeStep *tStep,
                                                                       const std :: vector< DofManager * > &order,
                                                                       bool place);
};
} // end namespace oofem
#endif // equationnumberingstrategy_h
