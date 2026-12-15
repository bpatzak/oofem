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
 * Analyses that number their equations otherwise (FluidModel, PFEM: their own forceEquationNumbering) do not use it.
 */
class OOFEM_EXPORT EquationNumberingStrategy
{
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

    /// Reads the parameters of the strategy from the analysis record.
    virtual void initializeFrom(const std :: shared_ptr< InputRecord > &) { }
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
};
} // end namespace oofem
#endif // equationnumberingstrategy_h
