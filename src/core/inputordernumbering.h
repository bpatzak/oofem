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

#ifndef inputordernumbering_h
#define inputordernumbering_h

#include "equationnumberingstrategy.h"

#define _IFT_InputOrderNumbering_Name "input" ///< Name of the strategy (the value of eqnumbering)

namespace oofem {
/**
 * Equation numbering in the input order: the dof managers of the domain, then the internal dof managers of the
 * elements; those of the boundary conditions (Lagrange multipliers, ...) are placed before their last coupled dof
 * manager or after all (placemultipliers, see addBoundaryConditionDofManagers). Selected by eqnumbering input, or by
 * profileopt 0 (and in parallel analyses without profileopt).
 */
class OOFEM_EXPORT InputOrderNumbering : public EquationNumberingStrategy
{
public:
    InputOrderNumbering() = default;

    std :: vector< DofManager * >giveNumberingOrder(Domain *d, TimeStep *tStep) override;

    const char *giveClassName() const override { return "InputOrderNumbering"; }
    const char *giveInputRecordName() const override { return _IFT_InputOrderNumbering_Name; }
};
} // end namespace oofem
#endif // inputordernumbering_h
