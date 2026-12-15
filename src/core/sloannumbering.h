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

#ifndef sloannumbering_h
#define sloannumbering_h

#include "equationnumberingstrategy.h"

#define _IFT_SloanNumbering_Name "sloan" ///< Name of the strategy (the value of eqnumbering)

namespace oofem {
/**
 * Equation numbering by Sloan's profile reduction (SloanGraph; S. W. Sloan, An algorithm for profile and wavefront
 * reduction of sparse matrices, Int. J. Numer. Meth. Engng. 23 (1986) 239-251) of the graph of the dof managers of
 * the domain and the internal dof managers of the elements; the internal dof managers of the boundary conditions,
 * which are not in the graph, are placed before their last coupled dof manager or after all (placemultipliers, see
 * addBoundaryConditionDofManagers). Selected by eqnumbering sloan, or by profileopt 1 (and in serial analyses without
 * profileopt). It does not work in parallel analyses, where it is used only on request.
 */
class OOFEM_EXPORT SloanNumbering : public EquationNumberingStrategy
{
public:
    SloanNumbering() = default;

    std :: vector< DofManager * >giveNumberingOrder(Domain *d, TimeStep *tStep) override;

    const char *giveClassName() const override { return "SloanNumbering"; }
    const char *giveInputRecordName() const override { return _IFT_SloanNumbering_Name; }

    /// The dof managers of the domain and the internal dof managers of the elements in Sloan's order.
    static std :: vector< DofManager * >giveSloanOrder(Domain *d);
};
} // end namespace oofem
#endif // sloannumbering_h
