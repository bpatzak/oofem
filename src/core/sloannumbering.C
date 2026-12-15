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

#include "sloannumbering.h"
#include "sloangraph.h"
#include "timer.h"
#include "logger.h"
#include "classfactory.h"

namespace oofem {
REGISTER_EquationNumberingStrategy(SloanNumbering);

std :: vector< DofManager * >
SloanNumbering :: giveSloanOrder(Domain *d)
{
    Timer timer;
    OOFEM_LOG_INFO("\nRenumbering DOFs with Sloan's algorithm...\n");
    timer.startTimer();

    SloanGraph graph(d);
    graph.initialize();
    graph.tryParameters(0, 0);
    int initialProfile = graph.giveOptimalProfileSize();
    graph.tryParameters(2, 1);
    graph.tryParameters(1, 0);
    graph.tryParameters(5, 1);
    graph.tryParameters(10, 1);
    int optimalProfile = graph.giveOptimalProfileSize();

    timer.stopTimer();
    OOFEM_LOG_DEBUG( "Sloan's algorithm done in %.2fs\n", timer.getUtime() );
    OOFEM_LOG_DEBUG("Nominal profile %d (old) %d (new)\n", initialProfile, optimalProfile);

    std :: vector< DofManager * >order;
    graph.giveOptimalOrder(order);
    return order;
}


std :: vector< DofManager * >
SloanNumbering :: giveNumberingOrder(Domain *d, TimeStep *tStep)
{
    auto order = giveSloanOrder(d);
    auto bcDmans = giveBoundaryConditionDofManagers(d);
    order.insert( order.end(), bcDmans.begin(), bcDmans.end() );
    return order;
}
} // end namespace oofem
