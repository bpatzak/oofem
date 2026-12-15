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

#include "equationnumberingstrategy.h"
#include "domain.h"
#include "element.h"
#include "generalboundarycondition.h"
#include "dynamicinputrecord.h"
#include "engngm.h"

namespace oofem {
void
EquationNumberingStrategy :: giveInputRecord(DynamicInputRecord &input)
{
    input.setField(std :: string( this->giveInputRecordName() ), _IFT_EngngModel_eqNumbering);
}


std :: vector< DofManager * >
EquationNumberingStrategy :: giveInputOrder(Domain *d)
{
    std :: vector< DofManager * >order;
    order.reserve( d->giveNumberOfDofManagers() );
    for ( auto &dman : d->giveDofManagers() ) {
        order.push_back( dman.get() );
    }
    for ( auto &elem : d->giveElements() ) {
        int n = elem->giveNumberOfInternalDofManagers();
        for ( int k = 1; k <= n; k++ ) {
            order.push_back( elem->giveInternalDofManager(k) );
        }
    }
    return order;
}


std :: vector< DofManager * >
EquationNumberingStrategy :: giveBoundaryConditionDofManagers(Domain *d)
{
    std :: vector< DofManager * >bcDmans;
    for ( auto &bc : d->giveBcs() ) {
        int n = bc->giveNumberOfInternalDofManagers();
        for ( int k = 1; k <= n; k++ ) {
            bcDmans.push_back( bc->giveInternalDofManager(k) );
        }
    }
    return bcDmans;
}
} // end namespace oofem
