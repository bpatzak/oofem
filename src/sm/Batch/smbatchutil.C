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

#include "sm/Batch/smbatchutil.h"
#include "sm/Loads/structtemperatureload.h"
#include "sm/Loads/structeigenstrainload.h"
#include "element.h"
#include "domain.h"
#include "engngm.h"
#include "load.h"
#include "bctracker.h"
#include "fieldmanager.h"
#include "intarray.h"

namespace oofem {
bool
hasStressIndependentStrainField(Domain *d)
{
    FieldManager *fm = d->giveEngngModel()->giveContext()->giveFieldManager();
    return fm->giveField(FT_Temperature) || fm->giveField(FT_EigenStrain);
}


bool
hasStressIndependentStrain(Element &e, std::string &reason)
{
    Domain *d = e.giveDomain();
    // body loads of the element (see StructuralElement::computeResultingIPTemperatureAt, ...EigenstrainAt)
    for ( int n : * e.giveBodyLoadArray() ) {
        bcValType t = d->giveLoad(n)->giveBCValType();
        if ( t == TemperatureBVT || t == EigenstrainBVT ) {
            reason = "temperature or eigenstrain load";
            return true;
        }
    }
    // loads applied through sets
    for ( const auto &entry : d->giveBCTracker()->getElementRecords( e.giveNumber() ) ) {
        GeneralBoundaryCondition *bc = d->giveBc(entry.bcNumber);
        if ( dynamic_cast< StructuralTemperatureLoad * >( bc ) || dynamic_cast< StructuralEigenstrainLoad * >( bc ) ) {
            reason = "temperature or eigenstrain load";
            return true;
        }
    }
    if ( hasStressIndependentStrainField(d) ) {
        reason = "temperature or eigenstrain field";
        return true;
    }
    return false;
}
} // end namespace oofem
