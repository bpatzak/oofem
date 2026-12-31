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

#include "usrdeftempfield.h"
#include "parser.h"
#include "timestep.h"
#include "classfactory.h"
#include "dynamicinputrecord.h"

#include <iomanip>
#include <limits>
#include <sstream>

namespace oofem {
REGISTER_BoundaryCondition(UserDefinedTemperatureField);

double
UserDefinedTemperatureField :: evaluateExpression(int i, const FloatArray &coords, double time)
{
    // A fresh string for every evaluation: appending to one buffer glued the next expression onto
    // the previous one ("...;10x=..."), which broke size > 1 and the incremental mode.
    std :: ostringstream buff;
    buff << std :: setprecision(std :: numeric_limits< double > :: max_digits10);
    buff << "x=" << coords.at(1) << ";y=" << coords.at(2) << ";z=" << coords.at(3) <<
        ";t=" << time << ";" << ftExpression [ i - 1 ];
    // a parser of its own: the elements evaluate the field in parallel (OpenMP), and a shared parser keeps the state of
    // the expression being parsed ("primary expected" when two threads parse at once)
    Parser parser;
    int err;
    double result = parser.eval(buff.str().c_str(), err);
    if ( err ) {
        OOFEM_ERROR("parser syntax error in t%d(txyz) \"%s\"", i, ftExpression [ i - 1 ].c_str() );
    }
    return result;
}


void
UserDefinedTemperatureField :: computeValueAt(FloatArray &answer, TimeStep *tStep, const FloatArray &coords, ValueModeType mode)
// Returns the value of the receiver at time and given position respecting the mode.
{
    if ( ( mode != VM_Incremental ) && ( mode != VM_Total ) ) {
        OOFEM_ERROR("unknown mode (%s)", __ValueModeTypeToString(mode) );
    }

    answer.resize(this->size);
    answer.zero();
    // switched off by isimposedtimefunction: here, as the elements' bodyloads call this directly (only the loads of a
    // set are checked by the element)
    if ( !this->isImposed(tStep) ) {
        return;
    }
    for ( int i = 1; i <= size; i++ ) {
        answer.at(i) = this->evaluateExpression(i, coords, tStep->giveTargetTime() );
        if ( ( mode == VM_Incremental ) && ( !tStep->isTheFirstStep() ) ) {
            answer.at(i) -= this->evaluateExpression(i, coords, tStep->giveTargetTime() - tStep->giveTimeIncrement() );
        }
    }
}


void
UserDefinedTemperatureField :: initializeFrom(const std::shared_ptr<InputRecord> &ir)
{
    // The expressions are functions of time themselves, so the load time function and the load
    // components of Load are not used, and Load::initializeFrom (which requires both) is not
    // called. The fields of GeneralBoundaryCondition that still apply are read here; without
    // `set` a field assigned to elements through a set was silently not applied.
    timeFunction = 0;
    isImposedTimeFunction = 0;
    set = 0;
    IR_GIVE_OPTIONAL_FIELD(ir, timeFunction, _IFT_GeneralBoundaryCondition_timeFunct);
    IR_GIVE_OPTIONAL_FIELD(ir, isImposedTimeFunction, _IFT_GeneralBoundaryCondition_isImposedTimeFunct);
    IR_GIVE_OPTIONAL_FIELD(ir, set, _IFT_GeneralBoundaryCondition_set);

    IR_GIVE_FIELD(ir, size, _IFT_UserDefinedTemperatureField_size);
    if ( size > 3 ) {
        size = 3;
    }

    if ( size > 0 ) {
        IR_GIVE_FIELD(ir, ftExpression [ 0 ], _IFT_UserDefinedTemperatureField_t1);
    }

    if ( size > 1 ) {
        IR_GIVE_FIELD(ir, ftExpression [ 1 ], _IFT_UserDefinedTemperatureField_t2);
    }

    if ( size > 2 ) {
        IR_GIVE_FIELD(ir, ftExpression [ 2 ], _IFT_UserDefinedTemperatureField_t3);
    }
}


void
UserDefinedTemperatureField :: giveInputRecord(DynamicInputRecord &input)
{
    FEMComponent :: giveInputRecord(input);
    if ( timeFunction > 0 ) {
        input.setField(timeFunction, _IFT_GeneralBoundaryCondition_timeFunct);
    }
    if ( isImposedTimeFunction > 0 ) {
        input.setField(isImposedTimeFunction, _IFT_GeneralBoundaryCondition_isImposedTimeFunct);
    }
    if ( set > 0 ) {
        input.setField(set, _IFT_GeneralBoundaryCondition_set);
    }
    input.setField(size, _IFT_UserDefinedTemperatureField_size);
    const char *keys [ 3 ] = {
        _IFT_UserDefinedTemperatureField_t1, _IFT_UserDefinedTemperatureField_t2, _IFT_UserDefinedTemperatureField_t3
    };
    for ( int i = 0; i < size; i++ ) {
        input.setField(ftExpression [ i ], keys [ i ]);
    }
}
} // end namespace oofem
