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

#ifndef usrdeftempfield_h
#define usrdeftempfield_h

#include "structtemperatureload.h"
#include "parser.h"

///@name Input fields for UserDefinedTemperatureField
//@{
#define _IFT_UserDefinedTemperatureField_Name "usrdeftempfield"
#define _IFT_UserDefinedTemperatureField_size "size" ///< Number of field components (1 to 3; larger values are cut to 3).
#define _IFT_UserDefinedTemperatureField_t1 "t1(txyz)" ///< Expression of component 1 in x, y, z and time t.
#define _IFT_UserDefinedTemperatureField_t2 "t2(txyz)" ///< Expression of component 2 in x, y, z and time t.
#define _IFT_UserDefinedTemperatureField_t3 "t3(txyz)" ///< Expression of component 3 in x, y, z and time t.
//@}

namespace oofem {
/**
 * Class representing user defined temperature field. User input is function expression,
 * as a function of global x,y and z coordinates and time t.
 *
 * The load time function is not used here, the function provided is
 * supposed to be function of time and coordinates.
 *
 * Uses Parser class to parse given expression (a parser per evaluation, so that the elements can evaluate the field
 * in parallel). Slow but useful.
 * Temperature load as body load is typically attribute of  domain and is
 * attribute of one or more elements, given either by the elements' `bodyloads`
 * or by the `set` of the load.
 */
class UserDefinedTemperatureField : public StructuralTemperatureLoad
{
private:
    int size;
    std :: string ftExpression [ 3 ];

public:
    /**
     * Constructor. Creates temperature load function with given number, belonging to given domain.
     * @param n Load time function number
     * @param d Domain to which new object will belongs.
     */
    UserDefinedTemperatureField(int n, Domain * d) : StructuralTemperatureLoad(n, d) { }
    /// Destructor
    virtual ~UserDefinedTemperatureField() { }

    /**
     * Computes components values of temperature field at given point (coordinates given in Global c.s.).
     * taking into account corresponding load time function value respecting load response mode.
     * @param answer Component values at given point and time.
     * @param tStep Time step representing time.
     * @param coords Global coordinates, which are used to evaluate components values.
     * @param mode Determines response mode.
     */
    void computeValueAt(FloatArray &answer, TimeStep *tStep, const FloatArray &coords, ValueModeType mode) override;

    const char *giveInputRecordName() const override { return _IFT_UserDefinedTemperatureField_Name; }
    const char *giveClassName() const override { return "UserDefinedTemperatureField"; }

    void initializeFrom(const std::shared_ptr<InputRecord> &ir) override;
    void giveInputRecord(DynamicInputRecord &input) override;

private:
    /**
     * Evaluates one component of the field.
     * @param i Component number (1-based).
     * @param coords Global coordinates of the point.
     * @param time Time at which the expression is evaluated.
     * @return Value of the component.
     */
    double evaluateExpression(int i, const FloatArray &coords, double time);
};
} // end namespace oofem
#endif // usrdeftempfield_h
