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

#ifndef smbatchutil_h
#define smbatchutil_h

#include <string>

namespace oofem {
class Element;
class Domain;

/**
 * Whether a stress independent strain (temperature or eigenstrain, see
 * StructuralMaterial::computeStressIndependentStrainVector_3d) may act at the integration points of the element: a
 * temperature or eigenstrain body load of the element, a temperature or eigenstrain load applied to it through a set,
 * or a temperature or eigenstrain field. Used by the material kernels of the batched path that do not take it into
 * account, to leave such elements on the object oriented path.
 * @param reason Description of what was found.
 */
bool hasStressIndependentStrain(Element &e, std::string &reason);

/// Whether a temperature or eigenstrain field is registered in the field manager of the domain's problem.
bool hasStressIndependentStrainField(Domain *d);
} // end namespace oofem
#endif // smbatchutil_h
