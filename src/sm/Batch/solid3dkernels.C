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


/*
 * The element kernels of the batched path for the 3D solid elements: instances of Solid3dKernel, registered for the
 * element classes. The number of integration points is that of the default rule of the element (elements with
 * another one stay on the object oriented path).
 */
#include "sm/Batch/solid3dkernel.h"
#include "sm/Elements/3D/lspace.h"
#include "sm/Elements/3D/ltrspace.h"
#include "fei3dhexalin.h"
#include "fei3dtetlin.h"
#include "classfactory.h"

namespace oofem {
/// LSpace: 8-node hexahedron, 2x2x2 integration points.
class LSpaceKernel : public Solid3dKernel< LSpace, FEI3dHexaLin, IsoGeometry3d< 8 >, 8 >
{
public:
    LSpaceKernel() : Solid3dKernel("LSpace") { }
};

/// LTRSpace: linear tetrahedron, 1 integration point (closed form geometry, Tet4Geometry).
class LTRSpaceKernel : public Solid3dKernel< LTRSpace, FEI3dTetLin, Tet4Geometry, 1 >
{
public:
    LTRSpaceKernel() : Solid3dKernel("LTRSpace") { }
};

REGISTER_ElementKernel(LSpaceKernel, "LSpace")
REGISTER_ElementKernel(LTRSpaceKernel, "LTRSpace")
} // end namespace oofem
