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
#include "sm/Elements/3D/qspace.h"
#include "sm/Elements/3D/qtrspace.h"
#include "sm/Elements/3D/lwedge.h"
#include "sm/Elements/3D/qwedge.h"
#include "fei3dhexalin.h"
#include "fei3dhexaquad.h"
#include "fei3dtetlin.h"
#include "fei3dtetquad.h"
#include "fei3dwedgelin.h"
#include "fei3dwedgequad.h"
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

/// QSpace: 20-node hexahedron, 3x3x3 integration points.
class QSpaceKernel : public Solid3dKernel< QSpace, FEI3dHexaQuad, IsoGeometry3d< 20 >, 27 >
{
public:
    QSpaceKernel() : Solid3dKernel("QSpace") { }
};

/// QTRSpace: 10-node tetrahedron, 4 integration points.
class QTRSpaceKernel : public Solid3dKernel< QTRSpace, FEI3dTetQuad, IsoGeometry3d< 10 >, 4 >
{
public:
    QTRSpaceKernel() : Solid3dKernel("QTRSpace") { }
};

/// LWedge: 6-node wedge, 6 integration points (3 in the triangle x 2).
class LWedgeKernel : public Solid3dKernel< LWedge, FEI3dWedgeLin, IsoGeometry3d< 6 >, 6 >
{
public:
    LWedgeKernel() : Solid3dKernel("LWedge") { }
};

/// QWedge: 15-node wedge, 9 integration points.
class QWedgeKernel : public Solid3dKernel< QWedge, FEI3dWedgeQuad, IsoGeometry3d< 15 >, 9 >
{
public:
    QWedgeKernel() : Solid3dKernel("QWedge") { }
};

REGISTER_ElementKernel(LSpaceKernel, "LSpace")
REGISTER_ElementKernel(LTRSpaceKernel, "LTRSpace")
REGISTER_ElementKernel(QSpaceKernel, "QSpace")
REGISTER_ElementKernel(QTRSpaceKernel, "QTRSpace")
REGISTER_ElementKernel(LWedgeKernel, "LWedge")
REGISTER_ElementKernel(QWedgeKernel, "QWedge")
} // end namespace oofem
