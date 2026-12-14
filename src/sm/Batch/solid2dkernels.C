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
 * The element kernels of the batched path for the plane stress elements: instances of Solid2dKernel, registered for
 * the element classes, with the geometry and interpolation of their fixed size loops (giveSmallStrainLoop). The
 * number of integration points is that of the default rule of the element (elements with another one stay on the
 * object oriented path).
 */
#include "sm/Batch/solid2dkernel.h"
#include "sm/Elements/PlaneStress/planstrss.h"
#include "sm/Elements/PlaneStress/trplanstrss.h"
#include "sm/Elements/PlaneStress/qplanstrss.h"
#include "sm/Elements/PlaneStress/qtrplstr.h"
#include "sm/Elements/PlaneStress/q9planstrss.h"
#include "fei2dquadlin.h"
#include "fei2dtrlin.h"
#include "fei2dquadquad.h"
#include "fei2dtrquad.h"
#include "fei2dquadbiquad.h"
#include "classfactory.h"

namespace oofem {
/**
 * PlaneStress2d: 4-node quadrilateral, 2x2 integration points; with PlaneStress2d_reducedShearIntegration (the
 * default) the shear term at the element center, as the element's loop.
 */
#ifdef PlaneStress2d_reducedShearIntegration
class PlaneStress2dKernel : public Solid2dKernel< PlaneStress2d, FEI2dQuadLin, IsoGeometry2d< 4 >, 4, true >
#else
class PlaneStress2dKernel : public Solid2dKernel< PlaneStress2d, FEI2dQuadLin, IsoGeometry2d< 4 >, 4 >
#endif
{
public:
    PlaneStress2dKernel() : Solid2dKernel("PlaneStress2d") { }
};

/// TrPlaneStress2d: linear triangle, 1 integration point (closed form geometry, Tri3Geometry).
class TrPlaneStress2dKernel : public Solid2dKernel< TrPlaneStress2d, FEI2dTrLin, Tri3Geometry, 1 >
{
public:
    TrPlaneStress2dKernel() : Solid2dKernel("TrPlaneStress2d") { }
};

/// QPlaneStress2d: 8-node quadrilateral, 2x2 integration points.
class QPlaneStress2dKernel : public Solid2dKernel< QPlaneStress2d, FEI2dQuadQuad, IsoGeometry2d< 8 >, 4 >
{
public:
    QPlaneStress2dKernel() : Solid2dKernel("QPlaneStress2d") { }
};

/// QTrPlaneStress2d: 6-node triangle, 4 integration points.
class QTrPlaneStress2dKernel : public Solid2dKernel< QTrPlaneStress2d, FEI2dTrQuad, IsoGeometry2d< 6 >, 4 >
{
public:
    QTrPlaneStress2dKernel() : Solid2dKernel("QTrPlaneStress2d") { }
};

/// Q9PlaneStress2d: 9-node quadrilateral, 2x2 integration points.
class Q9PlaneStress2dKernel : public Solid2dKernel< Q9PlaneStress2d, FEI2dQuadBiQuad, IsoGeometry2d< 9 >, 4 >
{
public:
    Q9PlaneStress2dKernel() : Solid2dKernel("Q9PlaneStress2d") { }
};

REGISTER_ElementKernel(PlaneStress2dKernel, "PlaneStress2d")
REGISTER_ElementKernel(TrPlaneStress2dKernel, "TrPlaneStress2d")
REGISTER_ElementKernel(QPlaneStress2dKernel, "QPlaneStress2d")
REGISTER_ElementKernel(QTrPlaneStress2dKernel, "QTrPlaneStress2d")
REGISTER_ElementKernel(Q9PlaneStress2dKernel, "Q9PlaneStress2d")
} // end namespace oofem
