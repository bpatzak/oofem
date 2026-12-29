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
 * The element kernels of the batched path for the plane stress, plane strain and axisymmetric elements: instances of
 * Solid2dKernel, registered for the element classes, with the geometry and interpolation of their fixed size loops
 * (giveSmallStrainLoop). The number of integration points is that of the default rule of the element (elements with
 * another one stay on the object oriented path).
 */
#include "sm/Batch/solid2dkernel.h"
#include "sm/Elements/PlaneStress/planstrss.h"
#include "sm/Elements/PlaneStress/trplanstrss.h"
#include "sm/Elements/PlaneStress/qplanstrss.h"
#include "sm/Elements/PlaneStress/qtrplstr.h"
#include "sm/Elements/PlaneStress/q9planstrss.h"
#include "sm/Elements/PlaneStrain/quad1planestrain.h"
#include "sm/Elements/PlaneStrain/trplanestrain.h"
#include "sm/Elements/PlaneStrain/qplanestrain.h"
#include "sm/Elements/PlaneStrain/qtrplanestrain.h"
#include "sm/Elements/Axisymmetry/axisymm3d.h"
#include "sm/Elements/Axisymmetry/l4axisymm.h"
#include "sm/Elements/Axisymmetry/q4axisymm.h"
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
class PlaneStress2dKernel : public Solid2dKernel< PlaneStress2d, FEI2dQuadLin, IsoGeometry2d< 4 >, 3, 4, true >
#else
class PlaneStress2dKernel : public Solid2dKernel< PlaneStress2d, FEI2dQuadLin, IsoGeometry2d< 4 >, 3, 4 >
#endif
{
public:
    PlaneStress2dKernel() : Solid2dKernel("PlaneStress2d") { }
};

/// TrPlaneStress2d: linear triangle, 1 integration point (closed form geometry, Tri3Geometry).
class TrPlaneStress2dKernel : public Solid2dKernel< TrPlaneStress2d, FEI2dTrLin, Tri3Geometry, 3, 1 >
{
public:
    TrPlaneStress2dKernel() : Solid2dKernel("TrPlaneStress2d") { }
};

/// QPlaneStress2d: 8-node quadrilateral, 2x2 integration points.
class QPlaneStress2dKernel : public Solid2dKernel< QPlaneStress2d, FEI2dQuadQuad, IsoGeometry2d< 8 >, 3, 4 >
{
public:
    QPlaneStress2dKernel() : Solid2dKernel("QPlaneStress2d") { }
};

/// QTrPlaneStress2d: 6-node triangle, 4 integration points.
class QTrPlaneStress2dKernel : public Solid2dKernel< QTrPlaneStress2d, FEI2dTrQuad, IsoGeometry2d< 6 >, 3, 4 >
{
public:
    QTrPlaneStress2dKernel() : Solid2dKernel("QTrPlaneStress2d") { }
};

/// Q9PlaneStress2d: 9-node quadrilateral, 2x2 integration points.
class Q9PlaneStress2dKernel : public Solid2dKernel< Q9PlaneStress2d, FEI2dQuadBiQuad, IsoGeometry2d< 9 >, 3, 4 >
{
public:
    Q9PlaneStress2dKernel() : Solid2dKernel("Q9PlaneStress2d") { }
};

/**
 * Quad1PlaneStrain: 4-node quadrilateral, 2x2 integration points; with Quad1PlaneStrain_reducedShearIntegration (off by
 * default) the shear term at the element center, as the element's loop. With
 * Quad1PlaneStrain_reducedVolumetricIntegration the element has no fixed size loop, and accepts refuses it.
 */
#ifdef Quad1PlaneStrain_reducedShearIntegration
class Quad1PlaneStrainKernel : public Solid2dKernel< Quad1PlaneStrain, FEI2dQuadLin, IsoGeometry2d< 4 >, 4, 4, true >
#else
class Quad1PlaneStrainKernel : public Solid2dKernel< Quad1PlaneStrain, FEI2dQuadLin, IsoGeometry2d< 4 >, 4, 4 >
#endif
{
public:
    Quad1PlaneStrainKernel() : Solid2dKernel("Quad1PlaneStrain") { }
};

/// TrPlaneStrain: linear triangle, 1 integration point (closed form geometry, Tri3Geometry).
class TrPlaneStrainKernel : public Solid2dKernel< TrPlaneStrain, FEI2dTrLin, Tri3Geometry, 4, 1 >
{
public:
    TrPlaneStrainKernel() : Solid2dKernel("TrPlaneStrain") { }
};

/// QPlaneStrain: 8-node quadrilateral, 2x2 integration points.
class QPlaneStrainKernel : public Solid2dKernel< QPlaneStrain, FEI2dQuadQuad, IsoGeometry2d< 8 >, 4, 4 >
{
public:
    QPlaneStrainKernel() : Solid2dKernel("QPlaneStrain") { }
};

/// QTrPlaneStrain: 6-node triangle, 4 integration points.
class QTrPlaneStrainKernel : public Solid2dKernel< QTrPlaneStrain, FEI2dTrQuad, IsoGeometry2d< 6 >, 4, 4 >
{
public:
    QTrPlaneStrainKernel() : Solid2dKernel("QTrPlaneStrain") { }
};

/// Axisymm3d: linear triangle, 1 integration point (the default rule; elements with nip 4 or 7 stay on the object
/// oriented path).
class Axisymm3dKernel : public Solid2dKernel< Axisymm3d, FEI2dTrLin, AxiGeometry2d< Tri3Geometry >, 6, 1 >
{
public:
    Axisymm3dKernel() : Solid2dKernel("Axisymm3d") { }
};

/// L4Axisymm: 4-node quadrilateral, 2x2 integration points, the hoop and shear rows at the element center.
class L4AxisymmKernel : public Solid2dKernel< L4Axisymm, FEI2dQuadLin, AxiGeometry2d< IsoGeometry2d< 4 > >, 6, 4, true >
{
public:
    L4AxisymmKernel() : Solid2dKernel("L4Axisymm") { }
};

/// Q4Axisymm: 8-node quadrilateral, 2x2 integration points, all rows of B at the points (the default nipfish 4; with
/// nipfish 1, the hoop and shear rows at the element center, the elements stay on the object oriented path).
class Q4AxisymmKernel : public Solid2dKernel< Q4Axisymm, FEI2dQuadQuad, AxiGeometry2d< IsoGeometry2d< 8 > >, 6, 4, false >
{
public:
    Q4AxisymmKernel() : Solid2dKernel("Q4Axisymm") { }
};

REGISTER_ElementKernel(PlaneStress2dKernel, "PlaneStress2d")
REGISTER_ElementKernel(TrPlaneStress2dKernel, "TrPlaneStress2d")
REGISTER_ElementKernel(QPlaneStress2dKernel, "QPlaneStress2d")
REGISTER_ElementKernel(QTrPlaneStress2dKernel, "QTrPlaneStress2d")
REGISTER_ElementKernel(Q9PlaneStress2dKernel, "Q9PlaneStress2d")
REGISTER_ElementKernel(Quad1PlaneStrainKernel, "Quad1PlaneStrain")
REGISTER_ElementKernel(TrPlaneStrainKernel, "TrPlaneStrain")
REGISTER_ElementKernel(QPlaneStrainKernel, "QPlaneStrain")
REGISTER_ElementKernel(QTrPlaneStrainKernel, "QTrPlaneStrain")
REGISTER_ElementKernel(Axisymm3dKernel, "Axisymm3d")
REGISTER_ElementKernel(L4AxisymmKernel, "L4Axisymm")
REGISTER_ElementKernel(Q4AxisymmKernel, "Q4Axisymm")
} // end namespace oofem
