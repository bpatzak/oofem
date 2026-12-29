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
 * The element kernels of the batched path for the transport elements with one unknown per node: instances of
 * TransportKernel, registered for the element classes (by their giveClassName). The number of integration points is
 * that of the default rule of the element (elements with another one stay on the object oriented path).
 */
#include "tm/Batch/transportkernel.h"
#include "tm/Elements/brick1_ht.h"
#include "tm/Elements/qbrick1_ht.h"
#include "tm/Elements/qquad1_ht.h"
#include "tm/Elements/quad1_ht.h"
#include "tm/Elements/quadaxisym1_ht.h"
#include "tm/Elements/qwedge_ht.h"
#include "tm/Elements/tetrah1_ht.h"
#include "tm/Elements/tr1_ht.h"
#include "tm/Elements/traxisym1_ht.h"
#include "tm/Elements/wedge_ht.h"
#include "fei3dhexalin.h"
#include "fei3dhexaquad.h"
#include "fei3dtetlin.h"
#include "fei3dwedgelin.h"
#include "fei3dwedgequad.h"
#include "fei2dquadlin.h"
#include "fei2dquadquad.h"
#include "fei2dtrlin.h"
#include "classfactory.h"

namespace oofem {
/// Brick1_ht: 8-node hexahedron, heat, 2x2x2 points.
class Brick1_htKernel : public TransportKernel< Brick1_ht, FEI3dHexaLin, IsoGeometry3d< 8 >, 8, TransportVolume :: Plain >
{
public:
    Brick1_htKernel() : TransportKernel("Brick1_ht") { }
};

/// Brick1_mt: 8-node hexahedron, mass, 2x2x2 points.
class Brick1_mtKernel : public TransportKernel< Brick1_mt, FEI3dHexaLin, IsoGeometry3d< 8 >, 8, TransportVolume :: Plain >
{
public:
    Brick1_mtKernel() : TransportKernel("Brick1_mt") { }
};

/// QBrick1_ht: 20-node hexahedron, heat, 3x3x3 points.
class QBrick1_htKernel : public TransportKernel< QBrick1_ht, FEI3dHexaQuad, IsoGeometry3d< 20 >, 27, TransportVolume :: Plain >
{
public:
    QBrick1_htKernel() : TransportKernel("QBrick1_ht") { }
};

/// QBrick1_mt: 20-node hexahedron, mass, 3x3x3 points.
class QBrick1_mtKernel : public TransportKernel< QBrick1_mt, FEI3dHexaQuad, IsoGeometry3d< 20 >, 27, TransportVolume :: Plain >
{
public:
    QBrick1_mtKernel() : TransportKernel("QBrick1_mt") { }
};

/// Tetrah1_ht: linear tetrahedron, heat, 1 point, the capacity on 4 points.
class Tetrah1_htKernel : public TransportKernel< Tetrah1_ht, FEI3dTetLin, Tet4Geometry, 1, TransportVolume :: Plain, 4 >
{
public:
    Tetrah1_htKernel() : TransportKernel("Tetrah1_ht") { }
};

/// Wedge_ht: 6-node wedge, heat, 6 points.
class Wedge_htKernel : public TransportKernel< Wedge_ht, FEI3dWedgeLin, IsoGeometry3d< 6 >, 6, TransportVolume :: Plain >
{
public:
    Wedge_htKernel() : TransportKernel("Wedge_ht") { }
};

/// QWedge_ht: 15-node wedge, heat, 6 points.
class QWedge_htKernel : public TransportKernel< QWedge_ht, FEI3dWedgeQuad, IsoGeometry3d< 15 >, 6, TransportVolume :: Plain >
{
public:
    QWedge_htKernel() : TransportKernel("QWedge_ht") { }
};

/// Quad1_ht: 4-node quadrilateral, heat, 2x2 points.
class Quad1_htKernel : public TransportKernel< Quad1_ht, FEI2dQuadLin, IsoGeometry2d< 4 >, 4, TransportVolume :: Thickness >
{
public:
    Quad1_htKernel() : TransportKernel("Quad1_ht") { }
};

/// Quad1_mt: 4-node quadrilateral, mass, 2x2 points.
class Quad1_mtKernel : public TransportKernel< Quad1_mt, FEI2dQuadLin, IsoGeometry2d< 4 >, 4, TransportVolume :: Thickness >
{
public:
    Quad1_mtKernel() : TransportKernel("Quad1_mt") { }
};

/// QQuad1_ht: 8-node quadrilateral, heat, 2x2 points.
class QQuad1_htKernel : public TransportKernel< QQuad1_ht, FEI2dQuadQuad, IsoGeometry2d< 8 >, 4, TransportVolume :: Thickness >
{
public:
    QQuad1_htKernel() : TransportKernel("QQuad1_ht") { }
};

/// QQuad1_mt: 8-node quadrilateral, mass, 2x2 points.
class QQuad1_mtKernel : public TransportKernel< QQuad1_mt, FEI2dQuadQuad, IsoGeometry2d< 8 >, 4, TransportVolume :: Thickness >
{
public:
    QQuad1_mtKernel() : TransportKernel("QQuad1_mt") { }
};

/// Tr1_ht: linear triangle, heat, 1 point, the capacity on 3 points.
class Tr1_htKernel : public TransportKernel< Tr1_ht, FEI2dTrLin, Tri3Geometry, 1, TransportVolume :: Thickness, 3 >
{
public:
    Tr1_htKernel() : TransportKernel("Tr1_htElement") { }
};

/// Tr1_mt: linear triangle, mass, 1 point, the capacity on 3 points.
class Tr1_mtKernel : public TransportKernel< Tr1_mt, FEI2dTrLin, Tri3Geometry, 1, TransportVolume :: Thickness, 3 >
{
public:
    Tr1_mtKernel() : TransportKernel("Tr1_mt") { }
};

/// QuadAxisym1_ht: axisymmetric 4-node quadrilateral, heat, 2x2 points.
class QuadAxisym1_htKernel : public TransportKernel< QuadAxisym1_ht, FEI2dQuadLin, IsoGeometry2d< 4 >, 4, TransportVolume :: Radius >
{
public:
    QuadAxisym1_htKernel() : TransportKernel("QuadAxisym1_ht") { }
};

/// QuadAxisym1_mt: axisymmetric 4-node quadrilateral, mass, 2x2 points.
class QuadAxisym1_mtKernel : public TransportKernel< QuadAxisym1_mt, FEI2dQuadLin, IsoGeometry2d< 4 >, 4, TransportVolume :: Radius >
{
public:
    QuadAxisym1_mtKernel() : TransportKernel("QuadAxisym1_mt") { }
};

/// TrAxisym1_ht: axisymmetric linear triangle, heat, 1 point, the capacity on 6 points.
class TrAxisym1_htKernel : public TransportKernel< TrAxisym1_ht, FEI2dTrLin, Tri3Geometry, 1, TransportVolume :: Radius, 6 >
{
public:
    TrAxisym1_htKernel() : TransportKernel("TrAxisym1_htElement") { }
};

/// TrAxisym1_mt: axisymmetric linear triangle, mass, 1 point, the capacity on 6 points.
class TrAxisym1_mtKernel : public TransportKernel< TrAxisym1_mt, FEI2dTrLin, Tri3Geometry, 1, TransportVolume :: Radius, 6 >
{
public:
    TrAxisym1_mtKernel() : TransportKernel("TrAxisym1_mt") { }
};

REGISTER_ElementKernel(Brick1_htKernel, "Brick1_ht")
REGISTER_ElementKernel(Brick1_mtKernel, "Brick1_mt")
REGISTER_ElementKernel(QBrick1_htKernel, "QBrick1_ht")
REGISTER_ElementKernel(QBrick1_mtKernel, "QBrick1_mt")
REGISTER_ElementKernel(Tetrah1_htKernel, "Tetrah1_ht")
REGISTER_ElementKernel(Wedge_htKernel, "Wedge_ht")
REGISTER_ElementKernel(QWedge_htKernel, "QWedge_ht")
REGISTER_ElementKernel(Quad1_htKernel, "Quad1_ht")
REGISTER_ElementKernel(Quad1_mtKernel, "Quad1_mt")
REGISTER_ElementKernel(QQuad1_htKernel, "QQuad1_ht")
REGISTER_ElementKernel(QQuad1_mtKernel, "QQuad1_mt")
REGISTER_ElementKernel(Tr1_htKernel, "Tr1_htElement")
REGISTER_ElementKernel(Tr1_mtKernel, "Tr1_mt")
REGISTER_ElementKernel(QuadAxisym1_htKernel, "QuadAxisym1_ht")
REGISTER_ElementKernel(QuadAxisym1_mtKernel, "QuadAxisym1_mt")
REGISTER_ElementKernel(TrAxisym1_htKernel, "TrAxisym1_htElement")
REGISTER_ElementKernel(TrAxisym1_mtKernel, "TrAxisym1_mt")
} // end namespace oofem
