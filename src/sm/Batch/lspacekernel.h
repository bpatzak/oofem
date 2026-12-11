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

#ifndef lspacekernel_h
#define lspacekernel_h

#include "batch/batchkernels.h"

#include <vector>

namespace oofem {
/**
 * Element kernel of the batched path (see ElementKernel) for LSpace: 8-node hexahedron with 2x2x2 integration points,
 * small strains (GradientMeasure::SmallStrain3d).
 *
 * It accepts the elements whose object oriented evaluation is the fixed size path of LSpace (see
 * LSpace::giveInternalForcesVector): exactly LSpace, small strains, no material orientation, no reduced shear
 * integration, one integration rule of 8 points, and in addition no activity time function, no local coordinate
 * system of the dofs and no AL formulation.
 *
 * The shape function derivatives and det J are evaluated by the fixed size interpolation kernel of the object oriented
 * path (FEI3dHexaLin::evaldNdx), from the node coordinates kept by the kernel; the products with B use its structure
 * (three nonzeros per column) instead of the dense 6x24 matrix, so the results differ from the object oriented ones
 * only by rounding.
 *
 * Geometry data of an element (giveGeometrySize values): for each integration point the derivatives dN/dx (3 x 8, row
 * by row) and the volume dV = |det J| w.
 */
class LSpaceKernel : public ElementKernel
{
public:
    static const int NN = 8, NIP = 8, NDOF = 24, GEO_IP = 3 * NN + 1;

protected:
    /// Node coordinates of the elements (24 per element).
    std::vector< double >coords;
    /// Natural coordinates and weights of the integration points (taken from the first element).
    double ipCoords [ NIP ] [ 3 ], ipWeights [ NIP ];

public:
    const char *giveName() const override { return "LSpace"; }
    GradientMeasure giveGradientMeasure() const override { return GradientMeasure::SmallStrain3d; }
    int giveNumberOfIPs() const override { return NIP; }
    int giveNumberOfDofs() const override { return NDOF; }
    int giveGeometrySize() const override { return NIP * GEO_IP; }

    bool accepts(Element &e, std::string &reason) const override;
    void initialize(const std::vector< Element * > &elements) override;

    void computeGeometry(int e, double *geo) const override;
    void computeGradients(const double *geo, const double *ue, double *grad) const override;
    void computeForces(const double *geo, const double *stress, double *fe) const override;
    void computeStiffness(const double *geo, const double *D, bool symmetric, FloatMatrix &Ke) const override;
};
} // end namespace oofem
#endif // lspacekernel_h
