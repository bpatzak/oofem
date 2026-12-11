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
 * The geometry and kinematics are those of the interpolation and the element family, IsoGeometry3d<8> and Solid3d<8>
 * (src/sm/Elements/elementtraits.h), evaluated with the number type Lanes<BatchLanes> by Solid3dBatch: the Jacobian,
 * its determinant and inverse and dN/dx are formed by the steps of the fixed size interpolation kernel
 * FEI3dHexaLin::evaldNdx, so they are the same; the products with B use its structure (three nonzeros per column)
 * instead of the dense 6x24 matrix, so the results differ from the generic object oriented ones only by rounding, and
 * are the same as those of LSpace::giveInternalForcesVector (Solid3dLoop).
 *
 * Geometry data of an element (giveGeometrySize values): for each integration point the inverse of the transposed
 * Jacobian (3 x 3, row by row) and the volume dV = |det J| w (IsoGeometry3d::geometry); dN/dx is formed from them
 * where it is used. The stored geometry takes 10 values per integration point.
 *
 * The drivers of the kernel are compiled also for AVX2 (OOFEM_BATCH_CLONES).
 */
class LSpaceKernel : public ElementKernel
{
public:
    static const int NN = 8, NIP = 8, NDOF = 24, GEO_IP = 10;

protected:
    /// Node coordinates of the elements (24 per element).
    std::vector< double >coords;
    /// Weights of the integration points (taken from the first element).
    double ipWeights [ NIP ];
    /// Derivatives dN/dxi at the integration points (rows d/dxi, d/deta, d/dzeta).
    double dNdxi [ NIP ] [ 3 ] [ NN ];

public:
    const char *giveName() const override { return "LSpace"; }
    GradientMeasure giveGradientMeasure() const override { return GradientMeasure::SmallStrain3d; }
    int giveNumberOfIPs() const override { return NIP; }
    int giveNumberOfDofs() const override { return NDOF; }
    int giveGeometrySize() const override { return NIP * GEO_IP; }

    bool accepts(Element &e, std::string &reason) const override;
    void initialize(const std::vector< Element * > &elements) override;

    void computeGeometry(const int *elements, double *geo) const override;
    void computeGradients(const double *geo, const double *ue, double *grad) const override;
    void computeForces(const double *geo, const double *stress, double *fe) const override;
    void computeStiffness(const double *geo, const double *D, bool symmetric, double *Ke) const override;
};
} // end namespace oofem
#endif // lspacekernel_h
