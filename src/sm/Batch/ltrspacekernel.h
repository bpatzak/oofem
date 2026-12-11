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


#ifndef ltrspacekernel_h
#define ltrspacekernel_h

#include "batch/batchkernels.h"

#include <vector>

namespace oofem {
/**
 * Element kernel of the batched path (see ElementKernel) for LTRSpace: linear tetrahedron with 1 integration point,
 * small strains (GradientMeasure::SmallStrain3d).
 *
 * It accepts the elements whose object oriented evaluation is the fixed size loop of LTRSpace (see
 * LTRSpace::giveInternalForcesVector): exactly LTRSpace, small strains, one integration rule of one point, and in
 * addition no material orientation, no activity time function, no local coordinate system of the dofs, no AL
 * formulation and a positive volume (the object oriented path stops with an error otherwise).
 *
 * The geometry and kinematics are those of LTRSpace::giveInternalForcesVector (Solid3dLoop), Tet4Geometry and
 * Solid3d<4> (src/sm/Elements/elementtraits.h), evaluated with the number type Lanes<BatchLanes> by Solid3dBatch, so
 * the results are the same as on the object oriented path.
 *
 * Geometry data of an element (giveGeometrySize values): dN/dx (constant, 12 values) and the volume dV of the
 * integration point (Tet4Geometry::geometry).
 *
 * The drivers of the kernel are compiled also for AVX2 (OOFEM_BATCH_CLONES).
 */
class LTRSpaceKernel : public ElementKernel
{
public:
    static const int NN = 4, NIP = 1, NDOF = 12, GEO_IP = 13;

protected:
    /// Node coordinates of the elements (12 per element).
    std::vector< double >coords;
    /// Weight of the integration point (taken from the first element).
    double ipWeights [ NIP ];
    /// dN/dxi (not used by the closed form geometry, see Tet4Geometry).
    double dNdxi [ NIP ] [ 3 ] [ NN ];

public:
    const char *giveName() const override { return "LTRSpace"; }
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
#endif // ltrspacekernel_h
