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

#ifndef zznodalrecoverymodel_h
#define zznodalrecoverymodel_h

#include "nodalrecoverymodel.h"
#include "interface.h"

#include <utility>
#include <vector>

#define _IFT_ZZNodalRecoveryModel_Name "zz"

namespace oofem {
class GaussPoint;
class ZZNodalRecoveryModelInterface;
class ProcessCommunicator;

/**
 * The nodal recovery model based on paper of Zienkiewicz and Zhu "A Simple Estimator and Adaptive
 * Procedure for Practical Engineering Analysis". The recovery is based
 * on nodal averaging or projection process in which it is assumed that the stress @f$ \sigma_\star @f$ is
 * interpolated by the same function as the displacement.
 *
 * The projection solves @f$ M \sigma_\star = \int N^{\mathrm{T}} \sigma \,\mathrm{d}\Omega @f$ with
 * @f$ M = \int N^{\mathrm{T}} N \,\mathrm{d}\Omega @f$. By default (stype 1) M is lumped, see
 * ZZNodalRecoveryModelInterface::ZZNodalRecoveryMI_computeLumpedProjection; the recovered value is then a
 * positive weighted average of the integration point values. With consistent = true (stype 3) the
 * consistent M is assembled and solved by the conjugate gradient method, which is more accurate at stress
 * peaks (an L2 projection) at the cost of a linear solve per recovered variable.
 */
class OOFEM_EXPORT ZZNodalRecoveryModel : public NodalRecoveryModel
{
protected:
    /**
     * Helper structure to pass required arguments to packing/unpacking functions
     * needed in parallel mode.
     */
    struct parallelStruct {
        FloatArray *lhs;
        FloatMatrix *rhs;
        IntArray *regionNodalNumbers;
        parallelStruct(FloatArray *a, FloatMatrix *b, IntArray *c) :
            lhs(a), rhs(b), regionNodalNumbers(c) { }
    };

public:
    /**
     * Constructor.
     * @param d Domain.
     * @param consistent If true, the consistent N^T N matrix is used instead of the lumped one.
     */
    ZZNodalRecoveryModel(Domain * d, bool consistent = false);
    /// Destructor.
    virtual ~ZZNodalRecoveryModel();

    int recoverValues(Set elementSet, InternalStateType type, TimeStep *tStep) override;

    const char *giveClassName() const override { return "ZZNodalRecoveryModel"; }

protected:
    /// If true, the consistent N^T N matrix is assembled and solved (stype 3), otherwise it is lumped (stype 1).
    bool consistent = false;
    /// Set once the fallback to the lumped projection in a parallel run has been reported.
    bool parallelFallbackReported = false;

private:
    /**
     * Solves the consistent projection M x = b for all columns of rhs by the Jacobi preconditioned
     * conjugate gradient method; M is the assembled consistent N^T N matrix of the region.
     * @param rows Sparse rows of M: (column, value) pairs, 0-based, sorted and merged.
     * @param rhs Right-hand sides (region dof managers x value size); overwritten by the solution.
     * @return False if the iterations did not converge.
     */
    bool solveConsistentProjection(const std::vector< std::vector< std::pair< int, double > > > &rows, FloatMatrix &rhs);

    /**
     * Initializes the region table indicating regions to skip.
     * @param regionMap Region table, the nonzero entry for region indicates region to skip due to
     * unsupported elements or incompatible value size.
     * @param type Determines the type of internal variable to be recovered.
     */
    void initRegionMap(IntArray &regionMap, InternalStateType type);

#ifdef __MPI_PARALLEL_MODE
    /**
     * Adds the contributions of the remote partitions to the shared nodes. The partitions send the number of
     * value components (0: no contribution); a partition without the value takes the received size (rhs is
     * resized), values of another size are ignored together with their weight.
     */
    void exchangeDofManValues(FloatArray &lhs, FloatMatrix &rhs, IntArray &rn);
    int packSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm);
    int unpackSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm);
#endif
};

/**
 * The element interface required by ZZNodalRecoveryModel.
 */
class OOFEM_EXPORT ZZNodalRecoveryModelInterface : public Interface
{
private:
    Element *element;

public:
    /// Constructor
    ZZNodalRecoveryModelInterface(Element *element): element(element) { }

    /// @name The element interface required by ZZNodalRecoveryModel
    //@{
    /**
     * Computes the element contribution to @f$ \int_\Omega N^{\mathrm{T}}\alpha\;\mathrm{d}\Omega @f$,
     * where @f$ \alpha @f$ is quantity to be recovered (for example stress or strain vector).
     * The size of answer should be recordSize*numberofDofManagers.
     * @param answer Contains the result.
     * @param type Determines the type of internal variable to be recovered.
     * @param tStep Time step.
     * @param frame Frame of the integration point values (Element::giveIPValueInFrame).
     * @return true if ok, false if type not supported
     */
    virtual bool ZZNodalRecoveryMI_computeNValProduct(FloatMatrix &answer, InternalStateType type, TimeStep *tStep, IPValueFrame frame);
    /**
     * Computes the element contribution to @f$\int_\Omega N^{\mathrm{T}} \cdot N\;\mathrm{d}\Omega @f$ term.
     * The size of answer should be [recordSize*numberofDofManagers].
     * @param answer Contain diagonalized result (row sums).
     * @param type Determines the type of internal variable to be recovered.
     */
    virtual void ZZNodalRecoveryMI_computeNNMatrix(FloatArray &answer, InternalStateType type);
    /**
     * Computes the element contributions of the lumped projection: the lumped
     * @f$ \int N^{\mathrm{T}} N \,\mathrm{d}\Omega @f$ and the matching right-hand side.
     * Row-sum lumping (ZZNodalRecoveryMI_computeNNMatrix and ZZNodalRecoveryMI_computeNValProduct) is used
     * when all row sums @f$ \int N_i \,\mathrm{d}\Omega @f$ are positive, which holds for linear elements.
     * Otherwise (quadratic elements, whose row sums are zero for the 6-node triangle and negative for the
     * 8-node serendipity quadrilateral at the corner nodes) the HRZ lumping of Hinton, Rock and Zienkiewicz
     * (Earthquake Eng. Struct. Dyn. 4 (1976) 245-249) is used: the weights are
     * @f$ c \int N_i^2 \,\mathrm{d}\Omega @f$ with c preserving the element volume, and the right-hand side
     * @f$ c \int N_i^2 \sigma \,\mathrm{d}\Omega @f$ uses the same weights, so that the recovered value is a
     * positive weighted average of the integration point values and constant fields are reproduced.
     * @param lhs Lumped matrix, one value per element dof manager.
     * @param rhs Right-hand side, element dof managers x value size.
     * @param type Determines the type of internal variable to be recovered.
     * @param tStep Time step.
     * @param frame Frame of the integration point values (Element::giveIPValueInFrame).
     * @return False if the type is not supported by the element.
     */
    virtual bool ZZNodalRecoveryMI_computeLumpedProjection(FloatArray &lhs, FloatMatrix &rhs, InternalStateType type, TimeStep *tStep,
                                                           IPValueFrame frame);
    /**
     * Computes the consistent @f$ \int N^{\mathrm{T}} N \,\mathrm{d}\Omega @f$ matrix with an integration
     * rule exact for the product of two shape functions on an undistorted element.
     * The default implementation needs the element's default integration rule to be on the integration domain
     * of its interpolation (so that computeVolumeAround accepts the points of the new rule); otherwise, e.g. for
     * shells integrated through the thickness, it returns false and ZZNodalRecoveryModel uses the element's
     * lumped contribution (ZZNodalRecoveryMI_computeLumpedProjection) in the consistent system.
     * @param answer Square matrix, size given by the number of shape functions of the element interpolation.
     * @param type Determines the type of internal variable to be recovered.
     * @return False if the consistent matrix is not available for the element.
     */
    virtual bool ZZNodalRecoveryMI_computeConsistentNNMatrix(FloatMatrix &answer, InternalStateType type);
    //@}
};
} // end namespace oofem
#endif // zznodalrecoverymodel_h
