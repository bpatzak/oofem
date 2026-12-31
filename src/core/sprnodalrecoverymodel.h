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

#ifndef sprnodalrecoverymodel_h
#define sprnodalrecoverymodel_h

#include "nodalrecoverymodel.h"
#include "interface.h"

#define _IFT_SPRNodalRecoveryModel_Name "spr"

namespace oofem {
class GaussPoint;
class SPRNodalRecoveryModelInterface;
class ProcessCommunicator;

enum SPRPatchType {
    SPRPatchType_none = 0,
    SPRPatchType_2dxy = 1,
    SPRPatchType_3dBiLin,
    SPRPatchType_2dquadratic,
    SPRPatchType_3dBiQuadratic
};

/**
 * The Superconvergent Patch Recovery (SPR) nodal recovery model is based on paper of Zienkiewicz and Zhu
 * "The Superconvergent Patch recovery and Posteriori Error Estimates. Part 1: The Recovery Technique",
 * Int. Journal for Num. Meth in Engng, vol. 33, 1331-1364, 1992.
 * The recovery uses local discrete least square smoothing over an element patch surrounding the particular
 * node considered.
 */
class OOFEM_EXPORT SPRNodalRecoveryModel : public NodalRecoveryModel
{
protected:
    /**
     * Helper structure to pass required arguments to packing/unpacking functions
     * needed in parallel mode
     */
    struct parallelStruct {
        FloatArray *dofManValues;
        IntArray *dofManPatchCount;
        IntArray *regionNodalNumbers;
        int regionValSize;
        parallelStruct(FloatArray *a, IntArray *b, IntArray *c, int d) :
            dofManValues(a), dofManPatchCount(b), regionNodalNumbers(c), regionValSize(d) { }
    };

public:
    /// Constructor.
    SPRNodalRecoveryModel(Domain * d);
    /// Destructor.
    virtual ~SPRNodalRecoveryModel();

    int recoverValues(Set elementSet, InternalStateType type, TimeStep *tStep) override;

    const char *giveClassName() const override { return "SPRNodalRecoveryModel"; }

private:
    /**
     * Initializes the region table indicating regions to skip.
     * @param regionMap Region table, the nonzero entry for region indicates region to skip due to
     * unsupported elements or incompatible value size
     * @param regionTypes SPRPatchType of each region.
     * @param type Determines the type of internal variable to be recovered
     */
    void initRegionMap(IntArray &regionMap, IntArray &regionTypes, InternalStateType type);

    void determinePatchAssemblyPoints(IntArray &pap, SPRPatchType regType, Set &elemset);
    void initPatch(IntArray &patchElems, IntArray &dofManToDetermine, IntArray &pap, int papNumber, Set &elementList);
    /// The local elements of the region that share the patch assembly point papNumber (the elements of its patch).
    void initPatchElements(IntArray &patchElems, int papNumber, Set &elementList);
    /**
     * Fits the patch polynomial to the integration point values of the patch elements (least squares).
     * Integration points without the value, or with a value of another size than the region one (set by
     * the first value found), are skipped, as are their polynomial terms.
     * @param a Polynomial coefficients, one column per value component.
     * @param center Center of the integration points of the patch (the coordinates the patch type uses: x, y for
     * the 2D types, x, y, z for the 3D ones).
     * @param axes Transformation to the local coordinates of the fit, xi = axes (x - center): the principal axes of
     * the integration points, each scaled by the extent of the points along it. The polynomial is fitted in these
     * coordinates (the bases of all patch types are complete polynomials, so the space of the fit is the same), and
     * the least squares matrix is scaled by its diagonal, so that elongated or rotated patches are as well
     * conditioned as square ones (determineValuesFromPatch evaluates the polynomial so).
     * @param nValues Number of the integration point values of the patch that enter the fit.
     * @param patchElems Elements of the patch.
     * @param regionValSize Size of the recovered value, set by the first value found when zero.
     * @param nSkipped Incremented for each integration point value of another size (counted per patch).
     * @param regType Patch type.
     * @param type Recovered value.
     * @param tStep Time step.
     * @return True if the patch determines the polynomial: at least as many integration points with the value as
     * the polynomial has coefficients and a regular scaled least squares matrix (pivot tolerance 1e-10: e.g. the
     * points of two quadratic quadrilaterals side by side lie on two lines, which do not determine the square term
     * across them); otherwise the patch must not be used (recoverValues drops a patch with enough values from the
     * assembly points and leaves its nodes to the neighbouring patches).
     */
    bool computePatch(FloatMatrix &a, FloatArray &center, FloatMatrix &axes, int &nValues, IntArray &patchElems, int &regionValSize, int &nSkipped,
                      SPRPatchType regType, InternalStateType type, TimeStep *tStep);
    void determineValuesFromPatch(FloatArray &dofManValues, IntArray &dofManCount,
                                  IntArray &regionNodalNumbers, IntArray &dofManToDetermine,
                                  const FloatMatrix &a, const FloatArray &center, const FloatMatrix &axes,
                                  SPRPatchType type);
    void computePolynomialTerms(FloatArray &P, const FloatArray &coords, SPRPatchType type);
    int  giveNumberOfUnknownPolynomialCoefficients(SPRPatchType regType);
    SPRPatchType determinePatchType(Set &elementList);

#ifdef __MPI_PARALLEL_MODE
    /**
     * Adds the contributions of the remote partitions to the shared nodes: the sums of the patch values and the
     * numbers of patches. The partitions send the size of their values (0: no contribution); a partition without
     * the value takes the received size (regionValSize is updated), values of another size are ignored.
     */
    void exchangeDofManValues(FloatArray &dofManValues,
                              IntArray &dofManPatchCount, IntArray &regionNodalNumbers,
                              int &regionValSize);
    int packSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm);
    int unpackSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm);
#endif
};

/**
 * The element interface required by SPRNodalRecoveryModel.
 */
class OOFEM_EXPORT SPRNodalRecoveryModelInterface : public Interface
{
public:
    /// Constructor.
    SPRNodalRecoveryModelInterface() { }

    /// @name The element interface required by SPRNodalRecoveryModelInterface
    //@{
    virtual void SPRNodalRecoveryMI_giveSPRAssemblyPoints(IntArray &pap) = 0;
    virtual void SPRNodalRecoveryMI_giveDofMansDeterminedByPatch(IntArray &answer, int pap) = 0;
    virtual int SPRNodalRecoveryMI_giveNumberOfIP() = 0;
    virtual SPRPatchType SPRNodalRecoveryMI_givePatchType() = 0;
    /**
     * The point at which the value of an integration point enters the fit of the patch: by default the global
     * coordinates of the point (Element::computeGlobalCoordinates of its sub-patch coordinates). A shell gives the
     * point of its mid-surface: the polynomial of the patch is in the coordinates of the mid-surface, and the points
     * through the thickness would make it fit the variation through the thickness.
     * @param answer The global coordinates.
     * @param element The element of the point (the one that derives from this interface).
     * @param gp The integration point.
     */
    virtual void SPRNodalRecoveryMI_computeIPGlobalCoordinates(Coordinates &answer, Element *element, GaussPoint *gp);
    //@}
};

/**
 * SPRNodalRecoveryModelInterface of the 8- and 9-node quadrilaterals (corner nodes 1-4, the midpoints of the edges
 * 1-2, 2-3, 3-4, 4-1 as nodes 5-8, the center node 9 of the 9-node element), with the quadratic patch: the patch
 * assembly points are the corners; the patch of a corner determines the corner, the midpoints of its two edges and
 * the center, whose values are averaged over the patches that determine them (as the quadratic triangles do).
 * The patch of a corner on an edge of the mesh, whose points do not determine the quadratic polynomial, is dropped,
 * and its nodes are determined by the patches of the inner corners of its elements.
 * An element derives from it and gives it itself.
 */
class OOFEM_EXPORT SPRQuadraticQuadInterface : public SPRNodalRecoveryModelInterface
{
    Element *element;

public:
    /// @param e The element (8 or 9 nodes).
    SPRQuadraticQuadInterface(Element *e) : element(e) { }

    void SPRNodalRecoveryMI_giveSPRAssemblyPoints(IntArray &pap) override;
    void SPRNodalRecoveryMI_giveDofMansDeterminedByPatch(IntArray &answer, int pap) override;
    /// The number of points of the default integration rule of the element.
    int SPRNodalRecoveryMI_giveNumberOfIP() override;
    SPRPatchType SPRNodalRecoveryMI_givePatchType() override { return SPRPatchType_2dquadratic; }
};
} // end namespace oofem
#endif // sprnodalrecoverymodel_h
