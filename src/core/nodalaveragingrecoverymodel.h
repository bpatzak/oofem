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

#ifndef nodalaveragingrecoverymodel_h
#define nodalaveragingrecoverymodel_h

#include "nodalrecoverymodel.h"
#include "interface.h"

#define _IFT_NodalAveragingRecoveryModel_Name "nodalaverage"

namespace oofem {
class GaussPoint;
class ProcessCommunicator;

/**
 * The nodal recovery model based on nodal averaging. The recovery is based
 * on nodal averaging or projection process in which element contributions are averaged
 * at node with the same weight.
 *
 * An element gives its value at a node through NodalAveragingRecoveryModelInterface. A continuum element without the
 * interface (its natural coordinates span the space of its interpolation and of the domain) gives the value of a
 * linear polynomial in its natural coordinates fitted to the values of its integration points by least squares (the
 * average with fewer points than coefficients), at the natural coordinates of the node (FEInterpolation::global2local;
 * as LSpace does it). Other elements (beams, shells, interface and contact elements without the interface) are
 * ignored.
 */
class OOFEM_EXPORT NodalAveragingRecoveryModel : public NodalRecoveryModel
{
protected:
    /**
     * Helper structure to pass required arguments to packing/unpacking functions
     * needed in parallel mode
     */
    struct parallelStruct {
        FloatArray *lhs;
        IntArray *regionDofMansConnectivity;
        IntArray *regionNodalNumbers;
        int regionValSize;
        parallelStruct(FloatArray *a, IntArray *b, IntArray *c, int d) :
            lhs(a), regionDofMansConnectivity(b), regionNodalNumbers(c), regionValSize(d) { }
    };

public:
    /// Constructor.
    NodalAveragingRecoveryModel(Domain * d);
    /// Destructor.
    virtual ~NodalAveragingRecoveryModel();

    int recoverValues(Set elementSet, InternalStateType type, TimeStep *tStep) override;

    const char *giveClassName() const override { return "NodalAveragingRecoveryModel"; }

    /**
     * The linear least squares fit of the values of an element without the interface (see the class description).
     * @param coeff The coefficients (rows: 1, then the natural coordinates; columns: the value components).
     * @param element The element.
     * @param type The internal variable.
     * @param tStep Time step.
     * @param frame Frame of the values (Element::giveIPValueInFrame).
     * @return False if the element is not a continuum element with an interpolation (see the class description) or
     * does not give the variable.
     */
    static bool fitIPValues(FloatMatrix &coeff, Element *element, InternalStateType type, TimeStep *tStep,
                            IPValueFrame frame);
    /**
     * The value of the fit of fitIPValues at a node of the element.
     * @param answer The value.
     * @param coeff The coefficients of fitIPValues.
     * @param element The element.
     * @param node Element node number.
     * Where the natural coordinates of the node cannot be found, the constant term (the average).
     */
    static void evaluateFitAtNode(FloatArray &answer, const FloatMatrix &coeff, Element *element, int node);

private:
#ifdef __MPI_PARALLEL_MODE
    /**
     * Adds the contributions of the remote partitions to the shared nodes. The partitions send the size of their
     * values (0: no contribution); a partition without the value takes the received size (regionValSize is
     * updated), values of another size are ignored.
     */
    void exchangeDofManValues(FloatArray &lhs, IntArray &regionDofMansConnectivity, IntArray &regionNodalNumbers,
                              int &regionValSize);
    int packSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm);
    int unpackSharedDofManData(parallelStruct *s, ProcessCommunicator &processComm);
#endif
};

/**
 * The element interface required by NodalAvergagingRecoveryModel.
 */
class OOFEM_EXPORT NodalAveragingRecoveryModelInterface : public Interface
{
public:
    /// Constructor
    NodalAveragingRecoveryModelInterface() { }

    /// @name The element interface required by NodalAveragingRecoveryModel
    //@{
    /**
     * Computes the element value in given node.
     * @param answer Contains the result.
     * @param node Element node number.
     * @param type Determines the type of internal variable to be recovered.
     * @param tStep Time step.
     * @param frame Frame of the value: the element takes the integration point values in it
     * (Element::giveIPValueInFrame) before it computes the nodal value.
     */
    virtual void NodalAveragingRecoveryMI_computeNodalValue(FloatArray &answer, int node,
                                                            InternalStateType type, TimeStep *tStep, IPValueFrame frame) = 0;
    //@}
};
} // end namespace oofem
#endif // nodalaveragingrecoverymodel_h
