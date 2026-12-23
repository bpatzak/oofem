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


#ifndef batchoperation_h
#define batchoperation_h

#include "matresponsemode.h"
#include "valuemodetype.h"

namespace oofem {
class TimeStep;

/**
 * Element contributions an assembler collects that the batched element path (see BatchManager) can evaluate instead
 * of the elements; BO_None for everything else, which the elements always evaluate. A batch evaluates an operation
 * only if both of its kernels support it (ElementKernel::supports, MaterialKernel::supports); its elements are
 * evaluated by the object oriented path otherwise.
 */
enum BatchOperation {
    BO_None,
    BO_InternalForces,  ///< Internal forces (InternalForceAssembler).
    BO_Tangent,         ///< Stiffness matrix (TangentAssembler), of the response mode given with it.
    BO_InertiaForces,   ///< Inertia (capacity) forces M v, v the velocities (InertiaForceAssembler).
    BO_LumpedMass,      ///< Lumped mass (capacity) vector, the row sums of M (LumpedMassVectorAssembler).
    BO_EffectiveTangent, ///< Effective tangent k K + m M, M lumped or not (EffectiveTangentAssembler).
    BO_MatrixProduct,   ///< Products of the element matrices with element vectors (VectorAssembler::giveBatchProduct).
    BO_FieldState,      ///< Field values at the integration points to the material statuses (BatchManager::updateFieldStates).
    BO_SourceTangent,   ///< Matrix N^T (ds/du) N dV of an internal source s(u) (IntSourceLHSAssembler), of the response mode given with it.
    BO_Count            ///< Number of the operations (not an operation).
};

/// A matrix operation of the batches with its parameters (see MatrixAssembler::giveBatchOperation).
struct BatchMatrixOperation {
    BatchOperation op = BO_None;
    /// Response mode of the stiffness matrix K (BO_Tangent, BO_EffectiveTangent) or of the source derivative (BO_SourceTangent).
    MatResponseMode rmode = TangentStiffness;
    /// Coefficients of BO_EffectiveTangent: k K + m M.
    double k = 1., m = 0.;
    /// BO_EffectiveTangent with the lumped M (its row sums on the diagonal).
    bool lumped = false;
};

/**
 * An element vector of BO_MatrixProduct: x = (a1 x1 + a2 x2) b, x1 the unknowns of the value mode mode1 at step1 (as
 * Element::computeVectorOf gives them), x2 those of mode2 at step2 (none if step2 is nullptr). Evaluated per entry in
 * this order, so that the vectors the object oriented path forms with FloatArray operations (e.g. alpha r_c +
 * (1 - alpha) r_p, (r_c - r_p) / dt as a product with 1 / dt) are the same.
 */
struct BatchProductVector {
    ValueModeType mode1 = VM_Total;
    TimeStep *step1 = nullptr;
    double a1 = 1.;
    ValueModeType mode2 = VM_Total;
    TimeStep *step2 = nullptr;
    double a2 = 0.;
    double b = 1.;
};

/// A term E x of BO_MatrixProduct: E = k K + m M (k K alone if m is 0, m M alone if k is 0), x a gathered vector.
struct BatchProductTerm {
    double k = 0., m = 0.;
    BatchProductVector x;
};

/**
 * The element vectors of BO_MatrixProduct: sign (E_1 x_1 + E_2 x_2), each product summed on its own and the products
 * then added, as FloatArray::beProductOf and add do. K is the stiffness of the response mode rmode, M the mass
 * (capacity) matrix, its row sums on the diagonal if lumped (as the lumped matrices of the transport elements).
 */
struct BatchProductOperation {
    /// Number of the terms (1 or 2).
    int nterms = 0;
    BatchProductTerm terms [ 2 ];
    MatResponseMode rmode = TangentStiffness;
    bool lumped = false;
    double sign = 1.;
};
} // end namespace oofem
#endif // batchoperation_h
