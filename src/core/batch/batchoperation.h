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

namespace oofem {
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
    BO_Count            ///< Number of the operations (not an operation).
};

/// A matrix operation of the batches with its parameters (see MatrixAssembler::giveBatchOperation).
struct BatchMatrixOperation {
    BatchOperation op = BO_None;
    /// Response mode of the stiffness matrix K (BO_Tangent, BO_EffectiveTangent).
    MatResponseMode rmode = TangentStiffness;
    /// Coefficients of BO_EffectiveTangent: k K + m M.
    double k = 1., m = 0.;
    /// BO_EffectiveTangent with the lumped M (its row sums on the diagonal).
    bool lumped = false;
};
} // end namespace oofem
#endif // batchoperation_h
