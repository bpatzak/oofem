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

#ifndef blockdiagpre_h
#define blockdiagpre_h

#include "precond.h"

#include <cstddef>
#include <vector>

namespace oofem {
/**
 * Block diagonal (block Jacobi) preconditioner: the inverses of the diagonal blocks that couple the unknowns of
 * one node.
 *
 * The blocks are found in the sparsity pattern, which needs no knowledge of the dofs: consecutive equations whose
 * matrix columns have the same pattern (the dofs of one node, which are numbered consecutively and coupled to the
 * same neighbours) form one block, of at most maxBlockSize equations. (In SymCompCol, which stores the lower triangle, the complete
 * patterns are compared by a hash, and the stored parts exactly.) Equations of a node with prescribed dofs make
 * smaller blocks. The blocks are detected in CompCol and SymCompCol matrices; with other storage every equation is
 * its own block (the diagonal preconditioner).
 *
 * The blocks are inverted (in init) and applied in parallel (OpenMP) for systems of at least
 * SparseMtrx::giveParallelMinSize() equations, serially otherwise; the result does not depend on the number of
 * threads.
 */
class OOFEM_EXPORT BlockDiagPreconditioner : public Preconditioner
{
public:
    /// Largest block (6 dofs of a node of beams and shells).
    static constexpr int maxBlockSize = 6;

private:
    /// First equation (0-based) of each block, followed by the number of equations.
    std::vector< int >blockStart;
    /// Position of the inverse of each block in inv, followed by the size of inv.
    std::vector< std::size_t >invOffset;
    /// Inverses of the blocks, row by row.
    std::vector< double >inv;

    /// Groups the equations of a into blocks (fills blockStart).
    void findBlocks(const SparseMtrx &a);
    /// Computes y = M^{-1} x, or y = M^{-T} x when transpose is set.
    void apply(const FloatArray &x, FloatArray &y, bool transpose) const;

public:
    /// Constructor. The user should call initializeFrom and init services in this given order to ensure consistency.
    BlockDiagPreconditioner() : Preconditioner() { }
    virtual ~BlockDiagPreconditioner() { }

    void init(const SparseMtrx &a) override;

    void solve(const FloatArray &rhs, FloatArray &solution) const override { this->apply(rhs, solution, false); }
    void trans_solve(const FloatArray &rhs, FloatArray &solution) const override { this->apply(rhs, solution, true); }

    const char *giveClassName() const override { return "BlockDiagPre"; }

    /// Returns the number of diagonal blocks found by init.
    int giveNumberOfBlocks() const { return blockStart.empty() ? 0 : (int)blockStart.size() - 1; }
};
} // end namespace oofem
#endif // blockdiagpre_h
