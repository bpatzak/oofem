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

#include "blockdiagpre.h"
#include "compcol.h"
#include "symcompcol.h"
#include "floatmatrix.h"
#include "error.h"
#include "logger.h"

#include <algorithm>
#include <cstdint>

#ifdef _OPENMP
 #include <omp.h>
#endif

namespace oofem {
namespace {
/// A well mixed 64-bit value of an equation number (splitmix64).
std::uint64_t mix(std::uint64_t x)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = ( x ^ ( x >> 30 ) ) * 0xbf58476d1ce4e5b9ULL;
    x = ( x ^ ( x >> 27 ) ) * 0x94d049bb133111ebULL;
    return x ^ ( x >> 31 );
}

/// Whether to use the OpenMP threads for a system of n equations.
bool useThreads(int n)
{
#ifdef _OPENMP
    return omp_get_max_threads() > 1 && n >= SparseMtrx :: giveParallelMinSize() && !omp_in_parallel();
#else
    ( void ) n;
    return false;
#endif
}
} // end anonymous namespace


void
BlockDiagPreconditioner :: findBlocks(const SparseMtrx &a)
{
    const int n = a.giveNumberOfRows();
    const SymCompCol *sym = dynamic_cast< const SymCompCol * >(&a);
    const CompCol *cc = sym ? nullptr : dynamic_cast< const CompCol * >(&a);

    // SymCompCol stores the lower triangle: the stored part of a column has only the rows below the diagonal, and the
    // rows above it are spread over the preceding columns. The complete pattern of each column (including the
    // diagonal) is summarized by the sum of the mixed numbers of its rows, collected in one pass over the entries.
    std::vector< std::uint64_t >patternHash;
    if ( sym ) {
        patternHash.assign(n, 0);
        for ( int k = 0; k < n; k++ ) {
            const std::uint64_t mk = mix(k);
            for ( int t = sym->col_ptr(k); t < sym->col_ptr(k + 1); t++ ) {
                const int r = sym->row_ind(t);
                patternHash [ r ] += mk;
                if ( r != k ) {
                    patternHash [ k ] += mix(r);
                }
            }
        }
    }

    // whether column j has the same pattern as column j-1 (0-based)
    auto samePattern = [sym, cc, &patternHash](int j) -> bool {
        if ( sym ) {
            // the same complete pattern (the hashes), checked exactly in the lower triangle: column j-1 without its
            // diagonal entry has the rows of column j
            if ( patternHash [ j - 1 ] != patternHash [ j ] ) {
                return false;
            }
            int b0 = sym->col_ptr(j - 1), e0 = sym->col_ptr(j), b1 = sym->col_ptr(j), e1 = sym->col_ptr(j + 1);
            if ( e0 - b0 != e1 - b1 + 1 || sym->row_ind(b0) != j - 1 ) {
                return false;
            }
            for ( int t = 0; t < e1 - b1; t++ ) {
                if ( sym->row_ind(b0 + 1 + t) != sym->row_ind(b1 + t) ) {
                    return false;
                }
            }
            return true;
        } else if ( cc ) {
            int b0 = cc->col_ptr(j - 1), e0 = cc->col_ptr(j), b1 = cc->col_ptr(j), e1 = cc->col_ptr(j + 1);
            if ( e0 - b0 != e1 - b1 ) {
                return false;
            }
            for ( int t = 0; t < e1 - b1; t++ ) {
                if ( cc->row_ind(b0 + t) != cc->row_ind(b1 + t) ) {
                    return false;
                }
            }
            return true;
        }
        return false;
    };

    blockStart.clear();
    if ( n == 0 ) {
        blockStart.push_back(0);
        return;
    }
    int start = 0;
    blockStart.push_back(start);
    for ( int j = 1; j < n; j++ ) {
        if ( j - start >= maxBlockSize || !samePattern(j) ) {
            start = j;
            blockStart.push_back(start);
        }
    }
    blockStart.push_back(n);
}


void
BlockDiagPreconditioner :: init(const SparseMtrx &a)
{
    this->findBlocks(a);
    const int nb = this->giveNumberOfBlocks();
    invOffset.resize(nb + 1);
    invOffset [ 0 ] = 0;
    for ( int k = 0; k < nb; k++ ) {
        std::size_t bs = blockStart [ k + 1 ] - blockStart [ k ];
        invOffset [ k + 1 ] = invOffset [ k ] + bs * bs;
    }
    inv.assign(invOffset [ nb ], 0.0);
    OOFEM_LOG_DEBUG("BlockDiagPreconditioner: %d equations in %d blocks\n", a.giveNumberOfRows(), nb);

    // the entries are read with SparseMtrx::at (a search in the column), which is free of side effects for the
    // compressed column storage; other matrices are read by one thread
    const bool par = useThreads( a.giveNumberOfRows() ) &&
                     ( dynamic_cast< const SymCompCol * >(&a) || dynamic_cast< const CompCol * >(&a) );
    int singular = 0; // first equation (1-based) of the first singular block found, 0 if none
#ifdef _OPENMP
 #pragma omp parallel for schedule(static) if(par)
#else
    ( void ) par;
#endif
    for ( int k = 0; k < nb; k++ ) {
        const int s = blockStart [ k ], bs = blockStart [ k + 1 ] - s;
        double *bi = inv.data() + invOffset [ k ];
        bool ok;
        if ( bs == 1 ) {
            double d = a.at(s + 1, s + 1);
            ok = d != 0.0;
            bi [ 0 ] = ok ? 1.0 / d : 0.0;
        } else {
            FloatMatrix b(bs, bs), bInv;
            for ( int r = 0; r < bs; r++ ) {
                for ( int c = 0; c < bs; c++ ) {
                    b(r, c) = a.at(s + r + 1, s + c + 1);
                }
            }
            ok = bInv.beInverseOf(b);
            for ( int r = 0; ok && r < bs; r++ ) {
                for ( int c = 0; c < bs; c++ ) {
                    bi [ r * bs + c ] = bInv(r, c);
                }
            }
        }
        if ( !ok ) {
#ifdef _OPENMP
 #pragma omp critical (blockdiagpre_singular)
#endif
            {
                if ( singular == 0 || s + 1 < singular ) {
                    singular = s + 1;
                }
            }
        }
    }
    if ( singular ) {
        OOFEM_ERROR("singular diagonal block of equations %d to %d", singular,
                    blockStart [ std::upper_bound(blockStart.begin(), blockStart.end(), singular - 1) - blockStart.begin() ]);
    }
}


void
BlockDiagPreconditioner :: apply(const FloatArray &x, FloatArray &y, bool transpose) const
{
    if ( &x == &y ) {
        FloatArray xc(x);
        this->apply(xc, y, transpose);
        return;
    }
    const int n = x.giveSize();
    const int nb = this->giveNumberOfBlocks();
    if ( blockStart.empty() ) {
        OOFEM_ERROR("preconditioner not initialized");
    } else if ( n != blockStart.back() ) {
        OOFEM_ERROR("size mismatch: %d equations, preconditioner of %d", n, blockStart.back());
    }
    y.resize(n);
    const bool par = useThreads(n);
#ifdef _OPENMP
 #pragma omp parallel for schedule(static) if(par)
#else
    ( void ) par;
#endif
    for ( int k = 0; k < nb; k++ ) {
        const int s = blockStart [ k ], bs = blockStart [ k + 1 ] - s;
        const double *bi = inv.data() + invOffset [ k ];
        for ( int r = 0; r < bs; r++ ) {
            double sum = 0.0;
            for ( int c = 0; c < bs; c++ ) {
                sum += ( transpose ? bi [ c * bs + r ] : bi [ r * bs + c ] ) * x [ s + c ];
            }
            y [ s + r ] = sum;
        }
    }
}
} // end namespace oofem
