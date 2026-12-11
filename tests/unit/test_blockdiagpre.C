// Unit tests of BlockDiagPreconditioner (src/core/iml/blockdiagpre.h): the node blocks found in the sparsity
// pattern of CompCol and SymCompCol matrices, and the application of the inverted blocks (threaded path: the
// systems here are small, so OOFEM_PARALLEL_LA_MIN is set to 1 before the threshold is first read).

#include "iml/blockdiagpre.h"
#include "compcol.h"
#include "symcompcol.h"
#include "floatarray.h"
#include "floatmatrix.h"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdlib>
#include <utility>
#include <vector>

using namespace oofem;

namespace {
// the threaded application of the blocks also for these small systems
const bool parallelMinSizeSet = [] {
#ifdef _WIN32
    _putenv_s("OOFEM_PARALLEL_LA_MIN", "1");
#else
    setenv("OOFEM_PARALLEL_LA_MIN", "1", 1);
#endif
    return true;
} ();

/**
 * Test matrix: "nodes" (ranges of consecutive equations) whose equations are all coupled with those of the coupled
 * nodes. Z (0-2), A (3-5), B (6-8), C (9-11), D (12-13, a node with a prescribed dof), E (14-21, 8 equations: more
 * than the largest block). Couplings: Z-B, A-B, A-C, B-C, C-D, D-E. A and B have the same rows in the lower
 * triangle below the diagonal (B, C), but different complete patterns (Z is coupled with B only), so they must not be
 * merged into one block also in the SymCompCol storage.
 * @param symmetric Symmetric values (else the upper triangle differs).
 */
FloatMatrix testMatrix(bool symmetric)
{
    const std::vector< std::pair< int, int > >nodes = { { 0, 3 }, { 3, 6 }, { 6, 9 }, { 9, 12 }, { 12, 14 }, { 14, 22 } };
    const std::vector< std::pair< int, int > >links = { { 0, 2 }, { 1, 2 }, { 1, 3 }, { 2, 3 }, { 3, 4 }, { 4, 5 } };
    const int n = 22;
    FloatMatrix A(n, n);
    auto couple = [ & ] (int p, int q) {
        for ( int i = nodes [ p ].first; i < nodes [ p ].second; i++ ) {
            for ( int j = nodes [ q ].first; j < nodes [ q ].second; j++ ) {
                double a = 1. / ( 1. + std::abs(i - j) ) + ( symmetric || i <= j ? 0. : 0.05 * ( i - j ) );
                A(i, j) = a;
            }
        }
    };
    for ( std::size_t p = 0; p < nodes.size(); p++ ) {
        couple(p, p);
    }
    for ( auto &l : links ) {
        couple(l.first, l.second);
        couple(l.second, l.first);
    }
    for ( int i = 0; i < n; i++ ) {
        A(i, i) += 10.; // well conditioned blocks
    }
    return A;
}

/// Fills the compressed column storage with the nonzeros of A (only the lower triangle if lower).
void fill(CompCol &m, const FloatMatrix &A, bool lower)
{
    const int n = A.giveNumberOfRows();
    std::vector< int >rows;
    std::vector< double >vals;
    IntArray &colptr = m.giveColPtr();
    colptr.resize(n + 1);
    for ( int j = 0; j < n; j++ ) {
        colptr [ j ] = ( int ) rows.size();
        for ( int i = lower ? j : 0; i < n; i++ ) {
            if ( A(i, j) != 0. ) {
                rows.push_back(i);
                vals.push_back(A(i, j) );
            }
        }
    }
    colptr [ n ] = ( int ) rows.size();
    IntArray &rowind = m.giveRowIndex();
    rowind.resize( ( int ) rows.size() );
    FloatArray &val = m.giveValues();
    val.resize( ( int ) vals.size() );
    for ( std::size_t k = 0; k < rows.size(); k++ ) {
        rowind [ k ] = rows [ k ];
        val [ k ] = vals [ k ];
    }
}

/// The expected blocks: the nodes, E split by the largest block size (6 + 2).
const std::vector< std::pair< int, int > >expectedBlocks = { { 0, 3 }, { 3, 6 }, { 6, 9 }, { 9, 12 }, { 12, 14 }, { 14, 20 }, { 20, 22 } };

/// y = (inverse of the block diagonal of A, or of its transpose) x, computed block by block with dense inverses.
FloatArray applyBlockInverse(const FloatMatrix &A, const FloatArray &x, bool transpose)
{
    FloatArray y(x.giveSize() );
    for ( auto &b : expectedBlocks ) {
        int s = b.second - b.first;
        FloatMatrix B(s, s), Binv;
        for ( int i = 0; i < s; i++ ) {
            for ( int j = 0; j < s; j++ ) {
                B(i, j) = transpose ? A(b.first + j, b.first + i) : A(b.first + i, b.first + j);
            }
        }
        REQUIRE(Binv.beInverseOf(B) );
        for ( int i = 0; i < s; i++ ) {
            double sum = 0.;
            for ( int j = 0; j < s; j++ ) {
                sum += Binv(i, j) * x [ b.first + j ];
            }
            y [ b.first + i ] = sum;
        }
    }
    return y;
}

FloatArray testVector(int n)
{
    FloatArray x(n);
    for ( int i = 0; i < n; i++ ) {
        x [ i ] = std::sin(1. + i);
    }
    return x;
}

double maxDifference(const FloatArray &a, const FloatArray &b)
{
    double d = 0.;
    for ( int i = 0; i < a.giveSize(); i++ ) {
        d = std::max(d, std::fabs(a [ i ] - b [ i ]) );
    }
    return d;
}
} // namespace


TEST_CASE("BlockDiagPreconditioner: node blocks of a SymCompCol matrix", "[blockdiagpre]")
{
    REQUIRE(parallelMinSizeSet);
    FloatMatrix A = testMatrix(true);
    SymCompCol m(A.giveNumberOfRows() );
    fill(m, A, true);
    BlockDiagPreconditioner M;
    M.init(m);
    // A and B are not merged although their lower triangles agree; E is split at the largest block size
    REQUIRE(M.giveNumberOfBlocks() == ( int ) expectedBlocks.size() );

    FloatArray x = testVector(A.giveNumberOfRows() ), y;
    M.solve(x, y);
    REQUIRE(maxDifference(y, applyBlockInverse(A, x, false) ) < 1.e-12);
}


TEST_CASE("BlockDiagPreconditioner: node blocks of an unsymmetric CompCol matrix", "[blockdiagpre]")
{
    REQUIRE(parallelMinSizeSet);
    FloatMatrix A = testMatrix(false);
    CompCol m(A.giveNumberOfRows() );
    fill(m, A, false);
    BlockDiagPreconditioner M;
    M.init(m);
    REQUIRE(M.giveNumberOfBlocks() == ( int ) expectedBlocks.size() );

    FloatArray x = testVector(A.giveNumberOfRows() ), y;
    M.solve(x, y);
    REQUIRE(maxDifference(y, applyBlockInverse(A, x, false) ) < 1.e-12);
    M.trans_solve(x, y);
    REQUIRE(maxDifference(y, applyBlockInverse(A, x, true) ) < 1.e-12);
}
