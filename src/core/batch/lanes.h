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


#ifndef lanes_h
#define lanes_h

#include <cmath>

/**
 * @file
 * The number type of the batched kernels: Lanes<W> holds the values of W elements (one per SIMD lane) and has the
 * arithmetic of double, lane by lane. Kinematics and material functions written as templates on the number type R
 * evaluate one element with R = double (the object oriented path) and W elements with R = Lanes<W> (the batched
 * path); every lane makes exactly the operations of the double version, so both give the same results.
 *
 * An interleaved array of the batch (value k of lane l at [k * W + l], see ElementKernel) is an array of Lanes<W>:
 * the kernels view it as such (Lanes<W> is an aggregate of W doubles, without padding).
 */

/// Forced inlining: the template functions of the kernels must be inlined into the drivers compiled for AVX2
/// (OOFEM_BATCH_CLONES), which would otherwise call a copy compiled for the baseline instruction set.
#if ( defined( __GNUC__ ) || defined( __clang__ ) ) && !defined( OOFEM_LANES_NO_VECTOR_EXT )
 #define OOFEM_FORCE_INLINE inline __attribute__( ( always_inline ) )
#elif defined( _MSC_VER )
 #define OOFEM_FORCE_INLINE __forceinline
#else
 #define OOFEM_FORCE_INLINE inline
#endif

namespace oofem {
/**
 * Values of W elements with the arithmetic of double, lane by lane (see the file description).
 *
 * With GCC and Clang the values are a vector extension type, so every operation is one vector operation (two for
 * SSE2), independently of the decisions of the vectorizer (which gives up on the large basic blocks of fully unrolled
 * element kernels); its alignment is that of double (the interleaved arrays of the batch are only 8 byte aligned) and
 * it may alias double. Elsewhere a plain array, whose loops the compiler may vectorize.
 */
#if ( defined( __GNUC__ ) || defined( __clang__ ) ) && !defined( OOFEM_LANES_NO_VECTOR_EXT )
/// The vector extension types of Lanes (a vector_size depending on a template parameter is not applied by GCC).
template< int W >
struct LanesVector;
typedef double LanesVector2 __attribute__( ( vector_size(16), aligned(8), may_alias ) );
typedef double LanesVector4 __attribute__( ( vector_size(32), aligned(8), may_alias ) );
typedef double LanesVector8 __attribute__( ( vector_size(64), aligned(8), may_alias ) );
template< >
struct LanesVector< 2 >{ typedef LanesVector2 type; };
template< >
struct LanesVector< 4 >{ typedef LanesVector4 type; };
template< >
struct LanesVector< 8 >{ typedef LanesVector8 type; };
#endif

template< int W >
struct Lanes {
#if ( defined( __GNUC__ ) || defined( __clang__ ) ) && !defined( OOFEM_LANES_NO_VECTOR_EXT )
    typedef typename LanesVector< W >::type V;
    V v;

    Lanes() = default;
    OOFEM_FORCE_INLINE Lanes(V a) : v(a) { }
    /// The same value in all lanes (so that 0. and other constants can be written as for double).
    OOFEM_FORCE_INLINE Lanes(double s) : v(V { } + s) { }
#else
    double v [ W ];

    Lanes() = default;
    /// The same value in all lanes (so that 0. and other constants can be written as for double).
    OOFEM_FORCE_INLINE Lanes(double s) {
        for ( int l = 0; l < W; l++ ) {
            v [ l ] = s;
        }
    }
#endif
    OOFEM_FORCE_INLINE double operator[](int l) const { return v [ l ]; }
};

#if ( defined( __GNUC__ ) || defined( __clang__ ) ) && !defined( OOFEM_LANES_NO_VECTOR_EXT )
 #define OOFEM_LANES_BINARY(op) \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > operator op(const Lanes< W > &a, const Lanes< W > &b) \
    { return Lanes< W >(a.v op b.v); } \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > operator op(const Lanes< W > &a, double b) \
    { return Lanes< W >(a.v op b); } \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > operator op(double a, const Lanes< W > &b) \
    { return Lanes< W >(a op b.v); } \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > &operator op##=(Lanes< W > &a, const Lanes< W > &b) \
    { a.v = a.v op b.v; return a; }
#else
 #define OOFEM_LANES_BINARY(op) \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > operator op(const Lanes< W > &a, const Lanes< W > &b) \
    { Lanes< W > r; for ( int l = 0; l < W; l++ ) { r.v [ l ] = a.v [ l ] op b.v [ l ]; } return r; } \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > operator op(const Lanes< W > &a, double b) \
    { Lanes< W > r; for ( int l = 0; l < W; l++ ) { r.v [ l ] = a.v [ l ] op b; } return r; } \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > operator op(double a, const Lanes< W > &b) \
    { Lanes< W > r; for ( int l = 0; l < W; l++ ) { r.v [ l ] = a op b.v [ l ]; } return r; } \
    template< int W > OOFEM_FORCE_INLINE Lanes< W > &operator op##=(Lanes< W > &a, const Lanes< W > &b) \
    { for ( int l = 0; l < W; l++ ) { a.v [ l ] = a.v [ l ] op b.v [ l ]; } return a; }
#endif
OOFEM_LANES_BINARY(+)
OOFEM_LANES_BINARY(-)
OOFEM_LANES_BINARY(*)
OOFEM_LANES_BINARY(/)
#undef OOFEM_LANES_BINARY

template< int W >
OOFEM_FORCE_INLINE Lanes< W >operator-(const Lanes< W > &a)
{
#if ( defined( __GNUC__ ) || defined( __clang__ ) ) && !defined( OOFEM_LANES_NO_VECTOR_EXT )
    return Lanes< W >(-a.v);
#else
    Lanes< W >r;
    for ( int l = 0; l < W; l++ ) {
        r.v [ l ] = -a.v [ l ];
    }
    return r;
#endif
}

/// |a| lane by lane (std::fabs for double).
template< int W >
OOFEM_FORCE_INLINE Lanes< W >fabs(const Lanes< W > &a)
{
    Lanes< W >r = a;
    for ( int l = 0; l < W; l++ ) {
        r.v [ l ] = std::fabs(a.v [ l ]);
    }
    return r;
}
using std::fabs;

/// View of an interleaved array (value k of lane l at [k * W + l]) as an array of Lanes<W>.
template< int W >
OOFEM_FORCE_INLINE Lanes< W > *asLanes(double *p) { return reinterpret_cast< Lanes< W > * >( p ); }
template< int W >
OOFEM_FORCE_INLINE const Lanes< W > *asLanes(const double *p) { return reinterpret_cast< const Lanes< W > * >( p ); }
} // end namespace oofem
#endif // lanes_h
