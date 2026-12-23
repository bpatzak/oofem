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
 *               Copyright (C) 1993 - 2026   Borek Patzak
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

#ifndef parallelerrorguard_h
#define parallelerrorguard_h

#include <atomic>
#include <exception>
#ifdef _OPENMP
 #include <omp.h>
#endif

namespace oofem {
/**
 * Carries an exception (e.g. OOFEM_ERROR, which throws RuntimeException) out of an OpenMP parallel region.
 *
 * An exception must not leave a parallel region, a worksharing loop or a critical section: it ends the program
 * through std::terminate (the error is not raised to the caller, e.g. a Python script, and threads failing at the
 * same time print their messages concurrently), and a thread leaving a loop early leaves the others waiting at its
 * barrier. So every iteration of the loop catches what it throws and gives it to the guard, the following
 * iterations are skipped (failed()), and after the region rethrow() raises the first captured exception in the
 * calling thread, as the serial loop would have done:
 * @code
 * ParallelErrorGuard errors;
 * #pragma omp parallel for
 * for ( int i = 1; i <= n; i++ ) {
 *     if ( errors.failed() ) {
 *         continue;
 *     }
 *     try {
 *         ... // may throw
 *     } catch ( ... ) {
 *         errors.capture();
 *     }
 * }
 * errors.rethrow();
 * @endcode
 * With several threads, the exception raised is the first one captured, which need not be that of the lowest
 * iteration; when iterations throw exceptions of different types (e.g. a ConvergenceException, which a caller may
 * handle by a shorter step, and a RuntimeException), the type raised may differ from run to run. The exception keeps
 * its type, so a caller handling it (e.g. by reducing the step) sees it as in a serial run. A lock or a critical
 * section inside the try block must not be left by the exception: use a scoped lock (OmpLockGuard) or catch inside
 * the critical section.
 */
class ParallelErrorGuard
{
    std :: exception_ptr first;
    std :: atomic< bool > anyFailed { false };

public:
    /// True after an iteration failed: the remaining iterations may be skipped.
    bool failed() const { return anyFailed.load(std :: memory_order_relaxed); }

    /// Keeps the exception being handled, if it is the first one (call it in a catch block).
    void capture() noexcept
    {
#ifdef _OPENMP
 #pragma omp critical (oofem_parallelerrorguard)
#endif
        {
            if ( !first ) {
                first = std :: current_exception();
            }
        }
        anyFailed.store(true, std :: memory_order_relaxed);
    }

    /// Returns the first captured exception (null if none) and resets the guard (call it after the parallel region).
    std :: exception_ptr take() noexcept
    {
        std :: exception_ptr e = first;
        first = nullptr;
        anyFailed.store(false, std :: memory_order_relaxed);
        return e;
    }

    /// Rethrows the first captured exception, if any (call it after the parallel region), and resets the guard.
    void rethrow()
    {
        if ( std :: exception_ptr e = this->take() ) {
            std :: rethrow_exception(e);
        }
    }
};

#ifdef _OPENMP
/// Holds an OpenMP lock for its lifetime, so that an exception does not leave the lock set (no lock: does nothing).
class OmpLockGuard
{
    omp_lock_t *lock;

public:
    explicit OmpLockGuard(omp_lock_t *l) : lock(l) { if ( lock ) { omp_set_lock(lock); } }
    ~OmpLockGuard() { if ( lock ) { omp_unset_lock(lock); } }
    OmpLockGuard(const OmpLockGuard &) = delete;
    OmpLockGuard &operator=(const OmpLockGuard &) = delete;
};
#endif
} // end namespace oofem
#endif // parallelerrorguard_h
