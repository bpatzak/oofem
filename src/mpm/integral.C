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
#include "integral.h"
#include "mpm.h"
#include "set.h"
#include "intarray.h"
#include "domain.h"
#include "sparsemtrx.h"
#include "engngm.h"
#include "dof.h"
#include "connectivitytable.h"
#include "threadprivatevector.h"
#include "parallelerrorguard.h"
#include "unknownnumberingscheme.h"
#include "perfscope.h"
#include "material.h"

#include <algorithm>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace oofem {

namespace {
/// The code numbers of the term of an integral on an element (see Integral::getElementTermCodeNumbers).
struct ElementCodes {
    IntArray locr, locc;
    /// The dof ids of the rows (for the norms of the rhs contributions).
    IntArray rowDofIDs;
};

/**
 * The elements of a group of integrals (see Integral::groupByElement), the code numbers of the members acting on
 * them and their colouring for the lock-free assembly of matrices, kept for a group (its integrals in order), a
 * numbering scheme (location cache slot) and an equation numbering (Dof::giveNumberingEpoch). The code numbers depend
 * on the equation numbering only; building them for every assembly made the assembly of the built-in terms about 1.25
 * times slower (q1 plate, mpmnonstationaryproblem, 1 and 8 threads). The colouring is built when first needed.
 */
struct GroupLayout {
    std::vector< const Integral * > integrals;
    int slot = -1;
    long epoch = -1;
    std::vector< std::pair< Element*, std::vector<int> > > elements;
    /// The code numbers of each element of elements, for each of its members in the same order.
    std::vector< std::vector< ElementCodes > > codes;
    /// Whether the elements are evaluated in parallel (see concurrentEvaluation).
    bool concurrent = true;
    bool colored = false;
    /// Indices into elements of each colour.
    std::vector< IntArray > colors;
};

/**
 * Whether the elements can be evaluated in parallel with a gain: not if any material of their domains is evaluated
 * under a lock (Material::supportsConcurrentEvaluation, the python materials), whose evaluations from several
 * threads only contend for it, many times slower than serial ones.
 */
bool concurrentEvaluation(const std::vector< std::pair< Element*, std::vector<int> > > &elements)
{
    Domain *checked = nullptr;
    for ( const auto &el : elements ) {
        Domain *d = el.first->giveDomain();
        if ( d != checked ) {
            for ( int i = 1; i <= d->giveNumberOfMaterialModels(); i++ ) {
                if ( !d->giveMaterial(i)->supportsConcurrentEvaluation() ) {
                    return false;
                }
            }
            checked = d;
        }
    }
    return true;
}

/// The layouts of the groups assembled so far (a model has a few: its lhs, rhs, residual groups).
std::vector< GroupLayout > groupLayouts;

/// Computes the code numbers of the members of a group on the elements of a layout (see GroupLayout::codes).
void computeGroupCodes(std::vector< std::vector< ElementCodes > > &codes, const std::vector< std::pair< Element*, std::vector<int> > > &elements,
                       const std::vector< Integral::GroupMember > &group, const UnknownNumberingScheme &s)
{
    codes.resize( elements.size() );
    for ( std::size_t k = 0; k < elements.size(); k++ ) {
        const auto &[elem, members] = elements [ k ];
        codes [ k ].resize( members.size() );
        for ( std::size_t j = 0; j < members.size(); j++ ) {
            const Integral *integral = group [ members [ j ] ].integral;
            ElementCodes &c = codes [ k ] [ j ];
            integral->getElementTermCodeNumbers(c.locr, c.locc, elem, *integral->term, s, & c.rowDofIDs);
        }
    }
}

/// (Re)builds a layout for the current equation numbering epoch: its elements, code numbers, and no colouring yet.
void buildGroupLayout(GroupLayout &l, const std::vector< Integral::GroupMember > &group, const UnknownNumberingScheme &s, long epoch)
{
    l.elements = Integral::groupByElement(group);
    computeGroupCodes(l.codes, l.elements, group, s);
    l.concurrent = concurrentEvaluation(l.elements);
    l.colored = false;
    l.colors.clear();
    l.epoch = epoch;
}

#ifdef DEBUG
/**
 * Debug builds verify the cached code numbers on every use, so that a change of the equation numbering or of the
 * DOFs which does not update Dof::giveNumberingEpoch() is detected by the regression tests.
 */
void checkGroupCodes(const GroupLayout &l, const std::vector< Integral::GroupMember > &group, const UnknownNumberingScheme &s)
{
    std::vector< std::vector< ElementCodes > > check;
    computeGroupCodes(check, l.elements, group, s);
    auto same = [] (const IntArray &a, const IntArray &b) {
        return a.giveSize() == b.giveSize() && std :: equal( a.begin(), a.end(), b.begin() );
    };
    for ( std::size_t k = 0; k < check.size(); k++ ) {
        for ( std::size_t j = 0; j < check [ k ].size(); j++ ) {
            const ElementCodes &a = check [ k ] [ j ], &b = l.codes [ k ] [ j ];
            if ( !same(a.locr, b.locr) || !same(a.locc, b.locc) || !same(a.rowDofIDs, b.rowDofIDs) ) {
                OOFEM_ERROR("Stale cached code numbers of element %d (scheme slot %d)", l.elements [ k ].first->giveNumber(), l.slot);
            }
        }
    }
}
#endif

/**
 * The layout of a group (see GroupLayout), built or rebuilt if needed; nullptr if the scheme has no location cache
 * slot (a custom numbering, which may change without notice). Called outside of parallel regions.
 */
GroupLayout *giveGroupLayout(const std::vector< Integral::GroupMember > &group, const UnknownNumberingScheme &s)
{
    int slot = s.giveLocationCacheSlot();
    if ( slot < 0 ) {
        return nullptr;
    }
    std::vector< const Integral * > integrals;
    for ( const auto &m : group ) {
        integrals.push_back(m.integral);
    }
    long epoch = Dof :: giveNumberingEpoch();
    for ( auto &l : groupLayouts ) {
        if ( l.slot == slot && l.integrals == integrals ) {
            if ( l.epoch != epoch ) { // renumbered: the code numbers and the colours (from them) are stale
                buildGroupLayout(l, group, s, epoch);
            }
#ifdef DEBUG
            checkGroupCodes(l, group, s);
#endif
            return & l;
        }
    }
    // layouts of an older numbering would be rebuilt when used again, those of deleted models never are
    // (deleting their DOFs changed the epoch): dropped, so that the list does not grow with every model
    groupLayouts.erase(std::remove_if(groupLayouts.begin(), groupLayouts.end(),
                                      [epoch](const GroupLayout &l) { return l.epoch != epoch; }), groupLayouts.end());
    GroupLayout l;
    l.integrals = std::move(integrals);
    l.slot = slot;
    buildGroupLayout(l, group, s, epoch);
    groupLayouts.push_back( std::move(l) );
    return & groupLayouts.back();
}

/**
 * The lhs contribution of member j of element k of a group (see Integral::evaluateElement_lhs) and its code numbers
 * r, c: those of the layout, or computed into locr, locc without one (a numbering scheme without a location cache
 * slot); false if it is empty.
 */
bool elementLhs(FloatMatrix &contrib, const IntArray * &r, const IntArray * &c, IntArray &locr, IntArray &locc,
                const GroupLayout *layout, std::size_t k, std::size_t j, const Integral::GroupMember &member,
                MPElement *e, const UnknownNumberingScheme &s, TimeStep *tStep)
{
    if ( layout ) {
        const ElementCodes &codes = layout->codes [ k ] [ j ];
        r = & codes.locr;
        c = & codes.locc;
        return member.integral->evaluateElement_lhs(contrib, e, tStep, member.factor2);
    }
    r = & locr;
    c = & locc;
    return member.integral->computeElement_lhs(contrib, locr, locc, e, s, tStep, member.factor2);
}

/**
 * Adds the rhs contribution of member j of element k of a group to dest and its squares to eNorms (if given, see
 * Integral::assembleElement_rhs), at the code numbers of the layout, or computed without one.
 */
void elementRhs(FloatArray &dest, FloatArray *eNorms, FloatArray &contrib, const GroupLayout *layout, std::size_t k,
                std::size_t j, const Integral::GroupMember &member, MPElement *e, const UnknownNumberingScheme &s, TimeStep *tStep)
{
    if ( layout ) {
        const ElementCodes &codes = layout->codes [ k ] [ j ];
        member.integral->evaluateElement_rhs(contrib, e, tStep, member.factor2);
        Integral::scatterElement_rhs(dest, contrib, codes.locr, codes.rowDofIDs, eNorms);
    } else {
        member.integral->assembleElement_rhs(dest, e, s, tStep, eNorms, member.factor2);
    }
}

#ifdef _OPENMP // used by the coloured assembly only
/// Colours the elements of a layout by the code numbers (rows and columns) of all the members acting on them.
void colorGroupLayout(GroupLayout &l)
{
    std::vector< IntArray > locs( l.elements.size() );
    for ( std::size_t k = 0; k < l.elements.size(); k++ ) {
        // rows and columns: with a symmetric storage an entry (i,j) and (j,i) is the same
        for ( const ElementCodes &c : l.codes [ k ] ) {
            locs [ k ].followedBy(c.locr);
            locs [ k ].followedBy(c.locc);
        }
    }
    l.colors = ConnectivityTable :: colorByEquations(locs);
    l.colored = true;
    OOFEM_LOG_DEBUG("Integral: assembly colouring of %d elements, %d colours\n", (int)l.elements.size(), (int)l.colors.size());
}
#endif
} // end anonymous namespace


void
Integral::assembleGroup_lhs (SparseMtrx& dest, const std::vector<GroupMember> &group, const UnknownNumberingScheme &s, TimeStep* tStep)
{
    OOFEM_PERF_SCOPE("asm.matrix");
    GroupLayout *layout = giveGroupLayout(group, s);
    std::vector< std::pair< Element*, std::vector<int> > > uncached;
    if ( !layout ) {
        uncached = groupByElement(group);
    }
    const auto &elements = layout ? layout->elements : uncached;
    int n = (int)elements.size();

#ifdef _OPENMP
    bool concurrent = layout ? layout->concurrent : concurrentEvaluation(elements);
    ThreadPrivateVector :: setDefaultLoopSchedule();
    ParallelErrorGuard errors; // errors of the threads, raised after the regions below
    if ( concurrent && layout && EngngModel :: useColoredAssembly(dest) ) {
        if ( !layout->colored ) {
            colorGroupLayout(*layout);
        }
        // the elements of a colour share no equation: scattered from several threads without a lock
        dest.beginConcurrentAssembly();
 #pragma omp parallel
        {
            FloatMatrix contrib;
            for ( const IntArray &color : layout->colors ) {
                int nc = color.giveSize();
 #pragma omp for schedule(runtime)
                for ( int i = 0; i < nc; i++ ) {
                    if ( errors.failed() ) {
                        continue;
                    }
                    try {
                        const int k = color [ i ];
                        const auto &[elem, members] = elements [ k ];
                        if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                            MPElement::EvaluationScope evalScope(*e);
                            for ( std::size_t j = 0; j < members.size(); j++ ) {
                                const ElementCodes &codes = layout->codes [ k ] [ j ];
                                const auto &member = group [ members [ j ] ];
                                if ( member.integral->evaluateElement_lhs(contrib, e, tStep, member.factor2) ) {
                                    dest.assemble(codes.locr, codes.locc, contrib);
                                }
                            }
                        }
                    } catch ( ... ) {
                        errors.capture();
                    }
                }
            }
        }
        dest.endConcurrentAssembly();
        errors.rethrow();
        return;
    }

    // the elements evaluated in parallel, their contributions scattered under a lock
 #pragma omp parallel if ( concurrent )
    {
        IntArray locr, locc;
        const IntArray *r, *c;
        FloatMatrix contrib;
 #pragma omp for schedule(runtime)
        for ( int k = 0; k < n; k++ ) {
            if ( errors.failed() ) {
                continue;
            }
            try {
                const auto &[elem, members] = elements [ k ];
                if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                    MPElement::EvaluationScope evalScope(*e);
                    for ( std::size_t j = 0; j < members.size(); j++ ) {
                        if ( elementLhs(contrib, r, c, locr, locc, layout, k, j, group [ members [ j ] ], e, s, tStep) ) {
 #pragma omp critical (Integral_assembleGroup_lhs)
                            {
                                // an exception must not leave the critical section
                                try {
                                    dest.assemble(*r, *c, contrib);
                                } catch ( ... ) {
                                    errors.capture();
                                }
                            }
                        }
                    }
                }
            } catch ( ... ) {
                errors.capture();
            }
        }
    }
    errors.rethrow();
#else
    IntArray locr, locc;
    const IntArray *r, *c;
    FloatMatrix contrib;
    for ( int k = 0; k < n; k++ ) {
        const auto &[elem, members] = elements [ k ];
        if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
            MPElement::EvaluationScope evalScope(*e);
            for ( std::size_t j = 0; j < members.size(); j++ ) {
                if ( elementLhs(contrib, r, c, locr, locc, layout, k, j, group [ members [ j ] ], e, s, tStep) ) {
                    dest.assemble(*r, *c, contrib);
                }
            }
        }
    }
#endif
}


void
Integral::assembleGroup_rhs (FloatArray& dest, const std::vector<GroupMember> &group, const UnknownNumberingScheme &s, TimeStep* tstep)
{
    OOFEM_PERF_SCOPE("asm.vector");
    GroupLayout *layout = giveGroupLayout(group, s);
    std::vector< std::pair< Element*, std::vector<int> > > uncached;
    if ( !layout ) {
        uncached = groupByElement(group);
    }
    const auto &elements = layout ? layout->elements : uncached;
    int n = (int)elements.size();

    // the vector of norms the members contribute to (the thread-private copies handle one)
    FloatArray *norms = nullptr;
    bool oneNorms = true;
    for ( const auto &m : group ) {
        if ( m.eNorms ) {
            if ( norms && m.eNorms != norms ) {
                oneNorms = false;
            }
            norms = m.eNorms;
        }
    }

    if ( !oneNorms || !( layout ? layout->concurrent : concurrentEvaluation(elements) ) ) {
        FloatArray contrib;
        for ( int k = 0; k < n; k++ ) {
            const auto &[elem, members] = elements [ k ];
            if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                MPElement::EvaluationScope evalScope(*e);
                for ( std::size_t j = 0; j < members.size(); j++ ) {
                    const auto &member = group [ members [ j ] ];
                    elementRhs(dest, member.eNorms, contrib, layout, k, j, member, e, s, tstep);
                }
            }
        }
        return;
    }

    // every thread assembles into its own copy of dest (and of the norms), summed by reduce()
    ThreadPrivateVector acc(dest, norms);
    ParallelErrorGuard errors; // errors of the threads, raised after the region
#ifdef _OPENMP
 #pragma omp parallel num_threads(acc.giveNumberOfThreads())
#endif
    {
        FloatArray &localDest = acc.local();
        FloatArray *localNorms = acc.localNorms();
        FloatArray contrib;
#ifdef _OPENMP
 #pragma omp for schedule(runtime) nowait
#endif
        for ( int k = 0; k < n; k++ ) {
            if ( errors.failed() ) {
                continue;
            }
            try {
                const auto &[elem, members] = elements [ k ];
                if ( MPElement *e = dynamic_cast< MPElement * >(elem) ) {
                    MPElement::EvaluationScope evalScope(*e);
                    for ( std::size_t j = 0; j < members.size(); j++ ) {
                        const auto &member = group [ members [ j ] ];
                        elementRhs(localDest, member.eNorms ? localNorms : nullptr, contrib, layout, k, j, member, e, s, tstep);
                    }
                }
            } catch ( ... ) {
                errors.capture();
            }
        }
    }
    acc.reduce();
    errors.rethrow();
}

void
Integral::initializeFrom (const std::shared_ptr<InputRecord> &ir, EngngModel *emodel) {
    int di;
    IR_GIVE_FIELD (ir, di, "domain");
    this->domain = emodel->giveDomain(di);
    int si;
    IR_GIVE_FIELD (ir, si, "set");
    this->setIndex  = si;
    this->set = nullptr; // be resolved in initialize
    int ti;
    IR_GIVE_FIELD (ir, ti, "term");
    this->term = emodel->giveTerm(ti);
    
    IR_GIVE_OPTIONAL_FIELD(ir, factor, "factor");
}
        

} // namespace oofem

