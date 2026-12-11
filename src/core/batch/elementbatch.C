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

#include "batch/elementbatch.h"
#include "element.h"
#include "crosssection.h"
#include "material.h"
#include "gausspoint.h"
#include "integrationrule.h"
#include "floatarray.h"
#include "floatmatrix.h"
#include "sparsemtrx.h"
#include "assemblercallback.h"
#include "unknownnumberingscheme.h"
#include "connectivitytable.h"
#include "dof.h"
#include "timestep.h"
#include "error.h"

#include <cstdio>

#ifdef _OPENMP
 #include <omp.h>
#endif

namespace oofem {
struct ElementBatch :: Work {
    FloatArray u, fe;
    std::vector< double >geo, grad, stress, D;
    FloatMatrix Ke;
    IntArray loc, dofIds;
};


ElementBatch :: Work &ElementBatch :: giveWork()
{
    static thread_local Work work;
    return work;
}


ElementBatch :: ElementBatch(Domain *d, std::unique_ptr< ElementKernel >ek, std::unique_ptr< MaterialKernel >mk,
                             std::vector< Element * >elements, bool precomputedGeometry) :
    domain(d), ek(std::move(ek) ), mk(std::move(mk) ), elements(std::move(elements) ), precomputedGeometry(precomputedGeometry)
{
    this->nip = this->ek->giveNumberOfIPs();
    this->ndofe = this->ek->giveNumberOfDofs();
    this->ngrad = giveGradientSize( this->ek->giveGradientMeasure() );
    this->ngeo = this->ek->giveGeometrySize();
    this->ncState = this->mk->giveCommittedStateSize();
    this->ntState = this->mk->giveTempStateSize();

    const std::size_t nipTotal = this->elements.size() * ( std::size_t ) this->nip;
    this->stateC.assign(nipTotal * this->ncState, 0.0);
    this->stateT.assign(nipTotal * this->ntState, 0.0);
    if ( this->precomputedGeometry ) {
        this->geometry.resize(this->elements.size() * ( std::size_t ) this->ngeo);
        for ( std::size_t e = 0; e < this->elements.size(); e++ ) {
            this->ek->computeGeometry( ( int ) e, this->geometry.data() + e * this->ngeo );
        }
    }
    this->pullFromStatuses();
}


ElementBatch :: ~ElementBatch() = default;


std::string
ElementBatch :: giveDescription() const
{
    char buff [ 256 ];
    std::snprintf(buff, sizeof( buff ), "%s + %s: %d elements, %d integration points%s", ek->giveName(), mk->giveName(),
                  ( int ) elements.size(), ( int ) elements.size() * nip, precomputedGeometry ? ", stored geometry" : "");
    return buff;
}


const double *
ElementBatch :: giveGeometry(int e, Work &w) const
{
    if ( this->precomputedGeometry ) {
        return this->geometry.data() + ( std::size_t ) e * this->ngeo;
    }
    w.geo.resize(this->ngeo);
    this->ek->computeGeometry(e, w.geo.data() );
    return w.geo.data();
}


const double *
ElementBatch :: evaluate(int e, TimeStep *tStep, Work &w)
{
    Element *el = this->elements [ e ];
    el->computeVectorOf(VM_Total, tStep, w.u);
    const double *geo = this->giveGeometry(e, w);
    w.grad.resize(this->nip * this->ngrad);
    w.stress.resize(this->nip * this->ngrad);
    this->ek->computeGradients(geo, w.u.givePointer(), w.grad.data() );
    const std::size_t ip0 = ( std::size_t ) e * this->nip;
    this->mk->integrate(this->nip, w.grad.data(), this->ncState ? this->stateC.data() + ip0 * this->ncState : nullptr,
                        this->stateT.data() + ip0 * this->ntState, w.stress.data(), tStep);
    return geo;
}


void
ElementBatch :: assembleInternalForces(FloatArray &answer, FloatArray *eNorms, TimeStep *tStep, const VectorAssembler &va,
                                       const UnknownNumberingScheme &s)
{
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp for schedule(static) nowait
#endif
    for ( int e = 0; e < n; e++ ) {
        Work &w = giveWork();
        Element *el = this->elements [ e ];
        const double *geo = this->evaluate(e, tStep, w);
        w.fe.resize(this->ndofe);
        this->ek->computeForces(geo, w.stress.data(), w.fe.givePointer() );

        const IntArray *dofIds = nullptr;
        const IntArray *loc = va.cachedLocationFromElement(* el, s, & dofIds);
        if ( !loc ) {
            va.locationFromElement(w.loc, * el, s, & w.dofIds);
            loc = & w.loc;
            dofIds = & w.dofIds;
        }
        answer.assemble(w.fe, * loc);
        if ( eNorms ) {
            eNorms->assembleSquared(w.fe, * dofIds);
        }
    }
    // the temp state is written by all threads; the push happens after the parallel region
    this->evaluated.store(true, std::memory_order_relaxed);
}


const std::vector< IntArray > &
ElementBatch :: giveColors(const MatrixAssembler &ma, const UnknownNumberingScheme &s)
{
    const long epoch = Dof :: giveNumberingEpoch();
    const int slot = s.giveLocationCacheSlot();
    if ( this->colors.epoch != epoch || this->colors.slot != slot ) {
        std::vector< IntArray >locs( this->elements.size() );
        for ( std::size_t e = 0; e < this->elements.size(); e++ ) {
            const IntArray *loc = ma.cachedLocationFromElement(* this->elements [ e ], s);
            if ( loc ) {
                locs [ e ] = * loc;
            } else {
                ma.locationFromElement(locs [ e ], * this->elements [ e ], s);
            }
        }
        this->colors.colors = ConnectivityTable :: colorByEquations(locs);
        this->colors.epoch = epoch;
        this->colors.slot = slot;
    }
    return this->colors.colors;
}


void
ElementBatch :: assembleTangent(SparseMtrx &answer, MatResponseMode rmode, TimeStep *tStep, const MatrixAssembler &ma,
                                const UnknownNumberingScheme &s)
{
    // stiffness of element e into w.Ke, returns its location array
    auto contribution = [ & ] (int e, Work &w) -> const IntArray * {
        Element *el = this->elements [ e ];
        const double *geo = this->giveGeometry(e, w);
        const std::size_t ip0 = ( std::size_t ) e * this->nip;
        w.D.resize( ( std::size_t ) this->nip * this->ngrad * this->ngrad );
        bool symmetric = this->mk->computeStiffness(this->nip, this->ncState ? this->stateC.data() + ip0 * this->ncState : nullptr,
                                                    this->stateT.data() + ip0 * this->ntState, w.D.data(), rmode, tStep);
        this->ek->computeStiffness(geo, w.D.data(), symmetric, w.Ke);
        const IntArray *loc = ma.cachedLocationFromElement(* el, s);
        if ( !loc ) {
            ma.locationFromElement(w.loc, * el, s);
            loc = & w.loc;
        }
        return loc;
    };

    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
    if ( answer.supportsConcurrentAssembly() && omp_get_max_threads() > 1 && !omp_in_parallel() ) {
        // elements of one colour share no equation: they are assembled concurrently without a lock
        const auto &cols = this->giveColors(ma, s);
        answer.beginConcurrentAssembly();
 #pragma omp parallel
        {
            Work &w = giveWork();
            for ( const IntArray &c : cols ) {
 #pragma omp for schedule(static)
                for ( int k = 0; k < c.giveSize(); k++ ) {
                    const IntArray *loc = contribution(c [ k ], w);
                    answer.assemble(* loc, w.Ke);
                }
            }
        }
        answer.endConcurrentAssembly();
        return;
    }
#endif
    Work &w = giveWork();
    for ( int e = 0; e < n; e++ ) {
        const IntArray *loc = contribution(e, w);
        answer.assemble(* loc, w.Ke);
    }
}


void
ElementBatch :: updateInternalState(TimeStep *tStep)
{
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        this->evaluate(e, tStep, giveWork() );
    }
    this->evaluated.store(true, std::memory_order_relaxed);
}


void
ElementBatch :: pullFromStatuses()
{
    if ( this->ncState == 0 ) {
        return;
    }
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        IntegrationRule *ir = this->elements [ e ]->giveDefaultIntegrationRulePtr();
        for ( int i = 0; i < this->nip; i++ ) {
            this->mk->pullFromStatus(ir->getIntegrationPoint(i), this->stateC.data() + ( ( std::size_t ) e * this->nip + i ) * this->ncState);
        }
    }
}


void
ElementBatch :: pushToStatuses()
{
    if ( !this->evaluated.load(std::memory_order_relaxed) ) {
        return;
    }
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        IntegrationRule *ir = this->elements [ e ]->giveDefaultIntegrationRulePtr();
        for ( int i = 0; i < this->nip; i++ ) {
            const std::size_t ip = ( std::size_t ) e * this->nip + i;
            this->mk->pushToStatus(ir->getIntegrationPoint(i), this->stateT.data() + ip * this->ntState);
            if ( this->ncState ) {
                this->mk->commit(this->stateT.data() + ip * this->ntState, this->stateC.data() + ip * this->ncState);
            }
        }
    }
    this->evaluated.store(false, std::memory_order_relaxed);
}
} // end namespace oofem
