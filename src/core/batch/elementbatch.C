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
#include "compcol.h"
#include "symcompcol.h"
#include "assemblercallback.h"
#include "unknownnumberingscheme.h"
#include "connectivitytable.h"
#include "dof.h"
#include "masterdof.h"
#include "dofmanager.h"
#include "timestep.h"
#include "error.h"
#include "engngm.h"

#include <algorithm>
#include <cmath>
#include <typeinfo>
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


bool
ElementBatch :: isElementActive(Element *el) const
{
    // the condition of the object oriented path besides Element::isActivated (activity time functions are refused
    // by the kernels): the engineering model may deactivate elements (e.g. QCLinearStatic)
    return this->domain->giveEngngModel()->isElementActivated(el);
}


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


void
ElementBatch :: updateGatherMap()
{
    const long epoch = Dof :: giveNumberingEpoch();
    if ( this->gather.epoch == epoch ) {
        return;
    }
    const int nd = this->ndofe;
    this->gather.index.assign(this->elements.size() * ( std::size_t ) nd, -1);
    for ( std::size_t e = 0; e < this->elements.size(); e++ ) {
        Element *el = this->elements [ e ];
        int *m = this->gather.index.data() + e * nd;
        bool transformed;
        const std::vector< Dof * > &dofs = el->giveCachedDofList(transformed);
        FloatMatrix G2L;
        // the cases in which Element::computeVectorOf does more than ask every MasterDof for its unknown
        bool general = transformed || ( int ) dofs.size() != nd || el->computeGtoLRotationMatrix(G2L);
        for ( int k = 0; k < nd && !general; k++ ) {
            Dof *dof = dofs [ k ];
            if ( !dof ) {
                continue;
            }
            DofManager *dman = dof->giveDofManager();
            if ( typeid( * dof ) != typeid( MasterDof ) || dman->giveDomain() != this->domain ) {
                general = true;
            } else if ( dof->__giveEquationNumber() > 0 && dman->giveParallelMode() != DofManager_null ) {
                // a free DOF: MasterDof::giveUnknownNoIc asks the engineering model (giveUnknownComponent)
                m [ k ] = dof->__giveEquationNumber() - 1;
            }
        }
        if ( general ) {
            m [ 0 ] = -2;
        }
    }
    this->gather.epoch = epoch;
}


ElementBatch :: GatherContext
ElementBatch :: giveGatherContext(TimeStep *tStep) const
{
    GatherContext g;
    g.em = this->domain->giveEngngModel();
    // the conditions under which MasterDof::giveUnknown returns the value giveUnknownComponent looks up for a free
    // DOF (see Element::computeVectorOf): not at the step of the initial conditions, no unknowns dictionary
    if ( !g.em->newDofHandling() && !g.em->requiresUnknownsDictionaryUpdate() &&
         tStep->giveNumber() != g.em->giveNumberOfTimeStepWhenIcApply() ) {
        g.u = g.em->giveFreeUnknownVector(VM_Total, tStep, this->domain);
    }
    return g;
}


void
ElementBatch :: gatherUnknowns(int e, TimeStep *tStep, const GatherContext &g, Work &w) const
{
    Element *el = this->elements [ e ];
    const int nd = this->ndofe;
    const int *m = this->gather.index.data() + ( std::size_t ) e * nd;
    if ( !g.u || m [ 0 ] == -2 ) {
        el->computeVectorOf(VM_Total, tStep, w.u);
        return;
    }
    w.u.resize(nd);
    double *u = w.u.givePointer();
    const double *v = g.u->givePointer();
    const std::vector< Dof * > *dofs = nullptr;
    for ( int k = 0; k < nd; k++ ) {
        if ( m [ k ] >= 0 ) {
            u [ k ] = v [ m [ k ] ];
        } else {
            // a prescribed or missing DOF (the DOF list is valid: the map was built at this numbering)
            if ( !dofs ) {
                bool transformed;
                dofs = & el->giveCachedDofList(transformed);
            }
            Dof *dof = ( * dofs ) [ k ];
            u [ k ] = dof ? static_cast< MasterDof * >( dof )->giveUnknownNoIc(VM_Total, tStep, g.em, true, false) : 0.;
        }
    }
#ifdef DEBUG
    // the values of the object oriented path, exactly
    FloatArray check;
    el->computeVectorOf(VM_Total, tStep, check);
    for ( int k = 0; k < nd; k++ ) {
        if ( !( check [ k ] == u [ k ] || ( std::isnan(check [ k ]) && std::isnan(u [ k ]) ) ) ) {
            OOFEM_ERROR("batch gather of element %d: unknown %d is %g, computeVectorOf gives %g", el->giveNumber(), k + 1,
                        u [ k ], check [ k ]);
        }
    }
#endif
}


const double *
ElementBatch :: evaluate(int e, TimeStep *tStep, const GatherContext &g, Work &w)
{
    this->gatherUnknowns(e, tStep, g, w);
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
    // called by all threads of the region: one of them updates the gather map (the barrier at the end of the single
    // construct makes it visible to the others)
#ifdef _OPENMP
 #pragma omp single
#endif
    this->updateGatherMap();
    const GatherContext g = this->giveGatherContext(tStep);
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp for schedule(static) nowait
#endif
    for ( int e = 0; e < n; e++ ) {
        Work &w = giveWork();
        Element *el = this->elements [ e ];
        if ( !this->isElementActive(el) ) {
            continue;
        }
        const double *geo = this->evaluate(e, tStep, g, w);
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


const ElementBatch :: ScatterMap *
ElementBatch :: giveScatterMap(SparseMtrx &answer, const MatrixAssembler &ma, const UnknownNumberingScheme &s)
{
    CompCol *cc = dynamic_cast< CompCol * >( & answer );
    if ( !cc ) {
        return nullptr;
    }
    const bool lower = dynamic_cast< SymCompCol * >( & answer ) != nullptr;
    const long epoch = Dof :: giveNumberingEpoch();
    const int slot = s.giveLocationCacheSlot();
    ScatterMap &m = this->scatter;
    if ( m.matrix == & answer && m.nnz == cc->giveNumberOfNonzeros() && m.epoch == epoch && m.slot == slot &&
         m.lower == lower ) {
        return & m;
    }

    const int nd = this->ndofe;
    m.stride = lower ? nd * ( nd + 1 ) / 2 : nd * nd;
    m.index.assign(this->elements.size() * ( std::size_t ) m.stride, -1);
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        Element *el = this->elements [ e ];
        IntArray locCopy;
        const IntArray *loc = ma.cachedLocationFromElement(* el, s);
        if ( !loc ) {
            ma.locationFromElement(locCopy, * el, s);
            loc = & locCopy;
        }
        int *map = m.index.data() + ( std::size_t ) e * m.stride;
        // repeated equation numbers: entries summed into one position (left to SparseMtrx::assemble)
        bool repeated = false;
        for ( int i = 0; i < nd && !repeated; i++ ) {
            for ( int j = 0; j < i && !repeated; j++ ) {
                repeated = ( * loc ) [ i ] > 0 && ( * loc ) [ i ] == ( * loc ) [ j ];
            }
        }
        if ( repeated ) {
            map [ 0 ] = -2;
            continue;
        }
        // position of row ii in column jj (1-based equations; the row is stored)
        auto position = [ cc ] (int ii, int jj) {
            int t = cc->col_ptr(jj - 1);
            while ( cc->row_ind(t) != ii - 1 ) {
                t++;
            }
            return t;
        };
        int k = 0;
        for ( int j = 0; j < nd; j++ ) {
            const int jj = ( * loc ) [ j ];
            for ( int i = 0; i < ( lower ? j + 1 : nd ); i++, k++ ) {
                const int ii = ( * loc ) [ i ];
                if ( ii > 0 && jj > 0 ) {
                    // SymCompCol keeps the lower triangle: entry (max, min)
                    map [ k ] = lower ? position(std::max(ii, jj), std::min(ii, jj) ) : position(ii, jj);
                }
            }
        }
    }
    m.matrix = & answer;
    m.nnz = cc->giveNumberOfNonzeros();
    m.epoch = epoch;
    m.slot = slot;
    m.lower = lower;
    return & m;
}


void
ElementBatch :: assembleTangent(SparseMtrx &answer, MatResponseMode rmode, TimeStep *tStep, const MatrixAssembler &ma,
                                const UnknownNumberingScheme &s)
{
    // stiffness of element e into w.Ke, returns its location array (nullptr for an element not assembled)
    auto contribution = [ & ] (int e, Work &w) -> const IntArray * {
        Element *el = this->elements [ e ];
        if ( !this->isElementActive(el) ) {
            return nullptr;
        }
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

    // adds the element matrix: through the scatter map (each stored entry gets the single addition that
    // SparseMtrx::assemble makes, in the same element order: the same sums), otherwise by SparseMtrx::assemble
    const ScatterMap *map = this->giveScatterMap(answer, ma, s);
    FloatArray *val = map ? & static_cast< CompCol & >( answer ).giveValues() : nullptr;
    auto scatterElement = [ & ] (int e, const IntArray &loc, const FloatMatrix &Ke) -> bool {
        if ( map ) {
            const int *m = map->index.data() + ( std::size_t ) e * map->stride;
            if ( m [ 0 ] != -2 ) {
                const int nd = this->ndofe;
                int k = 0;
                for ( int j = 0; j < nd; j++ ) {
                    for ( int i = 0; i < ( map->lower ? j + 1 : nd ); i++, k++ ) {
                        if ( m [ k ] >= 0 ) {
                            // SymCompCol: the entry of the row with the larger equation (as SymCompCol::assemble)
                            ( * val ) [ m [ k ] ] += ( !map->lower || loc [ i ] >= loc [ j ] ) ? Ke(i, j) : Ke(j, i);
                        }
                    }
                }
                return true;
            }
        }
        return answer.assemble(loc, Ke) != 0;
    };

    // the scatter failed for some element (reported after the parallel regions)
    std::atomic< bool >failed { false };
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
    // the parallelization of the object oriented path (EngngModel::assemble): by element colours without a lock
    // when the matrix allows it and enough threads are available, otherwise the element matrices in parallel and
    // their scatter in a critical section
    if ( !omp_in_parallel() ) {
        if ( EngngModel :: useColoredAssembly(answer) ) {
            const auto &cols = this->giveColors(ma, s);
            answer.beginConcurrentAssembly();
 #pragma omp parallel
            {
                Work &w = giveWork();
                for ( const IntArray &c : cols ) {
 #pragma omp for schedule(static)
                    for ( int k = 0; k < c.giveSize(); k++ ) {
                        const IntArray *loc = contribution(c [ k ], w);
                        if ( loc && !scatterElement(c [ k ], * loc, w.Ke) ) {
                            failed.store(true, std::memory_order_relaxed);
                        }
                    }
                }
            }
            answer.endConcurrentAssembly();
        } else {
            // the direct additions do not change the version of the matrix: it is changed once at the end
            answer.beginConcurrentAssembly();
 #pragma omp parallel for schedule(static)
            for ( int e = 0; e < n; e++ ) {
                Work &w = giveWork();
                if ( const IntArray *loc = contribution(e, w) ) {
 #pragma omp critical (elementbatch_assemble)
                    if ( !scatterElement(e, * loc, w.Ke) ) {
                        failed.store(true, std::memory_order_relaxed);
                    }
                }
            }
            answer.endConcurrentAssembly();
        }
        if ( failed.load() ) {
            OOFEM_ERROR("sparse matrix assemble error (batch %s)", this->giveDescription().c_str() );
        }
        return;
    }
#endif
    // the direct additions do not change the version of the matrix: it is changed once at the end
    answer.beginConcurrentAssembly();
    Work &w = giveWork();
    for ( int e = 0; e < n; e++ ) {
        const IntArray *loc = contribution(e, w);
        if ( loc && !scatterElement(e, * loc, w.Ke) ) {
            OOFEM_ERROR("sparse matrix assemble error (batch %s)", this->giveDescription().c_str() );
        }
    }
    answer.endConcurrentAssembly();
}


void
ElementBatch :: updateInternalState(TimeStep *tStep)
{
    this->updateGatherMap();
    const GatherContext g = this->giveGatherContext(tStep);
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        if ( this->isElementActive(this->elements [ e ]) ) {
            this->evaluate(e, tStep, g, giveWork() );
        }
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
            const std::size_t ip = ( std::size_t ) e * this->nip + i;
            this->mk->pullFromStatus(ir->getIntegrationPoint(i), this->stateC.data() + ip * this->ncState);
            // the temp state of the committed one, as in the statuses (initTempStatus)
            this->mk->initTempState(this->stateC.data() + ip * this->ncState, this->stateT.data() + ip * this->ntState);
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
        // an element not assembled (see isElementActive) was not evaluated: its statuses stay as they are
        if ( !this->isElementActive(this->elements [ e ]) ) {
            continue;
        }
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
