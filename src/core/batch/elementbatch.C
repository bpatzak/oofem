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
    /// Arrays of a group (lanes interleaved).
    std::vector< double >u, geo, grad, stress, D, fe, Ke, savedState, rho, Me;
    /// The gathered vectors and the vector and product of a term of BO_MatrixProduct.
    std::vector< double >xg [ 4 ], x, y;
    /// Arrays of one element.
    FloatArray uLane;
    FloatMatrix KeLane;
    IntArray loc, dofIds;
    /// Location arrays of the lanes of a group (cached at the elements or computed into locCopy).
    const IntArray *locs [ BatchLanes ];
    IntArray locCopy [ BatchLanes ];
};


struct ElementBatch :: WorkScope :: Pool {
    /// The arrays of depth 0, 1, ... (kept for the life of the thread; stable addresses).
    std::vector< std::unique_ptr< Work > >depths;
    /// The number of scopes alive on the thread.
    int depth = 0;
};


ElementBatch :: WorkScope :: Pool &ElementBatch :: WorkScope :: pool()
{
    static thread_local Pool p;
    return p;
}


ElementBatch :: WorkScope :: WorkScope()
{
    Pool &p = pool();
    if ( p.depth == ( int ) p.depths.size() ) {
        p.depths.push_back(std::make_unique< Work >() );
    }
    this->w = p.depths [ p.depth++ ].get();
}


ElementBatch :: WorkScope :: ~WorkScope()
{
    pool().depth--;
}


ElementBatch :: ElementBatch(Domain *d, std::unique_ptr< ElementKernel >ek, std::unique_ptr< MaterialKernel >mk,
                             std::vector< Element * >elements, bool precomputedGeometry) :
    domain(d), ek(std::move(ek) ), mk(std::move(mk) ), elements(std::move(elements) ), precomputedGeometry(precomputedGeometry)
{
    const int W = BatchLanes;
    this->nip = this->ek->giveNumberOfIPs();
    this->ndofe = this->ek->giveNumberOfDofs();
    this->ngrad = giveGradientSize( this->ek->giveGradientMeasure() );
    this->ngeo = this->ek->giveGeometrySize();
    this->ncState = this->mk->giveCommittedStateSize();
    this->ntState = this->mk->giveTempStateSize();
    this->ngroups = ( ( int ) this->elements.size() + W - 1 ) / W;
    for ( int op = 0; op < BO_Count; op++ ) {
        this->operations [ op ] = op != BO_None && this->ek->supports(( BatchOperation ) op) &&
                                  this->mk->supports(( BatchOperation ) op);
    }

    const std::size_t nipTotal = ( std::size_t ) this->ngroups * W * this->nip;
    this->stateC.assign(nipTotal * this->ncState, 0.0);
    this->stateT.assign(nipTotal * this->ntState, 0.0);
    if ( this->precomputedGeometry ) {
        this->geometry.resize( ( std::size_t ) this->ngroups * this->ngeo * W );
        for ( int g = 0; g < this->ngroups; g++ ) {
            int lanes [ BatchLanes ];
            for ( int l = 0; l < W; l++ ) {
                lanes [ l ] = std::min(g * W + l, ( int ) this->elements.size() - 1);
            }
            this->ek->computeGeometry(lanes, this->geometry.data() + ( std::size_t ) g * this->ngeo * W);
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


bool
ElementBatch :: giveActiveLanes(int g, bool *active) const
{
    bool any = false;
    for ( int l = 0; l < BatchLanes; l++ ) {
        const int e = g * BatchLanes + l;
        active [ l ] = e < ( int ) this->elements.size() && this->isElementActive(this->elements [ e ]);
        any = any || active [ l ];
    }
    return any;
}


BatchGroupLanes
ElementBatch :: giveGroupLanes(int g, const bool *active) const
{
    BatchGroupLanes lanes;
    for ( int l = 0; l < BatchLanes; l++ ) {
        const int e = g * BatchLanes + l;
        lanes.elements [ l ] = e < ( int ) this->elements.size() ? this->elements [ e ] : nullptr;
        lanes.active [ l ] = active [ l ];
    }
    return lanes;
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
ElementBatch :: giveGeometry(int g, Work &w) const
{
    const int W = BatchLanes;
    if ( this->precomputedGeometry ) {
        return this->geometry.data() + ( std::size_t ) g * this->ngeo * W;
    }
    int lanes [ BatchLanes ];
    for ( int l = 0; l < W; l++ ) {
        // the lanes past the last element repeat it (valid geometry, not assembled)
        lanes [ l ] = std::min(g * W + l, ( int ) this->elements.size() - 1);
    }
    w.geo.resize( ( std::size_t ) this->ngeo * W );
    this->ek->computeGeometry(lanes, w.geo.data() );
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
ElementBatch :: giveGatherContext(TimeStep *tStep, ValueModeType mode) const
{
    GatherContext g;
    g.em = this->domain->giveEngngModel();
    g.mode = mode;
    g.classic = !g.em->newDofHandling();
    // the conditions under which MasterDof::giveUnknown returns the value giveUnknownComponent looks up for a free
    // DOF (see Element::computeVectorOf): with the new dof handling always; with the classic one not at the step of
    // the initial conditions and without an unknowns dictionary
    if ( !g.classic || ( !g.em->requiresUnknownsDictionaryUpdate() &&
                         tStep->giveNumber() != g.em->giveNumberOfTimeStepWhenIcApply() ) ) {
        g.u = g.em->giveFreeUnknownVector(mode, tStep, this->domain);
    }
    return g;
}


ElementBatch :: ProductContext
ElementBatch :: giveProductContext(TimeStep *tStep, const VectorAssembler &va) const
{
    ProductContext p;
    p.op = va.giveBatchProduct(tStep);
    // the index of the vector of the value mode at the step among the gathers, added if new
    auto gatherIndex = [ this, &p ] (ValueModeType mode, TimeStep *step) {
        for ( int k = 0; k < p.ngathers; k++ ) {
            if ( p.gathers [ k ].mode == mode && p.steps [ k ] == step ) {
                return k;
            }
        }
        p.gathers [ p.ngathers ] = this->giveGatherContext(step, mode);
        p.steps [ p.ngathers ] = step;
        return p.ngathers++;
    };
    // at most the two terms of BatchProductOperation (each with at most two vectors: four gathers)
    p.op.nterms = std::max(0, std::min(p.op.nterms, 2) );
    for ( int t = 0; t < p.op.nterms; t++ ) {
        const BatchProductVector &x = p.op.terms [ t ].x;
        p.index [ t ] [ 0 ] = gatherIndex(x.mode1, x.step1);
        p.index [ t ] [ 1 ] = x.step2 ? gatherIndex(x.mode2, x.step2) : -1;
    }
    return p;
}


void
ElementBatch :: recordFailure(FailureKind kind, int elNum, int index)
{
    int none = 0;
    if ( this->failure.element.compare_exchange_strong(none, elNum) ) {
        this->failure.kind.store(kind);
        this->failure.index.store(index);
    }
}


void
ElementBatch :: raiseFailures()
{
    // take and clear all failures first, so that none stays behind when one is raised
    const std::exception_ptr exception = this->errors.take();
    const int elNum = this->failure.element.load();
    const int kind = this->failure.kind.load(), index = this->failure.index.load();
    this->failure.element.store(0);
    if ( exception ) {
        // the temp states of a failed evaluation are not pushed to the statuses (a thread that finished its groups
        // early may have marked the batch evaluated)
        this->evaluated.store(false, std::memory_order_relaxed);
        // an exception of an element or a material first; the failures of the material kernel are cleared
        try {
            this->mk->raiseFailures();
        } catch ( ... ) { }
        std::rethrow_exception(exception);
    }
    this->mk->raiseFailures();
    if ( !elNum ) {
        return;
    }
    if ( kind == FK_NumberOfUnknowns ) {
        OOFEM_ERROR("batch %s: element %d has %d unknowns, the element kernel %d", this->giveDescription().c_str(), elNum,
                    index, this->ndofe);
    } else if ( kind == FK_GatherCheck ) {
        OOFEM_ERROR("batch %s: the gathered unknown %d of element %d differs from Element::computeVectorOf",
                    this->giveDescription().c_str(), index, elNum);
    } else {
        OOFEM_ERROR("batch %s: entry %d of the matrix of element %d differs from the object oriented one",
                    this->giveDescription().c_str(), index, elNum);
    }
}


void
ElementBatch :: gatherUnknowns(int e, TimeStep *tStep, const GatherContext &g, double *u, Work &w)
{
    const int W = BatchLanes;
    Element *el = this->elements [ e ];
    const int nd = this->ndofe;
    const int *m = this->gather.index.data() + ( std::size_t ) e * nd;
    if ( !g.u || m [ 0 ] == -2 ) {
        el->computeVectorOf(g.mode, tStep, w.uLane);
        if ( w.uLane.giveSize() != nd ) {
            this->recordFailure(FK_NumberOfUnknowns, el->giveNumber(), w.uLane.giveSize() );
            return; // u stays zero
        }
        for ( int k = 0; k < nd; k++ ) {
            u [ k * W ] = w.uLane [ k ];
        }
        return;
    }
    const double *v = g.u->givePointer();
    const std::vector< Dof * > *dofs = nullptr;
    for ( int k = 0; k < nd; k++ ) {
        if ( m [ k ] >= 0 ) {
            u [ k * W ] = v [ m [ k ] ];
        } else {
            // a prescribed or missing DOF (the DOF list is valid: the map was built at this numbering)
            if ( !dofs ) {
                bool transformed;
                dofs = & el->giveCachedDofList(transformed);
            }
            Dof *dof = ( * dofs ) [ k ];
            u [ k * W ] = dof ? static_cast< MasterDof * >( dof )->giveUnknownNoIc(g.mode, tStep, g.em, g.classic, false) : 0.;
        }
    }
#ifdef DEBUG
    // the values of the object oriented path, exactly
    FloatArray check;
    el->computeVectorOf(g.mode, tStep, check);
    for ( int k = 0; k < nd; k++ ) {
        if ( !( check [ k ] == u [ k * W ] || ( std::isnan(check [ k ]) && std::isnan(u [ k * W ]) ) ) ) {
            this->recordFailure(FK_GatherCheck, el->giveNumber(), k + 1);
        }
    }
#endif
}


const double *
ElementBatch :: evaluate(int g, const bool *active, TimeStep *tStep, const GatherContext &gc, Work &w)
{
    const int W = BatchLanes;
    w.u.assign( ( std::size_t ) this->ndofe * W, 0. );
    for ( int l = 0; l < W; l++ ) {
        if ( active [ l ] ) {
            this->gatherUnknowns(g * W + l, tStep, gc, w.u.data() + l, w);
        }
    }
    const double *geo = this->giveGeometry(g, w);
    w.grad.resize( ( std::size_t ) this->nip * this->ngrad * W );
    w.stress.resize( ( std::size_t ) this->nip * this->ngrad * W );
    this->ek->computeGradients(geo, w.u.data(), w.grad.data() );

    // the IP blocks of the group; the temp state of the elements not assembled stays as it is (as their statuses)
    const std::size_t b0 = ( std::size_t ) g * this->nip;
    double *stT = this->stateT.data() + b0 * this->ntState * W;
    const int nst = this->nip * this->ntState;
    bool keep = false;
    for ( int l = 0; l < W; l++ ) {
        keep = keep || ( !active [ l ] && g * W + l < ( int ) this->elements.size() );
    }
    if ( keep ) {
        w.savedState.assign(stT, stT + ( std::size_t ) nst * W);
    }
    this->mk->integrate(this->nip, w.grad.data(), this->ncState ? this->stateC.data() + b0 * this->ncState * W : nullptr,
                        stT, w.stress.data(), tStep, this->giveGroupLanes(g, active) );
    if ( keep ) {
        for ( int l = 0; l < W; l++ ) {
            if ( !active [ l ] ) {
                for ( int k = 0; k < nst; k++ ) {
                    stT [ k * W + l ] = w.savedState [ k * W + l ];
                }
            }
        }
    }
    return geo;
}


void
ElementBatch :: computeGroupMass(int g, const bool *active, const double *geo, TimeStep *tStep, Work &w)
{
    const int W = BatchLanes;
    const std::size_t b0 = ( std::size_t ) g * this->nip;
    w.rho.resize( ( std::size_t ) this->nip * W );
    this->mk->computeMass(this->nip, this->ncState ? this->stateC.data() + b0 * this->ncState * W : nullptr,
                          this->stateT.data() + b0 * this->ntState * W, w.rho.data(), tStep, this->giveGroupLanes(g, active) );
    w.Me.resize( ( std::size_t ) this->ndofe * this->ndofe * W );
    this->ek->computeMassMatrix(geo, w.rho.data(), w.Me.data() );
}


void
ElementBatch :: lumpGroupMass(Work &w) const
{
    // as Element::giveCharacteristicMatrix(LumpedMassMatrix) of the transport elements
    const int W = BatchLanes;
    const int nd = this->ndofe;
    for ( int i = 0; i < nd; i++ ) {
        for ( int l = 0; l < W; l++ ) {
            double sum = 0.;
            for ( int j = 0; j < nd; j++ ) {
                sum += w.Me [ ( i * nd + j ) * W + l ];
                w.Me [ ( i * nd + j ) * W + l ] = 0.;
            }
            w.Me [ ( i * nd + i ) * W + l ] = sum;
        }
    }
}


void
ElementBatch :: computeGroupStiffness(int g, const bool *active, const double *geo, MatResponseMode rmode,
                                      TimeStep *tStep, Work &w)
{
    const int W = BatchLanes;
    const int nd = this->ndofe;
    const std::size_t b0 = ( std::size_t ) g * this->nip;
    w.D.resize( ( std::size_t ) this->nip * this->ngrad * this->ngrad * W );
    bool symmetric = this->mk->computeStiffness(this->nip, this->ncState ? this->stateC.data() + b0 * this->ncState * W : nullptr,
                                                this->stateT.data() + b0 * this->ntState * W, w.D.data(), rmode, tStep,
                                                this->giveGroupLanes(g, active) );
    w.Ke.resize( ( std::size_t ) nd * nd * W );
    this->ek->computeStiffness(geo, w.D.data(), symmetric, w.Ke.data() );
}


void
ElementBatch :: computeGroupProduct(int g, const bool *active, TimeStep *tStep, const ProductContext &pc, Work &w)
{
    const int W = BatchLanes;
    const int nd = this->ndofe;
    const std::size_t n = ( std::size_t ) nd * W;
    const BatchProductOperation &op = pc.op;
    // the vectors of the active lanes (zero in the others)
    for ( int k = 0; k < pc.ngathers; k++ ) {
        w.xg [ k ].assign(n, 0.);
        for ( int l = 0; l < W; l++ ) {
            if ( active [ l ] ) {
                this->gatherUnknowns(g * W + l, pc.steps [ k ], pc.gathers [ k ], w.xg [ k ].data() + l, w);
            }
        }
    }
    // the matrices the terms use
    bool needK = false, needM = false;
    for ( int t = 0; t < op.nterms; t++ ) {
        needK = needK || op.terms [ t ].k != 0.;
        needM = needM || op.terms [ t ].m != 0.;
    }
    const double *geo = this->giveGeometry(g, w);
    if ( needK ) {
        this->computeGroupStiffness(g, active, geo, op.rmode, tStep, w);
    }
    if ( needM ) {
        this->computeGroupMass(g, active, geo, tStep, w);
        if ( op.lumped ) {
            this->lumpGroupMass(w);
        }
    }

    // zero if the operation has no term
    w.fe.assign(n, 0.);
    w.x.resize(n);
    w.y.resize(n);
    for ( int t = 0; t < op.nterms; t++ ) {
        const BatchProductTerm &term = op.terms [ t ];
        const BatchProductVector &xv = term.x;
        // x = (a1 x1 + a2 x2) b
        const double *x1 = w.xg [ pc.index [ t ] [ 0 ] ].data();
        const double *x2 = pc.index [ t ] [ 1 ] >= 0 ? w.xg [ pc.index [ t ] [ 1 ] ].data() : nullptr;
        for ( std::size_t k = 0; k < n; k++ ) {
            double v = x1 [ k ] * xv.a1;
            if ( x2 ) {
                v = v + x2 [ k ] * xv.a2;
            }
            w.x [ k ] = v * xv.b;
        }
        // E x with E = k K + m M (the entries as FloatMatrix::times and add form them), each row of a lane summed from
        // zero over the columns in their order, as FloatArray::beProductOf (the lanes innermost: the same sums); a term
        // without a matrix (k and m zero) gives zero
        const double kk = term.k, mm = term.m;
        const double *Ke = w.Ke.data(), *Me = w.Me.data(), *x = w.x.data();
        double *y = t == 0 ? w.fe.data() : w.y.data();
        for ( int i = 0; i < nd; i++ ) {
            double sum [ BatchLanes ];
            for ( int l = 0; l < W; l++ ) {
                sum [ l ] = 0.;
            }
            for ( int j = 0; j < nd; j++ ) {
                const std::size_t ij = ( std::size_t ) ( i * nd + j ) * W;
                const double *xj = x + j * W;
                if ( kk != 0. && mm != 0. ) {
                    for ( int l = 0; l < W; l++ ) {
                        sum [ l ] += ( Ke [ ij + l ] * kk + mm * Me [ ij + l ] ) * xj [ l ];
                    }
                } else if ( kk != 0. ) {
                    for ( int l = 0; l < W; l++ ) {
                        sum [ l ] += ( Ke [ ij + l ] * kk ) * xj [ l ];
                    }
                } else if ( mm != 0. ) {
                    for ( int l = 0; l < W; l++ ) {
                        sum [ l ] += ( mm * Me [ ij + l ] ) * xj [ l ];
                    }
                }
            }
            for ( int l = 0; l < W; l++ ) {
                y [ i * W + l ] = sum [ l ];
            }
        }
        if ( t > 0 ) {
            // the products added (FloatArray::add)
            for ( std::size_t k = 0; k < n; k++ ) {
                w.fe [ k ] = w.fe [ k ] + w.y [ k ];
            }
        }
    }
    if ( op.sign != 1. ) {
        for ( std::size_t k = 0; k < n; k++ ) {
            w.fe [ k ] = w.fe [ k ] * op.sign;
        }
    }
}


void
ElementBatch :: assembleVector(BatchOperation op, FloatArray &answer, FloatArray *eNorms, TimeStep *tStep,
                               const VectorAssembler &va, const UnknownNumberingScheme &s)
{
    const int W = BatchLanes;
    const int nd = this->ndofe;
    // called by all threads of the region: one of them updates the gather map and asks the engineering model for the
    // vector of the unknowns (built once, see EngngModel::giveFreeUnknownVector); the barrier at the end of the single
    // construct makes them visible to the others. The unknowns of the internal forces (in the mode of the element
    // kernel) or the velocities of the mass terms.
#ifdef _OPENMP
 #pragma omp single
#endif
    {
        // an exception must not leave the single construct (raised by raiseFailures after the region)
        try {
            if ( op == BO_MatrixProduct ) {
                this->updateGatherMap();
                this->sharedProduct = this->giveProductContext(tStep, va);
            } else if ( op != BO_LumpedMass ) {
                // the lumped mass gathers nothing
                this->updateGatherMap();
                this->sharedGather = this->giveGatherContext(tStep, op == BO_InertiaForces ? VM_Velocity : this->ek->giveUnknownMode() );
            }
        } catch ( ... ) {
            this->errors.capture();
        }
    }
    // after a failure in the single construct the shared contexts are not valid: every group is skipped (failed() is
    // visible to all threads after the implicit barrier of single)
    const GatherContext gc = this->sharedGather;
#ifdef _OPENMP
 #pragma omp for schedule(static) nowait
#endif
    for ( int g = 0; g < this->ngroups; g++ ) {
        if ( this->errors.failed() ) {
            continue;
        }
        try {
            bool active [ BatchLanes ];
            if ( !this->giveActiveLanes(g, active) ) {
                continue;
            }
            WorkScope ws;
            Work &w = ws.work();
            w.fe.resize( ( std::size_t ) nd * W );
            if ( op == BO_InternalForces ) {
                const double *geo = this->evaluate(g, active, tStep, gc, w);
                this->ek->computeForces(geo, w.stress.data(), w.fe.data() );
            } else if ( op == BO_MatrixProduct ) {
                this->computeGroupProduct(g, active, tStep, this->sharedProduct, w);
            } else if ( op == BO_InertiaForces ) {
                // M v: the velocities of the active lanes (zero in the others), the mass at the IPs
                w.u.assign( ( std::size_t ) nd * W, 0. );
                for ( int l = 0; l < W; l++ ) {
                    if ( active [ l ] ) {
                        this->gatherUnknowns(g * W + l, tStep, gc, w.u.data() + l, w);
                    }
                }
                const double *geo = this->giveGeometry(g, w);
                const std::size_t b0 = ( std::size_t ) g * this->nip;
                w.rho.resize( ( std::size_t ) this->nip * W );
                this->mk->computeMass(this->nip, this->ncState ? this->stateC.data() + b0 * this->ncState * W : nullptr,
                                      this->stateT.data() + b0 * this->ntState * W, w.rho.data(), tStep,
                                      this->giveGroupLanes(g, active) );
                this->ek->computeMassTerms(geo, w.rho.data(), w.u.data(), w.fe.data() );
            } else if ( op == BO_LumpedMass ) {
                // the row sums of the mass matrix (as TransportElement::computeLumpedCapacityVector)
                const double *geo = this->giveGeometry(g, w);
                this->computeGroupMass(g, active, geo, tStep, w);
                for ( int i = 0; i < nd; i++ ) {
                    for ( int l = 0; l < W; l++ ) {
                        double sum = 0.;
                        for ( int j = 0; j < nd; j++ ) {
                            sum += w.Me [ ( i * nd + j ) * W + l ];
                        }
                        w.fe [ i * W + l ] = sum;
                    }
                }
            } else {
                // not a vector operation (BO_FieldState, the matrix operations): nothing to assemble
                continue;
            }

            // the elements in their order
            for ( int l = 0; l < W; l++ ) {
                if ( !active [ l ] ) {
                    continue;
                }
                Element *el = this->elements [ g * W + l ];
                const IntArray *dofIds = nullptr;
                const IntArray *loc = va.cachedLocationFromElement(* el, s, & dofIds);
                if ( !loc ) {
                    va.locationFromElement(w.loc, * el, s, & w.dofIds);
                    loc = & w.loc;
                    dofIds = & w.dofIds;
                }
                // straight from the interleaved array: the additions of FloatArray::assemble and assembleSquared
                const double *fe = w.fe.data() + l;
                for ( int k = 0; k < nd; k++ ) {
                    const int eq = ( * loc ) [ k ];
                    if ( eq ) {
                        answer [ eq - 1 ] += fe [ k * W ];
                    }
                }
                if ( eNorms ) {
                    for ( int k = 0; k < nd; k++ ) {
                        const int id = ( * dofIds ) [ k ];
                        if ( id ) {
                            ( * eNorms ) [ id - 1 ] += fe [ k * W ] * fe [ k * W ];
                        }
                    }
                }
            }
        } catch ( ... ) {
            this->errors.capture();
        }
    }
    // the temp state is written by all threads; the push happens after the parallel region
    // the temp states of the batch are new (to be pushed to the statuses) unless the evaluation failed (also reset by
    // raiseFailures: failed() is a hint here, after a nowait loop)
    if ( op == BO_InternalForces && !this->errors.failed() ) {
        this->evaluated.store(true, std::memory_order_relaxed);
    }
}


const std::vector< IntArray > &
ElementBatch :: giveColors(const MatrixAssembler &ma, const UnknownNumberingScheme &s)
{
    const long epoch = Dof :: giveNumberingEpoch();
    const int slot = s.giveLocationCacheSlot();
    if ( this->colors.epoch != epoch || this->colors.slot != slot ) {
        // a group is scattered by one thread: it is coloured by the equations of all its elements
        std::vector< IntArray >locs(this->ngroups);
        IntArray loc;
        for ( std::size_t e = 0; e < this->elements.size(); e++ ) {
            const IntArray *cached = ma.cachedLocationFromElement(* this->elements [ e ], s);
            if ( !cached ) {
                ma.locationFromElement(loc, * this->elements [ e ], s);
                cached = & loc;
            }
            locs [ e / BatchLanes ].followedBy(* cached);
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
    if ( m.stamp == cc->giveStructureStamp() && m.epoch == epoch && m.slot == slot && m.lower == lower ) {
        return & m;
    }

    const int nd = this->ndofe;
    m.stride = lower ? nd * ( nd + 1 ) / 2 : nd * nd;
    m.index.assign(this->elements.size() * ( std::size_t ) m.stride, -1);
    const int n = ( int ) this->elements.size();
    // an element with an entry missing in the structure (reported after the parallel loop)
    std::atomic< int >missing { 0 };
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        if ( this->errors.failed() ) {
            continue;
        }
        try {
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
            // position of row ii in column jj (1-based equations), -1 if the structure has no such entry
            auto position = [ cc, &missing, el ] (int ii, int jj) {
                const int end = cc->col_ptr(jj);
                for ( int t = cc->col_ptr(jj - 1); t < end; t++ ) {
                    if ( cc->row_ind(t) == ii - 1 ) {
                        return t;
                    }
                }
                missing.store(el->giveNumber(), std::memory_order_relaxed);
                return -1;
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
        } catch ( ... ) {
            this->errors.capture();
        }
    }
    this->errors.rethrow();
    if ( missing.load() ) {
        OOFEM_ERROR("batch %s: an entry of the matrix of element %d is not in the sparse matrix structure",
                    this->giveDescription().c_str(), missing.load() );
    }
    m.stamp = cc->giveStructureStamp();
    m.epoch = epoch;
    m.slot = slot;
    m.lower = lower;
    return & m;
}


void
ElementBatch :: computeGroupTangent(int g, const bool *active, const BatchMatrixOperation &mop, TimeStep *tStep,
                                    const MatrixAssembler &ma, const UnknownNumberingScheme &s, Work &w)
{
    const int W = BatchLanes;
    const int nd = this->ndofe;
    const double *geo = this->giveGeometry(g, w);
    if ( mop.op == BO_SourceTangent ) {
        // N^T (ds/du) N dV: ElementKernel::computeSourceMatrix (by default the mass matrix of the element kernel) with the
        // source derivative at the IPs in place of the mass density (as TransportElement::computeIntSourceLHSSubMatrix
        // sums it like the capacity matrix, on the material points)
        const std::size_t b0 = ( std::size_t ) g * this->nip;
        w.rho.resize( ( std::size_t ) this->nip * W );
        this->mk->computeSourceTangent(this->nip, this->ncState ? this->stateC.data() + b0 * this->ncState * W : nullptr,
                                       this->stateT.data() + b0 * this->ntState * W, w.rho.data(), mop.rmode, tStep,
                                       this->giveGroupLanes(g, active) );
        w.Ke.resize( ( std::size_t ) nd * nd * W );
        this->ek->computeSourceMatrix(geo, w.rho.data(), w.Ke.data() );
#if defined( DEBUG ) && !defined( __LAPACK_MODULE ) && !defined( _USE_EIGEN )
        // the matrices of the object oriented path, exactly (the same sums without the LAPACK and Eigen products)
        FloatMatrix check;
        for ( int l = 0; l < W; l++ ) {
            if ( !active [ l ] ) {
                continue;
            }
            Element *el = this->elements [ g * W + l ];
            ma.matrixFromElement(check, * el, tStep);
            for ( int k = 0; k < nd * nd; k++ ) {
                const double ref = check.isNotEmpty() ? check(k / nd, k % nd) : 0., val = w.Ke [ k * W + l ];
                // NaN on both sides counts as the same (a material giving NaN does so on both paths)
                if ( !( ref == val || ( std::isnan(ref) && std::isnan(val) ) ) ) {
                    this->recordFailure(FK_MatrixCheck, el->giveNumber(), k + 1);
                    break;
                }
            }
        }
#endif
    } else {
        this->computeGroupStiffness(g, active, geo, mop.rmode, tStep, w);
    }
    if ( mop.op == BO_EffectiveTangent ) {
        // k K + m M with the steps of EffectiveTangentAssembler (FloatMatrix::times, add): K_ij k + m M_ij; the lumped
        // M as Element::giveCharacteristicMatrix(LumpedMassMatrix) of the transport elements
        this->computeGroupMass(g, active, geo, tStep, w);
        if ( mop.lumped ) {
            this->lumpGroupMass(w);
        }
        for ( std::size_t k = 0; k < ( std::size_t ) nd * nd * W; k++ ) {
            w.Ke [ k ] = w.Ke [ k ] * mop.k + mop.m * w.Me [ k ];
        }
    }
    for ( int l = 0; l < W; l++ ) {
        w.locs [ l ] = nullptr;
        if ( active [ l ] ) {
            Element *el = this->elements [ g * W + l ];
            const IntArray *loc = ma.cachedLocationFromElement(* el, s);
            if ( !loc ) {
                ma.locationFromElement(w.locCopy [ l ], * el, s);
                loc = & w.locCopy [ l ];
            }
            w.locs [ l ] = loc;
        }
    }
}


void
ElementBatch :: assembleTangent(SparseMtrx &answer, const BatchMatrixOperation &mop, TimeStep *tStep,
                                const MatrixAssembler &ma, const UnknownNumberingScheme &s)
{
    // nothing to add (the elements give no matrix on the object oriented path either)
    if ( !this->mk->contributes(mop.op) ) {
        return;
    }
    const int W = BatchLanes;
    const int nd = this->ndofe;
    // adds the element matrices of the active lanes of a group, in the element order: through the scatter map (each
    // stored entry gets the single addition that SparseMtrx::assemble makes, in the same element order: the same
    // sums), otherwise by SparseMtrx::assemble
    const ScatterMap *map = this->giveScatterMap(answer, ma, s);
    FloatArray *val = map ? & static_cast< CompCol & >( answer ).giveValues() : nullptr;
    auto scatterGroup = [ & ] (int g, Work &w) -> bool {
        bool ok = true;
        for ( int l = 0; l < W; l++ ) {
            const IntArray *locp = w.locs [ l ];
            if ( !locp ) {
                continue;
            }
            const IntArray &loc = * locp;
            const int e = g * W + l;
            const double *Ke = w.Ke.data() + l;
            const int *m = map ? map->index.data() + ( std::size_t ) e * map->stride : nullptr;
            if ( m && m [ 0 ] != -2 ) {
                int k = 0;
                for ( int j = 0; j < nd; j++ ) {
                    for ( int i = 0; i < ( map->lower ? j + 1 : nd ); i++, k++ ) {
                        if ( m [ k ] >= 0 ) {
                            // SymCompCol: the entry of the row with the larger equation (as SymCompCol::assemble)
                            const bool ij = !map->lower || loc [ i ] >= loc [ j ];
                            ( * val ) [ m [ k ] ] += ij ? Ke [ ( i * nd + j ) * W ] : Ke [ ( j * nd + i ) * W ];
                        }
                    }
                }
            } else {
                w.KeLane.resize(nd, nd);
                for ( int i = 0; i < nd; i++ ) {
                    for ( int j = 0; j < nd; j++ ) {
                        w.KeLane(i, j) = Ke [ ( i * nd + j ) * W ];
                    }
                }
                ok = answer.assemble(loc, w.KeLane) != 0 && ok;
            }
        }
        return ok;
    };

    // the scatter failed for some element (reported after the parallel regions)
    std::atomic< bool >failed { false };
#ifdef _OPENMP
    // the parallelization of the object oriented path (EngngModel::assemble): by colours of the groups without a lock
    // when the matrix allows it and enough threads are available, otherwise the element matrices in parallel and
    // their scatter in a critical section
    if ( !omp_in_parallel() ) {
        if ( EngngModel :: useColoredAssembly(answer) ) {
            const auto &cols = this->giveColors(ma, s);
            answer.beginConcurrentAssembly();
 #pragma omp parallel
            {
                WorkScope ws;
                Work &w = ws.work();
                for ( const IntArray &c : cols ) {
 #pragma omp for schedule(static)
                    for ( int k = 0; k < c.giveSize(); k++ ) {
                        if ( this->errors.failed() ) {
                            continue;
                        }
                        try {
                            bool active [ BatchLanes ];
                            if ( this->giveActiveLanes(c [ k ], active) ) {
                                this->computeGroupTangent(c [ k ], active, mop, tStep, ma, s, w);
                                if ( !scatterGroup(c [ k ], w) ) {
                                    failed.store(true, std::memory_order_relaxed);
                                }
                            }
                        } catch ( ... ) {
                            this->errors.capture();
                        }
                    }
                }
            }
            answer.endConcurrentAssembly();
        } else {
            // the direct additions do not change the version of the matrix: it is changed once at the end
            answer.beginConcurrentAssembly();
 #pragma omp parallel for schedule(static)
            for ( int g = 0; g < this->ngroups; g++ ) {
                if ( this->errors.failed() ) {
                    continue;
                }
                try {
                    WorkScope ws;
                    Work &w = ws.work();
                    bool active [ BatchLanes ];
                    if ( this->giveActiveLanes(g, active) ) {
                        this->computeGroupTangent(g, active, mop, tStep, ma, s, w);
 #pragma omp critical (elementbatch_assemble)
                        {
                            // an exception must not leave the critical section
                            try {
                                if ( !scatterGroup(g, w) ) {
                                    failed.store(true, std::memory_order_relaxed);
                                }
                            } catch ( ... ) {
                                this->errors.capture();
                            }
                        }
                    }
                } catch ( ... ) {
                    this->errors.capture();
                }
            }
            answer.endConcurrentAssembly();
        }
        // the errors of the threads (the elements, the materials); the failures of the material kernel are raised by
        // the caller (BatchManager::assembleTangent, raiseFailures)
        this->errors.rethrow();
        if ( failed.load() ) {
            OOFEM_ERROR("sparse matrix assemble error (batch %s)", this->giveDescription().c_str() );
        }
        return;
    }
#endif
    // the direct additions do not change the version of the matrix: it is changed once at the end
    answer.beginConcurrentAssembly();
    WorkScope ws;
    Work &w = ws.work();
    for ( int g = 0; g < this->ngroups; g++ ) {
        bool active [ BatchLanes ];
        if ( this->giveActiveLanes(g, active) ) {
            this->computeGroupTangent(g, active, mop, tStep, ma, s, w);
            if ( !scatterGroup(g, w) ) {
                OOFEM_ERROR("sparse matrix assemble error (batch %s)", this->giveDescription().c_str() );
            }
        }
    }
    answer.endConcurrentAssembly();
}


void
ElementBatch :: updateInternalState(TimeStep *tStep)
{
    this->updateGatherMap();
    const GatherContext gc = this->giveGatherContext(tStep, this->ek->giveUnknownMode() );
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int g = 0; g < this->ngroups; g++ ) {
        if ( this->errors.failed() ) {
            continue;
        }
        try {
            bool active [ BatchLanes ];
            if ( this->giveActiveLanes(g, active) ) {
                WorkScope ws;
                this->evaluate(g, active, tStep, gc, ws.work() );
            }
        } catch ( ... ) {
            this->errors.capture();
        }
    }
    this->raiseFailures();
    this->evaluated.store(true, std::memory_order_relaxed);
}


void
ElementBatch :: updateFieldStates(TimeStep *tStep, ValueModeType mode)
{
    const int W = BatchLanes;
    this->updateGatherMap();
    const GatherContext gc = this->giveGatherContext(tStep, mode);
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int g = 0; g < this->ngroups; g++ ) {
        if ( this->errors.failed() ) {
            continue;
        }
        try {
            bool active [ BatchLanes ];
            if ( !this->giveActiveLanes(g, active) ) {
                continue;
            }
            WorkScope ws;
            Work &w = ws.work();
            // the lanes of the elements the engineering model assembles (isElementActivated; the transport models, which
            // use this, assemble all elements)
            w.u.assign( ( std::size_t ) this->ndofe * W, 0. );
            for ( int l = 0; l < W; l++ ) {
                if ( active [ l ] ) {
                    this->gatherUnknowns(g * W + l, tStep, gc, w.u.data() + l, w);
                }
            }
            // the field values (one per IP and lane) in the array of the mass densities, not used otherwise here
            w.rho.resize( ( std::size_t ) this->nip * W );
            this->ek->computeFieldValues(w.u.data(), w.rho.data() );
            this->mk->updateFieldStates(this->nip, w.rho.data(), tStep, this->giveGroupLanes(g, active) );
        } catch ( ... ) {
            this->errors.capture();
        }
    }
    this->raiseFailures();
}


void
ElementBatch :: pullFromStatuses()
{
    // the temp state of the batch is that of the statuses again (also when a step is restarted after a failed
    // attempt): nothing for pushTempState to write before the next batched evaluation
    this->evaluated.store(false, std::memory_order_relaxed);
    if ( this->ncState == 0 ) {
        return;
    }
    const int W = BatchLanes;
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        if ( this->errors.failed() ) {
            continue;
        }
        try {
            IntegrationRule *ir = this->elements [ e ]->giveDefaultIntegrationRulePtr();
            for ( int i = 0; i < this->nip; i++ ) {
                // block of IP i of the group of e, lane of e
                const std::size_t b = ( std::size_t ) ( e / W ) * this->nip + i;
                double *stC = this->stateC.data() + b * this->ncState * W + e % W;
                this->mk->pullFromStatus(ir->getIntegrationPoint(i), stC, W);
                // the temp state of the committed one, as in the statuses (initTempStatus)
                this->mk->initTempState(stC, this->stateT.data() + b * this->ntState * W + e % W, W);
            }
        } catch ( ... ) {
            this->errors.capture();
        }
    }
    this->errors.rethrow();
}


void
ElementBatch :: pushTempState(int e) const
{
    if ( !this->evaluated.load(std::memory_order_relaxed) || this->mk->updatesStatuses() ||
         !this->isElementActive(this->elements [ e ]) ) {
        return;
    }
    const int W = BatchLanes;
    IntegrationRule *ir = this->elements [ e ]->giveDefaultIntegrationRulePtr();
    for ( int i = 0; i < this->nip; i++ ) {
        const std::size_t b = ( std::size_t ) ( e / W ) * this->nip + i;
        this->mk->pushToStatus(ir->getIntegrationPoint(i), this->stateT.data() + b * this->ntState * W + e % W, W);
    }
}


void
ElementBatch :: pushToStatuses()
{
    if ( !this->evaluated.load(std::memory_order_relaxed) ) {
        return;
    }
    if ( this->mk->updatesStatuses() ) {
        // the kernel (e.g. the object oriented material) updated the statuses itself
        this->evaluated.store(false, std::memory_order_relaxed);
        return;
    }
    const int W = BatchLanes;
    const int n = ( int ) this->elements.size();
#ifdef _OPENMP
 #pragma omp parallel for schedule(static)
#endif
    for ( int e = 0; e < n; e++ ) {
        if ( this->errors.failed() ) {
            continue;
        }
        try {
            // an element not assembled (see isElementActive) was not evaluated: its statuses stay as they are
            if ( !this->isElementActive(this->elements [ e ]) ) {
                continue;
            }
            IntegrationRule *ir = this->elements [ e ]->giveDefaultIntegrationRulePtr();
            for ( int i = 0; i < this->nip; i++ ) {
                const std::size_t b = ( std::size_t ) ( e / W ) * this->nip + i;
                const double *stT = this->stateT.data() + b * this->ntState * W + e % W;
                this->mk->pushToStatus(ir->getIntegrationPoint(i), stT, W);
                if ( this->ncState ) {
                    this->mk->commit(stT, this->stateC.data() + b * this->ncState * W + e % W, W);
                }
            }
        } catch ( ... ) {
            this->errors.capture();
        }
    }
    this->errors.rethrow();
    this->evaluated.store(false, std::memory_order_relaxed);
}
} // end namespace oofem
