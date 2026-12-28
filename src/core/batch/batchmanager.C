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

#include "batch/batchmanager.h"
#include "classfactory.h"
#include "domain.h"
#include "engngm.h"
#include "element.h"
#include "crosssection.h"
#include "material.h"
#include "integrationrule.h"
#include "set.h"
#include "logger.h"
#include "error.h"

#include <exception>
#include <map>
#include <tuple>

namespace oofem {
BatchManager :: BatchManager(Domain *d, int mode, const IntArray &sets, bool precomputedGeometry, bool requested) :
    domain(d), mode(mode), sets(sets), precomputedGeometry(precomputedGeometry), requested(requested)
{ }


BatchManager :: ~BatchManager() = default;


void
BatchManager :: build()
{
    this->batches.clear();
    this->batchOf.clear();
    this->positionOf.clear();
    this->disabled = false;
    if ( this->mode == 0 ) {
        return;
    }
    const int nelem = this->domain->giveNumberOfElements();
    if ( this->domain->giveEngngModel()->isParallel() ) {
        OOFEM_LOG_INFO("Batched elements: none (not supported in parallel analyses)\n");
        return;
    }

    // candidates: all elements (mode 1) or those of the given sets (mode 2)
    std::vector< char >candidate(nelem, this->mode == 1);
    if ( this->mode == 2 ) {
        for ( int id : this->sets ) {
            for ( int num : this->domain->giveSet(id)->giveElementList() ) {
                candidate [ num - 1 ] = 1;
            }
        }
    }

    // kernels used to check the elements (one per element class, and per material and gradient measure)
    std::map< std::string, std::unique_ptr< ElementKernel > >elementKernels;
    std::map< std::pair< Material *, GradientMeasure >, std::unique_ptr< MaterialKernel > >materialKernels;
    // the generic material kernels (the object oriented material at the IPs), per material and gradient measure
    std::map< std::pair< Material *, GradientMeasure >, std::unique_ptr< MaterialKernel > >genericKernels;
    // elements of each batch: (element class, material, cross section, number of IPs, generic material kernel)
    typedef std::tuple< std::string, int, int, int, bool >GroupKey;
    std::map< GroupKey, std::pair< Material *, std::vector< Element * > > >groups;
    // number of elements left on the object oriented path, by reason
    std::map< std::string, int >refusals;
    // number of batched elements whose material kernel refused them (evaluated by the generic kernel), by reason
    std::map< std::string, int >fallbacks;

    for ( int i = 1; i <= nelem; i++ ) {
        if ( !candidate [ i - 1 ] ) {
            continue;
        }
        Element *e = this->domain->giveElement(i);
        std::string className = e->giveClassName(), reason;
        if ( e->giveParallelMode() != Element_local ) {
            refusals [ "not a local element" ]++;
            continue;
        }

        auto ekIt = elementKernels.find(className);
        if ( ekIt == elementKernels.end() ) {
            ekIt = elementKernels.emplace(className, classFactory.createElementKernel( className.c_str() ) ).first;
        }
        ElementKernel *ek = ekIt->second.get();
        if ( !ek ) {
            refusals [ className + ": no element kernel" ]++;
            continue;
        }
        if ( !ek->accepts(* e, reason) ) {
            refusals [ className + ": " + reason ]++;
            continue;
        }

        // one material at all integration points
        IntegrationRule *ir = e->giveDefaultIntegrationRulePtr();
        Material *mat = ir ? e->giveCrossSection()->giveMaterial( ir->getIntegrationPoint(0) ) : nullptr;
        bool oneMaterial = mat != nullptr;
        for ( int k = 1; oneMaterial && k < ir->giveNumberOfIntegrationPoints(); k++ ) {
            oneMaterial = e->giveCrossSection()->giveMaterial( ir->getIntegrationPoint(k) ) == mat;
        }
        if ( !oneMaterial ) {
            refusals [ className + ": not one material at all integration points" ]++;
            continue;
        }

        // the kernel of the material for the gradient measure of the element
        const GradientMeasure gm = ek->giveGradientMeasure();
        auto mkIt = materialKernels.find({ mat, gm });
        if ( mkIt == materialKernels.end() ) {
            mkIt = materialKernels.emplace(std::make_pair(mat, gm),
                                           classFactory.createMaterialKernel( giveMaterialKernelKey(mat->giveClassName(), gm).c_str() ) ).first;
            if ( mkIt->second ) {
                mkIt->second->initialize(mat);
            }
        }
        MaterialKernel *mk = mkIt->second.get();
        std::string mreason;
        if ( !mk ) {
            mreason = std::string("no material kernel for ") + giveGradientMeasureName(gm);
        } else if ( !mk->accepts(* e, reason) ) {
            mreason = reason;
            mk = nullptr;
        } else if ( gm != mk->giveGradientMeasure() ) {
            // a kernel registered under the key of another measure (a registration error)
            mreason = std::string("material kernel ") + mk->giveName() + " registered for " + giveGradientMeasureName(gm) +
                      " gives another gradient measure";
            mk = nullptr;
        }
        // otherwise the generic kernel of the gradient measure of the element (the object oriented material at
        // the integration points, StructuralMaterialKernel)
        const bool generic = mk == nullptr;
        if ( generic ) {
            auto gkIt = genericKernels.find({ mat, gm });
            if ( gkIt == genericKernels.end() ) {
                gkIt = genericKernels.emplace(std::make_pair(mat, gm),
                                              classFactory.createMaterialKernel( giveGenericMaterialKernelKey(gm).c_str() ) ).first;
                if ( gkIt->second ) {
                    gkIt->second->initialize(mat);
                }
            }
            mk = gkIt->second.get();
            if ( !mk ) {
                refusals [ std::string( mat->giveClassName() ) + ": " + mreason ]++;
                continue;
            }
            if ( !mk->accepts(* e, reason) ) {
                refusals [ std::string( mat->giveClassName() ) + ": " + mreason + "; object oriented material: " + reason ]++;
                continue;
            }
            if ( mkIt->second ) {
                fallbacks [ std::string( mat->giveClassName() ) + ": " + mreason ]++;
            }
        }

        auto &group = groups [ GroupKey(className, mat->giveNumber(), e->giveCrossSection()->giveNumber(),
                                        ir->giveNumberOfIntegrationPoints(), generic) ];
        group.first = mat;
        group.second.push_back(e);
    }

    this->batchOf.assign(nelem, -1);
    this->positionOf.assign(nelem, -1);
    for ( auto &g : groups ) {
        Material *mat = g.second.first;
        auto &elems = g.second.second;
        auto ek = classFactory.createElementKernel( std::get< 0 >(g.first).c_str() );
        const GradientMeasure gm = ek->giveGradientMeasure();
        auto mk = classFactory.createMaterialKernel( ( std::get< 4 >(g.first) ? giveGenericMaterialKernelKey(gm) :
                                                       giveMaterialKernelKey(mat->giveClassName(), gm) ).c_str() );
        mk->initialize(mat);
        ek->initialize(elems);
        for ( std::size_t k = 0; k < elems.size(); k++ ) {
            this->batchOf [ elems [ k ]->giveNumber() - 1 ] = ( int ) this->batches.size();
            this->positionOf [ elems [ k ]->giveNumber() - 1 ] = ( int ) k;
        }
        this->batches.push_back( std::make_unique< ElementBatch >(this->domain, std::move(ek), std::move(mk), elems,
                                                                  this->precomputedGeometry) );
    }

    int nbatched = 0;
    for ( int b : this->batchOf ) {
        nbatched += b >= 0;
    }
    OOFEM_LOG_INFO("Batched elements (domain %d): %d of %d\n", this->domain->giveNumber(), nbatched, nelem);
    for ( auto &b : this->batches ) {
        OOFEM_LOG_INFO("  batch %s\n", b->giveDescription().c_str() );
    }
    for ( auto &f : fallbacks ) {
        OOFEM_LOG_INFO("  object oriented material: %d elements, %s\n", f.second, f.first.c_str() );
    }
    for ( auto &r : refusals ) {
        OOFEM_LOG_INFO("  object oriented path: %d elements, %s\n", r.second, r.first.c_str() );
    }
}


bool
BatchManager :: isActive(TimeStep *tStep)
{
    if ( this->disabled || this->batches.empty() ) {
        return false;
    }
    for ( auto &b : this->batches ) {
        if ( !b->isApplicable(tStep) ) {
            // a warning only if the user asked for the batched path; on by default it is an implementation detail
            if ( this->requested ) {
                OOFEM_WARNING("batched elements switched off for the rest of the analysis: batch %s cannot be used",
                              b->giveDescription().c_str() );
            } else {
                OOFEM_LOG_INFO("Batched elements switched off for the rest of the analysis: batch %s cannot be used\n",
                               b->giveDescription().c_str() );
            }
            this->disabled = true;
            return false;
        }
    }
    return true;
}


bool
BatchManager :: supports(BatchOperation op) const
{
    for ( auto &b : this->batches ) {
        if ( b->supports(op) ) {
            return true;
        }
    }
    return false;
}


void
BatchManager :: assembleVector(BatchOperation op, FloatArray &answer, FloatArray *eNorms, TimeStep *tStep,
                               const VectorAssembler &va, const UnknownNumberingScheme &s)
{
    for ( auto &b : this->batches ) {
        if ( b->supports(op) ) {
            b->assembleVector(op, answer, eNorms, tStep, va, s);
        }
    }
}


void
BatchManager :: assembleTangent(SparseMtrx &answer, const BatchMatrixOperation &mop, TimeStep *tStep,
                                const MatrixAssembler &ma, const UnknownNumberingScheme &s)
{
    std::exception_ptr first;
    try {
        for ( auto &b : this->batches ) {
            if ( b->supports(mop.op) ) {
                b->assembleTangent(answer, mop, tStep, ma, s);
            }
        }
    } catch ( ... ) {
        first = std::current_exception();
    }
    // failures of the material kernels in the parallel regions of the assembly (also cleared after an error)
    try {
        this->raiseFailures();
    } catch ( ... ) {
        if ( !first ) {
            first = std::current_exception();
        }
    }
    if ( first ) {
        std::rethrow_exception(first);
    }
}


void
BatchManager :: raiseFailures()
{
    // every batch clears its failures: the first one is raised
    std::exception_ptr first;
    for ( auto &b : this->batches ) {
        try {
            b->raiseFailures();
        } catch ( ... ) {
            if ( !first ) {
                first = std::current_exception();
            }
        }
    }
    if ( first ) {
        std::rethrow_exception(first);
    }
}


void
BatchManager :: updateInternalState(TimeStep *tStep)
{
    for ( auto &b : this->batches ) {
        b->updateInternalState(tStep);
    }
}


void
BatchManager :: pushTempState(const Element &e) const
{
    if ( this->disabled || this->batchOf.empty() ) {
        return;
    }
    const int b = this->batchOf [ e.giveNumber() - 1 ];
    if ( b >= 0 ) {
        this->batches [ b ]->pushTempState(this->positionOf [ e.giveNumber() - 1 ]);
    }
}


void
BatchManager :: updateFieldStates(TimeStep *tStep, ValueModeType mode)
{
    for ( auto &b : this->batches ) {
        if ( b->supports(BO_FieldState) ) {
            b->updateFieldStates(tStep, mode);
        }
    }
}


void
BatchManager :: updateYourself(TimeStep * /*tStep*/)
{
    // switched off: the object oriented path computed the statuses since
    if ( this->disabled ) {
        return;
    }
    for ( auto &b : this->batches ) {
        b->pushToStatuses();
    }
}


void
BatchManager :: initForNewStep()
{
    if ( this->disabled ) {
        return;
    }
    for ( auto &b : this->batches ) {
        b->pullFromStatuses();
    }
}
} // end namespace oofem
