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

#include "equationnumberingstrategy.h"
#include "domain.h"
#include "element.h"
#include "generalboundarycondition.h"
#include "dynamicinputrecord.h"
#include "engngm.h"
#include "activebc.h"
#include "dof.h"
#include "dofmanager.h"
#include "intarray.h"
#include "unknownnumberingscheme.h"

#include <algorithm>
#include <functional>
#include <unordered_map>
#include <utility>

namespace oofem {
void
EquationNumberingStrategy :: initializeFrom(const std :: shared_ptr< InputRecord > &ir)
{
    IR_GIVE_OPTIONAL_FIELD(ir, placeMultipliers, _IFT_EquationNumberingStrategy_placeMultipliers);
}


void
EquationNumberingStrategy :: giveInputRecord(DynamicInputRecord &input)
{
    input.setField(std :: string( this->giveInputRecordName() ), _IFT_EngngModel_eqNumbering);
    input.setField(placeMultipliers, _IFT_EquationNumberingStrategy_placeMultipliers);
}


std :: vector< DofManager * >
EquationNumberingStrategy :: giveInputOrder(Domain *d)
{
    std :: vector< DofManager * >order;
    order.reserve( d->giveNumberOfDofManagers() );
    for ( auto &dman : d->giveDofManagers() ) {
        order.push_back( dman.get() );
    }
    for ( auto &elem : d->giveElements() ) {
        int n = elem->giveNumberOfInternalDofManagers();
        for ( int k = 1; k <= n; k++ ) {
            order.push_back( elem->giveInternalDofManager(k) );
        }
    }
    return order;
}


std :: vector< DofManager * >
EquationNumberingStrategy :: giveBoundaryConditionDofManagers(Domain *d)
{
    std :: vector< DofManager * >bcDmans;
    for ( auto &bc : d->giveBcs() ) {
        int n = bc->giveNumberOfInternalDofManagers();
        for ( int k = 1; k <= n; k++ ) {
            bcDmans.push_back( bc->giveInternalDofManager(k) );
        }
    }
    return bcDmans;
}


namespace {
/**
 * Numbering scheme used only to find the couplings of the boundary condition multipliers (see
 * EquationNumberingStrategy::addBoundaryConditionDofManagers). Every DOF gets a code: the DOFs of the dof managers of
 * the order first (codes 1 ... giveNumberOfOrderCodes(), by dof manager in the order), then the DOFs of the boundary
 * condition dof managers.
 * The scheme returns the code of a free primary DOF of the order and of every DOF of a boundary condition dof manager,
 * and 0 for prescribed and slave DOFs (location arrays give the masters of slaves). The codes only identify the DOFs;
 * no equation is assembled with them.
 */
class CouplingNumbering : public UnknownNumberingScheme
{
    /// Code of the first DOF of each dof manager, minus 1.
    std :: unordered_map< const DofManager *, int >base;
    /// Position in the order (from 1) of the dof manager of each code of the order (index code - 1).
    std :: vector< int >posOf;
    /// Boundary condition dof manager (index in bcDmans) of each multiplier code (index code - posOf.size() - 1).
    std :: vector< int >bcOf;
    TimeStep *tStep;

public:
    CouplingNumbering(const std :: vector< DofManager * > &order, const std :: vector< DofManager * > &bcDmans,
                      TimeStep *tStep) : tStep(tStep)
    {
        for ( std :: size_t i = 0; i < order.size(); i++ ) {
            base [ order [ i ] ] = ( int ) posOf.size();
            posOf.insert( posOf.end(), order [ i ]->giveNumberOfDofs(), ( int ) i + 1 );
        }
        for ( std :: size_t k = 0; k < bcDmans.size(); k++ ) {
            base [ bcDmans [ k ] ] = ( int ) ( posOf.size() + bcOf.size() );
            bcOf.insert( bcOf.end(), bcDmans [ k ]->giveNumberOfDofs(), ( int ) k );
        }
    }

    int giveNumberOfOrderCodes() const { return ( int ) posOf.size(); }
    int giveNumberOfMultiplierCodes() const { return ( int ) bcOf.size(); }
    /// Position in the order (from 1) of the dof manager of an order code.
    int givePosition(int code) const { return posOf [ code - 1 ]; }
    /// Boundary condition dof manager (index in bcDmans) of a multiplier code.
    int giveBcDman(int code) const { return bcOf [ code - posOf.size() - 1 ]; }

    int giveDofEquationNumber(Dof *dof) const override
    {
        auto it = base.find( dof->giveDofManager() );
        if ( it == base.end() ) {
            return 0;
        }
        int code = it->second + 1;
        for ( Dof *d : *dof->giveDofManager() ) {
            if ( d == dof ) {
                break;
            }
            code++;
        }
        // a prescribed DOF is not in the system: a multiplier coupled only to it is not helped by its position
        if ( code <= ( int ) posOf.size() && ( !dof->isPrimaryDof() || dof->hasBc(tStep) ) ) {
            return 0;
        }
        return code;
    }
};
}


std :: vector< DofManager * >
EquationNumberingStrategy :: addBoundaryConditionDofManagers(Domain *d, TimeStep *tStep,
                                                             const std :: vector< DofManager * > &order, bool place)
{
    // the internal dof managers of the boundary conditions, with their conditions
    std :: vector< DofManager * >bcDmans;
    std :: vector< GeneralBoundaryCondition * >bcOfDman;
    for ( auto &bc : d->giveBcs() ) {
        for ( int k = 1; k <= bc->giveNumberOfInternalDofManagers(); k++ ) {
            bcDmans.push_back( bc->giveInternalDofManager(k) );
            bcOfDman.push_back( bc.get() );
        }
    }

    // (p, k): boundary condition dof manager k numbered right before order[p - 1]; p = 0: after the whole order
    std :: vector< std :: pair< int, int > >placed;
    placed.reserve( bcDmans.size() );
    if ( place && !bcDmans.empty() && !d->giveEngngModel()->isParallel() ) {
        CouplingNumbering scheme(order, bcDmans, tStep);
        const int nc = scheme.giveNumberOfOrderCodes();
        const int nm = scheme.giveNumberOfMultiplierCodes();
        // the free DOFs of the order coupled to each multiplier DOF (row r = code - nc - 1)
        std :: vector< std :: vector< int > >adj(nm);
        std :: vector< std :: size_t >compacted(nm, 0); // size of each list after its last sort
        auto compact = [](std :: vector< int > &a) {
            std :: sort( a.begin(), a.end() );
            a.erase( std :: unique( a.begin(), a.end() ), a.end() );
        };
        auto couple = [ nc, &adj, &compacted, &compact ](const IntArray &mloc, const IntArray &loc) {
            // an entry block couples each of its rows with each of its columns
            for ( int c : mloc ) {
                if ( c > nc ) {
                    auto &a = adj [ c - nc - 1 ];
                    for ( int f : loc ) {
                        if ( f > 0 && f <= nc ) {
                            a.push_back(f);
                        }
                    }
                    // a DOF shared by many blocks (elements) comes many times: keep the list at most about twice its
                    // final size
                    if ( a.size() > 2 * compacted [ c - nc - 1 ] + 1024 ) {
                        compact(a);
                        compacted [ c - nc - 1 ] = a.size();
                    }
                }
            }
        };
        GeneralBoundaryCondition *done = nullptr;
        for ( std :: size_t k = 0; k < bcDmans.size(); k++ ) {
            auto abc = dynamic_cast< ActiveBoundaryCondition * >( bcOfDman [ k ] );
            if ( !abc || bcOfDman [ k ] == done ) {
                continue;
            }
            done = bcOfDman [ k ]; // the dof managers of one condition are consecutive
            std :: vector< IntArray >rows, cols;
            abc->giveLocationArrays(rows, cols, TangentStiffnessMatrix, scheme, scheme);
            for ( std :: size_t i = 0; i < rows.size(); i++ ) {
                couple(rows [ i ], cols [ i ]);
                couple(cols [ i ], rows [ i ]);
            }
        }
        auto byPosition = [](const std :: pair< int, int > &a, const std :: pair< int, int > &b) {
            return a.first < b.first;
        };
        // first and last position in the order coupled to each boundary condition dof manager (0: none)
        std :: vector< int >first(bcDmans.size(), 0), last(bcDmans.size(), 0);
        for ( int r = 0; r < nm; r++ ) {
            auto &a = adj [ r ];
            compact(a);
            if ( !a.empty() ) {
                int k = scheme.giveBcDman(nc + r + 1);
                int lo = scheme.givePosition( a.front() ), hi = scheme.givePosition( a.back() );
                first [ k ] = first [ k ] ? std :: min(first [ k ], lo) : lo;
                last [ k ] = std :: max(last [ k ], hi);
            }
        }
        // the candidates for a place before their last coupled dof manager: coupled to two dof managers at least,
        // by that position (and in the order of the conditions at one position)
        std :: vector< std :: pair< int, int > >cand;
        for ( std :: size_t k = 0; k < bcDmans.size(); k++ ) {
            if ( first [ k ] && first [ k ] != last [ k ] ) {
                cand.emplace_back(last [ k ], ( int ) k);
            }
        }
        std :: stable_sort(cand.begin(), cand.end(), byPosition);
        // The leading block that ends with the multipliers placed before position p needs (besides a nonsingular
        // stiffness block, see the header) the coupling rows of all multipliers placed so far, restricted to the
        // DOFs before p, to be independent. Necessary for that: a matching of every multiplier DOF to its own
        // coupled free DOF before its place (structural rank; e.g. two multipliers coupled before p only to one
        // DOF fail it). It is kept by augmenting paths (Kuhn); a dof manager that cannot be matched stays last,
        // where the leading blocks it enters hold all its couplings.
        std :: vector< int >colRow(nc + 1, -1), limit(nm, 0), visited(nc + 1, 0);
        std :: vector< std :: pair< int *, int > >undo; // (changed entry, old value) of the current try
        int stamp = 0;
        std :: function< bool(int) >augment = [ & ](int r) -> bool {
            for ( int f : adj [ r ] ) {
                if ( scheme.givePosition(f) >= limit [ r ] ) {
                    break; // the codes, and so the positions, are ascending
                }
                if ( visited [ f ] == stamp ) {
                    continue;
                }
                visited [ f ] = stamp;
                if ( colRow [ f ] < 0 || augment(colRow [ f ]) ) {
                    undo.emplace_back(& colRow [ f ], colRow [ f ]);
                    colRow [ f ] = r;
                    return true;
                }
            }
            return false;
        };
        std :: vector< char >isPlaced(bcDmans.size(), 0);
        std :: vector< int >rowBase(bcDmans.size(), 0);
        for ( int r = nm - 1; r >= 0; r-- ) {
            rowBase [ scheme.giveBcDman(nc + r + 1) ] = r;
        }
        for ( auto &c : cand ) {
            int k = c.second;
            int b = rowBase [ k ], nk = bcDmans [ k ]->giveNumberOfDofs(); // the rows of k are consecutive
            bool ok = true;
            undo.clear();
            for ( int r = b; ok && r < b + nk; r++ ) {
                limit [ r ] = c.first;
                stamp++;
                ok = adj [ r ].empty() || augment(r); // a DOF without couplings (none in the pattern) is not checked
            }
            if ( ok ) {
                placed.emplace_back(c.first, k);
                isPlaced [ k ] = 1;
            } else {
                for ( auto it = undo.rbegin(); it != undo.rend(); ++it ) {
                    * it->first = it->second;
                }
                for ( int r = b; r < b + nk; r++ ) {
                    limit [ r ] = 0;
                }
            }
        }
        for ( std :: size_t k = 0; k < bcDmans.size(); k++ ) {
            if ( !isPlaced [ k ] ) {
                placed.emplace_back(0, ( int ) k); // after the whole order, as before
            }
        }
        std :: stable_sort(placed.begin(), placed.end(), byPosition);
    } else {
        for ( std :: size_t k = 0; k < bcDmans.size(); k++ ) {
            placed.emplace_back(0, ( int ) k);
        }
    }

    std :: vector< DofManager * >answer;
    answer.reserve( order.size() + bcDmans.size() );
    auto next = placed.begin();
    while ( next != placed.end() && next->first == 0 ) {
        ++next;
    }
    for ( std :: size_t p = 0; p < order.size(); p++ ) {
        for ( ; next != placed.end() && next->first == ( int ) p + 1; ++next ) {
            answer.push_back( bcDmans [ next->second ] );
        }
        answer.push_back( order [ p ] );
    }
    for ( auto it = placed.begin(); it != placed.end() && it->first == 0; ++it ) {
        answer.push_back( bcDmans [ it->second ] );
    }
    return answer;
}
} // end namespace oofem
