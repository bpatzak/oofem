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


// Unit tests of ActiveDof: the master dof managers of a dof that an active boundary condition
// ties to dofs of other dof managers

#include "activebc.h"
#include "activedof.h"
#include "dofmanager.h"
#include "domain.h"
#include "dummyengngm.h"
#include "intarray.h"
#include "masterdof.h"
#include "node.h"

#include <catch2/catch_test_macros.hpp>
#include <memory>

using namespace oofem;

namespace {
/// Active boundary condition that ties its active dofs to the D_u dofs of dof managers 1 and 2.
class TwoMasterBC : public ActiveBoundaryCondition
{
public:
    TwoMasterBC(int n, Domain *d) : ActiveBoundaryCondition(n, d) { }
    bool isPrimaryDof(ActiveDof *dof) override { return false; }
    int giveNumberOfMasterDofs(ActiveDof *dof) override { return 2; }
    Dof *giveMasterDof(ActiveDof *dof, int mdof) override
    {
        return this->domain->giveDofManager(mdof)->giveDofWithID(D_u);
    }
    const char *giveClassName() const override { return "TwoMasterBC"; }
    const char *giveInputRecordName() const override { return "twomasterbc"; }
};
} // namespace

TEST_CASE("ActiveDof lists the dof managers of its masters", "[activedof]")
{
    DummyEngngModel model(1);
    Domain domain(1, 0, & model);
    domain.resizeDofManagers(3);
    for ( int i = 1; i <= 3; i++ ) {
        auto node = std :: make_unique< Node >(i, & domain);
        if ( i < 3 ) {
            node->appendDof( new MasterDof(node.get(), D_u) );
        } else {
            node->appendDof( new ActiveDof(node.get(), D_u, 1) );
        }
        domain.setDofManager( i, std :: move(node) );
    }
    domain.resizeBoundaryConditions(1);
    domain.setBoundaryCondition( 1, std :: make_unique< TwoMasterBC >(1, & domain) );

    Dof *dof = domain.giveDofManager(3)->giveDofWithID(D_u);
    REQUIRE_FALSE( dof->isPrimaryDof() );
    REQUIRE( dof->giveNumberOfPrimaryMasterDofs() == 2 );

    // One entry per primary master dof, no padding
    IntArray masters;
    dof->giveMasterDofManArray(masters);
    REQUIRE( masters.giveSize() == 2 );
    REQUIRE( masters.at(1) == 1 );
    REQUIRE( masters.at(2) == 2 );

    // The same through the dof manager (used by the load balancer and the quasicontinuum numbering)
    IntArray dofMans;
    REQUIRE( domain.giveDofManager(3)->giveMasterDofMans(dofMans) );
    REQUIRE( dofMans.giveSize() == 2 );
    REQUIRE( dofMans.at(1) == 1 );
    REQUIRE( dofMans.at(2) == 2 );
}
