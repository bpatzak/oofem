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


#include "interactionpfemparticle.h"
#include "timestep.h"
#include "classfactory.h"
#include "floatmatrix.h"
#include "fluidstructureproblem.h"
#include "sm/EngineeringModels/structengngmodel.h"
#include "domain.h"
#include "dof.h"
#include "mathfem.h"
#include "paramkey.h"


namespace oofem {
REGISTER_DofManager(InteractionPFEMParticle);

ParamKey InteractionPFEMParticle::IPK_InteractionPFEMParticle_CoupledNode("couplednode");
/**
 * Constructor. Creates a particle with number n, belonging to aDomain.
 */
InteractionPFEMParticle :: InteractionPFEMParticle(int n, Domain *aDomain) : PFEMParticle(n, aDomain), coupledNode(0)
{ }
//from hanging node

/**
 * Gets from the source line from the data file all the data of the receiver.
 */
void
InteractionPFEMParticle :: initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority)
{
    PFEMParticle :: initializeFrom(ir, priority);
    ParameterManager &ppm =  this->giveDomain()->dofmanPPM;
    PM_UPDATE_PARAMETER(coupledNode, ppm, ir, this->number, IPK_InteractionPFEMParticle_CoupledNode, priority) ;
}

/**
 * Checks internal data consistency in node.
 */
int
InteractionPFEMParticle :: checkConsistency()
{
    return PFEMParticle :: checkConsistency();
}

void
InteractionPFEMParticle :: updateYourself(TimeStep *tStep)
{
    PFEMParticle :: updateYourself(tStep);
}

void
InteractionPFEMParticle :: givePrescribedUnknownVector(FloatArray &answer, const IntArray &dofIDArry,
                                                       ValueModeType mode, TimeStep *stepN)
{
    answer.resize( dofIDArry.giveSize() );

    // the velocity of the coupled structural node (V_u, V_v, V_w from the velocities of its D_u, D_v, D_w) from the
    // second iteration of the coupling on; before it, and outside a FluidStructureProblem, the prescribed values
    // (the answer was indexed by the dof ID, 7 and 8, beyond its size: a heap corruption)
    FluidStructureProblem *fsiProblem = this->giveFluidStructureMasterProblem();
    StructuralEngngModel *structuralProblem = fsiProblem ? this->giveStructuralProblem() : nullptr;
    DofManager *dman = structuralProblem && fsiProblem->giveIterationNumber() >= 1 ? this->giveCoupledStructuralNode() : nullptr;
    int j = 1;
    for ( int dofid: dofIDArry ) {
        DofIDItem sid = dofid == V_u ? D_u : dofid == V_v ? D_v : dofid == V_w ? D_w : Undef;
        if ( dman && sid != Undef ) {
            answer.at(j++) = dman->giveDofWithID(sid)->giveUnknown(VM_Velocity, stepN);
        } else {
            answer.at(j++) = this->giveDofWithID(dofid)->giveBcValue(mode, stepN);
        }
    }

    // Transform to global c.s.
    FloatMatrix L2G;
    if (this->computeL2GTransformation(L2G, dofIDArry)) {
        answer.rotatedWith(L2G, 'n');
    }
}

void
InteractionPFEMParticle::giveCoupledVelocities(FloatArray &answer, TimeStep *stepN)
{
    // the velocities of the D_u and D_v dofs of the coupled node (the first two entries of its complete vector were
    // taken, right only when they come first)
    if ( DofManager *dman = this->giveCoupledStructuralNode() ) {
        answer = FloatArray::fromIniList({ dman->giveDofWithID(D_u)->giveUnknown(VM_Velocity, stepN),
                                           dman->giveDofWithID(D_v)->giveUnknown(VM_Velocity, stepN) });
    }
}


DofManager *
InteractionPFEMParticle::giveCoupledStructuralNode()
{
    // coupledNode is the label of the node in the input of the structural problem (it was used as its place)
    StructuralEngngModel *structuralProblem = this->giveStructuralProblem();
    if ( !structuralProblem ) {
        return nullptr;
    }
    Domain *d = structuralProblem->giveDomain(1);
    return d->giveDofManager( d->giveDofManPlaceInArray(coupledNode) );
}

#ifdef __OOFEG
void InteractionPFEMParticle :: drawScalar(oofegGraphicContext &gc)
{
    PFEMParticle :: drawScalar(gc);
}
#endif

StructuralEngngModel*
InteractionPFEMParticle :: giveStructuralProblem()
{
    StructuralEngngModel *structuralProblem = NULL;
    FluidStructureProblem *fsiProblem = this->giveFluidStructureMasterProblem();
    if (fsiProblem)
    {
        for ( int i = 1; i <= fsiProblem->giveNumberOfSlaveProblems(); i++ ) {
            structuralProblem = dynamic_cast<StructuralEngngModel*>(fsiProblem->giveSlaveProblem(i));
        }
    }
    return structuralProblem;
}

FluidStructureProblem*
InteractionPFEMParticle :: giveFluidStructureMasterProblem()
{
    FluidStructureProblem *fsiProblem = dynamic_cast<FluidStructureProblem*>(domain->giveEngngModel()->giveMasterEngngModel());

    return fsiProblem;
}
} // end namespace oofem
