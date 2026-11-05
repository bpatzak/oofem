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

#include "termlibrarythm.h"
#include "material.h"
#include "crosssection.h"
#include "gausspoint.h"
#include "floatmatrix.h"
#include "floatarray.h"
#include "classfactory.h"
#include "engngm.h"

namespace oofem {

namespace {
Material *giveMaterial(MPElement &cell, GaussPoint *gp)
{
    return cell.giveCrossSection()->giveMaterial(gp);
}
} // end anonymous namespace


void
THMStressTerm::evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    FloatMatrix b, d, btd;
    cell.computeGradSymMatrixAt(b, this->testField, gp);
    giveMaterial(cell, gp)->giveCharacteristicMatrix(d, TangentStiffness, gp, tStep);
    btd.beTProductOf(b, d);
    cell.computeGradSymMatrixAt(b, this->field, gp);
    answer.beProductOf(btd, b);
}


void
THMStressTerm::evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    FloatMatrix b;
    FloatArray sig;
    cell.computeGradSymMatrixAt(b, this->testField, gp);
    giveMaterial(cell, gp)->giveCharacteristicVector(sig, Stress, gp, tStep);
    answer.beTProductOf(b, sig);
}


void
THMGravityFluxTerm::evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    Material *mat = giveMaterial(cell, gp);
    FloatMatrix grad, c, gtc;
    mat->giveCharacteristicMatrix(c, this->permeability, gp, tStep);
    c.times( mat->giveCharacteristicValue(this->density, gp, tStep) );
    cell.computeGradMatrixAt(grad, this->testField, gp);
    gtc.beTProductOf(grad, c);
    answer.beProductOf(gtc, this->g);
}


void
THMAdvectionTerm::computeTangent(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    Material *mat = giveMaterial(cell, gp);
    // Darcy flux of the fluid
    FloatMatrix k, grad, n, nq;
    FloatArray rp, gradp, q;
    cell.computeGradMatrixAt(grad, this->fluid, gp);
    cell.getUnknownVector(rp, this->fluid, VM_TotalIntrinsic, tStep);
    gradp.beProductOf(grad, rp);
    if ( this->g.giveSize() ) {
        gradp.add(-mat->giveCharacteristicValue(this->density, gp, tStep), this->g);
    }
    mat->giveCharacteristicMatrix(k, this->permeability, gp, tStep);
    k.negated();
    q.beProductOf(k, gradp);

    // N^T c q^T Grad(u)
    cell.computeNMatrixAt(n, this->testField, gp);
    double c = this->hasCapacity ? mat->giveCharacteristicValue(this->capacity, gp, tStep) : 1.0;
    nq.resize(n.giveNumberOfColumns(), q.giveSize() );
    for ( int i = 1; i <= n.giveNumberOfColumns(); i++ ) {
        for ( int j = 1; j <= q.giveSize(); j++ ) {
            nq.at(i, j) = n.at(1, i) * c * q.at(j);
        }
    }
    cell.computeGradMatrixAt(grad, this->field, gp);
    answer.beProductOf(nq, grad);
}


void
THMAdvectionTerm::evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    this->computeTangent(answer, cell, gp, tStep);
}


void
THMAdvectionTerm::evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    FloatMatrix k;
    FloatArray r;
    this->computeTangent(k, cell, gp, tStep);
    cell.getUnknownVector(r, this->field, VM_TotalIntrinsic, tStep);
    answer.beProductOf(k, r);
}


void
THMSourceTerm::evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    if ( !this->hasLhs ) {
        answer.clear();
        return;
    }
    FloatMatrix n, d, ntd;
    cell.computeNMatrixAt(n, this->testField, gp);
    giveMaterial(cell, gp)->giveCharacteristicMatrix(d, this->lhsMode, gp, tStep);
    ntd.beTProductOf(n, d);
    cell.computeNMatrixAt(n, this->field, gp);
    answer.beProductOf(ntd, n);
}


void
THMSourceTerm::evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    Material *mat = giveMaterial(cell, gp);
    double s = 0.0;
    for ( MatResponseMode m : this->sources ) {
        s += mat->giveCharacteristicValue(m, gp, tStep);
    }
    FloatMatrix n;
    cell.computeNMatrixAt(n, this->testField, gp);
    answer.resize( n.giveNumberOfColumns() );
    for ( int i = 1; i <= n.giveNumberOfColumns(); i++ ) {
        answer.at(i) = this->sign * n.at(1, i) * s;
    }
}


void
THMBodyWeightTerm::evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const
{
    FloatMatrix n;
    cell.computeNMatrixAt(n, this->testField, gp);
    FloatArray f = this->g;
    f.times( giveMaterial(cell, gp)->give('d', gp) );
    answer.beTProductOf(n, f);
}

} // end namespace oofem
