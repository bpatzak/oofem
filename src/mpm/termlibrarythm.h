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

#ifndef termlibrarythm_h
#define termlibrarythm_h

/**
 * Terms of the thermo-hydro-mechanical (THM) weak form, as used by the THM(C) elements (thm.h),
 * besides the generic OperatorTerm (termlibrary5.h).
 *
 * Each term is the hardwired counterpart of an expression of the symbolic formulation; the
 * documentation of each class gives the expression. The constitutive coefficients are queried from
 * the material by MatResponseMode.
 */

#include "mpm.h"
#include "matresponsemode.h"
#include "valuemodetype.h"
#include "stateoperator.h"

#include <vector>

namespace oofem {

/**
 * Effective stress term of the momentum balance: tangent Grad_s(w)^T D Grad_s(u), residual
 * Grad_s(w)^T sigma, with D the TangentStiffness and sigma the Stress of the material.
 *
 * Symbolic equivalent: "Grad_s(du,gp).T * MDer(gp,ts,TangentStiffness) * Grad_s(u,gp)" and
 * "Grad_s(du,gp).T * MVec(gp,ts,Stress)".
 */
class THMStressTerm : public GenericCellTerm
{
public:
    THMStressTerm(const Variable *testField, const Variable *unknownField) : GenericCellTerm(testField, unknownField, _Unknown) { }

    void evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void getDimensions(Element &cell) const override { }
};


/**
 * Gravity driven part of the Darcy flux of a fluid, a load term of its mass balance:
 * Grad(w)^T (K rho) g, with K the permeability (mobility) and rho the density of the fluid.
 *
 * Symbolic equivalent: "c = MDer(gp,ts,perm)*MProp(gp,ts,dens); Grad(dp,gp).T*c*g".
 */
class THMGravityFluxTerm : public GenericCellTerm
{
protected:
    MatResponseMode permeability, density;
    FloatArray g;

public:
    THMGravityFluxTerm(const Variable *testField, MatResponseMode permeability, MatResponseMode density, const FloatArray &g) :
        GenericCellTerm(testField, testField, _Unknown), permeability(permeability), density(density), g(g) { }

    void evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override { answer.clear(); }
    void evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void getDimensions(Element &cell) const override { }
};


/**
 * Advection of a scalar field (temperature, concentration) by the Darcy flux of a fluid:
 * tangent N(w)^T c q^T Grad(u), residual N(w)^T c q^T Grad(u) r, with
 * q = -K (Grad(p) p_r - rho g) the Darcy flux of the fluid (pressure p, permeability K, density
 * rho) and c a material value (the volumetric heat capacity of the fluid), or one.
 *
 * The tangent leaves out the dependence of the flux on the pressure.
 *
 * Symbolic equivalent: "q = -MDer(gp,ts,perm)*(Grad(p,gp)*ru(p,cell,ts) - MProp(gp,ts,dens)*g);
 * N(dT,gp).T * MProp(gp,ts,cap) * q.T * Grad(T,gp)".
 */
class THMAdvectionTerm : public GenericCellTerm
{
protected:
    const Variable *fluid;
    MatResponseMode permeability, density, capacity;
    bool hasCapacity;
    FloatArray g;

public:
    THMAdvectionTerm(const Variable *testField, const Variable *unknownField, const Variable *fluid, MatResponseMode permeability,
                     MatResponseMode density, const FloatArray &g, bool hasCapacity = false, MatResponseMode capacity = MatResponseMode::MRM_ScalarOne) :
        GenericCellTerm(testField, unknownField, _Unknown), fluid(fluid), permeability(permeability), density(density),
        capacity(capacity), hasCapacity(hasCapacity), g(g) { }

    void evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void getDimensions(Element &cell) const override { }

protected:
    void computeTangent(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const;
};


/**
 * Volumetric source: residual sign * N(w)^T sum_i s_i, the s_i being material values; optionally,
 * a tangent N(w)^T D N(u) with D a material coefficient.
 *
 * Symbolic equivalent: "sign*N(dw,gp).T * (MProp(gp,ts,s1) + ...)" and, with a tangent,
 * "N(dw,gp).T * MDer(gp,ts,lmode) * N(u,gp)".
 */
class THMSourceTerm : public GenericCellTerm
{
protected:
    std::vector< MatResponseMode > sources;
    double sign;
    bool hasLhs;
    MatResponseMode lhsMode;

public:
    THMSourceTerm(const Variable *testField, const Variable *unknownField, std::vector< MatResponseMode > sources, double sign,
                  bool hasLhs = false, MatResponseMode lhsMode = MatResponseMode::MRM_ScalarOne) :
        GenericCellTerm(testField, unknownField, _Unknown), sources(std::move(sources) ), sign(sign), hasLhs(hasLhs), lhsMode(lhsMode) { }

    void evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void getDimensions(Element &cell) const override { }
};


/**
 * Body weight of the mixture, a load term of the momentum balance: N(w)^T rho g, rho being the
 * density ('d') of the material.
 */
class THMBodyWeightTerm : public GenericCellTerm
{
protected:
    FloatArray g;

public:
    THMBodyWeightTerm(const Variable *testField, const FloatArray &g) : GenericCellTerm(testField, testField, _Unknown), g(g) { }

    void evaluate_lin(FloatMatrix &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override { answer.clear(); }
    void evaluate(FloatArray &answer, MPElement &cell, GaussPoint *gp, TimeStep *tStep) const override;
    void getDimensions(Element &cell) const override { }
};

} // end namespace oofem
#endif // termlibrarythm_h
