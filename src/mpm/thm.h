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
#ifndef thm_h
#define thm_h

/**
 * Thermo-hydro-mechanical (THM) and THM-chemical (THMC) elements of the multiphysics module.
 *
 * The elements hardwire the weak form of a porous medium with a deformable skeleton (u), two
 * fluid phases (p1, p2), temperature (T) and two dissolved constituents (c1, c2). Each concrete
 * element carries a subset of these fields; the terms of the weak form acting on fields the
 * element does not carry are left out.
 *
 * The weak form is a table of terms, each tagged with the role it has in the time discretization
 * (see THMTermGroup), which is the same classification the symbolic formulation uses for its
 * lhsterms, lhsdotterms and rhsterms. The table is built by THMFormulation from the options of the
 * THM cross section, once per element class and cross section.
 *
 * The constitutive coefficients are queried from the material through MatResponseMode, by the
 * same modes the symbolic THM input files use.
 */

#include "mpm.h"
#include "CrossSections/simplecrosssection.h"

#include <memory>
#include <vector>
#include <map>

#define _IFT_THMCrossSection_Name "thmcs"
#define _IFT_THMCrossSection_gravity "gravity"
#define _IFT_THMCrossSection_nobodyweight "nobodyweight"
#define _IFT_THMCrossSection_nogravityflux "nogravityflux"
#define _IFT_THMCrossSection_noheatadvection "noheatadvection"
#define _IFT_THMCrossSection_nosolventadvection "nosolventadvection"
#define _IFT_THMCrossSection_nosolventsources "nosolventsources"
#define _IFT_THMCrossSection_heatsource "heatsource"
#define _IFT_THMCrossSection_resinsink "resinsink"
#define _IFT_THMCrossSection_vaporization "vaporization"
#define _IFT_THMCrossSection_gasregularization "gasregularization"
#define _IFT_THMCrossSection_stabcapacity "stabcapacity"

namespace oofem {

class THMElement;

/// Physical fields of the THM(C) formulation, in the order their dofs appear in a node.
enum THMField { THM_u = 0, THM_p1, THM_p2, THM_T, THM_c1, THM_c2, THM_NFields };

/**
 * Fields of an element class: the unknown and test variable of every field the class carries,
 * and the geometry interpolation. One instance is shared by all elements of the class.
 */
struct THMFieldSet {
    /// Unknown field; its interpolation is null when the class does not carry the field.
    Variable unknown [ THM_NFields ];
    /// Test (weighting) field of the corresponding unknown.
    Variable test [ THM_NFields ];
    const FEInterpolation *geometry = nullptr;
    /// Name of the class, for messages.
    std::string name;

    /// @name Dof layout, derived from the fields by setUpDofLayout
    //@{
    /// Dof ids of every node.
    std::vector< IntArray > nodeDofIDs;
    /// Positions, in the element vector, of the dofs of a field at every node (empty where the field has none).
    std::vector< IntArray > nodeCodeNumbers [ THM_NFields ];
    /// Positions, in the element vector, of all the dofs of a field, in the order of its interpolation.
    IntArray codeNumbers [ THM_NFields ];
    /// Number of dofs of the element.
    int numberOfDofs = 0;
    /// Largest dof id of the fields.
    int maxDofID = 0;
    //@}

    bool isActive(int f) const { return this->unknown [ f ].interpolation != nullptr; }

    /**
     * Derives the dof layout of an element with the given number of nodes: a node carries the dofs
     * of every field whose interpolation uses it, in the THMField order.
     */
    void setUpDofLayout(int nnodes);
};

/// Role of a term in the time discretization.
enum THMTermGroup {
    THM_Lhs,    ///< rate-independent term; tangent weighted by alpha, residual evaluated every iteration
    THM_LhsDot, ///< rate term; tangent weighted by 1/dt, residual evaluated every iteration
    THM_Rhs,    ///< load term; evaluated once per step and added to the external forces
};

/// A term of the weak form and how it is used.
struct THMTermEntry {
    std::unique_ptr< Term > term;
    THMTermGroup group;
    /// Whether the term has a tangent (some terms only contribute to the residual).
    bool hasLhs = true;
    /// Whether the term has a residual (some terms only contribute to the tangent).
    bool hasRhs = true;
    /// Short description, for messages.
    std::string name;
};

/**
 * The weak form of the THM(C) problem for one element class, as a table of terms.
 */
class THMFormulation
{
public:
    std::vector< THMTermEntry > terms;
};

/**
 * Cross section of the THM(C) elements, carrying the options of the formulation:
 * - gravity: gravity acceleration vector, one component per spatial dimension; without it, the
 *   formulation has no gravity terms at all.
 * - nobodyweight, nogravityflux: leave out the body weight of the mixture (momentum balance) or the
 *   gravity-driven part of the Darcy flux (mass balances); gravity still enters the Darcy flux
 *   that advects heat and constituents.
 * - noheatadvection, nosolventadvection: leave out the advection of heat or of the dissolved
 *   constituents by the fluid 1 (and 2) Darcy flux.
 * - nosolventsources: leave out the generation of the dissolved constituents.
 * - heatsource: include the volumetric heat source (MatResponseMode::HeatSource).
 * - resinsink: the generation of the constituents is a sink of fluid 1.
 * - vaporization: vaporization of fluid 1 into fluid 2 (MatResponseMode::VaporizationRate).
 * - gasregularization: penalty regularizing the fluid 2 mass balance.
 * - stabcapacity: use the stabilized storage coefficients in the tangent.
 *
 * Builds and owns the term tables (THMFormulation) of the elements using it.
 */
class THMCrossSection : public SimpleCrossSection
{
protected:
    FloatArray gravity;
    bool bodyWeight = true;
    bool gravityFlux = true;
    bool heatAdvection = true;
    bool solventAdvection = true;
    bool solventSources = true;
    bool heatSource = false;
    bool resinSink = false;
    bool vaporization = false;
    double gasRegularization = 0.0;
    bool stabCapacity = false;

    /// Term tables, by the field set of the element class they were built for.
    std::map< const THMFieldSet *, std::unique_ptr< THMFormulation > > formulations;

public:
    THMCrossSection(int n, Domain *d) : SimpleCrossSection(n, d) { }

    void initializeFrom(const std::shared_ptr< InputRecord > &ir) override;
    const char *giveClassName() const override { return "THMCrossSection"; }
    const char *giveInputRecordName() const override { return _IFT_THMCrossSection_Name; }

    /**
     * Returns the term table for the given element class, building it on first request. The
     * elements request theirs in postInitialize, so the table is complete before any assembly.
     */
    const THMFormulation &giveFormulation(const THMFieldSet &fields);

protected:
    void buildFormulation(THMFormulation &answer, const THMFieldSet &fields);
};

/**
 * Base class of the THM(C) elements.
 *
 * Responds to the generic MPM characteristic types MPM_LhsMatrix, MPM_LhsDotMatrix and
 * MPM_InternalResidual, and to ExternalForcesVector, by integrating the terms of its formulation.
 * The dof layout is derived from the fields of the element class: a node carries the dofs of every
 * field whose interpolation uses it, in the THMField order.
 */
class THMElement : public MPElement
{
protected:
    /// The term table, set in postInitialize.
    const THMFormulation *formulation = nullptr;
    /**
     * Sums of the squared residual contributions of the rate terms, by dof id, recorded by the last
     * evaluation of the internal residual; see assembleResidualNorms.
     */
    FloatArray rateResidualSquares;

public:
    THMElement(int n, Domain *d) : MPElement(n, d) { }

    /// Fields of the element class.
    virtual const THMFieldSet &giveFieldSet() const = 0;

    void postInitialize() override;

    void giveCharacteristicMatrix(FloatMatrix &answer, CharType type, TimeStep *tStep) override;
    void giveCharacteristicVector(FloatArray &answer, CharType type, ValueModeType mode, TimeStep *tStep) override;

    /**
     * Adds the squared residual contributions of the rate terms, by dof id, to @p answer.
     *
     * This is the reference against which the convergence of the residual of each dof group is
     * measured. It is evaluated term by term and from the rate terms only, which is how the
     * symbolic formulation evaluates it, so that a problem converges in the same iterations
     * whichever of the two describes it.
     *
     * The contributions are those recorded by the last evaluation of the internal residual
     * (MPM_InternalResidual), which the solver requests right before.
     *
     * @param dofScale Scaling of the equations, by dof id; empty for no scaling.
     */
    void assembleResidualNorms(FloatArray &answer, const FloatArray &dofScale, TimeStep *tStep) override;

    // dof layout
    void giveDofManDofIDMask(int inode, IntArray &answer) const override;
    int giveNumberOfDofs() override;
    void getDofManLocalCodeNumbers(IntArray &answer, const FieldType q, int num) const override;
    void getLocalCodeNumbers(IntArray &answer, const FieldType q) const override;
    void getInternalDofManLocalCodeNumbers(IntArray &answer, const FieldType q, int num) const override { answer.clear(); }

    const FEInterpolation *getGeometryInterpolation() const override { return this->giveFieldSet().geometry; }
    bool hasHigherOrderGeometry() const override { return this->giveFieldSet().geometry->giveInterpolationOrder() > 1; }

    // boundaries; loads on the boundary of 1d elements are nodal loads
    int getNumberOfSurfaceDOFs() const override { return 0; }
    int getNumberOfEdgeDOFs() const override { return 0; }
    void getSurfaceLocalCodeNumbers(IntArray &answer, const FieldType q) const override { answer.clear(); }
    void getEdgeLocalCodeNumbers(IntArray &answer, const FieldType q) const override { answer.clear(); }

protected:
    /// Returns the field set position of the active field of the given physical quantity, or -1.
    int giveFieldIndex(FieldType q) const;
    /**
     * Integrates the residual of a term and assembles it into the element vector.
     * @param squares If given, the squared contributions are added to it, by dof id.
     */
    void assembleTermResidual(FloatArray &answer, const Term &t, TimeStep *tStep, FloatArray *squares = nullptr);
};

} // end namespace oofem
#endif // thm_h
