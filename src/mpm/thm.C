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

#include "thm.h"
#include "termlibrary5.h"
#include "termlibrarythm.h"
#include "classfactory.h"
#include "gaussintegrationrule.h"
#include "fei2dlinelin.h"
#include "fei2dlinequad.h"
#include "material.h"
#include "engngm.h"
#include "domain.h"

#include <algorithm>

namespace oofem {

REGISTER_CrossSection(THMCrossSection)

namespace {

/// Names of the unknown fields; the names of the test fields are prefixed by 'd'.
const char *thmFieldNames [ THM_NFields ] = { "u", "p1", "p2", "T", "c1", "c2" };
const FieldType thmFieldTypes [ THM_NFields ] = { FT_Displacements, FT_Pressure, FT_Pressure2, FT_Temperature, FT_Concentration1, FT_Concentration2 };
const int thmFieldDofIDs [ THM_NFields ] = { D_u, P_f, P_f2, T_f, C_1, C_2 };

} // end anonymous namespace


void
THMCrossSection::initializeFrom(const std::shared_ptr< InputRecord > &ir)
{
    SimpleCrossSection::initializeFrom(ir);

    this->gravity.clear();
    IR_GIVE_OPTIONAL_FIELD(ir, this->gravity, _IFT_THMCrossSection_gravity);
    this->bodyWeight = !ir->hasField(_IFT_THMCrossSection_nobodyweight);
    this->gravityFlux = !ir->hasField(_IFT_THMCrossSection_nogravityflux);
    this->heatAdvection = !ir->hasField(_IFT_THMCrossSection_noheatadvection);
    this->solventAdvection = !ir->hasField(_IFT_THMCrossSection_nosolventadvection);
    this->solventSources = !ir->hasField(_IFT_THMCrossSection_nosolventsources);
    this->heatSource = ir->hasField(_IFT_THMCrossSection_heatsource);
    this->resinSink = ir->hasField(_IFT_THMCrossSection_resinsink);
    this->vaporization = ir->hasField(_IFT_THMCrossSection_vaporization);
    this->gasRegularization = 0.0;
    IR_GIVE_OPTIONAL_FIELD(ir, this->gasRegularization, _IFT_THMCrossSection_gasregularization);
    this->stabCapacity = ir->hasField(_IFT_THMCrossSection_stabcapacity);
}


const THMFormulation &
THMCrossSection::giveFormulation(const THMFieldSet &fields)
{
    auto &f = this->formulations [ &fields ];
    if ( !f ) {
        f = std::make_unique< THMFormulation >();
        this->buildFormulation(*f, fields);
    }
    return *f;
}


void
THMCrossSection::buildFormulation(THMFormulation &answer, const THMFieldSet &fields)
{
    auto U = [ & ](int f) { return &fields.unknown [ f ]; };
    auto W = [ & ](int f) { return &fields.test [ f ]; };

    bool hasGravity = this->gravity.giveSize() > 0;
    if ( hasGravity && fields.isActive(THM_u) && this->gravity.giveSize() != fields.unknown [ THM_u ].size ) {
        OOFEM_ERROR("cross section %d: gravity has %d components, element %s expects %d",
                    this->giveNumber(), this->gravity.giveSize(), fields.name.c_str(), fields.unknown [ THM_u ].size);
    }

    auto active = [ & ](std::initializer_list< int > l) {
        for ( int f : l ) {
            if ( !fields.isActive(f) ) {
                return false;
            }
        }
        return true;
    };

    // Adds a term of the weak form.
    auto add = [ & ](const char *name, THMTermGroup group, std::unique_ptr< Term > term, bool hasLhs = true, bool hasRhs = true) {
        THMTermEntry e;
        e.term = std::move(term);
        e.group = group;
        e.hasLhs = hasLhs;
        e.hasRhs = hasRhs;
        e.name = name;
        answer.terms.push_back( std::move(e) );
    };
    // A bilinear term sign * A(w)^T D B(u), see OperatorTerm; tangent mode lm, residual mode rm.
    // The residual of a rate term is evaluated with the rates of the unknown.
    auto addOperator = [ & ](const char *name, THMTermGroup group, int test, StateOperator testOp,
                             int unknown, StateOperator op, MatResponseMode lm, MatResponseMode rm, double sign) {
        add(name, group, std::make_unique< OperatorTerm >(W(test), testOp, U(unknown), op, lm, rm, sign,
                                                          group == THM_LhsDot ? VM_Velocity : VM_TotalIntrinsic) );
    };

    // momentum balance: effective stress and coupling to the fluid pressures (Bishop)
    if ( active({ THM_u }) ) {
        add("skeleton stiffness", THM_Lhs, std::make_unique< THMStressTerm >(W(THM_u), U(THM_u) ) );
    }
    if ( active({ THM_u, THM_p1 }) ) {
        addOperator("fluid 1 pressure coupling", THM_Lhs, THM_u, SO_Divergence, THM_p1, SO_Value,
                    EffectiveStressParameter_1, EffectiveStressParameter_1, -1.0);
    }
    if ( active({ THM_u, THM_p2 }) ) {
        addOperator("fluid 2 pressure coupling", THM_Lhs, THM_u, SO_Divergence, THM_p2, SO_Value,
                    EffectiveStressParameter_2, EffectiveStressParameter_2, -1.0);
    }

    // fluid 1 mass balance
    if ( active({ THM_p1, THM_u }) ) {
        addOperator("fluid 1 volumetric strain rate", THM_LhsDot, THM_p1, SO_Value, THM_u, SO_Divergence,
                    EffectiveStressParameter_1, EffectiveStressParameter_1, 1.0);
    }
    if ( active({ THM_p1 }) ) {
        addOperator("fluid 1 Darcy flow", THM_Lhs, THM_p1, SO_Gradient, THM_p1, SO_Gradient, Permeability, Permeability, 1.0);
        addOperator("fluid 1 storage", THM_LhsDot, THM_p1, SO_Value, THM_p1, SO_Value,
                    this->stabCapacity ? CompressibilityCoefficient_11_Stab : CompressibilityCoefficient_11, CompressibilityCoefficient_11, 1.0);
    }
    if ( active({ THM_p1, THM_p2 }) ) {
        addOperator("fluid 1 storage due to fluid 2", THM_LhsDot, THM_p1, SO_Value, THM_p2, SO_Value,
                    CompressibilityCoefficient_12, CompressibilityCoefficient_12, 1.0);
    }

    // fluid 2 mass balance
    if ( active({ THM_p2, THM_u }) ) {
        addOperator("fluid 2 volumetric strain rate", THM_LhsDot, THM_p2, SO_Value, THM_u, SO_Divergence,
                    EffectiveStressParameter_2, EffectiveStressParameter_2, 1.0);
    }
    if ( active({ THM_p2 }) ) {
        addOperator("fluid 2 Darcy flow", THM_Lhs, THM_p2, SO_Gradient, THM_p2, SO_Gradient, Permeability_2, Permeability_2, 1.0);
        addOperator("fluid 2 storage", THM_LhsDot, THM_p2, SO_Value, THM_p2, SO_Value,
                    this->stabCapacity ? CompressibilityCoefficient_22_Stab : CompressibilityCoefficient_22, CompressibilityCoefficient_22, 1.0);
    }
    if ( active({ THM_p2, THM_p1 }) ) {
        addOperator("fluid 2 storage due to fluid 1", THM_LhsDot, THM_p2, SO_Value, THM_p1, SO_Value,
                    CompressibilityCoefficient_21, CompressibilityCoefficient_21, 1.0);
    }

    // gravity
    if ( hasGravity && this->bodyWeight && active({ THM_u }) ) {
        add("body weight", THM_Rhs, std::make_unique< THMBodyWeightTerm >(W(THM_u), this->gravity), false, true);
    }
    if ( hasGravity && this->gravityFlux && active({ THM_p1 }) ) {
        add("fluid 1 gravity flux", THM_Rhs, std::make_unique< THMGravityFluxTerm >(W(THM_p1), Permeability, MassDensity_1, this->gravity), false, true);
    }
    if ( hasGravity && this->gravityFlux && active({ THM_p2 }) ) {
        add("fluid 2 gravity flux", THM_Rhs, std::make_unique< THMGravityFluxTerm >(W(THM_p2), Permeability_2, MassDensity_2, this->gravity), false, true);
    }

    // thermal coupling; the thermal strain is part of the stress the material returns, so the
    // coupling to the momentum balance only has a tangent
    if ( active({ THM_u, THM_T }) ) {
        add("thermal stress coupling", THM_Lhs,
            std::make_unique< OperatorTerm >(W(THM_u), SO_SymmetricGradient, U(THM_T), SO_Value, ThermalStressCoupling, ThermalStressCoupling,
                                             -1.0, VM_TotalIntrinsic, true, false),
            true, false);
    }
    if ( active({ THM_p1, THM_T }) ) {
        addOperator("fluid 1 thermal expansion", THM_LhsDot, THM_p1, SO_Value, THM_T, SO_Value,
                    CompressibilityCoefficient_1T, CompressibilityCoefficient_1T, 1.0);
    }
    if ( active({ THM_p2, THM_T }) ) {
        addOperator("fluid 2 thermal expansion", THM_LhsDot, THM_p2, SO_Value, THM_T, SO_Value,
                    CompressibilityCoefficient_2T, CompressibilityCoefficient_2T, 1.0);
    }

    // energy balance
    if ( active({ THM_T }) ) {
        addOperator("heat capacity", THM_LhsDot, THM_T, SO_Value, THM_T, SO_Value, VolumetricHeatCapacity, VolumetricHeatCapacity, 1.0);
        addOperator("heat conduction", THM_Lhs, THM_T, SO_Gradient, THM_T, SO_Gradient, EffectiveConductivity, EffectiveConductivity, 1.0);
    }
    if ( this->heatAdvection && active({ THM_T, THM_p1 }) ) {
        add("heat advection by fluid 1", THM_Lhs,
            std::make_unique< THMAdvectionTerm >(W(THM_T), U(THM_T), U(THM_p1), Permeability, MassDensity_1, this->gravity, true, VolumetricHeatCapacity_1) );
    }
    if ( this->heatAdvection && active({ THM_T, THM_p2 }) ) {
        add("heat advection by fluid 2", THM_Lhs,
            std::make_unique< THMAdvectionTerm >(W(THM_T), U(THM_T), U(THM_p2), Permeability_2, MassDensity_2, this->gravity, true, VolumetricHeatCapacity_2) );
    }
    if ( this->heatSource && active({ THM_T }) ) {
        add("heat source", THM_Rhs, std::make_unique< THMSourceTerm >(W(THM_T), W(THM_T), std::vector< MatResponseMode >{ HeatSource }, 1.0), false, true);
    }

    // dissolved constituents
    const int cf [ 2 ] = { THM_c1, THM_c2 };
    const MatResponseMode cdiff [ 2 ] = { SolventDiffusivity_1, SolventDiffusivity_2 };
    const MatResponseMode csource [ 2 ] = { SolventSource_1, SolventSource_2 };
    for ( int i = 0; i < 2; i++ ) {
        if ( !active({ cf [ i ] }) ) {
            continue;
        }
        addOperator("constituent storage", THM_LhsDot, cf [ i ], SO_Value, cf [ i ], SO_Value, SolventStorage, SolventStorage, 1.0);
        addOperator("constituent diffusion", THM_Lhs, cf [ i ], SO_Gradient, cf [ i ], SO_Gradient, cdiff [ i ], cdiff [ i ], 1.0);
        if ( this->solventAdvection && active({ THM_p1 }) ) {
            add("constituent advection", THM_Lhs,
                std::make_unique< THMAdvectionTerm >(W(cf [ i ]), U(cf [ i ]), U(THM_p1), Permeability, MassDensity_1, this->gravity) );
        }
        if ( this->solventSources ) {
            add("constituent source", THM_Rhs,
                std::make_unique< THMSourceTerm >(W(cf [ i ]), W(cf [ i ]), std::vector< MatResponseMode >{ csource [ i ] }, 1.0), false, true);
        }
    }

    // mass exchange between the fluids and the constituents
    if ( this->resinSink && active({ THM_p1 }) ) {
        add("fluid 1 sink", THM_Rhs,
            std::make_unique< THMSourceTerm >(W(THM_p1), W(THM_p1), std::vector< MatResponseMode >{ SolventSource_1, SolventSource_2 }, -1.0), false, true);
    }
    if ( this->vaporization && active({ THM_p1 }) ) {
        add("fluid 1 vaporization", THM_Lhs,
            std::make_unique< THMSourceTerm >(W(THM_p1), U(THM_p1), std::vector< MatResponseMode >{ VaporizationRate }, 1.0), false, true);
    }
    if ( this->vaporization && active({ THM_p2 }) ) {
        add("fluid 2 vaporization", THM_Lhs,
            std::make_unique< THMSourceTerm >(W(THM_p2), U(THM_p2), std::vector< MatResponseMode >{ VaporizationRate }, -1.0, true, VaporizationCoefficient) );
    }
    if ( this->gasRegularization != 0.0 && active({ THM_p2 }) ) {
        add("fluid 2 regularization", THM_Lhs,
            std::make_unique< OperatorTerm >(W(THM_p2), SO_Value, U(THM_p2), SO_Value, this->gasRegularization) );
    }

    OOFEM_LOG_INFO("THM formulation of %s on cross section %d: %d terms\n", fields.name.c_str(), this->giveNumber(), (int)answer.terms.size());
}


void
THMFieldSet::setUpDofLayout(int nnodes)
{
    IntArray nodes, internalNodes;
    this->nodeDofIDs.assign(nnodes, IntArray() );
    for ( int f = 0; f < THM_NFields; f++ ) {
        this->nodeCodeNumbers [ f ].assign(nnodes, IntArray() );
        this->codeNumbers [ f ].clear();
    }
    // dof ids of the nodes
    for ( int f = 0; f < THM_NFields; f++ ) {
        if ( this->isActive(f) ) {
            this->unknown [ f ].interpolation->giveCellDofMans(nodes, internalNodes, nullptr);
            for ( int n : nodes ) {
                this->nodeDofIDs [ n - 1 ].followedBy(this->unknown [ f ].dofIDs);
            }
        }
    }
    // positions of the dofs in the element vector
    int offset = 0;
    for ( int n = 1; n <= nnodes; n++ ) {
        const IntArray &mask = this->nodeDofIDs [ n - 1 ];
        for ( int f = 0; f < THM_NFields; f++ ) {
            if ( this->isActive(f) ) {
                for ( int dofid : this->unknown [ f ].dofIDs ) {
                    int pos = mask.findFirstIndexOf(dofid);
                    if ( pos ) {
                        this->nodeCodeNumbers [ f ] [ n - 1 ].followedBy(offset + pos);
                    }
                }
            }
        }
        offset += mask.giveSize();
    }
    this->numberOfDofs = offset;
    this->maxDofID = 0;
    for ( auto &mask : this->nodeDofIDs ) {
        this->maxDofID = std::max(this->maxDofID, mask.maximum() );
    }
    for ( int f = 0; f < THM_NFields; f++ ) {
        if ( this->isActive(f) ) {
            this->unknown [ f ].interpolation->giveCellDofMans(nodes, internalNodes, nullptr);
            for ( int n : nodes ) {
                this->codeNumbers [ f ].followedBy(this->nodeCodeNumbers [ f ] [ n - 1 ]);
            }
        }
    }
}


void
THMElement::postInitialize()
{
    MPElement::postInitialize();

    auto cs = dynamic_cast< THMCrossSection * >( this->giveCrossSection() );
    if ( !cs ) {
        OOFEM_ERROR("element %d (%s) requires a THM cross section (%s)", this->giveNumber(), this->giveInputRecordName(), _IFT_THMCrossSection_Name);
    }
    this->formulation = & cs->giveFormulation( this->giveFieldSet() );

    const THMFieldSet &fs = this->giveFieldSet();
    for ( int f = 0; f < THM_NFields; f++ ) {
        if ( fs.isActive(f) ) {
            this->registerStateVariable(& fs.unknown [ f ]);
        }
    }
}


void
THMElement::giveCharacteristicMatrix(FloatMatrix &answer, CharType type, TimeStep *tStep)
{
    THMTermGroup group;
    if ( type == MPM_LhsMatrix ) {
        group = THM_Lhs;
    } else if ( type == MPM_LhsDotMatrix ) {
        group = THM_LhsDot;
    } else {
        OOFEM_ERROR("Unknown characteristic matrix type %s", __CharTypeToString(type) );
    }

    int ndofs = this->giveNumberOfDofs();
    answer.resize(ndofs, ndofs);
    answer.zero();
    IntegrationRule *ir = this->giveDefaultIntegrationRulePtr();
    for ( auto &e : this->formulation->terms ) {
        if ( e.group == group && e.hasLhs ) {
            FloatMatrix contrib;
            this->integrateTerm_dw(contrib, *e.term, ir, tStep);
            if ( contrib.isNotEmpty() ) {
                this->assembleTermContribution(answer, contrib, *e.term);
            }
        }
    }
}


void
THMElement::assembleTermResidual(FloatArray &answer, const Term &t, TimeStep *tStep, FloatArray *squares)
{
    FloatArray contrib;
    this->integrateTerm_c(contrib, t, this->giveDefaultIntegrationRulePtr(), tStep);
    if ( contrib.isEmpty() ) {
        return;
    }
    this->assembleTermContribution(answer, contrib, t);
    if ( squares ) {
        // dof ids of the rows, in the order of the term contribution
        IntArray nodes, internalNodes;
        t.testField->interpolation->giveCellDofMans(nodes, internalNodes, this);
        int pos = 1;
        for ( int i = 1; i <= nodes.giveSize(); i++ ) {
            for ( int dofid : t.testField->dofIDs ) {
                double v = contrib.at(pos++);
                squares->at(dofid) += v * v;
            }
        }
    }
}


void
THMElement::giveCharacteristicVector(FloatArray &answer, CharType type, ValueModeType mode, TimeStep *tStep)
{
    answer.resize( this->giveNumberOfDofs() );
    answer.zero();
    if ( type == MPM_InternalResidual ) {
        this->rateResidualSquares.resize( this->giveFieldSet().maxDofID );
        this->rateResidualSquares.zero();
        for ( auto &e : this->formulation->terms ) {
            if ( ( e.group == THM_Lhs || e.group == THM_LhsDot ) && e.hasRhs ) {
                this->assembleTermResidual(answer, *e.term, tStep, e.group == THM_LhsDot ? & this->rateResidualSquares : nullptr);
            }
        }
    } else if ( type == ExternalForcesVector ) {
        for ( auto &e : this->formulation->terms ) {
            if ( e.group == THM_Rhs && e.hasRhs ) {
                this->assembleTermResidual(answer, *e.term, tStep);
            }
        }
    } else {
        OOFEM_ERROR("Unknown characteristic vector type %s", __CharTypeToString(type) );
    }
}


void
THMElement::assembleResidualNorms(FloatArray &answer, const FloatArray &dofScale, TimeStep *tStep)
{
    for ( int dofid = 1; dofid <= this->rateResidualSquares.giveSize(); dofid++ ) {
        double v = this->rateResidualSquares.at(dofid);
        if ( v != 0.0 ) {
            if ( dofScale.giveSize() >= dofid ) {
                v *= dofScale.at(dofid) * dofScale.at(dofid);
            }
            answer.at(dofid) += v;
        }
    }
}


int
THMElement::giveFieldIndex(FieldType q) const
{
    const THMFieldSet &fs = this->giveFieldSet();
    for ( int f = 0; f < THM_NFields; f++ ) {
        if ( fs.isActive(f) && fs.unknown [ f ].q == q ) {
            return f;
        }
    }
    return -1;
}


void
THMElement::giveDofManDofIDMask(int inode, IntArray &answer) const
{
    answer = this->giveFieldSet().nodeDofIDs [ inode - 1 ];
}


int
THMElement::giveNumberOfDofs()
{
    return this->giveFieldSet().numberOfDofs;
}


void
THMElement::getDofManLocalCodeNumbers(IntArray &answer, const FieldType q, int num) const
{
    int f = this->giveFieldIndex(q);
    if ( f < 0 ) {
        answer.clear();
    } else {
        answer = this->giveFieldSet().nodeCodeNumbers [ f ] [ num - 1 ];
    }
}


void
THMElement::getLocalCodeNumbers(IntArray &answer, const FieldType q) const
{
    int f = this->giveFieldIndex(q);
    if ( f < 0 ) {
        answer.clear();
    } else {
        answer = this->giveFieldSet().codeNumbers [ f ];
    }
}


/**
 * Base class of the 1d (line) THM elements: two end nodes, plus an inner node when the
 * displacement interpolation is quadratic. Fluid pressures, temperature and concentrations are
 * always interpolated linearly, so the inner node only carries displacements. The geometry
 * follows the displacement interpolation: with an inner node it is quadratic (the inner node may
 * be anywhere between the end nodes), and the gradients of all fields follow it.
 */
class THMLineElement : public THMElement
{
public:
    THMLineElement(int n, Domain *d, int nnodes) : THMElement(n, d)
    {
        this->numberOfDofMans = nnodes;
        this->numberOfGaussPoints = 2;
    }

    Element_Geometry_Type giveGeometryType() const override { return this->numberOfDofMans == 3 ? EGT_line_2 : EGT_line_1; }

    /// Checks the number of nodes: the end nodes, followed by the inner node of the quadratic displacements.
    void initializeFinish() override
    {
        THMElement::initializeFinish();
        if ( this->dofManArray.giveSize() != this->numberOfDofMans ) {
            OOFEM_ERROR("element %d (%s): %d nodes expected (%s), %d given", this->giveNumber(), this->giveInputRecordName(),
                        this->numberOfDofMans, this->numberOfDofMans == 3 ? "end nodes, then the inner node" : "end nodes",
                        this->dofManArray.giveSize() );
        }
    }

    void computeGaussPoints() override
    {
        if ( integrationRulesArray.size() == 0 ) {
            integrationRulesArray.resize(1);
            integrationRulesArray [ 0 ] = std::make_unique< GaussIntegrationRule >(1, this);
            integrationRulesArray [ 0 ]->SetUpPointsOnLine(this->numberOfGaussPoints, _1dMat);
        }
    }

protected:
    /**
     * Builds the field set of a line element class.
     * @param name Name of the class.
     * @param fields Fields the class carries.
     * @param quadraticU Whether the displacements are interpolated quadratically.
     */
    static std::unique_ptr< THMFieldSet > makeFieldSet(const char *name, std::initializer_list< int > fields, bool quadraticU)
    {
        static const FEI2dLineLin lin(1, 2);
        static const FEI2dLineQuad quad(1, 2);

        auto fs = std::make_unique< THMFieldSet >();
        fs->name = name;
        // the inner node of the quadratic displacements makes the geometry quadratic
        fs->geometry = quadraticU ? static_cast< const FEInterpolation * >( & quad ) : & lin;
        for ( int f : fields ) {
            Variable &u = fs->unknown [ f ];
            u.name = thmFieldNames [ f ];
            u.interpolation = ( f == THM_u && quadraticU ) ? static_cast< const FEInterpolation * >( & quad ) : & lin;
            u.type = ( f == THM_u ) ? Variable::VariableType::vector : Variable::VariableType::scalar;
            u.q = thmFieldTypes [ f ];
            u.size = 1;
            u.dofIDs = { thmFieldDofIDs [ f ] };
            u.dualVar = nullptr;

            Variable &t = fs->test [ f ];
            t = u;
            t.name = std::string("d") + thmFieldNames [ f ];
            t.dualVar = & u;
        }
        fs->setUpDofLayout(quadraticU ? 3 : 2);
        return fs;
    }
};


#define THM_LINE_ELEMENT(cls, iname, quadraticU, ...) \
    class cls : public THMLineElement \
    { \
    public: \
        cls(int n, Domain * d) : THMLineElement(n, d, quadraticU ? 3 : 2) { this->computeGaussPoints(); } \
        const THMFieldSet &giveFieldSet() const override { \
            static const std::unique_ptr< THMFieldSet > fs = makeFieldSet(iname, { __VA_ARGS__ }, quadraticU); \
            return * fs; \
        } \
        const char *giveInputRecordName() const override { return iname; } \
        const char *giveClassName() const override { return #cls; } \
    }; \
    REGISTER_Element(cls)

// single fluid hydro-mechanics
#define _IFT_HMLine2_Name "hmline2"
#define _IFT_HMLine3_Name "hmline3"
THM_LINE_ELEMENT(HMLine2, _IFT_HMLine2_Name, false, THM_u, THM_p1)
THM_LINE_ELEMENT(HMLine3, _IFT_HMLine3_Name, true, THM_u, THM_p1)
// two fluid hydro-mechanics
#define _IFT_HM2Line2_Name "hm2line2"
#define _IFT_HM2Line3_Name "hm2line3"
THM_LINE_ELEMENT(HM2Line2, _IFT_HM2Line2_Name, false, THM_u, THM_p1, THM_p2)
THM_LINE_ELEMENT(HM2Line3, _IFT_HM2Line3_Name, true, THM_u, THM_p1, THM_p2)
// thermo-hydro-mechanics
#define _IFT_THMLine2_Name "thmline2"
#define _IFT_THMLine3_Name "thmline3"
THM_LINE_ELEMENT(THMLine2, _IFT_THMLine2_Name, false, THM_u, THM_p1, THM_p2, THM_T)
THM_LINE_ELEMENT(THMLine3, _IFT_THMLine3_Name, true, THM_u, THM_p1, THM_p2, THM_T)
// thermo-hydro-mechanics with two dissolved constituents
#define _IFT_THMCLine2_Name "thmcline2"
#define _IFT_THMCLine3_Name "thmcline3"
THM_LINE_ELEMENT(THMCLine2, _IFT_THMCLine2_Name, false, THM_u, THM_p1, THM_p2, THM_T, THM_c1, THM_c2)
THM_LINE_ELEMENT(THMCLine3, _IFT_THMCLine3_Name, true, THM_u, THM_p1, THM_p2, THM_T, THM_c1, THM_c2)

} // end namespace oofem
