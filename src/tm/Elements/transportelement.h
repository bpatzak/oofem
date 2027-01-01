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

#ifndef transportelement_h
#define transportelement_h

#include "element.h"
#include "floatmatrix.h"
#include "primaryfield.h"
#include "matresponsemode.h"

#define _IFT_TransportElement_vof_function "voffunction"

namespace oofem {
class TransportScalarLoop;
class TransportCrossSection;
class ParamKey;

/**
 * This abstract class represent a general base element class for transport problems.
 * In actual implementation, the same approximation order of all unknowns is assumed,
 * but this can be easily implemented.
 */
class TransportElement : public Element, public EIPrimaryFieldInterface
{
public:
    enum ElementMode { HeatTransferEM, HeatMass1TransferEM, Mass1TransferEM };

protected:
    ElementMode emode;
    /// Stefan–Boltzmann constant W/m2/K4
    static const double stefanBoltzmann;
    /// Fuction determining the relative volume of reference material in element
    int vofFunction = 0;
    /**
     * Rule integrating the shape function products of the capacity exactly, for an element whose default rule has
     * one point (see giveNumberOfCapacityPoints, setUpCapacityRule); null otherwise. Its points carry no material
     * status: the capacity coefficient is that of the one material point.
     */
    std :: unique_ptr< IntegrationRule > capacityRule;

    static ParamKey IPK_TransportElement_vof_function;

public:
    TransportElement(int n, Domain * d, ElementMode em = HeatTransferEM);

    void giveCharacteristicMatrix(FloatMatrix &answer, CharType type, TimeStep *tStep) override;
    void giveCharacteristicVector(FloatArray &answer, CharType type, ValueModeType mode, TimeStep *tStep) override;

    void giveDofManDofIDMask(int inode, IntArray &answer) const override;

    /**
     * The fixed size loops of the element (see TransportScalarLoop, src/tm/Elements/transportloop.h), used for one
     * unknown per node (HeatTransferEM, Mass1TransferEM) instead of the general loops for the internal forces, the
     * capacity terms and the conductivity and capacity matrices; nullptr (the default) if the element has none. A
     * derived element with another volume or other N, B or material matrices must override it too.
     */
    virtual const TransportScalarLoop *giveScalarLoop() const { return nullptr; }

    virtual void computeInternalForcesVector(FloatArray &answer, TimeStep *tStep);
    virtual void computeExternalForcesVector(FloatArray &answer, TimeStep *tStep, ValueModeType mode);
    virtual void computeInertiaForcesVector(FloatArray &answer, TimeStep *tStep);
    /**
     * The volume of an integration point given the determinant of the Jacobian of the interpolation there (as
     * FEInterpolation::evaldNdx returns it), so that it is not evaluated again: the same value as
     * computeVolumeAround(gp) (Debug builds check the internal forces computed with it). The default calls
     * computeVolumeAround.
     * @param gp Integration point.
     * @param detJ Determinant of the Jacobian at gp.
     */
    virtual double computeVolumeAroundFromJacobian(GaussPoint *gp, double detJ) { return this->computeVolumeAround(gp); }
    virtual void computeLumpedCapacityVector(FloatArray &answer, TimeStep *tStep);

    //Compute volumetric load from element
    void computeLoadVector(FloatArray &answer, BodyLoad *load, CharType type, ValueModeType mode, TimeStep *tStep) override;
    //Boundary load by prescribed flux, convection, or radiation over surface
    void computeBoundarySurfaceLoadVector(FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global=true) override;
    //Contribution to conductivity matrix from convection
    void computeTangentFromSurfaceLoad(FloatMatrix &answer, BoundaryLoad *load, int boundary, MatResponseMode rmode, TimeStep *tStep) override;
    void computeTangentFromEdgeLoad(FloatMatrix &answer, BoundaryLoad *load, int boundary, MatResponseMode rmode, TimeStep *tStep) override;
    //Boundary load by prescribed flux, convection, or radiation over length
    void computeBoundaryEdgeLoadVector(FloatArray &answer, BoundaryLoad *load, int edge, CharType type, ValueModeType mode, TimeStep *tStep, bool global=true) override;

    void computeField(ValueModeType mode, TimeStep *tStep, const FloatArray &lcoords, FloatArray &answer) override;

    TransportCrossSection * giveTransportCrossSection();
    Material * giveMaterial() override;
    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;
    void postInitialize() override;
    const char *giveClassName() const override { return "TransportElement"; }
    
    /**
     * Gives the thickness at some global coordinate.
     * For solid elements, the value returned is 1.0 (which is the default implementation).
     * @param gcoords Global coordinates.
     * @return Thickness of element at given coordinate.
     * @todo Move this into the base element?
     */
    virtual double giveThicknessAt(const FloatArray &gcoords) { return 1.0; }

    /**
     * Whether the conductivity, capacity and internal source matrices of the receiver are the same in every state
     * and at every time: true when its material says so (TransportMaterial::isTangentIndependentOfState). The
     * matrices of the boundary loads are checked separately, see transportTangentIsIndependentOfState. Elements
     * computing these matrices in their own way answer false.
     */
    virtual bool isTangentIndependentOfState();

    /**
     * Rule for the capacity terms (computeCapacitySubMatrix, computeScalarInertiaForcesVector), or null for the
     * default rule. The linear simplex and line elements integrate their material, conductivity and internal source
     * with one point at the centroid, which is exact for them, but it gives a rank-one capacity matrix N^T N; with
     * this rule the shape functions of the capacity are integrated exactly, with the capacity coefficient of the
     * material point (constant over the element).
     */
    IntegrationRule *giveCapacityIntegrationRule() const { return this->capacityRule.get(); }
    /**
     * Number of points of the rule that integrates the capacity of the element exactly (N^T N, times the radius in
     * axisymmetry) when its default rule has one point; 0 (the default): the default rule.
     */
    virtual int giveNumberOfCapacityPoints() const { return 0; }
    /// Also sets up the capacity rule of an element rebuilt from the context (CM_Definition, e.g. a migrated element),
    /// whose default rule Element::restoreContext recreates without computeGaussPoints.
    void restoreContext(DataStream &stream, ContextMode mode) override;

    /**
     * Computes the capacity matrix of the receiver. The capacity terms of an element with an interpolation and one
     * unknown per node are summed without it (computeScalarInertiaForcesVector): an element with an interpolation that
     * gives its own capacity matrix must override computeInertiaForcesVector too.
     */
    virtual void computeCapacityMatrix(FloatMatrix &answer, TimeStep *tStep);
    /** Computes the conductivity matrix of the receiver */
    virtual void computeConductivityMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep);
    /** Computes the RHS contribution to balance equation(s) due to boundary conditions */
    virtual void computeBCVectorAt(FloatArray &answer, TimeStep *tStep, ValueModeType mode);
    /** Computes the LHS contribution to balance equation(s) due to boundary conditions */
    virtual void computeBCMtrxAt(FloatMatrix &answer, TimeStep *tStep, ValueModeType mode);
    /**
     * Computes the RHS contribution of one load as computeBCVectorAt does for the loads of the element record (the
     * legacy formulation of NonStationaryTransportProblem and NLTransientTransportProblem: a convection load gives
     * a T_inf N): used for the loads given by sets.
     * @param answer The vector on the element dofs; empty if the load is not imposed.
     * @param load Edge, surface or body load.
     * @param boundary Edge or surface number of the element, 0 for a body load.
     * @param tStep Solution step.
     * @param mode Mode of the load values.
     */
    void computeBCVectorOfLoad(FloatArray &answer, Load *load, int boundary, TimeStep *tStep, ValueModeType mode);
    /**
     * Computes the LHS contribution of one load as computeBCMtrxAt does for the loads of the element record (the
     * matrix a N^T N of a convection load): used for the loads given by sets.
     * @param answer The matrix on the element dofs; empty if the load gives none (other than convection, not imposed).
     * @param load Edge or surface load.
     * @param boundary Edge or surface number of the element.
     * @param tStep Solution step.
     */
    void computeBCMtrxOfLoad(FloatMatrix &answer, Load *load, int boundary, TimeStep *tStep);
    /**
     * Whether a load is in the element record (boundaryloads with this boundary, or bodyloads for boundary 0), so
     * that computeBCVectorAt and computeBCMtrxAt include it.
     * @param load The load.
     * @param boundary Edge or surface number of the element, 0 for a body load.
     * @return True if the record lists the load (on this boundary).
     */
    bool hasBCInRecord(const Load *load, int boundary) const;
    /** Computes the contribution to balance equation(s) due to internal sources */
    virtual void computeInternalSourceRhsVectorAt(FloatArray &answer, TimeStep *tStep, ValueModeType mode);
    /** Computes the LHS contribution to balance equation(s) due to material internal source */
    virtual void computeIntSourceLHSMatrix(FloatMatrix &answer, TimeStep *tStep);
    /** Computes the part of internal source LHS contribution corresponding to unknown identified by rmode parameter */
    virtual void computeIntSourceLHSSubMatrix(FloatMatrix &answer, MatResponseMode rmode, int iri, TimeStep *tStep);
    /**
     * Computes a flow vector in an integration point.
     * @param answer Flow vector.
     * @param gp Integration point.
     * @param tStep Time step.
     */
    virtual void computeFlow(FloatArray &answer, GaussPoint *gp, TimeStep *tStep);
    /**
     * Computes the relative volume of reference material in element.
     * Default implementation uses user provided function.
     * @param tStep Time step
     */
    virtual double computeVof(TimeStep *tStep);

    // time step termination
    void updateInternalState(TimeStep *tStep) override;
    int checkConsistency() override;

    virtual int EIPrimaryFieldI_evaluateFieldVectorAt(FloatArray &answer, PrimaryField &pf,
                                                      const FloatArray &coords, IntArray &dofId, ValueModeType mode,
                                                      TimeStep *tStep) override;

#ifdef __OOFEG
    int giveInternalStateAtNode(FloatArray &answer, InternalStateType type, InternalStateMode mode,
                                int node, TimeStep *tStep) override;
    // Graphics output
    //void drawRawGeometry(oofegGraphicContext &gc, TimeStep *tStep) override {}
    //void drawDeformedGeometry(oofegGraphicContext &gc, TimeStep *tStep, UnknownType) override {}
#endif

    /**
     * Computes constitutive matrix of receiver.
     * @param answer Computed answer.
     * @param rMode Material response mode of answer.
     * @param gp Integration point for which constitutive matrix is computed.
     * @param tStep Time step.
     */
    virtual void computeConstitutiveMatrixAt(FloatMatrix &answer,
                                             MatResponseMode rMode, GaussPoint *gp,
                                             TimeStep *tStep);

protected:
    /**
     * The convection coefficient a of a convection load at the value u of the unknown: its property 'a', times its
     * propertymultexpr of the variables u and t (the intrinsic time of tStep) if it has one.
     * @param dadu If given, receives da/du (a central difference of the expression; 0 without one).
     */
    double giveConvectionCoefficient(BoundaryLoad *load, double u, TimeStep *tStep, double *dadu = nullptr);
    /**
     * The ambient value of a convection load at a point of a boundary, as the residual takes it (an ambient temperature
     * field if there is one, else the load at the point; VM_TotalIntrinsic).
     * @param lcoords Natural coordinates of the point on the boundary.
     * @param gcoords Global coordinates of the point.
     */
    double giveConvectionAmbient(BoundaryLoad *load, const FloatArray &lcoords, const FloatArray &gcoords, TimeStep *tStep);
    /**
     * Capacity terms C v of an element with one unknown per node (HeatTransferEM, Mass1TransferEM), summed over the
     * integration points as N^T (c N.v) dV without the capacity matrix (equal to the product with the matrix up to
     * rounding; Debug builds check it).
     * @param answer Capacity terms.
     * @param vel Element velocities (time derivatives of the unknowns).
     * @param tStep Time step.
     * @return False if the element has no interpolation or not one unknown per shape function (the matrix is used
     * then).
     */
    bool computeScalarInertiaForcesVector(FloatArray &answer, const FloatArray &vel, TimeStep *tStep);
    /// Internal forces by the general loop (N and B matrices, any element mode).
    void computeGeneralInternalForcesVector(FloatArray &answer, TimeStep *tStep);
    /**
     * Internal forces of an element with one unknown per node (HeatTransferEM, Mass1TransferEM), the same as the
     * general loop (computeGeneralInternalForcesVector; Debug builds check it) but without the N and B matrices
     * and heap temporaries.
     * @param answer Internal forces.
     * @param tStep Time step.
     * @return False if the element has no interpolation or not one unknown per shape function (the general loop is
     * used then).
     */
    bool computeScalarInternalForcesVector(FloatArray &answer, TimeStep *tStep);

    /**
     * Computes the matrix @f$ P=\int_\Omega N^{\mathrm{T}} N\;\mathrm{d}\Omega @f$.
     * The result should be multiplied by corresponding coefficient and localized.
     * @param answer Contains the result.
     * @param rmode Determines the capacity coefficient to be used.
     * @param iri Index of integration rule to use.
     * @param tStep Time step.
     */
    virtual void computeCapacitySubMatrix(FloatMatrix &answer, MatResponseMode rmode, int iri, TimeStep *tStep);
    /**
     * Computes the matrix @f$ C=\int_\Omega \sum_i \left( \frac{\partial N}{\partial x_i}\right)^{\mathrm{T}} \frac{\partial N}{\partial x_i} \;\mathrm{d}\Omega @f$.
     * The result should be multiplied by corresponding coefficient and localized.
     * @todo Is this expression really correct?
     * @param answer Contains the result.
     * @param iri Index of integration rule to use.
     * @param rmode Determines the constitutive sub matrix to be used.
     * @param tStep Solution step.
     */
    virtual void computeConductivitySubMatrix(FloatMatrix &answer, int iri, MatResponseMode rmode, TimeStep *tStep);
    /**
     * Computes the part of RHS due to applied BCs. The part corresponds to unknown identified by indx param.
     * The result should be localized. The part corresponding to Dirichlet BC is not taken into account.
     * @param answer Contains the result.
     * @param tStep Solution step.
     * @param mode Mode of value (incremental, total, ...).
     * @param indx Unknown index.
     */
    virtual void computeBCSubVectorAt(FloatArray &answer, TimeStep *tStep, ValueModeType mode, int indx);
    /**
     * Computes the part of LHS due to applied BCs.
     * the result should be localized.
     * @param answer Contains the result.
     * @param tStep Solution step.
     * @param mode Mode of value (incremental, total, ...).
     * @param indx Unknown index.
     */
    void computeBCSubMtrxAt(FloatMatrix &answer, TimeStep *tStep, ValueModeType mode, int indx);
    /**
     * Adds the tangent of the radiation loads of the element record (computeTangentFromEdgeLoad,
     * computeTangentFromSurfaceLoad) to answer, a matrix on the element dofs: the part of the tangent
     * (giveCharacteristicMatrix, TangentStiffnessMatrix) that computeBCMtrxAt, with the convection only, leaves out.
     * @param answer Matrix on the element dofs, to which the tangent is added.
     * @param tStep Solution step.
     */
    void computeRadiationMtrxOfRecord(FloatMatrix &answer, TimeStep *tStep);
    /**
     * Sets up capacityRule (giveNumberOfCapacityPoints points on the integration domain of the element) when the
     * default rule has one point and the element asks for one; called by computeGaussPoints after the default rule.
     */
    void setUpCapacityRule();
    /**
     * Adds the part of LHS of one load (the convection matrix a N^T N on the boundary) for the unknown indx.
     * @param answer Matrix of the size of the number of nodes, to which the part is added.
     * @param load The load (convection; other loads give nothing).
     * @param id Edge or surface number of the element.
     * @param tStep Solution step.
     * @param indx Unknown index.
     * @return Whether the load gives a part.
     */
    bool computeBCSubMtrxOfLoad(FloatMatrix &answer, GeneralBoundaryCondition *load, int id, TimeStep *tStep, int indx);
    void computeBodyBCSubVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode, int indx);
    /**
     * Computes the part of RHS due to applied BCs on particular edge.
     * The part corresponds to unknown identified by indx param.
     * The result should be localized. The part corresponding to Dirichlet BC is not taken into account.
     * @param answer Contains the result.
     * @param load Edge load object.
     * @param iEdge Element edge number subjected to bc.
     * @param tStep Solution step.
     * @param mode Mode of value (incremental, total, ...).
     * @param indx Unknown index.
     */
    void computeEdgeBCSubVectorAt(FloatArray &answer, Load *load, int iEdge,
                                  TimeStep *tStep, ValueModeType mode, int indx);

    /**
     * Computes the part of RHS due to applied BCs on particular surface.
     * The part corresponds to unknown identified by indx param.
     * The result should be localized. The part corresponding to Dirichlet BC is not taken into account.
     * @param answer Contains the result.
     * @param load Surface load object.
     * @param iSurf Element surface number subjected to bc.
     * @param tStep Solution step.
     * @param mode Mode of value (incremental, total, ...).
     * @param indx Unknown index.
     */
    void computeSurfaceBCSubVectorAt(FloatArray &answer, Load *load, int iSurf,
                                     TimeStep *tStep, ValueModeType mode, int indx);

    /**
     * Computes the basis functions.
     * @param answer The basis functions evaluated at lcoord.
     * @param lcoord The local coordinate.
     */
    virtual void computeNAt(FloatArray &answer, const FloatArray &lcoord);
    /**
     * Computes the interpolation matrix corresponding to all unknowns.
     * In the default implementation the same approximation order is assumed, but it can be extended.
     * The internal forces of an element with an interpolation and one unknown per node are computed without the N and
     * B matrices (computeScalarInternalForcesVector): an element changing them must override
     * computeInternalForcesVector too.
     */
    virtual void computeNmatrixAt(FloatMatrix &answer, const FloatArray &lcoords);
    virtual void computeBmatrixAt(FloatMatrix &answer, const FloatArray &lcoords);
    /**
     * Computes the gradient matrix corresponding to one unknown.
     */
    virtual void computeGradientMatrixAt(FloatMatrix &answer, const FloatArray &lcoords);
    /**
     * Computes the contribution to balance equation(s) due to internal sources
     */
    virtual void computeInternalSourceRhsSubVectorAt(FloatArray &answer, TimeStep *, ValueModeType mode, int indx);

    /**
     * Computes the basis functions at the edge for one unknown.
     */
    virtual void computeEgdeNAt(FloatArray &answer, int iEdge, const FloatArray &lcoord);
    /**
     * Gives the node indexes for given edge.
     */
    virtual void giveEdgeDofMapping(IntArray &mask, int iEdge);
    /**
     * Computes the length around a integration point on a edge.
     */
    virtual double computeEdgeVolumeAround(GaussPoint *gp, int iEdge) { return 0.; }

    virtual void computeSurfaceNAt(FloatArray &answer, int iSurf, const FloatArray &lcoord);
    virtual double computeSurfaceVolumeAround(GaussPoint *gp, int iSurf) { return 0.; }
    virtual void giveSurfaceDofMapping(IntArray &mask, int iSurf);

    virtual int giveApproxOrder(int unknownIndx);

    /**
     * Assembles the given source matrix of size (ndofs, ndofs) into target matrix answer.
     * The coefficients in src matrix are assumed to represent local sub-matrix for specific DOF.
     * The answer matrix is element global one, and it typically contains the values for different DOFs.
     * In this routine is assumed, that the number of dofs per node is the same.
     * The DOFs in answer are ordered in a same way as the DOFS at the element level are
     * (all Dofs corresponding to given node subsequently, followed by next node DOFS).
     * @param answer Receiver matrix.
     * @param src Source matrix containing local sub matrix corresponding to single DOF.
     * @param ndofs Number of DOFs per node (assumed same for all nodes).
     * @param rdof Rows of src are localized into rows of answer corresponding to rdof-th dof.
     * @param cdof Columns of src are localized into columns of answer corresponding to cdof-th dof.
     */
    void assembleLocalContribution(FloatMatrix &answer, FloatMatrix &src, int ndofs, int rdof, int cdof);
    /**
     * Assembles the given source vector of size (ndofs) into target answer.
     * The coefficients in src vector are assumed to represent local sub-vector for specific DOF.
     * The answer vector is element global one, and it typically contains the values for different DOFs.
     * In this routine is assumed, that the number of dofs per node is the same.
     * The DOFs in answer are ordered in a same way as the DOFS at the element level are
     * (all Dofs corresponding to given node subsequently, followed by next node DOFS).
     * @param answer Receiver vector.
     * @param src Source vector containing local subvector corresponding to single DOF.
     * @param ndofs Number of DOFs per node (assumed same for all nodes).
     * @param rdof Rows of src are localized into rows of answer corresponding to rdof-th dof.
     */
    void assembleLocalContribution(FloatArray &answer, FloatArray &src, int ndofs, int rdof);
};

/**
 * Whether the matrices that the transport models assemble on domain d (conductivity, capacity, internal source and
 * convection matrices) are the same in every step with the same time increment, so that a model can keep the
 * assembled and factorized matrix: every element is a TransportElement without an activity time function answering
 * isTangentIndependentOfState, no active boundary condition is present, no radiation boundary load, and every
 * convection load has a constant coefficient (BoundaryLoad::isPropertyConstant) and is always imposed
 * (GeneralBoundaryCondition::isImposedConstant). Collective in parallel runs: all partitions
 * get the same answer.
 */
bool transportTangentIsIndependentOfState(Domain *d);

} // end namespace oofem
#endif // transportelement_h
