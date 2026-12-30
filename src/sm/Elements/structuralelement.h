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

#ifndef structuralelement_h
#define structuralelement_h

#include "element.h"
#include "matresponsemode.h"
#include "valuemodetype.h"
#include "integrationdomain.h"
#include "dofmantransftype.h"
#include "floatarray.h"
#include "floatmatrixf.h"
#include "materialmode.h"
#include "paramkey.h"

#include <memory>

///@name Input fields for StructuralElement
//@{
#define _IFT_StructuralElement_materialCoordinateSystem "matcs" ///< [optional] Material orientation (flag)
//@}

namespace oofem {
#define ALL_STRAINS -1

class TimeStep;
class Node;
class Material;
class GaussPoint;
class FloatArray;
class IntArray;
class FloatMatrix;
class SparseMtrx; // required by addNonlocalStiffnessContributions declaration
class StructuralCrossSection;
class IDNLMaterial;

/**
 * Abstract base class for all "structural" finite elements. It declares common interface provided
 * by all derived elements. The implementation of these services is partly left on derived classes,
 * some general services are implemented here generally (But they can be overload by more efficient
 * element implementation).
 * The general implementation provided here is intended for both linear and nonlinear computations.
 * At this level, only material model nonlinearities are taken into account. If particular element type
 * will participate in geometrically nonlinear computations, it should be derived from derived
 * NLStructuralElement class, which provide support for this cases.
 *
 * The basic data of an element are the numbers of its 'numberOfNodes' nodes,
 * stored in 'nodeArray', of its 'material', of its body loads (eg, the dead
 * weight) stored in 'loadArray'. These data are obtained from the domain.
 * The element contains logical reference to Volume object (
 * which stores material,geometrical characteristics, integration points, state of
 * material and so on)
 * The calculated data of an element are its 'massMatrix', its 'stiffnessMatrix'
 * its 'locationArray'. Since the load vector is recalculated at every
 * time step, it is not given the status of attribute.
 *
 * Tasks:
 * - Obtaining its basic data, the element reads in the data file the number
 *   of these objects, then obtains the data from the domain (methods
 *   'giveNode', 'giveMaterial',etc).
 * - Calculating its contribution to the problem :
 *   Calculating its mass matrix M, its stiffness matrix K, its load vector
 *   f, its location array.
 *   Calculating its contribution to the LHS and RHS of the linear system,
 *   using Static,Newmark,etc, formula. These contributions are usually
 *   combinations of M,K,f.
 * - Performing end-of-step operations;
 *   Calculating the strains and stresses at its Gauss points.
 * - Printing its output in the data file and updating itself.
 */
class OOFEM_EXPORT StructuralElement : public Element
{
protected:
    /// Initial displacement vector, describes the initial nodal displacements when element has been casted.
    std::unique_ptr< FloatArray >initialDisplacements;
    /// Material orientation (input flag matcs): the material is evaluated in the material axes (giveMaterialAxesAt).
    bool matRotation = false;

    static ParamKey IPK_StructuralElement_materialCoordinateSystem; ///< [optional] Material orientation (matcs).

public:
    /**
     * Constructor. Creates structural element with given number, belonging to given domain.
     * @param n Element number.
     * @param d Domain to which new material will belong.
     */
    StructuralElement(int n, Domain *d);
    /// Destructor.
    virtual ~StructuralElement();

    /// Reads the material orientation (matcs) and refuses it for elements that do not support it.
    void initializeFrom(const std::shared_ptr<InputRecord> &ir, int priority) override;

    void giveCharacteristicMatrix(FloatMatrix &answer, CharType, TimeStep *tStep) override;
    void giveCharacteristicVector(FloatArray &answer, CharType type, ValueModeType mode, TimeStep *tStep) override;

    /**
     * Computes mass matrix of receiver. Default implementation returns consistent mass matrix and uses
     * numerical integration. Returns result of this->computeConsistentMassMatrix service, transformed into
     * nodal coordinate system.
     * Requires the computeNmatrixAt and giveMassMtrxIntegrationgMask services to be implemented.
     * @param answer Mass matrix.
     * @param tStep Time step.
     */
    virtual void computeMassMatrix(FloatMatrix &answer, TimeStep *tStep);
    /**
     * Computes lumped mass matrix of receiver. Default implementation returns lumped consistent mass matrix.
     * Then returns lumped mass transformed into nodal coordinate system.
     * The lumping procedure zeroes all off-diagonal members and zeroes also all diagonal members
     * corresponding to non-displacement DOFs. Such diagonal matrix is then rescaled, to preserve
     * the element mass.
     * Requires the computeNmatrixAt and giveMassMtrxIntegrationgMask services to be implemented.
     * @param answer Lumped mass matrix.
     * @param tStep Time step.
     */
    virtual void computeLumpedMassMatrix(FloatMatrix &answer, TimeStep *tStep);
    /**
     * Computes consistent mass matrix of receiver using numerical integration over element volume.
     * Mass matrix is computed as @f$ M = \int_V N^{\mathrm{T}} \rho N dV @f$, where @f$ N @f$ is displacement approximation matrix.
     * The number of necessary integration points  is determined using this->giveNumberOfIPForMassMtrxIntegration
     * service. Only selected degrees of freedom participate in integration of mass matrix. This is described
     * using dof mass integration mask. This mask is obtained from this->giveMassMtrxIntegrationgMask service.
     * The nonzero mask value at i-th position indicates that i-th element DOF participates in mass matrix
     * computation. The result is in element local coordinate system.
     * @param answer Mass matrix.
     * @param tStep Time step.
     * @param mass Total mass of receiver.
     */
    virtual void computeConsistentMassMatrix(FloatMatrix &answer, TimeStep *tStep, double &mass, const double *ipDensity = NULL);
    /**
     * Returns mask indicating, which unknowns (their type and ordering is the same as
     * element unknown vector) participate in mass matrix integration.
     * Nonzero value at i-th position
     * indicates that corresponding row in interpolation matrix N will participate in
     * mass matrix integration (typically only displacements are taken into account).
     * @param answer Integration mask, if zero sized, all unknowns participate. This is default.
     */
    virtual void giveMassMtrxIntegrationgMask(IntArray &answer) { answer.clear(); }
    /**
     * Computes numerically stiffness matrix of receiver. Default implementation computes element stiffness using
     * @f$ K=\int_v B^{\mathrm{T}} D B \mathrm{d}V @f$ formulae, where @f$ B @f$ is element geometric matrix and @f$ D @f$ is material stiffness matrix.
     * No geometrical nonlinearity is taken into account. NUmerical integration procedure uses integrationRulesArray
     * for numerical integration. Support for reduced or selected integration is implemented. The individual integration
     * rules are assumed to correspond to different terms from which the overall matrix is assembled.
     *
     * If there is one integration rule, the full integration of all coefficients is performed. Otherwise, integration is performed using following rules.
     * Each integration rule can specify start and end strain index of strain vector components for which is valid.
     * It is necessary to ensure that these start and end indexes, dividing geometrical matrix into blocks,
     * are not overlapping and that each strain component is included.
     *
     * Then stiffness matrix is obtained as summation of integrals @f$ I_{ij}=\int_v B^{\mathrm{T}}_i D_{ij} B_j \mathrm{d}V @f$
     * where @f$ B_i @f$ is i-th block of geometrical matrix and @f$ D_{ij} @f$ is corresponding constitutive sub-matrix.
     * The geometrical matrix is obtained using computeBmatrixAt service and the constitutive matrix is obtained using
     * computeConstitutiveMatrixAt service.
     * The @f$ I_{ij} @f$ integral is evaluated using such integration rule, which is valid for i-th or j-th block
     * and has smaller number of integration points.
     *
     * For higher numerical performance, only one half of stiffness matrix is computed and answer is then symmetrized.
     * Therefore, if element matrix will be generally nonsymmetric, one must specialize this method.
     * Finally, the result is transformed into global coordinate system (or nodal coordinate system, if it is defined).
     *
     * @param answer Computed stiffness matrix (symmetric).
     * @param rMode Response mode.
     * @param tStep Time step.
     */
    virtual void computeStiffnessMatrix(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep);
    /**
     * Whether the stiffness matrix of the element (computeStiffnessMatrix) depends on the state of its materials
     * only, not on the current displacements: then two evaluations at the same material state give the same matrix,
     * whatever the displacements in between (used by StaticStructural to reuse the tangent of its initial guess).
     * False by default (unknown): elements answer true only for formulations whose strain-displacement matrix is
     * independent of the displacements and which add no displacement dependent terms (e.g. not at large strains).
     */
    virtual bool isTangentIndependentOfDisplacements() const { return false; }
    /**
     * @see giveStiffnessMatrix
     */
    void computeStiffnessMatrix_withIRulesAsSubcells(FloatMatrix &answer, MatResponseMode rMode, TimeStep *tStep);

    /**
     * Computes initial stress matrix for linear stability problem.
     * Default implementation is not provided.
     * Please note, that initial stress matrix depends on normal forces of element,
     * corresponding engineering model must take this into account.
     * @param answer Computed initial stress matrix.
     * @param tStep Time step.
     */
    virtual void computeInitialStressMatrix(FloatMatrix &answer, TimeStep *tStep)
    {
        OOFEM_ERROR("not implemented");
    }
    /**
     * Computes lumped initial stress matrix of receiver.
     * @param answer Lumped initial stress matrix.
     * @param tStep Time step.
     */
    virtual void computeLumpedInitialStressMatrix(FloatMatrix &answer, TimeStep *tStep) {}

    void computeField(ValueModeType mode, TimeStep *tStep, const FloatArray &lcoords, FloatArray &answer) override;

    // stress equivalent vector in nodes (vector of internal forces)
    // - mainly for nonLinear Analysis.
    /**
     * Returns equivalent nodal forces vectors. Useful for nonlinear analysis.
     * Default implementation computes result as @f$ F=\int_v B^{\mathrm{T}} \sigma \mathrm{d}V @f$, where @f$ \sigma @f$ is the
     * real element stress vector obtained using computeStressVector service (if useUpdatedGpRecord=0) or
     * (if useUpdatedGpRecord=1) from integration point status.
     * The geometric matrix is obtained using computeBmatrixAt service.
     * Integration is performed using default integration rule, which should produce always valid results,
     * assuming that strains used for computation of stresses are valid.
     * @param answer Internal nodal forces vector.
     * @param tStep Time step.
     * @param useUpdatedGpRecord If equal to zero, the stresses in integration points are computed (slow but safe), else if
     * nonzero the stresses are taken directly from integration point status (should be derived from StructuralMaterialStatus)
     * (fast, but engineering model must ensure valid status data in each integration point).
     */
    virtual void giveInternalForcesVector(FloatArray &answer, TimeStep *tStep, int useUpdatedGpRecord = 0);

    /**
     * @see giveInternalForcesVector
     */
    virtual void giveInternalForcesVector_withIRulesAsSubcells(FloatArray &answer,
                                                               TimeStep *tStep, int useUpdatedGpRecord = 0);

    /**
     * Compute strain vector of receiver evaluated at given integration point at given time
     * step from element displacement vector.
     * The nature of strain vector depends on the element type.
     * @param answer Requested strain vector.
     * @param gp Integration point where to calculate the strain.
     * @param tStep Time step.
     */
    virtual void computeStrainVector(FloatArray &answer, GaussPoint *gp, TimeStep *tStep);

    int giveIPValue(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep) override;

    /**
     * @name Frames of the integration point values
     * giveIPValue gives the values of the material status in its frame: the material axes with a material
     * orientation (matcs), otherwise the element axes (giveElementAxesAt; the global axes for continua). Elements
     * that know these frames (hasIPValueFrames) rotate the tensors and direction vectors of the material status to the
     * global or element axes in giveIPValueInFrame; the others return their values unchanged.
     */
    //@{
    /// How an integration point value is rotated between the frames (see giveIPValueRotationType).
    enum class IPValueRotation {
        None,         ///< Not rotated: scalars, invariants (principal values), values of the element in a fixed frame.
        Tensor,       ///< Symmetric tensor in Voigt form (xx, yy, zz, yz, xz, xy), e.g. the stress.
        StrainTensor, ///< Symmetric tensor in Voigt form with engineering shear components, e.g. the strain.
        Vector,       ///< Vector (x, y, z), e.g. a crack direction; a vector (x, y) in the xy plane is extended by z = 0 (global and element frames).
    };
    /**
     * Integration point value in the given frame: the value of giveIPValue (frame of the material status) rotated to
     * the global or element axes if the element knows the frames (hasIPValueFrames) and the value is rotated
     * (giveIPValueRotationType); otherwise the value of giveIPValue.
     * @return Zero if the value is not available, or not in the full form needed by the rotation.
     */
    int giveIPValueInFrame(FloatArray &answer, GaussPoint *gp, InternalStateType type, TimeStep *tStep, IPValueFrame frame) override;
    /**
     * Whether the frames of the integration point values are known: the values of the material status are in the
     * material axes (matcs) or in the element axes (giveElementAxesAt). False by default (shells, plates, beams,
     * trusses, ...: their values are returned unchanged); true for the 2D and 3D solid families, including the
     * plane stress elements in 3D space.
     */
    virtual bool hasIPValueFrames() const { return false; }
    /**
     * How an integration point value of the given type is rotated between the frames: by default the tensors of
     * the material status by their value type (ISVT_TENSOR_S3, ISVT_TENSOR_S3E) and the crack and principal stress
     * directions as vectors, not the tensors in their own frames (cylindrical, shell and moment tensors, principal
     * damage values), the damage tensors (materials store other data in them) and the other values. Elements that compute a value of a rotated type themselves in another
     * frame override it.
     */
    virtual IPValueRotation giveIPValueRotationType(InternalStateType type) const;
    /**
     * Rotation of the integration point values at gp from the frame of the material status to the given frame: the
     * columns are the axes of the frame of the status in the components of the given frame (a tensor t is rotated by
     * R t R^T, a vector v by R v).
     * @return False if the frames coincide (answer is not set).
     */
    bool giveIPValueRotationAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp, IPValueFrame frame);
    /**
     * The axes of a frame at gp (rows, global components): the global axes, the element axes (giveElementAxesAt)
     * or the axes of the material status (the material axes with matcs, otherwise the element axes). False if the
     * element does not know its frames (hasIPValueFrames).
     */
    bool giveIPValueFrameAxesAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp, IPValueFrame frame) override;
    /// The material axes (rows, global components) with a material orientation (matcs); false without it.
    bool giveMaterialOrientationAxesAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp) override;
    //@}
    /**
     * Computes at given time (tStep) the the resulting temperature component array.
     * This is summation of all temperature load  components of  receiver.
     * @param answer Resulting temperature components of receiver.
     * @param tStep Time step.
     * @param gp Integration point.
     * @param mode Determines response mode.
     */
    virtual void computeResultingIPTemperatureAt(FloatArray &answer, TimeStep *tStep, GaussPoint *gp, ValueModeType mode);
    /**
     * Computes at given time the resulting eigenstrain component array.
     * This is summation of all eigenstrains imposed on the element.
     * @param answer Resulting eigenstrain components of receiver.
     * @param tStep Time step.
     * @param gp Integration point.
     * @param mode Determines response mode.
     */
    virtual void computeResultingIPEigenstrainAt(FloatArray &answer, TimeStep *tStep, GaussPoint *gp, ValueModeType mode);

    /**@name Methods related to nonlocal models */
    //@{
    /**
     * Updates internal element state (in all integration points of receiver)
     * before nonlocal averaging takes place. Used by so nonlocal materials,
     * because their response in particular point depends not only on state in this point, but
     * depends also on state in point's neighborhood. Nonlocal quantity is computed as nonlocal
     * average of local quantities. Therefore, before updating integration point state depending on
     * nonlocal quantity (or quantities), local quantities in all integration points must be updated
     * in advance. This function updates local quantities of material model using
     * updateBeforeNonlocalAverage member function of structural nonlocal material class.
     * @param tStep Time step.
     */
    void updateBeforeNonlocalAverage(TimeStep *tStep) override;

    /**
     * @name Material orientation (matcs)
     * With the input flag matcs the material is evaluated in material axes given by the element, so that orthotropic
     * and other anisotropic materials follow the element. The element computes its strains in its element axes
     * (giveElementAxesAt; the global axes for continuum elements); the strain is rotated to the material axes
     * (giveMaterialAxesAt) on the path material axes -> global axes -> element axes, the stress and the stiffness the
     * material returns are rotated back. The material status keeps strains and stresses in the material axes.
     * Element families that support it return true from supportsMaterialOrientation and evaluate their material
     * through giveStrainTransformationToMaterialAxesAt (or the helpers below); the others refuse matcs at the input.
     */
    //@{
    /// Whether the material is evaluated in material axes given by the element (the input flag matcs).
    bool hasMaterialOrientation() const { return matRotation; }
    /**
     * Whether the element supports a material orientation (matcs): its material evaluation goes through the
     * rotations of the material orientation. False by default; elements that return false refuse matcs at the input.
     */
    virtual bool supportsMaterialOrientation() const { return false; }
    /**
     * The material axes at gp: the columns are the unit vectors of the material x, y, z axes in global components.
     * By default the axes of the lcs record of the element (an error without it); continuum families take an
     * orientation of the element as default.
     */
    virtual FloatMatrixF< 3, 3 >giveMaterialAxesAt(GaussPoint *gp);
    /**
     * The axes in which the element computes its strains at gp (element axes): the rows are the unit vectors of the
     * element axes in global components.
     * @return False if the element axes are the global axes (the default; answer is not set).
     */
    virtual bool giveElementAxesAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp) { return false; }
    /**
     * The rotation of the material orientation at gp: the columns are the unit vectors of the material axes in the
     * components of the element axes (the material axes rotated from the global to the element axes).
     * @return False without a material orientation (answer is not set).
     */
    bool giveMaterialRotationAt(FloatMatrixF< 3, 3 > &answer, GaussPoint *gp);
    /**
     * The transformation of the strain vector of the material mode from the element axes to the material axes, for
     * the rotation Q (columns: the material axes in element axes): strain_m = T strain_e. As the strain energy is
     * invariant, the stress and the stiffness are rotated back by stress_e = T^T stress_m and D_e = T^T D_m T.
     * Supported modes: _3dMat, _PlaneStrain, _PlaneStress and _PlaneStressRot (the 2D modes need a rotation about the
     * z axis; the drilling component of _PlaneStressRot is invariant).
     * @param mode Material mode of the strain vector (engineering shear strains, Voigt order of the mode).
     */
    static FloatMatrix giveStrainTransformationToMaterialAxes(const FloatMatrixF< 3, 3 > &Q, MaterialMode mode);
    /**
     * The strain transformation to the material axes at gp for its material mode (see
     * giveStrainTransformationToMaterialAxes).
     * @return False without a material orientation (answer is not set).
     */
    bool giveStrainTransformationToMaterialAxesAt(FloatMatrix &answer, GaussPoint *gp);
    /**
     * The strain at gp in the axes in which the material is evaluated, for the services that pass a strain to the
     * material outside computeStressVector (e.g. the update before the nonlocal average): rotated to the material axes
     * with a material orientation (matcs), as computeStressVector does.
     * @param answer The strain in the material axes; set only when the method returns true.
     * @param strain The strain in the element axes (as computeStrainVector gives it).
     * @param gp Integration point.
     * @return False if the material axes are the element axes (answer is not set).
     */
    virtual bool giveStrainInMaterialAxes(FloatArray &answer, const FloatArray &strain, GaussPoint *gp);
    /**
     * The small strain stress of the material status at gp (the last one computed, as the internal forces with
     * useUpdatedGpRecord take it) in the axes of the element: rotated back from the material axes with a material
     * orientation (matcs), as computeStressVector does with the stress the material returns.
     * @param answer The stress (in the components of the status; with matcs reduced to the material mode).
     * @param gp Integration point.
     */
    virtual void giveStatusStressVector(FloatArray &answer, GaussPoint *gp);
    /**
     * The strain of the material status at gp in the axes of the element: rotated back from the material axes with a
     * material orientation (matcs), for the output of elements that report element (or global) values.
     * @param answer The strain (in the components of the status; with matcs reduced to the material mode).
     * @param gp Integration point.
     */
    virtual void giveStatusStrainVector(FloatArray &answer, GaussPoint *gp);
    /**
     * The coordinate system of the strain passed to the material, for the materials that orient themselves by the
     * element coordinate system (OrthotropicLinearElasticMaterial, CompoDamageMat) in place of
     * giveLocalCoordinateSystem: with a material orientation (matcs) the element passes the strain in the material
     * axes, so there is none (0) and the orientation of the material is relative to the material axes; otherwise
     * giveLocalCoordinateSystem (its convention). giveLocalCoordinateSystem itself is unchanged (output).
     * @return 0 if the material gets its strain in the axes of its reference (answer is cleared).
     */
    int giveLocalCoordinateSystemOfMaterialStrain(FloatMatrix &answer);
    /**
     * Checks a material orientation (matcs) at the first integration point of the default rule, so that an invalid
     * orientation stops at the input and not in the (possibly parallel) evaluation. Called by postInitialize of the
     * families that support it.
     */
    void checkMaterialOrientation();
    //@}
    /**
     * Returns the "nonlocal" location array of receiver. This is necessary, when stiffness matrix
     * of nonlocal model is assembled. Since model is nonlocal, the value at given IP depends on
     * other IP (generally belonging to different elements) and as a consequence leads to
     * increase of stiffness matrix profile, to take into account this "remote" dependency.
     * @param locationArray Location arrays from neighboring elements.
     * @param us Unknown numbering scheme.
     */
    virtual void giveNonlocalLocationArray(IntArray &locationArray, const UnknownNumberingScheme &us);
    /**
     * Adds the "nonlocal" contribution to stiffness matrix, to account for nonlocality of
     * material model. Typically, this contribution is obtained by summing up mutual IP contributions.
     */
    virtual void addNonlocalStiffnessContributions(SparseMtrx &dest, const UnknownNumberingScheme &s, TimeStep *tStep);
    //@}

    // Overloaded methods.
    int adaptiveUpdate(TimeStep *tStep) override;
    void updateInternalState(TimeStep *tStep) override;
    void updateYourself(TimeStep *tStep) override;
    int checkConsistency() override;
    void giveInputRecord(DynamicInputRecord &input) override;
    const char *giveClassName() const override { return "StructuralElement"; }

#ifdef __OOFEG
    /**
     * Returns internal state variable (like stress,strain) at node of element in Reduced form,
     * the way how is obtained is dependent on InternalValueType.
     * The value may be local, or smoothed using some recovery technique /
     * returns zero if element is unable to respond to request.
     * @param answer Contains result, zero sized if not supported.
     * @param type Determines the internal variable requested (physical meaning).
     * @param mode Determines the mode of variable (recovered, local, ...).
     * @param node Node number, for which variable is required.
     * @param tStep Time step.
     * @return Nonzero if o.k, zero otherwise.
     */
    int giveInternalStateAtNode(FloatArray &answer, InternalStateType type, InternalStateMode mode,
                                int node, TimeStep *tStep) override;
    /// Shows sparse structure
    void showSparseMtrxStructure(CharType mtrx, oofegGraphicContext &gc, TimeStep *tStep) override;
    /// Shows extended sparse structure (for example, due to nonlocal interactions for tangent stiffness)
    void showExtendedSparseMtrxStructure(CharType mtrx, oofegGraphicContext &gc, TimeStep *tStep) override;

#endif

    // Interface for body loads applied by Sets:
    void computeLoadVector(FloatArray &answer, BodyLoad *load, CharType type, ValueModeType mode, TimeStep *tStep) override;
    void computeBoundarySurfaceLoadVector(FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global = true) override;
    void computeBoundaryEdgeLoadVector(FloatArray &answer, BoundaryLoad *load, int boundary, CharType type, ValueModeType mode, TimeStep *tStep, bool global = true) override;
    /// computes edge interpolation matrix
    virtual void computeEdgeNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords);
    /**
     * Computes surface interpolation matrix. Interpolation matrix provide way, how to compute
     * local surface unknowns (nonzero element unknowns on surface) at any integration
     * point of surface, based on local unknowns in surface nodes.
     * Local coordinate system of surface edge and element surface numbering is element dependent.
     * The integration point is specified using two-dimensional iso coordinates, or using area coordinates
     * for triangular surface. The default has one row per unknown of the surface nodes (the DOFs of the element
     * at its first node: e.g. u, v, w of solids, w, theta_x, theta_y of plates, all six of shells), so that the load
     * gives one component per unknown, in the order of the element's DOFs.
     * @param answer Interpolation matrix of surface.
     * @param boundaryID Surface number.
     * @param lcoords Local coordinates of the point on the surface.
     */
    virtual void computeSurfaceNMatrix(FloatMatrix &answer, int boundaryID, const FloatArray &lcoords);


    /**
     * Computes constitutive matrix of receiver. Default implementation uses element cross section
     * giveCharMaterialStiffnessMatrix service.
     * @param answer Constitutive matrix.
     * @param rMode Material response mode of answer.
     * @param gp Integration point for which constitutive matrix is computed.
     * @param tStep Time step.
     */
    virtual void computeConstitutiveMatrixAt(FloatMatrix &answer,
                                             MatResponseMode rMode, GaussPoint *gp,
                                             TimeStep *tStep) = 0;

    /// Helper function which returns the structural cross-section for the element.
    StructuralCrossSection *giveStructuralCrossSection();

    virtual void createMaterialStatus();

protected:


    /**
     * Computes the load vector due to body load acting on receiver, at given time step.
     * Default implementation computes body load vector numerically as @f$ l=\int_V N^{\mathrm{T}} f \rho\;\mathrm{d}V @f$
     * using default integration rule. Result is transformed to global c.s.
     * @param answer Computed load vector due to body load
     * @param load Body load which contribution is computed.
     * @param tStep Time step.
     * @param mode determines the response mode
     */
    virtual void computeBodyLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode);

    /**@name Edge and surface load support services.
     */
    //@{
    /**
     * Computes point load vector contribution of receiver for given load (should has BoundaryLoad Base).
     * @param answer Computed load vector.
     * @param load Point load which contribution is computed.
     * @param tStep Time step.
     * @param mode determines response mode
     */
    virtual void computePointLoadVectorAt(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode, bool global = true);

    /**
     * Assembles edge dof mapping mask, which provides mapping between edge local DOFs and "global" element
     * DOFs. Mask can be imagined as local edge code numbers used to localize local edge DOFs to
     * element DOFs.
     * @param answer Edge DOF mapping.
     * @param iEdge Edge number.
     */
    virtual void giveEdgeDofMapping(IntArray &answer, int iEdge) const { answer.clear(); }
    /**
     * Assembles surface dof mapping mask, which provides mapping between surface local DOFs and "global" element
     * DOFs. Mask can be imagined as local surface code numbers used to localize local DOFs to
     * element DOFs.
     * @param answer Surface DOF mapping.
     * @param iSurf Surface number
     */
    virtual void giveSurfaceDofMapping(IntArray &answer, int iSurf) const { answer.clear(); }

    /**
     * Computes volume related to integration point on local edge.
     * @param gp edge integration point
     * @param iEdge edge number
     */
    virtual double computeEdgeVolumeAround(GaussPoint *gp, int iEdge);
    /**
     * Computes volume related to integration point on local surface.
     * @param gp Surface integration point.
     * @param iSurf Surface number.
     */
    virtual double computeSurfaceVolumeAround(GaussPoint *gp, int iSurf);

    // Global to local element c.s transformation for load vector dofs
    /**
     * Returns transformation matrix from global coordinate system to local
     * element coordinate system for element load vector components.
     * If no transformation is necessary, answer is empty matrix (default);
     * @param answer Transformation matrix.
     * @return Nonzero if transformation matrix is not empty matrix, zero otherwise.
     */
    virtual int computeLoadGToLRotationMtrx(FloatMatrix &answer) {
        answer.clear();
        return 0;
    }

    // Local edge (LE-local Edge c.s) or surface (LS-local surface c.s) c.s
    // to element local c.s for load vector dofs
    /**
     * Returns transformation matrix from local edge c.s  to element local coordinate system
     * of load vector components. Necessary, because integration must be done in local coordinate
     * system of entity (edge or surface).
     * If no transformation is necessary, answer is empty matrix (default);
     * @param answer Computed rotation matrix.
     * @param iEdge Edge number.
     * @param gp Integration point (point, where transformation is computed, useful for curved edges).
     * @return Nonzero if transformation matrix is not empty matrix, zero otherwise.
     */
    virtual int computeLoadLEToLRotationMatrix(FloatMatrix &answer, int iEdge, GaussPoint *gp) {
        answer.clear();
        return 0;
    }
    /**
     * Returns transformation matrix from local surface c.s  to element local coordinate system
     * of load vector components. Necessary, because integration must be done in local coordinate
     * system of entity (edge or surface).
     * If no transformation is necessary, answer is empty matrix (default);
     * @param answer Computed rotation matrix.
     * @param iSurf Surface number.
     * @param gp Integration point (point, where transformation is computed, useful for curved surfaces)
     * @return Nonzero if transformation matrix is not empty matrix, zero otherwise.
     */
    virtual int computeLoadLSToLRotationMatrix(FloatMatrix &answer, int iSurf, GaussPoint *gp) {
        answer.clear();
        return 0;
    }
    /**
     * The rotation of load components from the axes of a shell or membrane element in 3D to the global axes, for
     * the surface loads in the local coordinate system (cstype 1) of an element whose load vector has global
     * components: blockdiag(R^T, R^T) for forces and moments, R^T for forces only.
     * @param answer The rotation (ncomp x ncomp).
     * @param GtoL The global to local rotation of the element (3x3, its rows are the element axes).
     * @param ncomp The number of load components: 3 (forces) or 6 (forces and moments).
     */
    static void giveElementToGlobalLoadRotation(FloatMatrix &answer, const FloatMatrix &GtoL, int ncomp);
    /**
     * The components of a load (body or surface load) for the given DOFs of a node, in their order. With the load's
     * dofs, each component goes to the DOF with that id (zero for the others); a nonzero component for a DOF that is
     * not among them is an error. Without, the components belong to the DOFs in their order, missing ones are zero
     * (e.g. the three forces of a shell with six DOFs, or only w of a plate), and components beyond the DOFs are
     * allowed if they are zero (a nonzero one is an error). Whether a component is zero is judged on the components of
     * the input (Load::giveComponentArray) where their number matches, so that a time function that is zero in a step
     * does not hide an error.
     * @param answer The components for dofIDs.
     * @param load The load (its number and dofs).
     * @param components The components given by the load.
     * @param dofIDs The DOF ids.
     */
    void giveLoadComponentsForDofs(FloatArray &answer, Load *load, const FloatArray &components, const IntArray &dofIDs) const;
    /**
     * The components of a body load for the DOFs of the element at its first node (giveLoadComponentsForDofs), e.g.
     * the accelerations of DeadWeight; a nonzero component for a rotation DOF is an error (the dead weight of plates,
     * shells and membranes acts on the displacements).
     */
    void computeBodyLoadComponents(FloatArray &answer, Load *load, TimeStep *tStep, ValueModeType mode) const;
    //@}

public:
    /**
     * Computes the stress vector of receiver at given integration point, at time step tStep.
     * The nature of these stresses depends on the element's type.
     * @param answer Stress vector.
     * @param strain Strain vector.
     * @param gp Integration point.
     * @param tStep Time step.
     */
    virtual void computeStressVector(FloatArray &answer, const FloatArray &strain, GaussPoint *gp, TimeStep *tStep) = 0;

    /**
     * Computes the geometrical matrix of receiver in given integration point.
     * The product of this matrix (assembled at given integration point) and element displacement
     * vector is element strain vector. If lowerIndx and upperIndx parameters are specified,
     * answer is formed only for strains within this interval. This will affects the size of answer.
     *
     * @param gp Integration point for which answer is computed.
     * @param answer Geometric matrix of receiver.
     * @param lowerIndx If specified, answer is formed only for strain with index equal and greater than  lowerIndx.
     * This parameter has default value 1 (answer is formed from first strain).
     * @param upperIndx If specified, answer is formed only for strain with index less and equal than  upperIndx.
     * This parameter has default value ALL_STRAINS (answer is formed for all strains).
     */
    virtual void computeBmatrixAt(GaussPoint *gp, FloatMatrix &answer,
                                  int lowerIndx = 1, int upperIndx = ALL_STRAINS) = 0;

    /**
     * Computes interpolation matrix for element unknowns.
     * The order and meaning of unknowns is element dependent.
     * @param iLocCoord Local coordinates.
     * @param answer Interpolation matrix evaluated at gp.
     */
    virtual void computeNmatrixAt(const FloatArray &iLocCoord, FloatMatrix &answer);

protected:
    /**
     * Return desired number of integration points for consistent mass matrix
     * computation, if required.
     * @return Number of integration points for mass matrix.
     */
    virtual int giveNumberOfIPForMassMtrxIntegration();

    /**
     * General service for condensation of stiffness and optionally load vector and mass or initial stress matrices
     * of receiver.
     * @param stiff Stiffness matrix to be condensed. Must be specified.
     * @param mass Mass or initial stress matrix. If parameter is NULL, only stiffness and/or load is condensed.
     * @param load Load vector of receiver. If specified then it is condensed. If no load vector condensation is necessary
     * set parameter to NULL pointer.
     * @param what Integer array. If at i-th position is nonzero, then i-th component is condensed.
     */
    void condense(FloatMatrix *stiff, FloatMatrix *mass, FloatArray *load, IntArray *what);


    /**
     * Setup Integration Rule Gauss Points for Mass Matrix integration
     */
    virtual void setupIRForMassMtrxIntegration(IntegrationRule &iRule);




    friend class IDNLMaterial;
    friend class TrabBoneNL3D;
    friend class MisesMatNl;
    friend class RankineMatNl;
    friend class GradDpElement;
};
} // end namespace oofem
#endif // structuralelement_h
