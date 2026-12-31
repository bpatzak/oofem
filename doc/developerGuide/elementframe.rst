
Elements
======================

In this frame, the following base classes are introduced:

- Class `Element`, which is an abstraction of a finite element. It declares
  common general services, provided by all elements. Derived
  classes are the base classes for specific analysis types (structural
  analysis, thermal analysis).  They declare and implement necessary services for
  specific analysis.
- Class `IntegrationPoint` is an abstraction for
  the integration
  point of the finite element. For historical reasons the `IntegrationPoint` is an alias to `GaussPoint` class. It maintains its coordinates and integration
  weight. Any integration point can generally contain any number of
  other integration points - called slaves. The `IntegrationPoint` instance containing slaves is called master. Slaves are, for example,
  introduced by a layered cross section model, where they represent
  integration points for each layer, or can be introduced at material
  model level, where they may represent, for example, micro-planes. Slave
  integration points are hidden from elements. The `IntegrationPoint`
  contains associated material status to store state variables (the reasons for introducing
  this feature will be explained later).
- `CrossSection` class is an abstraction for cross section. Its
  main role is to hide from an element all details concerning the cross
  section description and implementation. By cross section description
  is meant, for example, an integral cross section model, layered cross
  section model or fibered model. Elements do not communicate directly
  with material, instead they always use a `CrossSection`, which
  performs all necessary integration over its volume and invokes
  necessary material class services. Note, that for some problems, the use
  of cross section is not necessary, and then
  the elements can communicate directly with material model. However, for
  some problems (for example structural analysis) the introduction of cross section 
  is natural. 
- `Material` class is the base class for all
  constitutive models. Derived classes should be the base
  analysis-specific classes, which declare required analysis
  specific services (for example structural material class declares
  services for the stiffness computation and services for the real stress
  evaluation). Similarly to cross section representation, the material model analysis specific interface, defined
  in terms of general services, allows the use of any material model, even
  that added in the future, without modifying any code, because all material
  models implement the same interface.

One of the most important goals of OOFEM is its
extensibility. In the case of extension of the material library, the
analyst is facing a key problem. Every material model must store
its unique state variables in every integration point. The
amount, type, and meaning of these history variables vary for each
material model. Therefore, it is not possible to efficiently
match all needs and to reflect them in the integration point data
structure. The suggested remedy is the following:

The `IntegrationPoint` class is equipped with the possibility to have
associated a `MaterialStatus` class instance. When a new material model is
implemented, the analyst has also to declare and implement a related
material status derived from the base
`MaterialStatus` class. This status contains all necessary
state variables and related data access and modification
services. The `IntegrationPoint` provides services for inserting and
accessing its related status. For every `IntegrationPoint`,
the corresponding material creates unique copy of its material
status and associates it with that integration point. Because
the `IntegrationPoint` is a compulsory parameter of all `Material` class methods, the state variables are always accessible.

..
    @startuml
    together {
    abstract class  CrossSection
    abstract class  Element
    abstract class  IntegrationRule
    }

    abstract class Material
    abstract class MaterialStatus


    class ISOLEMaterial
    class ISOLEMaterialStatus
    class IntegrationPoint

    IntegrationRule "1" o-- "1,n" IntegrationPoint

    Material "1,n" -- "1" CrossSection
    Material <|-- ISOLEMaterial 
    ISOLEMaterial ---  ISOLEMaterialStatus: Defines >
    MaterialStatus <|-- ISOLEMaterialStatus
    CrossSection - Element
    Element -o IntegrationRule

    IntegrationPoint "1" - "1" ISOLEMaterialStatus

    @enduml


.. figure:: figs/elementmaterialframe.png
    :alt: OOFEM structure of Element-Material frame
    :name: fig-elementmaterialframe
    :width: 70.0%

OOFEM Top level structure

In Fig (fig-elementmaterialframe_), the material - element frame is
depicted in more detail, although still simplified.

`Element` class
---------------
This class is the base class for all FE elements. It is also the
abstract class, declaring some services, which have to be implemented
by the derived classes. The main purpose of this class is to define a common interface and attributes, provided by all individual element implementations.
The `Element`` class does neither declare nor
implement any method related to specific analysis. These services are to be declared
and possibly implemented by derived classes.
The direct child of `Element` class are assumed to be the base
classes for particular analysis or problem type. They typically
introduce the general services required for a specific analysis purpose
- like evaluation of stiffness or mass matrices for structural
analysis, or evaluation of capacity and conductivity matrices for heat
transfer analysis. Usually they also provide generic implementation of
these services.

The `Element` class is derived from parent `FEMComponent`, leke many other classes. It inherits
the `FEMComponent` ability to keep its number and reference
to the domain, it belongs to, its error and warning
reporting services.
Also the `FEMComponent` class introduces several abstract services. The most
important are 

- `initializeFrom` for object initialization from a given record,
- `saveContext` and `restoreContext` methods for storing and restoring object state to/from a stream

The attributes defined by the `Element` class include the 
arrays used to keep its list of nodes and sides, variables to store its material
and cross section number, lists of applied body and boundary loads,
list of integration rules and array storing its code numbers.


The following important services are declared/introduced by the `Element`:

- services for component management - include services for
  accesing element's nodes, material and cross section  (`giveDofManager`, `giveNode`,
  `giveNumberOfDofManagers`, `giveNumberOfNodes`, `giveMaterial`, `giveCrossSection`).
- services related to code numbers management: 
  
  - `giveLocationArray` returns the element location array. This
    location array is obtained by appending  code-numbers of element
    nodes (according to the node numbering), followed by code numbers of
    element sides. The ordering of DOFs for the particular node/side is
    specified using a node/side DOF mask, which is obtained/defined by
    `giveNodeDofIDMask` or `giveSideDofIDMask` services.
    Please note, that this local DOF ordering must be taken into account when assembling various local characteristic 
    vectors and matrices. Once the element location array is assembled,
    it is cached and reused to avoid time consuming assembly. 
    Some engineering models
    may support dynamic changes of the static system (generally, of boundary conditions) during analysis,
    then these models use `invalidateLocationArray` function to invalidate location array
    after finishing time step, to force new equation numbering.
  - `computeNumberOfDofs` - computes or simply returns total
    number of element's local DOFs. Must be implemented by particular
    element. 
  - `giveDofManDofIDMask` service return
    DOF mask for corresponding dof manager (node or side). This mask defines the DOFs which are used by element 
    at the given node/side. The mask influences the code number ordering
    for the particular node. Code numbers are 
    ordered according to the node order and DOFs belonging to the particular node are ordered 
    according to this mask. If element requests DOFs using a node mask
    which are not in the node
    then error is generated. This masking allows node to be shared by different elements with 
    different DOFs in the same node/side. Element's local code numbers are
    extracted from the node/side using 
    this mask. These services must be implemented (overloaded) by
    particular element implementations.
- services for requesting the so-called  characteristic
  components: `giveCharacteristicMatrix` and `giveCharacteristicVector`. 
  The component requested is identified by parameter of type
  `CharType` (see cltypes.h). These are general methods for obtaining various element
  contributions to the global problem. These member functions have to
  be overloaded by derived analysis-specific 
  classes in order to invoke the proper method according to the type of
  requested component.
- services related to the solution step update and termination.
  These services are used to update the internal variables at
  element's integration points prior to reached state
  `updateYourself` and `updateInternalState`.
  Similar service for the internal state initialization is also declared
  (`initializeYourself`) and re-initialization to previous
  equilibrium state (see `initForNewStep`).
- services for accessing local element's unknowns from corresponding DOFs.
  These include methods for requesting local element vector of unknowns
  (`computeVectorOf`) and local element vector of prescribed
  unknowns (`computeVectorOfPrescribed`).
- Services for handling transformations between element local coordinate
  system and coordinate system used in nodes (possibly different from
  global coordinate system).  
- Othetr miscellaneous services. Their detailed description can be found in `Element` class definition in `src/core/element.h`.


Analysis specific element classes
---------------------------------
The direct child classes of the `Element` class are supposed to be (but not need to be) base
classes for particular problem types. For example, the
`StructuralElement` class is the base class for all structural
elements. It declares all necessary services required by structural
analysis (for example methods computing stiffness  matrices, load,
strain and stress vectors etc.). This class may provide general
implementations of some of these services if possible, implemented
using some low-level virtual functions (like computing element shape functions), which are declared, but
their implementation is left on derived classes, which implement specific
elements.

Structural element
------------------

To proceed, lets take  `StructuralElement` class as an example. This class is derived from the `Element` class.
The basic tasks of the structural element is to compute its contributions
to global equilibrium equations (mass and stiffness matrices, various
load vectors (due to boundary conditions, force loading, thermal
loading, etc.) and computing the corresponding strains and stresses
from nodal displacements. Therefore the corresponding virtual services
for computing these contributions are declared.
These standard contributions can be computed by numerical
integration  of appropriate terms, which typically depend on 
element interpolation or material model, over the element volume. Therefore, it is possible to
provide general implementations of these services, provided that the
corresponding methods for computing interpolation dependent terms and
material terms are implemented, and corresponding integration rules
are initialized. 

This concept will be demonstrated on service computing stiffness
matrix. Since element stiffness matrix contributes to the global
equilibrium, the stiffness will be requested (by engineering model) using
`giveCharacteristicMatrix` service. 


.. code-block:: cpp
   :linenos:

    void
    StructuralElement ::  giveCharacteristicMatrix (FloatMatrix& answer, 
                        CharType mtrx, TimeStep *tStep) 
    // 
    // returns characteristic matrix of receiver according to mtrx
    //
    {
    if (mtrx == TangentStiffnessMatrix) 
        this -> computeStiffnessMatrix(answer, TangentStiffness, tStep);
    else if (mtrx == SecantStiffnessMatrix) 
        this -> computeStiffnessMatrix(answer, SecantStiffness, tStep);
    else if (mtrx == MassMatrix) 
        this -> computeMassMatrix(answer, tStep);
    else if 
    ....
    }

The first parameter is the matrix to be computed, the mtrx
parameter determines the type of contribution and the last parameter, time step, represents solution step.
Focusing only on material nonlinearity, the element stiffness matrix can be evaluated using well-known formula

.. math::
    {K} = \int_{V} {B}^T{D}{B}\;dV,

where B is the so-called geometrical matrix, containing
derivatives of shape functions and D is the material stiffness
matrix. If D is symmetric (which is usually the case) then
element stiffness is symmetric, too. The numerical integration is used to evaluate the integral.
For numerical integration, we will use `IntegrationRule` class instance.
The integration rules for a specific element are created during element
initialization and are stored in `integrationRulesArray` attribute,
defined/introduced by the parent `Element` class. Other components (export modules,
localizers, mappers) reach them through the virtual `giveNumberOfIntegrationRules`
and `giveIntegrationRule`; a composite element without rules of its own (TR_SHELL01
and TR_SHELL02 consist of a plate and a membrane element) overrides both to give
the rules of a part. In order to implement the stiffness
evaluation, the methods for computing geometrical matrix B and material stiffness
matrix D are declared (as virtual), but not implemented. They have to
be implemented by specific elements, because they know their interpolation
and material mode details. 
The implementation of `computeStiffnessMatrix`` is as follows:


.. code-block:: cpp
   :linenos:

    void
    StructuralElement :: computeStiffnessMatrix (FloatMatrix& answer, 
                        MatResponseMode rMode, TimeStep* tStep)
    // Computes numerically the stiffness matrix of the receiver.
    {
    int j;
    double      dV ;
    FloatMatrix d, bj, dbj;
    GaussPoint  *gp ;
    IntegrationRule* iRule;

    // give reference to integration rule
    iRule = integrationRulesArray[giveDefaultIntegrationRule()];
        
    // loop over integration points
    for (j=0 ; j < iRule->getNumberOfIntegrationPoints() ; j++) {
        gp = iRule->getIntegrationPoint(j) ;
        // compute geometrical matrix of particular element 
        this -> computeBmatrixAt(gp, bj) ;  
        //compute material stiffness
        this -> computeConstitutiveMatrixAt(d, rMode, gp, tStep); 
        // compute jacobian
        dV = this -> computeVolumeAround(gp) ; 
        // evaluate stiffness
        dbj.beProductOf (d, bj) ;
        answer.plusProductSymmUpper(bj,dbj,dV) ; 
    }
    answer.symmetrized() ;
    return  ;
    }


Inside the integration loop, only the upper half of the element stiffness is
computed in element local coordinate system. Then, the lower part of 
the stiffness is initialized from the upper part (answer.symmetrized()). 
The other element contributions can be computed using similar
procedures. In general, different integration rules can be used for
evaluation of different element contributions. For example, the
support for the reduced
integration of some terms of the stiffness matrix can be easily supported.

The element strain and stress vectors are to be
computed using `computeStrainVector` and
`computeStressVector` services. The element strain vector can
be evaluated using 

.. math::
    \varepsilon={B}{u},

where B is the geometrical matrix and u is element local displacement
vector.

.. code-block:: cpp
   :linenos:

    void
    StructuralElement :: computeStrainVector (FloatArray& answer, 
                        GaussPoint* gp, TimeStep* stepN)
    // Computes the vector containing the strains 
    // at the Gauss point gp of the receiver, 
    // at time step stepN. The nature of these strains depends
    // on the element's type.
    {
    FloatMatrix b;
    FloatArray  u ;
    
    this -> computeBmatrixAt(gp, b) ;
    // compute vector of element's unknowns
    this -> computeVectorOf(DisplacementVector,
                            UnknownMode_Total,stepN,u) ;
    // transform global unknowns into element local c.s.
    if (this->updateRotationMatrix()) 
        u.rotatedWith(this->rotationMatrix,'n') ;
    answer.beProductOf (b, u) ;
    return ;
    }


The stress evaluation on the element level is rather simple, since the stress
evaluation from a given strain increment and actual state (kept within
the integration point) is done at the cross section and material model levels:

.. code-block:: cpp
   :linenos:
    
    void
    StructuralElement :: computeStressVector (FloatArray& answer, 
                        GaussPoint* gp, TimeStep* stepN)
    // Computes the vector containing the stresses 
    // at the Gauss point gp of the receiver, at time step stepN. 
    // The nature of these stresses depends on the element's type.
    {
    FloatArray Epsilon ;
    StructuralCrossSection* cs = (StructuralCrossSection*) 
                                this->giveCrossSection();
    Material *mat = this->giveMaterial();
    
    this->computeStrainVector (Epsilon, gp,stepN) ;
    // ask cross section model for real stresses 
    // for given strain increment 
    cs -> giveRealStresses (answer, ReducedForm, gp, Epsilon, stepN);
    return  ;
    }


For further reference see src/sm/Elements/structuralelement.h
and src/sm/Elements/structuralelement.C files located in your source oofem directory.

Boundary surface loads (`computeBoundarySurfaceLoadVector`) integrate
:math:`N^T f\,dA` over the boundary surface, with the integration rule of the
interpolation, the matrix of `computeSurfaceNMatrix` and the area of
`computeSurfaceVolumeAround`. The vector is assembled with the location array
of the surface nodes, which has all DOFs of the element at each node, so the
default `computeSurfaceNMatrix` has one row per DOF of the surface nodes (the
DOF mask of the element at the first one): u, v, w of solids, w, theta_x,
theta_y of plates, all six DOFs of shells, and the load gives one component
per DOF, in that order (a load with another number of components stops with an
error, as does a surface whose nodes have different DOFs, e.g. of mixed
elements). An element whose unknowns are not interpolated by the shape
functions of the surface, or that interpolates them otherwise, overrides it
(CCTPlate, QDKTPlate, MITC4Shell, the subsoil elements). The default area comes
from the Jacobian of the surface of the interpolation; a shell or membrane in
3D with a 2D interpolation, which uses the global x and y coordinates, would
get the projected area, so these elements return the area in their own plane,
without the thickness (`computeSurfaceVolumeAround`). The components of a load for the DOFs of a node come from
`giveLoadComponentsForDofs` (in the order of the DOFs, missing ones zero, or by
the DOF ids of the load's dofs); `computeBodyLoadComponents` gives them for the
body loads (DeadWeight) of an element. A load in the local
coordinate system (cstype 1) is rotated by `computeLoadLSToLRotationMatrix` to
the system of the load vector components; for the shells and membranes in 3D,
whose load vector has global components, that is the rotation from the element
axes to the global axes (`giveElementToGlobalLoadRotation`). A load defined in
global coordinates (FT_Global) is evaluated at the point of the integration
point, which for a 2D interpolation is computed from the coordinates of the
surface nodes in 3D (the boundary mapping of a 2D interpolation is that of an
edge, in x and y).

Material orientation
--------------------
With the element flag ``matcs`` the material is evaluated in material axes
given by the element, so that orthotropic and other anisotropic materials
follow the element. The element computes its strains in its element axes;
the strain passed to the material is rotated to the material axes on the
path material axes -> global axes -> element axes, and the stress and the
stiffness the material returns are rotated back. The services live in
`StructuralElement`:

- `giveMaterialAxesAt(gp)`: the material axes as the columns of a 3x3
  matrix in global components. By default the axes of the element's
  ``lcs`` record; `Structural2DElement` and `Structural3DElement` take an
  orientation of the element without it.
- `giveElementAxesAt(E, gp)`: the axes in which the element computes its
  strains, as the rows of a 3x3 matrix in global components; false (the
  default) when they are the global axes, as for continuum elements.
  Elements whose strains are local (the plane stress elements in 3D
  space: `LinQuad3DPlaneStress`, `TrPlaneStrRot3d`,
  `TrPlanestressRotAllman3d`) override it with their local system;
  `Structural2DElement::giveMaterialAxesAt` then projects the ``lcs`` x
  axis to the element plane (or takes the local x axis of the element).
- `giveMaterialRotationAt(Q, gp)`: Q = E M, the columns are the material
  axes in element components.
- `giveStrainTransformationToMaterialAxesAt(T, gp)`: the transformation of
  the strain vector of the material mode of gp, strain_m = T strain_e
  (engineering shear strains). As the strain energy is invariant, the
  stress and the stiffness go back by stress_e = T^T stress_m and
  D_e = T^T D_m T. Supported modes: ``_3dMat``, ``_PlaneStrain``,
  ``_PlaneStress``, ``_PlaneStressRot`` (the 2D modes need a rotation about
  the z axis; the drilling component of ``_PlaneStressRot`` is invariant).
- `giveStatusStressVector(answer, gp)`: the stress of the status (kept in
  the material axes) rotated back to the element axes, for the internal
  forces from the last state (``useUpdatedGpRecord``, the reactions).
- `giveStatusStrainVector(answer, gp)`: the strain of the status rotated
  back to the element axes, for outputs in element (or global) axes, as
  the shell tensors of the elements in 3D space.
- `giveStrainInMaterialAxes(answer, strain, gp)`: the strain in the
  material axes for the services that pass a strain to the material
  outside `computeStressVector` (the update before the nonlocal average).
- `giveLocalCoordinateSystemOfMaterialStrain(answer)`: the coordinate
  system of the strain the material gets, for the materials that orient
  themselves by the element coordinate system
  (`OrthotropicLinearElasticMaterial`, `CompoDamageMat`): none with
  ``matcs`` (the strain comes in the material axes, so the material does
  not rotate again and its own orientation is relative to the material
  axes), otherwise `giveLocalCoordinateSystem`.
- `checkMaterialOrientation()`: evaluates the rotation at the first
  integration point in `postInitialize`, so that an invalid orientation
  stops at the input.

An element family supports ``matcs`` by returning true from
`supportsMaterialOrientation` and by evaluating its material through T in
`computeStressVector` and `computeConstitutiveMatrixAt` (see
`PlaneStressElement`, `PlaneStrainElement`, `AxisymElement`,
`Structural3DElement`), and in any other place where it calls the material.
The other elements refuse ``matcs`` at the input. A material orientation at
large deformations (``nlgeo``) is refused, as the first Piola-Kirchhoff
stress is not rotated.

Large rotations without the deformation gradient
------------------------------------------------
With ``nlgeo 1`` an `NLStructuralElement` normally works with the deformation
gradient F and the first Piola-Kirchhoff stress P, and the statuses of its
integration points (`StructuralMaterialStatus`) store and print F and P. An
element with its own kinematics of large rotations and small strains, such as
the corotational beam `LIBeam2dNL`, computes the strains and stresses of its
corotated frame instead: it overrides
`NLStructuralElement::usesDeformationGradient` to return false (the default
is ``nlGeometry == 1``), so that the statuses keep and print its strains and
stresses, and it overrides `giveInternalForcesVector`,
`computeStiffnessMatrix`, `computeStrainVector` and `updateInternalState`
for ``nlgeo 1`` (the defaults would evaluate the deformation gradient).

Frames of integration point values
----------------------------------
`Element::giveIPValue` gives an integration point value in the frame of the
material status: the material axes with ``matcs``, otherwise the element
axes (the global axes for continua, the local axes for the plane stress
elements in 3D space). `Element::giveIPValueInFrame(answer, gp, type,
tStep, frame)` gives it in one of the frames `IPValueFrame::Global`,
`IPValueFrame::Element` and `IPValueFrame::Material` (numbered 0, 1, 2);
`giveGlobalIPValue` is the global case. The default of `Element` returns the
value of `giveIPValue` unchanged, as the element does not know the frames of
its values. `StructuralElement` rotates the value when the element knows its
frames (`hasIPValueFrames`, true for `Structural2DElement` and
`Structural3DElement`):

- `giveIPValueRotationAt(R, gp, frame)`: the columns of R are the axes of
  the frame of the status in the components of the requested frame, M (the
  material axes) or E M for the global and element frames with ``matcs``,
  E^T for the global frame without it; false if the frames coincide.
- `giveIPValueRotationType(type)`: the tensors of the material status by
  their value type (``ISVT_TENSOR_S3`` as R t R^T, ``ISVT_TENSOR_S3E`` with
  the engineering shear components halved and doubled back), the crack and
  principal stress directions as vectors (a direction (x, y) of a 2D
  material mode becomes (x, y, 0) in the global and element frames), and
  nothing else: scalars, invariants (principal values), the tensors in
  their own frames (cylindrical, shell and moment tensors, principal damage
  values), the damage tensors and ``IST_CrackDirs`` (materials store other
  data in them or use other layouts). An element that computes a value of a
  rotated type itself in another frame overrides it.

The shell force and strain tensors of the plane stress elements in 3D space
are computed by the elements in global components; they are not rotated, so
all three frames give the global values. The plane stress strain of the
material status has a zero thickness component (``StructuralMaterial``
reports zz = 0 for ``_PlaneStress``), so the global strain of a plane stress
element in a tilted plane holds the membrane strain only, without the
thickness strain of a material with a Poisson effect.

Shells, plates, beams and the other elements that do not override
`hasIPValueFrames` return their values unchanged in every frame. The
errorcheck rule ``#ELEMENTFRAME`` checks values in a frame.

`Element::giveIPValueFrameAxesAt(axes, gp, frame)` gives the axes of a frame
(rows, global components); false if the element does not know them. The
export modules use it to check that the element and material frames of a
region have the same axes (`ExportModule::giveRegionFrame`, the frame of a
region from the keywords ``ipcs`` and ``regionipcs``).
`Element::giveMaterialOrientationAxesAt(axes, gp)` gives the material axes of
a material orientation of the element (``matcs`` of `StructuralElement`),
exported as ``IST_MaterialOrientation_x``, ``_y``, ``_z``.

The nodal recovery models take the integration point values in the frame set
by `NodalRecoveryModel::setRecoveryFrame` (by default the frame of the
material status): `ZZNodalRecoveryModelInterface::ZZNodalRecoveryMI_computeNValProduct`,
the SPR fit and `NodalAveragingRecoveryModelInterface::NodalAveragingRecoveryMI_computeNodalValue`
get the frame and pass it to `giveIPValueInFrame`, so that an element
implementing the nodal averaging interface takes its integration point values
in the given frame before it extrapolates them to the nodes.
`NodalAveragingRecoveryModel` asks a continuum element without that interface
(the natural coordinates of its integration points span the space of its
interpolation, `FEInterpolation::giveNsd`, and of the domain) for the linear
least squares fit of its integration point values (in the same frame) in its
natural coordinates (`NodalAveragingRecoveryModel::fitIPValues`), evaluated at
the natural coordinates of each node (`FEInterpolation::global2local`,
`evaluateFitAtNode`); the average if the points do not determine a linear
function or global2local cannot give the coordinates. Beams, shells, interface
and contact elements without the interface stay ignored (their nodes lie
outside the space of their natural coordinates). A continuum element needs the
interface only for another extrapolation.

`SPRNodalRecoveryModel` uses the elements with `SPRNodalRecoveryModelInterface`:
the element names its patch assembly points (corner nodes), the nodes the patch
of each one determines, its number of integration points and the patch
polynomial (`SPRPatchType`). The 8- and 9-node quadrilaterals derive from
`SPRQuadraticQuadInterface` (corners as assembly points, the patch of a corner
determining the corner, the midpoints of its two edges and the center node,
quadratic polynomial). `computePatch` fits the polynomial in the principal
axes of the integration points of the patch (relative to their center), each
scaled by the extent of the points along it (the bases of all patch types are
complete polynomials, so the space of the fit does not change); an axis along
which the points extend less than 1e-8 of the largest extent (flat shell
patches in the 3D linear polynomial, collinear points) gets the coordinate zero
and its terms get zero coefficients, so that rounding noise is not scaled up
and the fit is that of the plane (line). It then scales the
least squares matrix by its diagonal and rejects a patch with a pivot below
1e-10: then thin and rotated patches are as well conditioned as square ones,
while points that do not determine the polynomial give pivots at rounding
level. `recoverValues` fits all patches first and drops the rejected ones that
have enough values from the assembly points, so that `initPatch` hands their
nodes to the neighbouring patches as it does for boundary nodes; a patch with
too few values stays an assembly point that determines nothing.

Transport elements
------------------
`TransportElement` (src/tm/Elements/transportelement.h) evaluates the elements of the transport problems from their
interpolation (`giveInterpolation`) and the volume of their integration points (`computeVolumeAround`). For an element
with one unknown per node (heat or mass transfer, not the coupled heat and mass transfer) and an interpolation, two
loops avoid the general matrices and the heap temporaries:

- the internal forces (`computeScalarInternalForcesVector`) sum the field N.u, its gradient and B^T q directly from the
  shape functions and their derivatives, in the order of the products of the general loop
  (`computeGeneralInternalForcesVector`, used otherwise), so the result is the same; Debug builds check it in every
  call. The volume of an integration point is taken from the determinant of the Jacobian that `evaldNdx` returns,
  through `computeVolumeAroundFromJacobian(gp, detJ)`: it must give `computeVolumeAround(gp)`; the default calls it
  (another Jacobian), the elements whose interpolation returns the same determinant in both override it.
- the capacity terms C v (`computeScalarInertiaForcesVector`) are summed over the integration points as
  N^T (c N.v) dV, without the capacity matrix; they equal the product with the matrix up to rounding (checked in Debug
  builds).

An element with an interpolation that changes the N or B matrices (`computeNmatrixAt`, `computeBmatrixAt`) or gives its
own capacity matrix (`computeCapacityMatrix`) must therefore override `computeInternalForcesVector` or
`computeInertiaForcesVector` too. The lattice transport elements have no interpolation and use their own matrices.

The elements with a fixed size interpolation go one step further: `giveScalarLoop` returns their fixed size loops
(`TransportScalarLoop`, implemented by `TransportLoopFor<G, Interp, V>` in src/tm/Elements/transportloop.h), which
`TransportElement` then uses for the internal forces, the capacity terms and the conductivity and capacity matrices.
They read the node coordinates once per element, take N and dN/dxi from the static `evalN` and `evaldNdxi` of the
interpolation `Interp`, dN/dx and ``|det J| w`` from the geometry `G` (the same `IsoGeometry3d`, `Tet4Geometry`,
`IsoGeometry2d` and `Tri3Geometry` as the structural elements, src/core/batch/elementgeometry.h), multiply it by the
factor `V` (`TransportVolume`: none in 3D, the thickness of plane elements, the radius of axisymmetric ones) and sum the
terms with `ScalarField<ND, NN>`, in the order of the general loops, so the results are the same; Debug builds compare
N, dN/dx and the volume at every point, and the element vectors and matrices, with the general ones. The loops of
`Brick1_ht`, `QBrick1_ht`, `Tetrah1_ht`, `Wedge_ht`, `QWedge_ht`, `Quad1_ht`, `QQuad1_ht`, `Tr1_ht`,
`QuadAxisym1_ht` and `TrAxisym1_ht` are static objects. A derived element with another volume, other N or B or
material matrices must override `giveScalarLoop` too (e.g. return nullptr to use the general loops), as the
axisymmetric elements do, which derive from the plane ones.

Example: 2D Truss element
--------------------------
In this section, we provide a simple, but complete example of a two-dimensional truss element implementation. 
The element is derived from the `StructuralElement` class and is called `Truss2d`:

.. 
    @startuml
    Abstract class Element
    Abstract class StructuralElement
    class Truss2d

    Element <|- StructuralElement
    StructuralElement <|- Truss2d

    @enduml

.. figure:: figs/truss2dclass.png
    :alt: OOFEM structure of Element-Material frame
    :name: fig-truss2dclass
    :width: 70.0%

The definition of the `Truss2d` class is as follows (see also sm/src/Elements/Bars/Truss2d.h):

.. code-block:: cpp
   :linenos:
 
    class Truss2d : public StructuralElement {
    protected :
        double        length ;
        double        pitch ;
    public :
        Truss2d (int,Domain*) ;    // constructor
        ~Truss2d ()   {}           // empty destructor
        // mass matrix coputations
        void computeLumpedMassMatrix (FloatMatrix& answer, 
                                     TimeStep* tStep) override;
        // general mass service overloaded 
        void computeMassMatrix (FloatMatrix& answer, TimeStep* tStep) override 
            {computeLumpedMassMatrix(answer, tStep);}
        // DOF management
        virtual int            computeNumberOfDofs (EquationID ut) override {return 4;}
        virtual void           giveDofManDofIDMask  (int inode, EquationID, IntArray& ) const override;

        double computeVolumeAround (GaussPoint*) override;
        // definition & identification
        char* giveClassName (char* s) const override
             { return strcpy(s,"Truss2d") ;}
        classType giveClassID () const override { return Truss2dClass; } 

        IRResultType initializeFrom (InputRecord* ir) override;
    protected:
        // computes geometrical matrix 
        void computeBmatrixAt (GaussPoint*, FloatMatrix&, 
                                int=1, int=ALL_STRAINS) override;
        // computes interpolation matrix
        void computeNmatrixAt (GaussPoint*, FloatMatrix&) override;
        // initialize element's integration rules
        void computeGaussPoints () override;
        // transformation from global->local c.s.
        int           computeGtoLRotationMatrix (FloatMatrix&) override;

        double giveLength () ;
        double givePitch () ;
    } ;


The `Truss2d` class declares two attributes, the element `length`` and element `pitch`, defined as angle between global x-axis and element x-axis. They can be computed from coordinates of element nodes, but they are used at different places of implementation and precomputing then can save some proccesing time.
We define the constructor and destructor of the `Truss2d` class. Next we define methods to compute characteristic contributions of the element. 
Note that default implementation of characteristic matrix evaluation (stiffness nad mass matrix) is already provided by parent `StructuralElement` class.
We just need to implement the methods for computing geometrical and interpolation matrices.
However in this case, the mass matrix is going to be computed using the lumped mass matrix method, and we need to overload the default implementation.

We also need to implement the methods for computing the number of element DOFs (`computeNumberOfDofs`), method to return element DOFs for specific node (`giveDofManDofIDMask`). 
Also, the method to evaluate the volume associated to given integration point (`computeVolumeAround`), method to initialize element from input record (`initializeFrom`).
Finally, in the protected section, there is a declaration of methods for computing the geometrical ( `computeBmatrixAt`) and interpolation matrices (`computeNmatrixAt`), 
as well as the method to initialize the element's integration rules (`computeGaussPoints`) and method to compute the element transformation matrix (`computeGtoLRotationMatrix`).
Note than all these methods overload/specialize/define methods declared in the parent `StructuralElement` or `Element` classes.
Finally, we declare two methods to compute the element length and pitch.


The implementation of the `Truss2d` class is as follows (see also sm/src/Elements/Bars/Truss2d.C, but note this implementation supports geometrical nonlinearity and is more general), wih some minor methods ommited for brevity:
We start with the services for computing interpolation and geometrical matrices.
Note that the implementation of the \service{computeNmatrixAt} is not necessary
for the current purpose (it would be required by the default mass matrix computation), but it is added for completeness.
The both methods compute response at a given integration point, which is
passed as a parameter. The \service{computeBmatrixAt} has two additional
parameters which determine the range of strain components for which
response is assembled. This has something to do with support for
reduced/selective integration and is not important in presented case.

The ordering of element unknowns is following: :math:`r_e=\{u1,y1, u2,y2\}^T`, where u1,u2 are displacements in x-direction and y1,y2 are displacements in y-direction and indices indicate element nodes. 
This ordering is defined by element node numbering and element nodal unknowns (determined by `giveDofManDofIDMask` method). The vector of unknowns (and also element code numbers) is appended from nodal contributions.
The element uses linear interpolation functions, so the element shape functions are linear functions of the local coordinate. The element has 2 nodes, so the element has 4 DOFs.
The interpolation functions are defined as follows:

.. math::
    N_1 = \frac{1-\xi}{2}, \quad N_2 = \frac{1+\xi}{2},

and their derivatives:

.. math::
    \frac{\partial N_1}{\partial \xi} = -\frac{1}{2}, \quad \frac{\partial N_2}{\partial \xi} = \frac{1}{2}.

So that the interpolation and geometrical matrices are defined as follows:

.. math::
    \{u,v\}^T = N^e r_e, \ \{\varepsilon\} = B^e r_e^l\\[4mm]
    B^e = \begin{bmatrix} -\frac{1}{L} & 0 & \frac{1}{L} & 0 \end{bmatrix},\\
    \quad N^e = \begin{bmatrix} N_1 & 0 & N_2 & 0 \\ 0 & N_1 & 0 & N_2 \end{bmatrix},

The transformation matrix from unknowns in global coordinate system to element local coordinate system is defined as follows:

.. math::
    \cos\theta = (x_2-x_1)/l,\ \sin\theta = (y_2-y_1)/l,\\[4mm]
    \begin{bmatrix} u_1 \\ v_1 \\ u_2 \\ v_2 \end{bmatrix}^l = \begin{bmatrix} \cos \theta & \sin \theta & 0 & 0 \\ -\sin \theta & \cos \theta & 0 & 0 \\ 0 & 0 & \cos \theta & \sin \theta \\ 0 & 0 & -\sin \theta & \cos \theta \end{bmatrix} \begin{bmatrix} u_1 \\ v_1 \\ u_2 \\ v_2 \end{bmatrix}^g,

where :math:`\theta` is the pitch of the element.



.. note:: Recently, the interpolation classes have been added, that can significantly facilitate the element implementation. They provide shape functions, their derivatives, and transformation Jacobian out of the box. 
 
..

.. code-block:: cpp
   :linenos:

    void
    Truss2d ::   giveDofManDofIDMask  (int inode, EquationID, IntArray& answer) const {
    // returns DofId mask array for inode element node.
    // DofId mask array determines the dof ordering requested from node.
    // DofId mask array contains the DofID constants (defined in cltypes.h)
    // describing physical meaning of particular DOFs.
    //IntArray* answer = new IntArray (2);
    answer.resize (2);

    answer.at(1) = D_u;
    answer.at(2) = D_w;

    return ;
    }

    void
    Truss2d :: computeNmatrixAt (GaussPoint* aGaussPoint, 
                                FloatMatrix& answer) 
    // Returns the displacement interpolation matrix {N} 
    // of the receiver, evaluated at aGaussPoint.
    {
        double       ksi,n1,n2 ;

        ksi = aGaussPoint -> giveCoordinate(1) ;
        n1  = (1. - ksi) * 0.5 ;
        n2  = (1. + ksi) * 0.5 ;

        answer.resize (2,4);
        answer.zero();

        answer.at(1,1) = n1 ;
        answer.at(1,3) = n2 ;
        answer.at(2,2) = n1 ;
        answer.at(2,4) = n2 ;

        return  ;
    }


    void
    Truss2d :: computeBmatrixAt (GaussPoint* aGaussPoint, 
                                FloatMatrix& answer, int li, int ui)
    // 
    // Returns linear part of geometrical 
    // equations of the receiver at gp.
    // Returns the linear part of the B matrix
    //
    {
    double coeff,l;

    answer.resize(1,4);
    l = this->giveLength();
    coeff = 1.0/l;

    answer.at(1,1) =-coeff;
    answer.at(1,2) = 0.0;
    answer.at(1,3) = coeff;
    answer.at(1,4) = 0.0;

    return;
    
Next, the following two functions compute the basic geometric
characteristics of a bar element - its length and pitch, defined as the
angle between global x-axis and the local element x-axis (oriented
from node1 to node2).

.. code-block:: cpp
   :linenos:

    double  Truss2d :: giveLength ()
    // Returns the length of the receiver.
    {
        double dx,dz ;
        Node   *nodeA,*nodeB ;

        if (length == 0.) {
        nodeA = this->giveNode(1) ;
        nodeB = this->giveNode(2) ;
        dx    = nodeB->giveCoordinate(1)-nodeA->giveCoordinate(1);
        dz    = nodeB->giveCoordinate(3)-nodeA->giveCoordinate(3);
        length= sqrt(dx*dx + dz*dz) ;}

        return length ;
    }


    double  Truss2d :: givePitch ()
    // Returns the pitch of the receiver.
    {
        double xA,xB,zA,zB ;
        Node   *nodeA,*nodeB ;

        if (pitch == 10.) {  // 10. : dummy initialization value
        nodeA  = this -> giveNode(1) ;
        nodeB  = this -> giveNode(2) ;
        xA     = nodeA->giveCoordinate(1) ;
        xB     = nodeB->giveCoordinate(1) ;
        zA     = nodeA->giveCoordinate(3) ;
        zB     = nodeB->giveCoordinate(3) ;
        pitch  = atan2(zB-zA,xB-xA) ;}

        return pitch ;
    }


When an element is created, the default
constructor is called. To initialize the element, according to its
record in the input file, the `initializeFrom` is
immediately called after element creation. The element implementation
should first call the parent implementation to ensure that attributes
declared at parent level are initialized properly. 
Then the element has to
initialize attributes declared by itself and also to set up its
integration rules. In our example, special method
`computeGaussPoints` is called to
initialize integration rules.
in this case, only one integration rule is created. It is of type 
`GaussIntegrationRule`, indicating that the Gaussian  integration
is used. Once integration rule is created, its integration points are 
created to represent line integral, with 1 integration
point. Integration points will be associated to element under
consideration and will have 1D material mode (which determines the type of
material model response):

.. code-block:: cpp
   :linenos:

    IRResultType
    Truss2d :: initializeFrom (InputRecord* ir)
    {
        this->NLStructuralElement :: initializeFrom (ir);
        this -> computeGaussPoints();
        return IRRT_OK;
    }

    void  Truss2d :: computeGaussPoints ()
        // Sets up the array of Gauss Points of the receiver.
    {

    numberOfIntegrationRules = 1 ;
    integrationRulesArray = new IntegrationRule*;
    integrationRulesArray[0] = new GaussIntegrationRule (1,domain, 1, 2);
    integrationRulesArray[0]->
        setUpIntegrationPoints (_Line, 1, this, _1dMat);

    }

Next, we present method calculating lumped mass matrix:

.. code-block:: cpp
   :linenos:

    void
    Truss2d :: computeLumpedMassMatrix (FloatMatrix& answer, TimeStep* tStep)
        // Returns the lumped mass matrix of the receiver. This expression is
        // valid in both local and global axes.
    {
        Material* mat ;
        double    halfMass ;

        mat        = this -> giveMaterial() ;
        halfMass   = mat->give('d') * 
                    this->giveCrossSection()->give('A') * 
                    this->giveLength() / 2.;

        answer.resize (4,4) ; answer.zero();
        answer . at(1,1) = halfMass ;
        answer . at(2,2) = halfMass ;
        answer . at(3,3) = halfMass ;
        answer . at(4,4) = halfMass ;

        if (this->updateRotationMatrix()) 
        answer.rotatedWith(*this->rotationMatrix) ;
        return  ;
    }

Finally, the following method computes the part of the element transformation
matrix, corresponding to transformation between global  and element
local coordinate systems. This method is called from
the `updateRotationMatrix` service, implemented at
the `StructuralElement` level, which computes the element
transformation matrix, taking into account further transformations
(nodal coordinate system, for example). 

.. code-block:: cpp
   :linenos:

    int
    Truss2d ::  computeGtoLRotationMatrix (FloatMatrix& rotationMatrix) 
    // computes the rotation matrix of the receiver.
    // r(local) = T * r(global)
    {
    double sine,cosine ;

    sine           = sin (this->givePitch()) ;
    cosine         = cos (pitch) ;

    rotationMatrix.resize(4,4);
    rotationMatrix . at(1,1) =  cosine ;
    rotationMatrix . at(1,2) =  sine   ;
    rotationMatrix . at(2,1) = -sine   ;
    rotationMatrix . at(2,2) =  cosine ;
    rotationMatrix . at(3,3) =  cosine ;
    rotationMatrix . at(3,4) =  sine   ;
    rotationMatrix . at(4,3) = -sine   ;
    rotationMatrix . at(4,4) =  cosine ;

    return 1 ;
    }

 
