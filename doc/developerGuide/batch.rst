Batched element path
====================

The batched element path evaluates groups of identical elements together, from
flat arrays, instead of element by element through the object oriented
interfaces (element, cross section, material, status). It is used for the
quantities that dominate nonlinear analyses: the internal forces, the tangent
stiffness matrix and the update of the integration point state, and for the
transport elements also the capacity terms, the lumped capacity and the
effective matrix of the transient problems (see `Batch operations`_).
Everything else (loads, output, context files, error estimators) stays on the
object oriented path, and elements the batches do not support are evaluated as
before. It is on by default for the elements it supports; the engineering
model keywords ``batched`` (``batched 0`` turns it off), ``batchsets`` and
``batchgeometry`` control it (see the input manual).

The sources are in ``src/core/batch`` (the framework), ``src/sm/Batch`` (the
kernels of structural elements and materials) and ``src/tm/Batch`` (the
kernels of transport elements and materials, see `Transport elements`_).

Structure
---------

A batch combines two independent halves, the *kernels*:

- An **element kernel** (``ElementKernel``, ``src/core/batch/batchkernels.h``)
  implements the kinematics of one element type with its integration rule.
  It reports the gradient measure it produces at the integration points
  (``GradientMeasure``: ``SmallStrain3d`` with 6 components, ``PlaneStress``
  with 3, ``PlaneStrain`` with 4; for a scalar field ``ScalarField3d`` with 4,
  the gradient and the field, and ``ScalarField2d`` with 3), the
  number of integration points, the number of element dofs and the size of
  its geometry data. It computes the geometry data of an element (e.g. the
  inverse Jacobian and ``dV`` at the integration points, from which ``dN/dx``
  is formed where it is used; the batch stores them with ``batchgeometry 1``),
  the gradients from the
  element unknowns, the element forces from the stresses and the element
  stiffness from the material stiffness at the integration points.
- A **material kernel** (``MaterialKernel``) implements the constitutive
  update of one material at arrays of integration points. It reports the
  gradient measure it accepts and the layout of its integration point state:
  the size of the committed and of the temp state and the variables of the
  temp state (``BatchVariable``: name, ``InternalStateType``, size,
  offset). It computes the stresses and the temp state from the gradients and
  the committed state (``integrate``), and the material stiffness
  (``computeStiffness``).

Each kernel is written once. The ``BatchManager`` combines an element kernel
with any material kernel of the same gradient measure, so a new material
kernel works with all element kernels of its measure, and the reverse,
without code for the combination. A material without a kernel of its own, or
whose kernel refuses an element, is evaluated by the generic material kernel
of the gradient measure, which calls the object oriented material at the
integration points (see `The object oriented material kernel`_).

``ElementBatch`` is the generic driver of one batch (one element kernel, one
material kernel, its elements). It keeps the integration point state in two
flat arrays (committed and temp), evaluates the elements in groups of
``BatchLanes`` (4), passing flat arrays between the kernels::

    element kernel:  geometry data, element unknowns -> gradients at the IPs
    material kernel: gradients, committed state -> stresses, temp state;
                     temp state -> material stiffness at the IPs
    element kernel:  stresses -> element forces; material stiffness -> element stiffness

The element unknowns are read directly from the vector of the free unknowns
of the engineering model (``EngngModel::giveFreeUnknownVector``, implemented by
``LinearStatic`` and ``NonLinearStatic``, and by ``TransientTransport`` for the
total values, the values at the intermediate time and the velocities, which it
builds from its field once for every change of the field, in parallel before
the assembly) through a gather map (the index of each free DOF of each
element, rebuilt when the equation numbering changes); prescribed DOFs are
asked for their values as ``MasterDof::giveUnknown`` asks for them (from the
boundary condition with the classic DOF handling, from the engineering model
with the new one, ``EngngModel::newDofHandling``). The value mode is that of
the element kernel (``ElementKernel::giveUnknownMode``: ``VM_Total``, for the
transport elements ``VM_TotalIntrinsic``), ``VM_Velocity`` for the capacity
terms. The vector is asked for once per evaluation, by one thread. Elements
with nodal coordinate systems or DOFs other than ``MasterDof``, models without
the vector and, with the classic DOF handling, the step of the initial
conditions use ``Element::computeVectorOf``; the values are the same (Debug
builds check it).
The batch scatters the element vectors and matrices with the location arrays the
elements keep (``Element::giveCachedLocationArray``). For ``CompCol`` and
``SymCompCol`` matrices the batch keeps a scatter map (the position of each
element matrix entry in the value array, rebuilt when the sparsity pattern
changes, ``CompCol::giveStructureStamp``, or the equation numbering), so the
element matrices are added without searching the columns, with the same sums
as ``SparseMtrx::assemble``. Internal forces are
added by an orphaned static loop inside the parallel region of
``EngngModel::assembleVectorFromElements`` (into the thread's private
vector); stiffness matrices follow the parallelization of the object oriented
path (``EngngModel::useColoredAssembly``: by element colours without a lock,
or the element matrices in parallel with the scatter in a critical section).

The arrays of a group interleave the elements, one per *lane*: value ``k``
of lane ``l`` is at ``[k * BatchLanes + l]``, so they are arrays of the number
type ``Lanes<BatchLanes>`` (``src/core/batch/lanes.h``), which holds the values
of the lanes and has the arithmetic of ``double`` lane by lane (with GCC and
Clang a vector extension type: every operation is a vector operation across
the elements, SIMD). The layout is also the one a GPU implementation needs. The lanes of the last group past the last
element repeat it and are not assembled; the integration point state and the
stored geometry are kept in the layout of the groups. The hot loops of a
kernel are marked ``OOFEM_BATCH_CLONES``: with GCC or Clang on x86-64 Linux
they are compiled also for AVX2 (without FMA, so the results are the same),
and the version is chosen when the library is loaded.

The ``BatchManager`` (one per ``Domain``, ``Domain::giveBatchManager``) is
built in ``EngngModel::postInitialize``. It offers each candidate element to
the element kernel registered for its class and to the material kernel
registered for its material and the gradient measure of the element kernel,
groups the accepted elements by element class,
material, cross section and number of integration points into batches, and
prints the split with the reasons of the refusals. It is not used in
parallel (MPI) analyses.

Batch operations
----------------

An assembler tells which element contributions the batches can evaluate in its
place (``VectorAssembler::giveBatchOperation``,
``MatrixAssembler::giveBatchOperation``, ``src/core/batch/batchoperation.h``),
for its own class only (``typeid``: a derived assembler may collect other
contributions):

- ``BO_InternalForces``: ``InternalForceAssembler``;
- ``BO_Tangent``: ``TangentAssembler``, with its response mode;
- ``BO_InertiaForces``: ``InertiaForceAssembler``, the mass (capacity) terms
  ``M v`` from the velocities;
- ``BO_LumpedMass``: ``LumpedMassVectorAssembler``, the row sums of ``M``;
- ``BO_EffectiveTangent``: ``EffectiveTangentAssembler``, ``k K + m M``
  with ``M`` lumped or not, with the steps of the assembler (``K_ij k + m
  M_ij``; the lumped ``M`` with the row sums, summed from zero, on the
  diagonal); also ``MidpointLhsAssembler`` (``alpha K + C/dt``, see
  `Transport elements`_). ``MatrixAssembler::giveBatchOperation`` takes the
  time step of the assembly, from which such coefficients come.
- ``BO_MatrixProduct``: the products of the element matrices with element
  vectors that an assembler describes by ``VectorAssembler::giveBatchProduct``
  (``BatchProductOperation``): ``sign (E_1 x_1 + E_2 x_2)``, each ``E = k K +
  m M`` (``M`` lumped or not) and each ``x = (a1 x1 + a2 x2) b`` from the
  unknowns ``x1``, ``x2`` of a value mode at a step. The entries, the vectors
  and the sums are formed in the order of the ``FloatMatrix`` and
  ``FloatArray`` operations of the assembler's ``vectorFromElement``
  (``times``, ``add``, ``beProductOf``), so its element vectors are the same
  (bitwise when the compiler does not contract the products and sums into
  fused multiply-adds differently in the two, as for ``BO_EffectiveTangent``).
- ``BO_SourceTangent``: ``IntSourceLHSAssembler`` of the transport models,
  the matrix ``N^T (ds/du) N dV`` of an internal source ``s(u)`` (see
  `Transport elements`_).
- ``BO_FieldState``: not an assembler operation: the field values at the
  integration points from the element unknowns
  (``ElementKernel::computeFieldValues``) given to the material statuses
  (``MaterialKernel::updateFieldStates``), as ``Element::updateInternalState``
  does; called by the engineering model through
  ``BatchManager::updateFieldStates``.

A batch evaluates an operation only if both of its kernels support it
(``ElementKernel::supports``, ``MaterialKernel::supports``; by default the
internal forces and the stiffness). For the others its elements are evaluated
by the object oriented path (``BatchManager::isBatched(number, op)``), so a
structural batch leaves the mass matrices and inertia forces of its elements
to them. The mass operations take the mass density (capacity) at the
integration points from the material kernel (``MaterialKernel::computeMass``)
and the element mass terms and matrix from the element kernel
(``ElementKernel::computeMassTerms``, ``computeMassMatrix``). Only the
evaluation of the internal forces updates the temp state of a batch.

Writing a kernel
----------------

An element kernel is registered for the class name of the element it
evaluates (as returned by ``giveClassName``), a material kernel for the class
name of the material and a gradient measure: under
``giveMaterialKernelKey(className, measure)``, which is the class name for
``SmallStrain3d`` and ``"<class name>:<measure name>"`` for the other
measures. A material has one kernel class per measure it supports:

.. code-block:: cpp

    REGISTER_ElementKernel(LSpaceKernel, "LSpace")
    REGISTER_MaterialKernel(IsotropicLinearElasticKernel, "IsotropicLinearElasticMaterial")
    REGISTER_MaterialKernel(IsotropicLinearElasticPlaneStressKernel,
                            giveMaterialKernelKey("IsotropicLinearElasticMaterial", GradientMeasure::PlaneStress).c_str() )

(``src/sm/Batch/solid3dkernels.C``, ``solid2dkernels.C``,
``src/sm/Batch/isolekernel.C``, ``src/sm/Batch/misesmatkernel.C``, which serve
as examples; ``IsotropicLinearElasticKernelFor<M>`` is one class template for
the three measures). The element kernels of the 3D solid elements are instances
of one class template, ``Solid3dKernel<Elem, Interp, G, NIP>``
(``src/sm/Batch/solid3dkernel.h``): the element class, its interpolation (for
``dN/dxi`` at the integration points), its geometry (see below) and the number
of integration points. An element type with these gets a batch kernel by a
class with its name and the registration, e.g.

.. code-block:: cpp

    class QSpaceKernel : public Solid3dKernel< QSpace, FEI3dHexaQuad, IsoGeometry3d< 20 >, 27 >
    {
    public:
        QSpaceKernel() : Solid3dKernel("QSpace") { }
    };
    REGISTER_ElementKernel(QSpaceKernel, "QSpace")

The plane stress, plane strain and axisymmetric elements have the 2D
counterpart, ``Solid2dKernel<Elem, Interp, G, NS, NIP, ReducedShear>``
(``src/sm/Batch/solid2dkernel.h``, instances in ``solid2dkernels.C``), with
the gradient measure ``PlaneStress`` (``NS = 3``), ``PlaneStrain``
(``NS = 4``: the strain ``zz`` is zero, the material gives the stress ``zz``)
or ``SmallStrain3d`` (``NS = 6``, axisymmetry with ``G = AxiGeometry2d<P>``:
the strains are in the 3D order, so all 3D material kernels apply, e.g.
``MisesMatKernel``; the geometry data hold the radius, the hoop row is
``N / r``).
The ``dV`` of its geometry data includes the thickness at the integration
points (read once, ``CrossSection::give(CS_Thickness, gp)``; in
axisymmetry the radius instead), and with ``ReducedShear`` (``PlaneStress2d``;
``L4Axisymm``, ``Q4Axisymm`` for the hoop and shear rows) the geometry data
include the element center, from which these rows of ``B`` take their
values.

In plane strain the object oriented ``IsoLE`` evaluates its 3D model
(``StructuralMaterial::giveRealStressVector_PlaneStrain``) and keeps the 3D
strain and stress in the status; its plane strain kernel does the same (the 3D
product with the strains ``yz``, ``xz`` zero, a temp state of 6 strain and 6
stress values) and returns the components ``xx``, ``yy``, ``zz``, ``xy``.
``MisesMat`` has no plane strain kernel: in plane strain it is evaluated by the
object oriented material kernel (its plane strain path is the 3D one).

The kinematics of an element kernel are not written for the batch: they are
the point-wise formulas, templates on the number type ``R``, split into the
*geometry* of the interpolation (``src/core/batch/elementgeometry.h``, shared by
the modules) and the *kinematics* of the element family
(``src/sm/Elements/elementtraits.h``):

- a geometry (``IsoGeometry3d<NN>`` for isoparametric interpolations,
  ``Tet4Geometry`` for the closed form of ``FEI3dTetLin``) gives the geometry
  data at an integration point, ``dN/dx`` and ``dV``, with exactly the
  arithmetic of the fixed size interpolation kernel;
- a family (``Solid3d<NN>``) gives the strains, the forces and the stiffness
  (by node blocks, using the structure of ``B``) from ``dN/dx``; at large
  deformations (total Lagrangian) the deformation gradient ``F = I + BH u``,
  the forces ``BH^T P dV`` and the stiffness ``BH^T (dP/dF) BH dV``
  (``defGrad``, ``addForcesF``, ``stiffnessF``, by node blocks using the
  structure of ``BH``: the dof ``i`` of a node enters the row of
  ``du_i/dx_j`` for each derivative ``j``; ``tests/unit/test_solid3dfinite.C``).

``R = double`` evaluates one element, ``R = Lanes<W>`` the elements of a group
with the same operations in each lane, so both give the same results
(``tests/unit/test_lanes.C``, ``tests/unit/test_lanes2d.C``,
``tests/unit/test_lanes_axi.C``). Two drivers
instantiate them:

- the object oriented loop ``Solid3dLoop<G>``
  (``src/sm/Elements/solid3dloop.h``) with ``double``: the internal forces,
  stiffness and internal state update, at small strains (with material
  orientation, any number of integration points up to 64, any material
  through the cross section). ``Structural3DElement`` uses it for an element
  that returns its loop from ``giveSmallStrainLoop`` (a static
  ``Solid3dLoopFor<G, Interp>``: ``LSpace``, ``LTRSpace``, ``QSpace``,
  ``QTRSpace``, ``LWedge``, ``QWedge``), at small strains with one integration
  rule (the stiffness not in the AL formulation, whose generic loop adds the
  initial stress matrix; an inactive element gives zero internal forces, as in
  the generic loop), and the generic ``NLStructuralElement`` loops otherwise.
  At large deformations (``nlgeo 1``) not in the AL formulation the same
  element uses the ``*F`` functions of the loop: the first Piola-Kirchhoff
  stress and ``dP/dF`` through the cross section (``giveFirstPKStress_3d``,
  ``giveStiffnessMatrix_dPdF_3d``), the first Piola-Kirchhoff stresses of the
  statuses for the updated record, no initial stress matrix, the symmetry of
  the stiffness from ``isCharacteristicMtrxSymmetric`` of the cross section
  (all as the generic loop); the updated Lagrangian formulation (Cauchy stress, ``dC/de``, the
  initial stress matrix) stays on the generic loops, and the batched path is
  small strain only;
- its 2D counterpart ``Solid2dLoop<G, NS>`` (``src/sm/Elements/solid2dloop.h``),
  used by ``Structural2DElement`` in the same way for the plane stress
  elements (``Solid2dLoopFor<G, 3, Interp>``: ``PlaneStress2d``,
  ``TrPlaneStress2d``, ``QPlaneStress2d``, ``QTrPlaneStress2d``,
  ``Q9PlaneStress2d``) and the plane strain elements
  (``Solid2dLoopFor<G, 4, Interp>``: ``Quad1PlaneStrain``, ``TrPlaneStrain``,
  ``QPlaneStrain``, ``QTrPlaneStrain``; the strain ``zz`` is zero, the
  material gives the stress ``zz``); ``PlaneStress2d`` integrates the shear
  term reduced (the shear row of ``B`` at the element center), which the loop
  takes as ``dN/dx`` evaluated once at the center (``ReducedShear``), as
  ``Quad1PlaneStrain`` built with ``Quad1PlaneStrain_reducedShearIntegration``
  (off by default; with ``Quad1PlaneStrain_reducedVolumetricIntegration`` it
  has no loop); and the axisymmetric elements
  (``Solid2dLoopFor<AxiGeometry2d<P>, 6, Interp>``: ``Axisymm3d``,
  ``L4Axisymm``, ``Q4Axisymm``), whose geometry ``AxiGeometry2d<P>`` wraps that
  of the plane interpolation ``P``: the shape data at a point have the shape
  functions ``N`` as a third row, from which the radius ``r = sum N_a x_a`` is
  formed, ``dV = |det J| r w`` (as the ``Axi`` interpolations, no ``2 pi``) and
  ``dN/dx`` gets the hoop row ``N / r``; the kinematics ``Axisym2d<NN>`` give 6
  strains in the 3D order (``rr``, ``zz``, hoop, 0, 0, ``rz``), so the material
  is evaluated in its 3D mode. ``L4Axisymm`` integrates the hoop and shear
  terms reduced, and so does ``Q4Axisymm`` with ``NIPfish`` 1 (its kernel is
  the variant with all rows at the points, the default ``NIPfish`` 4): the loop takes these rows
  at the element center (``ReducedShear``); a loop reports its variant
  (``Solid2dSmallStrainLoop::hasReducedShear``), and an element kernel
  refuses an element whose loop is the other variant. At large deformations
  (``nlgeo 1``, not AL) the 2D elements use the ``*F`` functions as in 3D with
  the kinematics ``Solid2dFinite<NN, NS>`` (``F`` with 4 components in plane
  stress, 5 in plane strain with ``F33 = 1``, 9 in axisymmetry with the hoop
  stretch ``1 + u / r``; the first Piola-Kirchhoff stress and ``dP/dF`` of the
  material mode through the cross section;
  ``tests/unit/test_solid2dfinite.C``). The rows of ``BH`` follow the element's
  ``computeBHmatrixAt``: ``PlaneStress2d`` takes ``du/dy`` and ``dv/dx`` at the
  center like its ``B``, the reduced integration of the plane strain and
  axisymmetric elements is in ``B`` only (``Solid2dLoop::ReducedBH``);
- the batches ``Solid3dBatch<G, NIP>`` (``src/sm/Batch/solid3dbatch.h``) and
  ``Solid2dBatch<G, NS, NIP, ReducedShear>`` (``src/sm/Batch/solid2dbatch.h``)
  with ``Lanes<BatchLanes>``, called by the element kernels from drivers
  marked ``OOFEM_BATCH_CLONES``.

So the object oriented and the batched evaluation of an element give the same
element vectors and matrices (bitwise), and both differ from the generic loops
only by rounding. The assembled vectors and matrices are bitwise the same on
one thread when the batches add the elements in the order of the object
oriented path (one batch, or the batched elements numbered before the
others); the batches assemble before the other elements, batch by batch, so
at a node shared by elements of different batches, or by batched and other
elements, the sums are otherwise made in another order (rounding). The material stiffness is taken as symmetric by both as the
material says (``Material::isCharacteristicMtrxSymmetric``; a
``SimpleCrossSection`` without its own material number would answer false
whatever the material). Write new kinematics in the same way: only arithmetic
operators and ``fabs`` on ``R``, no branches on values, and the functions
marked ``OOFEM_FORCE_INLINE``, so that they are inlined into the AVX2 drivers.

The rules a kernel has to follow:

- **It computes what the object oriented path computes**, up to rounding. Its
  ``accepts`` method must refuse every element (or material use) where this
  is not the case and give the reason, e.g. derived element classes (check the
  exact type with ``typeid``), nonlinear geometry, material orientation, local
  coordinate systems of the dofs (``Element::giveRotationMatrix``), activity
  time functions, other cross sections or material modes, a casting time, or
  temperature and eigenstrain loads (``hasStressIndependentStrain`` in
  ``src/sm/Batch/smbatchutil.h``). Be conservative: a refused element costs
  only performance.
- Conditions that can change during the analysis are checked in
  ``MaterialKernel::isApplicable``, which is called before each assembly. If
  it returns false, the batched path is switched off for the rest of the
  analysis and all elements are evaluated by the object oriented path. The
  switch-off is a warning if the input gives ``batched``, and an information
  line in the log if the path is on by default (``BatchManager`` argument
  ``requested``).
- The integration points are numbered as in the element's default
  integration rule; the integration point coordinates and weights are taken
  from it.
- The kernels are ``const`` in the evaluation and are called by several
  threads at the same time: no state outside the arrays passed to them.
  Scratch arrays are local or ``thread_local``; a ``thread_local`` array must
  not be live across a material call, since a material may evaluate elements
  itself on the same thread (``StructuralFE2Material`` solves its RVE there,
  whose elements run the same code).
- They evaluate a group of ``BatchLanes`` elements (the material kernel
  blocks of ``BatchLanes`` integration points) with the lanes interleaved.
  Each lane must make exactly the operations of the evaluation of one
  element alone, in the same order (no sums across lanes), so that the
  results do not depend on the group of an element; put the lane loop
  innermost and keep its body free of branches, so that it is vectorized.
  The methods for a single integration point (``pullFromStatus``,
  ``pushToStatus``, ``initTempState``, ``commit``) get its values at a
  stride.
- Elements that the engineering model deactivates
  (``EngngModel::isElementActivated``) are not assembled by the driver: in a
  group with active elements they are evaluated with zero unknowns and their
  temp state is restored afterwards, so the kernel must accept any input in a
  lane (results of such lanes are discarded). The material kernel gets the
  elements of the lanes and which of them are active (``BatchGroupLanes``);
  a kernel that updates the statuses itself must skip the inactive lanes.

Adapting elements
-----------------

An element is adapted to the fixed size evaluation in three layers. The
formulas are written once and evaluated by both drivers, so the object
oriented and the batched results of an element are the same:

.. list-table::
   :header-rows: 1
   :widths: 16 30 27 27

   * - Layer
     - What it is
     - 3D solids at small strains
     - 2D solids (plane stress, plane strain, axisymmetry) at small strains
   * - Formulas
     - Point-wise geometry of the interpolation and kinematics of the element
       family, templates on the number type ``R``
     - ``IsoGeometry3d<NN>``, ``Tet4Geometry``
       (``src/core/batch/elementgeometry.h``), ``Solid3d<NN>``
       (``src/sm/Elements/elementtraits.h``)
     - ``IsoGeometry2d<NN>``, ``Tri3Geometry``, ``Solid2d<NN, NS>`` (NS = 3
       plane stress, 4 plane strain; the geometry includes the thickness in
       ``dV``); ``AxiGeometry2d<P>``, ``Axisym2d<NN>`` (NS = 6)
   * - Object oriented loop
     - Element by element with ``R = double``, chosen by a hook of the family's
       element base class
     - ``Solid3dLoop<G>``, ``Solid3dLoopFor<G, Interp>``
       (``src/sm/Elements/solid3dloop.h``),
       ``Structural3DElement::giveSmallStrainLoop``
     - ``Solid2dLoop<G, NS>``, ``Solid2dLoopFor<G, NS, Interp>``
       (``src/sm/Elements/solid2dloop.h``),
       ``Structural2DElement::giveSmallStrainLoop``
   * - Batch
     - Groups of ``BatchLanes`` elements with ``R = Lanes<BatchLanes>``, an
       element kernel registered for the element class
     - ``Solid3dBatch<G, NIP>``, ``Solid3dKernel<Elem, Interp, G, NIP>``
       (``src/sm/Batch/solid3dbatch.h``, ``solid3dkernel.h``,
       ``solid3dkernels.C``)
     - ``Solid2dBatch<G, NS, NIP, ReducedShear>``,
       ``Solid2dKernel<Elem, Interp, G, NS, NIP, ReducedShear>``
       (``src/sm/Batch/solid2dbatch.h``, ``solid2dkernel.h``,
       ``solid2dkernels.C``)

An element of a family that has all three layers needs only a few lines
(case A). A new family needs the three layers first (case B); its elements
are then adapted as in case A.

Case A: an element of an existing family
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The steps for a 3D solid element at small strains; another family works the
same way with its own names.

1. **Check the prerequisites.** The element derives from
   ``Structural3DElement`` and computes its B matrix and volume as
   ``Structural3DElement`` does (it does not override ``computeBmatrixAt``
   or ``computeVolumeAround``). Its interpolation has a static fixed size
   ``evaldNdxi(const FloatArrayF<3> &)``. Find the geometry that makes the
   same arithmetic as the interpolation's ``evaldNdx``:

   - ``IsoGeometry3d<NN>`` if ``evaldNdx`` is ``evaldNdxi``,
     ``giveJacobianTransposed``, ``det`` and ``dot(inv(jacT), dNduvw)`` (the
     interpolations of ``LSpace``, ``QSpace``, ``QTRSpace``, ``LWedge`` and
     ``QWedge`` are);
   - ``Tet4Geometry`` for the closed form of ``FEI3dTetLin``;
   - otherwise a new geometry, as in step 2 of case B.

   Integration points: the loop takes any rule of up to
   ``Solid3dLoop::NIPMAX`` (64) points; the batch kernel is compiled for one
   number of points, normally that of the element's default rule.

2. **Return the loop from the hook.** Declare the override in the element
   header and return a static loop object for exactly this class. Add the
   conditions of element variants whose B matrix differs (``LSpace`` excludes
   reduced shear integration):

   .. code-block:: cpp

       // qtrspace.h, in the public part of QTRSpace
       const Solid3dSmallStrainLoop *giveSmallStrainLoop() const override;

       // qtrspace.C
       #include "sm/Elements/solid3dloop.h"
       #include <typeinfo>

       const Solid3dSmallStrainLoop *
       QTRSpace :: giveSmallStrainLoop() const
       {
           static const Solid3dLoopFor< IsoGeometry3d< 10 >, FEI3dTetQuad >loop;
           // derived elements may compute B differently: they use the generic loops
           return typeid( * this ) == typeid( QTRSpace ) ? & loop : nullptr;
       }

   ``Structural3DElement`` then evaluates the internal forces, the stiffness
   and the internal state update by the loop at small strains with one
   integration rule (the stiffness not in the AL formulation), and by the
   generic ``NLStructuralElement`` loops otherwise. The function local static is initialized once, thread safely.

3. **Register a batch kernel.** In ``src/sm/Batch/solid3dkernels.C``, a class
   with the element's name and the number of integration points of the
   default rule, and its registration:

   .. code-block:: cpp

       #include "sm/Elements/3D/qtrspace.h"
       #include "fei3dtetquad.h"

       /// QTRSpace: 10-node tetrahedron, 4 integration points.
       class QTRSpaceKernel : public Solid3dKernel< QTRSpace, FEI3dTetQuad, IsoGeometry3d< 10 >, 4 >
       {
       public:
           QTRSpaceKernel() : Solid3dKernel("QTRSpace") { }
       };

       REGISTER_ElementKernel(QTRSpaceKernel, "QTRSpace")

   ``Solid3dKernel::accepts`` refuses what the loop does not cover (it asks
   ``giveSmallStrainLoop``) and what the batch does not support (material
   orientation, other integration rules, local coordinate systems of the
   dofs, activity time functions, the AL formulation); such elements stay on
   the object oriented path, with the reason in the start-up log.

4. **Test.**

   - A regression deck with the element and ``batched 0`` (the batched path
     is the default), the object oriented loop against
     the generic loop: take the reference values from a build without the
     change (all features of the loop: an orthotropic material with and
     without ``matcs``, reactions, which use ``useUpdatedGpRecord``); see
     ``tests/regression/sm/solid3dloop02_oo.in``.
   - A deck with ``batched 1`` and ``IsoLE``, with the reference values of
     ``batched 0``, and two or more elements of the type, so that a group is
     partly filled; see ``tests/regression/sm/batch06.in``. The scatter into
     compressed column matrices is tested by ``batch07.in`` (``SymCompCol``)
     and ``batch08.in`` (``CompCol``), with the IML solver. Since the
     reference values are those of the object oriented path, register also a
     check of the split that the run prints (``oofem_batch_split_ctest`` in
     ``tests/CMakeLists.txt``, test name ``<deck>:split``), so that the deck
     fails if its elements fall back to the object oriented path. A thickness
     or other cross section value that varies over the integration points is
     tested by ``batch20.in`` (``VariableCS``, with ``batchgeometry 1``).
   - In a Debug build, the loop compares ``dN/dx`` and ``dV`` with
     ``computeBmatrixAt`` and ``computeVolumeAround`` at every integration
     point (exactly), so the regression decks also check the choice of the
     geometry.
   - Optionally, bitwise equality of both paths: the same deck with a
     ``json`` export module, ``batched 0`` and ``1`` on one thread, compared
     by ``tools/bench/compare.py results a.jsonl b.jsonl --rtol 0``.

5. **Document** the element in the list of supported elements of
   ``batched`` in ``doc/oofemInput/pages/analysis-index.rst``.

Case B: a new element family
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A family is defined by its unknowns and gradient (e.g. displacements and
small strains in 3D, plane stress, temperature and its gradient), the form
of its B matrix, the material mode it calls and the volume of an integration
point (with a thickness or a radius for 2D families). Its layers follow the
3D solids, file by file.

1. **Kinematics** (``src/sm/Elements/elementtraits.h``, or a header of the
   module): a struct with the sizes as ``static constexpr`` members and
   ``static OOFEM_FORCE_INLINE`` function templates on ``R``, which take
   ``dN/dx`` at an integration point:

   - the gradient from the element unknowns (``B u``);
   - adding ``B^T sigma dV`` to the element vector;
   - the element matrix ``sum B^T D B dV``, best by node blocks summed over
     the integration points (see ``Solid3d::stiffness``), from all
     integration points at once.

   Rules: only ``+ - * /``, ``fabs`` and assignments on ``R`` (``Lanes``
   has no comparisons), no branches on values, sums started from ``0.``
   and always in the same order. Use the structure of B (its zeros), not a
   dense matrix.

2. **Geometry**, if no existing one fits: a struct with ``NN``, ``NGEO``,
   ``typedef double DNdxi[3][NN]`` (or the dimension of the family) and

   - ``geometry(n, w, x, g)``: the geometry data of an integration point
     (``NGEO`` values) from ``dN/dxi``, the weight and the node coordinates;
   - ``dNdx(n, g, d)``: ``dN/dx`` from them;
   - ``dV(g)``: the volume of the integration point.

   Inside these functions, access the values through a named view of the
   array (``Data<R>``, a pointer with accessors such as ``g.invJT(i, j)`` and
   ``g.dV()``; see ``IsoGeometry3d``) rather than by index arithmetic. The
   view compiles to the same code as the indexing (checked by comparing the
   disassembly of the drivers); a struct with the values as members would be
   more natural, but the compiler then generates different code for the
   kernels.

   Write the expressions of the interpolation's fixed size ``evaldNdx``
   literally (the same operations in the same order), so that the results
   are those of the generic loops exactly. A 2D family includes the
   thickness or the radius in ``dV`` (pass it in the geometry data).

3. **Unit test** (``tests/unit/test_lanes.C``): the kinematics and the
   geometry with ``Lanes<4>`` on interleaved arrays give the ``double``
   results lane by lane, exactly, and the geometry is that of the
   interpolation's ``evaldNdx``. The test is built with and without the
   vector extension types of ``Lanes``.

4. **Object oriented loop**, following ``src/sm/Elements/solid3dloop.h``:

   - a struct ``FamilyLoop<G>`` with ``internalForces``, ``stiffness`` and
     ``updateInternalState`` over the default integration rule, with fixed
     size arrays, calling the material through the cross section's fixed
     size methods of the family's material mode, and a Debug check of
     ``dN/dx`` and ``dV`` against the generic B matrix and volume;
   - an abstract interface (as ``Solid3dSmallStrainLoop``) and its
     implementation per geometry and interpolation (as
     ``Solid3dLoopFor<G, Interp>``), declared a friend of the family's
     element base class, so that it can read its protected members (initial
     displacements, material orientation, ``computeBmatrixAt``);
   - with a material orientation (``matcs``) the material is evaluated in
     the material axes and its status keeps the strains and stresses in
     these axes (see the material orientation in the element framework):
     the loop calls the material through the element's
     ``computeStressVector`` and ``computeConstitutiveMatrixAt``, which
     rotate the strain, stress and stiffness, and takes the stress of the
     status (``useUpdatedGpRecord``, the reactions) through
     ``StructuralElement::giveStatusStressVector``, which rotates it back to
     the element axes; the batched path refuses such elements;
   - in the family's element base class: a virtual hook returning
     ``nullptr`` by default, and the overrides of the internal forces,
     stiffness and internal state update that use the loop under its
     conditions and the generic loops otherwise (see
     ``Structural3DElement::giveInternalForcesVector``). Elements derived from
     the base class that override these methods keep their behaviour.

5. **Batch**, following ``src/sm/Batch``:

   - a ``GradientMeasure`` for the family's gradient, with its size in
     ``giveGradientSize`` and its name in ``giveGradientMeasureName``
     (``src/core/batch/batchkernels.h``);
   - a driver ``FamilyBatch<G, NIP>``, which views the interleaved arrays as
     arrays of ``Lanes<BatchLanes>`` (``asLanes``) and calls the kinematics;
   - a kernel template like ``Solid3dKernel`` (``accepts`` with the
     conditions of the loop, ``initialize`` with the node coordinates and the
     integration rule, the drivers marked ``OOFEM_BATCH_CLONES``), and the
     instances and registrations of the family's elements;
   - material kernels for the new gradient measure, registered under
     ``giveMaterialKernelKey(className, measure)``, and the generic kernel of
     the measure (see `The object oriented material kernel`_): a batch is
     built only for an element kernel and a material kernel of the same
     measure.

6. **Engineering model.** A batch replaces only the contributions of
   assemblers that report a ``BatchOperation`` it supports (see
   `Batch operations`_) and is updated by
   ``StructuralEngngModel::updateInternalState``. A family used by other
   engineering models needs the assemblers of these models to report batch
   operations and the models to update and push the batches, as the
   structural ones and ``TransientTransport`` do (see `Transport
   elements`_).

7. **Test and document** as in case A, plus the unit test of step 3; describe
   the family in this guide.

Example: the kinematics of a scalar field family in 3D (unknown: one value
per node, e.g. the temperature; gradient: its derivatives, 3 values; B is
``dN/dx`` itself). With an existing geometry (``IsoGeometry3d<NN>``) this is
the whole formula layer of the family; the signs and the meaning of the
material values (e.g. a flux ``q`` and a conductivity ``k``) follow the
object oriented elements of the family:

.. code-block:: cpp

    template< int NN >
    struct Scalar3d {
        static constexpr int NDOF = NN, NGRAD = 3;

        /// Gradient g_i = sum_a dN_a/dx_i u_a.
        template< class R >
        static OOFEM_FORCE_INLINE void gradient(const R d [ 3 ] [ NN ], const R *u, R *g)
        {
            for ( int i = 0; i < 3; i++ ) {
                R s = 0.;
                for ( int a = 0; a < NN; a++ ) {
                    s += d [ i ] [ a ] * u [ a ];
                }
                g [ i ] = s;
            }
        }

        /// Adds f_a += sum_i dN_a/dx_i q_i dV.
        template< class R >
        static OOFEM_FORCE_INLINE void addForces(const R d [ 3 ] [ NN ], const R *q, const R &dV, R *f)
        {
            const R qx = q [ 0 ] * dV, qy = q [ 1 ] * dV, qz = q [ 2 ] * dV;
            for ( int a = 0; a < NN; a++ ) {
                f [ a ] += d [ 0 ] [ a ] * qx + d [ 1 ] [ a ] * qy + d [ 2 ] [ a ] * qz;
            }
        }

        /// K_ab = sum_ip sum_ij dN_a/dx_i k_ij dN_b/dx_j dV, summed over the IPs from zero.
        template< int NIPMAX, class R >
        static OOFEM_FORCE_INLINE void matrix(int nip, const R ( *dN ) [ 3 ] [ NN ], const R *dV, const R *k,
                                              bool symmetric, R *K)
        {
            for ( int b = 0; b < NN; b++ ) {
                // k dN_b dV at all integration points
                R kb [ NIPMAX ] [ 3 ];
                for ( int ip = 0; ip < nip; ip++ ) {
                    const R *ki = k + 9 * ip;
                    const R x = dN [ ip ] [ 0 ] [ b ] * dV [ ip ], y = dN [ ip ] [ 1 ] [ b ] * dV [ ip ],
                            z = dN [ ip ] [ 2 ] [ b ] * dV [ ip ];
                    for ( int i = 0; i < 3; i++ ) {
                        kb [ ip ] [ i ] = ki [ 3 * i ] * x + ki [ 3 * i + 1 ] * y + ki [ 3 * i + 2 ] * z;
                    }
                }
                for ( int a = 0; a < ( symmetric ? b + 1 : NN ); a++ ) {
                    R s = 0.;
                    for ( int ip = 0; ip < nip; ip++ ) {
                        s += dN [ ip ] [ 0 ] [ a ] * kb [ ip ] [ 0 ] + dN [ ip ] [ 1 ] [ a ] * kb [ ip ] [ 1 ] +
                             dN [ ip ] [ 2 ] [ a ] * kb [ ip ] [ 2 ];
                    }
                    K [ a * NDOF + b ] = s;
                    if ( symmetric && a != b ) {
                        K [ b * NDOF + a ] = s;
                    }
                }
            }
        }
    };

The family's loop calls ``IsoGeometry3d<NN>::geometry`` and ``dNdx`` at each
integration point, then ``gradient``, the material, and ``addForces``
(internal vector) or, after all points, ``matrix`` (element matrix); its
batch driver does the same with ``Lanes<BatchLanes>`` on the views of the
batch arrays, exactly as ``Solid3dLoop`` and ``Solid3dBatch`` do with
``Solid3d``. A capacity or mass matrix additionally needs the shape function
values ``N`` at the integration points in the geometry data.

Material point-wise cores
-------------------------

A material kernel computes exactly what the material computes, so the
constitutive physics should exist once. A material with internal variables is
therefore split into a *point-wise core* and two thin callers. ``MisesMat`` is
the example (``src/sm/Materials/misesmatcore.h``):

- The core (``MisesMatCore``) holds the constants of the model (set in
  ``MisesMat::initializeFrom``) and computes from values only, without a
  ``GaussPoint``, status or time step: the 3D return mapping
  (``computeReturn3d``), the plane stress return (``computeReturnPlaneStress``),
  their consistent tangents and the damage. What may depend on the time or on
  the integration point is an argument: the initial yield stress ``sig0`` and
  the elastic stiffness. The result of a return is a struct with the temporary
  state (stress, plastic strain, kappa, the trial stress the tangent needs).
- The object oriented methods (``MisesMat::giveRealStressVector_3d``,
  ``give3dMaterialStiffnessMatrix``, the plane stress pair) unpack the status,
  call the core and store the result in the status. The status and its context
  format are unchanged, so derived materials (``MisesMatNl``,
  ``MisesMatGrad``) keep working.
- The material kernels (``MisesMatKernel`` in 3D, ``MisesMatPlaneStressKernel``
  in plane stress, ``src/sm/Batch/misesmatkernel.C``; their common part,
  the committed state and the conditions of acceptance, in
  ``MisesMatKernelBase``) keep the committed and temp state in the batch
  arrays (8 committed values per integration point; 33 temp values in 3D, 17
  in plane stress), copy the values of each lane into the arguments of the
  core, call the same functions and write the results back. The return
  branches per point (elastic or plastic, iterations), so the core runs on
  ``double`` lane by lane, not on ``Lanes``.

Both paths call the same compiled functions with the same arguments, so their
element results are bitwise identical (the assembled ones as described in
`Writing a kernel`_; with more threads the assembly sums in a different order
on both paths). The core can also be tested
directly: ``tests/unit/test_misesmatcore.C`` compares the consistent tangents
with finite differences of the returns and the returns with analytic
solutions.

To give a material a batch kernel this way:

#. Move the arithmetic of the constitutive update and of the tangent into
   const functions of a core class (constants as members, everything that
   depends on the point or the time step as arguments, the temporary state as
   a returned struct). Keep the order of the operations, and compare the
   results of all its regression tests bitwise before and after (the json
   export module writes them at full precision).
#. Let the object oriented methods call the core; keep the status, its
   accessors and its context format.
#. Write the kernel: the state layout (``giveCommittedStateSize``,
   ``giveTempStateSize``; the offsets as an enum, read and written through
   named views of the state of an integration point, see
   ``MisesMatKernel::Committed`` and ``Temp``), ``pullFromStatus``, ``initTempState``,
   ``pushToStatus`` and ``commit`` (see the status contract below),
   ``integrate`` and ``computeStiffness`` lane by lane on the core, and
   ``accepts``/``isApplicable`` refusing everything the core does not see
   (derived classes, other cross sections, material modes, stress independent
   strains, parameters given as functions of time or temperature).
#. Errors: a kernel does not throw inside the parallel regions (its core runs
   on flat arrays, as on a device). The core returns an error code; the kernel
   records it (``MaterialKernel::recordFailure``), and the batch raises it after
   the region (``MaterialKernel::raiseFailures``, message from ``raiseFailure``).
   An exception thrown there anyway (e.g. by the object oriented material of the
   generic kernel) is caught by the loop of the batch and raised after the
   region too (``ElementBatch::errors``, a ``ParallelErrorGuard``).
#. Tests: the material decks once more with ``batched 1`` (references of the
   object oriented path), with a partly filled group (``batch09``,
   ``batch10`` in 3D; ``batch17``, ``batch18`` in plane stress), and a deck
   whose elements the kernel refuses (``batch12``, ``batch19``: a temperature
   load, evaluated by the generic kernel).

The plane stress kernel reports a return mapping that stops at its iteration
limit by a warning, as the object oriented method does (also from the
threads); it is not an error there either.

The object oriented material kernel
-----------------------------------

``StructuralMaterialKernel`` (``src/sm/Batch/structuralmaterialkernel.C``)
evaluates any structural material at small strains in 3D through its object
oriented model: for each active lane and integration point it calls the cross
section of the element (``StructuralCrossSection::giveRealStress_3d`` and
``giveStiffnessMatrix_3d``) with the integration point of the element, as the
object oriented loop of the element does (``Solid3dLoop``).
``StructuralMaterialPlaneStressKernel`` and
``StructuralMaterialPlaneStrainKernel`` do the same in plane stress and plane
strain (``giveRealStress_PlaneStress``, ``giveStiffnessMatrix_PlaneStress``,
and the ``_PlaneStrain`` pair, as ``Solid2dLoop``); all are classes derived
from instances of ``StructuralMaterialKernelFor<M>``. The element side
(geometry, strains, element forces and stiffness) is that of the element
kernel, so the element results are bitwise identical to the object oriented
path (the assembled ones on one thread as described in `Writing a
kernel`_). The batch gains the evaluation of the kinematics and the direct
gather and scatter; the material costs what it costs on the object oriented
path.

- It is registered under the key of its gradient measure
  (``giveGenericMaterialKernelKey(measure)``, not a class name). ``BatchManager::build`` takes it for a material without a
  kernel of its own, and for the elements the kernel of the material refuses
  (e.g. ``MisesMat`` with a temperature load). The batches are separate (the
  group key records the generic kernel), and the log names the material with
  ``(object oriented material)`` and gives the reasons for which its own
  kernel refused elements.
- It keeps no state in the batch (``giveTempStateSize`` 0): the statuses are
  the storage, updated by the material in each evaluation as on the object
  oriented path (``updatesStatuses``: the batch does not push or commit). The material reads
  whatever it needs from the integration point (e.g. the element size for a
  crack band).
- It needs the integration points, which the batch passes with the group
  (``BatchGroupLanes``: the elements of the lanes and whether they are
  active); it evaluates only the active lanes, so an inactive element keeps
  its status.
- It refuses nonlocal materials (``NonlocalMaterialExtensionInterfaceType``:
  the averaging needs a pass over all elements before the stresses) and
  materials whose evaluations do not run concurrently
  (``Material::supportsConcurrentEvaluation``, the python materials). The
  materials are called from the threads of the parallel regions of the batch,
  as by the parallel assembly of the object oriented path. A material may
  evaluate elements itself (``StructuralFE2Material`` solves its RVE in the
  call): the group arrays of a thread are kept per nesting depth
  (``ElementBatch::WorkScope``), so a batched RVE does not overwrite the
  arrays of the macro group that calls it (``fe2structuralmaterial4``).

To support another gradient measure, add an instance of
``StructuralMaterialKernelFor`` (with the cross section calls of the measure)
and register it under the key of the measure.

The status contract
-------------------

The object oriented statuses remain the owner of the committed state, so that
output, context files, ``giveIPValue`` and everything else that reads statuses
work unchanged:

- ``MaterialKernel::pullFromStatus`` reads the committed state of an
  integration point from its status. The batch does this when it is created
  and after a restart (``EngngModel::initStepIncrements``), and then sets the
  temp state from it (``MaterialKernel::initTempState``, as ``initTempStatus``
  does in a status), since the tangent may be assembled before the first
  constitutive update of a step and reads the temp state.
- ``MaterialKernel::pushToStatus`` writes the temp state into the temp values
  of the status. The batch does this in ``EngngModel::updateYourself``, just
  before the statuses are committed, and only if it evaluated its elements
  since the last push; ``MaterialKernel::commit`` then derives the committed
  state of the batch from the temp state.
- Between these points the statuses of batched integration points are not
  updated: an export module that writes during the iterations sees their
  committed values. (Not so with the object oriented material kernel, whose
  statuses are updated in every evaluation.)
- An object oriented evaluation of a batched element between the batched
  evaluations of a step (e.g. ``NonLinearDynamic`` computes ``K v`` by the
  elements, ``EngngModel::timesMtrx``) first writes the temp state of the last
  batched evaluation of that element into its statuses, uncommitted
  (``BatchManager::pushTempState``, ``ElementBatch::pushTempState``; called by
  the internal forces, the stiffness and the internal state update of
  ``Structural3DElement`` and ``Structural2DElement``), so that it sees the state
  the batch computed. Only the elements evaluated this way pay for it (a push
  of all batched elements after every evaluation cost about as much as the
  batched internal forces); the transport kernels keep no state that their
  object oriented evaluation would read.
- ``StructuralEngngModel::updateInternalState`` evaluates batched elements by
  their batches (``ElementBatch::updateInternalState``), e.g. after the
  solution of a ``LinearStatic`` problem.

The assemblers report which contributions a batch may replace (see `Batch
operations`_), only for their own classes, not for classes derived from them.
All other assemblers, and the operations a batch does not support, collect the
contributions of all elements, batched or not, through the object oriented
path.


Transport elements
------------------

The transport elements with one unknown per node (``HeatTransferEM``,
``Mass1TransferEM``) have the three layers too:

- **Formulas**: the geometries of ``src/core/batch/elementgeometry.h`` and the
  terms of a scalar field, ``ScalarField<ND, NN>``
  (``src/tm/Elements/transportloop.h``): the field ``N.u``, its gradient, the
  forces ``B^T q``, the internal source ``N s``, the conductivity
  ``B^T k B`` and the capacity ``N^T c N`` and ``N (c N.v)``, with the sums of
  the general ``TransportElement`` loops in their order.
- **Object oriented loop**: ``TransportLoopFor<G, Interp, V>``, returned by
  ``TransportElement::giveScalarLoop`` (``Brick1_ht``, ``QBrick1_ht``,
  ``Tetrah1_ht``, ``Wedge_ht``, ``QWedge_ht``, ``Quad1_ht``, ``QQuad1_ht``,
  ``Tr1_ht``, ``QuadAxisym1_ht``, ``TrAxisym1_ht`` and their ``_mt``
  variants); ``V`` (``TransportVolume``) multiplies ``|det J| w`` by the
  thickness of the plane elements or the radius of the axisymmetric ones.
- **Batch**: ``TransportBatch<G, NIP, V>`` and the element kernel
  ``TransportKernel<Elem, Interp, G, NIP, V>`` (``src/tm/Batch``), with the
  gradient measure ``ScalarField3d`` or ``ScalarField2d``: at an integration
  point the gradient and the field go to the material, the flux and the
  internal source come back (the forces are ``-(B^T q + N s) dV``); the
  conductivity is formed from the gradient block of the material stiffness
  (the coupling of the flux with the field is not used, as in the object
  oriented conductivity matrix). It supports all operations above and gathers
  the unknowns at the intermediate time of the step. The node coordinates and
  the thicknesses are copied at the initialization, so the evaluation reads
  flat arrays only.
- **Capacity points**: the linear simplex and line elements (``Line1_ht``,
  ``Tr1_ht``, ``TrAxisym1_ht``, ``Tetrah1_ht`` and their variants) integrate
  their material, conductivity and internal source with one point, which is
  exact for them, but the capacity ``N^T c N`` needs more:
  ``TransportElement::giveCapacityIntegrationRule`` gives a rule of
  ``giveNumberOfCapacityPoints`` points (2, 3, 6 with the radius, 4) on which
  the capacity matrix and terms are integrated with the capacity ``c`` of the
  one material point (these points carry no status). The fixed size loop then
  leaves the capacity to the general loop; the kernels of these elements
  (``TransportKernel<..., NIP = 1, V, NCAP>``) compute the geometry of the
  capacity points after that of the material point and integrate the capacity
  there; the internal source term of the matrix stays on the material point
  (``ElementKernel::computeSourceMatrix``), where the source vector is
  integrated, so that it remains its derivative.

The engineering models: ``TransientTransport`` uses the internal forces, the
capacity terms (``BO_InertiaForces``, ``BO_LumpedMass``) and the effective
tangent. ``NonStationaryProblem`` and ``NLTransientTransportProblem`` form
their element terms as products of element matrices with element vectors
(``MidpointRhsAssembler``: ``((alpha - 1) K + C/dt) u`` of the previous step;
``NLTransientRhsAssembler``: ``-(K r + C (r_c - r_p)/dt)``, ``r = alpha r_c +
(1 - alpha) r_p``; ``BO_MatrixProduct``), assemble ``alpha K + C/dt``
(``MidpointLhsAssembler``, ``BO_EffectiveTangent``) and the internal source
term ``N^T (ds/du) N dV`` of ``NLTransientTransportProblem``
(``IntSourceLHSAssembler``, ``BO_SourceTangent``: the matrix
``ElementKernel::computeSourceMatrix`` of the element kernel, by default its
mass matrix, with the source derivative of the material kernel,
``MaterialKernel::computeSourceTangent``, in place of the capacity; nothing
for a material without an internal source, ``MaterialKernel::contributes``;
Debug builds compare it exactly with the elements, and the unit test
``tests/unit/test_transportbatch.C`` compares the matrices of a batched and an
object oriented run in every build type, since the converged results of the
decks do not depend on it), and give the field values
to the statuses
(``NonStationaryTransportProblem::updateElementStates``, ``BO_FieldState``).
Their batches read the unknowns from the solution vectors the models keep
(``giveFreeUnknownVector``): ``NonStationaryTransportProblem`` gives the vector
of the step; ``NLTransientTransportProblem`` the vector of the current or the
previous step when the requested time is exactly one of them, and otherwise
the vector built before the evaluation outside parallel regions
(``prepareFreeUnknowns``, with the expressions of ``giveUnknownComponent``:
``psi r_c + (1 - psi) r_p`` at a time between the steps,
``alpha r_c + (1 - alpha) r_p`` at the intermediate time). With
``changingproblemsize`` (the unknowns kept in the dofs) they gather element by
element. The right hand side part of the
prescribed values (``assembleDirichletBcRhsVector``) stays on the object
oriented path, evaluated by several threads: it needs the matrices of the
elements with a prescribed value only.

The material kernels: ``IsotropicHeatTransferKernelFor<M>`` for ``isoheat``
with constant conductivity, capacity and density (pure arithmetic on flat
arrays, without calls, as a device kernel needs it; the temp field, gradient
and flux are written into the statuses before they are committed), and the
generic ``TransportMaterialKernelFor<M>`` for any other transport material
(the object oriented material at the integration points, lane by lane: the
flux, then the internal source, the conductivity and the capacity, as the
object oriented loop calls them; it keeps no state of its own and runs on the
host only). Both give the field values to the statuses through
``TransportMaterial::updateInternalState`` (host only); the generic kernel
only for a material whose statuses may be updated concurrently
(``supportsConcurrentUpdate``; ``CemhydMat`` is not). The batched and the
object oriented evaluation give the same element results, bitwise (the
assembled ones as described in `Writing a kernel`_);
``tests/regression/tm/transportbatch01-07`` compare them for all element
kernels with ``TransientTransport`` and ``StationaryProblem``,
``transportbatch08-15`` with ``NonStationaryProblem`` and
``NLTransientTransportProblem``, each with a test of the printed split
(``:split``).
