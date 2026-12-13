Batched element path
====================

The batched element path evaluates groups of identical elements together, from
flat arrays, instead of element by element through the object oriented
interfaces (element, cross section, material, status). It is used for the
quantities that dominate nonlinear analyses: the internal forces, the tangent
stiffness matrix and the update of the integration point state. Everything
else (loads, mass matrices, output, context files, error estimators) stays on
the object oriented path, and elements the batches do not support are
evaluated as before. The user switches it on with the engineering model
keywords ``batched``, ``batchsets`` and ``batchgeometry`` (see the input
manual).

The sources are in ``src/core/batch`` (the framework) and ``src/sm/Batch``
(the kernels of structural elements and materials).

Structure
---------

A batch combines two independent halves, the *kernels*:

- An **element kernel** (``ElementKernel``, ``src/core/batch/batchkernels.h``)
  implements the kinematics of one element type with its integration rule.
  It reports the gradient measure it produces at the integration points
  (``GradientMeasure``, e.g. ``SmallStrain3d`` with 6 components), the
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
without code for the combination.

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
``LinearStatic`` and ``NonLinearStatic``) through a gather map (the index of
each free DOF of each element, rebuilt when the equation numbering changes);
prescribed DOFs are asked for their values as before. Elements with nodal
coordinate systems or DOFs other than ``MasterDof``, models without the
vector and the step of the initial conditions use
``Element::computeVectorOf``; the values are the same (Debug builds check it).
The batch scatters the element vectors and matrices with the location arrays the
elements keep (``Element::giveCachedLocationArray``). For ``CompCol`` and
``SymCompCol`` matrices the batch keeps a scatter map (the position of each
element matrix entry in the value array, rebuilt when the matrix or the
equation numbering changes), so the element matrices are added without
searching the columns, with the same sums as ``SparseMtrx::assemble``. Internal forces are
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
registered for its material, groups the accepted elements by element class,
material, cross section and number of integration points into batches, and
prints the split with the reasons of the refusals. It is not used in
parallel (MPI) analyses.

Writing a kernel
----------------

A kernel is registered for the class name of the element or material it
evaluates (as returned by ``giveClassName``):

.. code-block:: cpp

    REGISTER_ElementKernel(LSpaceKernel, "LSpace")
    REGISTER_MaterialKernel(IsotropicLinearElasticKernel, "IsotropicLinearElasticMaterial")

(``src/sm/Batch/solid3dkernels.C``, ``src/sm/Batch/isolekernel.C``, which
serve as examples). The element kernels of the 3D solid elements are instances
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

The kinematics of an element kernel are not written for the batch: they are
the point-wise kinematics in ``src/sm/Elements/elementtraits.h``, templates on
the number type ``R``, split into the *geometry* of the interpolation and the
*kinematics* of the element family:

- a geometry (``IsoGeometry3d<NN>`` for isoparametric interpolations,
  ``Tet4Geometry`` for the closed form of ``FEI3dTetLin``) gives the geometry
  data at an integration point, ``dN/dx`` and ``dV``, with exactly the
  arithmetic of the fixed size interpolation kernel;
- a family (``Solid3d<NN>``) gives the strains, the forces and the stiffness
  (by node blocks, using the structure of ``B``) from ``dN/dx``.

``R = double`` evaluates one element, ``R = Lanes<W>`` the elements of a group
with the same operations in each lane, so both give the same results
(``tests/unit/test_lanes.C``). Two drivers instantiate them:

- the object oriented loop ``Solid3dLoop<G>``
  (``src/sm/Elements/solid3dloop.h``) with ``double``: the small strain
  internal forces, stiffness and internal state update (with material
  orientation, any number of integration points up to 64, any material
  through the cross section). ``Structural3DElement`` uses it for an element
  that returns its loop from ``giveSmallStrainLoop`` (a static
  ``Solid3dLoopFor<G, Interp>``: ``LSpace``, ``LTRSpace``, ``QSpace``,
  ``QTRSpace``, ``LWedge``, ``QWedge``), at small strains with one integration
  rule, and the generic ``NLStructuralElement`` loops otherwise;
- the batch ``Solid3dBatch<G, NIP>`` (``src/sm/Batch/solid3dbatch.h``) with
  ``Lanes<BatchLanes>``, called by the element kernels from drivers marked
  ``OOFEM_BATCH_CLONES``.

So the object oriented and the batched evaluation of an element give the same
results (bitwise on one thread), and both differ from the generic loops only
by rounding. The material stiffness is taken as symmetric by both as the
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
  analysis and all elements are evaluated by the object oriented path.
- The integration points are numbered as in the element's default
  integration rule; the integration point coordinates and weights are taken
  from it.
- The kernels are ``const`` in the evaluation and are called by several
  threads at the same time: no state outside the arrays passed to them.
  Scratch arrays are local or ``thread_local``.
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
  lane (results of such lanes are discarded).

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
  committed values.
- ``StructuralEngngModel::updateInternalState`` evaluates batched elements by
  their batches (``ElementBatch::updateInternalState``), e.g. after the
  solution of a ``LinearStatic`` problem.

The assemblers report which contributions a batch may replace
(``VectorAssembler::giveBatchOperation``,
``MatrixAssembler::giveBatchOperation``): ``InternalForceAssembler`` and
``TangentAssembler``, and only these classes, not classes derived from them.
All other assemblers collect the contributions of all elements, batched or
not, through the object oriented path.
