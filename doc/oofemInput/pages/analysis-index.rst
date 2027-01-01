.. _AnalysisRecord:

Analysis record
===============

The analysis record describes the type of analysis to be performed.  Its record
keyword is the name of an *engineering model*; the pages listed at the bottom of
this page document one group of models each.

The analysis record may be followed by optional *meta-step* records.  Certain
attributes that would otherwise appear in the analysis record can then be given
independently for each meta-step.  Such attributes are marked in this manual by
a superscript "M", as in ``keyword``\ :sup:`M`.

.. note::

   Record keywords are matched case-insensitively (see
   :ref:`anatomy-of-an-input-file`), but the spelling must be exact.  This
   manual gives the keyword each engineering model actually registers, which is
   not always its class name — ``incrlinearstatic`` rather than
   ``IncrementalLinearStatic``, for instance.

Standard syntax
---------------

All parameters, for the analysis as well as for the solver, are given in the
analysis record itself.  A single default meta-step is created covering all
solution steps.

.. record::

   :descitem:`EngngModelType` :elemparam:`nsteps{in}`
   :optelemparam:`renumber{in}` :optelemparam:`profileopt{in}`
   :optelemparam:`eqnumbering{s}` :optelemparam:`placemultipliers{in}`
   :optelemparam:`batched{in}` :optelemparam:`batchsets{ia}`
   :optelemparam:`batchgeometry{in}`
   :elemparam:`attributes{s}` :optelemparam:`ninitmodules{in}`
   :optelemparam:`nmodules{in}` :optelemparam:`nxfemman{in}`
   :optelemparam:`nvariables{in}` :optelemparam:`nterms{in}`
   :optelemparam:`nintegrals{in}`

Meta-step syntax
----------------

Not every analysis type supports meta-steps; where a page does not say
otherwise, only the standard syntax is available.

.. record::

   :descitem:`EngngModelType` :elemparam:`nmsteps{in}`
   :optelemparam:`ninitmodules{in}` :optelemparam:`nmodules{in}`
   :optelemparam:`nxfemman{in}` :optelemparam:`nvariables{in}`
   :optelemparam:`nterms{in}` :optelemparam:`nintegrals{in}`

immediately followed by :param:`nmsteps` meta-step records, each of the form

.. record:: Meta-step record

   :elemparam:`nsteps{in}` :elemparam:`attributes{s}`

A meta-step represents a sequence of solution steps sharing common attributes.
Exactly :param:`nmsteps` meta-step records are expected.

Parameters
----------

These parameters apply to the analysis record in standard syntax, and to the
meta-step records in meta-step syntax.

:param:`nsteps{in}`
    Number of solution steps.  Within a meta-step, the number of solution steps
    belonging to that meta-step.

:param:`nmsteps{in}`
    Number of meta-steps.

:optparam:`renumber{in}`
    Turns on renumbering after each time step.  Necessary when Dirichlet
    boundary conditions change during the simulation.  Equivalent to the
    ``-rn`` command line flag.

:optparam:`profileopt{in}`
    Equation renumbering to optimise the profile of the characteristic matrix,
    using Sloan's algorithm.  Profile optimisation is on by default in serial
    runs (it costs little, and solvers with a profile storage such as the
    skyline gain much); ``profileopt 0`` turns it off.  It does not work in
    parallel mode, where it is off unless requested.  The flag selects the
    default equation numbering strategy (``sloan`` or ``input``, see
    ``eqnumbering``); it is ignored when ``eqnumbering`` is given.

:optparam:`eqnumbering{s}`
    The equation numbering strategy, by its name: the order in which the
    nodes, the internal nodes of the elements and of the boundary conditions
    (Lagrange multipliers) get their equation numbers.  ``input``: the input
    order of the nodes and element internal nodes; ``sloan``: Sloan's profile
    reduction of the nodes and element internal nodes.  Both place the
    boundary condition nodes as given by ``placemultipliers``.  The parameters of a
    strategy are given in the analysis record too.  Without ``eqnumbering``
    the strategy follows ``profileopt``.  Further strategies can be
    registered in C++ (``REGISTER_EquationNumberingStrategy``) or set from
    Python (``EngngModel.setEquationNumbering``).  Fluid analyses
    (``StokesFlow``, ``SUPG``, ``CBS``) and ``PFEM`` number their equations
    themselves and do not use it.

:optparam:`placemultipliers{in}`
    Parameter of the ``input`` and ``sloan`` equation numbering strategies:
    where the Lagrange multipliers of boundary conditions (e.g.
    ``PrescribedMean``, ``LinearConstraintBC``) are numbered.  ``1``
    (default): right before the last node with a free DOF they act on, so
    that the skyline factorization, which does not pivot, meets no zero pivot
    also when a multiplier is what removes a rigid body motion.  Multipliers
    that act on one node only, and those whose couplings before that node
    would be too few (e.g. two constraints on the same two DOFs), are
    numbered after all nodes.  ``0``: all multipliers after all nodes (the
    numbering before this option existed).  Constraints that are dependent in
    value on the DOFs before their last node need ``placemultipliers 0`` or a
    pivoting solver (``lstype 6``, MKL PARDISO, or ``lstype 9``, MUMPS);
    rigid body rotations about that node need a pivoting solver.  In parallel
    analyses the multipliers are always numbered last.

:optparam:`batched{in}`
    Batched element path: groups of identical elements (the same element type,
    material, cross section and integration) are evaluated together from flat
    arrays instead of element by element, for the internal forces, the
    stiffness matrix and the update of the integration point state.  ``1``
    (the default) uses it for all elements it supports, ``0`` turns it off
    (all elements on the usual path), ``2`` uses it only for the elements of
    :param:`batchsets`.  Elements, materials
    or features it does not support stay on the usual path, so the results
    are those of the usual path up to rounding.  The split (batched elements
    by group, the others by reason) is printed at the start of the analysis.
    The batches keep the integration point state of their elements in flat
    arrays besides the material statuses (12 numbers per integration point
    with ``IsoLE``, about 40 with ``MisesMat`` in 3D, none with the usual
    material model), which costs memory.  If a batched material cannot be
    used in some step (e.g. when a temperature field appears in a staggered
    analysis), the batched path is switched off for the rest of the analysis
    and all elements continue on the usual path (a line in the log, a warning
    if :param:`batched` is given in the input).
    Supported so far: the 3D solid elements ``LSpace`` (8 integration
    points, without reduced shear integration), ``LTRSpace`` (1), ``QSpace``
    (27), ``QTRSpace`` (4), ``LWedge`` (6) and ``QWedge`` (9), the plane
    stress elements ``PlaneStress2d`` (4), ``TrPlaneStress2d`` (1),
    ``QPlaneStress2d`` (4), ``QTrPlaneStress2d`` (4) and ``Q9PlaneStress2d``
    (4), the plane strain elements ``Quad1PlaneStrain`` (4),
    ``TrPlaneStrain`` (1), ``QPlaneStrain`` (4) and ``QTrPlaneStrain`` (4),
    and the axisymmetric elements ``Axisymm3d`` (1), ``L4Axisymm`` (4) and
    ``Q4Axisymm`` (4, with the default :param:`NIPfish` 4), with these numbers of
    integration points, at small strains, without
    material orientation, local coordinate systems of the dofs or activity
    time function.  ``IsoLE`` (3D, also axisymmetric, plane stress and plane
    strain, without casting time, temperature or eigenstrain loads and
    fields) and ``MisesMat`` (3D, also axisymmetric, and plane stress
    material mode, with :param:`sig0` a
    number, not an expression or a function, without casting time,
    temperature or eigenstrain loads and fields) have their own batched
    material evaluation; any other structural material in 3D, plane stress or
    plane strain material mode, and these two in the cases they exclude
    (``MisesMat`` in plane strain), is evaluated by its usual
    material model at each integration point of the batched elements
    (printed as ``(object oriented material)``), except nonlocal materials
    and materials implemented in python, whose elements stay on the usual
    path.  Transport elements: ``Brick1_ht`` (8), ``QBrick1_ht`` (27),
    ``Tetrah1_ht`` (1), ``Wedge_ht`` (6), ``QWedge_ht`` (6), ``Quad1_ht``
    (4), ``QQuad1_ht`` (4), ``Tr1_ht`` (1), ``QuadAxisym1_ht`` (4) and
    ``TrAxisym1_ht`` (1), and the mass transfer variants (``Brick1_mt``,
    ``QBrick1_mt``, ``Quad1_mt``, ``QQuad1_mt``, ``Tr1_mt``,
    ``QuadAxisym1_mt``, ``TrAxisym1_mt``), with these numbers of integration
    points, without local coordinate systems of the dofs, activity time
    function, or boundary and body loads given in the element record (loads
    given by sets are fine): for ``TransientTransport`` the internal forces,
    the capacity terms, the lumped capacity and the effective matrix, for
    ``StationaryProblem`` the internal forces and the conductivity matrix,
    for ``NonStationaryProblem`` and ``NLTransientTransportProblem`` the
    matrix ``alpha K + C/dt``, the right hand side terms of the solution
    (products of the conductivity and capacity matrices with the unknowns),
    the field values given to the material states and the internal source
    term of the ``NLTransientTransportProblem`` matrix (the terms of the
    prescribed values of ``NonStationaryProblem`` come from the usual path).
    ``IsoHeat`` with constant ``k``, ``c`` and ``td`` has its own
    batched evaluation; any other transport material is evaluated by its usual
    model at each integration point of the batched elements, except materials
    not evaluated concurrently (and, for the field values given to the
    material states, materials whose states are not updated concurrently).
    The path is not used in parallel (MPI) runs; if a batch cannot be
    used in some evaluation (e.g. a temperature field appears), it is
    switched off for the rest of the analysis.  It is defined in the
    analysis record, not in meta-step records.

:optparam:`batchsets{ia}`
    Sets of the elements of the batched path with ``batched 2``.

:optparam:`batchgeometry{in}`
    Geometry data of the batched elements (the inverse Jacobian and the
    volume of each integration point, for ``LTRSpace``, ``TrPlaneStress2d``,
    ``TrPlaneStrain`` and ``Axisymm3d`` the shape function derivatives and
    the volume, for the axisymmetric elements also the radius):
    ``0`` (the default) computed in each evaluation from the node
    coordinates, ``1`` computed once and stored, which costs memory (13
    values per integration point for ``LTRSpace``, 10 for the other 3D
    elements, 7 for ``TrPlaneStress2d`` and ``TrPlaneStrain``, 8 for
    ``Axisymm3d``, 6 for ``L4Axisymm`` and ``Q4Axisymm``, 5 for the other 2D
    elements, and for ``PlaneStress2d``, ``L4Axisymm`` and ``Q4Axisymm`` as
    many more per element for the reduced integration at the element center)
    but saves part of the computation.

:param:`attributes{s}`
    The analysis and solver attributes valid for the solution steps of the
    corresponding meta-step.  In standard syntax these attributes are valid for
    all solution steps.

:optparam:`ninitmodules{in}`
    Number of initialization module records.  Initialization modules let the
    state variables be initialised from values computed previously by external
    software.  Their records follow the meta-step section, or the analysis
    record if there are no meta-steps.  See :ref:`InitModulesSec`.

:optparam:`nmodules{in}`
    Number of export module records.  Export modules write computed data for
    post-processing by external software.  Their records follow the
    initialization module records.  See :ref:`ExportModulesSec`.

:optparam:`nvariables{in}`, :optparam:`nterms{in}`, :optparam:`nintegrals{in}`
    Number of Variables, Terms and Integrals appearing in the weak form, for
    the symbolic computations provided by the ``mpm`` module.  The corresponding
    Variable, Term and Integral records follow the export module records.  See
    :ref:`VariablesSec`, :ref:`TermsSec` and :ref:`IntegralsSec`.

:optparam:`nxfemman{in}`
    ``1`` creates an XFEM manager, ``0`` (the default) does not.  The XFEM
    manager holds the list of enrichment items; see :ref:`XFEMManagerRecords`.

:optparam:`eetype{in}`
    Error estimator type for the problem.  Used for adaptive analysis, but it
    can also be used to compute error estimates and write them to the output
    files.  See :ref:`errorestimators` and the adaptive engineering models.

.. _timestepping:

Time stepping and adaptive time step
------------------------------------

The attributes below are read by the meta-step record, and therefore apply to
every engineering model that uses meta-steps — in standard syntax, to the
single default meta-step created from the analysis record.  A model may
additionally read :param:`deltat` or :param:`prescribedtimes` itself, in which
case its own section says so.

:optparam:`deltat{rn}`
    Length of the time step.  Default ``1.0``.

:optparam:`finalt{rn}`
    Final time of the meta-step.  When given and nonzero, it determines how far
    the meta-step runs and :param:`nsteps` is not read; it must not be
    negative.  When omitted, the final time is derived from :param:`nsteps`
    together with :param:`deltat`, :param:`prescribedtimes` or
    :param:`dtfunction`.

:optparam:`prescribedtimes{ra}`
    Explicit array of solution times.  The number of solution steps is then the
    size of this array (unless :param:`nsteps` is given).  In a meta-step
    record, the times of the steps of that meta step.

:optparam:`dtfunction{in}`
    Number of a time function (see :ref:`TimeFunctionsRecords`) that returns
    the length of the time step for a given solution step.  A variable time
    step is useful when a long time interval has to be covered.  Takes
    precedence over :param:`prescribedtimes`.

:optparam:`treductiontype{s}`
    Name of the time-step reduction strategy, which controls what happens when
    a step fails to converge.  Default ``noreduction``.

    ``noreduction``
        No reduction: a step that fails to converge terminates the analysis.
        This is the default, so adaptive time stepping is **off** unless
        :param:`treductiontype` is given.

    ``simplereduction``
        Reduce the step by a fixed factor on failure, and adjust it according
        to the number of iterations the previous step needed.  It reads the
        additional attributes listed below from the same record.

Attributes of the ``simplereduction`` strategy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These are read from the same record as :param:`treductiontype`.  Note that
:param:`dtmax` and :param:`dtmin` are **mandatory** once ``simplereduction`` is
selected.

:elemparam:`dtmax{rn}`
    Largest permitted time step.  The step is never enlarged beyond this value.

:elemparam:`dtmin{rn}`
    Smallest permitted time step.  The step is never reduced below this value.

:optparam:`ncrf{rn}`
    No-convergence reduction factor.  When a step fails to converge, the time
    step is multiplied by this factor and the step is attempted again.
    Default ``0.5``.

:optparam:`nmaxrestarts{in}`
    Maximum number of times a step may be restarted with a reduced time step
    before the analysis gives up.  Default ``5``.

The number of iterations the solver needed in the previous step decides whether
the next time step is enlarged or reduced.  Within the interval the step is
kept; below it the step is doubled, above it the step is halved.

:optparam:`minrequirediter{in}`
    If convergence was reached in fewer iterations than this, the step was
    "too easy" and the time step is multiplied by ``2.0``.  Default ``3``.

:optparam:`maxrequirediter{in}`
    If convergence needed more iterations than this, the step was too large and
    the time step is multiplied by ``0.5``.  Default ``8``.

.. _common-analysis-parameters:

Parameters common to all engineering models
-------------------------------------------

The following optional attributes are read by the ``EngngModel`` base class, so
every analysis type accepts them even where its own section does not repeat
them.

:optparam:`contextoutputstep{in}`
    Create a context file every :param:`contextoutputstep`-th step, and
    whenever one is otherwise needed.  Useful for restarts and for
    post-processing.

:optparam:`suppress_output`
    A flag; when present, writing to the ``.out`` file is suppressed: the
    implicit standard text output module is not created (see
    :ref:`OutputModulesSec`).  Useful when the results are taken from an export
    module instead and the text output would only cost time and disk space.
    The text output can still be produced by an ``output`` module declared
    explicitly in the list of export modules.

:optparam:`stoponnonconvergence`
    A flag; when present, a solution step whose nonlinear solver does not
    converge stops the analysis with an error.  By default such a step gives a
    warning and the analysis goes on with the state reached, which is
    intended: a few steps that do not quite converge are often acceptable,
    and the warnings are counted in the final summary of the run.  The flag
    applies to a solver that reports the failure by an exception (NRSolver)
    when the meta step has no time step reduction strategy (with one, the step
    is restarted with a smaller increment, and a step that still fails after
    the largest number of reductions is an error anyway), and to a solver
    that returns the failure (CALM), whose steps are not reduced.  Some paths
    stop with an error whatever the flag: CALM when its step length cannot be
    reduced further, ``NlTransientTransportProblem`` (with its own
    iterations), and ``NonLinearDynamic`` with a solver that returns the
    failure (with NRSolver it gives the warning, after it has computed the
    velocities and accelerations of the state reached).  In a
    staggered problem (and in an ``AdditiveManufacturingProblem``), a slave
    problem whose step does not converge gives a warning, and the analysis
    goes on, or an error with the flag of the staggered problem or of the
    slave.  So does the interface iteration of a ``FluidStructureProblem``
    that has not converged in its ``maxiter`` iterations.

:optparam:`initialguess{in}`
    How the first iteration of each step is started.  ``0`` (``IG_None``)
    continues from the previously converged state; ``1`` (``IG_Tangent``)
    solves an approximated tangent problem from the last iteration, which helps
    when Dirichlet boundary conditions change.  The default differs between
    engineering models and is stated in each section.

:optparam:`lstype{in}`, :optparam:`smtype{in}`
    Linear solver type and sparse matrix storage scheme.  These are the
    individual members of the ``sparselinsolverparams`` group; see
    :ref:`sparselinsolver` for the permitted values and combinations.

:optparam:`nonlinform{in}`
    Formulation of a non-linear problem.  ``1`` (default) uses the total
    Lagrangian formulation on the undeformed original shape (first-order
    theory).  ``2`` adds the equilibrated displacements to the original ones
    and updates them in each time step (second-order theory).

:optparam:`parallelflag{in}`
    Nonzero forces the model to run in parallel mode even without the ``-p``
    command line flag.  Parallel build only.

:optparam:`lbflag{in}`, :optparam:`forcelb1{in}`
    Dynamic load balancing.  See :ref:`dynamicloadbalancing` for these and the
    remaining load balancing attributes.

Supported analysis types
------------------------

.. toctree::
    :maxdepth: 2

    analysis-structural
    analysis-transport
    analysis-fluid
    analysis-multiphysics
    analysis-other
