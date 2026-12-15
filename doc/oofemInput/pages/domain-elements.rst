.. _ElementsRecords:

Element records
===============

These records describe the individual elements.

.. record::

   :descitem:`ElementType` :elemparam:`num{in}` :elemparam:`nodes{ia}`
   :elemparam:`crossSect{in}` :optelemparam:`mat{in}`
   :optelemparam:`bodyLoads{ia}` :optelemparam:`boundaryLoads{ia}`
   :optelemparam:`activityltf{in}` :optelemparam:`lcs{ra}`
   :optelemparam:`matcs{}` :optelemparam:`nip{in}`
   ``<``\ :optelemparam:`remote{}`\ ``>``
   ``<``\ :optelemparam:`partitions{ia}`\ ``>``

The order of the records is arbitrary and the element number is given by
:param:`num`.  Numbering may be non-contiguous: think of the number as a label
assigned to an individual element, by which it is referenced.

.. note::

   The element types themselves, and the parameters specific to each, are
   documented in the separate **Element Library Manual**.  This section covers
   only the attributes common to all elements.

**Parameters**

:param:`nodes{ia}`
    The dof managers — nodes, sides and so on — defining the element geometry.

:param:`crossSect{in}`
    Number of the cross section record for the element.  Required — but it need
    not be given in the element record itself: a cross section record that
    names a ``set`` assigns itself to every element of that set, which is the
    usual style in current input files.  If the element ends up with no cross
    section from either source, the analysis stops.

:optparam:`mat{in}`
    Number of the material record for the element.  Usually supplied by the
    cross section instead (see :ref:`CrossSectionRecords`), so it is optional
    here.

:optparam:`nip{in}`
    Number of integration points.  The permitted values, and the default,
    depend on the element type.  Note that adaptive error estimation often
    needs a higher integration order than the default; see
    :ref:`errorestimators`.

:optparam:`lcs{ra}`
    Orientation of the local coordinate system.  The array holds six numbers:
    the first three are a direction vector of the local *x*-axis, the next
    three a direction vector of the local *y*-axis, and the local *z*-axis
    follows from the vector product.  This is particularly useful for
    orthotropic materials that follow the element orientation.  On a beam or
    truss element :param:`lcs` has no effect, and the 1D element orientation is
    aligned with the global :math:`xx` component.

:optparam:`matcs{}`
    Material orientation: the material is evaluated in material axes given
    by the element, so that orthotropic and other anisotropic materials
    follow the element.  Supported by the 2D and 3D solid elements (plane
    stress, plane strain, axisymmetric and 3D continuum elements), the plane
    stress elements with drilling rotations (``TrPlaneStrRot``, whose
    drilling component is not rotated) and the plane stress elements in 3D
    space (``LinQuad3DPlaneStress``, ``TrPlaneStrRot3d``,
    ``TrPlanestressRotAllman3d``).  The material *x*-axis is the first axis
    of :param:`lcs` if given (in 2D projected to the element plane),
    otherwise it follows :math:`dx/d\xi` of the element (in 2D in the
    element plane; for the elements in 3D space the local *x*-axis of the
    element).
    In 2D the *y*-axis is the *x*-axis rotated by 90 degrees in the element
    plane and the *z*-axis is normal to it (the hoop direction in
    axisymmetry); in 3D the *y*- and *z*-axes are the second and third axes
    of :param:`lcs`, or without it the *z*-axis is normal to the
    :math:`\xi`-:math:`\eta` plane and the *y*-axis lies in it.  The element
    rotates the strain to the material axes and the stress and stiffness
    back (material axes, global axes, element axes).  The strains and
    stresses kept by the material (and the output of the integration
    points, except the shell tensors of the plane stress elements in 3D
    space, which are in the element or global axes) are in the material
    axes; the internal forces, reactions and stiffness are in the element
    axes.  A material with its own orientation
    (e.g. :param:`lcs` of ``OrthoLE``) is oriented relative to the material
    axes.  Small strains only: with :param:`nlgeo` other than 0 the analysis
    stops with an error (the first Piola-Kirchhoff stress is not rotated).
    The other elements refuse :param:`matcs` with an error, among them the
    gradient damage elements (2D and 3D), the mixed pressure elements
    ``Quad1PlaneStrainP1`` and ``QTrPlaneStrainP1``, the XFEM and slip plane
    stress elements, the phase field elements, ``LTRSpaceBoundary`` (and
    its variants),
    ``MacroLSpace``, the shells, plates, beams and trusses.

Loads
-----

:optparam:`bodyLoads{ia}`
    Body loads acting on the element volume, given as load record numbers.  The
    records must be of a body load type, or an error is raised.

:optparam:`boundaryLoads{ia}`
    Boundary loads acting on the element boundary.  The array has the layout

    .. math:: 2\cdot size \; lnum(1)~id(1)~\dots~lnum(size)~id(size),

    where :math:`size` is the total number of loads applied to the element,
    :math:`lnum(i)` is the applied load number, and :math:`id(i)` the
    corresponding entity number to which the load is applied, for example a
    side or surface number.  The entity numbering is element dependent and is
    described in the Element Library Manual.  The records must be of a boundary
    load type, or an error is raised.

Element activity
----------------

:optparam:`activityltf{in}`
    Number of a time function controlling whether the element is active.  A
    nonzero value of the function means the element is active — the default — and
    zero means it is inactive at that solution step.

This supports the insertion and removal of elements during the analysis, and is
tested for structural and transport elements.  It makes it possible to model,
for instance, the temperature evolution of layered casting of concrete, where
certain layers must be inactive before they are cast.  See the OOFEM tests for
an example of a hydrating material model, boundary conditions and element
activity acting together.

.. _parallel-elements:

Parallel mode
-------------

.. note::

   This section applies only to the parallel build.  See
   :ref:`parallel-model` for the overall picture.

:optparam:`remote{}`
    Forces the element to be a remote element.  A remote element does not
    contribute to the governing equations of the local partition.  Remote
    elements exist to implement the band of elements involved in the
    computation of nonlocal variables — see :numref:`fig-nodecut-nlm`, which
    illustrates the approach for node-cut partitioning.  Their role is to
    provide a local mirror of the integration point values of the
    corresponding element on the remote partition, which then undergo nonlocal
    averaging on the local partition.  When this flag is not used, the element
    is assumed to be a local partition element.

:optparam:`partitions{ia}`
    When :param:`remote` is used, this should contain the number of the remote
    partition on which the corresponding element is local; the array then has
    size one.

The parallel version also requires a unique global numbering of the elements
across all partitions; see :ref:`parallel-model`.
