Material Models for Structural Analysis
=======================================


.. toctree::
   :maxdepth: 2

   elastic-materials
   winkler-pasternak-model
   large-strain-master-material
   plasticity-based-material-models
   material-models-for-tensile-failure
   material-models-specific-to-concrete
   orthotropic-damage-model-with-fixed-crack-orientations-for-c
   orthotropic-elastoplastic-model-with-isotropic-damage-trabbo
   material-models-for-interfaces
   material-models-for-steel-relaxation
   user-defined-material-models-using-mfront

Stress-controlled modes
-----------------------

Structural materials generally accept these optional parameters (a few models
that pass their record to other materials do not read them). They control the
iterations with which the stress components that must vanish are driven to zero
when the material is used, from its 3D small-strain response, in a mode it does
not implement itself: plane stress, uniaxial (1D), beam layer, plate layer
(layered plates and shells) and fiber (fibered beams), and the degenerated shell
of MITC4Shell (:math:`\sigma_z = 0`). In each iteration the strains of the
vanishing components are corrected with the stiffness of the material. If the
iteration does not converge within :param:`maxiter` iterations, a time step
reduction strategy of the analysis (``treductiontype``) restarts the step with a
smaller increment, as for a solver that does not converge; without one (and in a
parallel analysis) the analysis stops with an error. The large-strain variants
of these modes do not use the parameters.

:optparam:`scstiffmode{in}`
    Stiffness used in the corrections: 0 the tangent (default), 1 the secant,
    2 the elastic stiffness.

:optparam:`screltol{rn}`
    Relative tolerance: the norm of the vanishing components relative to the
    norm of the stress, tested after at least one correction. Default 1.e-3.

:optparam:`scabstol{rn}`
    Absolute tolerance on the norm of the vanishing components (in the units of
    stress). Default 1.e-12.

:optparam:`maxiter{in}`
    Maximum number of iterations, at least 1. Default 100000.
