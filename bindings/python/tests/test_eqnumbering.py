#
# Equation numbering strategies: built-in by input keyword and by object, and a strategy written in Python.
# The numbering order must not change the solution (direct solver).
#
try: # installed
    import oofem as oofempy
    from oofem import util
except: # in-tree
    import oofempy
    import util


class ReversedInputOrder(oofempy.EquationNumberingStrategy):
    """The nodes and element internal dof managers in reversed input order; the boundary condition dof managers
    (multipliers) placed as by the built-in strategies."""
    def __init__(self):
        oofempy.EquationNumberingStrategy.__init__(self)
        self.calls = 0

    def giveNumberingOrder(self, domain, tStep):
        self.calls += 1
        order = list(oofempy.EquationNumberingStrategy.giveInputOrder(domain))[::-1]
        # the boundary condition dof managers (multipliers) placed as by the built-in strategies
        return oofempy.EquationNumberingStrategy.addBoundaryConditionDofManagers(domain, tStep, order, True)


def solveFrame(outFile, strategy=None, **engngKw):
    """The frame of test_2 (2D beams, one step); returns (u of node 1, u of node 4, the strategy in use,
    whether it places the multipliers)."""
    problem = oofempy.linearStatic(nSteps=1, outFile=outFile, **engngKw)
    domain = oofempy.domain(1, 1, problem, oofempy.domainType._2dBeamMode, tstep_all=True, dofman_all=True, element_all=True)
    problem.setDomain(1, domain, True)
    ltf1 = oofempy.peakFunction(1, domain, t=1, f_t=1)
    bc1 = oofempy.boundaryCondition(1, domain, loadTimeFunction=1, prescribedValue=0.0)
    eLoad = oofempy.constantEdgeLoad(2, domain, loadTimeFunction=1, components=(0., 10., 0.), loadType=3, ndofs=3)
    nLoad = oofempy.nodalLoad(3, domain, loadTimeFunction=1, components=(-18., 24., 0.))
    n1 = oofempy.node(1, domain, coords=(0., 0., 0.), bc=(0, 1, 0))
    n2 = oofempy.node(2, domain, coords=(2.4, 0., 0.), bc=(0, 0, 0))
    n3 = oofempy.node(3, domain, coords=(3.8, 0., 0.), bc=(0, 0, bc1))
    n4 = oofempy.node(4, domain, coords=(5.8, 0., 1.5), bc=(0, 0, 0), load=(3,))
    n5 = oofempy.node(5, domain, coords=(7.8, 0., 3.0), bc=(0, 1, 0))
    n6 = oofempy.node(6, domain, coords=(2.4, 0., 3.0), bc=(bc1, 1, bc1))
    mat = oofempy.isoLE(1, domain, d=1., E=30.e6, n=0.2, tAlpha=1.2e-5)
    cs = oofempy.simpleCS(1, domain, area=0.162, Iy=0.0039366, beamShearCoeff=1.e18, thick=0.54)
    e1 = oofempy.beam2d(1, domain, nodes=(1, n2), mat=1, crossSect=1, boundaryLoads=(2, 1))
    e2 = oofempy.beam2d(2, domain, nodes=(2, 3), mat=mat, crossSect=1, DofsToCondense=(6,))
    e3 = oofempy.beam2d(3, domain, nodes=(n3, 4), mat=1, crossSect=cs, dofstocondense=[3])
    e4 = oofempy.beam2d(4, domain, nodes=(n4, n5), mat=mat, crossSect=cs)
    e5 = oofempy.beam2d(5, domain, nodes=(n6, 2), mat=1, crossSect=1, DofsToCondense=(6,))
    util.setupDomain(domain, (n1, n2, n3, n4, n5, n6), (e1, e2, e3, e4, e5), (cs,), (mat,), (bc1, eLoad, nLoad), (), (ltf1,), ())
    if strategy is not None:
        problem.setEquationNumbering(strategy)
    problem.checkProblemConsistency()
    problem.init()
    problem.postInitialize()
    problem.solveYourself()
    step = problem.giveCurrentStep(False)
    u = [problem.giveUnknownComponent(oofempy.ValueModeType.VM_Total, step, domain,
                                      domain.giveDofManager(n).giveDofWithID(oofempy.DofIDItem.D_u)) for n in (1, 4)]
    handle = problem.giveEquationNumbering()
    name = handle.giveClassName()
    place = handle.givePlaceMultipliers()
    # the handle stays valid when the model replaces its strategy (shared ownership)
    problem.setProfileOptimization(0)
    assert handle.giveClassName() == name
    assert problem.giveEquationNumbering().givePlaceMultipliers() == place  # placemultipliers is kept
    assert problem.giveEquationNumbering().giveClassName() == 'InputOrderNumbering'
    problem.terminateAnalysis()
    return u[0], u[1], name, place


def test_eqnumbering():
    ref = solveFrame('test_eqnumbering_0.out', eqnumbering='input')
    assert ref[2] == 'InputOrderNumbering' and ref[3], ref
    last = solveFrame('test_eqnumbering_3.out', placemultipliers=0)
    assert not last[3], last
    sloan = solveFrame('test_eqnumbering_1.out', strategy=oofempy.SloanNumbering())
    assert sloan[2] == 'SloanNumbering'
    reversed_ = ReversedInputOrder()
    custom = solveFrame('test_eqnumbering_2.out', strategy=reversed_)
    assert custom[2] == 'PythonEquationNumberingStrategy'
    assert reversed_.calls >= 1, "the Python strategy was not called"
    for other in (sloan, custom, last):
        for a, b in zip(ref[:2], other[:2]):
            assert abs(a - b) <= 1e-12 * max(abs(a), 1e-30), (ref, other)


if __name__ == "__main__":
    test_eqnumbering()
