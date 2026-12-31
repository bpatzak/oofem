try: # installed
    import oofem as oofempy
    from oofem import util
except: # in-tree
    import oofempy
    import util

def test_9():
    """userDefinedTemperatureField: free thermal expansion of a bar.

    The expression keys t1(txyz), t2(txyz), ... are not Python identifiers, so they are passed
    with **{...}. The field 10*t+x at the bar midpoint (x = 0.5) and t = 1 gives T = 10.5, and
    the free end moves by tAlpha*T*L = 1e-3*10.5*1 = 0.0105.
    """
    problem = oofempy.linearStatic(nSteps=1, outFile='test_9.out')
    domain = oofempy.domain(1, 1, problem, oofempy.domainType._3dMode, tstep_all=True, dofman_all=True, element_all=True)
    problem.setDomain(1, domain, True)

    ltf1 = oofempy.constantFunction(1, domain, f_t=1.)

    bc1 = oofempy.boundaryCondition(1, domain, loadTimeFunction=1, prescribedValue=0.0)
    tField = oofempy.userDefinedTemperatureField(2, domain, size=1, **{'t1(txyz)': '10*t+x'})
    bcs = (bc1, tField)

    n1 = oofempy.node(1, domain, coords=(0., 0., 0.), bc=(1, 1, 1))
    n2 = oofempy.node(2, domain, coords=(1., 0., 0.), bc=(0, 1, 1))
    nodes = (n1, n2)

    mat = oofempy.isoLE(1, domain, d=1., E=1., n=0.2, tAlpha=1.e-3)
    cs = oofempy.simpleCS(1, domain, area=1.)

    e1 = oofempy.truss3d(1, domain, nodes=(1, 2), mat=1, crossSect=1, bodyLoads=(2,))

    util.setupDomain(domain, nodes, (e1,), (cs,), (mat,), bcs, (), (ltf1,), ())

    problem.checkProblemConsistency()
    problem.init()
    problem.postInitialize()
    problem.setRenumberFlag()
    problem.solveYourself()

    u2 = problem.giveUnknownComponent(oofempy.ValueModeType.VM_Total, problem.giveCurrentStep(False), domain, domain.giveDofManager(2).giveDofWithID(oofempy.DofIDItem.D_u))
    assert abs(u2 - 0.0105) < 1.e-12, "Node 2 dof 1 displacement check failed: %g" % u2

    problem.terminateAnalysis()

if __name__ == "__main__":
    test_9()
