#
# qtruss1d built through the Python factory: a bar of length 2 (nodes at the ends and in the middle), EA = 1000,
# clamped at x = 0, a force 1 at x = 2: u = F x / EA (the element had no integration domain and no default number of
# integration points, so it could not be used)
#
try: # installed
    import oofem as oofempy
    from oofem import util
except: # in-tree
    import oofempy
    import util


def test_qtruss1d():
    problem = oofempy.linearStatic(nSteps=1, outFile="test_qtruss1d.out")
    domain = oofempy.domain(1, 1, problem, oofempy.domainType._1dTrussMode, tstep_all=True, dofman_all=True, element_all=True)
    problem.setDomain(1, domain, True)

    ltf1 = oofempy.constantFunction(1, domain, f_t=1.)
    bc1 = oofempy.boundaryCondition(1, domain, loadTimeFunction=1, prescribedValue=0.0)
    f2 = oofempy.nodalLoad(2, domain, loadTimeFunction=1, components=(1.,), dofs=(1,))

    n1 = oofempy.node(1, domain, coords=(0., 0., 0.), bc=(bc1,))
    n2 = oofempy.node(2, domain, coords=(2., 0., 0.), load=(f2,))
    n3 = oofempy.node(3, domain, coords=(1., 0., 0.))

    mat = oofempy.isoLE(1, domain, d=1., E=1000., n=0.3, tAlpha=0.)
    cs = oofempy.simpleCS(1, domain, area=1.0)
    e1 = oofempy.qtruss1d(1, domain, nodes=(1, 2, 3), mat=1, crossSect=1)

    util.setupDomain(domain, (n1, n2, n3), (e1,), (cs,), (mat,), (bc1, f2), (), (ltf1,), ())
    problem.checkProblemConsistency()
    problem.init()
    problem.postInitialize()
    problem.setRenumberFlag()
    problem.solveYourself()

    step = problem.giveCurrentStep(False)
    for node, expected in ((2, 0.002), (3, 0.001)):
        u = problem.giveUnknownComponent(oofempy.ValueModeType.VM_Total, step, domain,
                                         domain.giveDofManager(node).giveDofWithID(oofempy.DofIDItem.D_u))
        assert round(u - expected, 12) == 0, "node %d displacement %g, expected %g" % (node, u, expected)
    problem.terminateAnalysis()


if __name__ == "__main__":
    test_qtruss1d()
