#
# Integration point values in frames (Element.giveIPValueInFrame, IPValueFrame): the plane stress square of
# tests/regression/sm/ipframe01.in (orthotropic material with the material axes at 30 deg, matcs, uniaxial stress
# sigma_x = 1). The stress is (1, 0, 0, 0, 0, 0) in the global and element frames and
# (c^2, s^2, 0, 0, 0, -s c) in the frame of the material status (the value of giveIPValue).
#
import math
import os

try: # installed
    import oofem as oofempy
except: # in-tree
    import oofempy


def test_ipframe(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path) # the output files of the analysis
    deck = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'tests', 'regression', 'sm', 'ipframe01.in')
    dr = oofempy.OOFEMTXTDataReader(deck)
    problem = oofempy.InstanciateProblem(dr, oofempy.problemMode.processor, False, None, False)
    problem.init()
    problem.solveYourself()
    step = problem.giveCurrentStep(False)
    elem = problem.giveDomain(1).giveElement(1)
    gp = elem.giveDefaultIntegrationRulePtr().getIntegrationPoint(0)
    stress = oofempy.InternalStateType.IST_StressTensor

    c, s = math.cos(math.pi / 6.), 0.5
    expected = {
        oofempy.IPValueFrame.Global: [1., 0., 0., 0., 0., 0.],
        oofempy.IPValueFrame.Element: [1., 0., 0., 0., 0., 0.],
        oofempy.IPValueFrame.Material: [c * c, s * s, 0., 0., 0., -s * c],
    }
    for frame, values in expected.items():
        answer = oofempy.FloatArray()
        assert elem.giveIPValueInFrame(answer, gp, stress, step, frame)
        assert [round(answer[i] - v, 10) for i, v in enumerate(values)] == [0.] * 6, (frame, list(answer))

    # giveIPValue: the frame of the material status; giveGlobalIPValue: the global frame
    raw, glob = oofempy.FloatArray(), oofempy.FloatArray()
    elem.giveIPValue(raw, gp, stress, step)
    elem.giveGlobalIPValue(glob, gp, stress, step)
    assert abs(raw[5] + s * c) < 1.e-10 and abs(glob[0] - 1.) < 1.e-10
    problem.terminateAnalysis()


def test_ipframe_vtkmemory(tmp_path, monkeypatch):
    """The nodal stresses of the memory VTK export in the global frame (ipcs 0, the default) and in the frame of the
    material status (ipcs 2), for the problem of ipframe01.in (ZZ recovery of a uniform stress)."""
    monkeypatch.chdir(tmp_path)
    deck = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'tests', 'regression', 'sm', 'ipframe01.in')
    problem = oofempy.InstanciateProblem(oofempy.OOFEMTXTDataReader(deck), oofempy.problemMode.processor, False, None, False)
    problem.init()
    problem.solveYourself()
    c, s = math.cos(math.pi / 6.), 0.5
    for ipcs, sxx, sxy in ((0, 1., 0.), (2, c * c, -s * c)):
        vtk = oofempy.vtkmemory(1, problem, domain_all=True, tstep_all=True, dofman_all=True, element_all=True,
                                vars=(1,), stype=1, ipcs=ipcs, pythonExport=1)
        vtk.initialize()
        vtk.doOutput(problem.giveCurrentStep(False), False)
        stress = vtk.getExportRegions()[0].getInternalVertexValues(oofempy.InternalStateType.IST_StressTensor)
        # 3x3 tensors row by row: xx is component 0, xy component 1
        for row in stress:
            assert abs(row[0] - sxx) < 1.e-10 and abs(row[1] - sxy) < 1.e-10, (ipcs, list(row))
    problem.terminateAnalysis()
