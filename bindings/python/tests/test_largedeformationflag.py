#
# StructuralMaterial.providesLargeDeformationResponse: false for a small strain material (the default), and a material
# written in python that defines its own large deformation response overrides it (the trampoline)
#
try: # installed
    import oofem as oofempy
except: # in-tree
    import oofempy
import os
import tempfile


class MyLargeStrainMaterial(oofempy.StructuralMaterial):
    def __init__(self, num, domain):
        oofempy.StructuralMaterial.__init__(self, num, domain)
    def providesLargeDeformationResponse(self):
        return True


def test_large_deformation_flag():
    out = os.path.join(tempfile.gettempdir(), "test_largedeformationflag.out")
    problem = oofempy.linearStatic(nSteps=1, outFile=out)
    domain = oofempy.domain(1, 1, problem, oofempy.domainType._1dTrussMode)
    problem.setDomain(1, domain, True)
    assert not oofempy.StructuralMaterial(1, domain).providesLargeDeformationResponse()
    assert MyLargeStrainMaterial(2, domain).providesLargeDeformationResponse()


if __name__ == "__main__":
    test_large_deformation_flag()
