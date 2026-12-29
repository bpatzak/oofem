#
# Set.giveEdgeLoadList: the element edges an edge load given by a set acts on. The element edges (elementedges) and
# the element boundaries (elementboundaries) of two dimensional elements, whose boundaries are their edges; a
# boundary of a 3D element is a surface, not an edge (an error)
#
try: # installed
    import oofem as oofempy
    from oofem import util
except: # in-tree
    import oofempy
    import util
import os
import tempfile

import pytest


def test_edge_load_list():
    out = os.path.join(tempfile.gettempdir(), "test_edgeloadlist.out")
    problem = oofempy.linearStatic(nSteps=1, outFile=out)
    domain = oofempy.domain(1, 1, problem, oofempy.domainType._3dMode)
    problem.setDomain(1, domain, True)
    coords = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.),
              (0., 0., 1.), (1., 0., 1.), (1., 1., 1.), (0., 1., 1.)]
    nodes = [oofempy.node(i + 1, domain, coords=c) for i, c in enumerate(coords)]
    # element 1 a plane stress quad (its boundaries are edges), element 2 a brick (its boundaries are surfaces)
    e1 = oofempy.planestress2d(1, domain, nodes=(1, 2, 3, 4), mat=1, crossSect=1)
    e2 = oofempy.lspace(2, domain, nodes=(5, 6, 7, 8, 1, 2, 3, 4), mat=1, crossSect=1)
    s1 = oofempy.createSet(1, domain, elementboundaries=(1, 2))
    s2 = oofempy.createSet(2, domain, elementedges=(2, 5), elementboundaries=(1, 3))
    s3 = oofempy.createSet(3, domain, elementboundaries=(2, 1))
    util.setupDomain(domain, nodes, (e1, e2), (), (), (), (), (), (s1, s2, s3))

    # the boundary 2 of the quad is its edge 2
    assert list(s1.giveEdgeLoadList()) == [1, 2]
    # the element edges first, then the boundaries of 2D elements
    assert list(s2.giveEdgeLoadList()) == [2, 5, 1, 3]
    # a surface of the brick
    with pytest.raises(Exception):
        s3.giveEdgeLoadList()


if __name__ == "__main__":
    test_edge_load_list()
