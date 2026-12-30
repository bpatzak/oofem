#!/usr/bin/env python3
#
# Checks the integration point export (gpexportmodule) of gpexport_shell01.in: tr_shell01 (element 1) and tr_shell02
# (element 2), two triangles of legs 1 in the plane z = 0.5 (element 1 with its right angle at (0, 0), element 2 at
# (2, 0)), under uniform membrane strains: at every point the shell forces (IST_ShellForceTensor, 10) are n_x = 0.1,
# n_y = 0.2, n_xy = 0.05 and the moments (IST_ShellMomentTensor, 9) are zero. Each element has its 4 points, their
# weights sum to the area 0.5, their coordinates lie in the element (z = 0.5). The export wrote nothing for these
# composite elements before.
#
# A line: element, material (-1), rule, point, weight, then the number of coordinates and the coordinates, then for
# each variable its size and values.
#
# Usage: gpexport_check.py <gp file>   (gpexport_shell01.out.m0.1.gp)
#
import sys

FORCES = [0.1, 0.2, 0., 0., 0., 0.05]
MOMENTS = [0.] * 6
ORIGIN = {1: (0., 0.), 2: (2., 0.)}


def fail(msg):
    sys.exit(msg)


points = {}
with open(sys.argv[1]) as f:
    for line in f:
        if line.lstrip().startswith('%'):
            continue
        v = line.split()
        if not v:
            continue
        el, gp, weight = int(v[0]), int(v[3]), float(v[4])
        nc = int(v[5])
        coords = [float(x) for x in v[6:6 + nc]]
        pos = 6 + nc
        values = []
        while pos < len(v):
            n = int(v[pos])
            values.append([float(x) for x in v[pos + 1:pos + 1 + n]])
            pos += 1 + n
        points.setdefault(el, []).append((gp, weight, coords, values))

if sorted(points) != [1, 2]:
    fail(f'elements {sorted(points)} exported, expected [1, 2]')
for el, pts in points.items():
    if len(pts) != 4:
        fail(f'element {el}: {len(pts)} points, expected 4')
    if abs(sum(p[1] for p in pts) - 0.5) > 1.e-6:
        fail(f'element {el}: the weights sum to {sum(p[1] for p in pts)}, expected the area 0.5')
    x0, y0 = ORIGIN[el]
    for gp, weight, coords, values in pts:
        x, y, z = coords
        if abs(z - 0.5) > 1.e-6 or x < x0 - 1.e-9 or y < y0 - 1.e-9 or ( x - x0 ) + ( y - y0 ) > 1. + 1.e-9:
            fail(f'element {el}, point {gp}: coordinates {coords} not in the element')
        if len(values) != 2:
            fail(f'element {el}, point {gp}: {len(values)} variables, expected 2')
        for name, computed, expected in ( ('forces', values[0], FORCES), ('moments', values[1], MOMENTS) ):
            if len(computed) != 6 or any(abs(c - e) > 1.e-6 for c, e in zip(computed, expected)):
                fail(f'element {el}, point {gp}: {name} {computed}, expected {expected}')
print('OK: the integration points of tr_shell01 and tr_shell02 are exported')
