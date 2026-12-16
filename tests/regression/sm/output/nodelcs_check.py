#!/usr/bin/env python3
#
# Checks the global components written by the export modules for the node with a local
# coordinate system of nodelcs01.in (inclined roller at node 2, rotated by 30 degrees):
#  - progress: the dof manager channels give the global displacement of node 2, the reaction
#    sums the global components (sum Rx = -0.3, the applied load at node 2; sum Ry = 1),
#  - vtkxml: the displacement and the external force (0.3, 0, 0) of node 2 in global components,
#  - matlab: the displacement and the reaction (-1/sqrt(3), 1) of node 2 in global components,
#  - dm: the displacement of node 2 in global components.
#
# Usage: nodelcs_check.py <output base name>   (e.g. nodelcs01.out)
#
import json
import math
import re
import sys
import xml.etree.ElementTree as ET

# global displacement of node 2 (along the rolling direction (cos 30, sin 30))
U2 = [-8.76119044e-03, -5.05827566e-03]
R2 = [-1. / math.sqrt(3.), 1.]


def close(a, b, rtol=1.e-6, atol=1.e-9):
    return abs(a - b) <= atol + rtol * abs(b)


def check(name, computed, expected, atol=1.e-9):
    if len(computed) != len(expected) or not all(close(c, e, atol=atol) for c, e in zip(computed, expected)):
        sys.exit(f'{name}: computed {computed}, expected {expected}')


def read(name):
    with open(name) as f:
        return f.read()


def main():
    base = sys.argv[1]

    # progress (JSON Lines): channels u2_D_u, u2_D_v, R_D_u, R_D_v
    steps = [r for r in map(json.loads, read(base + '.progress.jsonl').splitlines()) if r['type'] == 'step']
    check('progress', steps[-1]['values'], U2 + [-0.3, 1.])

    # vtkxml: point data of the piece, node 2 is the second point
    root = ET.parse(base + '.m3.1.vtu').getroot()
    arrays = {a.get('Name'): [float(v) for v in a.text.split()] for a in root.iter('DataArray') if a.get('Name')}
    check('vtkxml displacement', arrays['DisplacementVector'][3:6], U2 + [0.])
    check('vtkxml external force', arrays['LoadDisplacementVector'][3:6], [0.3, 0., 0.])

    # matlab: data.a{i} lists the DOF i of all nodes (6 decimals), ReactionForces{2} the reactions of node 2
    text = read(base.replace('.', '_') + '_m4_1.m')
    values = [[float(v) for v in re.search(r'data\.a\{%d\}=\[([^\]]*)\]' % i, text).group(1).split(',') if v.strip()]
              for i in (1, 2)]
    check('matlab displacement', [values[0][1], values[1][1]], U2, atol=1.e-6)  # printed with %f
    reaction = [float(v) for v in re.search(r'ReactionForces\.ReactionForces\{2\} = \[([^\]]*)\]', text).group(1).split()]
    check('matlab reaction', reaction, R2)

    # dm: "number x y z values of the DOFs" per node (6 significant digits)
    rows = {int(l.split()[0]): [float(v) for v in l.split()[4:]] for l in read(base + '.m5.1.dm').splitlines()
            if l.strip() and not l.startswith('%')}
    check('dm displacement', rows[2], U2, atol=1.e-7)
    print('OK: progress, vtkxml, matlab and dm values in global components')


if __name__ == '__main__':
    main()
