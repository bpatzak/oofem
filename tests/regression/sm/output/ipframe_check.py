#!/usr/bin/env python3
#
# Checks the integration point values written by the export modules in their frames (ipcs, regionipcs) for
# ipframe04.in (two LinQuad3DPlaneStress elements in a plane rotated by 30 degrees about the global y axis,
# uniaxial stress 1 along the element x axis e1 = (c, 0, s); element 2 with matcs, material axes at 30 degrees to
# e1 in the element plane):
#  - vtkxml module 1 (ZZ recovery): region 1 (element 1) in the global frame, region 2 (element 2) in the element
#    frame; nodal, cell and integration point (ipvars) stresses; the material x axis of element 2 (matcs) and of
#    element 1 (no matcs, no lcs: the global x axis, the lcs fallback),
#  - vtkxml module 2 (SPR recovery): element 2 in the frame of the material status,
#  - json export: the stresses in the element frame.
# and for ipframe05.in (the plane stress square of ipframe01 as two triangles with matcs, uniaxial stress 1):
#  - vtkxml modules 1 and 2 (nodal averaging): the nodal stresses in the global frame, (1, 0, ...), and in the
#    frame of the material status.
# VTK writes the tensors as 3x3 matrices (row by row).
#
# Usage: ipframe_check.py <output base name>   (ipframe04.out or ipframe05.out)
#
import json
import math
import sys
import xml.etree.ElementTree as ET

C, S = math.cos(math.pi / 6.), 0.5
# stress tensors as 3x3 matrices, row by row
GLOBAL = [C * C, 0., C * S, 0., 0., 0., C * S, 0., S * S]
ELEMENT = [1., 0., 0., 0., 0., 0., 0., 0., 0.]
MATERIAL = [0.75, -C * S, 0., -C * S, 0.25, 0., 0., 0., 0.]


def check(name, computed, expected, atol=1.e-6):
    # VTK writes 6 significant digits
    if len(computed) != len(expected) or any(abs(c - e) > atol for c, e in zip(computed, expected)):
        sys.exit(f'{name}: computed {computed}, expected {expected}')


def pieces(name):
    """Returns per piece a dict {(PointData|CellData, array name): values}."""
    result = []
    for piece in ET.parse(name).getroot().iter('Piece'):
        arrays = {}
        for section in ('PointData', 'CellData'):
            for data in piece.iter(section):
                for array in data.iter('DataArray'):
                    arrays[(section, array.get('Name'))] = [float(v) for v in array.text.split()]
        result.append(arrays)
    return result


def check_nodal(name, values, expected):
    for inode in range(len(values) // 9):
        check(f'{name}, node {inode + 1}', values[9 * inode:9 * inode + 9], expected)


def main_averaging(base):
    check_nodal('module 1 (global)', pieces(base + '.m0.1.vtu')[0][('PointData', 'IST_StressTensor')], ELEMENT)
    check_nodal('module 2 (material)', pieces(base + '.m1.1.vtu')[0][('PointData', 'IST_StressTensor')], MATERIAL)
    print('OK: vtkxml nodal averaging in the global and material frames')


def main():
    base = sys.argv[1]
    if base.startswith('ipframe05'):
        main_averaging(base)
        return

    p = pieces(base + '.m0.1.vtu')
    for ipiece, expected in ((0, GLOBAL), (1, ELEMENT)):
        nodal = p[ipiece][('PointData', 'IST_StressTensor')]
        for inode in range(len(nodal) // 9):
            check(f'module 1, region {ipiece + 1}, node {inode + 1}', nodal[9 * inode:9 * inode + 9], expected)
        check(f'module 1, region {ipiece + 1}, cell', p[ipiece][('CellData', 'IST_StressTensor')], expected)
    # element 1 has no matcs and no lcs: the lcs of the element, i.e. the global x axis
    check('module 1, material x axis of element 1 (no matcs, no lcs)', p[0][('CellData', 'IST_MaterialOrientation_x')], [1., 0., 0.])
    check('module 1, material x axis of element 2', p[1][('CellData', 'IST_MaterialOrientation_x')], [C * C, S, C * S])

    gp = pieces(base + '.m0.1.gp.vtu')
    for ipiece, expected in ((0, GLOBAL), (1, ELEMENT)):
        values = gp[ipiece][('PointData', 'IST_StressTensor')]
        for igp in range(len(values) // 9):
            check(f'module 1 ipvars, region {ipiece + 1}, point {igp + 1}', values[9 * igp:9 * igp + 9], expected)

    p = pieces(base + '.m1.1.vtu')
    nodal = p[0][('PointData', 'IST_StressTensor')]
    for inode in range(len(nodal) // 9):
        check(f'module 2 (SPR), node {inode + 1}', nodal[9 * inode:9 * inode + 9], MATERIAL)
    check('module 2, cell', p[0][('CellData', 'IST_StressTensor')], MATERIAL)

    with open(base + '.m2.jsonl') as f:
        steps = [r for r in map(json.loads, f) if r['kind'] == 'step']
    for domain in steps[-1]['domains']:
        for elem in domain['elements']:
            for rule in elem['integration_rules']:
                for point in rule['gps']:
                    check(f'json export, element {elem["number"]}', point['IST_StressTensor'], [1., 0., 0., 0., 0., 0.], 1.e-10)
    print('OK: vtkxml (ZZ, SPR, cells, ipvars, material axes) and json export values in their frames')


if __name__ == '__main__':
    main()
