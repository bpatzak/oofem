#!/usr/bin/env python3
#
# Checks the nodal recovery of recovery01.in: in a region, the elements that do not have the recovered value
# (IsoLE, IST_DamageScalar) or have it with another size (MisesMat, IST_DamageTensor of size 1 against 6) must not
# count. The nodes of element 1 (x = 1 and x = 2) get the damage of element 1, taken from the cell data of
# module 1; the other nodes (x = 0 and x = 3) are undetermined and written as zero.
# Modules: 1 ZZ (m0), 2 SPR (m1); PlaneStress2d has no nodal averaging. VTK writes the tensors as 3x3 matrices
# (row by row).
#
# For recovery02.in (a region of only the IsoLE element, no damage values): ZZ and SPR give zero at all nodes.
#
# Usage: recovery_check.py <output base name>   (recovery01.out or recovery02.out)
#
import sys
import xml.etree.ElementTree as ET


def check(name, computed, expected, atol=1.e-5):
    # VTK writes 6 significant digits
    if len(computed) != len(expected) or any(abs(c - e) > atol for c, e in zip(computed, expected)):
        sys.exit(f'{name}: computed {computed}, expected {expected}')


def pieces(name):
    """Returns per piece the point x coordinates and a dict {(PointData|CellData, array name): values}."""
    result = []
    for piece in ET.parse(name).getroot().iter('Piece'):
        arrays = {}
        for section in ('PointData', 'CellData'):
            for data in piece.iter(section):
                for array in data.iter('DataArray'):
                    arrays[(section, array.get('Name'))] = [float(v) for v in array.text.split()]
        points = [float(v) for v in next(piece.iter('Points')).find('DataArray').text.split()]
        result.append((points[0::3], arrays))
    return result


def main_novalue(base):
    for module, method in ((0, 'ZZ'), (1, 'SPR')):
        x, arrays = pieces(f'{base}.m{module}.1.vtu')[0]
        for name, size in (('IST_DamageScalar', 1), ('IST_DamageTensor', 9)):
            values = arrays[('PointData', name)]
            check(f'{method}, {name}', values, [0.] * (size * len(x)))
    print('OK: ZZ and SPR give zero in a region without the value')


def main():
    base = sys.argv[1]
    if base.startswith('recovery02'):
        main_novalue(base)
        return
    reference = pieces(base + '.m0.1.vtu')
    # damage of element 1, the first cell of both regions
    omega = reference[0][1][('CellData', 'IST_DamageScalar')][0]
    tensor = reference[1][1][('CellData', 'IST_DamageTensor')][0:9]
    if not 0.1 < omega < 0.9 or abs(tensor[0] - omega) > 1.e-5:
        sys.exit(f'unexpected damage of element 1: {omega}, {tensor}')

    for module, method in ((0, 'ZZ'), (1, 'SPR')):
        p = pieces(f'{base}.m{module}.1.vtu')
        for ipiece, name, size, expected in ((0, 'IST_DamageScalar', 1, [omega]), (1, 'IST_DamageTensor', 9, tensor)):
            x, arrays = p[ipiece]
            values = arrays[('PointData', name)]
            for inode, xn in enumerate(x):
                exp = expected if 0.5 < xn < 2.5 else [0.] * size
                check(f'{method}, region {ipiece + 1}, {name}, node at x = {xn}', values[size * inode:size * inode + size], exp)
    print('OK: ZZ and SPR ignore the elements without the value or with another size')


if __name__ == '__main__':
    main()
