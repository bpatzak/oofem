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
# For recovery04 (two MPI ranks, rank 0 without the value): ZZ and SPR give the damage of element 1 at the nodes
# x = 1, 2 of both ranks (rank 0 gets them from rank 1) and zero at x = 0.
#
# For recovery05 (the same with triangles): nodal averaging (m0) and ZZ (m1).
# For recovery06 (two ranks, both with the value) and recovery07 (two ranks, values of different sizes): nodal
# averaging (m0), ZZ (m1) and SPR (m2); recovery06: the damage at all nodes of both ranks; recovery07: zero at the
# nodes of rank 0 (MisesMat, size 1), the damage tensor at the nodes of rank 1 (idm1, size 6).
#
# Usage: recovery_check.py <output base name>   (recovery01.out, recovery02.out or recoveryNN.oofem.out with NN
#                                                04 to 07)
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


def main_parallel(base):
    # one file per rank: <base>.<rank>_<rank, 3 digits>.m<module>.1.vtu
    ranks = [pieces(f'{base}.{rank}_{rank:03d}.m0.1.vtu')[0] for rank in (0, 1)]
    omega = ranks[1][1][('CellData', 'IST_DamageScalar')][0]
    if not 0.1 < omega < 0.9:
        sys.exit(f'unexpected damage of element 1: {omega}')
    methods = ((0, 'nodal averaging'), (1, 'ZZ')) if base.startswith('recovery05') else ((0, 'ZZ'), (1, 'SPR'))
    for module, method in methods:
        for rank in (0, 1):
            x, arrays = pieces(f'{base}.{rank}_{rank:03d}.m{module}.1.vtu')[0]
            values = arrays[('PointData', 'IST_DamageScalar')]
            for xn, value in zip(x, values):
                check(f'{method}, rank {rank}, node at x = {xn}', [value], [omega if xn > 0.5 else 0.])
    print(f'OK: {methods[0][1]} and {methods[1][1]} exchange the values of the shared nodes with a rank without the value')


def main_parallel_both(base):
    # one file per rank: <base>.<rank>_<rank, 3 digits>.m<module>.1.vtu
    files = lambda module, rank: f'{base}.{rank}_{rank:03d}.m{module}.1.vtu'
    if base.startswith('recovery06'):
        name, size = 'IST_DamageScalar', 1
    else:
        name, size = 'IST_DamageTensor', 9
    reference = pieces(files(0, 1))[0][1][('CellData', name)][0:size]
    if not 0.1 < reference[0] < 0.9:
        sys.exit(f'unexpected damage of rank 1: {reference}')
    # recovery07: rank 0 (MisesMat) has the value with another size, all zero
    expected = {0: reference if size == 1 else [0.] * size, 1: reference}
    for module, method in ((0, 'nodal averaging'), (1, 'ZZ'), (2, 'SPR')):
        for rank in (0, 1):
            x, arrays = pieces(files(module, rank))[0]
            values = arrays[('PointData', name)]
            for inode, xn in enumerate(x):
                check(f'{method}, rank {rank}, {name}, node at x = {xn}', values[size * inode:size * inode + size], expected[rank])
    print(f'OK: nodal averaging, ZZ and SPR of {name} in parallel')


def main():
    base = sys.argv[1]
    if base.startswith('recovery06') or base.startswith('recovery07'):
        main_parallel_both(base)
        return
    if base.startswith('recovery04') or base.startswith('recovery05'):
        main_parallel(base)
        return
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
