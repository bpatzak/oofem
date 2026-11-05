#!/usr/bin/env python3
"""
Compares the THM element benchmarks with the client's symbolic input files (the CMT tree), at full
length, step by step.

For every case, the CMT input file is run as it is, in place: by default its fixed version
<deck>_fixed.in (see make_cases.py --write-fixed), with --original the original one. The THM input
file of the case is run to its full length (the benchmark is truncated, see its header), without
its checks. Both run in a temporary directory, which receives all their output; nothing is
written into the CMT tree. Their nodal unknowns are compared with compare_out.py.

Differences that follow from the fixes or from the adjustments of the benchmarks are reported as
expected, not as failures.

Usage: compare_full.py --source <CMT directory> --oofem <oofem executable> [--original]
                       [--tol 1e-6] [--jobs n] [--keep DIR] [case ...]
The python path must contain the oofem python module (the build directory), for the python
materials. Exit status 1 if any case differs unexpectedly.
"""

import argparse
import concurrent.futures
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from compare_out import read_out, compare  # noqa: E402
import make_cases  # noqa: E402

# cases whose benchmark differs from the CMT input file by an adjustment that changes the results
NOT_COMPARABLE = {
    'T51_Liakopoulos01': 'the CMT input file keeps the tangent (keeptangent), with which it does not converge; '
                         'the benchmark updates it',
}
# differences of the original CMT input files that the fixed ones remove
EXPECTED_ORIGINAL = {
    'T51_Liakopoulos01': 'PETSc solver',
    'T54_Autoclave': 'terms 31-33 integrated with 1 point',
}
for c in make_cases.CASES:
    if c.startswith('T52_Liakopoulos'):
        EXPECTED_ORIGINAL[c] = 'integrals 16, 17 (temperature terms of the fluid mass balances) not scaled'

QUANTITY_DOF = {'Displacements': 1, 'Pressure': 11, 'Pressure2': 55, 'Temperature': 10,
                'Concentration1': 14, 'Concentration2': 56}


def full_length(text):
    """Returns the THM input file with the full final time and without the error checks."""
    lines = text.split('\n')
    full = None
    for l in lines:
        m = re.match(r'#\s*truncated to \d+ steps; full length: finalt (\S+)', l)
        if m:
            full = m.group(1)
    out = []
    in_check = False
    for l in lines:
        if l.startswith('#%BEGIN_CHECK%'):
            in_check = True
        if not in_check and l.strip() != 'errorcheck':
            if l.strip().startswith('mpmnonstationaryproblem'):
                if full:
                    l = re.sub(r'\bfinalt\s+\S+', 'finalt ' + full, l)
                l = re.sub(r'\bnmodules\s+1\b', 'nmodules 0', l)
            out.append(l)
        if l.startswith('#%END_CHECK%'):
            in_check = False
    return '\n'.join(out)


def run(cwd, deck, oofem, pythonpath):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1',
               PYTHONPATH=pythonpath + os.pathsep + os.environ.get('PYTHONPATH', ''))
    t0 = time.time()
    r = subprocess.run([oofem, '-f', deck], cwd=cwd, capture_output=True, text=True, env=env)
    with open(os.path.join(cwd, 'oofem.log'), 'w') as f:
        f.write(r.stdout + r.stderr)
    return r.returncode, time.time() - t0


def output_file(cwd, deck):
    """The output file of a run: the first record of the input file (with a carriage return, if the file has one)."""
    with open(deck, newline='') as f:
        name = f.readline().rstrip('\n')
    for n in (name, name.rstrip('\r')):
        if os.path.exists(os.path.join(cwd, n)):
            return os.path.join(cwd, n)
    return os.path.join(cwd, name.strip())


def dofmap_of(deck):
    """Renumbering of the dofs of a symbolic input file to those of the THM elements."""
    dofmap = {}
    with open(deck) as f:
        for l in f:
            m = re.match(r'\s*Variable\s.*quantity\s+"(\w+)".*?dofs\s+1\s+(\d+)', l)
            if m and 'dualto' not in l:
                dofmap[int(m.group(2))] = QUANTITY_DOF[m.group(1)]
    return dofmap


def run_case(case, source, oofem, tol, original, keep):
    src, modules, truncation, base = make_cases.CASES[case]
    deck = os.path.join(source, src if original else make_cases.fixed_path(src))
    thm = os.path.join(HERE, case, base + '_thm.in')
    work = os.path.join(keep, case) if keep else tempfile.mkdtemp(prefix='thm_cmp_')
    report = []
    try:
        dirs = {k: os.path.join(work, k) for k in ('cmt', 'thm')}
        for d in dirs.values():
            os.makedirs(d, exist_ok=True)
        # the CMT input file, in place
        rc, dt = run(dirs['cmt'], deck, oofem, os.path.dirname(deck))
        report.append('  %s: %s, %.1f s' % (os.path.relpath(deck, source), 'ok' if rc == 0 else 'FAILED (%d)' % rc, dt))
        # the THM input file, at full length
        with open(thm) as f:
            text = full_length(f.read())
        with open(os.path.join(dirs['thm'], base + '_thm.in'), 'w') as f:
            f.write(text)
        rc2, dt = run(dirs['thm'], base + '_thm.in', oofem, os.path.join(HERE, case))
        report.append('  %s_thm.in (full length): %s, %.1f s' % (base, 'ok' if rc2 == 0 else 'FAILED (%d)' % rc2, dt))

        expected = NOT_COMPARABLE.get(case) or ( EXPECTED_ORIGINAL.get(case) if original else None )
        if rc or rc2:
            status = 'expected difference (%s)' % expected if expected else 'FAILED'
            return status, '\n'.join(report)

        worst, scale, n, steps = compare(read_out(output_file(dirs['cmt'], deck)),
                                         read_out(os.path.join(dirs['thm'], base + '_thm.out')), dofmap_of(deck))
        differs = n == 0
        report.append('  %d values compared, %d steps' % (n, len(steps)))
        for dof in sorted(worst):
            diff = worst[dof][0]
            if scale[dof] < 1e-12:
                note = '  (numerically zero field)'
            elif diff > tol:
                note = '  <-- exceeds %g' % tol
                differs = True
            else:
                note = ''
            report.append('  dof %3d: max relative difference %.3e%s' % (dof, diff, note))
        if not differs:
            status = 'ok'
        elif expected:
            status = 'expected difference (%s)' % expected
        else:
            status = 'DIFFERS'
        return status, '\n'.join(report)
    finally:
        if not keep:
            shutil.rmtree(work, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--source', required=True, help='directory with the client symbolic input files (CMT)')
    ap.add_argument('--oofem', required=True)
    ap.add_argument('--original', action='store_true', help='compare with the original CMT input files, not the fixed ones')
    ap.add_argument('--tol', type=float, default=1e-6)
    ap.add_argument('--jobs', type=int, default=1, help='number of cases compared in parallel')
    ap.add_argument('--keep', help='keep the runs in this directory')
    ap.add_argument('cases', nargs='*')
    args = ap.parse_args()
    cases = args.cases or [c for c in make_cases.CASES if os.path.isdir(os.path.join(HERE, c))]
    source, oofem = os.path.abspath(args.source), os.path.abspath(args.oofem)
    keep = os.path.abspath(args.keep) if args.keep else None
    failed = False
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for case, (status, rep) in zip(cases, ex.map(lambda c: run_case(c, source, oofem, args.tol, args.original, keep), cases)):
            failed = failed or status in ('DIFFERS', 'FAILED')
            print('%s: %s\n%s' % (case, status, rep), flush=True)
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
