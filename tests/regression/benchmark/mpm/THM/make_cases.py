#!/usr/bin/env python3
"""
Writes the fixed CMT input files and regenerates the THM benchmark cases from them.

The client's symbolic input files (the CMT tree) have a few slips, fixed in copies written next to
the originals as <deck>_fixed.in (--write-fixed); the originals are left untouched:
  - Task 5.2 Liakopoulos decks: the temperature terms 16 and 17 of the fluid mass balances are
    scaled (factor 1.e9) as the rest of those equations;
  - Task 5.4 Autoclave: terms 31-33 are integrated with 2 points (nip 2), as all other terms;
  - Task 5.1 Liakopoulos01: the direct solver (smtype 1 lstype 0) instead of PETSc;
  - trailing comments of records (unread tokens to oofem) are moved onto lines of their own, and
    the temperature of the Phase decks is moved from dof 3 (D_w) to dof 10 (T_f).
The output file of a fixed deck is <name>_fixed.out, so that running it in place does not overwrite
the output of the original.

For every case in CASES (default mode), from the fixed input file:
  1. The test adjustments are applied (adjust): no profile dumps (debug 0), no element output,
     Liakopoulos01 without keeptangent (it does not converge with it), the PureDiffusion initial
     condition on dof 56 (c2) instead of 60. Long runs are truncated to the number of steps given in
     CASES, by moving the final time; the full final time is recorded in the header, for
     compare_full.py.
  2. It is converted into an input file using the THM elements (tools/symbolic2thm.py),
     <case>/<base>_thm.in.
  3. The symbolic input file is run in a temporary directory; the nodal values of its output at a
     few steps become the check section (#%BEGIN_CHECK%) of the THM input file, which therefore
     reproduces the symbolic formulation.
  4. The THM input file is run with the checks, which must pass.

Usage: make_cases.py --source <CMT directory> --oofem <oofem executable> [--write-fixed] [case ...]
The python path must contain the oofem python module (the build directory), for the python
materials.
"""

import argparse
import concurrent.futures
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'tools'))
sys.path.insert(0, HERE)
import symbolic2thm  # noqa: E402
from compare_out import read_out  # noqa: E402

# case: (source input file, python modules, truncation, base name). A truncated case keeps the
# given number of steps, by a final time between that step and the next (the times follow from the
# time step function of the input file); None keeps all.
CASES = {
    'T51_test01': ('Task_5.1/test01.in', [], None, 'test01'),
    'T51_test02': ('Task_5.1/test02.in', [], None, 'test02'),
    'T51_test03': ('Task_5.1/test03.in', [], None, 'test03'),
    'T51_Liakopoulos01_benchmark': ('Task_5.1/Liakopoulos01_benchmark.in', ['Task_5.1/Liakopoulos01Material.py'], (150, 673.6020245), 'Liakopoulos01_benchmark'),
    'T52_Aboustit': ('Task_5.2/Aboustit/Aboustit01_regression.in', ['Task_5.2/Aboustit/Liakopoulos02Material.py'], (150, 3151.1), 'Aboustit01'),
    'T53_PureDiffusion': ('Task_5.3/PureDiffusion/diffusion.in', ['Task_5.3/PureDiffusion/Liakopoulos02Material.py'], None, 'PureDiffusion'),
    'T53_OgataBanks': ('Task_5.3/OgataBanks/test.in.in', ['Task_5.3/OgataBanks/Liakopoulos02Material.py'], (40, 405.0), 'OgataBanks'),
    'T53_ReactionKinetics': ('Task_5.3/NonlinearReactionKinetics/batchReactor.in',
                             ['Task_5.3/NonlinearReactionKinetics/Liakopoulos02Material.py'], None, 'ReactionKinetics'),
    'T53_AdvDiffReaction': ('Task_5.3/AdvectionDiffusionReaction/test.in',
                            ['Task_5.3/AdvectionDiffusionReaction/Liakopoulos02Material.py'], (40, 4050.0), 'AdvDiffReaction'),
    'T54_Swell': ('Task_5.4/task5.4_swell_test.in', ['Task_5.4/Liakopoulos02Material.py'], None, 'Swell'),
    'T54_Autoclave': ('Task_5.4/AutoclaveTest/Task5.4_autoclave_test.in', ['Task_5.4/AutoclaveTest/Liakopoulos02Material.py'], None, 'Autoclave'),
    'T54_Transport': ('Task_5.4/TransportTest/task5.4_transport_test.in', ['Task_5.4/TransportTest/Liakopoulos02Material.py'], (400, 400.5), 'Transport'),
}

# Cases left out of the benchmarks (see README.md), made only when named on the command line; their
# CMT input files are still fixed by --write-fixed.
PENDING = {
    # Task 5.1 and 5.2 Liakopoulos decks not used in the THM formulation report (intermediate stages
    # of the formulation); the report's Liakopoulos benchmark is T51_Liakopoulos01_benchmark
    'T51_Liakopoulos01': ('Task_5.1/Liakopoulos01.in', ['Task_5.1/Liakopoulos01Material.py'], None, 'Liakopoulos01'),
    'T52_Liakopoulos_Validation': ('Task_5.2/Non-isothermal-Liakopoulos/Validation/Liakopoulos01_Phase1_Regression.in',
                                   ['Task_5.2/Non-isothermal-Liakopoulos/Validation/Liakopoulos02Material.py'], (300, 20.5), 'Liakopoulos_Validation'),
    'T52_Liakopoulos_Phase1a': ('Task_5.2/Non-isothermal-Liakopoulos/Phase1-a/Liakopoulos01_Phase1_Regression.in',
                                ['Task_5.2/Non-isothermal-Liakopoulos/Phase1-a/Liakopoulos02Material.py'], (150, 673.6020245), 'Liakopoulos_Phase1a'),
    'T52_Liakopoulos_Phase1t': ('Task_5.2/Non-isothermal-Liakopoulos/Phase1-t/Liakopoulos01_Phase1_Regression.in',
                                ['Task_5.2/Non-isothermal-Liakopoulos/Phase1-t/Liakopoulos02Material.py'], (150, 673.6020245), 'Liakopoulos_Phase1t'),
    'T52_Liakopoulos_Phase2': ('Task_5.2/Non-isothermal-Liakopoulos/Phase2/Liakopoulos01_Phase1_Regression.in',
                               ['Task_5.2/Non-isothermal-Liakopoulos/Phase2/Liakopoulos02Material.py'], (150, 673.6020245), 'Liakopoulos_Phase2'),
    'T52_Liakopoulos_Phase3': ('Task_5.2/Non-isothermal-Liakopoulos/Phase3/Liakopoulos01_Phase1_Regression.in',
                               ['Task_5.2/Non-isothermal-Liakopoulos/Phase3/Liakopoulos02Material.py'], (150, 161.43838), 'Liakopoulos_Phase3'),
    'T52_Liakopoulos_Phase4': ('Task_5.2/Non-isothermal-Liakopoulos/Phase4/Liakopoulos01_Phase1_Regression.in',
                               ['Task_5.2/Non-isothermal-Liakopoulos/Phase4/Liakopoulos02Material.py'], (150, 161.43838), 'Liakopoulos_Phase4'),
    # the Newton iterations do not converge from step 1 on (pressures oscillate between two states)
    'T52_Liakopoulos_Phase1u': ('Task_5.2/Non-isothermal-Liakopoulos/Phase1-u/Liakopoulos01_Phase1_Regression.in',
                                ['Task_5.2/Non-isothermal-Liakopoulos/Phase1-u/Liakopoulos02Material.py'], (150, 673.6020245), 'Liakopoulos_Phase1u'),
}

# relative tolerance of the checks, with respect to the largest magnitude of the dof
CHECK_TOLERANCE = 1e-5


def fixed_path(src):
    """Path of the fixed copy of a CMT input file: <deck>_fixed.in next to it."""
    return re.sub(r'\.in$', '', src) + '_fixed.in'


def move_trailing_comment(l, out):
    """Moves a trailing comment of a record onto a line of its own (appended to out); returns the record."""
    s = l.strip()
    if s and not s.startswith('#') and '#' in l and l.count('"') % 2 == 0:
        q = False
        for k, ch in enumerate(l):
            if ch == '"':
                q = not q
            elif ch == '#' and not q:
                out.append('# ' + l[k + 1:].strip())
                return l[:k].rstrip()
    return l


def cmt_fix(case, text):
    """The fixes of a CMT input file (see the module documentation), giving its <deck>_fixed.in."""
    lines = text.replace('\r', '').split('\n')
    out = []
    for i, l in enumerate(lines):
        if i == 0:
            out.append(re.sub(r'(\.out)?$', '_fixed.out', l.strip(), count=1))
            continue
        l = move_trailing_comment(l, out)
        s = l.strip()
        if s.startswith('mpmnonstationaryproblem') and case == 'T51_Liakopoulos01':
            l = l.replace('smtype 7 lstype 3', 'smtype 1 lstype 0')
        if case.startswith('T52_Liakopoulos'):
            m = re.match(r'(Integral\s+(16|17)\s+domain\s+1\s+set\s+1\s+term\s+\d+)\s*$', s)
            if m:
                l = m.group(1) + ' factor 1.e9'
        if case == 'T54_Autoclave':
            m = re.match(r'SymbolicTerm\s+(31|32|33)\s', s)
            if m and ' nip ' not in l:
                l = l.rstrip() + ' nip 2'
        if case.startswith('T52_Liakopoulos_Phase'):
            # temperature on dof 3 (D_w) -> 10 (T_f); dof 3 carries nothing else in these files
            if re.match(r'(Variable|boundarycondition|initialcondition|nodalload)\b', s, re.I) or s.startswith('mpmnonstationaryproblem'):
                l = re.sub(r'\b(dofs|ccdg\d+)\s+(\d+)((?:\s+\d+)*)',
                           lambda m: '%s %s %s' % (m.group(1), m.group(2), ' '.join('10' if x == '3' else x for x in m.group(3).split())), l)
        out.append(l)
    while out and not out[-1].strip():
        out.pop()
    return '\n'.join(out) + '\n'


def adjust(case, text):
    """The adjustments of a fixed CMT input file for a benchmark (see the module documentation)."""
    out = []
    in_check = False
    for l in text.replace('\r', '').split('\n'):
        s = l.strip()
        # check sections of the original files (data extraction) are replaced
        if s.startswith('#%BEGIN_CHECK%'):
            in_check = True
        if in_check:
            in_check = not s.startswith('#%END_CHECK%')
            continue
        if s.startswith('mpmnonstationaryproblem'):
            l = re.sub(r'\bdebug\s+1\b', 'debug 0', l)
            if case == 'T51_Liakopoulos01':
                l = l.replace(' keeptangent ', ' ')
        if s.startswith('outputmanager'):
            l = l.replace(' element_all', '')
        if case == 'T53_PureDiffusion' and s.startswith('initialcondition 3'):
            l = l.replace('dofs 2 14 60', 'dofs 2 14 56')
        out.append(l)
    if case == 'T52_Liakopoulos_Phase1u':
        out = fix_phase1u(out)
    return '\n'.join(out)


def write_fixed(case, source):
    src = {**CASES, **PENDING}[case][0]
    with open(os.path.join(source, src), newline='') as f:
        text = f.read()
    dest = os.path.join(source, fixed_path(src))
    with open(dest, 'w', newline='\n') as f:
        f.write(cmt_fix(case, text))
    return '%s: %s' % (case, fixed_path(src))


def fix_phase1u(lines):
    """
    Phase1-u fixes the displacement of all nodes. The cells are given with their inner nodes (at
    the midpoints, where the symbolic formulation would generate them), so that the displacement
    can be fixed there too, in a set of all nodes.
    """
    coords, out, extra = {}, [], []
    for l in lines:
        m = re.match(r'\s*node\s+(\d+)\s+coords\s+3\s+(\S+)\s+(\S+)\s+(\S+)', l, re.I)
        if m:
            coords[int(m.group(1))] = [float(m.group(k)) for k in (2, 3, 4)]
    nn = max(coords)
    nnodes, nsets = nn, None
    for l in lines:
        m = re.match(r'(\s*l1\s+\d+\s+nodes\s+)2\s+(\d+)\s+(\d+)(.*)', l, re.I)
        if m:
            a, b = int(m.group(2)), int(m.group(3))
            nn += 1
            extra.append('node %d coords 3 %s' % (nn, ' '.join(repr(0.5 * (x + y)) for x, y in zip(coords[a], coords[b]))))
            l = '%s3 %d %d %d%s' % (m.group(1), a, b, nn, m.group(4))
        out.append(l)
    last = max(i for i, l in enumerate(out) if re.match(r'\s*node\s', l, re.I))
    out[last + 1:last + 1] = extra
    for i, l in enumerate(out):
        if l.startswith('ndofman'):
            nsets = int(re.search(r'\bnset\s+(\d+)', l).group(1))
            l = re.sub(r'\bndofman\s+\d+', 'ndofman %d' % nn, l)
            out[i] = re.sub(r'\bnset\s+\d+', 'nset %d' % (nsets + 1), l)
        elif re.match(r'boundarycondition\s+\d+.*\bdofs\s+1\s+1\b', l):
            out[i] = re.sub(r'\bset\s+\d+', 'set %d' % (nsets + 1), l)
    last = max(i for i, l in enumerate(out) if re.match(r'set\s', l))
    out.insert(last + 1, 'set %d noderanges {(1 %d)}' % (nsets + 1, nn))
    return out


def analysis_index(lines):
    idx = [i for i, l in enumerate(lines) if l.strip() and not l.lstrip().startswith('#')]
    return idx[2]


def set_finalt(lines, finalt):
    i = analysis_index(lines)
    lines[i] = re.sub(r'\bfinalt\s+\S+', 'finalt %s' % repr(finalt), lines[i])


def add_checks(lines, checks):
    """Adds the error checking module and the check section."""
    i = analysis_index(lines)
    lines[i] = re.sub(r'\bnmodules\s+\d+', 'nmodules 1', lines[i])
    lines.insert(i + 1, 'errorcheck')
    while lines and not lines[-1].strip():
        lines.pop()
    lines += ['#%BEGIN_CHECK%'] + checks + ['#%END_CHECK%']


def run(d, deck, oofem):
    r = subprocess.run([oofem, '-f', deck], cwd=d, capture_output=True, text=True,
                       env=dict(os.environ, PYTHONPATH=d + os.pathsep + os.environ.get('PYTHONPATH', '')))
    with open(os.path.join(d, deck[:-3] + '.log'), 'w') as f:
        f.write(r.stdout + r.stderr)
    return r.returncode, r.stdout + r.stderr


def make_case(case, source, oofem):
    src, modules, truncation, base = {**CASES, **PENDING}[case]
    fixed = os.path.join(source, fixed_path(src))
    if not os.path.exists(fixed):
        raise RuntimeError('%s: %s does not exist; write the fixed CMT input files first (--write-fixed)' % (case, fixed))
    d = os.path.join(HERE, case)
    os.makedirs(d, exist_ok=True)
    for m in modules:
        shutil.copy(os.path.join(source, m), d)
    with open(fixed) as f:
        lines = adjust(case, f.read()).split('\n')
    lines[0] = base + '_sym.out'
    header = ['# THM benchmark %s: THM elements, converted from the fixed CMT input file %s by tools/symbolic2thm.py'
              % (case, fixed_path(src))]
    i = analysis_index(lines)
    m = re.search(r'\bfinalt\s+(\S+)', lines[i])
    full_finalt = m.group(1) if m else None
    if truncation is not None:
        nsteps, finalt = truncation
        set_finalt(lines, finalt)
        header.append('# truncated to %d steps; full length: finalt %s' % (nsteps, full_finalt))

    # the symbolic input file, in a temporary directory: converted, and run for the check values
    with tempfile.TemporaryDirectory(prefix='thm_case_') as tmp:
        for m in modules:
            shutil.copy(os.path.join(source, m), tmp)
        sym = os.path.join(tmp, base + '_sym.in')
        with open(sym, 'w') as f:
            f.write('\n'.join(lines) + '\n')
        deck = symbolic2thm.Deck(sym)
        tlines, report, warnings = symbolic2thm.convert(deck, base + '_thm.out')
        tlines[2:2] = header

        rc, out = run(tmp, base + '_sym.in', oofem)
        if rc:
            raise RuntimeError('%s: symbolic run failed\n%s' % (case, out[-2000:]))
        values = read_out(os.path.join(tmp, base + '_sym.out'))

    times = sorted(set(k[0] for k in values))
    steps = sorted(set([max(1, len(times) // 3), max(1, 2 * len(times) // 3), len(times)]))
    nodes_all = sorted(set(k[1] for k in values if k[1] <= deck.counts['ndofman']))
    nodes = sorted(set([nodes_all[0], nodes_all[len(nodes_all) // 2], nodes_all[-1]]))
    dofmap = {}
    for v in deck.variables.values():
        if not v['dualto']:
            f = symbolic2thm.QUANTITY_FIELD[v['quantity']]
            dofmap[v['dofs'][0]] = symbolic2thm.FIELD_DOF[f]
    scale = {}
    for (t, n, dof), v in values.items():
        scale[dof] = max(scale.get(dof, 0.0), abs(v))
    checks = []
    for s in steps:
        t = times[s - 1]
        for n in nodes:
            for dof in sorted(set(k[2] for k in values if k[0] == t and k[1] == n)):
                hist = [values[k] for k in values if k[1] == n and k[2] == dof]
                if max(hist) == min(hist):
                    continue  # prescribed, or not evolving
                if scale[dof] < 1e-12:
                    continue  # numerically zero field
                checks.append('#NODE tStep %d number %d dof %d unknown d value %.8e tolerance %.1e'
                              % (s, n, dofmap.get(dof, dof), values[(t, n, dof)], CHECK_TOLERANCE * scale[dof]))

    add_checks(tlines, checks)
    with open(os.path.join(d, base + '_thm.in'), 'w') as f:
        f.write('\n'.join(tlines) + '\n')

    # it must pass its checks
    rc, out = run(d, base + '_thm.in', oofem)
    failed = rc or not re.search(r'Total 0 error\(s\)', out)
    for f_ in os.listdir(d):
        if f_.endswith('.out') or f_.endswith('.log') or f_ == '__pycache__':
            p = os.path.join(d, f_)
            shutil.rmtree(p) if os.path.isdir(p) else os.remove(p)
    return '%s: thm %s; %d checks; %s%s' % (case, 'FAILED' if failed else 'ok', len(checks), '; '.join(report),
                                           ''.join('\n  WARNING: ' + w for w in warnings))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--source', required=True, help='directory with the original symbolic input files (CMT)')
    ap.add_argument('--oofem', help='oofem executable (not needed with --write-fixed)')
    ap.add_argument('--jobs', type=int, default=1, help='number of cases made in parallel')
    ap.add_argument('--write-fixed', action='store_true',
                    help='write the fixed CMT input files <deck>_fixed.in (of all cases, pending ones included), instead of the cases')
    ap.add_argument('cases', nargs='*')
    args = ap.parse_args()
    source = os.path.abspath(args.source)
    if args.write_fixed:
        for c in args.cases or list(CASES) + list(PENDING):
            print(write_fixed(c, source), flush=True)
        return
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for r in ex.map(lambda c: make_case(c, source, os.path.abspath(args.oofem)), args.cases or CASES):
            print(r, flush=True)


if __name__ == '__main__':
    main()
