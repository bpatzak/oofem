#!/usr/bin/env python3
"""
Converts a 1d THM(C) input file written in the symbolic MPM formulation (Variable, SymbolicTerm and
Integral records, `ptype "symbolic"`) into a conventional input file using the THM(C) elements of
the MPM module (hmline2/3, hm2line2/3, thmline2/3, thmcline2/3, `ptype "element"`).

The converter does not translate arbitrary weak forms. It recognizes the terms the THM(C) elements
implement, checks that the input file uses all the terms the element includes, and maps the
differences that the THM cross section (thmcs) can express onto its options:
  - gravity, nobodyweight, nogravityflux: gravity terms present, body weight and gravity driven
    Darcy flux on or off,
  - noheatadvection, nosolventadvection, nosolventsources, resinsink, vaporization,
    gasregularization, stabcapacity.
A term it does not recognize, or a missing term, is an error: the input file then describes a
formulation the elements do not implement.

Other conversions:
  - The quadratic displacement interpolation of the symbolic formulation creates the mid nodes of
    the line cells given by their end nodes on the fly; they become explicit nodes, numbered after
    the existing ones in the order of the elements (which is the order the symbolic formulation
    creates them in). Cells given with their inner node (3 nodes: ends, then the inner node) keep
    it.
  - The `factor` of the integrals scales equations. It becomes the equation scaling of the problem
    (eqscaledofs, eqscale), by the dof of the test field. A deck that scales only some of the terms
    of an equation is reported, and the most frequent factor of the equation is used.
  - The body weight given as a constant (N(du)^T*[[rho*g]]) becomes the density of the material.
  - Terms with constant coefficients (no material queries) are mapped onto the parameters of the
    thmlin material, which replaces the material of the deck.
  - Dofs the deck declares for its variables are renumbered to the dofs of the elements
    (u: 1, p1: 11, p2: 55, T: 10, c1: 14, c2: 56), in boundary and initial conditions, loads and
    the convergence criteria groups.

Usage: symbolic2thm.py input.in output.in [--outfile name.out]
"""

import argparse
import re
import sys
from collections import Counter, OrderedDict

FIELDS = ['u', 'p1', 'p2', 'T', 'c1', 'c2']
QUANTITY_FIELD = {'Displacements': 'u', 'Pressure': 'p1', 'Pressure2': 'p2', 'Temperature': 'T',
                  'Concentration1': 'c1', 'Concentration2': 'c2'}
FIELD_DOF = {'u': 1, 'p1': 11, 'p2': 55, 'T': 10, 'c1': 14, 'c2': 56}

NUM = r'([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)'


class ConversionError(Exception):
    pass


def tokenize(line):
    """Splits a record into tokens, keeping quoted strings and {...} ranges whole; drops a trailing comment."""
    tokens, i, n = [], 0, len(line)
    while i < n:
        c = line[i]
        if c.isspace():
            i += 1
        elif c == '#':
            break
        elif c == '"':
            j = line.index('"', i + 1)
            tokens.append(line[i:j + 1])
            i = j + 1
        elif c == '{':
            j = line.index('}', i)
            tokens.append(line[i:j + 1])
            i = j + 1
        else:
            j = i
            while j < n and not line[j].isspace():
                j += 1
            tokens.append(line[i:j])
            i = j
    return tokens


def take_array(tokens, key):
    """Returns (start, end) token indices of an array field `key n v1 .. vn`, or None."""
    lk = [t.lower() for t in tokens]
    if key.lower() not in lk:
        return None
    i = lk.index(key.lower())
    n = int(tokens[i + 1])
    return i, i + 2 + n


def field_value(tokens, key):
    lk = [t.lower() for t in tokens]
    if key.lower() in lk:
        return tokens[lk.index(key.lower()) + 1]
    return None


def norm(expr):
    return re.sub(r'\s+', '', expr)


class Deck:
    def __init__(self, path):
        with open(path) as f:
            self.lines = [l.rstrip('\r\n') for l in f]
        self.parse()

    def parse(self):
        lines = self.lines
        # header: output file, description, then the analysis record (comments may precede it)
        idx = [i for i, l in enumerate(lines) if l.strip() and not l.lstrip().startswith('#')]
        self.i_out, self.i_desc, self.i_analysis = idx[0], idx[1], idx[2]
        self.variables = OrderedDict()
        self.terms = {}
        self.integrals = OrderedDict()
        self.mpm_lines = []
        for i in idx[3:]:
            t = tokenize(lines[i])
            key = t[0].lower()
            if key == 'variable':
                v = {'name': field_value(t, 'name').strip('"'),
                     'interpolation': field_value(t, 'interpolation').strip('"'),
                     'quantity': field_value(t, 'quantity').strip('"'),
                     'dualto': (field_value(t, 'dualto') or '').strip('"')}
                a = take_array(t, 'dofs')
                v['dofs'] = [int(x) for x in t[a[0] + 2:a[1]]]
                self.variables[v['name']] = v
                self.mpm_lines.append(i)
            elif key == 'symbolicterm':
                m = re.search(r'lexpression\s+"([^"]*)"', lines[i])
                r = re.search(r'rexpression\s+"([^"]*)"', lines[i])
                self.terms[int(t[1])] = {'variable': field_value(t, 'variable').strip('"'),
                                         'testvariable': field_value(t, 'testvariable').strip('"'),
                                         'l': m.group(1), 'r': r.group(1),
                                         'nip': field_value(t, 'nip')}
                self.mpm_lines.append(i)
            elif key == 'integral':
                f = field_value(t, 'factor')
                self.integrals[int(t[1])] = {'term': int(field_value(t, 'term')),
                                             'factor': float(f) if f else 1.0, 'set': int(field_value(t, 'set'))}
                self.mpm_lines.append(i)
            elif key == 'domain':
                self.i_domain = i
                break
        rest = [i for i in idx if i > self.i_domain]
        self.i_outputmanager = rest[0]
        self.i_counts = rest[1]
        ct = tokenize(lines[self.i_counts])
        counts = {ct[k].lower(): int(ct[k + 1]) for k in range(0, len(ct) - 1, 2)}
        self.counts = counts
        pos = 2
        self.sections = {}
        for name, key in [('dofman', 'ndofman'), ('elem', 'nelem'), ('cs', 'ncrosssect'), ('mat', 'nmat'),
                          ('bc', 'nbc'), ('ic', 'nic'), ('ltf', 'nltf'), ('set', 'nset')]:
            n = counts.get(key, 0)
            self.sections[name] = rest[pos:pos + n]
            pos += n
        self.i_tail = rest[pos:]  # check sections etc.

        a = tokenize(lines[self.i_analysis])
        self.groups = {}
        for g in ['lhsterms', 'lhsdotterms', 'rhsterms']:
            r = take_array(a, g)
            for x in (a[r[0] + 2:r[1]] if r else []):
                self.groups[int(x)] = g.replace('terms', '')


# Terms of the THM(C) element formulation, in the canonical variable names (test fields prefixed by
# 'd'), with the deck's numeric response modes. Each entry: feature, test field, unknown field
# ('=' for the test field itself), group, lexpression, rexpression. Regex groups capture constants.
def P(s):
    return re.escape(norm(s))


Q1 = 'q1=-MDer(gp,ts,19)*(Grad(p1,gp)*ru(p1,cell,ts)-MProp(gp,ts,38)*[[' + '@G@' + ']]);'
Q2 = 'q2=-MDer(gp,ts,37)*(Grad(p2,gp)*ru(p2,cell,ts)-MProp(gp,ts,39)*[[' + '@G@' + ']]);'


def pat(s):
    """Escapes an expression pattern; @G@, @X@ placeholders capture numbers, @S@ an optional row multiplier."""
    p = P(s)
    p = p.replace(re.escape('@G@'), '(?P<G>' + NUM + ')')
    p = p.replace(re.escape('@X@'), '(?P<X>' + NUM + ')')
    return p


def lin(l, tail):
    return l, l + tail


PATTERNS = []


def add(feature, test, unknown, group, l, r, **kw):
    PATTERNS.append(dict(feature=feature, test=test, unknown=unknown, group=group, l=l, r=r, **kw))


# momentum balance
add('skeleton', 'u', 'u', 'lhs', P('Grad_s(du,gp).T*MDer(gp,ts,0)*Grad_s(u,gp)'), P('sig=MVec(gp,ts,3);Grad_s(du,gp).T*sig'))
add('chi1_u', 'u', 'p1', 'lhs', *map(P, lin('-Div(du,gp).T*MDer(gp,ts,31)*N(p1,gp)', '*ru(p1,cell,ts)')))
add('chi2_u', 'u', 'p2', 'lhs', *map(P, lin('-Div(du,gp).T*MDer(gp,ts,32)*N(p2,gp)', '*ru(p2,cell,ts)')))
# fluid mass balances
add('chi1_p', 'p1', 'u', 'lhsdot', *map(P, lin('N(dp1,gp).T*MDer(gp,ts,31)*Div(u,gp)', '*rv(u,cell,ts)')))
add('darcy1', 'p1', 'p1', 'lhs', *map(P, lin('Grad(dp1,gp).T*MDer(gp,ts,19)*Grad(p1,gp)', '*ru(p1,cell,ts)')))
add('storage11', 'p1', 'p1', 'lhsdot', *map(P, lin('N(dp1,gp).T*MDer(gp,ts,33)*N(p1,gp)', '*rv(p1,cell,ts)')))
add('storage11', 'p1', 'p1', 'lhsdot', P('N(dp1,gp).T*MDer(gp,ts,51)*N(p1,gp)'), P('N(dp1,gp).T*MDer(gp,ts,33)*N(p1,gp)*rv(p1,cell,ts)'), option='stabcapacity')
add('storage12', 'p1', 'p2', 'lhsdot', *map(P, lin('N(dp1,gp).T*MDer(gp,ts,34)*N(p2,gp)', '*rv(p2,cell,ts)')))
add('chi2_p', 'p2', 'u', 'lhsdot', *map(P, lin('N(dp2,gp).T*MDer(gp,ts,32)*Div(u,gp)', '*rv(u,cell,ts)')))
add('darcy2', 'p2', 'p2', 'lhs', *map(P, lin('Grad(dp2,gp).T*MDer(gp,ts,37)*Grad(p2,gp)', '*ru(p2,cell,ts)')))
add('storage22', 'p2', 'p2', 'lhsdot', *map(P, lin('N(dp2,gp).T*MDer(gp,ts,36)*N(p2,gp)', '*rv(p2,cell,ts)')))
add('storage22', 'p2', 'p2', 'lhsdot', P('N(dp2,gp).T*MDer(gp,ts,50)*N(p2,gp)'), P('N(dp2,gp).T*MDer(gp,ts,36)*N(p2,gp)*rv(p2,cell,ts)'), option='stabcapacity')
add('storage21', 'p2', 'p1', 'lhsdot', *map(P, lin('N(dp2,gp).T*MDer(gp,ts,35)*N(p1,gp)', '*rv(p1,cell,ts)')))
# gravity
add('bodyweight', 'u', '*', 'rhs', P('0.0'), pat('N(du,gp).T*[[@X@]]'))
add('gflux1', 'p1', '=', 'rhs', P('0.0'), pat('c=MDer(gp,ts,19)*MProp(gp,ts,38);Grad(dp1,gp).T*c*@G@'))
add('gflux2', 'p2', '=', 'rhs', P('0.0'), pat('c=MDer(gp,ts,37)*MProp(gp,ts,39);Grad(dp2,gp).T*c*@G@'))
# thermal coupling and energy balance
add('thermal_u', 'u', 'T', 'lhs', P('-Grad_s(du,gp).T*MDer(gp,ts,41)*N(T,gp)'), P('0.0'))
add('thermal_p1', 'p1', 'T', 'lhsdot', *map(P, lin('N(dp1,gp).T*MDer(gp,ts,42)*N(T,gp)', '*rv(T,cell,ts)')))
add('thermal_p2', 'p2', 'T', 'lhsdot', *map(P, lin('N(dp2,gp).T*MDer(gp,ts,43)*N(T,gp)', '*rv(T,cell,ts)')))
add('heatcapacity', 'T', 'T', 'lhsdot', *map(P, lin('N(dT,gp).T*MDer(gp,ts,44)*N(T,gp)', '*rv(T,cell,ts)')))
add('conduction', 'T', 'T', 'lhs', *map(P, lin('Grad(dT,gp).T*MDer(gp,ts,45)*Grad(T,gp)', '*ru(T,cell,ts)')))
add('heatadv1', 'T', 'T', 'lhs', *map(pat, lin(Q1 + 'N(dT,gp).T*MProp(gp,ts,47)*q1.T*Grad(T,gp)', '*ru(T,cell,ts)')))
add('heatadv2', 'T', 'T', 'lhs', *map(pat, lin(Q2 + 'N(dT,gp).T*MProp(gp,ts,48)*q2.T*Grad(T,gp)', '*ru(T,cell,ts)')))
add('zero', 'T', '*', 'rhs', P('0.0'), P('N(dT,gp).T*[[0.0]]'))
# constituents
for c, d in [('c1', '61'), ('c2', '62')]:
    add('cstorage_' + c, c, c, 'lhsdot', *map(P, lin('N(d%s,gp).T*MDer(gp,ts,60)*N(%s,gp)' % (c, c), '*rv(%s,cell,ts)' % c)))
    add('cdiff_' + c, c, c, 'lhs', *map(P, lin('Grad(d%s,gp).T*MDer(gp,ts,%s)*Grad(%s,gp)' % (c, d, c), '*ru(%s,cell,ts)' % c)))
    add('cadv_' + c, c, c, 'lhs', *map(pat, lin(Q1 + 'N(d%s,gp).T*q1.T*Grad(%s,gp)' % (c, c), '*ru(%s,cell,ts)' % c)))
    src = '63' if c == 'c1' else '64'
    add('csource_' + c, c, c, 'rhs', P('0.0'), P('N(d%s,gp).T*MProp(gp,ts,%s)' % (c, src)))
    add('csource_' + c, c, c, 'rhs', P('0.0'), P('-N(d%s,gp).T*MProp(gp,ts,%s)' % (c, src)),
        warning='the source of %s has the opposite sign of the element formulation; correct only if the material returns zero' % c)
add('resinsink', 'p1', 'p1', 'rhs', P('0.0'), P('-N(dp1,gp).T*(MProp(gp,ts,63)+MProp(gp,ts,64))'))
add('resinsink', 'p1', 'p1', 'rhs', P('0.0'), P('N(dp1,gp).T*(MProp(gp,ts,63)+MProp(gp,ts,64))'),
    warning='the fluid 1 sink has the opposite sign of the element formulation; correct only if the material returns zero')
add('vap1', 'p1', 'p1', 'lhs', P('0.0'), P('N(dp1,gp).T*MProp(gp,ts,65)'))
add('vap2', 'p2', 'p2', 'lhs', P('N(dp2,gp).T*MDer(gp,ts,66)*N(p2,gp)'), P('-N(dp2,gp).T*MProp(gp,ts,65)'))
add('gasreg', 'p2', 'p2', 'lhs', pat('N(dp2,gp).T*[[@X@]]*N(p2,gp)'), pat('N(dp2,gp).T*[[@X@]]*eval(p2,gp,ts)'))
add('zero', '*', '*', '*', P('0.0'), P('0.0'))
add('zero', 'u', '*', 'rhs', P('0.0'), P('N(du,gp).T*[[0.0]]'))
# constant coefficients (thmlin material); @S@ is a multiplier of the whole term
S = r'(?:(?P<S>' + NUM + r')\*)?'
add('skeleton', 'u', 'u', 'lhs', pat('Grad_s(du,gp).T*[[@X@]]*Grad_s(u,gp)'), pat('Grad_s(du,gp).T*[[@X@]]*Grad_s(u,gp)*ru(u,cell,ts)'), const='e')
add('chi1_u', 'u', 'p1', 'lhs', pat('-Div(du,gp).T*[[@X@]]*N(p1,gp)'), pat('-Div(du,gp).T*[[@X@]]*N(p1,gp)*ru(p1,cell,ts)'), const='chi1')
add('chi1_p', 'p1', 'u', 'lhsdot', S + pat('N(dp1,gp).T*[[@X@]]*Div(u,gp)'), S + pat('N(dp1,gp).T*[[@X@]]*Div(u,gp)*rv(u,cell,ts)'), const='chi1')
add('darcy1', 'p1', 'p1', 'lhs', S + pat('Grad(dp1,gp).T*[[@X@]]*Grad(p1,gp)'), S + pat('Grad(dp1,gp).T*[[@X@]]*Grad(p1,gp)*ru(p1,cell,ts)'), const='k1')
add('storage11', 'p1', 'p1', 'lhsdot', S + pat('N(dp1,gp).T*[[@X@]]*N(p1,gp)'), S + pat('N(dp1,gp).T*[[@X@]]*N(p1,gp)*rv(p1,cell,ts)'), const='c11')


def required_features(fields):
    """Features always present in the element formulation for the given fields."""
    f = set(fields)
    req = []
    if 'u' in f:
        req.append('skeleton')
    for a, b, feat in [('u', 'p1', 'chi1_u'), ('u', 'p2', 'chi2_u'), ('p1', 'u', 'chi1_p'), ('p1', 'p1', 'darcy1'),
                       ('p1', 'p1', 'storage11'), ('p1', 'p2', 'storage12'), ('p2', 'u', 'chi2_p'), ('p2', 'p2', 'darcy2'),
                       ('p2', 'p2', 'storage22'), ('p2', 'p1', 'storage21'), ('u', 'T', 'thermal_u'), ('p1', 'T', 'thermal_p1'),
                       ('p2', 'T', 'thermal_p2'), ('T', 'T', 'heatcapacity'), ('T', 'T', 'conduction')]:
        if a in f and b in f:
            req.append(feat)
    for c in ['c1', 'c2']:
        if c in f:
            req += ['cstorage_' + c, 'cdiff_' + c]
    return req


def element_name(fields, quad):
    f = set(fields)
    for name, fs in [('hm', {'u', 'p1'}), ('hm2', {'u', 'p1', 'p2'}), ('thm', {'u', 'p1', 'p2', 'T'}),
                     ('thmc', {'u', 'p1', 'p2', 'T', 'c1', 'c2'})]:
        if f == fs:
            return name + ('line3' if quad else 'line2')
    raise ConversionError('no THM element carries the fields %s' % sorted(f))


def fmt(v):
    return repr(float(v))


def convert(deck, outfile=None, log=print):
    lines = list(deck.lines)
    warnings = []

    # fields
    var_field, field_dofs, quad = {}, {}, False
    for v in deck.variables.values():
        f = QUANTITY_FIELD.get(v['quantity'])
        if f is None:
            raise ConversionError('variable %s: quantity %s is not a THM field' % (v['name'], v['quantity']))
        var_field[v['name']] = ('d' + f) if v['dualto'] else f
        if not v['dualto']:
            field_dofs[f] = v['dofs']
            if f == 'u' and v['interpolation'] == 'feiquad':
                quad = True
            elif v['interpolation'] != 'feilin' and not (f == 'u' and v['interpolation'] == 'feiquad'):
                raise ConversionError('variable %s: interpolation %s is not supported' % (v['name'], v['interpolation']))

    def canon(expr):
        # rename the deck's variables to the canonical ones; identifiers only (not ".T")
        names = sorted(var_field, key=len, reverse=True)
        return norm(re.sub(r'(?<![\.\w])(' + '|'.join(map(re.escape, names)) + r')(?!\w)',
                           lambda m: var_field[m.group(1)], expr))

    # classify the active integrals
    used_fields, features, consts, options = set(), Counter(), {}, set()
    gravity, rowfactors, regularization, density_g = [], {}, [], []
    for inum, integ in deck.integrals.items():
        group = deck.groups.get(inum)
        if group is None:
            continue
        t = deck.terms[integ['term']]
        test = var_field[t['testvariable']].lstrip('d')
        unk = var_field[t['variable']]
        unknown = '=' if unk.startswith('d') and unk.lstrip('d') == test else unk
        l, r = canon(t['l']), canon(t['r'])
        match = None
        for p in PATTERNS:
            if p['test'] not in ('*', test) or p['unknown'] not in ('*', unknown) or p['group'] not in ('*', group):
                continue
            ml, mr = re.fullmatch(p['l'], l), re.fullmatch(p['r'], r)
            if ml and mr:
                match = (p, ml, mr)
                break
        if match is None:
            raise ConversionError('integral %d (term %d, %s <- %s, %s): not a term of the THM formulation:\n  L: %s\n  R: %s'
                                  % (inum, integ['term'], t['testvariable'], t['variable'], group, t['l'], t['r']))
        p, ml, mr = match
        feat = p['feature']
        if feat == 'zero':
            continue
        features[feat] += 1
        used_fields.add(test)
        if unknown not in ('=', '*') and not unknown.startswith('d'):
            used_fields.add(unknown)
        if p.get('option'):
            options.add(p['option'])
        if p.get('warning'):
            warnings.append('integral %d: %s' % (inum, p['warning']))
        gd = {**ml.groupdict(), **mr.groupdict()}
        mult = 1.0
        if gd.get('S'):
            sl, sr = ml.groupdict().get('S'), mr.groupdict().get('S')
            if sl != sr:
                raise ConversionError('integral %d: tangent and residual are scaled differently' % inum)
            mult = float(sl)
        if gd.get('G'):
            gravity.append(float(gd['G']))
        if p.get('const'):
            xl, xr = float(ml.group('X')), float(mr.group('X'))
            if xl != xr:
                raise ConversionError('integral %d: tangent and residual coefficients differ' % inum)
            if p['const'] in consts and consts[p['const']] != xl:
                raise ConversionError('integral %d: inconsistent constant %s' % (inum, p['const']))
            consts[p['const']] = xl
        if feat == 'bodyweight':
            density_g.append(float(gd['X']))
        if feat == 'gasreg':
            xl, xr = float(ml.group('X')), float(mr.group('X'))
            regularization.append(xl)
        rowfactors.setdefault(test, []).append((integ['factor'] * mult, inum))

    fields = [f for f in FIELDS if f in used_fields]
    ename = element_name(fields, quad)
    missing = [f for f in required_features(fields) if f not in features]
    if missing:
        raise ConversionError('the deck lacks terms the element %s includes: %s' % (ename, ', '.join(missing)))

    # thmcs options
    cs_opts = []
    if gravity or density_g:
        if not gravity:
            raise ConversionError('body weight without any other gravity term: gravity acceleration unknown')
        if len(set(gravity)) > 1:
            raise ConversionError('inconsistent gravity acceleration %s' % sorted(set(gravity)))
        g = gravity[0]
        cs_opts += ['gravity', '1', fmt(g)]
        if 'bodyweight' not in features:
            cs_opts.append('nobodyweight')
        if 'p1' in fields and 'gflux1' not in features or 'p2' in fields and 'gflux2' not in features:
            if ('gflux1' in features) or ('gflux2' in features):
                raise ConversionError('gravity flux in one fluid only')
            cs_opts.append('nogravityflux')
    if 'T' in fields:
        adv = [('heatadv1' in features), ('heatadv2' in features)]
        if any(adv) and not all(adv):
            raise ConversionError('heat advection by one fluid only')
        if not any(adv):
            cs_opts.append('noheatadvection')
        elif not gravity:
            raise ConversionError('heat advection without gravity is not recognized')
    cfields = [c for c in ('c1', 'c2') if c in fields]
    if cfields:
        if not any('cadv_' + c in features for c in cfields):
            cs_opts.append('nosolventadvection')
        elif not all('cadv_' + c in features for c in cfields):
            raise ConversionError('advection of one constituent only')
        if not any('csource_' + c in features for c in cfields):
            cs_opts.append('nosolventsources')
        elif not all('csource_' + c in features for c in cfields):
            raise ConversionError('source of one constituent only')
    if 'resinsink' in features:
        cs_opts.append('resinsink')
    vap = [('vap1' in features), ('vap2' in features)]
    if any(vap):
        if not all(vap):
            raise ConversionError('vaporization in one fluid only')
        cs_opts.append('vaporization')
    if regularization:
        cs_opts += ['gasregularization', fmt(regularization[0])]
    cs_opts += sorted(options)

    # equation scaling
    eqdofs, eqfactors = [], []
    for f in fields:
        facs = rowfactors.get(f, [])
        if not facs:
            continue
        cnt = Counter(x for x, _ in facs)
        factor, _ = cnt.most_common(1)[0]
        if len(cnt) > 1:
            odd = [i for x, i in facs if x != factor]
            warnings.append('equation of %s: the integrals are scaled differently (%s); %s used, the integrals %s scaled %s'
                            % (f, ', '.join('%g' % x for x in cnt), fmt(factor), odd,
                               ', '.join('%g' % x for x, i in facs if x != factor)))
        if factor != 1.0:
            eqdofs.append(FIELD_DOF[f])
            eqfactors.append(factor)

    # dof renumbering
    dofmap = {}
    for f in fields:
        old = field_dofs[f]
        if len(old) != 1:
            raise ConversionError('field %s: multiple dofs' % f)
        dofmap[old[0]] = FIELD_DOF[f]

    def remap(ids):
        return [dofmap.get(i, i) for i in ids]

    def remap_array(tokens, key):
        r = take_array(tokens, key)
        if r:
            tokens[r[0] + 2:r[1]] = [str(x) for x in remap([int(x) for x in tokens[r[0] + 2:r[1]]])]

    # analysis record
    a = tokenize(lines[deck.i_analysis])
    for key in ['lhsterms', 'lhsdotterms', 'rhsterms']:
        r = take_array(a, key)
        if r:
            del a[r[0]:r[1]]
    for key in ['nvariables', 'nterms', 'nintegrals']:
        lk = [t.lower() for t in a]
        if key in lk:
            i = lk.index(key)
            del a[i:i + 2]
    lk = [t.lower() for t in a]
    a[lk.index('ptype') + 1] = '"element"'
    for k, t in enumerate(a):
        if re.fullmatch(r'ccdg\d+', t.lower()):
            n = int(a[k + 1])
            a[k + 2:k + 2 + n] = [str(x) for x in remap([int(x) for x in a[k + 2:k + 2 + n]])]
    if eqdofs:
        a += ['eqscaledofs', str(len(eqdofs))] + [str(x) for x in eqdofs] + ['eqscale', str(len(eqfactors))] + [fmt(x) for x in eqfactors]
    lines[deck.i_analysis] = ' '.join(a)

    # mesh
    coords = {}
    for i in deck.sections['dofman']:
        t = tokenize(lines[i])
        r = take_array(t, 'coords')
        coords[int(t[1])] = [float(x) for x in t[r[0] + 2:r[1]]]
    nnodes = deck.counts['ndofman']
    newnodes = []
    for i in deck.sections['elem']:
        t = tokenize(lines[i])
        if t[0].lower() != 'l1':
            raise ConversionError('element %s: only l1 cells are supported' % t[0])
        r = take_array(t, 'nodes')
        enodes = [int(x) for x in t[r[0] + 2:r[1]]]
        if len(enodes) == 3 and not quad:
            raise ConversionError('element %s: 3 nodes, but the displacements are interpolated linearly' % t[1])
        if quad and len(enodes) == 2:
            # the inner node the symbolic formulation would create, at the midpoint
            nnodes += 1
            c1, c2 = coords[enodes[0]], coords[enodes[1]]
            newnodes.append('node %d coords %d %s' % (nnodes, len(c1), ' '.join(fmt((x + y) / 2) for x, y in zip(c1, c2))))
            enodes.append(nnodes)
        t[0] = ename
        t[r[0]:r[1]] = ['nodes', str(len(enodes))] + [str(x) for x in enodes]
        lines[i] = ' '.join(t)
    if newnodes:
        last = deck.sections['dofman'][-1]
        lines[last] = lines[last] + '\n' + '\n'.join(newnodes)

    # counts
    ct = tokenize(lines[deck.i_counts])
    lk = [t.lower() for t in ct]
    ct[lk.index('ndofman') + 1] = str(nnodes)
    lines[deck.i_counts] = ' '.join(ct)

    # cross sections
    for i in deck.sections['cs']:
        t = tokenize(lines[i])
        if t[0].lower() != 'simplecs':
            raise ConversionError('cross section %s: simplecs expected' % t[0])
        t[0] = 'thmcs'
        lines[i] = ' '.join(t + cs_opts)

    # materials
    if len(deck.sections['mat']) != 1:
        raise ConversionError('one material expected')
    i = deck.sections['mat'][0]
    t = tokenize(lines[i])
    density = None
    if density_g:
        if len(set(density_g)) > 1:
            raise ConversionError('inconsistent body weight')
        density = density_g[0] / gravity[0]
    if consts:
        mat = ['thmlin', t[1], 'd', fmt(density if density is not None else float(field_value(t, 'd') or 1.0))]
        for k in ['e', 'chi1', 'k1', 'c11']:
            if k in consts:
                mat += [k, fmt(consts[k])]
        lines[i] = ' '.join(mat)
    elif density is not None:
        lk = [x.lower() for x in t]
        t[lk.index('d') + 1] = fmt(density)
        lines[i] = ' '.join(t)

    # boundary and initial conditions, loads
    for i in deck.sections['bc'] + deck.sections['ic']:
        t = tokenize(lines[i])
        remap_array(t, 'dofs')
        comment = lines[i][lines[i].index('#'):] if '#' in lines[i] else ''
        lines[i] = ' '.join(t) + ('  ' + comment if comment else '')

    # drop the weak form records, and the comments around them (they document the weak form, or
    # are commented out export modules)
    drop = set(deck.mpm_lines)
    drop |= {i for i in range(deck.i_analysis + 1, deck.i_domain) if lines[i].lstrip().startswith('#') or not lines[i].strip()}
    for i in sorted(drop, reverse=True):
        del lines[i]
    # output file
    if outfile:
        lines[deck.i_out] = outfile

    report = ['element %s, fields %s' % (ename, ' '.join(fields)),
              'cross section options: %s' % (' '.join(cs_opts) or '-'),
              'equation scaling: %s' % (', '.join('dof %d x %s' % (d, fmt(f)) for d, f in zip(eqdofs, eqfactors)) or '-'),
              'dof renumbering: %s' % (', '.join('%d->%d' % kv for kv in dofmap.items() if kv[0] != kv[1]) or '-')]
    if consts:
        report.append('constant coefficients (thmlin): %s' % ', '.join('%s=%s' % (k, fmt(v)) for k, v in consts.items()))
    if density is not None:
        report.append('material density from the body weight: %s' % fmt(density))
    return lines, report, warnings


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('input')
    ap.add_argument('output')
    ap.add_argument('--outfile', help='name of the output file written by the converted deck')
    args = ap.parse_args()
    try:
        deck = Deck(args.input)
        lines, report, warnings = convert(deck, args.outfile)
    except ConversionError as e:
        print('%s: %s' % (args.input, e), file=sys.stderr)
        sys.exit(1)
    with open(args.output, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    for r in report:
        print(r)
    for w in warnings:
        print('WARNING: ' + w)


if __name__ == '__main__':
    main()
