#!/usr/bin/env python3
#
# Generator of scalable benchmark problems for OOFEM: a cube of size L x L x L discretized
# into N x N x N cells. The problems are deterministic (fixed number of steps, fixed tolerances)
# so that the timings of different OOFEM builds/versions can be compared, and they export
# selected results in JSON Lines format (json export module) to check that the results agree.
#
# Problem types (--elem):
#   lspace     8-node linear hexahedra (LSpace), nonlinear statics, isotropic damage (idm1)
#   ltrspace   4-node linear tetrahedra (LTRSpace), 6 per cell, otherwise the same as lspace
#   tmbrick11  MPM thermo-mechanical hexahedra (tmbrick11), transient, linear material (tmm)
#   planestress2d    4-node quadrilaterals (PlaneStress2d) on a square L x L of N x N cells,
#                    plane stress (thickness 1), otherwise as lspace (uniaxial tension in y)
#   trplanestress2d  3-node triangles (TrPlaneStress2d), 2 per cell, otherwise as planestress2d
#
# Structural problems (lspace, ltrspace): uniaxial tension in z, displacement controlled.
# Symmetry conditions on x=0, y=0, z=0, prescribed displacement on z=L. The middle layer
# of cells has a slightly lower damage threshold (material 2), so that damage localizes there
# in a deterministic way. Damage model: idm1, Mazars equivalent strain, exponential softening
# with crack opening (cohesive crack, uses the element characteristic length). With --mat isole
# the material is linear elastic (one material for all elements; the same loading).
#
# Thermo-mechanical problem (tmbrick11): same mechanical supports, prescribed temperature on
# the top face, transient heat conduction with thermal expansion.
#
# Heat conduction (brick1ht, 8-node Brick1_ht, IsoHeat): temperature 0 on the bottom face, a
# temperature growing linearly to 2 on the top face, initial temperature 0.
#
# Engineering model (--model), for the efficiency review of the models:
#   lspace, ltrspace: nonlinearstatic (default), linearstatic, staticstructural (NRSolver like
#     nonlinearstatic), deidynamic (explicit) and diidynamic (implicit Newmark). The dynamic
#     models get a density and a uniform traction of 1 MPa on the top face (nodal forces)
#     growing linearly over the run instead of the prescribed displacement; the time step is
#     --dt, by default a fraction (deidynamic 0.5, diidynamic 5) of h / c, c the longitudinal
#     wave speed.
#   brick1ht: transient (TransientTransport, default), nonstationary (NonStationaryProblem),
#     nltransient (NLTransientTransportProblem), stationary (StationaryProblem); time step
#     --dt (default 1), alpha 0.5.
#   tmbrick11: mpm (the only one).
#
# Usage:
#   gen_cube.py --n 16 --elem lspace -o cube16.in
#   gen_cube.py --n 32 --elem tmbrick11 --steps 10 -o tm32.in
#
import argparse
import random
import sys

# (linear solver type, sparse matrix type) for the --solver option; symmetric/unsymmetric variants.
# Values of the LinSystSolverType and SparseMtrxType enums (linsystsolvertype.h, sparsemtrxtype.h).
SOLVERS = {
    #           symmetric  unsymmetric
    'skyline': ((0, 0), (0, 1)),   # ST_Direct + SMT_Skyline / SMT_SkylineU
    'iml':     ((1, 4), (1, 2)),   # ST_IML + SMT_SymCompCol / SMT_CompCol
    'pardiso': ((6, 4), (6, 2)),   # ST_MKLPardiso + SMT_SymCompCol / SMT_CompCol
    'mumps':   ((9, 4), (9, 2)),   # ST_MUMPS + SMT_SymCompCol / SMT_CompCol
    'amgcl':   ((10, 4), (10, 2)), # ST_AMGCL + SMT_SymCompCol / SMT_CompCol
    'petsc':   ((3, 7), (3, 7)),   # ST_Petsc + SMT_PetscMtrx
}

# Local node ordering of the 8-node hexahedron (FEI3dHexaLin): offsets (di, dj, dk) of the
# element nodes within a cell. Local axes coincide with global ones -> positive Jacobian.
HEXA_CORNERS = [(0, 0, 1), (0, 1, 1), (1, 1, 1), (1, 0, 1),
                (0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)]

# Kuhn subdivision of a cell into 6 tetrahedra sharing the main diagonal (0,0,0)-(1,1,1);
# it is conforming across cells. Each tetrahedron follows the path along the axes given
# by one permutation.
KUHN_PATHS = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]


def node_id(i, j, k, n):
    """Number of the grid node (i, j, k), x index running fastest."""
    return 1 + i + (n + 1) * (j + (n + 1) * k)


def signed_volume6(p):
    """Six times the signed volume of the tetrahedron with vertices p[0..3]."""
    a = [p[1][c] - p[0][c] for c in range(3)]
    b = [p[2][c] - p[0][c] for c in range(3)]
    d = [p[3][c] - p[0][c] for c in range(3)]
    return (a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0]) +
            a[2] * (b[0] * d[1] - b[1] * d[0]))


def cells(n):
    """Cells (i, j, k) in natural order, x index running fastest."""
    for k in range(n):
        for j in range(n):
            for i in range(n):
                yield i, j, k


def element_connectivity(elem, n):
    """Yields (cell k index, node list) for all elements."""
    for i, j, k in cells(n):
        if elem in ('lspace', 'tmbrick11', 'brick1ht'):
            yield k, [node_id(i + a, j + b, k + c, n) for a, b, c in HEXA_CORNERS]
        else:
            for path in KUHN_PATHS:
                corner = [0, 0, 0]
                verts = [tuple(corner)]
                for axis in path:
                    corner[axis] = 1
                    verts.append(tuple(corner))
                # orient the tetrahedron so that its volume is positive
                if signed_volume6(verts) < 0:
                    verts[2], verts[3] = verts[3], verts[2]
                yield k, [node_id(i + a, j + b, k + c, n) for a, b, c in verts]


def face_nodes(n, axis, value):
    """Nodes on the face where the index along axis equals value."""
    ids = []
    for k in range(n + 1):
        for j in range(n + 1):
            for i in range(n + 1):
                if (i, j, k)[axis] == value:
                    ids.append(node_id(i, j, k, n))
    return ids


def set_nodes(num, ids):
    return 'Set %d nodes %d %s' % (num, len(ids), ' '.join(map(str, ids)))


# Elements of the 2D problems (plane stress squares).
ELEMENTS_2D = {'planestress2d': 'PlaneStress2d', 'trplanestress2d': 'TrPlaneStress2d'}


def generate2d(args):
    """Plane stress square of N x N cells: the 2D counterpart of the structural cubes (see generate)."""
    n = args.n
    L = args.size
    h = L / n
    lstype, smtype = SOLVERS[args.solver][0]
    nid = lambda i, j: 1 + i + (n + 1) * j
    conn = []
    for j in range(n):
        for i in range(n):
            q = [nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)]
            if args.elem == 'planestress2d':
                conn.append((j, q))
            else:
                conn.append((j, [q[0], q[1], q[2]]))
                conn.append((j, [q[0], q[2], q[3]]))
    if args.shuffle is not None:
        random.Random(args.shuffle).shuffle(conn)
    nnodes = (n + 1) ** 2
    nelem = len(conn)
    out = []
    w = out.append
    w('%s.out' % args.name)
    w('Benchmark square %s N=%d (%d nodes, %d elements%s), generated by tools/bench/gen_cube.py'
      % (args.elem, n, nnodes, nelem, '' if args.shuffle is None else ', elements shuffled with seed %d' % args.shuffle))
    opts = ' lstype %d smtype %d' % (lstype, smtype)
    if args.profileopt:
        opts += ' profileopt 1'
    if args.lsopts:
        opts += ' ' + args.lsopts
    # always written: the engineering models use the batched path by default (batched 1)
    opts += ' batched %d' % args.batched
    nmodules = 0 if args.no_json else 1
    nr = ' manrmsteps 1' if args.regime == 'fullnr' else ''
    w('NonLinearStatic nsteps %d controlmode 1 stiffmode 0 rtolv %g maxiter %d%s%s nmodules %d'
      % (args.steps, args.rtol, args.maxiter, nr, opts, nmodules))
    if not args.no_json:
        w('json tstep_all dofs 1 2 reactions node_sets 1 4')
    w('domain 2dPlaneStress')
    w('OutputManager tstep_all dofman_output {%d} element_output {1}' % nnodes)
    elastic = args.mat == 'isole'
    w('ndofman %d nelem %d ncrosssect 1 nmat %d nbc 3 nic 0 nltf 2 nset 4' % (nnodes, nelem, 1 if elastic else 2))
    for j in range(n + 1):
        for i in range(n + 1):
            w('node %d coords 3 %.10g %.10g 0.' % (nid(i, j), i * h, j * h))
    weak = n // 2   # cell row with the reduced damage threshold
    name = ELEMENTS_2D[args.elem]
    for e, (jc, nodes) in enumerate(conn, start=1):
        mat = 2 if jc == weak and not elastic else 1
        w('%s %d nodes %d %s mat %d crossSect 1' % (name, e, len(nodes), ' '.join(map(str, nodes)), mat))
    w('SimpleCS 1 thick 1.')
    if elastic:
        w('isole 1 d 0. e 30000. n 0.2 talpha 0.')
    else:
        e0 = 1.0e-4
        mat = 'idm1 %d d 0. E 30000. n 0.2 tAlpha 0. equivstraintype 0 damlaw 0 e0 %g wf 0.05'
        w(mat % (1, e0))
        w(mat % (2, 0.95 * e0))
    # supports: symmetry lines x=0, y=0; prescribed displacement of the top edge
    w('BoundaryCondition 1 loadTimeFunction 1 dofs 1 1 values 1 0. set 2')
    w('BoundaryCondition 2 loadTimeFunction 1 dofs 1 2 values 1 0. set 3')
    w('BoundaryCondition 3 loadTimeFunction 2 dofs 1 2 values 1 %g set 4' % (4.0 * 1.0e-4 * L))
    w('ConstantFunction 1 f(t) 1.0')
    w('PiecewiseLinFunction 2 nPoints 2 t 2 0. %g f(t) 2 0. 1.' % float(args.steps))
    w('Set 1 elementranges {(1 %d)}' % nelem)
    w(set_nodes(2, [nid(0, j) for j in range(n + 1)]))
    w(set_nodes(3, [nid(i, 0) for i in range(n + 1)]))
    w(set_nodes(4, [nid(i, n) for i in range(n + 1)]))
    return '\n'.join(out) + '\n'


# Engineering models of the problem families (the first one is the default), see --model.
MODELS = {
    'structural': ['nonlinearstatic', 'linearstatic', 'staticstructural', 'deidynamic', 'diidynamic'],
    'heat': ['transient', 'nonstationary', 'nltransient', 'stationary'],
    'mpm': ['mpm'],
}
# Material constants of the structural problems (MPa, mm, t/mm^3).
YOUNG, DENSITY = 30000., 2.4e-9


def family(elem):
    return {'lspace': 'structural', 'ltrspace': 'structural', 'brick1ht': 'heat'}.get(elem, 'mpm')


def generate(args):
    if args.elem in ELEMENTS_2D:
        return generate2d(args)
    n = args.n
    L = args.size
    h = L / n
    structural = args.elem in ('lspace', 'ltrspace')
    heat = args.elem == 'brick1ht'
    model = args.model or MODELS[family(args.elem)][0]
    if model not in MODELS[family(args.elem)]:
        raise SystemExit('model %s is not available for %s (%s)' % (model, args.elem, ', '.join(MODELS[family(args.elem)])))
    dynamic = model in ('deidynamic', 'diidynamic')
    dt = args.dt
    if dt is None:
        # explicit: below the critical step of the lumped mass hexahedra (about h / c)
        dt = (0.5 if model == 'deidynamic' else 5.0) * h / (YOUNG / DENSITY) ** 0.5 if dynamic else 1.0
    symmetric = structural or heat
    lstype, smtype = SOLVERS[args.solver][0 if symmetric else 1]
    conn = list(element_connectivity(args.elem, n))
    if args.shuffle is not None:
        # arbitrary element numbering (nodes and so the equations keep their order): tests code
        # whose performance depends on the locality of consecutive element numbers
        random.Random(args.shuffle).shuffle(conn)
    nnodes = (n + 1) ** 3
    nelem = len(conn)
    out = []
    w = out.append

    w('%s.out' % args.name)
    w('Benchmark cube %s N=%d (%d nodes, %d elements%s), generated by tools/bench/gen_cube.py'
      % (args.elem, n, nnodes, nelem, '' if args.shuffle is None else ', elements shuffled with seed %d' % args.shuffle))
    # problem record; optional settings of the solution
    opts = ' lstype %d smtype %d' % (lstype, smtype)
    if args.profileopt:
        opts += ' profileopt 1'
    if args.lsopts:
        opts += ' ' + args.lsopts
    # always written: the engineering models use the batched path by default (batched 1)
    opts += ' batched %d' % args.batched
    nmodules = 0 if args.no_json else 1
    nr = ' manrmsteps 1' if args.regime == 'fullnr' else ''
    if model == 'nonlinearstatic':
        w('NonLinearStatic nsteps %d controlmode 1 stiffmode 0 rtolv %g maxiter %d%s%s nmodules %d'
          % (args.steps, args.rtol, args.maxiter, nr, opts, nmodules))
    elif model == 'linearstatic':
        w('LinearStatic nsteps %d%s nmodules %d' % (args.steps, opts, nmodules))
    elif model == 'staticstructural':
        w('StaticStructural nsteps %d deltat 1.0 rtolv %g maxiter %d%s%s nmodules %d'
          % (args.steps, args.rtol, args.maxiter, nr, opts, nmodules))
    elif model == 'deidynamic':
        w('DEIDynamic nsteps %d deltat %.10g dumpcoef 0.%s nmodules %d' % (args.steps, dt, opts, nmodules))
    elif model == 'diidynamic':
        w('DIIDynamic nsteps %d deltat %.10g gamma 0.5 beta 0.25%s nmodules %d' % (args.steps, dt, opts, nmodules))
    elif model == 'transient':
        w('TransientTransport nsteps %d deltat %g alpha 0.5 rtolv %g maxiter %d%s nmodules %d'
          % (args.steps, dt, args.rtol, args.maxiter, opts, nmodules))
    elif model == 'nonstationary':
        w('NonStationaryProblem nsteps %d deltat %g alpha 0.5%s nmodules %d' % (args.steps, dt, opts, nmodules))
    elif model == 'nltransient':
        w('NLTransientTransportProblem nsteps %d deltat %g alpha 0.5 rtol %g nsmax %d%s nmodules %d'
          % (args.steps, dt, args.rtol, args.maxiter, opts, nmodules))
    elif model == 'stationary':
        w('StationaryProblem nsteps %d%s nmodules %d' % (args.steps, opts, nmodules))
    else:
        w('mpmnonstationaryproblem nsteps %d deltat 1.0 alpha 1.0 ptype "tm" rtolv %g maxiter %d%s nmodules %d'
          % (args.steps, args.rtol, args.maxiter, opts, nmodules))
    if not args.no_json:
        # result check: displacements (and temperature) of the top face nodes, reactions;
        # heat: temperatures of the x = 0 face (the top face is prescribed)
        if structural:
            w('json tstep_all dofs 1 3 reactions node_sets 1 5')
        elif heat:
            w('json tstep_all dofs 1 10 node_sets 1 2')
        else:
            w('json tstep_all dofs 2 3 10 node_sets 1 5')
    w('domain %s' % ('3d' if structural else 'HeatTransfer'))
    # minimal text output; results are checked through the json export
    w('OutputManager tstep_all dofman_output {%d} element_output {1}' % nnodes)
    elastic = structural and args.mat == 'isole'
    nmat = 2 if structural and not elastic else 1
    nbc = 2 if heat else 4
    nic = 0 if structural else 1
    w('ndofman %d nelem %d ncrosssect 1 nmat %d nbc %d nic %d nltf 2 nset 6'
      % (nnodes, nelem, nmat, nbc, nic))

    for k in range(n + 1):
        for j in range(n + 1):
            for i in range(n + 1):
                ic = ' ic 1 1' if not structural else ''
                w('node %d coords 3 %.10g %.10g %.10g%s' % (node_id(i, j, k, n), i * h, j * h, k * h, ic))

    weak = n // 2   # cell layer with the reduced damage threshold
    name = {'lspace': 'LSpace', 'ltrspace': 'LTRSpace', 'tmbrick11': 'tmbrick11', 'brick1ht': 'brick1ht'}[args.elem]
    for e, (kc, nodes) in enumerate(conn, start=1):
        if structural:
            mat = 2 if kc == weak and not elastic else 1
            w('%s %d nodes %d %s mat %d crossSect 1' % (name, e, len(nodes), ' '.join(map(str, nodes)), mat))
        else:
            w('%s %d nodes %d %s' % (name, e, len(nodes), ' '.join(map(str, nodes))))

    rho = DENSITY if dynamic else 0.
    if elastic:
        w('SimpleCS 1')
        w('isole 1 d %g e %g n 0.2 talpha 0.' % (rho, YOUNG))
    elif structural:
        w('SimpleCS 1')
        # concrete-like parameters in MPa and mm; e0 = ft/E with ft = 3 MPa
        e0 = 1.0e-4
        mat = 'idm1 %d d %g E %g n 0.2 tAlpha 0. equivstraintype 0 damlaw 0 e0 %g wf 0.05'
        w(mat % (1, rho, YOUNG, e0))
        w(mat % (2, rho, YOUNG, 0.95 * e0))
    elif heat:
        w('SimpleTransportCS 1 mat 1 set 1')
        w('IsoHeat 1 d 1. k 1. c 1.')
    else:
        w('dummycs 1 mat 1 set 1')
        w('tmm 1 d 1.0 e 5. nu 0.3 lambda 0.2 c 0.5 alpha 1.0')

    if heat:
        w('BoundaryCondition 1 loadTimeFunction 1 dofs 1 10 values 1 0. set 4')
        w('BoundaryCondition 2 loadTimeFunction 2 dofs 1 10 values 1 2.0 set 5')
        w('InitialCondition 1 conditions 1 u 0.0 dofs 1 10 set 6')
    else:
        # supports: symmetry planes x=0, y=0, z=0
        w('BoundaryCondition 1 loadTimeFunction 1 dofs 1 1 values 1 0. set 2')
        w('BoundaryCondition 2 loadTimeFunction 1 dofs 1 2 values 1 0. set 3')
        w('BoundaryCondition 3 loadTimeFunction 1 dofs 1 3 values 1 0. set 4')
    if heat:
        pass
    elif dynamic:
        # uniform traction of 1 MPa on the top face, as equal nodal forces (h^2 each)
        w('NodalLoad 4 loadTimeFunction 2 dofs 1 3 components 1 %g set 5' % (h * h))
    elif structural:
        # final displacement of the top face: average strain 4*e0, well in the softening branch
        w('BoundaryCondition 4 loadTimeFunction 2 dofs 1 3 values 1 %g set 5' % (4.0 * 1.0e-4 * L))
    else:
        w('BoundaryCondition 4 loadTimeFunction 2 dofs 1 10 values 1 2.0 set 5')
        w('InitialCondition 1 conditions 1 u 0.0 dofs 1 10 set 6')
    w('ConstantFunction 1 f(t) 1.0')
    # load factor growing linearly from 0 at t=0 to 1 at the last step
    t_end = args.steps * (dt if (dynamic or heat) else 1.0)
    w('PiecewiseLinFunction 2 nPoints 2 t 2 0. %g f(t) 2 0. 1.' % t_end)

    w('Set 1 elementranges {(1 %d)}' % nelem)
    w(set_nodes(2, face_nodes(n, 0, 0)))
    w(set_nodes(3, face_nodes(n, 1, 0)))
    w(set_nodes(4, face_nodes(n, 2, 0)))
    w(set_nodes(5, face_nodes(n, 2, n)))
    w('Set 6 noderanges {(1 %d)}' % nnodes)
    return '\n'.join(out) + '\n'


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__ or 'Generate a scalable OOFEM benchmark cube.')
    p.add_argument('--n', type=int, default=8, help='number of cells per edge (default 8)')
    p.add_argument('--elem', choices=['lspace', 'ltrspace', 'tmbrick11', 'brick1ht'] + sorted(ELEMENTS_2D), default='lspace')
    p.add_argument('--model', default=None, choices=sorted(set(sum(MODELS.values(), []))),
                   help='engineering model (default: nonlinearstatic, transient for brick1ht, mpm for tmbrick11)')
    p.add_argument('--dt', type=float, default=None,
                   help='time step of the dynamic and heat models (default: see the header)')
    p.add_argument('--solver', choices=sorted(SOLVERS), default='skyline')
    p.add_argument('--steps', type=int, default=None,
                   help='number of steps (default 20 for structural, 10 for tm problems)')
    p.add_argument('--regime', choices=['mnr', 'fullnr'], default='mnr',
                   help='modified Newton (tangent once per step) or full Newton (manrmsteps 1)')
    p.add_argument('--rtol', type=float, default=1.e-6, help='relative tolerance of NR (rtolv)')
    # modified NR converges slowly through the onset of softening (hundreds of iterations at
    # finer meshes); the limit must not be reached, otherwise the run is not a valid measurement
    p.add_argument('--maxiter', type=int, default=1000)
    p.add_argument('--size', type=float, default=100., help='edge length of the cube (default 100 mm)')
    p.add_argument('--profileopt', action='store_true', help="renumber equations with Sloan's algorithm")
    p.add_argument('--mat', choices=['idm1', 'isole'], default='idm1',
                   help='material of the structural problems: isotropic damage (default) or linear elastic')
    p.add_argument('--batched', type=int, default=0,
                   help='batched element path of the engineering model (keyword batched, always written), 0 = off (default here; '
                        'the engineering models default to 1)')
    p.add_argument('--lsopts', default='', metavar='KEYWORDS',
                   help="extra keywords of the linear solver on the problem record, e.g. 'lsiter 50 lsprecond 1'")
    p.add_argument('--shuffle', type=int, default=None, metavar='SEED',
                   help='number the elements in a random order (seeded); nodes keep their order')
    p.add_argument('--no-json', action='store_true', help='do not export the results in json format')
    p.add_argument('--name', default=None, help='base name of the output files (default from -o)')
    p.add_argument('-o', '--output', default='-', help='output .in file (default stdout)')
    args = p.parse_args(argv)
    if args.steps is None:
        args.steps = 10 if args.elem in ('tmbrick11', 'brick1ht') else 20
    if args.name is None:
        args.name = 'cube' if args.output == '-' else args.output.rsplit('/', 1)[-1].rsplit('.in', 1)[0]
    text = generate(args)
    if args.output == '-':
        sys.stdout.write(text)
    else:
        with open(args.output, 'w') as f:
            f.write(text)


if __name__ == '__main__':
    main()
