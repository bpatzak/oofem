# THM element benchmarks

Validation of the THM(C) elements of the MPM module (`src/mpm/thm.h`) against the symbolic
formulation they replace. Every case comes from one of the client's symbolic input files (the CMT
Task 5.1–5.4 examples, weak form given by `Variable`, `SymbolicTerm` and `Integral` records,
`ptype "symbolic"`) and is a directory with:

- `<case>_thm.in`, the problem written with the THM elements (`ptype "element"`), converted from
  the fixed CMT input file (see below) by `tools/symbolic2thm.py`;
- the python material module, where the case has one.

The input file checks nodal values (`#%BEGIN_CHECK%`) taken from a run of the symbolic input file,
so each case verifies that the elements reproduce the symbolic formulation.

The tests are registered by `tests/CMakeLists.txt` with the labels `mpm`, `thm` and `benchmark`.
Cases with a python material need the python bindings (`USE_PYBIND_BINDINGS`); their directory is
put on the python path. Run them with

    ctest -L thm

## Input of the THM elements

    mpmnonstationaryproblem ... ptype "element" [eqscaledofs n id1 .. idn eqscale n f1 .. fn]
    ...
    thmline3 1 nodes 3 1 2 22 mat 1 crosssect 1
    thmcs 1 area 1.0 [gravity 1 g] [options]

| Element | Nodes | Fields (dofs) |
|---|---|---|
| `hmline2`, `hmline3` | 2, 3 | u (1), p1 (11) |
| `hm2line2`, `hm2line3` | 2, 3 | u, p1, p2 (55) |
| `thmline2`, `thmline3` | 2, 3 | u, p1, p2, T (10) |
| `thmcline2`, `thmcline3` | 2, 3 | u, p1, p2, T, c1 (14), c2 (56) |

The `*line3` elements interpolate the displacements quadratically; their third node is the inner
node (anywhere between the end nodes) and carries the displacement only. All other fields are
linear. The geometry follows the displacements: it is quadratic, through the inner node, which
may be anywhere between the end nodes; the gradients of all fields and the volume measure follow
it. The symbolic cells accept the inner node too: `l1 n nodes 3 a b c` (ends a, b, then the inner
node c) uses node c and has a quadratic geometry; given 2 nodes (or c as 0), the inner node of a
quadratic field is generated at the midpoint and the geometry stays linear. `q1` accepts its 8
nodes (edge nodes given as 0 are generated), with a linear geometry.

The options of the THM cross section `thmcs` (see `THMCrossSection` in `src/mpm/thm.h`):
`gravity`, `nobodyweight`, `nogravityflux`, `noheatadvection`, `nosolventadvection`,
`nosolventsources`, `heatsource`, `resinsink`, `vaporization`, `gasregularization r`,
`stabcapacity`. The body weight uses the density `d` of the material.

`eqscale` multiplies the equations of the listed dofs by the given factors (the `factor` of the
symbolic integrals), improving the conditioning of the system without changing its solution. The
whole equation is scaled, external loads (nodal loads, boundary fluxes) included; in the symbolic
formulation the factor applies to the integrals only.

The material constants are queried by `MatResponseMode`; the THM modes are named in
`src/core/matresponsemode.h` with the numbers the python materials use. `thmlin` is a material with
constant coefficients.

## Cases

| Case | Source | Element | Steps |
|---|---|---|---|
| `T51_test01`, `02`, `03` | Task_5.1/test0x.in | hmline2, hmline3 (03); `thmlin` | all (500) |
| `T51_Liakopoulos01_benchmark` | Task_5.1/Liakopoulos01_benchmark.in | hm2line3 | 150 of 668 |
| `T52_Aboustit` | Task_5.2/Aboustit/Aboustit01_regression.in | thmline3 | 150 of 290 |
| `T53_PureDiffusion`, `OgataBanks`, `ReactionKinetics`, `AdvDiffReaction` | Task_5.3/*/ | thmcline3 | all, 40, all, 40 |
| `T54_Swell`, `Autoclave`, `Transport` | Task_5.4/ | thmcline2 | all, all, 400 of 1563 |

The cases are the benchmarks of the THM formulation report. Not included:
- the `Aboustit01_regression_95/_97/_98.in` copies, earlier versions of
  `Aboustit01_regression.in` (before its time steps were set to reach the benchmark times 1.1,
  21.1, 1101.1 and 17100.1 s);
- the Liakopoulos decks not used in the report, intermediate stages of the formulation:
  Task_5.1/Liakopoulos01.in and Task_5.2/Non-isothermal-Liakopoulos (Validation, Phase1-a, -t,
  -u, 2, 3, 4, 5; `Phase5` is identical to `Phase3`). The report's Liakopoulos benchmark is
  `T51_Liakopoulos01_benchmark`. They remain symbolic CMT input files; `make_cases.py` keeps them
  as pending cases (`T51_Liakopoulos01`, `T52_Liakopoulos_Validation`, `_Phase1a`, `_Phase1t`,
  `_Phase1u`, `_Phase2`, `_Phase3`, `_Phase4`), fixes their input files with `--write-fixed` and
  makes a case when it is named, e.g. `make_cases.py ... T52_Liakopoulos_Phase4`.
- Among those, `Phase1-u` fixes the displacement of all nodes to isolate the thermo-hydraulic response.
  The Newton iterations do not converge from step 1 on (the fluid pressures oscillate between two
  states), with both formulations, also when the inner nodes of the quadratic displacement are
  given in the input and fixed as well (`make_cases.py` does so for this case; it makes it when
  named, `make_cases.py ... T52_Liakopoulos_Phase1u`). Its results agree (relative difference
  3e-13 over the full length), but values of unconverged iterations make fragile checks.

Long runs are truncated by moving the final time (the header of the input file gives the full
one).

## Fixed CMT input files

The client's input files have a few slips, fixed in copies written next to the originals as
`<deck>_fixed.in` by `make_cases.py --write-fixed`; the originals are not modified. A fixed file
writes `<name>_fixed.out`, so that running it in place does not overwrite the output of the
original.

- **Liakopoulos Task 5.2 (Validation, Phase1-a, -t, -u, 2, 3, 4): equation scaling.** The fluid
  mass balances are scaled by 1e9 (`factor 1.e9`) except for integrals 16 and 17, their
  temperature terms. Scaling part of an equation changes the equation, not only its conditioning;
  integrals 16 and 17 are scaled too (confirmed), as in the Aboustit and Task 5.3/5.4 files.
- **Task 5.4 Autoclave:** terms 31–33 have no `nip`, so they are integrated with one point while
  every other term uses two (Swell and Transport give `nip 2`); `nip 2` added.
- **Liakopoulos01 (Task 5.1):** uses the PETSc solver (`smtype 7 lstype 3`); the direct solver
  (`smtype 1 lstype 0`) is used.
- Trailing comments on records (reported by oofem as unread tokens) are moved onto lines of their
  own, and the temperature of the Phase decks is moved from dof 3 (D_w, which oofem warns about)
  to dof 10 (T_f), where the elements carry it.

The benchmarks are made from the fixed files, with adjustments that do not change the problem,
except the first:

- **Liakopoulos01:** with `keeptangent` (the tangent of the first iteration kept) it does not
  converge with `maxiter 10`; the benchmark updates the tangent.
- **Task 5.3 PureDiffusion:** initial condition 3 sets `dofs 2 14 60`; 60 is not a dof of the
  problem, `56` (c2) meant (the value is zero either way).
- `debug 1` (profile dumps) is switched off and the element output is not written.

The sources of the constituents and the fluid 1 sink of Task 5.3 OgataBanks and PureDiffusion have
the opposite sign to the other Task 5.3 files; the material of these two cases returns zero
sources, so the sign does not matter (the conversion warns).

## Comparison with the CMT input files

`compare_full.py` runs the CMT input files as they are, in place, and the benchmarks to their full
length, and compares their nodal unknowns at every step:

    PYTHONPATH=<build dir> ./compare_full.py --source <CMT directory> --oofem <build dir>/oofem [--jobs n] [case ...]

By default it compares with the fixed input files; `--original` compares with the original ones,
the differences due to the fixes being reported as expected. All runs go to a temporary directory
(`--keep DIR` keeps them); nothing is written into the CMT tree.

## Regenerating the cases

    ./make_cases.py --source <CMT directory> --write-fixed
    PYTHONPATH=<build dir> ./make_cases.py --source <CMT directory> --oofem <build dir>/oofem [--jobs n] [case ...]

writes the fixed CMT input files, then makes the benchmarks from them: applies the adjustments,
truncates, converts, runs the symbolic file (in a temporary directory) to take the check values and
runs the THM file with its checks.
