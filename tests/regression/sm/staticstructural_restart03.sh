#
# StaticStructural restart at the boundary of two meta steps (staticstructural_restart03.in.0): a full run that saves
# the context of every step, then a run restarted from step 2. Both runs check step 4 (errorcheck), and the solver
# iterations of the restarted run (force and displacement errors) must be those of steps 3 and 4 of the full run.
# One thread, so that both runs assemble in the same order.
#
# the executable and its options as ctest passes them (oofem -Werror)
OOFEM=("$@")
export OMP_NUM_THREADS=1
rm -f staticstructural_restart03.out.0.*.osf
"${OOFEM[@]}" -f staticstructural_restart03.in.0 -c > staticstructural_restart03.full.log 2>&1 || { cat staticstructural_restart03.full.log; exit 1; }
"${OOFEM[@]}" -f staticstructural_restart03.in.0 -r 2 > staticstructural_restart03.restart.log 2>&1 || { cat staticstructural_restart03.restart.log; exit 1; }
grep -m1 'consumed by solution step' staticstructural_restart03.restart.log | grep -q 'solution step 3:' || { cat staticstructural_restart03.restart.log; echo "the restarted run does not start with step 3"; exit 1; }
n=$(grep -c '^NRSolver: [0-9]' staticstructural_restart03.restart.log)
test "$n" -gt 0 || { echo "no solver iterations in the restarted run"; exit 1; }
if ! diff <(grep '^NRSolver: [0-9]' staticstructural_restart03.full.log | tail -n "$n") <(grep '^NRSolver: [0-9]' staticstructural_restart03.restart.log); then
    echo "the iterations of the restarted run differ from those of the full run"
    exit 1
fi
rm -f staticstructural_restart03.out.0 staticstructural_restart03.out.0.*.osf staticstructural_restart03.full.log staticstructural_restart03.restart.log
echo "restart reproduces the full run"
