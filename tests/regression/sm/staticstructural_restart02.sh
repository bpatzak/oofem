#
# StaticStructural restart with time step reduction (staticstructural_restart02.in.0): a full run that saves the
# context of every step, then a run restarted from step 1. Both runs check step 3 (errorcheck), and the time
# increments of the steps and the solver iterations (force and displacement errors) of the restarted run must be
# those of steps 2 and 3 of the full run. One thread, so that both runs assemble in the same order.
#
# the executable and its options as ctest passes them (oofem -Werror)
OOFEM=("$@")
export OMP_NUM_THREADS=1
rm -f staticstructural_restart02.out.0.*.osf
"${OOFEM[@]}" -f staticstructural_restart02.in.0 -c > staticstructural_restart02.full.log 2>&1 || { cat staticstructural_restart02.full.log; exit 1; }
"${OOFEM[@]}" -f staticstructural_restart02.in.0 -r 1 > staticstructural_restart02.restart.log 2>&1 || { cat staticstructural_restart02.restart.log; exit 1; }
grep -m1 'consumed by solution step' staticstructural_restart02.restart.log | grep -q 'solution step 2:' || { cat staticstructural_restart02.restart.log; echo "the restarted run does not start with step 2"; exit 1; }
# the steps solved by the restarted run (the reduced time increments) as in the full run
m=$(grep -c 'solveYourselfAt - Solving' staticstructural_restart02.restart.log)
if ! diff <(grep 'solveYourselfAt - Solving' staticstructural_restart02.full.log | tail -n "$m") <(grep 'solveYourselfAt - Solving' staticstructural_restart02.restart.log); then
    echo "the steps of the restarted run differ from those of the full run"
    exit 1
fi
n=$(grep -c '^NRSolver: [0-9]' staticstructural_restart02.restart.log)
test "$n" -gt 0 || { echo "no solver iterations in the restarted run"; exit 1; }
if ! diff <(grep '^NRSolver: [0-9]' staticstructural_restart02.full.log | tail -n "$n") <(grep '^NRSolver: [0-9]' staticstructural_restart02.restart.log); then
    echo "the iterations of the restarted run differ from those of the full run"
    exit 1
fi
rm -f staticstructural_restart02.out.0 staticstructural_restart02.out.0.*.osf staticstructural_restart02.full.log staticstructural_restart02.restart.log
echo "restart reproduces the full run"
