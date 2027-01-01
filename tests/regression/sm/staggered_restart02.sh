#
# StaggeredProblem restart with timedefinedbyprob 2 (staggered_restart02.in.0): a full run that saves the context of
# every step, then a run restarted from step 2. The sub-problems check step 3 (errorcheck) in both runs, and the
# solver iterations of the restarted run must be those of step 3 of the full run.
# One thread, so that both runs assemble in the same order.
#
# the executable and its options as ctest passes them (oofem -Werror)
OOFEM=("$@")
# the model needs the tm module (the *.sh glob of sm registers the script without asking for it)
"${OOFEM[0]}" -v 2>&1 | grep -qw tm || { echo "the tm module is not built: skipped"; exit 0; }
export OMP_NUM_THREADS=1
rm -f staggered_restart02.out.0*.osf
"${OOFEM[@]}" -f staggered_restart02.in.0 -c > staggered_restart02.full.log 2>&1 || { cat staggered_restart02.full.log; exit 1; }
"${OOFEM[@]}" -f staggered_restart02.in.0 -r 2 > staggered_restart02.restart.log 2>&1 || { cat staggered_restart02.restart.log; exit 1; }
grep -m1 'consumed by solution step' staggered_restart02.restart.log | grep -q 'solution step 3:' || { cat staggered_restart02.restart.log; echo "the restarted run does not start with step 3"; exit 1; }
n=$(grep -c '^NRSolver: [0-9]' staggered_restart02.restart.log)
test "$n" -gt 0 || { echo "no solver iterations in the restarted run"; exit 1; }
if ! diff <(grep '^NRSolver: [0-9]' staggered_restart02.full.log | tail -n "$n") <(grep '^NRSolver: [0-9]' staggered_restart02.restart.log); then
    echo "the iterations of the restarted run differ from those of the full run"
    exit 1
fi
rm -f staggered_restart02.out.0 staggered_restart02.out.0.tm staggered_restart02.out.0.sm staggered_restart02.out.0*.osf staggered_restart02.full.log staggered_restart02.restart.log
echo "restart reproduces the full run"
