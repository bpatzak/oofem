#
# NonLinearDynamic restart (nldyn_restart01.in.0): a full run that saves the context of every step, then a run
# restarted from step 2. The restarted run checks its step 4 (errorcheck), and its solver iterations (force and
# displacement errors) must be those of steps 3 and 4 of the full run. One thread, so that both runs assemble in
# the same order.
#
# the executable and its options as ctest passes them (oofem -Werror)
OOFEM=("$@")
export OMP_NUM_THREADS=1
rm -f nldyn_restart01.out.0.*.osf
"${OOFEM[@]}" -f nldyn_restart01.in.0 -c > nldyn_restart01.full.log 2>&1 || { cat nldyn_restart01.full.log; exit 1; }
"${OOFEM[@]}" -f nldyn_restart01.in.0 -r 2 > nldyn_restart01.restart.log 2>&1 || { cat nldyn_restart01.restart.log; exit 1; }
n=$(grep -c '^NRSolver: [0-9]' nldyn_restart01.restart.log)
test "$n" -gt 0 || { echo "no solver iterations in the restarted run"; exit 1; }
if ! diff <(grep '^NRSolver: [0-9]' nldyn_restart01.full.log | tail -n "$n") <(grep '^NRSolver: [0-9]' nldyn_restart01.restart.log); then
    echo "the iterations of the restarted run differ from those of the full run"
    exit 1
fi
rm -f nldyn_restart01.out.0.*.osf nldyn_restart01.full.log nldyn_restart01.restart.log
echo "restart reproduces the full run"
