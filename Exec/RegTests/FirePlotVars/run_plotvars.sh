#!/bin/sh
# erf.fire.plot_vars: the fire plotfile holds the named fields only.
#
#   [MPIRUN="mpirun -np 2"] [PYTHON=python3] sh run_plotvars.sh /path/to/flare [extra args...]
#
#   1. the deck as it is writes every field (plt_full_00040);
#   2. with plot_vars = fire_arrival_time fire_phi (not the catalog's order) it
#      writes those two, in that order, with the values of the full plotfile;
#   3. a name that is not a field of this run stops the run at start-up, before
#      any step, and the message lists the fields;
#   4. a name given twice stops the run.
set -u
EXE=${1:?usage: run_plotvars.sh /path/to/flare [extra args]}
shift || true
EXTRA="$*"
PY=${PYTHON:-python3}
fail=0
check() { if [ "$2" = "1" ]; then echo "PASS  $1"; else echo "FAIL  $1"; fail=1; fi; }

rm -rf plt_full_* plt_sel_* plt_bad_*
${MPIRUN:-} "$EXE" inputs erf.fire.plot_file=plt_full_ $EXTRA > run_full.log 2>&1 \
    || { echo "the full run failed"; tail -20 run_full.log; exit 1; }
${MPIRUN:-} "$EXE" inputs erf.fire.plot_file=plt_sel_ "erf.fire.plot_vars=fire_arrival_time fire_phi" $EXTRA > run_sel.log 2>&1 \
    || { echo "the run with plot_vars failed"; tail -20 run_sel.log; exit 1; }
$PY check_plotvars.py plt_full_00040 plt_sel_00040 fire_arrival_time fire_phi || fail=1

${MPIRUN:-} "$EXE" inputs erf.fire.plot_file=plt_bad_ "erf.fire.plot_vars=fire_phi fire_crown_active" amrex.call_addr2line=0 $EXTRA > run_bad.log 2>&1; rc=$?
check "a field this run does not plot stops the run (rc $rc) naming it" \
      "$([ "$rc" != "0" ] && grep -q 'erf.fire.plot_vars: "fire_crown_active" is not a field' run_bad.log && echo 1 || echo 0)"
check "before the first step, with the list of fields" \
      "$(! grep -q 'Coarse STEP 1 ' run_bad.log && grep -q 'Fields: fire_phi fire_ros' run_bad.log && echo 1 || echo 0)"
${MPIRUN:-} "$EXE" inputs erf.fire.plot_file=plt_bad_ "erf.fire.plot_vars=fire_phi fire_phi" amrex.call_addr2line=0 $EXTRA > run_twice.log 2>&1; rc=$?
check "a name given twice stops the run (rc $rc)" \
      "$([ "$rc" != "0" ] && grep -q 'erf.fire.plot_vars names "fire_phi" twice' run_twice.log && echo 1 || echo 0)"

rm -rf plt_full_* plt_sel_* plt_bad_*
if [ "$fail" = "0" ]; then echo "ALL PASS"; else echo "SOME FAILED"; fi
exit $fail
