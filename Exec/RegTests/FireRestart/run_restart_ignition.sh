#!/bin/sh
# The "no cells were marked as burned" start-up test on a restart.
#
#   [MPIRUN="mpirun -np 2"] sh run_restart_ignition.sh /path/to/flare [extra args...]
#
# The test stops a run whose ignition marked no cell. On a restart the front
# comes from the checkpoint, so the test must read the restored state, not the
# state the inputs' ignition left before the checkpoint was read:
#   1. the level-set row runs to step 197 and writes chk00197;
#   2. a restart from it runs to 200 s (the reference);
#   3. the same restart with the input ignition moved outside the domain runs
#      and ends with the same burned-cell count and head rate (until December
#      2026 it stopped at start-up);
#   4. a fresh start with that ignition still stops with the message.
set -u
EXE=${1:?usage: run_restart_ignition.sh /path/to/flare [extra args]}
shift || true
EXTRA="$*"
OUT="erf.fire.ignition_x=-5000.0"
fail=0
check() { if [ "$2" = "1" ]; then echo "PASS  $1"; else echo "FAIL  $1"; fail=1; fi; }
stats() { c=$(grep 'active fire cells' "$1" | tail -1 | awk '{print $NF}')
          r=$(grep 'Rate-of-spread computed' "$1" | tail -1 | sed 's/.*Max: //; s/,.*//')
          echo "${c:-none} ${r:-none}"; }

rm -rf chk00197
${MPIRUN:-} "$EXE" inputs_levelset_chk $EXTRA > ign_chk.log 2>&1 || { echo "the checkpoint run failed"; tail -20 ign_chk.log; exit 1; }
[ -d chk00197 ] || { echo "no chk00197 written"; exit 1; }

${MPIRUN:-} "$EXE" inputs_levelset_restart $EXTRA > ign_ref.log 2>&1; rc_ref=$?
${MPIRUN:-} "$EXE" inputs_levelset_restart $OUT $EXTRA > ign_out.log 2>&1; rc_out=$?
ref=$(stats ign_ref.log); out=$(stats ign_out.log)
check "the reference restart runs (rc $rc_ref, cells and rate: $ref)" "$([ "$rc_ref" = "0" ] && [ "$ref" != "none none" ] && echo 1 || echo 0)"
check "the restart with the input ignition outside the domain runs (rc $rc_out)" "$([ "$rc_out" = "0" ] && echo 1 || echo 0)"
check "and ends as the reference does ($out against $ref)" "$([ "$out" = "$ref" ] && [ "$ref" != "none none" ] && echo 1 || echo 0)"

${MPIRUN:-} "$EXE" inputs_levelset_straight $OUT max_step=1 amrex.call_addr2line=0 $EXTRA > ign_fresh.log 2>&1; rc_fresh=$?
check "a fresh start with that ignition stops (rc $rc_fresh) with the message" \
      "$([ "$rc_fresh" != "0" ] && grep -q 'no cells were marked as burned' ign_fresh.log && echo 1 || echo 0)"

rm -rf chk00197 plt* fire_plt*
if [ "$fail" = "0" ]; then echo "ALL PASS"; else echo "SOME FAILED"; fi
exit $fail
