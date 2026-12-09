#!/bin/bash
# Continuous run 2000 -> 2400 (no restart at 2250) with divergence watchdog, memory/disk monitor,
# and bitwise comparison against the earlier runs (ext at 2250, rep at 2300..2370).
source /opt/openfoam13/etc/bashrc
C=/home/ubuntu/windhazard_cases
S=$C/USJ_270deg_8714d17e_ext
P=$C/USJ_270deg_8714d17e_rep
R=$C/USJ_270deg_8714d17e_cont
set -e
rm -rf $R; mkdir -p $R/keep
cp -al $S/constant $R/constant
cp -r $S/system $R/system
cp /home/ubuntu/controlDict.cont $R/system/controlDict
for p in 0 1 2 3; do
  mkdir $R/processor$p
  cp -al $S/processor$p/constant $R/processor$p/constant
  cp -al $S/processor$p/2000 $R/processor$p/2000
done
set +e
cd $R
for f in fvSchemes fvSolution decomposeParDict; do cmp -s system/$f $S/system/$f && echo "same $f" || echo "DIFF $f"; done > setup_check.txt
mpirun -np 4 foamRun -parallel > log.solver.cont 2>&1 &
MPID=$!
STOP=""; declare -A DONE
compare () {  # $1 time, $2 reference case
  local t=$1 ref=$2 res="" ok=1
  for p in 0 1 2 3; do for f in U p k epsilon nut phi; do
    a=$(md5sum < processor$p/$t/$f | cut -c1-16); b=$(md5sum < $ref/processor$p/$t/$f | cut -c1-16)
    [ "$a" = "$b" ] || { ok=0; res="$res processor$p/$f"; }
  done; done
  echo "$t vs $(basename $ref): $([ $ok = 1 ] && echo IDENTICAL || echo "DIFFERENT:$res")" >> compare.txt
}
while kill -0 $MPID 2>/dev/null; do
  echo "$(date +%T) $(free -m | awk '/Mem:/{print "mem_used",$3,"avail",$7} /Swap:/{print "swap_used",$3}' | tr '\n' ' ') case_MB $(du -sm $R | cut -f1) disk_avail $(df -m / | awk 'NR==2{print $4}') it $(grep -a '^Time = ' log.solver.cont | tail -1)" >> mem.log
  for t in 2250 2300 2310 2320 2330 2340 2350 2360 2370; do
    if [ -z "${DONE[$t]}" ] && [ -f processor3/$t/phi ] && [ -d processor3/$((t+1)) -o -n "$(grep -a "^Time = $((t+2))s" log.solver.cont)" ]; then
      sleep 2
      if [ $t = 2250 ]; then compare $t $S; else compare $t $P; fi
      case $t in 2300|2310|2320) for p in 0 1 2 3; do mkdir -p keep/$t/processor$p; cp -al processor$p/$t/. keep/$t/processor$p/; done;; esac
      DONE[$t]=1
    fi
  done
  if grep -a -qiE 'Initial residual = (nan|-?inf)|sum local = (nan|-?inf)' log.solver.cont; then STOP="nan_or_inf"; fi
  SL=$(grep -a 'sum local' log.solver.cont | tail -1 | sed -E 's/.*sum local = ([^,]+),.*/\1/')
  if [ -n "$SL" ] && awk -v v="$SL" 'BEGIN{exit !(v+0 >= 1e-4)}'; then STOP="sum_local_ge_1e-4 ($SL)"; fi
  if [ -n "$STOP" ]; then
    echo "WATCHDOG STOP: $STOP at $(grep -a '^Time = ' log.solver.cont | tail -1)" | tee -a mem.log
    pkill -f 'foamRun -parallel'; sleep 3; pkill -9 -f 'foamRun -parallel'
    break
  fi
  sleep 3
done
wait $MPID; echo "solver_exit=$?"
echo "stop=$STOP"; cat setup_check.txt compare.txt; tail -1 mem.log
grep -a '^Time = ' log.solver.cont | tail -1; ls processor0 keep
