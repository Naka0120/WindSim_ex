#!/bin/bash
# Notch-refined mesh (USJ_270deg_80994664): continuous run 2000 -> 3000 with unchanged numerics.
# Only diagnostics (per-iteration probes / patch fluxes / field extrema, writes every 50) are added.
# Watchdog = the pipeline criteria: NaN/Inf, continuity sum local >= 1, domain max |U| >= 110.8 m/s
# (3 x inflow at domain top, checked from 50 iterations after the start of this run), plus a memory guard.
source /opt/openfoam13/etc/bashrc
C=/home/ubuntu/windhazard_cases
S=$C/USJ_270deg_80994664          # original run (not modified; 2000 is read via hard links)
R=$C/USJ_270deg_80994664_cont
VMAX=110.78250281257631; SPEED_FROM=2050; MEM_MIN_MB=150
set -e
rm -rf $R; mkdir -p $R/keep $R/0
cp -al $S/constant $R/constant
cp -r $S/system $R/system
cp /home/ubuntu/controlDict.cont3000 $R/system/controlDict
mkdir $R/2000; for f in U p k epsilon nut phi; do cp -al $S/2000/$f $R/2000/$f; done; cp -r $S/2000/uniform $R/2000/
cp -r $S/0/. $R/0/                 # boundary-condition reference only (decomposePar needs no 0 here)
set +e
cd $R
for f in fvSchemes fvSolution decomposeParDict; do cmp -s system/$f $S/system/$f && echo "same $f" || echo "DIFF $f"; done > setup_check.txt
diff <(sed -n '/^functions/q;p' $S/system/controlDict) <(sed -n '/^functions/q;p' system/controlDict) >> setup_check.txt
decomposePar -time 2000 -force > log.decomposePar 2>&1 || { echo "decomposePar failed"; exit 1; }
rm -rf $R/2000                      # decomposed copy is used; the original stays in $S/2000
mpirun -np 4 foamRun -parallel > log.solver.cont 2>&1 &
MPID=$!
STOP=""; declare -A DONE
while kill -0 $MPID 2>/dev/null; do
  AV=$(free -m | awk '/Mem:/{print $7}'); SW=$(free -m | awk '/Swap:/{print $4}')
  IT=$(grep -a '^Time = ' log.solver.cont | tail -1 | sed -E 's/Time = ([0-9]+)s?/\1/')
  echo "$(date +%T) $(free -m | awk '/Mem:/{print "mem_used",$3,"avail",$7} /Swap:/{print "swap_used",$3}' | tr '\n' ' ') case_MB $(du -sm $R | cut -f1) disk_avail $(df -m / | awk 'NR==2{print $4}') it $IT" >> mem.log
  for t in 2300 2350 2500 3000; do   # keep representative fields (hard links survive purgeWrite)
    if [ -z "${DONE[$t]}" ] && [ -f processor3/$t/phi ] && [ -n "$(grep -a "^Time = $((t+1))s" log.solver.cont)" -o $t = 3000 ]; then
      sleep 2; for p in 0 1 2 3; do mkdir -p keep/$t/processor$p; cp -al processor$p/$t/. keep/$t/processor$p/; done; DONE[$t]=1
    fi
  done
  if grep -a -qiE 'Initial residual = (nan|-?inf)|sum local = (nan|-?inf)' log.solver.cont; then STOP="nan_or_inf"; fi
  SL=$(grep -a 'sum local' log.solver.cont | tail -1 | sed -E 's/.*sum local = ([^,]+),.*/\1/')
  if [ -n "$SL" ] && awk -v v="$SL" 'BEGIN{exit !(v+0 >= 1)}'; then STOP="continuity sum local >= 1 ($SL)"; fi
  if [ -n "$IT" ] && [ "$IT" -ge $SPEED_FROM ]; then
    L=$(grep -a -E '^Time = |maxMag\(all\) of U = ' log.solver.cont | awk -v v=$VMAX -v t0=$SPEED_FROM '
      /^Time = /{t=$3+0; next}
      t>=t0 {for(i=2;i<=NF;i++) if($i=="=" && $(i-1)=="U" && $(i+1)+0>=v){print "iteration " t ": " $0; exit}}')
    if [ -n "$L" ]; then STOP="max |U| >= $VMAX: $L"; fi
  fi
  if [ $((AV + SW)) -lt $MEM_MIN_MB ]; then STOP="memory guard (avail ${AV} MB + swap free ${SW} MB)"; fi
  if [ -n "$STOP" ]; then
    echo "WATCHDOG STOP: $STOP at iteration $IT" | tee -a mem.log
    pkill -f 'foamRun -parallel'; sleep 3; pkill -9 -f 'foamRun -parallel'
    break
  fi
  sleep 5
done
wait $MPID; echo "solver_exit=$?"
echo "stop=$STOP"; cat setup_check.txt; tail -1 mem.log
grep -a '^Time = ' log.solver.cont | tail -1; ls processor0 keep
