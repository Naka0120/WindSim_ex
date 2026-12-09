#!/bin/bash
# Reproduction run from 2250 with divergence watchdog and memory/disk monitor (runs inside the VM).
source /opt/openfoam13/etc/bashrc
C=/home/ubuntu/windhazard_cases
S=$C/USJ_270deg_8714d17e_ext
R=$C/USJ_270deg_8714d17e_rep
set -e
rm -rf $R; mkdir -p $R/keep
cp -al $S/constant $R/constant
cp -r $S/system $R/system
cp /home/ubuntu/controlDict.rep $R/system/controlDict
for p in 0 1 2 3; do
  mkdir $R/processor$p
  cp -al $S/processor$p/constant $R/processor$p/constant
  cp -al $S/processor$p/2250 $R/processor$p/2250
done
set +e
cd $R
# restart-data check: header (format/arch) and checksum equality with the source
for f in U p k epsilon nut phi; do
  echo "$f $(grep -a -m1 -E 'format' processor0/2250/$f | tr -s ' ') $(grep -a -m1 arch processor0/2250/$f | tr -s ' ') $(md5sum < processor0/2250/$f | cut -c1-12) $(md5sum < $S/processor0/2250/$f | cut -c1-12)"
done > restart_check.txt
mpirun -np 4 foamRun -parallel > log.solver.rep 2>&1 &
MPID=$!
STOP=""
while kill -0 $MPID 2>/dev/null; do
  echo "$(date +%T) $(free -m | awk '/Mem:/{print "mem_used",$3,"avail",$7} /Swap:/{print "swap_used",$3}' | tr '\n' ' ') case_MB $(du -sm $R | cut -f1) disk_avail $(df -m / | awk 'NR==2{print $4}') it $(grep -a '^Time = ' log.solver.rep | tail -1)" >> mem.log
  # keep a pre-onset baseline
  if [ -d processor0/2300 ] && [ ! -d keep/2300 ]; then sleep 2; for p in 0 1 2 3; do mkdir -p keep/2300/processor$p; cp -al processor$p/2300/. keep/2300/processor$p/; done; fi
  if grep -a -qiE 'Initial residual = (nan|-?inf)|sum local = (nan|-?inf)' log.solver.rep; then STOP="nan_or_inf"; fi
  SL=$(grep -a 'sum local' log.solver.rep | tail -1 | sed -E 's/.*sum local = ([^,]+),.*/\1/')
  if [ -n "$SL" ] && awk -v v="$SL" 'BEGIN{exit !(v+0 >= 1e-4)}'; then STOP="sum_local_ge_1e-4 ($SL)"; fi
  if [ -n "$STOP" ]; then
    echo "WATCHDOG STOP: $STOP at $(grep -a '^Time = ' log.solver.rep | tail -1)" | tee -a mem.log
    pkill -f 'foamRun -parallel'; sleep 3; pkill -9 -f 'foamRun -parallel'
    break
  fi
  sleep 3
done
wait $MPID; echo "solver_exit=$?"
echo "stop=$STOP"; tail -2 mem.log; cat restart_check.txt
grep -a '^Time = ' log.solver.rep | tail -1; ls processor0 keep
