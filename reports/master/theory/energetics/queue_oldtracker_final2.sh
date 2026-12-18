#!/bin/bash
# OLDTRACKER_FINAL part 2 (2026-12-18 12:20): replaces the rest of queue_oldtracker_final.sh after forcefit_vt.py failed (Q undefined; fixed).
# Keeps <= 12 processes: selfflow ff12/oval (8, started by part 1) are still running at launch.
cd /home/baloewe/Physics/Overcharged/reports/master/theory/energetics
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
F=/home/baloewe/Physics/Overcharged/runs; LOG=queue_oldtracker_final.log
FF36="$F/fineflow/eps* $F/fineflow2/eps* $F/fineflow3/eps*"; FF12="$F/fineflow/eps* $F/fineflow2/eps*"
echo "$(date) part 2 start: smoke test of forcefit_vt.one" >> $LOG
python3 -c "
import sys; sys.argv=['x']; sys.path.insert(0,'.')
import forcefit_vt as FV; o, c = FV.one('$F/fineflow/eps1.0_s1'); print('smoke ok', len(o), c)" > forcefit_vt_smoke.log 2>&1 || { echo "$(date) SMOKE FAILED, stop" >> $LOG; exit 1; }
echo "$(date) smoke ok; forcefit ff36" >> $LOG
[ -s forcefit_ff36_vt.txt ] || NPROC=4 python3 forcefit_vt.py ff36_vt $FF36 > forcefit_ff36_vt.log 2>&1 &
P1=$!
while pgrep -f selfflow_mask_vt.py > /dev/null; do sleep 30; done
echo "$(date) selfflow ff12/oval finished; forcefit ff12 + vortdef oval" >> $LOG
[ -s forcefit_ff12_vt.txt ] || NPROC=4 python3 forcefit_vt.py ff12_vt $FF12 > forcefit_ff12_vt.log 2>&1 &
[ -s vortdef_oval_vt.txt ] || NPROC=4 python3 vortdef_vt.py oval $F/ovalfine/ba* > vortdef_oval_vt.log 2>&1 &
wait; echo "$(date) forcefit ff36/ff12, vortdef oval done" >> $LOG
[ -s qcrit_ovals25_vt.txt ] || SIGMA=2.5 NPROC=4 python3 qcrit_vt.py ovals25 $F/ovalfine/ba* > qcrit_oval_vt.log 2>&1 &
[ -s selfflow_bulk_mask_vt.txt ] || TAG=_bulk NPROC=2 python3 selfflow_mask_vt.py $F/bulkfine/eps* > selfflow_bulk_mask_vt.log 2>&1 &
[ -s forcefit_bulk_vt.txt ] || NPROC=2 python3 forcefit_vt.py bulk_vt $F/bulkfine/eps* > forcefit_bulk_vt.log 2>&1 &
[ -s ovaldef_vt.txt ] || python3 ovaldef_vt.py 4 > ovaldef_vt.log 2>&1 &
wait; echo "$(date) part 2 ALL DONE" >> $LOG
