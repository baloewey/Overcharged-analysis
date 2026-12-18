#!/bin/bash
# OLDTRACKER_FINAL part 3 (2026-12-18 13:22): replaces the tail of queue_oldtracker_final2.sh (its shell was killed; its forcefit ff36_vt job keeps running).
# Runs the oval/bulk jobs now (4+2+2 procs, + 4 forcefit ff36 = 12), then regsplit_vt after forcefit_ff36_vt.txt appears.
cd /home/baloewe/Physics/Overcharged/reports/master/theory/energetics
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
F=/home/baloewe/Physics/Overcharged/runs; LOG=queue_oldtracker_final.log
echo "$(date) part 3 start: qcrit ovals25, selfflow bulk, forcefit bulk (forcefit ff36 still running from part 2)" >> $LOG
[ -s qcrit_ovals25_vt.txt ] || SIGMA=2.5 NPROC=4 python3 qcrit_vt.py ovals25 $F/ovalfine/ba* > qcrit_oval_vt.log 2>&1 &
[ -s selfflow_bulk_mask_vt.txt ] || TAG=_bulk NPROC=2 python3 selfflow_mask_vt.py $F/bulkfine/eps* > selfflow_bulk_mask_vt.log 2>&1 &
[ -s forcefit_bulk_vt.txt ] || NPROC=2 python3 forcefit_vt.py bulk_vt $F/bulkfine/eps* > forcefit_bulk_vt.log 2>&1 &
wait; echo "$(date) part 3: oval/bulk jobs done" >> $LOG
until [ -s forcefit_ff36_vt.txt ] || ! pgrep -f "forcefit_vt.py ff36_vt" > /dev/null; do sleep 30; done
[ -s forcefit_ff36_vt.txt ] && { [ -s regsplit_ff36_vt.txt ] || python3 regsplit_vt.py > regsplit_vt.log 2>&1; }
echo "$(date) part 3 ALL DONE (forcefit_ff36_vt.txt $( [ -s forcefit_ff36_vt.txt ] && echo present || echo MISSING ))" >> $LOG
