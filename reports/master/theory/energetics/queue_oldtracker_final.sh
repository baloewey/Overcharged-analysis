#!/bin/bash
# OLDTRACKER_FINAL (2026-12-18): validated-tracker reruns of the S12 escape analyses (same run sets as queue_ff36.sh / queue_mask.sh / queue_oval.sh / queue_bulk*.sh).
# <= 12 processes at any time; progress -> queue_oldtracker_final.log. Default Frank constants (as the original forcefit runs; SI converts mu_n to K = 44).
cd /home/baloewe/Physics/Overcharged/reports/master/theory/energetics
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
F=/home/baloewe/Physics/Overcharged/runs; LOG=queue_oldtracker_final.log
FF36="$F/fineflow/eps* $F/fineflow2/eps* $F/fineflow3/eps*"; FF12="$F/fineflow/eps* $F/fineflow2/eps*"
echo "$(date) phase 1 start (forcefit/vortdef/qcrit ff36)" >> $LOG
[ -s forcefit_ff36_vt.txt ] || NPROC=4 python3 forcefit_vt.py ff36_vt $FF36 > forcefit_ff36_vt.log 2>&1 &
[ -s vortdef_ff36_vt.txt ] || NPROC=4 python3 vortdef_vt.py ff36 $FF36 > vortdef_ff36_vt.log 2>&1 &
[ -s qcrit_ff36s25_vt.txt ] || SIGMA=2.5 NPROC=4 python3 qcrit_vt.py ff36s25 $FF36 > qcrit_ff36s25_vt.log 2>&1 &
wait; echo "$(date) phase 1 done" >> $LOG
[ -s selfflow_ff12_mask_vt.txt ] || TAG=_ff12 NPROC=4 python3 selfflow_mask_vt.py $FF12 > selfflow_ff12_mask_vt.log 2>&1 &
[ -s forcefit_ff12_vt.txt ] || NPROC=4 python3 forcefit_vt.py ff12_vt $FF12 > forcefit_ff12_vt.log 2>&1 &
[ -s selfflow_oval_mask_vt.txt ] || TAG=_oval NPROC=4 python3 selfflow_mask_vt.py $F/ovalfine/ba* > selfflow_oval_mask_vt.log 2>&1 &
wait; echo "$(date) phase 2 done (selfflow ff12/oval, forcefit ff12)" >> $LOG
[ -s vortdef_oval_vt.txt ] || NPROC=4 python3 vortdef_vt.py oval $F/ovalfine/ba* > vortdef_oval_vt.log 2>&1 &
[ -s qcrit_ovals25_vt.txt ] || SIGMA=2.5 NPROC=4 python3 qcrit_vt.py ovals25 $F/ovalfine/ba* > qcrit_oval_vt.log 2>&1 &
[ -s selfflow_bulk_mask_vt.txt ] || TAG=_bulk NPROC=2 python3 selfflow_mask_vt.py $F/bulkfine/eps* > selfflow_bulk_mask_vt.log 2>&1 &
[ -s forcefit_bulk_vt.txt ] || NPROC=2 python3 forcefit_vt.py bulk_vt $F/bulkfine/eps* > forcefit_bulk_vt.log 2>&1 &
wait; echo "$(date) phase 3 done (oval vortdef/qcrit, bulk selfflow/forcefit)" >> $LOG
[ -s ovaldef_vt.txt ] || python3 ovaldef_vt.py 12 > ovaldef_vt.log 2>&1
echo "$(date) phase 4 done (ovaldef_vt); ALL DONE" >> $LOG
