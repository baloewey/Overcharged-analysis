#!/bin/bash
# Review B1 (2026-12-17): masked reruns of forcefit (ff36, bulk) and selfflow (ff12, bulk) on the same run sets as queue_ff36.sh / queue_bulk*.sh. <= 10 processes.
cd /home/baloewe/Physics/Overcharged/reports/master/theory/energetics
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
F=/home/baloewe/Physics/Overcharged/runs
NPROC=6 python3 forcefit_mask.py ff36 $F/fineflow/eps* $F/fineflow2/eps* $F/fineflow3/eps* > forcefit_ff36_mask.log 2>&1 &
NPROC=2 python3 forcefit_mask.py bulk $F/bulkfine/eps* > forcefit_bulk_mask.log 2>&1 &
TAG=_ff12 python3 selfflow_mask.py $F/fineflow/eps* $F/fineflow2/eps* > selfflow_ff12_mask.log 2>&1 &
TAG=_bulk python3 selfflow_mask.py $F/bulkfine/eps* > selfflow_bulk_mask.log 2>&1 &
wait; echo "$(date) mask done" >> queue_mask.log
