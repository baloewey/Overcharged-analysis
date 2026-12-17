#!/bin/bash
# Validated-tracker recheck of the shape-sweep escape energetics (2026-12-17): energetics_general_vt.py; one constant K = 44 as etsg_shapes_reg_K44.
cd /home/baloewe/Physics/Overcharged/reports/master/theory/energetics
export FRANK_K1=44 FRANK_K3=44 NPROC=12 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
SW=/home/baloewe/Physics/Overcharged/runs/shapes_server
CAP=10 ELAGS=99 CLAGS=99 python3 energetics_general_vt.py shapes_vt_cos $(ls -d $SW/ellipse/*/*/*/s* $SW/circle/circle/*/*/s*) > etsg_shapes_vt_cos.log 2>&1
CAP=3 python3 energetics_general_vt.py shapes_vt_E_s01-03 $(ls -d $SW/ellipse/*/*/*/s0[123] $SW/circle/circle/*/*/s0[123]) > etsg_shapes_vt_E_s01-03.log 2>&1
CAP=3 python3 energetics_general_vt.py shapes_vt_E_s04-10 $(ls -d $SW/ellipse/*/*/*/s0[4-9] $SW/ellipse/*/*/*/s10 $SW/circle/circle/*/*/s0[4-9] $SW/circle/circle/*/*/s10) > etsg_shapes_vt_E_s04-10.log 2>&1
echo "$(date) done" >> queue_vt.log
