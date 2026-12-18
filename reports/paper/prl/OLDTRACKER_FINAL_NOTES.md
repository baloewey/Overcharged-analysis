# OLDTRACKER_FINAL — running notes (resume file)
Task: redo SI S12 analyses that still use the old 2-t.u. NN chain (energetics.events) with validated events
(energetics_general_vt.events_vt). Rules: no git, no .tex edits, no overwriting (suffix _vt), local only, <= 12 procs,
detached jobs. Deliverable: reports/paper/prl/OLDTRACKER_FINAL.md.

## Step log
- 2026-12-18 11:10 started; read scripts (selfflow[_mask], vortdef, qcrit, forcefit[_mask,_vt], regsplit, ovaldef, energetics_general_vt).
  Machine idle (32 cores, 61 GB).
- 11:10 NEW SCRIPTS in T/energetics: selfflow_mask_vt.py, vortdef_vt.py, qcrit_vt.py, ovaldef_vt.py (copies with events_vt);
  forcefit_vt.py patched (lo -21 -> -20 to match old chain lags; NPROC env; _counts.npy).
- 11:10 LAUNCHED (setsid) T/energetics/queue_oldtracker_final.sh -> queue_oldtracker_final.log (phase lines). Each step is skipped if its
  .txt exists, so re-launching the queue resumes. Phases: 1 forcefit_ff36_vt / vortdef_ff36_vt / qcrit_ff36s25_vt (4 procs each);
  2 selfflow_ff12_mask_vt, forcefit_ff12_vt, selfflow_oval_mask_vt; 3 vortdef_oval_vt, qcrit_ovals25_vt, selfflow_bulk_mask_vt,
  forcefit_bulk_vt; 4 ovaldef_vt (shape sweep ovals+ellipses, 10 seeds). Logs <name>.log next to outputs.
  (If killed midway: check `ps aux | grep _vt.py`; if none running and log not ALL DONE, re-run `setsid nohup ./queue_oldtracker_final.sh &`.)
- 11:25 DONE item 5a (shape-sweep region split, validated, 10 seeds): figs/cand/scripts/plot_etsg_reg_v3_vt.py -> figs/cand/fig_etsg_reg_vt.png/.pdf,
  figs/cand/scripts/etsg_reg_K44_vt_10s.txt. Asp>=1.4 escapes tip/mid/flank 1707/1876/1747 (cos), energies ~303/306/313.
  Controls cos tau: tip 0.42-0.45, mid 0.33-0.34, flank 0.26-0.29 (old 0.46-0.47 vs 0.25-0.30). Same run-up in all regions (esc -> 0.73-0.78 at 0).
- 11:30 Written (not yet run, run after phase 1/2): T/energetics/regsplit_vt.py (-> regsplit_ff36_vt.txt; masked force fit by region),
  T/energetics/closedlaw_vt.py (-> closedlaw_ff12_vt.txt; reproduces old R2 0.22 / alpha 0.79 / mu 0.0027 / residents 0.055 vs 0.056 exactly from forcefit_ff12.npy;
  needs forcefit_ff12_vt.npy). Candidate plot scripts in figs/cand/scripts: fig_selfflow_ff12_v3_vt.py (REPLOT=1 TAG=_ff12),
  fig_vortdef_ff36_v3_vt.py (arg ff36), fig_qcrit_ff36s25_v3_vt.py (SIGMA=2.5, arg ff36s25); run each via reports/figstyle/run.sh.
- Main letters: no number depends on these analyses (30-47% is jetmap, event-free; Fig 4e already validated); only the qualitative
  "Only then does its jet turn inward" (main_v3_tyler l.155) rests on selfflow.
- 12:12 phase 1: vortdef_ff36_vt, qcrit_ff36s25_vt DONE (validated: 2818 escapes, 611 depleting, all 611 used; old 411).
  forcefit_vt.py FAILED (NameError Q; never-run script) -> fixed (Q = bc["Q"]). Killed part-1 queue + its forcefit ff12 job.
- 12:20 LAUNCHED queue_oldtracker_final2.sh (smoke test -> forcefit ff36_vt; after selfflow ff12/oval finish: forcefit ff12_vt + vortdef oval;
  then qcrit ovals25, selfflow bulk, forcefit bulk, ovaldef_vt). Log lines in queue_oldtracker_final.log ("part 2 ALL DONE" at end).
  Resume: if no _vt.py processes and no "part 2 ALL DONE", rerun `setsid nohup ./queue_oldtracker_final2.sh &` (steps skip if .txt exists).
- 12:25 RESULTS vortdef_ff36_vt (611 events; old 411): wall lobe 0.01/0.05/0.18/0.34/0.44 at -40/-20/-10/-4/0, 0.70 at +4 (old 0.03/0.08/0.19/0.34/0.46, 0.69);
  controls 0.07-0.11 (old 0.07-0.14); core -0.034 -> -0.006 (old -0.033 -> -0.003); depth at -10: 2.1 (old 2.2); by-depth rows identical (sanity). HOLDS.
  qcrit_ff36s25_vt: P(dQ<1) 58-64% to -10 (old same), 83% at 0 (old 89), 90% at +4/+6 (old 91/94), med 0.25; Qn>0 57-62% at -20..-10 (old 61-65),
  controls 45-50% (old 42-51), 43% at -40 (old 45); Qn<0 at 0: 67% (old 64). HOLDS WITH NEW NUMBERS.
  Figures: figs/cand/fig_vortdef_ff36_vt.png/.pdf, figs/cand/fig_qcrit_ff36s25_vt.png/.pdf (viewed, OK).
- 12:27 smoke test caught 2nd bug in forcefit_vt (sg undefined) -> fixed; queue_oldtracker_final2.sh relaunched.
- 12:30 Old-chain event counts (energetics.events, cap 50): ff12 65, ff36 411, ovalfine 105, bulkfine 61. Validated (events_vt, cap 50): ff12 102 (437 escapes),
  ff36 611 (2818), ovalfine 175 (765).
  selfflow_ff12_mask_vt: cos 0.18 -> 0.75 (old 0.14 -> 0.72); core 0.226 at 0 (old 0.228); ring -0.006..-0.037; excess 0.237 vs v_jet cos tau 0.237
  (old 0.243 vs 0.227); v_def 0.06 at -10, 0.37 at 0 (old 0.08, 0.34); v_jet 0.317 unchanged. Fig figs/cand/fig_selfflow_ff12_vt.png (viewed). HOLDS WITH NEW NUMBERS.
  selfflow_oval_mask_vt: excess 0.232 vs est 0.236 at 0 (old unmasked 0.246 vs 0.240).
- 12:27 forcefit ff36_vt/ff12_vt + vortdef oval running (queue 2), then qcrit oval, bulk, ovaldef_vt.
- 12:45 drafting OLDTRACKER_FINAL.md (items 0-3 merged into OLDTRACKER_FINAL.md; PLACEHOLDER_ITEMS marks where 4-7 go)
- 12:55 forcefit_ff12_vt + closedlaw_ff12_vt.txt DONE: closed law (masked) R2 0.25 vs 0.34 measured, mu_n 0.0028+-0.0011 at K~32.5 (0.0021 at 44);
  old 0.22 vs 0.30, 0.0027+-0.0010 (0.0020). Residents: closed law 0.058 vs measured 0.055 (masked), depth 2.07, cos 0.35 (old 0.056 vs 0.055, 2.1, 0.34).
  vortdef_oval_vt DONE (175 events): wall lobe -0.07 (-40) -> 0.17 (-10) -> 0.52 (0) -> 0.77 (+4); controls 0.03-0.09; old -> 0.55 at 0. Holds.
- 13:00 started ovaldef_vt.py 8 manually (free cores; queue2 skips it if ovaldef_vt.txt exists)
- 12:56 ovaldef_vt DONE (2100 runs, 10 seeds): ovals aspect >= 1.4: escaper cos tau -40/-20/-10/0 = 0.24-0.30 / 0.38-0.48 / 0.50-0.62 / 0.69-0.77,
  controls 0.23-0.37 flat (old 3 seeds: 0.19-0.29 -> 0.72-0.77). Untilting precursor HOLDS.
- 13:08 session resumed after drop; forcefit ff36_vt still running (queue2). Spawned independent read-only code reviewer for all _vt scripts (memory rule).
- 13:15 reviewer: HIGH bug in regsplit_vt (read old vortdef/qcrit npy) -> FIXED before running; removed dead recompute branch in fig_vortdef_ff36_v3_vt.py; other pairs correct (low notes).
- 13:22 (coordinator request) killed only the queue_oldtracker_final2.sh shells (forcefit ff36_vt python job left running, 5 procs);
  launched queue_oldtracker_final3.sh: qcrit ovals25 (4), selfflow bulk (2), forcefit bulk (2) now; then waits for forcefit_ff36_vt.txt and runs
  regsplit_vt.py; ends with "part 3 ALL DONE" in queue_oldtracker_final.log. Total <= 12 procs. Resume: if no _vt.py running and no "part 3 ALL DONE",
  rerun queue_oldtracker_final3.sh (guards skip finished steps; if forcefit_ff36_vt.txt missing and nothing running, rerun forcefit ff36 by hand).
- 13:30 qcrit_ovals25_vt DONE (175 events): within 1 cell of Q=0 at departure 90% (old 92%, 105 events).
- 13:40 selfflow_bulk_mask_vt DONE (108 validated depleting of 273; old 61): cos 0.11->0.19 at -40..-20 (old 0.20->0.23), excess ~0 in band, ring +0.005..+0.03 (inward). fig_compare_bulk panel (d) uses shear_trigger.py (old events) - not redone, flagged.
- 13:53 ALL JOBS DONE (part 3 ALL DONE). forcefit_ff36_vt (masked): b_jet 0.96+-0.02, b_ring 1.06+-0.04, mu_n 0.0034 (K~32.5) = 0.0025 at K 44 (old 0.0012), drift -0.04;
  regsplit_ff36_vt: 244/208/159, jet 0.92-0.98, Q=0 at departure 79-88%. forcefit_bulk_vt b0 +0.059+-0.008.
- 14:05 DELIVERABLE COMPLETE: reports/paper/prl/OLDTRACKER_FINAL.md (all items, verbatim current-text quotes checked against si_v3_tyler.tex). Nothing left running.
