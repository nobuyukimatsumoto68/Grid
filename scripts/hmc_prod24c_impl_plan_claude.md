# 24c light-ensemble HMC extension -- impl plan

## Goal
Extend Sungwoo's 24^3x48 SU(4) $N_f=1$ Mobius-EOFA streams (m0.01 @ $\beta$=10.8,
m0.05 @ $\beta$=10.84) with more trajectories, to reduce the statistical wiggles in the
light-mass $\sigma$ channel (LSD call 2026-10-06). Mimic the 32c production setup
(`run_prod32c_claude.sh` + `submit_hmc_prod_tuolumne_claude.sh` + `ip_hmc_mobius_claude.xml`).

Methods: HMC with exact one-flavour ratio (EOFA), Y.-C. Chen and T.-W. Chiu,
PLB 738 (2014) 55, arXiv:1403.1683; Hasenbusch mass preconditioning (later, separate),
M. Hasenbusch, hep-lat/0107019.

## Facts established (2026-10-06)
- Checkpoints: `/p/lustre5/matsumoto5/conf_nc4nf1_2448/conf_nc4nf1_2448_b<b>_m<m>/`
  `conf_nc4nf1_2448_b<b>_m<m>_{lat,rng}.<traj>` (NERSC, `LoadNerscCheckpointer`).
  m0.01: latest 758, saved every 2 from 74 (every 4 before). m0.05: latest 2136, every 4.
- Producing binary (most likely): `dweofa_mobius_HSDM_v3.cc` (only Mobius-EOFA HMC source
  at the 2024-09-18 tuo-prod build; BC {1,1,1,-1} since 2024-04-18).
- v3 and v4/v5 define the SAME action: Wilson gauge $\beta$; Mobius EOFA
  $\det[D(m)/D(pv=1)]$; BC {1,1,1,-1}; MinimumNorm2, Level1 EOFA (x1), Level2 gauge (x4);
  Ls, $M_5$, b, c, mass, ApplySmearing from XML. v4/v5 differ only in solvers
  (mixed precision; action tol 1e-10, force tol 1e-6) -> same target distribution.
- Physics XML values: user states they equal the 32c XML (Ls 16, $M_5$ 1.5, b 1.5, c 0.5,
  no smearing); NERSC headers do not carry these. Chunk 2 validates.

## Files
- `Grid/scripts/submit_hmc_prod24c_tuolumne_claude.sh` (new; copy of the 32c submit,
  24c grid/mpi/nodes)
- `Grid/scripts/run_prod24c_claude.sh` (new; driver for the two 24c streams)
- `Grid/scripts/ip_hmc_mobius_24c_claude.xml` (new; from the 32c XML)
- `Grid/scripts/submit_hmc_repro24c_claude.sh` (new; chunk 2 validation job)

## Chunks
1. 24c launcher + driver + XML.
   Files: submit_hmc_prod24c_tuolumne_claude.sh, run_prod24c_claude.sh, ip_hmc_mobius_24c_claude.xml
   - `--grid 24.24.24.48`; nodes/mpi per open question Q3.
   - per-stream: beta, mass, saveInterval (2 for m0.01, 4 for m0.05), config/rng prefix
     = Sungwoo's `conf_nc4nf1_2448_b.._m.._{lat,rng}`, APP_BIN.
   - runtime resume / target / wall-blocker logic unchanged from 32c.
   STATUS: DONE (written + syntax-checked locally, NOT built/run on the cluster).
   - `Grid_sdm_build/src/gauge_gen_Nc4/dweofa_mobius_HSDM_v5_gmult_claude.cc`: v5 + GAUGE_MULT env.
   - `Grid_sdm_build/src/gauge_gen_Nc4/build_dweofa_v5_gmult_claude.sh`: cluster build -> bin/.
   - `Grid/scripts/ip_hmc_mobius_24c_claude.xml`: MDsteps 16, placeholders.
   - `Grid/scripts/submit_hmc_prod24c_tuolumne_claude.sh`: from the CLUSTER 32c submit (with
     APP_BIN/TPT_OVERRIDE); 2 nodes; differences vs 32c: no-checkpoint = ERROR (never HotStart
     a continuation), NTRAJ_TARGET required, Hasenbusch block dropped; TPT bootstrap 750 s = guess.
   - `Grid/scripts/run_prod24c_claude.sh`: NTRAJ required; new dirs
     `/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont/<cfgname>/` seeded by cp -n of Sungwoo's
     latest lat/rng; GAUGE_MULT=10; job names hmc24_<b>_<m>.
2. SKIPPED (user 2026-10-06: action taken as correct = 32c XML values).
   Reproduction test (m0.01), not run: restart from his checkpoint 756 in a scratch dir (copies of
   lat.756 + rng.756), run 2 trajectories with saveInterval 2, compare the regenerated
   lat.758 NERSC header (plaquette, link trace) and dH with his lat.758.
   Files: submit_hmc_repro24c_claude.sh
   Expect agreement to rounding if binary + XML + RNG match (v3); with v4/v5 the mixed-precision
   solver changes the MD path slightly -> plaquette close, not identical.
3. Production chains to the target. STATUS 2026-10-20: RUNNING. Debug m0.01 OK (2 traj accepted,
   ~805 s/traj); m0.1 debug ~247 s/traj (fits 4h: 40 traj/job). Acceptance 2026-10-12: m0.01 86%,
   m0.05 95%. Latest seen 2026-10-20: m0.01 884, m0.05 2408.
   Files: run_prod24c_claude.sh

## Decisions (user, 2026-10-06)
- Physics XML values as in 32c (Ls 16, $M_5$ 1.5, b 1.5, c 0.5, no smearing) -- OK.
- Production binary may be newer than v3 (same action).
- Integrator for production: gauge level multiplier 10 (currently hard-coded 4 in
  v3/v4/v5: `ActionLevel Level2(4)`), MDsteps ~16 (MinimumNorm2, trajL 1.0).
  -> needs a binary variant; implementation choice pending (see Q6).

## Open questions
- Q1 RESOLVED: per-stream max target = 2x latest at start: m0.01 1516, m0.05 4272
  (`ntrajs` in run_prod24c_claude.sh). Each driver run = one 4h job per stream with graceful
  wall stop; re-run to extend, observe dH / acceptance / time per traj in between.
- 2026-10-07: m0.1 (b10.865) ADDED as stream 2: saveInterval 20 (as Sungwoo), target 8300
  (= 4640 + 183 cfgs x 20, i.e. 2x configs). CAVEAT: a 4h wall fits a 20-traj block only if
  per-traj <= ~583 s measured (x1.2 margin, 400 s overhead); m0.1 per-traj time UNMEASURED.
- Q2 RESOLVED: NEW directory, continuing from Sungwoo's latest checkpoint (copied, his
  directory untouched).
- Q3 RESOLVED: 2 nodes (8 GPUs, mpi 1.2.2.2, local 24.12.12.24).
- Q4 RESOLVED: base = v5. Repro test (chunk 2) still uses v3 with MD30 / multiplier 4
  so it can reproduce lat.758.
- Q5 RESOLVED: MDsteps ~16, gauge multiplier 10.
- Q6 RESOLVED: env var. New copy `dweofa_mobius_HSDM_v5_gmult_claude.cc` reads GAUGE_MULT
  (default 4 = v5 behaviour).
- Hasenbusch: deferred to a separate tuning copy (masses not tuned).

## 32c streams (2026-11-06)

Inventory (Grid/scripts/check_configs_tuo_claude.sh, read-only, discovers every *lat.<traj> dir under /p/lustre5/matsumoto5):
32c in /p/lustre5/matsumoto5/32_64_<m>/beta<beta>m<m>/ckpoint_{lat,rng}.<traj>: m0.01 100 (4..400, every 4, 2026-07-24),
m0.05 100 (4..400, 2026-07-22), m0.1 60 (20..1200, every 20), m0.2 79 (..1580), m0.3 95 (..1900), m0.4 100 (..2000), all
last written 2026-06-08 (heavy). Tuning runs tune_32_64_m0.0{1,5}/beta10.{7,8,9}. 24c: originals end Jan-Feb 2025; _cont
stopped 2026-10-13 (m0.01 884, m0.05 2408, m0.1 4880). No HMC job queued (2026-11-06).

User 2026-11-06: resume 32c m0.1-m0.3 to 100 configs (= traj 2000). New driver `run_prod32c_heavy_claude.sh` (copies each
stream's own last-used ip_hmc_mobius.xml -> ip_hmc_mobius_claude.xml, CheckpointStart; chained jobs hmc_<beta>_<mass>,
WALL 360m, NTRAJ 2000). Batch `submit_hmc_prod_tuolumne_claude.sh` FIXED: <Trajectories> is a COUNT (Grid HMC.h:257),
now NRUN = CAP - latest (was the absolute CAP, as the 24c script already fixed); ColdStart -> CheckpointStart; timing also
read from the old 32c_<id> logs. Dry run on a fake stream OK. NOT yet submitted (user runs it).
- 2026-11-06 SUBMITTED by the user (driver run twice -> 2 chained jobs per stream): m0.1 f3iZKHVxR5fd -> f3iZYUNPEVUj,
  m0.2 f3iZKHm1dnej -> f3iZYUdrAzyM, m0.3 f3iZKJ152yeP -> f3iZYUtyqfoV; settings printed by the driver match the original
  runs (MDsteps 20/18/16, saveInterval 20, target 2000). NEXT: measure per-traj time from hmc_prod_<id>, check progress
  with check_configs_tuo_claude.sh, re-run the driver for more m0.1 allocations.
- 2026-11-09: first 2 jobs/stream COMPLETED (11-07): m0.1 1200 -> 1280 (64 cfgs), m0.2 1580 -> 1700 (85), m0.3 1900 -> 2000
  (100, DONE). Measured per-traj now: m0.1 ~251 s, m0.2 ~180 s, m0.3 ~156 s. The blocker had taken the max over the old
  32c_<id> logs (340/262/255 s) -> only 40/60 traj per 6 h job; REVERTED (user) to hmc_prod_* logs only -> expect ~60 (m0.1)
  / ~80 (m0.2) per job. Remaining: m0.1 720 traj (~12 jobs), m0.2 300 traj (~4 jobs). Queue with ONLY=0.1 / ONLY=0.2.
- 2026-11-09 STATE: m0.1 chain of 12 (head f3j61xVysvm5) and m0.2 chain of 4 (head f3j621WcdL4w) queued, not yet run
  (m0.1 at traj 1280, m0.2 at 1700). NEXT: confirm ~60 / ~80 traj per job after the first ones finish
  (check_configs_tuo_claude.sh). 24c _cont restart still undecided by the user.
