# 24c HMC extension: targets + retuning before the restart -- impl plan

Status (2026-12-15, saved): retune 5.1 + 5.2 batch 1 DONE (Sec. 7 RESULT sections); hbmix adopted; Sec. 8 Q5: sea M5 1.8
for 24c m0.1 / m0.4 only. PRODUCTION RESTART SUBMITTED (Sec. 7 "Production restart"): f3rAnFjkxguu (m0.01, MD 12),
f3rAnFzZMX5Z (m0.05, MD 10), f3rAnGFPELXZ (m0.1, M5 1.8, MD 16, resumes from Sungwoo's lat.4640; ours 4641-4880 archived
to /p/lustre5/matsumoto5/conf_nc4nf1_2448_cont_archive_M5wrong/). NEXT: check the m0.1 log (resume 4640, M5 1.8); m0.1 /
m0.4 step-size retune at M5 1.8 (user decision pending); 5.2 batch 2 on hold; m0.4 production not started; 32c M5 check.

References: Hasenbusch mass preconditioning, M. Hasenbusch, Phys. Lett. B519 (2001) 177, hep-lat/0107019; nested
(multi-timescale) integration, J. C. Sexton, D. H. Weingarten, Nucl. Phys. B380 (1992) 665; minimum-norm 2MN integrator,
I. P. Omelyan, I. M. Mryglod, R. Folk, Comput. Phys. Commun. 151 (2003) 272; EOFA, Y.-C. Chen, T.-W. Chiu, Phys. Lett.
B738 (2014) 55, arXiv:1403.1683; Hasenbusch + multiple time scales in practice, C. Urbach et al., Comput. Phys. Commun.
174 (2006) 87, hep-lat/0506011; autocorrelations, U. Wolff, hep-lat/0306017.

## 1. Targets (user 2026-12-02: ~10 independent Q samples; m0.2 stays at ~13)

$$
N_Q \approx \frac{\text{span}}{2\,\tau_\text{int}(Q)}, \qquad \text{span}_{10} = 20\,\tau_\text{int}.
$$

| stream | $\tau_\text{int}$ | start of span | current end | $N_Q$ now | target end | $N_Q$ at target | added traj | $t_\text{traj}$ | wall | node-h |
|---|---|---|---|---|---|---|---|---|---|---|
| m0.01 | 71 | 100 | 884 | 5.5 | 1516 | 10.0 | 632 | 805 s | 141 h | 283 |
| m0.05 | 192 | 500 | 2408 | 5.0 | 4272 | 9.8 | 1864 | ~373 s | ~193 h | ~386 |
| m0.1 | 362 | 1000 | 4880 | 5.4 | 8300 | 10.1 | 3420 | 247 s | 235 h | 469 |
| m0.3 | 375 | 1000 | 7980 | 9.3 | 8500 | 10.0 | 520 | ~154 s | ~22 h | ~44 |
| m0.4 | 709 | 1000 | 9980 | 6.3 | 15180 | 10.0 | 5200 | ~154 s | ~222 h | ~445 |

Recheck: all targets CONFIRMED (m0.3 $1000 + 7500 = 8500$; m0.4 $1000 + 14180 = 15180$, +3.7 samples). Corrections: m0.3
gains $520/750 = 0.7$ of a sample (9.3 -> 10.0), not 1. m0.05 / m0.3 / m0.4 $t_\text{traj}$ are NOT measured on 24c
(m0.05 inferred from its progress vs m0.01; m0.3 / m0.4 from 32c, m0.4 assumed = m0.3); the tuning runs below measure them.
Total ~1630 node-h at the current settings; one chain per stream (2 nodes), streams in parallel; wall ~10 days
(m0.1 and m0.4 longest).

## 2. Current setup (facts, corrections to the relayed summary)

- Production binary: `dweofa_mobius_HSDM_v5_gmult_claude.cc` = ONE EOFA ratio $\det[D(m)/D(\text{pv})]$, pv = 1.0, Mobius
  $L_s$ 16, $M_5$ 1.5, $b$ 1.5, $c$ 0.5; 2-level MinimumNorm2: fermion Level1 (mult 1), gauge Level2 (mult GAUGE_MULT from
  the env, 10 in the 24c continuation); MDsteps 16, trajL 1.0 (`ip_hmc_mobius_24c_claude.xml`); 2 nodes, mpi 1.2.2.2.
  Acceptance (Oct 2026): m0.01 86 %, m0.05 95 %.
- Hasenbusch variant: `dweofa_mobius_HSDM_hasenbusch_claude.cc`, built from v5 (NOT v5_gmult):
  $\det[D(m)/D(m_1)]\cdot\det[D(m_1)/D(\text{pv})]$, two EOFA ratios, 3 levels: light factor Level1 (mult 1), heavy factor
  Level2 (mult 2), gauge Level3 (mult 2), i.e. gauge at $2\times 2 = 4$ steps per coarse step (production: 10).
  $m_1 = \sqrt{m\,\text{pv}}$ by default, overridable by the env var `M1_HASEN` (so $m_1$ is NOT only hardcoded); the level
  multipliers ARE hardcoded; no GAUGE_MULT. Only a local 8^4 cold-start debug run: $dH$ = 0.34, 0.34, 0.18 vs v5 ~1.3
  (force balancing works; not a 24c measurement). No 24c run; a 32c A/B bench was set up in July (Sec. 3), result
  not recorded locally. k = 3 is not implemented.

## 3. Earlier attempts (what is on record)

- v4 -> v5 (`dweofa_mobius_HSDM_v5_claude.cc`, 2026-06): the ONLY change is the mixed-precision inner-CG cap
  MaxInnerIterations 1000 -> 10000. Validated only on a LOCAL 8^4 cold start (m 0.01, beta 10.8, 10 MD steps, 3 traj):
  inner CG 70-102 iterations (far below either cap, so the cap had no effect there), ~16 s/traj, dH ~1.3.
- Hasenbusch k = 2 (local 8^4, same setup): ~47 s/traj (pure overhead at 8^4: extra light + heavy solves, more
  substeps, no ill-conditioning to relieve), dH 0.34 / 0.34 / 0.18.
- The 32c m0.01 v4-vs-v5 cluster perf test was PENDING. A 32c A/B bench (v4 vs Hasenbusch, m 0.01, beta 10.8, START
  traj 80, 5 traj, pdebug 60 min, 8 nodes) was set up 2026-07-15: `run_hmc_bench_claude.sh` +
  `submit_hmc_bench_tuolumne_claude.sh`, logs `/p/lustre5/matsumoto5/hmc_bench_32c_m0.01/bench_<TAG>/bench_<TAG>.log`
  on tuolumne. NO result is recorded locally (whether it ran is unknown here); the user's "mixed precision did not speed
  up" is not backed by a log I can find. Please check those logs (command in Sec. 8).
- The 24c continuation went straight to v5_gmult (m0.01 805 s/traj), with no v4 comparison on 24c.

Likely reason the mixed precision did not help (from the code, to be confirmed from a log): the wrapper
`MixedPrecisionConjugateGradientOperatorFunction` builds Grid's `MixedPrecisionConjugateGradient` with the OUTER
tolerance only, so `InnerTolerance` = outer tolerance (Grid default). For the action solves (outer 1e-10) the
single-precision inner CG cannot reach 1e-10 (the code raises the inner target only to $\sqrt{\text{stop}/|r|^2}$), so each
inner solve runs to the cap: v4 1000 iterations, v5 10000, before the double-precision outer restart. The force solves
(outer 1e-6) are reachable in single precision. The heatbath uses `ActionCG`, a plain DOUBLE-precision CG (tol 1e-10,
cap 30000), with the rational approximation OFRp (lo 0.1, hi 16, degree 8, tol 1e-7).

CHECK against a real log (Global organizer 2026-12-02, numbers re-derived here): 32c m0.1 continuation log
`grid_claude/hmc_logs_32c_claude/32_64_0.1/beta10.865m0.1/32c_f39Cn3h9vjL3` (83 trajectories, ~248 s/traj; binary v4 or v5
not identified, the cap is irrelevant here):
- inner tolerance = outer tolerance CONFIRMED: 332 mixed solves "outer tolerance 1e-10 and inner tolerance 1e-10"
  (action), 6806 at 1e-6 (force);
- the single-precision inner CG at 1e-10 reports a residual of 2e-10 after 438 iterations while the true residual is
  7.7e-7 (organizer): the iterations past ~1e-6 are wasted;
- the cap is NOT hit at m0.1: 7138 mixed solves, inner iterations max 634, mean 206 (the m0.01 24c log is still needed;
  there the light solve is ~10x harder and the cap may matter);
- per trajectory (organizer count): 16 PLAIN double CG solves at 1e-10 (heatbath / action, ~4200 double iterations) and
  86 mixed solves (~17 700 single inner + ~2300 double patch-up iterations, ~26 per solve); whole log: plain double 350k,
  mixed inner single 1.47M, final double 189k. With a single iteration ~1/2 of a double one (not measured), double
  precision is ~40 % of the CG work: plain double ~24 %, patch-up ~13 %.

## 4. Knobs (all first-class; user 2026-12-02)

$$
\text{cost per independent Q sample} = 2\,\tau_\text{int}(Q)\; t_\text{traj}, \qquad
t_\text{traj} \propto N_\text{MD}\,\big(\bar n_\text{Dirac}\ \text{(fermion solves)} + \text{mult}_g\ \text{(gauge)}\big) .
$$

A short run measures $t_\text{traj}$, Dirac applications per solve (CG iteration lines in the log), $dH$, acceptance,
plaquette. It does NOT measure $\tau_\text{int}(Q)$. Acceptance from a few trajectories is noisy, so it is PREDICTED from
$\langle dH^2\rangle$ (Gaussian $dH$, $\langle dH\rangle = \langle dH^2\rangle/2$; M. Creutz, Phys. Rev. D38 (1988) 1228;
S. Gupta et al., Phys. Lett. B242 (1990) 437), with the second-order scaling in the step $\varepsilon = \text{trajL}/N_\text{MD}$:

$$
P_\text{acc} \approx \operatorname{erfc}\!\Big(\sqrt{\langle dH^2\rangle/8}\Big), \qquad \langle dH^2\rangle \propto V\,\varepsilon^4 .
$$

### 4.1 Mixed-precision solver settings (FIRST item)

Levers, in the order of their share of the CG work in the m0.1 log (Sec. 3):
- (a) the 16 PLAIN double-precision solves per trajectory (heatbath / action, ~24 % of the CG work): run them in mixed
  precision (code change: the `ActionCG` passed to the EOFA action becomes a mixed-precision solver);
- (c) the double-precision patch-up of the 86 mixed solves (~13 %, ~26 double iterations per solve): tune
  `OuterLoopNormMult` (100) and the inner tolerance so fewer final double iterations are needed;
- (b) `InnerTolerance` pass-through for the 1e-10 solves (4 per trajectory): stop the single-precision CG near its
  attainable ~1e-6 instead of iterating to a fake 1e-10 (one-line code change in the wrapper);
- `MaxInnerIterations` (1000 / 3000 / 10000): irrelevant at m0.1 (max 634), to be checked at m0.01;
- outer tolerances: force 1e-6 -> 1e-5 / 3e-5 (inexact forces cost acceptance, no bias); action 1e-10 kept, or 1e-9 with a
  reversibility check.

Selection criterion (user): total Dirac applications (or wall time) per solve and per trajectory, at fixed $dH$ and
acceptance. Count per trajectory

$$
N_\text{Dirac} = \sum_\text{solves} \big( c_\text{sp}\, n_\text{inner} + n_\text{outer} + n_\text{double CG} \big),
\qquad c_\text{sp} \approx 1/2 \ \text{(single vs double precision cost, measured from the log timings)},
$$

separately for heatbath, action and force solves. Tolerance changes must leave $\langle dH^2\rangle$ unchanged (action) or
only mildly larger (force: inexact forces do not bias the Metropolis step, they only cost acceptance).

### 4.2 Step sizes: $N_\text{MD}$ per level and GAUGE_MULT (target acceptance 80-90 % per stream)

m0.05 at 95 % (Oct 2026) can coarsen; m0.01 at 86 % is near the target; heavy streams unknown on 24c (new streams).
GAUGE_MULT (now 10) costs no solves; lowering it shows up as larger $dH$ at fixed $N_\text{MD}$.

### 4.3 Trajectory length trajL (now 1.0; user: "Q can have a strong traj length dependence")

At fixed step size ($N_\text{MD} \propto$ trajL) the cost per trajectory grows like trajL; what changes is how far Q moves
per unit MD time. This needs a Q measurement, not $dH$. Cheap proxy (per setting, from consecutive flowed configs):

$$
\langle \delta Q^2\rangle = \big\langle (Q_{n+1} - Q_n)^2 \big\rangle, \qquad
\rho_Q(1) = 1 - \frac{\langle \delta Q^2\rangle}{2\,\mathrm{var}(Q)}, \qquad
\text{mobility per wall time} = \frac{\langle \delta Q^2\rangle}{t_\text{traj}} ,
$$

with Q = Q5Li at flow time 6 (c3 / meson definition) on EVERY trajectory of the test, and var(Q) from the production
stream (24c: $\langle Q^2\rangle$ = 34-95). For diffusive Q, $\langle\delta Q^2\rangle \approx \mathrm{var}(Q)/\tau_\text{int}$,
so the setting with the larger mobility per wall time gives more independent samples per hour. Relative error of
$\langle\delta Q^2\rangle$ from $N$ pairs $\approx \sqrt{2/N}$: 50 pairs give ~20 %, enough to see a factor 2 between
trajL settings. Wilson-flow cost (24c logs): 947 s per config on one GPU, 4 per node = ~0.066 node-h per config.

### 4.4 Hasenbusch $m_1$ and level multipliers (secondary)

As before (Sec. 2): $m_1$ via `M1_HASEN`, multipliers to be made env-tunable; only for m0.01 / m0.05, and only after
4.1 (a faster light solve changes the balance).

## 5. Scans (tuolumne, 2 nodes, separate tune dir, never the production stream dirs)

Queue: pdebug, 60 min wall cap (recorded in `submit_hmc_bench_tuolumne_claude.sh`; 16-node pdebug jobs have run before);
per-user job limits to be checked (`flux queue list`, Sec. 8). Trajectories per 60-min pdebug job at the current
$t_\text{traj}$ (minus ~5 min start-up): m0.01 ~4, m0.05 ~8, m0.1 ~13, m0.3 / m0.4 ~20. Each run starts from the last
production config + rng copied (`cp -n`) into `/p/lustre5/matsumoto5/conf_nc4nf1_2448_tune/<stream>/<setting>/`.
Node-h per pdebug job = 2.

### 5.1 Mixed precision (v5_gmult + the InnerTolerance pass-through; 2 trajectories per setting suffice: solve counts are per solve)

| stream | settings (InnerTolerance / MaxInner / force tol) | pdebug jobs | node-h |
|---|---|---|---|
| m0.01 | default (= outer) / 10000 / 1e-6 (baseline); 1e-4 / 10000 / 1e-6; 1e-5 / 10000 / 1e-6; 1e-4 / 3000 / 1e-6; best + force 1e-5 | 5 | 10 |
| m0.05 | baseline; best two of m0.01 | 3 | 6 |
| m0.1 | baseline; best of m0.01 | 2 | 4 |
| heatbath | mixed-precision heatbath (code change) on m0.01 | 1 | 2 |

### 5.2 Step sizes (best 5.1 solver; $N_\text{MD}$ / GAUGE_MULT)

| stream | settings | pdebug jobs | node-h |
|---|---|---|---|
| m0.01 | 16/10, 14/10, 12/10, 16/6 | 4 | 8 |
| m0.05 | 16/10, 12/10, 10/10, 12/6 | 4 | 8 |
| m0.1 | 16/10, 12/10, 10/10, 12/6 | 4 | 8 |
| m0.3 | originals' XML settings (user Q3), 16/10 (continuity + $t_\text{traj}$), 12/10, 10/10 | 4 | 8 |
| m0.4 | originals' XML settings (user Q3), 16/10 (continuity + $t_\text{traj}$), 12/10, 10/10 | 4 | 8 |

The $\varepsilon^4$ law combines all settings of a stream into one $\langle dH^2\rangle(\varepsilon)$ fit, which makes
4-20 trajectories per setting usable.

### 5.3 Trajectory length (Q proxy, 4.3) on pdebug as resumable 60-min chunks (user Q4, 2026-12-03)

Each pdebug job continues from the previous job's last config + rng in the tune dir (CheckpointStart from the latest
saved trajectory, saveInterval 1 so every trajectory is a config for the flow); the Wilson flow (Q5Li at t = 6) runs per
config in separate 1-node pdebug jobs (`submit_wflow_q_h5_tuolumne_claude.sh`, 4 configs at a time, ~947 s each, i.e.
~13 configs per 60-min job). Usable time per HMC job ~55 min = 3300 s; settings trajL 0.5 / 1 / 2 with
$N_\text{MD} \propto$ trajL (step size of 5.2).

| stream | trajL | $t_\text{traj}$ | traj per job | traj (pairs) | HMC jobs | HMC node-h | flow jobs (1 node) | flow node-h |
|---|---|---|---|---|---|---|---|---|
| m0.01 | 0.5 / 1 / 2 | ~400 / 805 / 1610 s | 8 / 4 / 2 | 50 each | 7 / 13 / 25 | 90 | 12 | 12 |
| m0.4 | 0.5 / 1 / 2 | ~77 / 154 / 308 s | 42 / 21 / 10 | 100 each | 3 / 5 / 10 | 36 | 23 | 23 |
| total | | | | | 63 | 126 | 35 | 35 |

~160 node-h in ~100 pdebug jobs (submitted in chains). Disk: 24c NERSC SU(4) config ~0.68 GB, ~450 configs ~0.3 TB in
the tune dir (removable by the user afterwards).

### 5.4 Hasenbusch (after 5.1)

| stream | settings | pdebug jobs | node-h |
|---|---|---|---|
| m0.01 | $m_1$ 0.05 / 0.1 / 0.2 at the best $N_\text{MD}$ | 3 | 6 |
| m0.05 | $m_1$ 0.15 / 0.22 / 0.35 | 3 | 6 |

### 5.5 Budget

5.1 ~22 + 5.2 ~40 + 5.4 ~12 = ~75 node-h (~37 pdebug jobs); 5.3 ~160 node-h (~100 pdebug jobs, resumable chunks). Together ~13 % of the
~1630 node-h extension.

## 6. Expected gain (estimates; to be measured)

- Mixed precision (m0.1 log, Sec. 3; CG dominates $t_\text{traj}$): (a) mixed precision for the 16 plain double solves
  saves about half of their ~24 % -> ~10-12 %; (c) halving the patch-up -> ~6 %; (b) the inner-tolerance pass-through
  touches only 4 of ~100 solves per trajectory -> ~1-3 %. Together ~15-20 % of $t_\text{traj}$ at m0.1, IF one single
  iteration costs ~1/2 of a double one (to be measured from the log timings). m0.01 / m0.05 unknown until their logs are
  read: the light solves are harder, so the shares (and the cap) may differ.
- Step sizes: m0.05 95 % -> ~85 % with $N_\text{MD}$ 12 saves ~25 %; m0.01 small; heavy streams estimate 10-25 %.
- Trajectory length: unknown sign and size (user: possibly strong for Q); measured by 5.3.
- Hasenbusch: m0.01 1.3-2x, m0.05 1.2-1.5x (literature, Urbach et al.), on top of the above; heavy streams none.

## 7. Chunks (after the user's go-ahead)

1. Solver: pass `InnerTolerance` through the wrapper to the Grid MPCG; env-tunable InnerTolerance / MaxInner / force tol;
   optional mixed-precision heatbath. Files: `Grid_sdm_build/src/gauge_gen_Nc4/dweofa_mobius_HSDM_v5_gmult_claude.cc`
   (new copy `..._v6_claude.cc`, production v5_gmult untouched).
2. Tuning driver for pdebug: stream x setting (MDsteps, trajL, GAUGE_MULT, solver env, M1_HASEN), copies the seed config,
   runs to the wall, summary line ($t_\text{traj}$, Dirac applications per solve type, $\langle dH^2\rangle$, predicted and
   counted acceptance). Files: `Grid/scripts/run_hmc_tune24c_claude.sh` (new), XML copies per setting,
   `Grid/scripts/hmc_tune24c_summary_claude.py` (new).
3. trajL Q-proxy runs (pbatch) + flow on every config + local $\langle\delta Q^2\rangle$ analysis. Files: the tuning driver,
   `submit_wflow_q_h5_tuolumne_claude.sh` (existing), `Grid/scripts/hmc_tune24c_qproxy_claude.py` (new).
4. Hasenbusch: env-tunable multipliers in `dweofa_mobius_HSDM_hasenbusch_claude.cc` (after 1-2).
5. New heavy streams m0.3 / m0.4 in `run_prod24c_claude.sh`; production restart (user submits).

### Chunk 1 DONE (2026-12-03)

`Grid_sdm_build/src/gauge_gen_Nc4/dweofa_mobius_HSDM_v6_claude.cc` (copy of v5_gmult, originals commented in place) +
`build_dweofa_v6_claude.sh` (cluster build into bin/, as v5_gmult; Makefile_claude picks every .cc). Env knobs, ALL
defaults = v5_gmult: `HMC_ACTION_TOL` (1e-10), `HMC_FORCE_TOL` (1e-6), `MP_MAX_INNER` (10000), `MP_INNER_TOL_ACTION`
(= action tol), `MP_INNER_TOL_FORCE` (= force tol), `MP_OUTER_NORM_MULT` (100), `MP_HEATBATH` (0 = plain double heatbath;
1 = Grid's `ExactOneFlavourRatioMixedPrecHeatbathPseudoFermionAction`, heatbath by the action mixed solvers, as Grid's
tests/forces/Test_mobius_gparity_eofa_mixed.cc), plus `GAUGE_MULT` as before. The wrapper now passes InnerTolerance and
OuterLoopNormMult to Grid's MPCG (v5: never passed). Settings printed at start-up ("v6 solver settings", "v6 EOFA action").
Local compile check (CUDA 12.9 build, -c only): compiles, Grid-header warnings only. Not run anywhere yet; the first pdebug
job (baseline = no env) must reproduce v5_gmult's t_traj and dH on the same start config.

### Chunk 2 DONE (2026-12-14, user GO via the Global organizer)

- `Grid/scripts/run_hmc_tune24c_claude.sh` (login driver: one call = one stream x setting = one pdebug job; tune dir
  `/p/lustre5/matsumoto5/conf_nc4nf1_2448_tune/<STREAM>/<SETTING>/`; seed = latest production lat + rng by `cp -n`
  (m0.01 / m0.05 / m0.1 from `conf_nc4nf1_2448_cont`, m0.3 / m0.4 from Sungwoo's `conf_nc4nf1_2448`, read only); XML per
  setting written once; `settings_claude.txt` records the setting, a different setting for an existing tune dir is
  REFUSED; resumable; CHAIN / DEP / DRYRUN; env knobs passed explicitly with --env).
- `Grid/scripts/submit_hmc_tune24c_tuolumne_claude.sh` (pdebug 60 min, 2 nodes; resume from the latest config in the tune
  dir; saveInterval 1; blocker with the measured or bootstrap time per trajectory; TUNE_TARGET / TUNE_NTRAJ_MAX).
- `Grid/scripts/hmc_tune24c_summary_claude.py` (local, on the pulled tree): t_traj, first-trajectory dH, <dH^2>,
  predicted / counted acceptance, <exp(-dH)>, solver work per trajectory (plain double / mixed action / mixed force:
  single inner, double outer, final), c_sp from the block timings, double-equivalent HermOps.
  Tested on the 32c m0.1 log `hmc_logs_32c_claude/32_64_0.1/beta10.865m0.1/32c_f39Cn3h9vjL3`: 83 traj, 259.5(5) s,
  <dH^2> 0.026 -> predicted 0.936 vs counted 0.916; per traj 16 plain double solves (4204 it), 4 mixed action
  (2181 single + 74 double), 82 mixed force (15 568 single + 2377 double); c_sp = 0.48 MEASURED -> double precision
  ~44 % of the double-equivalent work (6655 of 15 207).

5.1 scan, first batch (all m0.01 settings start from the SAME seed + rng, so the first trajectories are directly
comparable; v5ref vs v6base must agree: same algorithm, same momenta):

```
# build v6 (tuolumne)
cd /usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
./build_dweofa_v6_claude.sh
# tuning jobs (pdebug 60 min, 2 nodes each)
cd /usr/workspace/lsd/matsumoto5/su4_32c/Grid/scripts
STREAM=m0p0100 SETTING=v5ref BIN=v5 bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=v6base bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=itolA1e-5 MP_INNER_TOL_ACTION=1e-5 bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=hbmix MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5 bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=onm10 MP_OUTER_NORM_MULT=10 bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=itolF1e-4 MP_INNER_TOL_FORCE=1e-4 bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=ftol1e-5 HMC_FORCE_TOL=1e-5 bash run_hmc_tune24c_claude.sh
STREAM=m0p0500 SETTING=v6base bash run_hmc_tune24c_claude.sh
STREAM=m0p1000 SETTING=v6base bash run_hmc_tune24c_claude.sh
```

9 pdebug jobs, ~18 node-h. Second batch (after reading the first): the best combination on m0.01, then m0.05 / m0.1.

Pull rule (Global organizer TUNE section; logs + settings + XML only, NOT the configs, ~0.68 GB each):

```
rsync -av --prune-empty-dirs --include='*/' --include='hmc_tune24c_*' --include='settings_claude.txt' \
  --include='ip_hmc_mobius_24c_claude.xml' --exclude='*' \
  'matsumoto5@oslic.llnl.gov:/p/lustre5/matsumoto5/conf_nc4nf1_2448_tune/' /mnt/baracuda_14/grid_claude/hmc_tune24c_claude/
python3 Grid/scripts/hmc_tune24c_summary_claude.py --root hmc_tune24c_claude
```

### 5.1 batch 1 RESULT (pulled 2026-12-15; `hmc_tune24c_claude/hmc_tune24c_summary_claude.txt`, `pull_hmc_tune24c_claude.log`)

m0.01: 3 trajectories per 60-min job (traj 885-887 from the same seed + rng). Per-trajectory dH (same momenta in
every setting, so the first trajectory is a paired comparison):

| setting | dH traj 885 | dH 886 | dH 887 | $t_\text{traj}$ (s) | plain double it | force final double it | double-equiv HermOps |
|---|---|---|---|---|---|---|---|
| v5ref | 0.151647 (R) | 0.759018 | 0.167856 | 770.3(1.3) | 22178 | 11539 | 81.8k |
| v6base | 0.151647 (R) | 0.759018 | 0.167856 | 776.1(1.5) | 22178 | 11539 | 81.9k |
| onm10 | 0.151647 (R) | 0.759018 | 0.167856 | 768.2(1.2) | 22178 | 11539 | 81.8k |
| itolA1e-5 | 0.151667 (R) | 0.759006 | 0.167892 | 792.0(12.2) | 22178 | 11539 | 80.5k |
| hbmix (heatbath mixed + itolA 1e-5) | 0.149783 (R) | 0.757547 | 0.168863 | 705.5(0.4) | 0 | 11540 | 71.6k |
| itolF1e-4 | -0.435532 | 0.101451 | 0.089214 | 742.2(2.7) | 22768 | 66 | (c_sp 0.14, suspect) |
| ftol1e-5 | 5.324 (R) | 6.166 (R) | 7.447 (R) | 656.9(0.7) | 22044 | 16236 | 65.7k |

(R = rejected.) m0.05 v6base: 7 traj, 336.1(2.5) s, $\langle dH^2\rangle$ = 0.022, 7/7 accepted. m0.1 v6base: 10 traj,
241.8(0.9) s, $\langle dH^2\rangle$ = 0.005, 9/10 accepted.

Findings:

1. v5ref == v6base bit for bit (dH to 15 digits, plaquettes identical). v6 is a drop-in replacement. Node-to-node timing
   noise is ~1 % (770 vs 776 s for identical work); itolA1e-5 shows +4 % on traj 886/887 with LESS work, so timing
   differences below ~5 % between separate pdebug jobs are not significant; use the iteration counts there.
2. onm10: no effect at all (identical iteration counts). Drop.
3. hbmix: -9 % wall time (705.5 vs 776.1 s), -13 % double-equivalent work; the 16 plain double heatbath/action solves
   (22178 double it) become mixed. dH changes by $\le 2\times 10^{-3}$ (heatbath tolerance only). ADOPT (Q2).
4. itolF1e-4: removes the double patch-up of the force solves (11539 -> 66 double it), -4 % wall time, but the first
   trajectory dH moves from 0.152 to -0.436 on the SAME momenta.
5. ftol1e-5: dH 5-7, 0/3 accepted. REJECT.

Items 4 and 5 say the force-solver residual is a LARGE part of dH at m0.01. Both itolF1e-4 and v6base stop at the same
relative residual $10^{-6}$ but give different dH; ftol $10^{-5}$ gives $|dH| \sim 5$. If the solver-induced part is
roughly linear in the residual $r_F$,

$$
dH = dH_\text{int}(\varepsilon) + dH_\text{solv}, \qquad |dH_\text{solv}| \approx 5 \times \frac{r_F}{10^{-5}}
\;\Rightarrow\; |dH_\text{solv}(r_F = 10^{-6})| \sim 0.5 ,
$$

consistent with the 0.59 shift of item 4. Then the m0.01 acceptance (production 86 %) is limited by the force tolerance,
not by the step size, and a TIGHTER force tolerance ($10^{-7}$) may raise the acceptance enough to pay for itself (or
allow fewer MD steps in 5.2). This is a 3-trajectory observation; batch 2 tests it.

(Correction after batch 2, below: the linear-in-$r_F$ picture is right in size, but the itolF1e-4 shift is NOT special to
the inner tolerance; plain v6base at $10^{-6}$ is off by ~0.5 on 2 of its 3 trajectories as well.)

batch 2 (run 2026-12-15; all m0.01 from the same seed except the last two):

```
STREAM=m0p0100 SETTING=hbF MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5 MP_INNER_TOL_FORCE=1e-4 bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=ftol1e-7 HMC_FORCE_TOL=1e-7 bash run_hmc_tune24c_claude.sh
STREAM=m0p0100 SETTING=hbftol1e-7 MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5 HMC_FORCE_TOL=1e-7 bash run_hmc_tune24c_claude.sh
STREAM=m0p0500 SETTING=hbmix MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5 bash run_hmc_tune24c_claude.sh
STREAM=m0p1000 SETTING=hbmix MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5 bash run_hmc_tune24c_claude.sh
```

5 pdebug jobs, ~10 node-h. Reading: ftol1e-7 vs v6base first-trajectory dH gives $dH_\text{solv}$ directly; hbF gives
the combined saving; m0.05 / m0.1 hbmix confirm the hbmix gain at the heavier masses (where $\langle dH^2\rangle$ is small
and the force tolerance is not the issue; their step sizes go to 5.2).

### 5.1 batch 2 RESULT (pulled 2026-12-15 11:10; `pull_hmc_tune24c_claude.log`)

m0.01, per-trajectory dH (traj 885 from the same seed + momenta everywhere; 885 is rejected in all $10^{-6}$/$10^{-7}$
runs, so 886 also starts from the same config with the same momenta; 887 starts from configs that differ at
$10^{-8}$ in the plaquette):

| setting | force tol / inner | dH 885 | dH 886 | dH 887 | $t_\text{traj}$ (s) | vs v6base |
|---|---|---|---|---|---|---|
| ftol1e-7 (reference) | 1e-7 / 1e-7 | 0.159589 (R) | 0.162996 | -0.346301 | 967.9(0.7) | +25 % |
| hbftol1e-7 | 1e-7 / 1e-7 | 0.157961 (R) | 0.165173 | -0.342540 | 834.3(0.5) | +7.5 % |
| v6base | 1e-6 / 1e-6 | 0.151647 (R) | 0.759018 | 0.167856 | 776.1(1.5) | 0 |
| hbmix | 1e-6 / 1e-6 | 0.149783 (R) | 0.757547 | 0.168863 | 705.5(0.4) | -9.1 % |
| itolF1e-4 | 1e-6 / 1e-4 | -0.435532 | 0.101451 | 0.089214 | 742.2(2.7) | -4.4 % |
| hbF | 1e-6 / 1e-4 | -0.431734 | 0.101207 | 0.089254 | 690.5(2.0) | -11.0 % |

m0.05 hbmix: 300.4(1.3) s vs v6base 336.1(2.5) s (-10.6 %), dH identical to $10^{-5}$ (-0.230885 vs -0.230899), 7/7
accepted. m0.1 hbmix: 227.9(1.2) s vs 241.8(0.9) s (-5.7 %), dH identical to $3\times10^{-5}$, 9/10 accepted.

Findings:

1. The two $10^{-7}$ runs agree to 0.004 in dH: $10^{-7}$ is converged, and serves as the reference.
   [RETRACTED after 5.2 batch 1: both runs use the SAME force solver at the same tolerance, so their agreement shows
   reproducibility, not convergence. 5.2 finds an $N_\text{MD}$-independent part of dH at $10^{-7}$ too; see
   "5.2 batch 1 RESULT".]
2. At $10^{-6}$ the solver part of dH is O(0.5) and trajectory dependent: v6base differs from the reference by 0.008,
   0.596, 0.514 on 885, 886, 887; itolF1e-4 by 0.595 on 885. The force-tolerance hypothesis of batch 1 holds, and
   the inner tolerance is not what causes it (v6base is as far off as itolF1e-4 / hbF, just on other trajectories).
   With $dH = dH_\text{int} + dH_\text{solv}$ and the reference giving $dH_\text{int}$:

$$
\langle dH_\text{int}^2 \rangle \approx 0.057 \;(3\ \text{traj}), \qquad
\langle dH_\text{solv}^2 \rangle_{10^{-6}} \approx \frac{0.008^2 + 0.596^2 + 0.514^2}{3} \approx 0.21 .
$$

   The production m0.01 acceptance 86 % corresponds to $\langle dH^2\rangle \approx 0.12$ by
   $P_\text{acc} = \operatorname{erfc}\sqrt{\langle dH^2\rangle/8}$, so the 3-trajectory $dH_\text{solv}$ value is
   probably an overestimate; the sign of the effect is clear, its size is not.
3. HMC stays exact for any deterministic force $F(U)$ (zero initial guess, no chronological guess): the leapfrog
   shear maps are volume preserving and reversible for any $F(U)$, and the Metropolis step uses the action at
   $10^{-10}$. A loose force tolerance costs acceptance only; it does not bias.
4. hbmix (mixed heatbath + action inner tol $10^{-5}$) is a pure speed-up at all three masses (-9 / -11 / -6 %, dH
   unchanged): ADOPT for m0.01, m0.05, m0.1 (Q2).
5. hbF (hbmix + force inner tol $10^{-4}$) is the fastest per trajectory (-11 % vs v6base, -2 % vs hbmix); its
   solver dH error is of the same size as hbmix at $10^{-6}$. Its gain over hbmix (2 %) is inside the node timing
   noise. Not adopted on this evidence.
6. hbftol1e-7 costs +18 % per trajectory vs hbmix. At fixed $N_\text{MD} = 16$ it cannot pay for itself through the
   acceptance alone (it would need $P_\text{acc}$ x 1.18, i.e. 0.86 -> 1.01). It pays only if the smaller dH lets
   $N_\text{MD}$ drop. With $\langle dH_\text{int}^2\rangle \propto N_\text{MD}^{-4}$ and the 3-trajectory value
   0.057 at $N_\text{MD}=16$, cost per accepted trajectory (wall time per traj scaled by $N_\text{MD}/16$, an upper
   bound on the saving because heatbath and action solves do not scale):

| setting | $N_\text{MD}$ | predicted $\langle dH^2\rangle$ | predicted $P_\text{acc}$ | s / accepted traj |
|---|---|---|---|---|
| hbmix (production acc 0.86) | 16 | 0.12 | 0.86 | 820 |
| hbftol1e-7 | 16 | 0.057 | 0.905 | 922 |
| hbftol1e-7 | 14 | 0.097 | 0.876 | 833 |
| hbftol1e-7 | 12 | 0.180 | 0.832 | 752 |
| hbftol1e-7 | 10 | 0.373 | 0.760 | 686 |

   So the force tolerance is a 5.2 question (step size) at m0.01: hbftol1e-7 at $N_\text{MD} = 10\text{-}12$ vs
   hbmix at 16. Everything rests on 3 trajectories; 5.2 measures it.

### 5.2 batch 1 (user GO 2026-12-15: m0.01 BOTH force tolerances; m0.3 / m0.4 now with hbmix, originals' XML later)

Script `Grid/scripts/submit_tune24c_scan52_claude.sh` (run on tuolumne from `su4_32c/Grid/scripts`; `DRYRUN=1` prints
the flux commands, but the driver still creates + seeds the tune dirs). 19 pdebug jobs, ~38 node-h; with the cap of 16
scheduled nodes per user, 8 run at a time. Setting names `<solver>_md<N_MD>_gm<GAUGE_MULT>`; hbmix = `MP_HEATBATH=1
MP_INNER_TOL_ACTION=1e-5`, hbftol1e-7 = hbmix + `HMC_FORCE_TOL=1e-7`.

| stream | solver | $N_\text{MD}$/GAUGE_MULT (new) | already from 5.1 | jobs |
|---|---|---|---|---|
| m0.01 | hbmix | 14/10, 12/10, 16/6 | 16/10 (`hbmix`) | 3 |
| m0.01 | hbftol1e-7 | 14/10, 12/10, 10/10, 16/6 | 16/10 (`hbftol1e-7`) | 4 |
| m0.05 | hbmix | 12/10, 10/10, 12/6 | 16/10 (`hbmix`) | 3 |
| m0.1 | hbmix | 12/10, 10/10, 12/6 | 16/10 (`hbmix`) | 3 |
| m0.3 | hbmix | 16/10, 12/10, 10/10 | none | 3 |
| m0.4 | hbmix | 16/10, 12/10, 10/10 | none | 3 |

Reading: all settings of a stream start from the same seed, so the first trajectory has the same momenta everywhere and
$dH(N_\text{MD})$ on it tests the $N_\text{MD}^{-4}$ law directly; then one $\langle dH^2\rangle(N_\text{MD})$ fit per
stream and solver, and the cost per accepted trajectory
$$
c = \frac{t_\text{traj}(N_\text{MD})}{P_\text{acc}}, \qquad
P_\text{acc} = \operatorname{erfc}\sqrt{\langle dH^2\rangle/8} .
$$
m0.3 / m0.4: first runs of v6 on Sungwoo's configs. The action (Mobius $L_s$ 16, $M_5$ 1.5, $b$ 1.5, $c$ 0.5, pv 1.0) is
assumed to match his; a mismatch would show as a large first-trajectory dH, and his XML (still to be located) settles it.
[CORRECTED: wrong. dH is computed with OUR action at both ends, so a mismatch does NOT show in dH; it shows as a drift of
the plaquette away from the seed while the stream re-equilibrates to our action. See "5.2 batch 1 RESULT", m0.4.]

### 5.2 batch 1 RESULT (pulled 2026-12-15 16:47; `pull_hmc_tune24c_claude.log`)

Cost per accepted trajectory $c = t_\text{traj}/P_\text{acc}$ with $P_\text{acc}$ predicted from the measured
$\langle dH^2\rangle$ (counted acceptance in brackets). $n$ = trajectories.

| stream | solver | $N_\text{MD}$/GM | $n$ | $t_\text{traj}$ (s) | $\langle dH^2\rangle$ | $P_\text{acc}$ (counted) | $c$ (s) |
|---|---|---|---|---|---|---|---|
| m0.01 | v6base (production algorithm) | 16/10 | 3 | 776.1 | (prod. acc 0.86) | 0.86 | 902 |
| m0.01 | hbmix | 16/10 | 3 | 705.5 | 0.208 | 0.820 (0.67) | 860 |
| m0.01 | hbmix | 14/10 | 4 | 701.7 | 0.188 | 0.828 (0.75) | 847 |
| m0.01 | hbmix | 12/10 | 4 | 584.5 | 0.235 | 0.809 (0.75) | **722** |
| m0.01 | hbmix | 16/6 | 3 | 680.1 | 0.230 | 0.810 (0.67) | 840 |
| m0.01 | hbftol1e-7 | 16/10 | 3 | 834.3 | 0.057 | 0.905 (0.67) | 922 |
| m0.01 | hbftol1e-7 | 14/10 | 4 | 749.5 | 0.075 | 0.891 (0.75) | 841 |
| m0.01 | hbftol1e-7 | 12/10 | 4 | 675.6 | 0.137 | 0.853 (0.75) | 792 |
| m0.01 | hbftol1e-7 | 10/10 | 5 | 605.5 | 0.218 | 0.816 (0.60) | **742** |
| m0.01 | hbftol1e-7 | 16/6 | 3 | 806.8 | 0.057 | 0.905 (0.67) | 891 |
| m0.05 | v6base | 16/10 | 7 | 336.1 | 0.022 | 0.941 (1.00) | 357 |
| m0.05 | hbmix | 16/10 | 7 | 300.4 | 0.022 | 0.941 (1.00) | 319 |
| m0.05 | hbmix | 12/10 | 9 | 245.8 | 0.028 | 0.934 (1.00) | 263 |
| m0.05 | hbmix | 10/10 | 11 | 213.6 | 0.040 | 0.920 (1.00) | **232** |
| m0.05 | hbmix | 12/6 | 9 | 232.1 | 0.027 | 0.934 (1.00) | 248 |
| m0.1 | v6base | 16/10 | 10 | 241.8 | 0.005 | 0.972 (0.90) | 249 |
| m0.1 | hbmix | 16/10 | 10 | 227.9 | 0.005 | 0.972 (0.90) | 234 |
| m0.1 | hbmix | 12/10 | 14 | 195.0 | 0.017 | 0.948 (0.93) | 206 |
| m0.1 | hbmix | 10/10 | 17 | 165.0 | 0.037 | 0.924 (0.94) | **179** |
| m0.1 | hbmix | 12/6 | 14 | 173.2 | 0.022 | 0.940 (0.93) | 184 |
| m0.3 | hbmix | 16/10 | 16 | 175.3 | 0.0047 | 0.973 (1.00) | 180 |
| m0.3 | hbmix | 12/10 | 21 | 141.1 | 0.013 | 0.955 (1.00) | 148 |
| m0.3 | hbmix | 10/10 | 26 | 131.9 | 0.027 | 0.935 (1.00) | **141** |
| m0.4 | hbmix | 16/10 | 16 | 187.4 | 0.0028 | 0.979 (1.00) | 191 |
| m0.4 | hbmix | 12/10 | 21 | 141.5 | 0.0075 | 0.965 (1.00) | 147 |
| m0.4 | hbmix | 10/10 | 26 | 128.3 | 0.018 | 0.946 (1.00) | **136** |

Findings:

1. Best measured setting per stream vs the production algorithm (v6base 16/10): m0.05 hbmix 10/10 -35 %, m0.1 hbmix
   10/10 -28 %, m0.01 hbmix 12/10 -20 % (base at the production acceptance 0.86). m0.01 hbmix 12/10 (722 s) and
   hbftol1e-7 10/10 (742 s) are indistinguishable on 4-5 trajectories.
2. All heavy-stream settings start from the same seed and are (nearly) all accepted, so the trajectories are paired.
   m0.3 / m0.4: $dH(12)/dH(16) \approx 1.6\text{-}1.9$ and $dH(10)/dH(16) \approx 2.5$ trajectory by trajectory, i.e.
   the integrator law $dH \propto \varepsilon^2 = N_\text{MD}^{-2}$ per trajectory with no offset. Their acceptance at
   10/10 is still 0.94-0.95, above the 80-90 % target (4.2): $N_\text{MD} = 8$ predicts
   $\langle dH^2 \rangle \times (10/8)^4 = \times 2.44$, i.e. $P_\text{acc}$ 0.91 / 0.92.
3. m0.05 / m0.01: the paired ratios are much smaller than $(16/N)^2$ (m0.05: $dH(12)/dH(16) \approx 0.9\text{-}1.5$).
   A per-trajectory fit $dH(N) = a + b/N^2$ on the first trajectory gives the $N_\text{MD}$-independent part $a$:

| stream (force tol) | $a$ (traj 1) | $b/16^2$ (integrator part at 16) |
|---|---|---|
| m0.01 (1e-7), traj 885 | +0.117 | 0.041 |
| m0.01 (1e-7), traj 886 | +0.019 | 0.146 |
| m0.01 (1e-6, hbmix), traj 885 | +0.115 | 0.034 |
| m0.05 (1e-6) | -0.144 | -0.086 |
| m0.1 (1e-6) | +0.045 | -0.045 |
| m0.3 (1e-6) | -0.024 | -0.063 |
| m0.4 (1e-6) | -0.014 | +0.038 |

   An integrator error vanishes as $N_\text{MD} \to \infty$; $a$ does not, so it is a solver / precision effect. It
   grows toward light masses (as solver errors do), so the earlier conclusion "1e-7 converged" is withdrawn. Not
   understood: on m0.01 traj 885 the $10^{-6}$ and $10^{-7}$ runs have the SAME $a$ (0.115 vs 0.117). Diagnostic
   proposed below (force tol $10^{-8}$; action tol $10^{-12}$). This does not change the cost table, which uses
   the measured dH.
4. GAUGE_MULT 6 vs 10 saves ~0.4 s per removed gauge substep (m0.1 12/6: -11 %; m0.05 12/6: -6 %; m0.01 16/6: -4 %)
   and raises dH a little; at m0.1 / m0.05 12/6 is close to 10/10 but not better.
5. m0.4 ACTION MISMATCH SUSPECTED. The seed lat.9980 of Sungwoo's m0.4 stream has plaquette 0.58029 (NERSC header);
   under our action it drifts monotonically 0.57987, 0.57966, 0.57950, 0.57934, 0.57920 and settles at ~0.5791 after
   ~8 trajectories, i.e. a shift of $-1.2\times10^{-3}$ against trajectory-to-trajectory fluctuations of
   $\sim 1\times10^{-4}$, identical in all three m0.4 settings. m0.3 (seed lat.7980, header 0.57819) shows no drift
   (0.5782-0.5786). The m0.4 stream must NOT be continued with our settings until his XML / binary is checked
   (action, $\beta$, $m$, $L_s$, $M_5$, $b$, $c$, pv). The m0.4 timing / dH numbers above remain usable for the
   step-size choice.
   SUPPORTED by Sungwoo's own history (Global organizer, 2026-12-15; re-checked here): unflowed plaquette `plaq0`
   attribute of `wflow_nc4nf1_2448_h5/<tag>/wflow.<conf>.h5`:

| stream | configs (traj) | his mean | std | min - max | last (seed) | ours (v6, hbmix) |
|---|---|---|---|---|---|---|
| m0.4 b11p045 | 450 (1000-9980) | 0.580376 | 0.000123 | 0.57999 - 0.58077 | 0.580287 (9980) | ~0.5791 after ~8 traj |
| m0.3 b11p035 | 350 (1000-7980) | 0.578372 | 0.000127 | 0.57798 - 0.57873 | 0.578195 (7980) | 0.5782 - 0.5786 |

   His m0.4 stream sat at 0.5804 for 9000 trajectories; ours moves to ~0.5791, about 10 of his std below his mean and
   below his minimum over the whole history. This is a different equilibrium, not seed thermalization. m0.3 agrees
   with his history. A lower plaquette means a rougher ensemble (lower effective $\beta$, heavier or different fermion
   content, or a different gauge action); only his XML / binary settles it. m0.4 stays ON HOLD.
   RESOLVED (2026-12-15): his archived XMLs (HPSS
   `/proj/lsd/SU4_sdm/conf_nc4nf1_2448/<ens>/logxml.<ens>.20250314.tar`, extracted to
   `/p/lustre5/matsumoto5/sungwoo_logxml_2448`, XMLs pulled to `grid_claude/sungwoo_logxml_2448_claude/xml/` by
   `pull_sungwoo_logxml_claude.sh`; both tars extract to the same `xml/` + `log_elcap/`, so the two streams share one
   directory and are told apart by `gauge_beta`):

| | his m0.3 (329 XMLs, traj 0-9520) | his m0.4 (309 XMLs, traj 40-10064) | ours (24c template, all streams) |
|---|---|---|---|
| $\beta$ / $m$ | 11.035 / 0.3 | 11.045 / 0.4 | per stream, same |
| $L_s$, $b$, $c$ | 16, 1.5, 0.5 | 16, 1.5, 0.5 | 16, 1.5, 0.5 |
| $M_5$ | **1.5** | **1.8** | **1.5** |
| integrator | ForceGradient, MDsteps 7 | ForceGradient, MDsteps 7 | MinimumNorm2 (hardcoded in v5_gmult / v6), MDsteps 16 |
| saveInterval | 4 | 4 | 4 (production), 1 (tune) |

   Every one of his m0.4 XMLs has $M_5 = 1.8$; every m0.3 XML has $M_5 = 1.5$. Our m0.4 runs used $M_5 = 1.5$: a
   different sea action, hence the plaquette drift. All m0.4 tune numbers in this section are for the wrong action.
   CONSEQUENCES (user decisions, not acted on):
   (i) HMC: the driver needs a per-stream $M_5$ (1.8 for m0p4000) before any m0.4 tuning or production; the m0.4 scan
   must be redone.
   (ii) Measurements: our valence drivers use $M_5 = 1.5$ for EVERY mass (`run_meson_momproj_tuo_claude.sh:24`,
   `run_mres_tuo_claude.sh:22`, `run_two_baryon_flux_claude.sh:42`, `run_bvar_dumper_heavy_point_flux_claude.sh:52`,
   ...), so the m0.4 measurements so far are valence $M_5 = 1.5$ on sea $M_5 = 1.8$ (a mixed action), unless that was
   intended.
   (iii) Q3 "originals' settings" are ForceGradient / MDsteps 7; v6 hardcodes MinimumNorm2
   (`dweofa_mobius_HSDM_v6_claude.cc:284`, ForceGradient commented at `:285`), so scanning them needs an integrator
   switch in v6.
   m0.4 M5 history: the 309 surviving m0.4 XMLs ALL have $M_5$ 1.8 and cover traj 40-10104 except the gaps
   [1572,1688) [1948,1980) [2180,2244) [2540,2680) [5188,5396) [7640,7672) [8028,8060) [9168,9200) [9276,9308)
   [9384,9488) and the start [0,40) (files overwritten by the m0.3 tar, same names). His plaquette is stationary over
   1000-9980 (first half 0.580378, second half 0.580375), so no switch there. Before traj 1000 and in the gaps: open
   until the per-ensemble extraction.

6. m0.1 CONTINUATION ALSO AT A DIFFERENT ACTION (found 2026-12-15, here and independently by the Global organizer;
   plaq0 of `wflow_nc4nf1_2448_h5/<tag>/`):

| stream (cont. start) | Sungwoo, last 400 traj | ours (continuation) | shift |
|---|---|---|---|
| m0.01 (758) | 0.561749 (std 0.000129, 100 cfgs) | 0.561739 (32 cfgs) | -0.1 std, consistent |
| m0.05 (2136) | 0.564789 (std 0.000149, 100 cfgs) | 0.564814 (68 cfgs) | +0.2 std, consistent |
| m0.1 (4640) | 0.569100 (std 0.000137, 20 cfgs) | 0.566549 (12 cfgs) | **-18.6 std** |

   m0.1 series: 0.56897-0.56942 over 4300-4640 (his), then 0.566806 at 4660 and 0.5664-0.5668 through 4880 (ours):
   a step of $-2.5\times10^{-3}$ within 20 trajectories, same sign as m0.4. Cause unknown until his m0.1 XML is read
   ($M_5$ 1.8 as at m0.4, or $\beta$: HPSS also holds m0.1 streams at b10p845 / b10p855). Consequences (decisions
   pending): the m0.1 continuation must NOT be restarted with the current settings; the 5.1 / 5.2 m0.1 tuning numbers
   are for the wrong action; the m0.1 `_cont` configs 4660-4880 are a different ensemble and must be kept out of the
   m0.1 analyses. m0.01 / m0.05 continuations look consistent, but their XMLs are checked too.
   Extraction of all six ensembles' logxml tars into separate dirs (plus HPSS listings of `/proj/lsd/SU4_sdm/`,
   `M5_1.8/`, `backup_rundir/` for a 32c 3264 stream): `Grid/scripts/extract_sungwoo_logxml_all_claude.sh` (oslic, user
   runs), then `pull_sungwoo_logxml_claude.sh` (now pointing at `sungwoo_logxml_2448_byens/`).

7. SEA PARAMETERS OF ALL SIX 24c ENSEMBLES (2026-12-15; his archived XMLs, each ensemble in its own dir,
   `sungwoo_logxml_2448_byens_claude/`, tabulated by `sungwoo_xml_params_claude.py` -> `sungwoo_xml_params_claude.txt`;
   every history starts from a HotStart at traj 0, no coverage gaps):

| ensemble | $\beta$ | $m$ | **$M_5$** | $L_s$, $b$, $c$ | integrator | his history | parameter sets |
|---|---|---|---|---|---|---|---|
| m0.01 | 10.800 | 0.01 | 1.5 | 16, 1.5, 0.5 | ForceGradient 7 (traj 0-50), then MinimumNorm2 7 | 0-790 | 1 physics set |
| m0.05 | 10.840 | 0.05 | 1.5 | 16, 1.5, 0.5 | ForceGradient 7 | 0-2172 | 1 |
| m0.1 | 10.865 | 0.1 | **1.8** | 16, 1.5, 0.5 | ForceGradient 7 | 0-4684 | 1 |
| m0.2 | 10.990 | 0.2 | 1.5 | 16, 1.5, 0.5 | ForceGradient 7 | 0-4716 | 1 |
| m0.3 | 11.035 | 0.3 | 1.5 | 16, 1.5, 0.5 | ForceGradient 7 | 0-9560 | 1 |
| m0.4 | 11.045 | 0.4 | **1.8** | 16, 1.5, 0.5 | ForceGradient 7 | 0-10104 | 1 |

   $M_5$ was never switched within a stream: m0.1 and m0.4 are $M_5 = 1.8$ from the hot start on. This explains
   item 6 (m0.1 continuation at $M_5$ 1.5 -> plaquette step) and item 5 (m0.4). m0.01 / m0.05 continuations are at
   the right action ($M_5$ 1.5), consistent with their plaquettes. The integrator differs (ours MinimumNorm2 16) but
   does not change the ensemble.
   Consequences (decisions pending, nothing changed):
   (a) HMC: m0.1 / m0.4 tuning and any continuation need $M_5$ 1.8 (per-stream $M_5$ in
   `run_hmc_tune24c_claude.sh` / `run_prod24c_claude.sh`; the template `ip_hmc_mobius_24c_claude.xml` hardcodes 1.5).
   The m0.1 `_cont` configs 4660-4880 ($M_5$ 1.5) are a different ensemble.
   (b) Measurements: all valence drivers use $M_5$ 1.5, so every fermionic measurement on m0.1 and m0.4 (mesons
   connected + disconnected, baryon variants, two-baryon, mres) is valence 1.5 on sea 1.8. Pure-gauge measurements
   (glueballs, Wilson flow, Q) are unaffected; m0.01 / m0.05 / m0.2 / m0.3 are unitary.
   (c) 32c: `run_prod32c_heavy_claude.sh` continues each stream from that stream's OWN `ip_hmc_mobius.xml`
   (`/p/lustre5/matsumoto5/32_64_<m>/beta<b>m<m>/`); its $M_5$ is not checked yet. If 32c m0.1 / m0.4 are at 1.5,
   they are a different action from 24c m0.1 / m0.4 (volume comparison).

PROPOSED 5.2 batch 2 (awaiting user GO; ON HOLD 2026-12-15: m0.1 and m0.4 actions wrong, items 5-6):

- m0.05, m0.1, m0.3: hbmix 8/10 and 10/6 (6 jobs): push toward the 80-90 % target.
- m0.01: statistics for the two candidates, hbmix 12/10 and hbftol1e-7 10/10 continued with CHAIN=3 in their existing
  tune dirs (6 jobs, ~12 more trajectories each).
- m0.01 offset diagnostic: hbmix 16/10 with `HMC_FORCE_TOL=1e-8` and hbmix 16/10 with `HMC_ACTION_TOL=1e-12` (2 jobs;
  only traj 885 / 886 needed, compared with $a$ above).
- m0.4: on hold until Sungwoo's XML is located.

### Production restart (user 2026-12-15: "archive traj 4641-4880; first, start the continuation runs")

Files (2026-12-15):
- `Grid/scripts/ip_hmc_mobius_24c_claude.xml`: `<M5>@M5@</M5>` (original 1.5 line kept as a comment).
- `Grid/scripts/run_prod24c_claude.sh`: per stream `m5s=(1.5 1.5 1.8)`, `mdsteps=(12 10 16)`; binary v6 (v5_gmult line
  commented); `SOLVER_ENV` = hbmix (`MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5`); fills `@M5@` and MDsteps; `DRYRUN=1` prints
  the flux command and the filled M5 / MDsteps / mass / beta instead of submitting. Targets unchanged (1516 / 4272 / 8300).
- `Grid/scripts/run_hmc_tune24c_claude.sh`: `m5` per stream (1.8 for m0p1000 / m0p4000) filled into `@M5@`; `M5=1.8`
  enters `settings_claude.txt`, so the old M5 1.5 m0.1 / m0.4 tune dirs are refused (new SETTING names needed).
- `Grid/scripts/archive_m0p1_cont_m5wrong_claude.sh`: moves (`mv -n`, no delete) the m0.1 continuation lat / rng with
  traj > 4640 to `/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont_archive_M5wrong/<cfg>/`; dry run by default
  (`DO_MOVE=1` moves). The stream then resumes from Sungwoo's lat.4640 at $M_5$ 1.8.
Order: (1) archive dry run, (2) `DO_MOVE=1`, (3) `DRYRUN=1 bash run_prod24c_claude.sh`, (4) `bash run_prod24c_claude.sh`.
MDsteps 12 / 10 for m0.01 / m0.05 are the 5.2 batch 1 best (cost per accepted traj -20 / -35 %, predicted acceptance
0.81 / 0.92, 4-11 trajectories); m0.1 at $M_5$ 1.8 is untuned -> 16. CONFIRMED by the user 2026-12-15 (12 / 10 / 16).

## 8. Decisions (user 2026-12-03, via the Global organizer)

- Q1: "tune first on pdebug, then restart": chunks in the plan's order (mixed precision 5.1 -> step sizes 5.2 ->
  Hasenbusch 5.4), each reported before the next; the production restart waits until the tuning is done.
- Q2: adopt a setting if it is faster at equal or better acceptance; any positive effect, no minimum gain.
- Q3: new heavy streams: "the better one": read the originals' settings from Sungwoo's XML on tuolumne; scan 5.2 includes
  BOTH the originals' settings and the continuation settings (MD16, GAUGE_MULT 10) for m0.3 / m0.4; adopt the faster at
  acceptable acceptance.
- Q4: the trajL Q-proxy test runs on pdebug as resumable 60-min chunks (Sec. 5.3, resized).
- Q5 (user 2026-12-15, "proceed with this understanding"): the sea $M_5$ is 1.8 ONLY for the zero-T 24c m0.1
  (b10.865) and m0.4 (b11.045) ensembles; all other 24c ensembles and all of Sungwoo's finite-T ensembles checked so far
  (24^3 x 8 complete, 24^3 x 8 v4 partial, local 16^3 x 8 c5/h5) are $M_5$ 1.5. Exception on record: the local
  16^3 x 8 c2 / c3 m0.4 scans are $M_5$ 1.8. HMC and measurements on 24c m0.1 / m0.4 must use $M_5$ 1.8.

## 9. Open questions (answered, kept for reference) and checks

- Q1. Order: solver (5.1) -> step sizes (5.2) -> trajL (5.3) -> Hasenbusch (5.4), restart after 5.2 or after all?
- Q2. Adoption threshold for a new setting (e.g. >= 10 % less wall per trajectory at equal predicted acceptance)?
- Q3. New heavy streams: the 24c continuation settings (MD16, GAUGE_MULT 10) as the starting point, or the originals'
  (Sungwoo's XML on tuolumne)?
- Q4. trajL: the Q-proxy runs (5.3, ~140 node-h on pbatch) as a separate test, or folded into the first production links?
- Checks for the user on tuolumne (no submissions): `flux queue list` (pdebug limits); the July 32c bench logs
  `ls -l /p/lustre5/matsumoto5/hmc_bench_32c_m0.01/bench_*/bench_*.log` and
  `grep -h "Total time for trajectory\|Converged on iteration" /p/lustre5/matsumoto5/hmc_bench_32c_m0.01/bench_*/bench_*.log | head -40`;
  one 24c continuation log for the inner-CG iteration counts: `grep -h "starting inner CG with tolerance\|Converged on iteration" <one hmc_prod_* log of m0.01> | head -40`.
- 2026-12-14: 5.1 first batch SUBMITTED by the user: 9 pdebug jobs f3qxek1FG1ef ... f3qxeqFGejU3 (8 scheduled, ETA 15-35
  min; the 9th held by pdebug's per-user node limit "max-sched-nodes-queue-limit", starts when nodes free).

### Restart link 1 (2026-12-16): early stop explained + resubmit rule
All 3 first links COMPLETED early (m0.01 / m0.05 09:03-11:00, m0.1 09:03-11:42; wall 4 h): the blocker in
`submit_hmc_prod24c_tuolumne_claude.sh:79-98` takes the per-trajectory time as the MAX over ALL prior `hmc_prod24c_*`
logs of the stream dir (the old v5 / MD16 / M5 1.5 jobs) x 1.2, then
$N_\text{fit} = \lfloor (T_\text{left} - 400)/T_\text{traj} \rfloor$ rounded DOWN to saveInterval (2 / 4 / 20). Observed
12 / 32 / 40 trajectories (m0.1: 40 = the saveInterval-20 rounding). New s/traj: m0.01 585, m0.05 217, m0.1 240.
Fix without code change: per-stream `TPT_OVERRIDE` (the driver passes one value to all streams, so use `ONLY=<idx>`):
`TPT_OVERRIDE=650 ONLY=0`, `TPT_OVERRIDE=240 ONLY=1`, `TPT_OVERRIDE=265 ONLY=2` -> 20 / 56 / 40 trajectories per 4-h link
(m0.1 stays 40 because of saveInterval 20; `WALL=300m WALL_SECONDS=18000` would give 60 if pbatch allows 5 h).
Each driver call queues ONE link behind the active same-name jobs, so k calls = k chained links. Links to the targets
(1516 / 4272 / 8300) from ~896 / ~2440 / 4680: ~31 / ~33 / ~91. Check script: `Grid/scripts/check_restart24c_claude.sh`.
2026-12-16: m0.1 action CONFIRMED (XML: commented ORIGINAL 1.5 + active <M5>1.8</M5>; plaquette lat.4640 0.5690580,
4660 0.5691877, 4680 0.5688975 = Sungwoo's level). RESUBMITTED 3 chains x 6 links (TPT_OVERRIDE 650 / 240 / 265): heads
f3rLigmbJWsH, f3rLiiJ2ufvP, f3rLj5YwzQco + 15 dependent links. `run_prod24c_claude.sh` now prints timestamped progress
lines (lustre listing, XML fill, flux query) -- the "stuck" was the slow lustre ls / flux jobs query.
2026-12-21 (saved): chains at links 5-6 + user top-ups 6 links per stream (ids in memory project_24c_m04_sea_m5.md);
open: m0.05 MD10 vs MD8, m0.1 / m0.4 retune at M5 1.8, m0.01 MD12 acceptance check.
2026-12-23 (user GO): `Grid/scripts/topup_hmc24c_claude.sh` -- per stream latest / pending hmc24_* / per_link (blocker
formula) -> need = ceil((target - latest)/per_link) - pending + MARGIN (2), capped MAXNEW (10); DRYRUN=1 default;
M01_5H=1 for 5-h m0.1 links; calls run_prod24c_claude.sh; no cancels / rm. Tested locally with a fake stream dir +
fake flux + stub driver (dry run, M01_5H, DRYRUN=0 with MAXNEW=2, at-target -> 0).
2026-12-23: topup_hmc24c_claude.sh now caps TOTAL pending + running per stream: MAXPENDING (default 3), to_queue = min(need, MAXPENDING - pending, MAXNEW), floored 0 (user: short chains, step by step). Tested (5 pending -> 0; pending 1/0/2 -> 2/3/1).
