# 24c HMC extension: targets + retuning before the restart -- impl plan

Status (2026-12-15): Q1-Q4 decided (Sec. 8); chunk 1 (v6 binary) + chunk 2 (pdebug tune driver + summary)
DONE; 5.1 batch 1 (9 pdebug jobs) DONE + pulled 2026-12-15, results in Sec. 7 "5.1 batch 1 RESULT" (v5ref == v6base
bit for bit; hbmix -9 % ADOPT; onm10 no effect; ftol1e-5 reject; force tolerance dominates m0.01 dH). NEXT: user GO on
batch 2 (5 jobs, listed there). No production restart before the tuning is done.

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

PROPOSED batch 2 (awaiting user GO; all m0.01 from the same seed except the last two):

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

## 8. Decisions (user 2026-12-03, via the Global organizer)

- Q1: "tune first on pdebug, then restart": chunks in the plan's order (mixed precision 5.1 -> step sizes 5.2 ->
  Hasenbusch 5.4), each reported before the next; the production restart waits until the tuning is done.
- Q2: adopt a setting if it is faster at equal or better acceptance; any positive effect, no minimum gain.
- Q3: new heavy streams: "the better one": read the originals' settings from Sungwoo's XML on tuolumne; scan 5.2 includes
  BOTH the originals' settings and the continuation settings (MD16, GAUGE_MULT 10) for m0.3 / m0.4; adopt the faster at
  acceptable acceptance.
- Q4: the trajL Q-proxy test runs on pdebug as resumable 60-min chunks (Sec. 5.3, resized).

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
