# Meson 32c: check commands, pass criteria, production submit commands

Plan: `meson_32c_impl_plan_claude.md`. Prepared 2026-11-25 on the Global organizer's request (user priority: 32c
submission first). Claude never submits; all commands are for the user, run from `su4_32c/Grid/scripts` on
tuolumne after syncing `Grid/scripts`.

## 0. Environment hygiene (likely source of the "forgotten default")

- **The forgotten setting:** most likely the **hold** on the two LMA timing jobs.
  - They were put on hold with `flux job urgency <id> hold` and must be released with
    `flux job urgency <id> default`; a held job never starts.
  - Check: `flux jobs -a | grep submit_di` -- a held job shows urgency 0 / state "S" forever.
- **Second risk:** `flux batch` copies the submitting shell environment. Any variable left EXPORTED from the test
  commands leaks into production, for example:
  - `DISC_NGROUPS=4` gives TIMING MODE with no traces written;
  - `CONF_MIN` / `CONF_MAX` give a single config;
  - `TIMING=1`;
  - a wrong `DISC_HIT`.
  Every production command below therefore starts with `env -u ...` and sets its knobs explicitly.

## 0b. Short test jobs: set DISC_TPT_SECONDS (lesson 2026-11-25)

The wall blocker needs the bootstrap per-config estimate $\times$ 1.2 to fit in the remaining wall:
- heavy-disc submit: bootstrap 9000 s, i.e. 10800 s;
- LMA prod: bootstrap 16000 s.

A 60-90 min test job therefore stops BEFORE its config:
- plain references f3n44QUPk8u5 / f3n44uKrVTYb, 20 s;
- the queued LMA timing jobs f3n43ido5TvP / f3n43s7D1Qfh would do the same, since they carry the old script.

Fix: prefix short test jobs with `DISC_TPT_SECONDS=300`. The LMA prod script now defaults to 300 in TIMING=1 mode.
8 h production jobs are unaffected.

## 1. Check commands (after the measurement jobs finish)

Output files land in the submit directory:

| job | output file |
|---|---|
| heavy timing | `timing32_<id>` |
| eigref | `lma32_eigref_<id>` |
| LMA timing | `lma32_prod_<id>` |
| plain reference | `disc32_mp_<id>` |

```
grep -E "DIR |TIMING|took|wall=|Nconv|CONVERGED|using Nuse|--start|--end|ERROR|assert|Abort|hipError|out of memory|CpuPtr" timing32_* lma32_eigref_* lma32_prod_* disc32_mp_*
```
For any job that died: `tail -n 40 <file>`.

Connected h5 from the timing job (a dataset count of about 190 means complete):
```
h5ls -r /p/lustre5/matsumoto5/timing_32c_claude/conn_m0.4/mesons_conn.*.h5 | wc -l
```

## 2. Pass criteria

### Heavy disc timing (m0.4, m0.1; 4 of 128 groups)

- **(a)** It finishes with "TIMING disc ... 4 groups" and no ERROR/assert.
- **(b)** Per-config estimate: $T_\mathrm{cfg} \approx 32 \times (T_{4} - T_\mathrm{setup}) + T_\mathrm{setup}$, where
  $T_\mathrm{setup}$ (config read + action build) is ~30-60 s. Pass if $T_\mathrm{cfg} \le 14000$ s, i.e. at least
  2 configs per 8 h job.
  - Scaled-24c expectation: m0.4 ~4300 s, m0.1 ~8700 s.
  - $> 2\times$ the expectation: report, and consider 16 nodes for that mass.

### Connected (m0.4, 1 config)

- "TIMING conn" is at most ~400 s (the blocker bootstrap) and the h5 is complete (~190 datasets).

### LMA eigref (NEV 100, 32 nodes)

- "CONVERGED" with Nconv $\ge$ 100, no NaN / "breakdown", and the `--end` line reached.
- Eigensolve wall: from the `wall=` lines.

### LMA TIMING=1 (latest config, 4 groups)

- "using Nuse=100", "TIMING MODE: did 4/128", and no CpuPtr / hipError / out of memory.
  - A crash means 32 nodes is NOT enough; then retry at 64 nodes (`MPIGRID=2.4.4.8`).
- Per-config estimate: $T^\mathrm{LMA}_\mathrm{cfg} = T_\mathrm{eig} + 32\,T^\mathrm{LMA}_4$, where $T_\mathrm{eig}$
  comes from the "BuildLowModes wall" line and $T^\mathrm{LMA}_4$ = the 4-group solve wall.

### Plain reference (same config, 32 nodes, 4 groups)

- Gives $T^\mathrm{plain}_4$.
- Deflation speedup per solve = $T^\mathrm{plain}_4 / T^\mathrm{LMA}_4$; net gain per config
  $= 32\,(T^\mathrm{plain}_4 - T^\mathrm{LMA}_4) - T_\mathrm{eig}$.

**LMA verdict:**

| speedup | net gain | verdict |
|---|---|---|
| $> 1$ | $> 0$ | pays in speed (and in variance) |
| $\approx 1$ | | speed-neutral; the variance is the only argument (24c: id/g5 noise ~0%) |
| | $< 0$ | report; the user decides |

## 3. Production submit commands

Wall 8 h (`#FLUX -t 480m`). Configs per job: $k = \lfloor (28800 - 300)/T_\mathrm{cfg} \rfloor$. Links per
ensemble and hit: $\lceil N_\mathrm{cfg}/k \rceil$. Replace the estimates below with the measured $T_\mathrm{cfg}$.

### 3a. Heavy disc, 2 hits, 8 nodes

Each driver run submits ONE link for each of the 4 heavy ensembles. It chains `afterany` behind running/pending
jobs of the same name (`disc32_hit<N>_<b>_<m>`). Hit 0 and hit 1 are separate chains, so they run in parallel.

```
env -u DISC_NGROUPS -u CONF_MIN -u CONF_MAX -u CONF_STRIDE -u TIMING NODES=8 MPIGRID=2.2.2.4 DISC_HIT=0 bash run_disc_mixedprec_32c_tuo_claude.sh
env -u DISC_NGROUPS -u CONF_MIN -u CONF_MAX -u CONF_STRIDE -u TIMING NODES=8 MPIGRID=2.2.2.4 DISC_HIT=1 bash run_disc_mixedprec_32c_tuo_claude.sh
```

For more links of ONE mass (ONLY = 0 m0.1, 1 m0.2, 2 m0.3, 3 m0.4), repeat K times. Example: m0.1 hit 0, 32 more
links:
```
for i in $(seq 1 32); do env -u DISC_NGROUPS -u CONF_MIN -u CONF_MAX -u CONF_STRIDE -u TIMING NODES=8 MPIGRID=2.2.2.4 DISC_HIT=0 ONLY=0 bash run_disc_mixedprec_32c_tuo_claude.sh; done
```

**MEASURED 2026-11-25** (timing32_f3nDvx79GxeB, 8 nodes, conf 20, 4 of 128 groups):
- m0.4: 75 s, so $T_\mathrm{cfg} \le$ ~2400 s;
- m0.1: 141 s, so $T_\mathrm{cfg} \le$ ~4500 s;
- m0.2 / m0.3 interpolated with the 24c ratios: ~3250 s / ~2700 s.

All are ~2x faster than the scaled estimate. Production links per hit, with
$k = \lfloor 28500/T_\mathrm{cfg} \rfloor$:

| mass | ONLY | $T_\mathrm{cfg}$ | k | links per hit |
|---|---|---|---|---|
| m0.1 | 0 | ~4500 s | 6 | 17 (99 cfgs) |
| m0.2 | 1 | ~3250 s | 8 | 13 |
| m0.3 | 2 | ~2700 s | 10 | 10 |
| m0.4 | 3 | ~2400 s | 11 | 10 |

That is 50 links per hit, 100 for 2 hits (8 nodes $\times$ 8 h). Spare links are harmless: done configs are
skipped and the job exits.

OLD estimate (superseded):

| mass | $T_\mathrm{cfg}$ | k (configs/job) | links (configs) |
|---|---|---|---|
| m0.1 | ~8700 s | 3 | 33 (99 cfgs) |
| m0.2 | ~5800 s | 4 | 25 |
| m0.3 | ~4800 s | 5 | 20 |
| m0.4 | ~4300 s | 6 | 17 |

That is ~95 jobs per hit, ~190 for 2 hits, of 8 nodes $\times$ 8 h. Done configs are skipped, so extra links are
harmless; each exits after the "all done" check.

### 3b. Connected, 8 nodes, all six ensembles

One link each: ~100 cfgs $\times$ ~80 s $\approx$ 2.2 h < 4 h wall.
```
env -u STRIDE NODES=8 MPIGRID=2.2.2.4 bash run_meson_momproj_32c_tuo_claude.sh
```
Run it again only if a log shows the blocker stopped early (the rerun resumes).

### 3c. Light LMA, NEV 100, measured node count

The example uses N = 32 nodes and MPIGRID 2.2.4.8; replace them if the timing says otherwise. The eigref files from
the measurement are reused. Chain of K links per mass, each `afterany` on the previous:

```
prev=$(env -u DISC_NGROUPS -u CONF_MIN -u CONF_MAX -u TIMING -u DISC_HIT MASS=0.01 NEV=100 NODES=32 MPIGRID=2.2.4.8 flux batch -N 32 -n 128 submit_disc_lma_prod_32c_claude.sh)
echo ${prev}
for i in $(seq 2 K); do prev=$(env -u DISC_NGROUPS -u CONF_MIN -u CONF_MAX -u TIMING -u DISC_HIT MASS=0.01 NEV=100 NODES=32 MPIGRID=2.2.4.8 flux batch -N 32 -n 128 --dependency=afterany:${prev} submit_disc_lma_prod_32c_claude.sh); echo ${prev}; done
```
Same for `MASS=0.05`. K = $\lceil 100/k \rceil$ with $T^\mathrm{LMA}_\mathrm{cfg}$ from the timing job. A scaled 24c
guess at 32 nodes: m0.01 ~4000 s, so k = 7 and K = 15; m0.05 ~3000 s, so k = 9 and K = 12. Light second hit: not
planned (user: on light, LMA/configs matter more than hits).

### Summary of the production queue (estimate)

| part | jobs |
|---|---|
| heavy disc | ~190 jobs $\times$ 8 nodes $\times$ 8 h |
| connected | 6 jobs $\times$ 8 nodes $\times$ $\le$ 4 h |
| light LMA | ~27 jobs $\times$ 32 nodes $\times$ 8 h |

All of them measure every config, the same list as glue.

## 2026-11-27: measured production times, hangs, 4 h decision (user)

**Measured T_cfg** (8 nodes, hit0 / hit1):

| mass | hit0 | hit1 |
|---|---|---|
| m0.1 | 5073 s | 4829 s |
| m0.2 | 3508 s | 3092 s |
| m0.3 | 3090 s | 2817 s |
| m0.4 | -- | 2498 s |

**Hangs:** 3 of the 8 chain heads hung until the wall (as 24c), i.e. ~1 hang per 20 job-hours.

**Old hit0 traces** (2026-07-23..08-08, deflated disc binary, same estimator and seed) count as hit0.

**USER: 4 h jobs** (`WALL=240m`), with `DISC_TPT_SECONDS` per mass = 5200 / 3600 / 3300 / 2700 (the blocker otherwise starts
from 9000 s).

| mass | cfgs per job | hit1 links | extra hit0 links |
|---|---|---|---|
| m0.1 | 2 | 48 | 17 |
| m0.2 | 4 (hit0 3) | 24 | 4 |
| m0.3 | 4 | 25 | 0 |
| m0.4 | 5 | 20 | 0 |

Submitted in BATCHES of B links per chain, re-checked with `check_meson_32c_claude.sh` in between.
Batch command:
```
B=10
for jn in "0 5200" "1 3600" "2 3300" "3 2700"; do set -- ${jn}; for i in $(seq 1 ${B}); do env -u DISC_NGROUPS -u CONF_MIN -u CONF_MAX -u CONF_STRIDE -u TIMING WALL=240m DISC_TPT_SECONDS=$2 NODES=8 MPIGRID=2.2.2.4 DISC_HIT=1 ONLY=$1 bash run_disc_mixedprec_32c_tuo_claude.sh; done; done
for jn in "0 5200" "1 3600"; do set -- ${jn}; for i in $(seq 1 ${B}); do env -u DISC_NGROUPS -u CONF_MIN -u CONF_MAX -u CONF_STRIDE -u TIMING WALL=240m DISC_TPT_SECONDS=$2 NODES=8 MPIGRID=2.2.2.4 DISC_HIT=0 ONLY=$1 bash run_disc_mixedprec_32c_tuo_claude.sh; done; done
```
