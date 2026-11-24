# Meson measurements on the 32c ensembles -- implementation plan

User go-ahead 2026-11-24 (after the readiness note to the Global organizer [dafddd]).
Claude writes the drivers; **the user submits**; Claude never submits or kills jobs.

## Goal

Measure on every config of the six $32^3\times64$ ensembles exactly what was measured on 24c:

- **Disc loops** $\mathrm{tr}[\Gamma S(x,x)]$, 10 gammas:
  - heavy m0.1-0.4: mixed-precision plain Z4 estimator, $t$/eo diluted, hit 0 and hit 1;
  - light m0.01/0.05: LMA.
- **Connected** `mesons_conn.<conf>.h5`, 10 channels $\times$ 17 momenta.

Every config is measured, so the config lists equal the glueball ones; the joint glue-meson analysis
(grid-claude-58) needs identical lists.

Method: the existing 24c estimators, unchanged.
- Disc: Z4 noise, spin-colour/$t$/eo dilution (`disc_multipleGamma_binary_mixedprec_claude`, Grid/examples).
- LMA: projected low-mode average (`disc_multipleGamma_binary_lma_claude`; Cheby+RR eigensolve, plan in
  `Grid/examples/disc_lma_*_impl_plan_claude.md`).
- Connected: point source, momentum projection at the sink (`baryons_0000_dirac_claude`, gauge_gen_Nc4).

## Facts checked (2026-11-24)

- **Binaries need no rebuild:**
  - $N_t$ is taken from the grid.
  - NERSC read; the 32c HMC uses `LoadNerscCheckpointer`.
  - Config auto-discovery uses the suffix `_lat.`, which matches `ckpoint_lat.<traj>` and not `ckpoint_rng`.
  - The hardcoded action is Ls 16, M5 1.5, b 1.5, c 0.5, which equals `Grid/scripts/ip_hmc_mobius.xml` (32c HMC).
- **32c configs:** `/p/lustre5/matsumoto5/32_64_<m>/beta<beta>m<m>/ckpoint_lat.<traj>`.
  - Light: traj 4..400 every 4.
  - Heavy: traj 20..2000 every 20.
- **Directory names:**
  - Verified: `32_64_0.01/beta10.8m0.01` (`run_hmc_bench_claude.sh`).
  - Assumed from `run_tuo.sh` (`beta${beta}m${m}`, same betas as 24c): `beta10.84m0.05`, `beta10.865m0.1`,
    `beta10.99m0.2`, `beta11.035m0.3`, `beta11.045m0.4`.
  - The drivers check that each directory exists before submitting (`DRY=1` lists without submitting).
- **VERIFIED 2026-11-24** (user's check_configs_tuo_claude.sh run, relayed by the organizer):
  - all six dir names match the drivers;
  - m0.01, m0.05: 100 cfgs, traj 4..400;
  - m0.1: 99 cfgs, 20..1980 (traj 2000 missing at the END, so no gap);
  - m0.2-0.4: 100 cfgs, 20..2000.
  - Storage: 24c disc traces ~104 MB/cfg/hit, so 32c ~330 MB. Heavy 2 hits ~265 GB, light ~66 GB, i.e. ~0.35 TB
    (lustre5: 7.6 / 50 TB used).
- **No missing-config skip** in the mixed-precision disc binary: a gap in the `ckpoint_lat` sequence aborts the
  job. `DRY=1` prints first/last/count and the gaps.

## Cost estimate (24c measured, scaled; to be confirmed by the timing job)

8 nodes per job.

| measurement | 24c s/cfg | 32c s/cfg (estimate) |
|---|---|---|
| disc m0.1, per hit | ~2070 | ~8700 |
| disc m0.2, per hit | ~1380 | ~5800 |
| disc m0.3, per hit | ~1140 | ~4800 |
| disc m0.4, per hit | ~1020 | ~4300 |
| LMA m0.01 | ~3700 | $\ge$ 15500 |
| LMA m0.05 | ~2750 | $\ge$ 11500 |
| connected | ~20-26 | ~70-80 |

Scaling factors:
- disc: $\times$ 4.2 = $V$ ratio 3.16 $\times$ $N_t$ ratio 1.33 (more $t$-dilution solves);
- connected: $\times$ 3.2.

Totals:
- heavy disc: ~5200 node-h per hit;
- light LMA: $\ge$ 6000 node-h;
- connected: ~100 node-h.

## Files

All in `Grid/scripts/` (new files; the 24c drivers are left untouched).

- `meson_32c_impl_plan_claude.md` (this file)
- `run_disc_mixedprec_32c_tuo_claude.sh` + `submit_disc_mixedprec_32c_tuolumne_claude.sh`
- `run_meson_momproj_32c_tuo_claude.sh` + `submit_meson_momproj_loop_32c_claude.sh`
- `submit_timing_32c_claude.sh`
- (chunk 2) LMA 32c eigref + production drivers

## Chunks

1. **Heavy disc + connected drivers + timing job.**
   Files: `run_disc_mixedprec_32c_tuo_claude.sh`, `submit_disc_mixedprec_32c_tuolumne_claude.sh`,
   `run_meson_momproj_32c_tuo_claude.sh`, `submit_meson_momproj_loop_32c_claude.sh`, `submit_timing_32c_claude.sh`.
   - The timing job (pdebug, 8 nodes, 60 min) runs on the first config of each ensemble:
     - disc m0.1 and m0.4 with `DISC_NGROUPS=4` (TIMING MODE: no traces written; per-group wall $\times$ 128 groups
       = per-config time);
     - connected m0.4, 1 config.
   **DONE 2026-11-24** (written, `bash -n` clean, NOT run; the scripts must reach su4_32c/Grid/scripts on tuolumne
   via the user's usual sync; Claude does not touch git):
   - `DISC_HIT=0/1` selects the hit.
   - `DRY=1` lists the dirs, counts and gaps.
   - The blocker bootstraps are scaled: disc 9000 s, conn 400 s.
   - Outputs go to `obs_nc4nf1_3264_*` (and `_hit1`); timing output to `timing_32c_claude/`.
2. **Light LMA** (after the user's choice of NEV).
   Files: 32c copies of `submit_disc_lma_eigref_claude.sh` and `submit_disc_lma_prod_claude.sh` (from the su4_32c
   ROOT copies; the Grid/scripts copy of the prod driver is stale).
   - 24c used NEV = 100. The same spectral window on 32c needs ~300.
   - 5D single-precision evecs are ~4.3 GB each, so ~1.3 TB in memory over 8 MI300A nodes.
   **DONE 2026-11-24** (user decisions 11-24 via the organizer: go-ahead, every config, 2 heavy hits m0.1-0.4,
   channels in parallel; NEV (e) and nodes (g) still OPEN -> configurable):
   - `submit_disc_lma_eigref_32c_claude.sh` and `submit_disc_lma_prod_32c_claude.sh`:
     - REQUIRED env `MASS`, `NEV`, `NODES`, `MPIGRID`, with no defaults.
     - Krylov sizes scale with NEV (NSTOP = NEV, NK = 1.4 NEV, NM = 2.4 NEV).
     - The prod script runs the v2 binary (`disc_multipleGamma_binary_lma_v2_claude`, as the su4_32c ROOT scripts).
     - `TIMING=1` = first config, 4 of 128 groups, no traces written.
     - `DISC_HIT=1` gives a second hit.
     - eigref name `eigref_3264_b<b>_m<m>_nev<NEV>.h5`.
   - Heavy-disc and connected drivers: `NODES` (default 8) and `MPIGRID` (default 2.2.2.4) are passed as
     `flux batch -N/-n` + env; the layout product is checked against 4 $\times$ NODES.
   - **MEMORY (affects decisions e/g):** on 24c, NEV = 123 at 8 nodes crashed on a device-memory threshold
     (`disc_lma_v2_common_claude.h:466-470`). The 5D low-mode vectors are 3.2$\times$ larger on 32c, so the same
     per-rank load needs NODES $\gtrsim$ 8 $\times$ 3.2 $\times$ NEV/100: NEV 100 -> $\ge$ 32 nodes, NEV 300 ->
     $\ge$ ~96 nodes.
   - Recommended first runs: the eigref job, then a TIMING=1 prod job at the chosen NEV/NODES.
3. **Analysis port** (after data): NS/NT/L and `*_2448` paths in `disc_loop_cache`, `disc_corr_from_loops`,
   `meson_combine`, `meson_v2_*`.
   Files: those scripts (side-by-side or parameterised; user's choice then).

## Decisions 2026-11-24 (user, via the organizer)

- (g) **8 nodes** per meson job (heavy disc, connected, light) = the driver default 8 / 2.2.2.4.
- Light: LMA at NEV ~40 (the 8-node memory limit) vs PLAIN is still open; NEV stays required.
  - If plain is chosen: add m0.01 (beta 10.8) and m0.05 (beta 10.84) to `run_disc_mixedprec_32c_tuo_claude.sh`
    (a small edit; the mixedprec binary is the same plain estimator).

## Open questions (user)

- Hits: 2 on heavy m0.2-0.4 (requested by the mixing session); m0.1 too?
- Light: LMA NEV (100 vs ~300), or the plain estimator.
- Order / priority (~11-17k node-h in total).
- 8 vs 16 nodes per job (8 nodes gives a local volume of $16^4$, comparable to 24c's $12^3\times12$, so the per-node
  efficiency should hold).
- Output dirs: `/p/lustre5/matsumoto5/obs_nc4nf1_3264/obs_nc4nf1_3264_b<betastr>_m<massstr>[_hit1]`, and
  `.../lma_nc4nf1_3264_...` for light (proposed).

## LMA vs plain on the light ensembles -- evidence from 24c (2026-11-24, organizer request; local data only)

1. **Deflation speed** (bench `Grid/examples/disc_mrhs_defl_bench_results_claude.md`, 24c m0.01, 8 nodes, per-solve
   wall vs NEV):

   | NEV | speedup |
   |---|---|
   | 0 | 1.00 |
   | 25 | 1.27 |
   | 50 | 1.45 |
   | 100 | 1.58 |

   The low spectrum is dense: eval[0] = 4.8e-4, eval[25] = 1.2e-3, eval[40] = 2.2e-3, eval[100] ~ 1e-2.
   Production per-config wall (8 nodes, from trace mtimes):

   | ensemble | LMA, NEV 100 | plain (old binary, probably double) | plain mixed (/1.43, est.) | LMA gain |
   |---|---|---|---|---|
   | m0.01 | ~3760 s | ~8190 s (7 gaps) | ~5700 s | ~1.5x |
   | m0.05 | ~2810 s | ~4340 s (20 gaps) | ~3000 s | ~1.1x |

2. **Eigensolve cost:**
   - eigref: one shift-invert run per ensemble, ~640 s for 100 modes;
   - per config: Cheby+RR ~120 s (code comment), i.e. ~3% of the config wall.
   - So the net m0.01 gain is ~1900 s/config.
3. **Variance:**
   - A paired plain-vs-LMA comparison is NOT possible locally: plain light loops exist only for traj 4-48 (m0.01) /
     4-96 (m0.05), and LMA starts at 100 / 500, so no common configs.
   - Measured instead: the stochastic share from hit0 vs hit1, per timeslice at p0.

     | loop | LMA m0.01 | LMA m0.05 | plain m0.1 (reference) |
     |---|---|---|---|
     | id | ~0% (noise var 1.6e-9) | 23% (1.9e-8) | 68% (5.8e-8) |
     | g5 | ~0% (1.5e-9) | 7% (1.8e-8) | 45% (5.8e-8) |
     | gzg5 | 75% (7.7e-8) | 76% (6.6e-8) | 77% (5.5e-8) |

   - LMA removes the id/g5 noise at m0.01; it does nothing for gzg5.
4. **32c scaling:** the low-mode density grows with V (Banks-Casher), so 32c NEV modes cover the window of
   ~NEV/3.2 modes on 24c.
   - **NEV 40 / 8 nodes** ~ 24c NEV 13 (window up to ~7e-4):
     - expected speed ~1.1-1.15x per solve, near break-even once the eigensolve is paid;
     - a much smaller variance gain than 24c's NEV 100 (window 1e-2).
   - **NEV 100 / ~32 nodes** ~ 24c NEV 32: ~1.35x speed, partial variance gain.
   - **Matching 24c** needs NEV ~300, i.e. ~96 nodes.
   - Node-hours per config stay roughly equal if strong scaling holds, so a light-only exception costs queue size,
     not node-hours.

## Decision 2026-11-24 (user): light = LMA NEV 100, "try 100 and measure"

- Light-only node exception: 32 nodes, MPIGRID 2.2.4.8. Everything else stays at 8.
- Measurement jobs, m0.01 first:
  1. eigref;
  2. LMA `TIMING=1` (latest config, as the eigref);
  3. plain mixed-prec reference: same config, 32 nodes, `DISC_NGROUPS=4`.
- Report back:
  - eigensolve time (eigref + per config);
  - per-solve deflation speedup vs plain;
  - per-config total;
  - device memory / crash;
  - whether 32 nodes is enough.
- Light production waits for these numbers.
