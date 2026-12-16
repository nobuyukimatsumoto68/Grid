# Per-ensemble valence M5 for the meson measurements (24c m0.1, m0.4 remeasurement), plan (2026-12-15)

STATUS: DRAFT, waiting for user approval. No code edited.

## Goal
User decision 2026-12-15, relayed by the Global organizer and the baryons session; recorded in `Grid/scripts/hmc_24c_retune_impl_plan_claude.md` Sec. 8 Q5 and memory `project_24c_m04_sea_m5.md`:

- Sungwoo's 24c sea action has $M_5 = 1.8$ for m0.1 (b10.865) and m0.4 (b11.045) only. All other ensembles have $M_5 = 1.5$; Ls 16, b 1.5, c 0.5 everywhere, no switch within a stream.
- Measurements on 24c m0.1 and m0.4 must use valence $M_5 = 1.8$, so their current meson data (valence 1.5, connected + disc hit0/hit1) are to be REDONE.
- m0.01, m0.05, m0.2 and m0.3 are unitary and stay as they are.

The fix is to make $M_5$ a per-ensemble INPUT everywhere (no hardcoded 1.5 in the binaries that matter) and to write the new data into NEW output dirs.

## Where M5 is set (complete grep, 2026-12-15)

### A. Used for the 24c m0.1/m0.4 production (must change)

| file:line | role | how M5 enters now | change |
|---|---|---|---|
| `Grid/examples/disc_multipleGamma_binary_mixedprec_claude.cc:227` | disc binary for hit1 and the hit0 gap fills; the remeasurement binary | `RealD M5=1.5;` hardcoded; `ParseArgs` (`:24`, getopt_long) has `--mass --beta --dir --obsdir` only | add `--M5` to `ParseArgs`, default 1.5 (old line commented, new one below it); print `M5 = ...` in the log |
| `Grid/scripts/submit_disc_mixedprec_tuolumne_claude.sh:31` | flux batch script, builds `APPPARAMS` | no M5 | pass `--M5 ${M5}` from env (default 1.5) |
| `Grid/scripts/run_disc_mixedprec_tuo_claude.sh:16-41` | hit0 launcher (m0.1/0.3/0.4) | no M5 | per-mass `M5s` array aligned with `masses`; `--env=M5=`; new obsdir suffix (below) |
| `Grid/scripts/run_disc_hit_mixedprec_tuo_claude.sh:31-73` | hit1 launcher | no M5 | same as above |
| `Grid/scripts/run_meson_momproj_tuo_claude.sh:24` | connected launcher (`baryons_0000_dirac_claude`, which ALREADY takes `--M5`) | `M5=1.5` scalar | per-mass `M5s=(1.8 1.5 1.5 1.8)` aligned with `masses=(0.4 0.3 0.2 0.1)`; new obsdir suffix |
| `Grid/scripts/submit_meson_momproj_loop_claude.sh:60` | connected flux script | already passes `--M5 ${M5}` | none |

### B. Hardcoded but NOT used for 24c m0.1/m0.4 (list only; no change unless the user wants it)
- Disc variants:
  - `Grid/examples/disc_multipleGamma_binary_claude.cc:157` (plain double; early hit0);
  - `disc_multipleGamma_binary_defl_claude.cc:199` (summer hit0 on some configs);
  - `disc_claude.cc:229`, `disc_multipleGamma_claude.cc:112`, `disc_multipleGamma_multirhs_binary_claude.cc:140`, `disc_multipleGamma_binary_corr_claude.cc:142`.
- LMA and benches: `disc_multipleGamma_binary_lma_claude.cc:64` and `_lma_v2_claude.cc:86` (light only, $M_5 = 1.5$ correct there), plus `disc_lma_bench_claude.cc:158`, `disc_lma_estimator_bench_v2_claude.cc:40`, `_v3_claude.cc:107` and `disc_mrhs_defl_bench_claude.cc:137`.
- Already CLI with default 1.5 (fine if the launcher passes the value):
  - `disc_conn_lma_fused_claude.cc:261`;
  - `Grid_sdm_build/src/gauge_gen_Nc4/baryons_0000_dirac_claude.cc:608/645`, `Grid/examples/baryons_0000_dirac_lma_claude.cc:396`;
  - `Mobius_mesons_xt_claude.cc:421`;
  - `two_baryon_corr[_prod]_claude.cc:343`, `point2all_prop_dumper[_full]_claude.cc:165`.
  The baryon and two-baryon ones belong to the baryons session (flagged to the organizer).
- 32c: `run_meson_momproj_32c_tuo_claude.sh:23` `M5=1.5`; the 32c disc launchers use the same mixedprec binary (no M5 passed). The 32c m0.1/m0.4 sea $M_5$ is UNCHECKED; once it is known, the same per-mass array goes into the 32c launchers.
- mres: `run_mres_tuo_claude.sh:22` (not a meson-session file; flagged).

## Output directories (important)
The disc binary SELF-SKIPS configs whose traces already exist in obsdir, so a rerun into the old dirs would skip everything. New dirs, keeping the old valence-1.5 data intact:

- `/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b10p865_m0p1000_M5p1800[_hit1]`
- `/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b11p045_m0p4000_M5p1800[_hit1]`

Connected h5 go to the same new dirs, as now. Downstream, the analysis (pull script, `disc_loops_claude` cache, `meson_v2_data_claude.py` paths, `TAGS`) switches m0.1/m0.4 to the `_M5p1800` dirs in a later chunk.

## Remeasurement cost on tuo (8 nodes, the 24c per-config costs of the 11-24 note)
- Configs: Sungwoo's original streams only.
  - m0.1: traj 1000-4640, stride 20, 183 configs. The continuation 4660-4880 is a different sea action and is EXCLUDED.
  - m0.4: traj 1000-9980, stride 20, 450 configs.
- Per config per hit (valence 1.5): disc m0.1 2070 s, m0.4 1020 s; connected ~20-26 s.

| option | disc config-hits m0.1 / m0.4 | disc wall | disc node-h | + connected |
|---|---|---|---|---|
| (A) same coverage as now (hit0 180 + hit1 169; hit0 385 + hit1 242) | 349 / 627 | 201 h + 178 h = 379 h | ~3,030 | 633 cfg x 23 s ~ 4 h, ~32 node-h |
| (B) 2 hits on all original configs | 366 / 900 | 210 h + 255 h = 465 h | ~3,720 | same |
| (C) hit0 only, all configs | 183 / 450 | 105 h + 128 h = 233 h | ~1,860 | same |

- These costs are for valence 1.5. At $M_5 = 1.8$ the Mobius kernel and the CG iteration count change. First run a TIMING job (TIMING mode, 4 of 96 groups, first config each), as done for 32c, and rescale.
- In 4 h links on 8 nodes, (A) is ~95 links and (B) ~116 links. Chains run in parallel per ensemble and hit (4 chains). Short chains, topped up after each check, as on 32c.

## Chunks (after approval)
1. Binary: `--M5` option in `disc_multipleGamma_binary_mixedprec_claude.cc` (`ParseArgs` + `:227`), default 1.5, logged. Local build + a 4^4 HOT run with `--M5 1.8` vs 1.5 (different traces; 1.5 reproduces the old ones bit for bit). Files: `Grid/examples/disc_multipleGamma_binary_mixedprec_claude.cc`, `tmp_claude.sh`.
2. Launchers: per-mass `M5s` arrays, the `_M5p1800` obsdir suffix (only where $M_5 \ne 1.5$, so the unitary ensembles keep their dirs), `--M5` passthrough; m0.1/m0.4 only by default. Files: `run_disc_mixedprec_tuo_claude.sh`, `run_disc_hit_mixedprec_tuo_claude.sh`, `submit_disc_mixedprec_tuolumne_claude.sh`, `run_meson_momproj_tuo_claude.sh`.
3. Timing job script (TIMING mode, m0.1 + m0.4, `--M5 1.8`, 8 nodes, short wall), then the final cost; the user submits. Files: `submit_timing_24c_m5_claude.sh` (new).
4. Production submission commands (the user submits) + check script. Files: `meson_m5_submit_commands_claude.md` (new).
5. Analysis switch to the `_M5p1800` dirs after the pull. Files: `rsync_pull_meson_all_claude.sh`, `meson_v2_data_claude.py`, `disc_corr_from_loops_claude.py` cache names.

## Open questions (user)
- Q1. Coverage: (A) the same as now, (B) 2 hits on all original configs, or (C) hit0 only first, then hit1?
- Q2. Is the `_M5p1800` obsdir suffix OK, or would you prefer another name?
- Q3. Also add `--M5` to the plain `disc_multipleGamma_binary_claude.cc:157` and the defl binary `:199` for consistency, or leave them (not used for the remeasurement)?
- Q4. 32c: apply the same per-mass M5 once the 32c m0.1/m0.4 sea $M_5$ is checked? 32c is deferred, so it is only a launcher edit.
