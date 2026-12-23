# Per-ensemble valence M5 for the meson measurements (24c m0.1, m0.4 remeasurement), plan (2026-12-15)

STATUS: APPROVED by the user 2026-12-15 (relayed by the Global organizer):
- Coverage option (A), the same hit0/hit1 coverage as now, plus connected; m0.1 uses Sungwoo's 183 cfgs only, m0.4 uses 450.
- Timing job first.
- Order: FIRST archive the wrong (valence M5 1.5) outputs on tuo AND locally (mv -n into `*_archive_M5wrong`, no rm), THEN submit the redo.
- New obsdirs `*_M5p1800[_hit1]`. The user submits; Claude does not.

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

## Chunk 0: archive (2026-12-15)
- tuo: `Grid/scripts/archive_m5wrong_tuo_claude.sh`. It renames the whole obs dirs `obs_nc4nf1_2448_{b10p865_m0p1000,b11p045_m0p4000}[_hitN]` (traces, conn h5, defl eval/evec, logs) and any `lma_nc4nf1_2448_<ens>*` to `<dir>_archive_M5wrong`.
  - Dry run by default; `GO=1` moves.
  - It refuses an existing target, since `mv` into an existing dir would nest.
  - It prints counts before and after. STATUS: written; the user runs it after `git pull` on tuo.
- local: `archive_m5wrong_local_claude.sh` (repo root). DONE 2026-12-15 (GO=1, run by Claude):
  - 4 obs dirs renamed, counts unchanged:
    - m0.1: 1800 traces / 180 g5 / 183 conn;
    - m0.1 hit1: 1690 / 169;
    - m0.4: 3850 / 385 / 450;
    - m0.4 hit1: 2420 / 242.
  - 2 `meson_v2_png_claude/<ens>` plot dirs renamed.
  - 19 derived files moved into `<dir>_archive_M5wrong/`: loop caches, meson_v2 npz, corr h5 (both copies), CminusD/2DminusC/meff npz, pipeline logs.
  - The m0.4 obs dir also held `two_baryon.*.h5` (5 cfgs, M5 1.5 as well); they moved with it.
  - NOT touched: `hadron/`, `obs_gevp_2448/`, `gevp_h5_out_claude/`, `props_2448_*`, `wflow_*`, glue files (other owners, or M5 independent).
- pull: `rsync_pull_meson_all_claude.sh` excludes `*_archive_M5wrong/` (rsync filter tested) and skips those dirs in the remote counts. The new `*_M5p1800[_hit1]` dirs match the existing include and are pulled. `rsync_pull_tuo_all_claude.sh` needs no change: its MESON section calls this script, and MESON32 is 32c only.
- 2026-12-15 later (organizer: sibling `*_archive_M5wrong` dirs were still matched by `run_disc_pipeline_claude.sh:45` and `fortran_claude/regenerate_corr_d_claude.sh:35` globs): the 4 local obs archive dirs were MOVED into a DEDICATED dir `obs_nc4nf1_2448/archive_M5wrong/` (mv -n, counts unchanged). All local discovery globs are non-recursive top-level (`obs_nc4nf1_2448_b*`), so none can match them. The tuo script now uses the same layout (`<parent>/archive_M5wrong/<dir>_archive_M5wrong`; mock-tree tested). rsync does not match `archive_M5wrong/` either; the extra exclude stays as a guard.
- Consequence: until the M5 1.8 data exist, every analysis script with m0.1/m0.4 in its TAGS fails on the missing npz (chunk 5).

## Chunks (after approval)
1. Binary: `--M5` option in `disc_multipleGamma_binary_mixedprec_claude.cc` (`ParseArgs` + `:227`), default 1.5, logged. Local build + a 4^4 HOT run with `--M5 1.8` vs 1.5 (different traces; 1.5 reproduces the old ones bit for bit). Files: `Grid/examples/disc_multipleGamma_binary_mixedprec_claude.cc`, `tmp_claude.sh`.
2. Launchers: per-mass `M5s` arrays, the `_M5p1800` obsdir suffix (only where $M_5 \ne 1.5$, so the unitary ensembles keep their dirs), `--M5` passthrough; m0.1/m0.4 only by default. Files: `run_disc_mixedprec_tuo_claude.sh`, `run_disc_hit_mixedprec_tuo_claude.sh`, `submit_disc_mixedprec_tuolumne_claude.sh`, `run_meson_momproj_tuo_claude.sh`.
3. Timing job script (TIMING mode, m0.1 + m0.4, `--M5 1.8`, 8 nodes, short wall), then the final cost; the user submits. Files: `submit_timing_24c_m5_claude.sh` (new).
4. Production submission commands (the user submits) + check script. Files: `meson_m5_submit_commands_claude.md` (new).
5. Analysis switch to the `_M5p1800` dirs after the pull. Files: `rsync_pull_meson_all_claude.sh`, `meson_v2_data_claude.py`, `disc_corr_from_loops_claude.py` cache names.

## Chunk status (2026-12-15)
- Chunk 1 CODED: `disc_multipleGamma_binary_mixedprec_claude.cc`:
  - `ParseArgs` takes `--M5` (`M`), default 1.5, old signature commented;
  - `RealD M5=M5_in`, logged as `# M5 = ...`.
  - Local GPU test `tmp_m5_disc_test_claude.sh` (repo root; the user runs it): 16c conf 1000, 1 group; (a) no flag == (b) `--M5 1.5`; (c) `--M5 1.8` differs. PENDING the run. The tuo timing job also checks it (1.5 vs 1.8 on the same config).
- Chunk 2 DONE:
  - `submit_disc_mixedprec_tuolumne_claude.sh` passes `--M5 ${M5:-1.5}`.
  - `run_disc_mixedprec_tuo_claude.sh` (hit0) and `run_disc_hit_mixedprec_tuo_claude.sh` (hit1) get per-mass `M5s` / `m5tags` (`_M5p1800`) / `confmaxs` (option A: hit0 4581/8681, hit1 4361/5821, exclusive), plus `ONLY`, `WALL`, `DISC_TPT_SECONDS` passthrough. Job names carry the tag, so they never chain behind old jobs.
  - `run_meson_momproj_tuo_claude.sh`: `M5s`, `m5tags`, `ONLY`.
- Chunk 3 DONE: `submit_timing_24c_m5_claude.sh` (pdebug, 8 nodes, 60 m). m0.1 and m0.4, conf 1000, `DISC_NGROUPS=4`, `--M5` 1.5 and 1.8. It refuses to run if the binary has no `--M5`.
- Chunk 4 DONE: `meson_m5_submit_commands_claude.md`, in the order git pull -> archive (dry, GO=1) -> `build_disc_hit_claude.sh` -> timing -> production (conn x2, disc 4 chains x B=3, 4 h) -> check -> pull.
- 2026-12-15 16:35 (organizer): the TUO ARCHIVE was done by the user; tuo git at 253dd7c7. Timing job f3rAznBWfjwV QUEUED (an earlier copy f3rAyCCuVzjy was cancelled). `build_disc_hit_claude.sh` now also verifies `--M5` in the mixedprec binary. No production submitted yet; it waits for the timing paste (confirm `# M5 = 1.8` in the 1.8 runs).
- 2026-12-16 TIMING RESULT (f3rAznBWfjwV, 12-15 16:58-17:03). Conf 1000, 4 of 96 groups, Grid wall:
  - m0.1: M5 1.5 88.5 s, M5 1.8 83.7 s (ratio 0.95) -> ~2010 s/cfg at 1.8;
  - m0.4: M5 1.5 40.0 s, M5 1.8 41.2 s (1.03) -> ~990 s/cfg.
  - The `# M5 = 1.5` / `# M5 = 1.8` lines appear in each run (new binary), no errors.
  - Cost unchanged: option A ~3,000 node-h + overhead (~107 4-h links).
  - `DISC_TPT_SECONDS` 2400 (m0.1) / 1200 (m0.4) stand.
  - Production cleared to go as in `meson_m5_submit_commands_claude.md` Sec. 5.
- 2026-12-16 STATE SAVED: production confirmed but NOT yet submitted (the user submits per Sec. 5). 32c m0.1/m0.4 (probably sea M5 1.5 from plaquettes, XMLs unchecked): user "recorded, not pursued; stick to 24c"; the 32c launchers stay at M5 1.5.
- 2026-12-16 PRODUCTION RUNNING (user submitted; 3 links per disc chain):
  - conn COMPLETE (m0.1 183, m0.4 450);
  - link 1: m0.1 6 cfgs per hit (2032-2105 s), m0.4 11-12 cfgs (1009-1114 s), `# M5 = 1.8` everywhere, no hangs;
  - link plan 30/29/33/21 = 113 links;
  - top up B=3 when a chain has one pending link left (commands doc Sec. 5 update).
- 2026-12-23: `topup_m5_subchains_claude.sh` written (user GO). Dry run default, GO=1; need = ceil(left/rate)+SPARE-pending, cap MAXNEW=3; ONLYPART filter; submits only via the launchers. Mock-tested: dry table, pending counts, DONE part, partial config (3/10 files) not counted, GO path through the launcher, uncapped formula, over-pending clip to 0. Commands doc Sec. 8.8.
- 12-23 counts (user): m0.1 hit0 32/68, 20/56, 19/56; hit1 34/65, 21/52, 18/52; m0.4 hit0 70/145, 38/120, 36/120; hit1 69/97, 29/73, 44/72. 5 short links (f3sV46BJcEf9, f3sV3vdSpYTR, f3sUbgpmLnfy, f3sUc7kT8T8j, f3sV5PFyShD1) under investigation (read-only check given).
- Chunk 5 PENDING (after the data): analysis switch to the `_M5p1800` dirs (TAGS, loop-cache names, hit-suffix parsing `_M5p1800_hit1` in `run_disc_pipeline_claude.sh` / `meson_CminusD_h5_claude.py`).

## Chunk 5 design (2026-12-16, data pulled: conn complete 183/450; disc 6/6/12/12 so far)
Pipeline: `disc_loop_cache_claude.py <obsdir>` -> `disc_loops_claude/loops_<obsdir>[_hit1]_claude.npz` -> `meson_v2_data_claude.py` (discovers via the loop caches, reads conn h5 from `OBS_ROOT/<ens>`) -> `meson_v2_out_claude/meson_v2_<tag>_claude.npz` -> 16 analysis scripts keyed by the tag (`TAGS`, `FIT_RANGE`, `FIT_RANGE_V`, `C0_INIT_ENS`, `FIT_SEED_MOM`, `VECTOR_*`, `SUMMARY_EXCLUDE`, `BIN_ENS`; 81 references).
Breaks today: `meson_v2_data_claude.py` parses beta/mass with `b(\d+p\d+)_m(\d+p\d+)$`, which fails on `..._M5p1800`.

Options:
- (A) Keep the analysis tag. `meson_v2_data_claude.py` maps `obs_nc4nf1_2448_<ens>_M5p1800` -> output tag `obs_nc4nf1_2448_<ens>` (suffix stripped; regex fixed) and stores `M5 = 1.8` in the npz. All 16 analysis scripts, windows, seeds and bins work unchanged. The npz name no longer shows M5, only its content does; the old npz are archived, so no clash. Edits: 1 file, ~10 lines.
- (B) New tag `<ens>_M5p1800` everywhere: 16 files, 81 references, plus the mixing session's scripts that read the meson npz.

Either way: the user's windows/seeds for m0.1/m0.4 were picked on the M5-1.5 data and should be re-checked on the new pages. The full rebuild runs once the disc chains are complete (matched C+D needs the disc); conn-only plots are possible now.

## Chunk 6 PROPOSAL (2026-12-21): smaller links (8-node 4 h links starve; pbatch saturated)
STATUS 2026-12-21: APPROVED by the user (4 nodes MPI 2.2.2.2, 4 h, K = 3 sub-chains, launcher edit) and CODED:
- `submit_disc_mixedprec_tuolumne_claude.sh` has `NODES`/`MPIGRID` (defaults 8 / 2.2.2.4).
- `run_disc_mixedprec_tuo_claude.sh` and `run_disc_hit_mixedprec_tuo_claude.sh`:
  - `NODES` (MPI default per node count), `PART` (+ required `CONF_MIN`/`CONF_MAX`), `-N/-n` on flux batch, `CONF_MIN` passthrough;
  - GUARD: `PART` refused while the un-suffixed chain is active, and the reverse; tested with a mock flux.
- `check_m5_subchains_claude.sh` (new).
- Commands, ranges and checks: `meson_m5_submit_commands_claude.md` Sec. 8.
- The user cancelled all 16 queued 8-node jobs. NOT yet submitted; the 8.1 empty-grep check comes first.
- 2026-12-21 SUBMITTED by the user (code Grid e192992b, pulled on tuo): 36 jobs = 12 sub-chain heads (S) + 24 dependent; no 8-node disc job left.
  - Heads: m0.1 hit0 `f3sNgQ7gKM59 f3sNgSKyDCTq f3sNgUbs9Jb9`; m0.4 hit0 `f3sNgWnBt7HH f3sNgYwJwVjD f3sNgbArUjvo`; hit1 `f3sNgdLzqdeX f3sNgfV6bWpf f3sNghfKQNPR f3sNgjrV4mNw f3sNgn2bwfpK f3sNgpDEUKtb`.
  - NEXT: `check_m5_subchains_claude.sh` paste -> real 4-node s/cfg -> DISC_TPT + link counts; top-ups per Sec. 8.4.
- 2026-12-22 first 4-node links:
  - m0.1 2390-2590 s/cfg, m0.4 1310-1540 (4 nodes ~40% fewer node-h per cfg than 8).
  - Top-up DISC_TPT -> 2900 / 1700 (5 / 9 cfgs per link); queued links keep 4600/2400 (harmless, they end early). About 100 more links, ~1,700 node-h (commands Sec. 8.5).
  - Possible hangs: `f3sNgUbs9Jb9` (m0.1 hit0 p3, 3 cfgs in 3.9 h) and `f3sNgbArUjvo` (m0.4 hit0 p3, 5 cfgs in 3.9 h); read-only log check sent, to go into hangs_tuo_claude.md if confirmed.
  - The check script now lists truncated traces (size != 10619328).
Status: link 1-2 done per chain (m0.1 12 cfgs/hit, m0.4 24); link 3 (`f3rHxFfetcA3`, `f3rHxHmQFdQT`, `f3rHxKaManWK`, `f3rHxPWieAB1`) in S since 12-16 17:40, while the 2-node HMC links run.
Left: m0.1 hit0 168, hit1 157; m0.4 hit0 361, hit1 218 cfgs, about 2,800 node-h at the 8-node rate.

- Memory: 24^3 x 48 x Ls16, SU(4), mixed precision: about 30 GB total. It fits on 1 node; 2 or 4 nodes is no constraint.
- Speed: NOT measured below 8 nodes. Estimate = 8-node time x 8/N (strong scaling; fewer nodes usually cost the same or fewer node-h, since there is less communication). The first small link is the timing.

| nodes | MPI grid (local) | m0.1 s/cfg | m0.4 s/cfg | cfgs per 4 h link m0.1 / m0.4 | DISC_TPT m0.1 / m0.4 |
|---|---|---|---|---|---|
| 8 (now) | 2.2.2.4 (12.12.12.12) | 2,070 | 1,060 | 6 / 12 | 2400 / 1200 |
| 4 | 2.2.2.2 (12.12.12.24) | ~4,000 | ~2,100 | 3 / 6 | 4600 / 2400 |
| 2 | 1.2.2.2 (24.12.12.24) | ~8,000 | ~4,200 | 1 / 3 | 9200 / 4800 |

- 2 nodes at 4 h wastes about 40% on m0.1 (1 cfg per link), so m0.1 would need WALL 6-8 h there.
- Recommended: 4 nodes for both masses, 4 h, so that m0.1 fits 3 cfgs/link and m0.4 6.
- Same total node-h, but about 2x as many links. To keep the chains short, split each chain into K PARALLEL sub-chains on DISJOINT config ranges (CONF_MIN/CONF_MAX, job name suffix `_p<k>`). They run concurrently and are backfill-friendly.
- Code needed: `submit_disc_mixedprec_tuolumne_claude.sh` takes `NODES` (default 8) and `MPIGRID` (default 2.2.2.4) in `flux run`, and the launchers pass `-N ${NODES} -n $((4*NODES))` plus `CONF_MIN`/`PART`. Old behaviour unchanged by default.

Coexistence: NOT safe to overlap on the same obsdir/hit.
- The binary marks a config done only when all 10 `traces.<g>.<conf>` exist, checked at config START; files are written at the END (`disc_multipleGamma_binary_mixedprec_claude.cc:329-411`).
- Two jobs running at the same time on the same chain would compute the same config twice and race on the writes.
- Sequential (chained) jobs are fine: self-skip.
- New links submitted with the SAME job name would chain behind the starved 8-node link 3s and wait.
- So the user cancels the 4 queued link 3s first: `flux cancel f3rHxFfetcA3 f3rHxHmQFdQT f3rHxKaManWK f3rHxPWieAB1`.
- CORRECTION 2026-12-21 (organizer): 12 MORE 8-node links (`f3rgh283KERm` ... `f3rgh9GpaJKH`, 3 per chain, a top-up) sit behind the link 3s with after-finish/afterany dependencies. A cancel SATISFIES afterany, so cancelling only the 4 link 3s would RELEASE those 12. They would then run on the same obsdirs/ranges as the new sub-chains and race on the writes. The user must cancel ALL 16 queued 8-node disc jobs (the organizer gives the full list) and check that none is left before submitting the smaller links:
  `flux jobs --filter=pending,running --no-header --format="{id.f58} {name}" | grep -E "^.* discmp.*M5p1800"`  (must print nothing)
- Disjoint-range sub-chains never overlap.

## Open questions (user)
- Q1 ANSWERED (A). Coverage: (A) the same as now, (B) 2 hits on all original configs, or (C) hit0 only first, then hit1?
- Q2. Is the `_M5p1800` obsdir suffix OK, or would you prefer another name?
- Q3. Also add `--M5` to the plain `disc_multipleGamma_binary_claude.cc:157` and the defl binary `:199` for consistency, or leave them (not used for the remeasurement)?
- Q4. 32c: apply the same per-mass M5 once the 32c m0.1/m0.4 sea $M_5$ is checked? 32c is deferred, so it is only a launcher edit.
