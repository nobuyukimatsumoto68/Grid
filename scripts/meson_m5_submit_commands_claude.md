# 24c m0.1 / m0.4 valence $M_5 = 1.8 remeasurement: commands for the user (2026-12-15)

Plan: `meson_m5_per_ensemble_impl_plan_claude.md` (option A, user-approved). Claude does not submit. Run everything on a tuo login node from `/usr/workspace/lsd/matsumoto5/su4_32c/Grid/scripts`, after committing and pulling the new files.

## 1. Pull the code
```
cd /usr/workspace/lsd/matsumoto5/su4_32c/Grid
git pull
cd scripts
```

## 2. Archive the wrong (valence M5 1.5) outputs FIRST
```
bash archive_m5wrong_tuo_claude.sh            # dry run: check the BEFORE counts and the planned moves
GO=1 bash archive_m5wrong_tuo_claude.sh       # move into /p/lustre5/matsumoto5/obs_nc4nf1_2448/archive_M5wrong/
```
- Expected BEFORE (local copies): m0.1 180 g5 / 183 conn, m0.1_hit1 169, m0.4 385 / 450, m0.4_hit1 242. tuo may hold a few more.
- AFTER: no `obs_nc4nf1_2448_b10p865_m0p1000*` or `..._b11p045_m0p4000*` left at the top level. Log: `archive_m5wrong_tuo_claude.log`.

## 3. Rebuild the disc binary (adds `--M5`)
```
bash build_disc_hit_claude.sh                 # -> BUILD OK in build_disc_hit_claude.log
```
The connected binary `baryons_0000_dirac_claude` already takes `--M5`, so it needs no rebuild.

## 4. Timing job (pdebug, 8 nodes, < 15 min)
```
flux batch submit_timing_24c_m5_claude.sh
grep -E "TIMING|# M5 =|conf_min=|ERROR|assert|hipError" timing24m5_<id>
```
Paste the grep. The ratio $t(1.8)/t(1.5)$ on the same config rescales the costs below (and `DISC_TPT_SECONDS`).

## 5. Production (after the timing paste; short chains, top up after each check)
Connected (one link each should finish: m0.1 183 cfgs ~1.3 h, m0.4 450 cfgs ~3.1 h at ~25 s/cfg):
```
ONLY=3 bash run_meson_momproj_tuo_claude.sh   # m0.1 conn, M5 1.8 -> obs_nc4nf1_2448_b10p865_m0p1000_M5p1800
ONLY=0 bash run_meson_momproj_tuo_claude.sh   # m0.4 conn, M5 1.8 -> obs_nc4nf1_2448_b11p045_m0p4000_M5p1800
```
Disc: 4 chains, 4 h links, a first batch of B = 3 links each. Each call adds one link per chain, chained behind the same-name jobs.
```
for i in 1 2 3; do ONLY=0 WALL=240m DISC_TPT_SECONDS=2400 bash run_disc_mixedprec_tuo_claude.sh; done       # m0.1 hit0 (1000-4580)
for i in 1 2 3; do ONLY=2 WALL=240m DISC_TPT_SECONDS=1200 bash run_disc_mixedprec_tuo_claude.sh; done       # m0.4 hit0 (1000-8680)
for i in 1 2 3; do ONLY=0 WALL=240m DISC_TPT_SECONDS=2400 bash run_disc_hit_mixedprec_tuo_claude.sh; done   # m0.1 hit1 (1000-4360)
for i in 1 2 3; do ONLY=3 WALL=240m DISC_TPT_SECONDS=1200 bash run_disc_hit_mixedprec_tuo_claude.sh; done   # m0.4 hit1 (1000-5820)
```
- ONLY indices: the hit0 driver uses 0 = m0.1, 2 = m0.4; the hit1 driver 0 = m0.1, 3 = m0.4; the conn driver 0 = m0.4, 3 = m0.1.
- `DISC_TPT_SECONDS` is the blocker bootstrap ($\approx$ 1.15 x the M5-1.5 config time). Update it from the timing ratio.

Expected links at the M5-1.5 cost (4 h link, ~3.7 h usable):

| chain | cfgs | s/cfg | cfgs/link | links |
|---|---|---|---|---|
| m0.1 hit0 | 180 | 2070 | ~6 | ~30 |
| m0.1 hit1 | 169 | 2070 | ~6 | ~28 |
| m0.4 hit0 | 385 | 1020 | ~13 | ~30 |
| m0.4 hit1 | 242 | 1020 | ~13 | ~19 |

Total ~107 links ~ 3,400 node-h; option A estimate 3,030 node-h + blocker/setup overhead.

UPDATE 2026-12-16 from link 1 (measured at M5 1.8, 8 nodes, all `# M5 = 1.8`, no hangs):
- m0.1 2032-2105 s/cfg -> 6 cfgs/link (graceful stop at ~3.5 h);
- m0.4 1009-1114 s/cfg -> 12 cfgs/link (the blocker needs 1.2 x max ~ 1,330 s left).

| chain | cfgs | cfgs/link | links total |
|---|---|---|---|
| m0.1 hit0 | 180 | 6 | 30 |
| m0.1 hit1 | 169 | 6 | 29 |
| m0.4 hit0 | 385 | 12 | 33 |
| m0.4 hit1 | 242 | 12 | 21 |

Total 113 links, $\le$ 3,600 node-h. Connected is COMPLETE (183 / 450).

Top-up rule: when a chain has only ONE pending link left, add B = 3 with the Sec. 5 loop (`for i in 1 2 3`). The new links chain behind the same-name jobs automatically. Run the Sec. 6 check before each top-up. A chain is finished when its g5 count reaches the target; extra links then exit after skipping all configs.

## 6. Check between batches
```
for d in /p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b1*_M5p1800*; do echo "$(basename $d) g5 $(ls $d | grep -c '^traces\.g5\.') conn $(ls $d | grep -c '^mesons_conn\.')"; done
# flux jobs -a --format="{id.f58} {name} {status_abbrev} {runtime!F}" | grep -E "M5p1800" | tail -20
# 2026-12-22: single quotes (an interactive bash expands "!F" inside double quotes as history -> error)
flux jobs -a --format='{id.f58} {name} {status_abbrev} {runtime!F}' | grep -E 'M5p1800' | tail -20
```
Targets: m0.1 g5 180 / conn 183, m0.1_hit1 169, m0.4 g5 385 / conn 450, m0.4_hit1 242.

## 7. Pull
`rsync_pull_meson_all_claude.sh` (or the MESON section of `rsync_pull_tuo_all_claude.sh`) picks up the `*_M5p1800[_hit1]` dirs automatically. The archived dirs are not pulled.

## 8. Chunk 6 (2026-12-21, user-approved): 4-node links, K = 3 parallel sub-chains per chain
Why: the 8-node 4 h links starved (pbatch saturated). The user cancelled all 16 queued 8-node disc jobs. Binary unchanged (no rebuild); the launchers and the submit script changed, so `git pull` first.

### 8.1 Before the first submission
```
cd /usr/workspace/lsd/matsumoto5/su4_32c/Grid && git pull && cd scripts
flux jobs --filter=pending,running --no-header --format="{id.f58} {name}" | grep "discmp.*M5p1800"
```
The grep must print NOTHING (no 8-node link left; a cancelled afterany predecessor would release its dependents). The launcher also refuses a `PART` submission while the un-suffixed chain is active.

### 8.2 Sub-chain ranges [CONF_MIN, CONF_MAX), stride 20, disjoint, together exactly option (A)
- Part 1 of each chain starts at 1000, so the 12 / 24 configs done by links 1-2 are self-skipped.
- s/cfg at 4 nodes is an ESTIMATE (8-node time x 2); the first link of each sub-chain is the timing.

| chain | p1 | p2 | p3 | left per part | cfgs / 4 h link | links per part |
|---|---|---|---|---|---|---|
| m0.1 hit0 (180) | 1000-2341 | 2360-3461 | 3480-4581 | 56 / 56 / 56 | ~3 | ~19 |
| m0.1 hit1 (169) | 1000-2281 | 2300-3321 | 3340-4361 | 53 / 52 / 52 | ~3 | ~18 |
| m0.4 hit0 (385) | 1000-3881 | 3900-6281 | 6300-8681 | 121 / 120 / 120 | ~6 | ~20-21 |
| m0.4 hit1 (242) | 1000-2921 | 2940-4381 | 4400-5821 | 73 / 73 / 72 | ~6 | ~12-13 |

Total ~210 4-node links, about 2,800-3,400 node-h (the same work as before, in smaller pieces).

### 8.3 Submit: 3 links per sub-chain (12 sub-chains, 36 jobs)
Common settings: `NODES=4` (MPI 2.2.2.2 by default), `WALL=240m`, `DISC_TPT_SECONDS` 4600 (m0.1) / 2400 (m0.4).
```
# m0.1 hit0 (run_disc_mixedprec_tuo_claude.sh, ONLY=0)
for i in 1 2 3; do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=4600 PART=1 CONF_MIN=1000 CONF_MAX=2341 bash run_disc_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=4600 PART=2 CONF_MIN=2360 CONF_MAX=3461 bash run_disc_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=4600 PART=3 CONF_MIN=3480 CONF_MAX=4581 bash run_disc_mixedprec_tuo_claude.sh; done
# m0.4 hit0 (run_disc_mixedprec_tuo_claude.sh, ONLY=2)
for i in 1 2 3; do ONLY=2 NODES=4 WALL=240m DISC_TPT_SECONDS=2400 PART=1 CONF_MIN=1000 CONF_MAX=3881 bash run_disc_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=2 NODES=4 WALL=240m DISC_TPT_SECONDS=2400 PART=2 CONF_MIN=3900 CONF_MAX=6281 bash run_disc_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=2 NODES=4 WALL=240m DISC_TPT_SECONDS=2400 PART=3 CONF_MIN=6300 CONF_MAX=8681 bash run_disc_mixedprec_tuo_claude.sh; done
# m0.1 hit1 (run_disc_hit_mixedprec_tuo_claude.sh, ONLY=0)
for i in 1 2 3; do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=4600 PART=1 CONF_MIN=1000 CONF_MAX=2281 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=4600 PART=2 CONF_MIN=2300 CONF_MAX=3321 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=4600 PART=3 CONF_MIN=3340 CONF_MAX=4361 bash run_disc_hit_mixedprec_tuo_claude.sh; done
# m0.4 hit1 (run_disc_hit_mixedprec_tuo_claude.sh, ONLY=3)
for i in 1 2 3; do ONLY=3 NODES=4 WALL=240m DISC_TPT_SECONDS=2400 PART=1 CONF_MIN=1000 CONF_MAX=2921 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=3 NODES=4 WALL=240m DISC_TPT_SECONDS=2400 PART=2 CONF_MIN=2940 CONF_MAX=4381 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in 1 2 3; do ONLY=3 NODES=4 WALL=240m DISC_TPT_SECONDS=2400 PART=3 CONF_MIN=4400 CONF_MAX=5821 bash run_disc_hit_mixedprec_tuo_claude.sh; done
```
- Each line prints "submitting ... NODES=4 MPI=2.2.2.2 ... as discmp[_hit1]_<ens>_M5p1800_p<k>". Links 2-3 of a part chain behind link 1 (afterany on the same name).
- A "GUARD:" or "ERROR:" line means nothing was submitted for that line.

### 8.4 Check (replaces Sec. 6 while the sub-chains run)
```
bash check_m5_subchains_claude.sh
```
It prints:
- the totals per dir;
- done / in-range per sub-chain;
- the active jobs;
- the last per-config times per log.

Paste it after the first links finish. The real 4-node s/cfg then fixes `DISC_TPT_SECONDS` (~1.15 x s/cfg) and the link counts.
- Top-up rule as before: when a sub-chain has ONE pending link left, rerun its line (3 more links).
- A sub-chain is done when done = in-range.
- Never submit a part line with a changed range while that part is active.

### 8.5 UPDATE 2026-12-22 (first 4-node links measured)
- Measured at 4 nodes: m0.1 2390-2590 s/cfg (only 1.2x the 8-node time, i.e. ~40% fewer node-h per config); m0.4 1310-1540 s/cfg.
- The bootstrap `DISC_TPT_SECONDS` sets the blocker's `max so far` (it only grows), so 4600/2400 stopped the links early. For ALL FUTURE TOP-UPS use:
  - m0.1: `DISC_TPT_SECONDS=2900` -> 5 cfgs/link (was 4; ~3.5 h of the 4 h);
  - m0.4: `DISC_TPT_SECONDS=1700` -> 9 cfgs/link (was 8-9).
  - In the Sec. 8.3 lines, replace 4600 -> 2900 and 2400 -> 1700; everything else is unchanged.
- The already-queued links keep 4600/2400. Harmless: they only end earlier (nodes released, not charged), at 4 instead of 5 and 8 instead of 9 cfgs per link. No need to cancel them.
- Remaining after the 12-22 counts (23 / 24 / 48 / 49 done), new links per part beyond the 2 queued per part:

| chain | left | per part | queued links cover | new links per part | x 3 parts |
|---|---|---|---|---|---|
| m0.1 hit0 | 157 | ~52 | ~8 | ~9 | ~27 |
| m0.1 hit1 | 145 | ~48 | ~8 | ~8 | ~24 |
| m0.4 hit0 | 337 | ~112 | ~17 | ~11 | ~33 |
| m0.4 hit1 | 193 | ~64 | ~17 | ~5-6 | ~17 |

About 100 more 4-node links, ~1,700 node-h left (8-node rate would be ~2,700).

### 8.6 HOLIDAY TOP-UP (2026-12-22): one block, every part to completion + 3 spare links (unattended)
Basis:
- The 12-22 check totals (23 / 24 / 48 / 49 done). The per-part link-1 split is inferred from the totals: m0.1 4/4/3 per hit0 part, 4/4/4 hit1; m0.4 hit0 9/10/5, hit1 8/9/8.
- Per part, queued at that time: link 2 (R) + link 3 (D) at the old DISC_TPT, which covers 4 (m0.1) / 8 (m0.4) cfgs each.
- The two hung p3 parts also have the user's 3 links at the new DISC_TPT.
- New links at 5 (m0.1) / 9 (m0.4) cfgs each, plus 3 per part as a hang margin (observed ~2 hangs per 12 links). 133 links in total.

| part | left | covered by queued | needed | submit (+3) |
|---|---|---|---|---|
| m0.1 hit0 p1 / p2 / p3 | 52 / 52 / 53 | 8 / 8 / 23 | 9 / 9 / 6 | 12 / 12 / 9 |
| m0.1 hit1 p1 / p2 / p3 | 49 / 48 / 48 | 8 / 8 / 8 | 9 / 8 / 8 | 12 / 11 / 11 |
| m0.4 hit0 p1 / p2 / p3 | 112 / 110 / 115 | 16 / 16 / 43 | 11 / 11 / 8 | 14 / 14 / 11 |
| m0.4 hit1 p1 / p2 / p3 | 65 / 64 / 64 | 16 / 16 / 16 | 6 / 6 / 6 | 9 / 9 / 9 |

```
cd /usr/workspace/lsd/matsumoto5/su4_32c/Grid/scripts
{
for i in $(seq 1 12); do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=2900 PART=1 CONF_MIN=1000 CONF_MAX=2341 bash run_disc_mixedprec_tuo_claude.sh; done
for i in $(seq 1 12); do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=2900 PART=2 CONF_MIN=2360 CONF_MAX=3461 bash run_disc_mixedprec_tuo_claude.sh; done
for i in $(seq 1 9);  do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=2900 PART=3 CONF_MIN=3480 CONF_MAX=4581 bash run_disc_mixedprec_tuo_claude.sh; done
for i in $(seq 1 14); do ONLY=2 NODES=4 WALL=240m DISC_TPT_SECONDS=1700 PART=1 CONF_MIN=1000 CONF_MAX=3881 bash run_disc_mixedprec_tuo_claude.sh; done
for i in $(seq 1 14); do ONLY=2 NODES=4 WALL=240m DISC_TPT_SECONDS=1700 PART=2 CONF_MIN=3900 CONF_MAX=6281 bash run_disc_mixedprec_tuo_claude.sh; done
for i in $(seq 1 11); do ONLY=2 NODES=4 WALL=240m DISC_TPT_SECONDS=1700 PART=3 CONF_MIN=6300 CONF_MAX=8681 bash run_disc_mixedprec_tuo_claude.sh; done
for i in $(seq 1 12); do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=2900 PART=1 CONF_MIN=1000 CONF_MAX=2281 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in $(seq 1 11); do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=2900 PART=2 CONF_MIN=2300 CONF_MAX=3321 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in $(seq 1 11); do ONLY=0 NODES=4 WALL=240m DISC_TPT_SECONDS=2900 PART=3 CONF_MIN=3340 CONF_MAX=4361 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in $(seq 1 9);  do ONLY=3 NODES=4 WALL=240m DISC_TPT_SECONDS=1700 PART=1 CONF_MIN=1000 CONF_MAX=2921 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in $(seq 1 9);  do ONLY=3 NODES=4 WALL=240m DISC_TPT_SECONDS=1700 PART=2 CONF_MIN=2940 CONF_MAX=4381 bash run_disc_hit_mixedprec_tuo_claude.sh; done
for i in $(seq 1 9);  do ONLY=3 NODES=4 WALL=240m DISC_TPT_SECONDS=1700 PART=3 CONF_MIN=4400 CONF_MAX=5821 bash run_disc_hit_mixedprec_tuo_claude.sh; done
} 2>&1 | tee topup_holiday_claude.log
grep -c "^submitting" topup_holiday_claude.log
grep -E "GUARD|ERROR" topup_holiday_claude.log
```
- Expect 133 from the first grep; the second must print nothing.
- Each call queries flux and adds afterany on every active link of its part, so the block takes a few minutes.

Behaviour, unattended:
- Over-submission is harmless. A link whose part is complete finds all 10 traces of every config in its range and skips them before reading any gauge field (`disc_multipleGamma_binary_mixedprec_claude.cc:329-339`), so it exits after Grid setup, ~1-3 min on 4 nodes (it still has to get through the queue).
- A hung link costs at most its 4 h wall x 4 nodes = 16 node-h. The next link of the part depends via afterany, which is satisfied by a timeout, cancel or failure, so the chain continues and redoes the hung config (a config only counts as done with all 10 traces).
- A deterministic crash on one config would burn the remaining links of that part quickly. None seen; the risk is low.
- Time to finish: the longest part (m0.4 hit0 p1, 2 + 14 links) is ~60 h of run time plus the queue waits; the others are shorter.
- Cost: expected ~1,700 node-h; upper bound with all spares hanging ~2,100.
- After the holidays: `bash check_m5_subchains_claude.sh`. Every part should show done = in-range, and the wrong-size list should be empty.
- Pending-job limits: not verified by Claude. LC Flux uses flux-accounting per-user limits (max running / max active jobs); check before submitting, if the command is available: `flux account view-user $USER` (look for max_active_jobs / max_running_jobs). ~133 new + ~24 queued = ~160 active jobs.

### 8.7 UPDATE 2026-12-22 (later): holiday block cut back by the user
The user cancelled the TAIL of every sub-chain. Each of the 12 parts now has 1 running + 4 pending links. The user resubmits later in batches with the Sec. 8.6 lines (smaller counts, DISC_TPT 2900 / 1700).

Estimated remaining configs per part AFTER these 5 links:
- Assumed coverage: the running link + 1 pending at the old DISC_TPT (4 / 8 cfgs) and 3 pending at the new one (5 / 9). That is 23 cfgs for m0.1, 43 for m0.4.
- Link-1 split inferred from the 12-22 totals.

| part | left now | after the 5 links | further links (no margin) |
|---|---|---|---|
| m0.1 hit0 p1 / p2 / p3 | 52 / 52 / 53 | ~29 / 29 / 30 | 6 / 6 / 6 |
| m0.1 hit1 p1 / p2 / p3 | 49 / 48 / 48 | ~26 / 25 / 25 | 6 / 5 / 5 |
| m0.4 hit0 p1 / p2 / p3 | 112 / 110 / 115 | ~69 / 67 / 72 | 8 / 8 / 8 |
| m0.4 hit1 p1 / p2 / p3 | 65 / 64 / 64 | ~22 / 21 / 21 | 3 / 3 / 3 |

For each next batch, use the real numbers: per part, links = ceil((in-range - done) / rate) + 1-2 spare, rate 5 (m0.1) / 9 (m0.4), with done / in-range from `bash check_m5_subchains_claude.sh`. Subtract the links still pending for that part.

### 8.8 Automatic top-up (2026-12-23, user GO): `topup_m5_subchains_claude.sh`
```
cd /usr/workspace/lsd/matsumoto5/su4_32c/Grid/scripts
bash topup_m5_subchains_claude.sh                          # DRY RUN: table only
GO=1 bash topup_m5_subchains_claude.sh                     # submit what each part needs
ONLYPART=m0.4_hit1_p2 GO=1 bash topup_m5_subchains_claude.sh   # one part
SPARE=1 MAXNEW=3 (defaults)                                # knobs
```
- Per part it prints `done/inrange left pending need action`:
  - done = configs with all 10 traces;
  - pending = active jobs of the part's exact name;
  - need = ceil(left / rate) + SPARE - pending, clipped to [0, MAXNEW], with rate 5 (m0.1) / 9 (m0.4); DONE parts get 0.
- With GO=1 it calls the existing launchers (NODES=4, WALL=240m, DISC_TPT 2900 / 1700, the part's range). The new links chain behind each part's tail; the guard applies.
- No cancels, no rm. Log: `topup_m5_subchains_claude.log` (appended).
- Run it after each `check_m5_subchains_claude.sh` (it does not check trace sizes; the check script does). Rerunning with nothing new done adds nothing as long as the pending links cover the need.
- 2026-12-23 (user: short chains, step by step): `MAXPENDING` (default 2) caps the TOTAL pending + running links per part.
  - need = min(ceil(left / rate) + SPARE - pending, MAXPENDING - pending, MAXNEW), floored at 0.
  - The table has a `maxpnd` column.
  - Rerun the script after links finish to step each part forward; it never queues more than 2 per part.
