#!/usr/bin/env bash
# =============================================================================
# _claude -- Stage A (Ls scan by m_res) + Nt check: submit HMC/run_bench_s2xr_claude.sbatch runs to LQ2 opp.
# Plan: HMC/S2xR_MobiusRHMC_bench_impl_plan_claude.md (C3).
#
# Usage:  bash HMC/submit_stageA_claude.sh                 dry run: print the sbatch lines (default)
#         bash HMC/submit_stageA_claude.sh --apply         submit all runs whose coupling file exists
#         bash HMC/submit_stageA_claude.sh --apply A1 A2   submit only these tags
# Coupling files: COEFF_PATTERN with {L} and {G} (g^2 a_s) placeholders, e.g.
#   COEFF_PATTERN='/lustre2/qed3/nmatsum/S2xR_coeff/coeff_L{L}_g2as{G}.h5' bash HMC/submit_stageA_claude.sh
# Runs with a missing file are skipped with a message. Logs: /lustre2/qed3/nmatsum/typeB_bench/logs/
#
# Fixed for Stage A (NM 2026-12-15): massless, b = c = 0.5, M5 = 1.2 (driver defaults), 1 GPU.
# X rows (NM 2026-12-15, "as-is first"): the existing benchmark file, used as it is: L=8, g^2 a_s = 0.5
#   (gsqR 4), a_t/R = 0.2 (a_t/a_s = 1.6), naive geometry, variant rescaled_a (NM's choice). Their 8th field is
#   the file itself; the A/N rows (target g^2 a_s, a_t = R/L) need regenerated files via COEFF_PATTERN.
# R1 (2026-12-16): C3b RHMC smoke test on the as-is file (Nf'=1, Ls=8, 1 warm + 2 timed trajectories).
# =============================================================================
set -u
SRC=/project/qed3/Grid
SB=$SRC/HMC/run_bench_s2xr_claude.sbatch
LOGDIR=/lustre2/qed3/nmatsum/typeB_bench/logs
ASIS_L8=/lustre2/qed3/nmatsum/S2xR_coeff/s2xr_coeffs_gsqR4.000000_L8_atbare0.200000_naive_rescaled_a.h5
DEFAULT_PATTERN='/lustre2/qed3/nmatsum/S2xR_coeff/coeff_L{L}_g2as{G}.h5'   # quoted: a } inside ${..:-..} would end it
COEFF_PATTERN=${COEFF_PATTERN:-$DEFAULT_PATTERN}

APPLY=0
TAGS=()
for a in "$@"; do
  if [ "$a" = "--apply" ]; then APPLY=1; else TAGS+=("$a"); fi
done

# tag | L | Nt | g2as | mode | wall | driver args | [coupling file, overrides COEFF_PATTERN]
RUNS=(
  "X1|8|32|0.5|setup|00:15:00|--Ls-list 8.12.16.24|$ASIS_L8"
  "X2|8|32|0.5|mres|01:00:00|--Ls-list 8.12.16.24 --nquench 50 --nmeas 3 --nsep 10|$ASIS_L8"
  "R1|8|32|0.5|rhmc|01:00:00|--Ls-list 8 --Nfp 1 --nquench 20 --nwarm 1 --ntraj 2 --nsteps 12|$ASIS_L8"
  "A1|8|32|0.4|setup|00:15:00|--Ls-list 8.12.16.24"
  "A2|8|32|0.4|mres|01:00:00|--Ls-list 8.12.16.24 --nquench 50 --nmeas 3 --nsep 10"
  "A3|8|32|0.1|mres|01:00:00|--Ls-list 8.12.16.24 --nquench 50 --nmeas 3 --nsep 10"
  "A4|16|64|0.4|setup|00:20:00|--Ls-list 8.16"
  "A5|16|64|0.4|mres|02:00:00|--Ls-list 8.12.16 --nquench 50 --nmeas 2 --nsep 10"
  "A6|16|64|0.1|mres|02:00:00|--Ls-list 8.12.16 --nquench 50 --nmeas 2 --nsep 10"
  "N1|16|256|0.4|setup|00:30:00|--Ls-list 8.16"
  "N2|16|256|0.4|mres|04:00:00|--Ls-list 8.16 --nquench 50 --nmeas 1"
)

want() {
  [ ${#TAGS[@]} -eq 0 ] && return 0
  for t in "${TAGS[@]}"; do [ "$t" = "$1" ] && return 0; done
  return 1
}

[ $APPLY = 1 ] && mkdir -p "$LOGDIR"
echo "== Stage A submit  $(date)  apply=$APPLY  pattern=$COEFF_PATTERN"
for r in "${RUNS[@]}"; do
  IFS='|' read -r TAG L NT G MODE WALL ARGS FILE <<< "$r"
  want "$TAG" || continue
  if [ -n "$FILE" ]; then
    COEFF=$FILE
  else
    COEFF=${COEFF_PATTERN//\{L\}/$L}
    COEFF=${COEFF//\{G\}/$G}
  fi
  if [ ! -f "$COEFF" ]; then
    echo "SKIP $TAG: no coupling file $COEFF"
    continue
  fi
  CMD=(sbatch --ntasks=1 --gres=gpu:1 -t "$WALL" -J "s2xr_${TAG}_L${L}_Nt${NT}_g${G}_${MODE}"
       "--export=ALL,COEFF=$COEFF,GRIDDIM=$L.$L.$NT.10,MPI=1.1.1.1,MODE=$MODE,ARGS=$ARGS" "$SB")
  if [ $APPLY = 1 ]; then
    echo "SUBMIT $TAG: $("${CMD[@]}")"
  else
    echo "DRY $TAG: ${CMD[*]}"
  fi
done
