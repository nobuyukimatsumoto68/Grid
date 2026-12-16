#!/bin/bash
# archive_m5wrong_tuo_claude.sh
# Plan: Grid/scripts/meson_m5_per_ensemble_impl_plan_claude.md, chunk 0 (user decision 2026-12-15).
# ARCHIVES on tuo every 24c m0.1 (b10p865) / m0.4 (b11p045) meson output measured with the WRONG valence M5 = 1.5
# (sea M5 = 1.8): the whole obs dirs obs_nc4nf1_2448_<ens>[_hitN] (disc traces hit0/hitN, mesons_conn h5, defl
# eval/evec checkpoints, job logs, anything else in them) are moved to
#   <parent>/archive_M5wrong/<dir>_archive_M5wrong
# (same filesystem, mv -n, nothing deleted). A DEDICATED archive_M5wrong/ dir, not siblings, so no
# obs_nc4nf1_2448_b*_m* glob or loop ever matches the archived dirs (2026-12-15). LMA dirs lma_nc4nf1_2448_<ens>*
# are handled the same way if any exist (none expected).
# A target that already exists is NOT touched -> reported, the source stays.
# Counts (traces / g5 traces / conn h5 / eval+evec / all files) are printed before and after.
# Usage on a tuo login node (after git pull):
#   bash archive_m5wrong_tuo_claude.sh            # DRY RUN: list only
#   GO=1 bash archive_m5wrong_tuo_claude.sh       # do the moves
# Log -> archive_m5wrong_tuo_claude.log (next to this script). NO rm. Make sure no m0.1/m0.4 meson job is running.

set -u

GO=${GO:-0}
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG=${SCRIPTDIR}/archive_m5wrong_tuo_claude.log
BASE=/p/lustre5/matsumoto5/obs_nc4nf1_2448
LMABASE=/p/lustre5/matsumoto5
ENSEMBLES="b10p865_m0p1000 b11p045_m0p4000"
SFX=_archive_M5wrong
ADIR_NAME=archive_M5wrong

count_dir() {
    local d=$1
    local ntr
    local ng5
    local ncon
    local nev
    local nall
    ntr=$(find "${d}" -maxdepth 1 -name 'traces.*.*' | wc -l)
    ng5=$(find "${d}" -maxdepth 1 -name 'traces.g5.*' | wc -l)
    ncon=$(find "${d}" -maxdepth 1 -name 'mesons_conn.*.h5' | wc -l)
    nev=$(find "${d}" -maxdepth 2 \( -name 'eval*' -o -name 'evec*' \) | wc -l)
    nall=$(find "${d}" -type f | wc -l)
    printf "  %-74s traces %6s  g5 %5s  conn %5s  eval/evec %5s  files %6s\n" "${d}" "${ntr}" "${ng5}" "${ncon}" "${nev}" "${nall}"
}

target_of() {
    local d=$1
    echo "$(dirname "${d}")/${ADIR_NAME}/$(basename "${d}")${SFX}"
}

{
  echo "############ archive_m5wrong_tuo_claude.sh  $(date)  GO=${GO} ############"
  echo "==== running/queued jobs (check none uses m0.1/m0.4 obs dirs) ===="
  flux jobs 2>/dev/null | head -30

  SRCS=""
  for ens in ${ENSEMBLES}; do
      for d in ${BASE}/obs_nc4nf1_2448_${ens} ${BASE}/obs_nc4nf1_2448_${ens}_hit[0-9] ${LMABASE}/lma_nc4nf1_2448_${ens} ${LMABASE}/lma_nc4nf1_2448_${ens}_hit[0-9]; do
          [ -d "${d}" ] && SRCS="${SRCS} ${d}"
      done
  done

  echo "==== BEFORE ===="
  for d in ${SRCS}; do
      count_dir "${d}"
  done
  for d in ${BASE}/${ADIR_NAME}/* ${LMABASE}/${ADIR_NAME}/*; do
      [ -d "${d}" ] && echo "  (existing archive) ${d}"
  done

  echo "==== MOVE (mv -n) ===="
  for d in ${SRCS}; do
      tgt=$(target_of "${d}")
      if [ -e "${tgt}" ]; then
          echo "  SKIP: target exists, ${d} left in place: ${tgt}"
          continue
      fi
      if [ "${GO}" = "1" ]; then
          mkdir -p "$(dirname "${tgt}")"
          if mv -n "${d}" "${tgt}"; then
              echo "  moved ${d} -> ${tgt}"
          else
              echo "  FAILED: mv ${d}"
          fi
      else
          echo "  [dry] mkdir -p $(dirname "${tgt}") ; mv -n ${d} ${tgt}"
      fi
  done

  echo "==== AFTER ===="
  for d in ${SRCS}; do
      if [ -d "${d}" ]; then
          echo "  source still present:"
          count_dir "${d}"
      fi
      tgt=$(target_of "${d}")
      if [ -d "${tgt}" ]; then
          count_dir "${tgt}"
      fi
  done
  echo "############ end $(date) ############"
} 2>&1 | tee -a ${LOG}
