#!/bin/bash
# topup_m5_subchains_claude.sh
# TOP-UP for the 24c m0.1 / m0.4 valence-M5-1.8 disc sub-chains (plan meson_m5_per_ensemble_impl_plan_claude.md,
# chunk 6; commands meson_m5_submit_commands_claude.md Sec. 8). User GO 2026-12-23.
# Per part (12 = {m0.1, m0.4} x {hit0, hit1} x p1..p3):
#   done    = configs in [CONF_MIN, CONF_MAX) (stride 20) with ALL 10 traces.<g>.<conf> present (the binary's own
#             "done" rule, disc_multipleGamma_binary_mixedprec_claude.cc:329-339)
#   left    = in-range - done
#   pending = active (pending or running) flux jobs named exactly discmp[_hit1]_<ens>_M5p1800_p<k>
#   need    = ceil(left / rate) + SPARE - pending, clipped to [0, MAXNEW]; 0 if left = 0
#   2026-12-23 (user: chains must stay SHORT, step-by-step): additionally need <= MAXPENDING - pending, i.e. the TOTAL
#   pending+running links per part never exceeds MAXPENDING (default 2). Rerun after links finish to step forward.
#             rate = cfgs per 4 h 4-node link: 5 (m0.1, DISC_TPT 2900) / 9 (m0.4, DISC_TPT 1700)
# A running link counts as pending but its configs are not yet done -> need is slightly conservative (SPARE covers).
# Submits ONLY through the existing launchers (run_disc_mixedprec_tuo_claude.sh / run_disc_hit_mixedprec_tuo_claude.sh,
# NODES=4 WALL=240m, the part's CONF_MIN/CONF_MAX), so each new link chains (afterany) behind the part's tail and the
# PART/full-range guard applies. No cancels, no rm.
# Usage (tuo login node, from anywhere; the script cd's to its own dir for the launchers):
#   bash topup_m5_subchains_claude.sh                          # DRY RUN: table only
#   GO=1 bash topup_m5_subchains_claude.sh                     # submit
#   ONLYPART=m0.4_hit1_p2 bash topup_m5_subchains_claude.sh    # one part (names as in the table)
#   knobs: SPARE (default 1), MAXPENDING (default 2), MAXNEW (default 3), OBS (default /p/lustre5/matsumoto5/obs_nc4nf1_2448)
# Log -> topup_m5_subchains_claude.log next to this script (appended).

set -u

GO=${GO:-0}
SPARE=${SPARE:-1}
MAXNEW=${MAXNEW:-3}
MAXPENDING=${MAXPENDING:-2}
ONLYPART=${ONLYPART:-}
OBS=${OBS:-/p/lustre5/matsumoto5/obs_nc4nf1_2448}
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG=${SCRIPTDIR}/topup_m5_subchains_claude.log
NGAM=10

# part name | launcher | ONLY | obs dir | k | CONF_MIN | CONF_MAX (excl.) | rate | DISC_TPT | job base name
# (ranges = meson_m5_submit_commands_claude.md Sec. 8.2 = check_m5_subchains_claude.sh)
PARTS="
m0.1_hit0_p1 run_disc_mixedprec_tuo_claude.sh 0 obs_nc4nf1_2448_b10p865_m0p1000_M5p1800 1 1000 2341 5 2900 discmp_10p865_0p1000_M5p1800
m0.1_hit0_p2 run_disc_mixedprec_tuo_claude.sh 0 obs_nc4nf1_2448_b10p865_m0p1000_M5p1800 2 2360 3461 5 2900 discmp_10p865_0p1000_M5p1800
m0.1_hit0_p3 run_disc_mixedprec_tuo_claude.sh 0 obs_nc4nf1_2448_b10p865_m0p1000_M5p1800 3 3480 4581 5 2900 discmp_10p865_0p1000_M5p1800
m0.4_hit0_p1 run_disc_mixedprec_tuo_claude.sh 2 obs_nc4nf1_2448_b11p045_m0p4000_M5p1800 1 1000 3881 9 1700 discmp_11p045_0p4000_M5p1800
m0.4_hit0_p2 run_disc_mixedprec_tuo_claude.sh 2 obs_nc4nf1_2448_b11p045_m0p4000_M5p1800 2 3900 6281 9 1700 discmp_11p045_0p4000_M5p1800
m0.4_hit0_p3 run_disc_mixedprec_tuo_claude.sh 2 obs_nc4nf1_2448_b11p045_m0p4000_M5p1800 3 6300 8681 9 1700 discmp_11p045_0p4000_M5p1800
m0.1_hit1_p1 run_disc_hit_mixedprec_tuo_claude.sh 0 obs_nc4nf1_2448_b10p865_m0p1000_M5p1800_hit1 1 1000 2281 5 2900 discmp_hit1_10p865_0p1000_M5p1800
m0.1_hit1_p2 run_disc_hit_mixedprec_tuo_claude.sh 0 obs_nc4nf1_2448_b10p865_m0p1000_M5p1800_hit1 2 2300 3321 5 2900 discmp_hit1_10p865_0p1000_M5p1800
m0.1_hit1_p3 run_disc_hit_mixedprec_tuo_claude.sh 0 obs_nc4nf1_2448_b10p865_m0p1000_M5p1800_hit1 3 3340 4361 5 2900 discmp_hit1_10p865_0p1000_M5p1800
m0.4_hit1_p1 run_disc_hit_mixedprec_tuo_claude.sh 3 obs_nc4nf1_2448_b11p045_m0p4000_M5p1800_hit1 1 1000 2921 9 1700 discmp_hit1_11p045_0p4000_M5p1800
m0.4_hit1_p2 run_disc_hit_mixedprec_tuo_claude.sh 3 obs_nc4nf1_2448_b11p045_m0p4000_M5p1800_hit1 2 2940 4381 9 1700 discmp_hit1_11p045_0p4000_M5p1800
m0.4_hit1_p3 run_disc_hit_mixedprec_tuo_claude.sh 3 obs_nc4nf1_2448_b11p045_m0p4000_M5p1800_hit1 3 4400 5821 9 1700 discmp_hit1_11p045_0p4000_M5p1800
"

count_done() {
    # configs in [cmin, cmax) stride 20 with all NGAM traces present
    local dir=$1
    local cmin=$2
    local cmax=$3
    local c=${cmin}
    local n=0
    local files
    while [ ${c} -lt ${cmax} ]; do
        files=( ${dir}/traces.*.${c} )
        if [ -e "${files[0]}" ] && [ ${#files[@]} -ge ${NGAM} ]; then
            n=$(( n + 1 ))
        fi
        c=$(( c + 20 ))
    done
    echo ${n}
}

{
  echo "############ topup_m5_subchains_claude.sh  $(date)  GO=${GO} SPARE=${SPARE} MAXPENDING=${MAXPENDING} MAXNEW=${MAXNEW} ONLYPART=${ONLYPART:-all} ############"
  ACTIVE=$(flux jobs --filter=pending,running --no-header --format='{name}' 2>/dev/null)
  printf "  %-14s %13s %5s %8s %6s %5s %7s\n" part done/inrange left pending maxpnd need action
  total=0
  SUBMIT=""
  while read -r name launcher only dir k cmin cmax rate tpt jbase; do
      [ -z "${name}" ] && continue
      if [ -n "${ONLYPART}" ] && [ "${ONLYPART}" != "${name}" ]; then
          continue
      fi
      inrange=$(( (cmax - cmin + 19) / 20 ))
      done_n=$(count_done "${OBS}/${dir}" ${cmin} ${cmax})
      left=$(( inrange - done_n ))
      jobname="${jbase}_p${k}"
      pending=$(echo "${ACTIVE}" | grep -cx "${jobname}")
      need=0
      if [ ${left} -gt 0 ]; then
          need=$(( (left + rate - 1) / rate + SPARE - pending ))
      fi
      if [ ${need} -lt 0 ]; then
          need=0
      fi
      if [ ${need} -gt ${MAXNEW} ]; then
          need=${MAXNEW}
      fi
      # total pending per part <= MAXPENDING (short chains)
      if [ ${need} -gt $(( MAXPENDING - pending )) ]; then
          need=$(( MAXPENDING - pending ))
      fi
      if [ ${need} -lt 0 ]; then
          need=0
      fi
      action="none"
      if [ ${left} -eq 0 ]; then
          action="DONE"
      elif [ ${need} -gt 0 ]; then
          action="+${need}"
      fi
      printf "  %-14s %6s/%-6s %5s %8s %6s %5s %7s\n" "${name}" "${done_n}" "${inrange}" "${left}" "${pending}" "${MAXPENDING}" "${need}" "${action}"
      total=$(( total + need ))
      if [ ${need} -gt 0 ]; then
          SUBMIT="${SUBMIT}${name} ${launcher} ${only} ${k} ${cmin} ${cmax} ${tpt} ${need}
"
      fi
  done <<< "${PARTS}"
  echo "  total new links: ${total}"

  if [ "${GO}" != "1" ]; then
      echo "  DRY RUN: nothing submitted (GO=1 to submit)"
  else
      cd "${SCRIPTDIR}" || exit 1
      while read -r name launcher only k cmin cmax tpt need; do
          [ -z "${name}" ] && continue
          for((i=1;i<=need;i++)); do
              echo "  ---- ${name} link ${i}/${need}"
              # stdin from /dev/null: the launcher (or flux) must not consume the rest of this loop's input
              ONLY=${only} NODES=4 WALL=240m DISC_TPT_SECONDS=${tpt} PART=${k} CONF_MIN=${cmin} CONF_MAX=${cmax} bash ${launcher} < /dev/null
          done
      done <<< "${SUBMIT}"
      echo "  submitted: $(echo "${SUBMIT}" | awk 'NF{s+=$8} END{print s+0}') links (check the 'submitting' / GUARD lines above)"
  fi
  echo "############ end $(date) ############"
} 2>&1 | tee -a "${LOG}"
