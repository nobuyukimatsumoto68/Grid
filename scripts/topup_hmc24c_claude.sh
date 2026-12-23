#!/bin/bash
#
# topup_hmc24c_claude.sh  (tuolumne login node, from su4_32c/Grid/scripts; user GO 2026-12-23)
# Top up the 24c HMC continuation chains (run_prod24c_claude.sh; plan Grid/scripts/hmc_24c_retune_impl_plan_claude.md
# Sec. 7) with ONLY the links still needed. Per stream:
#   latest   = highest <cfg>_lat.<traj> in the stream dir
#   pending  = flux jobs (pending + running) named hmc24_<betastr>_<massstr> (the running one counts as a full link)
#   per_link = trajectories one link runs, mirroring the blocker of submit_hmc_prod24c_tuolumne_claude.sh:
#              floor((WALL_SECONDS - 400) / TPT), rounded DOWN to saveInterval
#   need     = ceil((target - latest) / per_link) - pending + MARGIN, floored at 0; 0 if latest >= target
#   to_queue = min(need, MAXPENDING - pending, MAXNEW), floored at 0   (2026-12-23 user: short chains, step by step;
#              MAXPENDING caps the TOTAL pending + running links per stream, default 3)
# then calls run_prod24c_claude.sh need times per stream (each call queues one link behind the pending same-name jobs).
# Re-running is safe: links queued earlier count as pending. Never cancels jobs, never deletes files.
#
# Usage:
#   bash topup_hmc24c_claude.sh                 # DRY RUN (default): table only
#   DRYRUN=0 bash topup_hmc24c_claude.sh        # queue the links
#   M01_5H=1 ...                                # m0.1 links with WALL=300m / WALL_SECONDS=18000 (60 traj per link)
#   MAXPENDING=3 MARGIN=2 MAXNEW=10 ONLY_STREAMS="0 1 2"   # defaults; MAXPENDING = max pending + running links per
#                                                          # stream after this call; ONLY_STREAMS selects by index
# Test hooks: TOPDIR (stream top dir), RUN_PROD (driver path), FLUX (flux command).

set -u

DRYRUN=${DRYRUN:-1}
MARGIN=${MARGIN:-2}
MAXNEW=${MAXNEW:-10}         # secondary cap per call
MAXPENDING=${MAXPENDING:-3}  # primary cap: total pending + running links per stream (user 2026-12-23)
M01_5H=${M01_5H:-0}
ONLY_STREAMS=${ONLY_STREAMS:-"0 1 2"}
TOPDIR=${TOPDIR:-/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont}
RUN_PROD=${RUN_PROD:-./run_prod24c_claude.sh}
FLUX=${FLUX:-flux}
OVERHEAD_SECONDS=400

# index-aligned with run_prod24c_claude.sh (ONLY=0/1/2)
betastrs=(10p800 10p840 10p865)
massstrs=(0p0100 0p0500 0p1000)
targets=(1516    4272   8300)
saveints=(2      4      20)
tpts=(650        240    265)

if [ ! -f "${RUN_PROD}" ]; then
    echo "ERROR: ${RUN_PROD} not found (run from su4_32c/Grid/scripts)" >&2
    exit 1
fi

echo "[$(date +%T)] querying ${FLUX} jobs (may be slow) ..."
jobnames=$(${FLUX} jobs --filter=pending,running --no-header --format="{name}" 2>/dev/null)

printf "%-34s %7s %7s %8s %10s %9s %6s %8s\n" "stream" "latest" "target" "pending" "maxpending" "per_link" "need" "to_queue"
plan=""
for j in ${ONLY_STREAMS}; do
    cfg=conf_nc4nf1_2448_b${betastrs[$j]}_m${massstrs[$j]}
    jobname=hmc24_${betastrs[$j]}_${massstrs[$j]}
    target=${targets[$j]}
    saveint=${saveints[$j]}
    tpt=${tpts[$j]}
    wall_s=14400
    wallenv=""
    if [ "${j}" = "2" ] && [ "${M01_5H}" = "1" ]; then
        wall_s=18000
        wallenv="WALL=300m WALL_SECONDS=18000"
    fi
    latest=$(ls ${TOPDIR}/${cfg}/${cfg}_lat.* 2>/dev/null | sed 's/.*\.//' | grep -E '^[0-9]+$' | sort -n | tail -n1)
    if [ -z "${latest}" ]; then
        echo "WARNING: no checkpoint in ${TOPDIR}/${cfg}; skipping" >&2
        continue
    fi
    pending=$(printf "%s\n" "${jobnames}" | grep -cx "${jobname}")
    per_link=$(( (wall_s - OVERHEAD_SECONDS) / tpt ))
    per_link=$(( (per_link / saveint) * saveint ))
    if [ "${per_link}" -le 0 ]; then
        echo "ERROR: per_link = 0 for ${cfg} (TPT ${tpt}, wall ${wall_s}, saveInterval ${saveint})" >&2
        continue
    fi
    if [ "${latest}" -ge "${target}" ]; then
        need=0
    else
        links=$(( (target - latest + per_link - 1) / per_link ))
        need=$(( links - pending + MARGIN ))
    fi
    [ "${need}" -lt 0 ] && need=0
    toq=${need}
    room=$(( MAXPENDING - pending ))
    [ "${toq}" -gt "${room}" ] && toq=${room}
    [ "${toq}" -gt "${MAXNEW}" ] && toq=${MAXNEW}
    [ "${toq}" -lt 0 ] && toq=0
    printf "%-34s %7d %7d %8d %10d %9d %6d %8d %s\n" "${cfg}" "${latest}" "${target}" "${pending}" "${MAXPENDING}" "${per_link}" "${need}" "${toq}" "${wallenv}"
    plan="${plan} ${j}:${toq}"
done

if [ "${DRYRUN}" = "1" ]; then
    echo "DRY RUN: nothing queued (DRYRUN=0 to queue; MAXPENDING=${MAXPENDING} MARGIN=${MARGIN} MAXNEW=${MAXNEW} M01_5H=${M01_5H})"
    exit 0
fi

for item in ${plan}; do
    j=${item%%:*}
    n=${item##*:}
    tpt=${tpts[$j]}
    for((i=1;i<=n;i++)); do
        echo "[$(date +%T)] stream ${j}: queueing link ${i}/${n} (TPT_OVERRIDE=${tpt})"
        if [ "${j}" = "2" ] && [ "${M01_5H}" = "1" ]; then
            WALL=300m WALL_SECONDS=18000 TPT_OVERRIDE=${tpt} ONLY=${j} bash ${RUN_PROD}
        else
            TPT_OVERRIDE=${tpt} ONLY=${j} bash ${RUN_PROD}
        fi
    done
done
echo "[$(date +%T)] done"
