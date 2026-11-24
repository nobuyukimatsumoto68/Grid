#!/bin/bash
# submit_disc_mixedprec_32c_tuolumne_claude.sh
# FLUX batch launcher for the MIXED-PRECISION disc binary on 32^3x64 (32c copy of
# submit_disc_mixedprec_tuolumne_claude.sh; only Lattice and the blocker bootstrap changed; plan
# meson_32c_impl_plan_claude.md). Driver run_disc_mixedprec_32c_tuo_claude.sh passes mass/beta/latdir/obsdir/DISC_HIT
# via env. USER submits.
#FLUX: -t 480m
#FLUX: --output=disc32_mp_{{id}}
#FLUX: -q pbatch
#FLUX: -N 8
#FLUX: -n 32
#FLUX: -g 1
#FLUX: --exclusive

# Lattice="24.24.24.48"
Lattice="32.32.32.64"
# MpiGrid="2.2.2.4"          # 8 nodes x 4 GPUs = 32 ranks, local volume 16^4
NODES=${NODES:-8}             # set by the driver (flux batch -N overrides the #FLUX -N 8 default)
MpiGrid=${MPIGRID:-2.2.2.4}

date; hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off

source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
APP="${builddir}/examples/disc_multipleGamma_binary_mixedprec_claude"

export INNER_TOL=1e-4    # mixed-prec inner single-CG tol (outer stays 1e-8), as 24c

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"
APPPARAMS="--mass ${mass} --beta ${beta} --dir ${latdir} --obsdir ${obsdir}"
PARAMS=" --grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"

echo "--start " $(date) $(date +%s)
echo "latdir=${latdir} obsdir=${obsdir} DISC_HIT=${DISC_HIT:-0}"

# graceful wall blocker (same scheme as 24c); bootstrap per-config estimate scaled from 24c (x4.2)
BLOCKER_OVERHEAD=${BLOCKER_OVERHEAD:-300}
# export DISC_TPT_SECONDS=${DISC_TPT_SECONDS:-1200}
export DISC_TPT_SECONDS=${DISC_TPT_SECONDS:-9000}
TIMELEFT=$(flux job timeleft 2>/dev/null)
case "${TIMELEFT}" in ''|*[!0-9.]*) TIMELEFT=0 ;; esac
TIMELEFT=${TIMELEFT%.*}
if [ "${TIMELEFT}" -gt 0 ]; then
    export DISC_DEADLINE_EPOCH=$(( $(date +%s) + TIMELEFT - BLOCKER_OVERHEAD ))
    echo "blocker: timeleft=${TIMELEFT}s -> DISC_DEADLINE_EPOCH=${DISC_DEADLINE_EPOCH}"
fi

flux run -N ${NODES} --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1 \
    $APP $APPPARAMS $PARAMS

echo "--end " $(date) $(date +%s)
