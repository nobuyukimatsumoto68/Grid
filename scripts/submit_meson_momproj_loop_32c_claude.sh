#!/bin/bash
#FLUX: -t 240m
#FLUX: --output=meson32_loop_{{id}}
#FLUX: -q pbatch
#FLUX: -N 8
#FLUX: -n 32
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_meson_momproj_loop_32c_claude.sh
# 32c (32^3x64) copy of submit_meson_momproj_loop_claude.sh (only Lattice and the blocker bootstrap changed; plan
# meson_32c_impl_plan_claude.md). Single-flux-run CONN job using the binary's internal config loop (--dir mode):
# self-skips complete mesons_conn.<conf>.h5 and stops before the wall via the in-binary blocker. Driver env: BIN, M5,
# mass, latdir, obsdir (optional STRIDE = multiplier of the native config interval; 1 = every config).

# Lattice="24.24.24.48"
Lattice="32.32.32.64"
# MpiGrid="2.2.2.4"          # 8 nodes x 4 GPUs = 32 ranks, local volume 16^4
NODES=${NODES:-8}             # set by the driver (flux batch -N overrides the #FLUX -N 8 default)
MpiGrid=${MPIGRID:-2.2.2.4}

date

export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
export HDF5_USE_FILE_LOCKING=FALSE

source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
APP=${BIN}

echo "--start " `date` `date +%s`

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem  --shm 2048 --shm-mpi 1"
PARAMS=" --grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"

mkdir -p ${obsdir}

BLOCKER_OVERHEAD=${BLOCKER_OVERHEAD:-180}
# export MESON_TPT_SECONDS=${MESON_TPT_SECONDS:-120}
export MESON_TPT_SECONDS=${MESON_TPT_SECONDS:-400}     # 24c ~20-26 s x 3.2 + generous margin
TIMELEFT=$(flux job timeleft 2>/dev/null)
case "${TIMELEFT}" in
  ''|*[!0-9.]*) TIMELEFT=0 ;;
esac
TIMELEFT=${TIMELEFT%.*}
if [ "${TIMELEFT}" -gt 0 ]; then
    export MESON_DEADLINE_EPOCH=$(( $(date +%s) + TIMELEFT - BLOCKER_OVERHEAD ))
    echo "blocker: timeleft=${TIMELEFT}s -> MESON_DEADLINE_EPOCH=${MESON_DEADLINE_EPOCH} (bootstrap TPT=${MESON_TPT_SECONDS}s)"
fi

STRIDE_ARG=""
[ -n "${STRIDE:-}" ] && STRIDE_ARG="--stride ${STRIDE}"

flux run -N ${NODES} --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1 $APP --dir ${latdir} --obsdir ${obsdir} --mass ${mass} --M5 ${M5} ${STRIDE_ARG} $PARAMS

echo "--end " `date` `date +%s`
