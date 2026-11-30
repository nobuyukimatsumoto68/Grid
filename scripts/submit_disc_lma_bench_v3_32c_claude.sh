#!/bin/bash
#FLUX: -t 300m
#FLUX: --output=lmabench32_{{id}}
#FLUX: -q pbatch
#FLUX: -N 16
#FLUX: -n 64
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_disc_lma_bench_v3_32c_claude.sh
# 32c LMA BENEFIT bench at the user's node cap (16 nodes; plan Grid/examples/disc_lma_32c_bench_impl_plan_claude.md,
# chunk 2). Runs disc_lma_estimator_bench_v3_claude on the LATEST light config (traj 400, the eigref config):
#   ONE eigensolve with NSTOP=100 (also tests whether NEV 100 fits 16 nodes), nested NEV_LIST 10,20,40,60,100;
#   NSRC noise samples on BENCH_T slices 0,16,32,48 (both eo) -> variance plain vs LMA(N) per gamma/slice;
#   LMA-by-subtraction from one plain (double CG, tol 1e-8) solve per source; speed probe plain vs projected per N.
# REQUIRED env: MASS=0.01|0.05. Optional: MPIGRID (default 2.2.4.4 = 64 ranks, local 16.16.8.16), NSRC (default 8),
#   NEV_LIST, BENCH_T, NSTOP (default 100). No production obs dir is touched (the bench writes no traces).
# Estimate per mass: eigensolve ~600 s + 64 plain groups x ~150 s + low parts + speed probe ~900 s ~ 3 h (wall 5 h).
# Build first: bash build_lma_bench_v3_32c_claude.sh. Submit yourself (Claude does not submit), e.g.
#   MASS=0.01 flux batch submit_disc_lma_bench_v3_32c_claude.sh
#   MASS=0.05 flux batch submit_disc_lma_bench_v3_32c_claude.sh
# Then: grep -E "EIG |knobs|RESULT VARSUM|RESULT SPEED|RESULT PLAINWALL|CONVERGED|ERROR|assert|hipError|out of memory|CpuPtr" lmabench32_<id>

set -u

if [ -z "${MASS:-}" ]; then
    echo "ERROR: MASS must be set (0.01 or 0.05)" >&2
    exit 1
fi

Lattice="32.32.32.64"
MpiGrid=${MPIGRID:-2.2.4.4}
NODES=16

date; hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
source ${ROOT}/env.sh
APP=${ROOT}/Grid/examples/bin/disc_lma_estimator_bench_v3_claude

case "${MASS}" in
    0.01) beta=10.8 ; betastr=10p800 ; massstr=0p0100 ;;
    0.05) beta=10.84 ; betastr=10p840 ; massstr=0p0500 ;;
    *) echo "ERROR: MASS must be 0.01 or 0.05" >&2 ; exit 1 ;;
esac
LATDIR=/p/lustre5/matsumoto5/32_64_${MASS}/beta${beta}m${MASS}
CONFIG=${CONFIG:-$(ls ${LATDIR}/ckpoint_lat.* 2>/dev/null | sort -V | tail -n1)}
EIGREF=${EIGREF:-${ROOT}/eigref_3264_b${betastr}_m${massstr}_nev100.h5}

# eigensolve knobs = the LMA production settings (Cheby+RR reading the eigref)
export EIG_METHOD=1
export EIG_PREC=1
export RR_REFINE=1
export NSTOP=${NSTOP:-100}
export NK=$(( NSTOP * 14 / 10 ))
export NM=$(( NSTOP * 24 / 10 ))
export NEV=${NSTOP}
export ERESID=1e-4
export MAXITER=500
export CHEB_LO_AUTO=1
export CHEB_LO_FAC=1.5
export CHEB_HI_FAC=1.1
export CHEB_ATOP=8
# bench knobs
export NEV_LIST=${NEV_LIST:-10,20,40,60,100}
export BENCH_T=${BENCH_T:-0,16,32,48}
export NSRC=${NSRC:-8}
export SPEED_GROUPS=${SPEED_GROUPS:-1}

if [ ! -x "${APP}" ]; then
    echo "ERROR: bench binary not found: ${APP} -- run build_lma_bench_v3_32c_claude.sh first" >&2
    exit 1
fi
if [ ! -f "${EIGREF}" ]; then
    echo "ERROR: eigref not found: ${EIGREF}" >&2
    exit 1
fi
if [ -z "${CONFIG}" ] || [ ! -f "${CONFIG}" ]; then
    echo "ERROR: config not found in ${LATDIR}" >&2
    exit 1
fi

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"
PARAMS=" --grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"

echo "--start " $(date) $(date +%s)
echo "config = ${CONFIG}"
echo "eigref = ${EIGREF}"
echo "knobs: NODES=${NODES} MPIGRID=${MpiGrid} NSTOP=${NSTOP} NK=${NK} NM=${NM} NEV_LIST=${NEV_LIST} BENCH_T=${BENCH_T} NSRC=${NSRC}"

flux run -N ${NODES} --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1 \
    ${APP} --config ${CONFIG} --mass ${MASS} --eigref ${EIGREF} ${PARAMS}

echo "--end " $(date) $(date +%s)
