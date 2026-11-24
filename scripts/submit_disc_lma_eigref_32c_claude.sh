#!/bin/bash
#FLUX: -t 240m
#FLUX: --output=lma32_eigref_{{id}}
#FLUX: -q pbatch
#FLUX: -N 32
#FLUX: -n 128
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_disc_lma_eigref_32c_claude.sh
# 32c (32^3x64) copy of submit_disc_lma_eigref_claude.sh (plan meson_32c_impl_plan_claude.md, chunk 2): per-ENSEMBLE
# LMA eigref pre-calc (disc_lma_eigref_v2_claude, unchanged: shift-invert IRL on ONE real config -> eigenvalue
# landscape HDF5 read by the per-config Cheby+RR production binary). Run ONCE per light ensemble, BEFORE the LMA
# timing / production jobs.
# REQUIRED env (user decisions (e) NEV and (g) nodes still open -> no defaults):
#   MASS=0.01|0.05   NEV=<modes>   NODES=<n>   MPIGRID=<a.b.c.d with a*b*c*d = 4*NODES>
# MEMORY: on 24c (8 nodes) NEV=123 crashed on a device-memory threshold (disc_lma_v2_common_claude.h:466-470); 32c
# 5D vectors are 3.2x larger -> keep NEV * 3.2 / NODES <= ~100/8, e.g. NEV=100 -> >= 32 nodes, NEV=300 -> >= ~96.
# Krylov knobs scale with NEV as on 24c (NSTOP = NEV, NK = 1.4 NEV, NM = 2.4 NEV).
# Submit yourself (Claude does not submit), e.g.
#   MASS=0.01 NEV=100 NODES=32 MPIGRID=2.4.4.4 flux batch -N 32 -n 128 submit_disc_lma_eigref_32c_claude.sh

set -u

for v in MASS NEV NODES MPIGRID; do
    if [ -z "${!v:-}" ]; then
        echo "ERROR: ${v} must be set (see the header)" >&2
        exit 1
    fi
done
nprod=1
for x in $(echo ${MPIGRID} | tr '.' ' '); do
    nprod=$(( nprod * x ))
done
if [ ${nprod} -ne $(( 4 * NODES )) ]; then
    echo "ERROR: MPIGRID=${MPIGRID} has ${nprod} ranks but NODES=${NODES} gives $(( 4 * NODES ))" >&2
    exit 1
fi

Lattice="32.32.32.64"
MpiGrid=${MPIGRID}

date
hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
source ${ROOT}/env.sh
builddir=${ROOT}/build
APP=${builddir}/examples/disc_lma_eigref_v2_claude

case "${MASS}" in
    0.01) beta=10.8 ; betastr=10p800 ; massstr=0p0100 ;;
    0.05) beta=10.84 ; betastr=10p840 ; massstr=0p0500 ;;
    *) echo "ERROR: MASS must be 0.01 or 0.05" >&2 ; exit 1 ;;
esac
confdir=/p/lustre5/matsumoto5/32_64_${MASS}/beta${beta}m${MASS}
CONFIG=${CONFIG:-$(ls ${confdir}/ckpoint_lat.* 2>/dev/null | sort -V | tail -n1)}
EIGREF=${EIGREF:-${ROOT}/eigref_3264_b${betastr}_m${massstr}_nev${NEV}.h5}

export EIG_PREC=1
export NSTOP=${NEV}
export NK=$(( NEV * 14 / 10 ))
export NM=$(( NEV * 24 / 10 ))
export ERESID=1e-5
export INV_TOL=1e-5
export INV_MAXIT=50000
export MAXITER=2000

if [ ! -x "${APP}" ]; then
    echo "ERROR: eigref binary not found/executable: ${APP}" >&2
    exit 1
fi
if [ -z "${CONFIG}" ] || [ ! -f "${CONFIG}" ]; then
    echo "ERROR: config not found in ${confdir}" >&2
    exit 1
fi

echo "--start " $(date) $(date +%s)
echo "config = ${CONFIG}"
echo "eigref = ${EIGREF}"
echo "knobs: NODES=${NODES} MPIGRID=${MPIGRID} EIG_PREC=${EIG_PREC} NSTOP=${NSTOP} NK=${NK} NM=${NM} ERESID=${ERESID} INV_TOL=${INV_TOL}"

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"
PARAMS="--grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"

flux run -N ${NODES} --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1 \
    ${APP} --config ${CONFIG} --mass ${MASS} --eigref ${EIGREF} ${PARAMS}

echo "--end " $(date) $(date +%s)
