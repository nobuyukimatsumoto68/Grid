#!/bin/bash
#FLUX: -t 480m
#FLUX: --output=lma32_prod_{{id}}
#FLUX: -q pbatch
#FLUX: -N 32
#FLUX: -n 128
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_disc_lma_prod_32c_claude.sh
# 32c (32^3x64) LMA disc production on the LIGHT ensembles (plan meson_32c_impl_plan_claude.md, chunk 2). Uses the
# CURRENT production binary disc_multipleGamma_binary_lma_v2_claude (unchanged; the 24c cluster scripts in the
# su4_32c ROOT use v2 -- the Grid/scripts submit_disc_lma_prod_claude.sh copy is stale v1). Per config: Cheby+RR
# eigensolve (reads the eigref from submit_disc_lma_eigref_32c_claude.sh) + projected stochastic high part + exact
# low part -> traces.<gam>.<conf>. Every ckpoint_lat in the 32c dir is measured (CONF_MIN/MAX/STRIDE optional);
# done configs are skipped; the wall blocker stops before an overrunning config -> resubmit to continue.
# REQUIRED env (user decisions (e) NEV and (g) nodes still open -> no defaults):
#   MASS=0.01|0.05   NEV=<modes>   NODES=<n>   MPIGRID=<a.b.c.d with a*b*c*d = 4*NODES>
# Optional: DISC_HIT=1 (second hit -> <obsdir>_hit1), TIMING=1 (first config only, DISC_NGROUPS=4 of 128, NO traces
# written, output under timing_32c_claude/ -> the per-config cost: eigensolve + 32 x the 4-group solve time).
# TIMING uses the LATEST config (as the eigref job). 32 nodes: MPIGRID=2.2.4.8 (local 16.16.8.8).
# MEMORY: see submit_disc_lma_eigref_32c_claude.sh (NEV=123 crashed on 24c at 8 nodes; 32c vectors 3.2x larger).
# Submit yourself (Claude does not submit), e.g.
#   MASS=0.01 NEV=100 NODES=32 MPIGRID=2.4.4.4 TIMING=1 flux batch -N 32 -n 128 -t 120m submit_disc_lma_prod_32c_claude.sh
#   MASS=0.01 NEV=100 NODES=32 MPIGRID=2.4.4.4 flux batch -N 32 -n 128 submit_disc_lma_prod_32c_claude.sh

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

date; hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
source ${ROOT}/env.sh
builddir=${ROOT}/build
APP="${builddir}/examples/disc_multipleGamma_binary_lma_v2_claude"

case "${MASS}" in
    0.01) beta=10.8 ; betastr=10p800 ; massstr=0p0100 ;;
    0.05) beta=10.84 ; betastr=10p840 ; massstr=0p0500 ;;
    *) echo "ERROR: MASS must be 0.01 or 0.05" >&2 ; exit 1 ;;
esac
LATDIR=/p/lustre5/matsumoto5/32_64_${MASS}/beta${beta}m${MASS}
OBSDIR=${OBSDIR:-/p/lustre5/matsumoto5/lma_nc4nf1_3264/lma_nc4nf1_3264_b${betastr}_m${massstr}}
EIGREF=${EIGREF:-${ROOT}/eigref_3264_b${betastr}_m${massstr}_nev${NEV}.h5}

TIMING=${TIMING:-0}
if [ "${TIMING}" = "1" ]; then
    # c0=$(ls ${LATDIR} | sed -n 's/^ckpoint_lat\.\([0-9][0-9]*\)$/\1/p' | sort -n | head -1)
    # LATEST config, the same one the eigref job uses (traj 4 is still thermalizing -> different spectrum)
    c0=$(ls ${LATDIR} | sed -n 's/^ckpoint_lat\.\([0-9][0-9]*\)$/\1/p' | sort -n | tail -1)
    export CONF_MIN=${c0}
    export CONF_MAX=$(( c0 + 1 ))
    export DISC_NGROUPS=4
    # the wall blocker must not stop a short timing job before its only config (bootstrap x 1.2 > wall otherwise)
    export DISC_TPT_SECONDS=${DISC_TPT_SECONDS:-300}
    OBSDIR=/p/lustre5/matsumoto5/timing_32c_claude/lma_m${MASS}_nev${NEV}
    echo "TIMING MODE: conf ${c0}, DISC_NGROUPS=4 of 128, no traces written"
fi
mkdir -p ${OBSDIR}

# eigensolve knobs as on 24c, Krylov sizes scaled with NEV (24c: 100/140/240)
export EIG_METHOD=1
export EIG_PREC=1
export RR_REFINE=1
export NSTOP=${NEV}
export NK=$(( NEV * 14 / 10 ))
export NM=$(( NEV * 24 / 10 ))
export ERESID=1e-4
export MAXITER=500
export CHEB_LO_AUTO=1
export CHEB_LO_FAC=1.5
export CHEB_HI_FAC=1.1
export CHEB_ATOP=8
export INNER_TOL=${INNER_TOL:-1e-4}

if [ ! -x "${APP}" ]; then
    echo "ERROR: LMA production binary not found/executable: ${APP}" >&2
    exit 1
fi
if [ ! -f "${EIGREF}" ]; then
    echo "ERROR: eigref not found: '${EIGREF}' -- run submit_disc_lma_eigref_32c_claude.sh first (same MASS, NEV)" >&2
    exit 1
fi

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"
APPPARAMS="--mass ${MASS} --beta ${beta} --dir ${LATDIR} --obsdir ${OBSDIR} --eigref ${EIGREF}"
PARAMS=" --grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"

echo "--start " $(date) $(date +%s)
echo "latdir = ${LATDIR}"
echo "obsdir = ${OBSDIR}  DISC_HIT=${DISC_HIT:-0}"
echo "eigref = ${EIGREF}"
echo "knobs: NODES=${NODES} MPIGRID=${MPIGRID} NEV=${NEV} NSTOP=${NSTOP} NK=${NK} NM=${NM}"

# graceful wall blocker; bootstrap = 24c ~3700 s x ~4.2 (to be replaced by the TIMING result)
BLOCKER_OVERHEAD=${BLOCKER_OVERHEAD:-300}
export DISC_TPT_SECONDS=${DISC_TPT_SECONDS:-16000}
TIMELEFT=$(flux job timeleft 2>/dev/null)
case "${TIMELEFT}" in ''|*[!0-9.]*) TIMELEFT=0 ;; esac
TIMELEFT=${TIMELEFT%.*}
if [ "${TIMELEFT}" -gt 0 ]; then
    export DISC_DEADLINE_EPOCH=$(( $(date +%s) + TIMELEFT - BLOCKER_OVERHEAD ))
    echo "blocker: timeleft=${TIMELEFT}s -> DISC_DEADLINE_EPOCH=${DISC_DEADLINE_EPOCH}"
fi

t0=$(date +%s)
flux run -N ${NODES} --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1 \
    $APP $APPPARAMS $PARAMS
t1=$(date +%s)
echo "TIMING lma m${MASS} NEV=${NEV} NODES=${NODES}: flux run $(( t1 - t0 )) s"

echo "--end " $(date) $(date +%s)
