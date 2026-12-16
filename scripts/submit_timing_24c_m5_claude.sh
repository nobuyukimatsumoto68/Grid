#!/bin/bash
#FLUX: -t 60m
#FLUX: --output=timing24m5_{{id}}
#FLUX: -q pdebug
#FLUX: -N 8
#FLUX: -n 32
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_timing_24c_m5_claude.sh
# ONE short timing job before the 24c m0.1/m0.4 valence-M5-1.8 remeasurement (plan
# meson_m5_per_ensemble_impl_plan_claude.md, chunk 3). Binary: disc_multipleGamma_binary_mixedprec_claude WITH --M5
# (rebuild first, after git pull: bash build_disc_hit_claude.sh -- remakes the mixedprec binary in su4_32c/build).
# For m0.1 and m0.4, first config (traj 1000), TIMING MODE (DISC_NGROUPS=4 of the Nt*2 = 96 (t,eo) groups, NO traces
# written), once with --M5 1.5 and once with --M5 1.8 on the SAME config -> ratio t(1.8)/t(1.5) rescales the measured
# production cost (m0.1 2070 s, m0.4 1020 s per config per hit at M5 1.5, 8 nodes).
# Output only under /p/lustre5/matsumoto5/timing_24c_m5_claude/ (nothing in the production obs dirs).
# Submit yourself (Claude does not submit):  flux batch submit_timing_24c_m5_claude.sh   from su4_32c/Grid/scripts
# Then paste:  grep -E "TIMING|# M5 =|conf_min=|ERROR|assert|hipError" timing24m5_<id>

set -u

Lattice="24.24.24.48"
MpiGrid="2.2.2.4"

export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
builddir=/usr/workspace/lsd/matsumoto5/su4_32c/build
DISC_APP="${builddir}/examples/disc_multipleGamma_binary_mixedprec_claude"

CONFROOT=/p/lustre5/matsumoto5/conf_nc4nf1_2448
TROOT=/p/lustre5/matsumoto5/timing_24c_m5_claude
mkdir -p ${TROOT}

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"
PARAMS=" --grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"
RUN="flux run -N 8 --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1"

export INNER_TOL=1e-4
export DISC_NGROUPS=4
export CONF_MIN=1000
export CONF_MAX=1001

if ! strings ${DISC_APP} | grep -q "valence; --M5"; then
    echo "ERROR: ${DISC_APP} has no --M5 option (rebuild after git pull)"
    exit 1
fi

for mb in "0.1 10.865 10p865 0p1000" "0.4 11.045 11p045 0p4000"; do
    set -- ${mb}
    m=$1
    b=$2
    bs=$3
    ms=$4
    latdir=${CONFROOT}/conf_nc4nf1_2448_b${bs}_m${ms}
    for M5 in 1.5 1.8; do
        t0=$(date +%s)
        ${RUN} ${DISC_APP} --mass ${m} --beta ${b} --dir ${latdir} --obsdir ${TROOT}/disc_m${m}_M5${M5} --M5 ${M5} ${PARAMS}
        t1=$(date +%s)
        echo "TIMING disc m${m} M5=${M5} conf 1000: 4 of 96 groups incl. setup $(( t1 - t0 )) s"
    done
done
echo "--end " $(date) $(date +%s)
