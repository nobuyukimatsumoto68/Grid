#!/bin/bash
#FLUX: -t 60m
#FLUX: --output=plainref32_{{id}}
#FLUX: -q pdebug
#FLUX: -N 8
#FLUX: -n 32
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_plain_ref_32c_claude.sh
# PLAIN (no LMA) disc timing reference on the LIGHT 32c ensembles at the PRODUCTION node count (8 nodes, 2.2.2.4),
# for the LMA-vs-plain decision (plan meson_32c_impl_plan_claude.md). Same binary as heavy production
# (disc_multipleGamma_binary_mixedprec_claude, unchanged), TIMING MODE: DISC_NGROUPS groups of 128 on the latest
# config (traj 400, the config the LMA timing used), NO traces written, output only under timing_32c_claude/.
# All arguments are fixed in this script (the two env-prefixed attempts lost latdir); no wall blocker deadline is
# set, so the blocker cannot stop it. Per-config estimate: setup + (128 / DISC_NGROUPS) x (took - setup); setup is
# measured separately by a 1-group run first.
# Submit yourself (Claude does not submit), from su4_32c/Grid/scripts:   flux batch submit_plain_ref_32c_claude.sh

set -u

Lattice="32.32.32.64"
MpiGrid="2.2.2.4"
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
APP=/usr/workspace/lsd/matsumoto5/su4_32c/build/examples/disc_multipleGamma_binary_mixedprec_claude
OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"
PARAMS=" --grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"
RUN="flux run -N 8 --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1"

export INNER_TOL=1e-4
export CONF_MIN=400
export CONF_MAX=401
unset DISC_DEADLINE_EPOCH
unset DISC_HIT

for md in "0.01 10.8" "0.05 10.84"; do
    m=${md% *}
    b=${md#* }
    d=/p/lustre5/matsumoto5/32_64_${m}/beta${b}m${m}
    for ng in 1 16; do
        export DISC_NGROUPS=${ng}
        t0=$(date +%s)
        ${RUN} ${APP} --mass ${m} --beta ${b} --dir ${d} --obsdir /p/lustre5/matsumoto5/timing_32c_claude/plainref_m${m} ${PARAMS}
        t1=$(date +%s)
        echo "TIMING plain m${m} conf 400 NODES=8: ${ng} groups, flux run $(( t1 - t0 )) s"
    done
done
echo "===== done $(date) ====="
