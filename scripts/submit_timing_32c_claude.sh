#!/bin/bash
#FLUX: -t 60m
#FLUX: --output=timing32_{{id}}
#FLUX: -q pdebug
#FLUX: -N 8
#FLUX: -n 32
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_timing_32c_claude.sh
# ONE short timing job before the 32c meson production (plan meson_32c_impl_plan_claude.md, chunk 1). Binaries
# unchanged. Steps:
#   0. list the six 32c stream dirs (existence, config count, first/last traj)
#   1. disc m0.4 and m0.1, first config, TIMING MODE: DISC_NGROUPS=4 of the Nt*2 = 128 (t,eo) groups, NO traces
#      written -> per-config estimate = (group wall) x 128 / 4 (+ setup)
#   2. connected m0.4, first config, one full measurement -> mesons_conn h5 in the timing dir
# Output only under /p/lustre5/matsumoto5/timing_32c_claude/ (nothing in the production obs dirs).
# Submit yourself (Claude does not submit):  flux batch submit_timing_32c_claude.sh   from su4_32c/Grid/scripts
# Then copy the timing32_<id> output back (or paste the "TIMING" lines).

set -u

Lattice="32.32.32.64"
MpiGrid="2.2.2.4"

export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
export HDF5_USE_FILE_LOCKING=FALSE
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
builddir=/usr/workspace/lsd/matsumoto5/su4_32c/build
DISC_APP="${builddir}/examples/disc_multipleGamma_binary_mixedprec_claude"
CONN_APP=/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/baryons_0000_dirac_claude

CONFROOT=/p/lustre5/matsumoto5
TROOT=/p/lustre5/matsumoto5/timing_32c_claude
mkdir -p ${TROOT}

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"
PARAMS=" --grid ${Lattice} --mpi ${MpiGrid} --threads 8 --accelerator-threads 8 ${OPTIONS}"
RUN="flux run -N 8 --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1"

echo "===== 0. 32c stream dirs ====="
for md in "0.01 10.8" "0.05 10.84" "0.1 10.865" "0.2 10.99" "0.3 11.035" "0.4 11.045"; do
    m=${md% *}
    b=${md#* }
    d="${CONFROOT}/32_64_${m}/beta${b}m${m}"
    if [ -d "${d}" ]; then
        confs=$(ls ${d} | sed -n 's/^ckpoint_lat\.\([0-9][0-9]*\)$/\1/p' | sort -n)
        echo "DIR OK  ${d}: $(echo "${confs}" | grep -c .) configs, traj $(echo "${confs}" | head -1)..$(echo "${confs}" | tail -1)"
    else
        echo "DIR MISSING ${d}   (actual: $(ls -d ${CONFROOT}/32_64_${m}/* 2>/dev/null | tr '\n' ' '))"
    fi
done

first_conf() {
    ls $1 | sed -n 's/^ckpoint_lat\.\([0-9][0-9]*\)$/\1/p' | sort -n | head -1
}

echo "===== 1. disc TIMING MODE (DISC_NGROUPS=4 of 128) ====="
export INNER_TOL=1e-4
export DISC_NGROUPS=4
for md in "0.4 11.045" "0.1 10.865"; do
    m=${md% *}
    b=${md#* }
    d="${CONFROOT}/32_64_${m}/beta${b}m${m}"
    if [ ! -d "${d}" ]; then
        echo "TIMING disc m${m}: dir missing, skipped"
        continue
    fi
    c0=$(first_conf ${d})
    export CONF_MIN=${c0}
    export CONF_MAX=$(( c0 + 1 ))
    t0=$(date +%s)
    ${RUN} ${DISC_APP} --mass ${m} --beta ${b} --dir ${d} --obsdir ${TROOT}/disc_m${m} ${PARAMS}
    t1=$(date +%s)
    echo "TIMING disc m${m} conf ${c0}: 4 groups incl. setup $(( t1 - t0 )) s  (production = 128 groups)"
done
unset DISC_NGROUPS
unset CONF_MIN
unset CONF_MAX

echo "===== 2. connected, 1 config, m0.4 ====="
d="${CONFROOT}/32_64_0.4/beta11.045m0.4"
if [ -d "${d}" ]; then
    c0=$(first_conf ${d})
    mkdir -p ${TROOT}/conn_m0.4
    t0=$(date +%s)
    ${RUN} ${CONN_APP} ${d}/ckpoint_lat.${c0} 1.5 0.4 ${TROOT}/conn_m0.4/mesons_conn.${c0}.h5 ${PARAMS}
    t1=$(date +%s)
    echo "TIMING conn m0.4 conf ${c0}: $(( t1 - t0 )) s incl. launch"
else
    echo "TIMING conn m0.4: dir missing, skipped"
fi

echo "===== done $(date) ====="
