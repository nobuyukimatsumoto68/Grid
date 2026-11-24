#!/bin/bash
# run_disc_mixedprec_32c_tuo_claude.sh
# 32c (32^3x64) driver for the disc loops on the HEAVY ensembles m=0.1/0.2/0.3/0.4 with the mixed-precision disc
# binary (disc_multipleGamma_binary_mixedprec_claude, unchanged; same estimator as 24c: Z4, spin-colour/t/eo
# diluted). Side-by-side 32c copy of run_disc_mixedprec_tuo_claude.sh (hit 0) and
# run_disc_hit_mixedprec_tuo_claude.sh (hit N>=1); plan: meson_32c_impl_plan_claude.md.
# Measures EVERY ckpoint_lat.<traj> in the 32c stream dir (identical config list to the glueball measurement).
# Hit N>=1: the binary seeds with cfg_path + "_hit<N>" and writes into <obsdir>_hit<N>/ itself.
# Self-skips done configs -> re-run to extend / resume.
# Usage (tuolumne login, from su4_32c/Grid/scripts):
#   DRY=1 bash run_disc_mixedprec_32c_tuo_claude.sh          # only list config dirs / counts / gaps, submit nothing
#   bash run_disc_mixedprec_32c_tuo_claude.sh                # hit 0, all four heavy ensembles
#   DISC_HIT=1 bash run_disc_mixedprec_32c_tuo_claude.sh     # second hit
#   ONLY=3 bash run_disc_mixedprec_32c_tuo_claude.sh         # m0.4 only (index into masses)
# Optional explicit predecessor jobid as $1. Claude does NOT submit -- run this yourself.

date; hostname
basedir=$(pwd)
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
builddir=/usr/workspace/lsd/matsumoto5/su4_32c/build
script=submit_disc_mixedprec_32c_tuolumne_claude.sh

DISC_HIT=${DISC_HIT:-0}
DRY=${DRY:-0}
NODES=${NODES:-8}            # nodes per job (user decision (g) open: 8 or 16); 4 GPUs/ranks per node
MPIGRID=${MPIGRID:-2.2.2.4}  # MPI layout; product must equal 4 x NODES (16 nodes: e.g. 2.2.2.8)
nprod=1
for x in $(echo ${MPIGRID} | tr '.' ' '); do
    nprod=$(( nprod * x ))
done
if [ ${nprod} -ne $(( 4 * NODES )) ]; then
    echo "ERROR: MPIGRID=${MPIGRID} has ${nprod} ranks but NODES=${NODES} gives $(( 4 * NODES ))" >&2
    exit 1
fi
WALL=${WALL:-}
walltime=""
if [ -n "${WALL}" ]; then
    walltime="-t ${WALL}"
fi
ONLY=${ONLY:-}               # empty = all; 0 = m0.1, 1 = m0.2, 2 = m0.3, 3 = m0.4

masses=(0.1     0.2     0.3     0.4)
massstrs=(0p1000 0p2000 0p3000 0p4000)
betas=(10.865   10.99   11.035  11.045)
betastrs=(10p865 10p990 11p035 11p045)

CONFROOT=/p/lustre5/matsumoto5
OBSROOT=/p/lustre5/matsumoto5/obs_nc4nf1_3264

jmax=${#masses[@]}
for((j=0;j<$jmax;j++)); do
    if [ -n "${ONLY}" ] && [ "${ONLY}" != "${j}" ]; then
        continue
    fi
    cd ${basedir}
    mass=${masses[$j]}
    massstr=${massstrs[$j]}
    beta=${betas[$j]}
    betastr=${betastrs[$j]}
    latdir="${CONFROOT}/32_64_${mass}/beta${beta}m${mass}"
    obsdir="${OBSROOT}/obs_nc4nf1_3264_b${betastr}_m${massstr}"

    if [ ! -d "${latdir}" ]; then
        echo "ERROR: ${latdir} does not exist -- check the 32c dir name (ls ${CONFROOT}/32_64_${mass}/); skipping" >&2
        continue
    fi
    confs=$(ls ${latdir} | sed -n 's/^ckpoint_lat\.\([0-9][0-9]*\)$/\1/p' | sort -n)
    ncf=$(echo "${confs}" | grep -c .)
    first=$(echo "${confs}" | head -1)
    second=$(echo "${confs}" | sed -n 2p)
    last=$(echo "${confs}" | tail -1)
    step=$(( second - first ))
    gaps=""
    prev=""
    for c in ${confs}; do
        if [ -n "${prev}" ] && [ $(( c - prev )) -ne ${step} ]; then
            gaps="${gaps} ${prev}->${c}"
        fi
        prev=${c}
    done
    echo "m${mass} b${beta}: ${ncf} configs, traj ${first}..${last} step ${step}${gaps:+, GAPS:${gaps}}"
    if [ -n "${gaps}" ]; then
        echo "WARNING: the mixedprec binary has NO missing-config skip; a gap aborts the job at that config" >&2
    fi
    if [ "${DRY}" = "1" ]; then
        continue
    fi

    # job logs go into the hit dir (the binary writes its traces there too)
    rundir=${obsdir}
    if [ "${DISC_HIT}" -ge 1 ]; then
        rundir=${obsdir}_hit${DISC_HIT}
    fi
    mkdir -p ${obsdir}
    mkdir -p ${rundir}
    cp ${script} ${rundir}
    cd ${rundir}
    jobname="disc32_hit${DISC_HIT}_${betastr}_${massstr}"
    deps=""
    for id in $(flux jobs --filter=pending,running --no-header --format="{id.dec} {name}" 2>/dev/null | awk -v n="$jobname" '$2==n{print $1}'); do
        deps="${deps} --dependency=afterany:${id}"
    done
    if [ "$#" -eq 1 ]; then
        deps="${deps} --dependency=afterany:$1"
    fi

    echo "submitting m${mass} hit ${DISC_HIT} as ${jobname}${deps:+ (deps:${deps# })}"
    flux batch --job-name=${jobname} ${deps} ${walltime} -N ${NODES} -n $(( 4 * NODES )) \
        --env=NODES=${NODES} --env=MPIGRID=${MPIGRID} \
        --env=builddir=$builddir --env=mass=$mass --env=beta=$beta \
        --env=latdir=$latdir --env=obsdir=$obsdir --env=DISC_HIT=${DISC_HIT} $script
done
