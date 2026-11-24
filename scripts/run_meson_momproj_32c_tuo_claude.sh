#!/bin/bash
# run_meson_momproj_32c_tuo_claude.sh
# 32c (32^3x64) driver for the momentum-projected CONNECTED mesons (mesons_conn.<conf>.h5: 10 channels x 17
# momenta, point source; binary baryons_0000_dirac_claude, unchanged) on ALL SIX 32c ensembles. Side-by-side 32c
# copy of run_meson_momproj_tuo_claude.sh; plan: meson_32c_impl_plan_claude.md. One flux batch job per ensemble
# using the binary's internal --dir loop (submit_meson_momproj_loop_32c_claude.sh); every ckpoint_lat.<traj> is
# measured (identical config list to disc + glue); complete h5 are skipped, so re-running resumes.
# Output: /p/lustre5/matsumoto5/obs_nc4nf1_3264/obs_nc4nf1_3264_b<betastr>_m<massstr>/ (same dir as disc hit 0).
# Usage (tuolumne login, from su4_32c/Grid/scripts):
#   DRY=1 bash run_meson_momproj_32c_tuo_claude.sh     # only list config dirs / counts, submit nothing
#   bash run_meson_momproj_32c_tuo_claude.sh           # all six
#   ONLY=5 bash run_meson_momproj_32c_tuo_claude.sh    # one ensemble (index into masses)
# Optional explicit predecessor jobid as $1. Claude does NOT submit -- run this yourself.

date; hostname
basedir=$(pwd)

source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
make -C /usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4 -f Makefile_claude baryons_0000_dirac_claude
BIN=/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/baryons_0000_dirac_claude
script=submit_meson_momproj_loop_32c_claude.sh

M5=1.5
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
ONLY=${ONLY:-}

# 32c stream dirs 32_64_<m>/beta<beta>m<m>: m0.01 verified (beta10.8m0.01); others follow run_tuo.sh naming with
# the 24c betas -- the existence check below catches a wrong name.
masses=(0.01    0.05    0.1     0.2     0.3     0.4)
massstrs=(0p0100 0p0500 0p1000 0p2000 0p3000 0p4000)
betas=(10.8     10.84   10.865  10.99   11.035  11.045)
betastrs=(10p800 10p840 10p865 10p990 11p035 11p045)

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
    echo "m${mass} b${beta}: ${ncf} configs, traj $(echo "${confs}" | head -1)..$(echo "${confs}" | tail -1)"
    if [ "${DRY}" = "1" ]; then
        continue
    fi

    rundir=${obsdir}
    mkdir -p ${rundir}
    cp ${script} ${rundir}
    cd ${rundir}
    jobname="conn32_${betastr}_${massstr}"
    deps=""
    for id in $(flux jobs --filter=pending,running --no-header --format="{id.dec} {name}" 2>/dev/null | awk -v n="$jobname" '$2==n{print $1}'); do
        deps="${deps} --dependency=afterany:${id}"
    done
    if [ "$#" -eq 1 ]; then
        deps="${deps} --dependency=afterany:$1"
    fi

    echo "submitting m${mass} as ${jobname}${deps:+ (deps:${deps# })}"
    flux batch --job-name=${jobname} ${deps} -N ${NODES} -n $(( 4 * NODES )) --env=NODES=${NODES} --env=MPIGRID=${MPIGRID} --env=BIN=$BIN --env=M5=$M5 --env=mass=$mass --env=latdir=$latdir --env=obsdir=$obsdir $script
done
