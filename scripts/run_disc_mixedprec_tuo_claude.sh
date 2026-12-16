#!/bin/bash
# run_disc_mixedprec_tuo_claude.sh
# Driver for the MIXED-PRECISION disc binary over the HEAVIER ensembles m=0.1/0.3/0.4
# -- gap-fills each existing obsdir (~1.4x over double, no eigensolve overhead, same
# estimator, self-skips done configs). This is the right tool for heavy mass where
# deflation does NOT pay (see the validation timings: defl was eigensolve-overhead
# bound at these masses). The LIGHT ensembles (m=0.01, 0.05) go to the defl/LMA
# program. Build first: bash build_disc_speedup_claude.sh. Run from a flux node.
#
# 2026-12-15 (plan meson_m5_per_ensemble_impl_plan_claude.md, chunk 2): VALENCE M5 PER ENSEMBLE.
#   24c m0.1 (b10p865) and m0.4 (b11p045) have sea M5 = 1.8 -> measured with --M5 1.8 into NEW obsdirs
#   obs_nc4nf1_2448_<ens>_M5p1800 (the old valence-1.5 dirs are archived). m0.3 stays M5 1.5, old dir.
#   For the M5 1.8 ensembles the default CONF_MAX reproduces the user's coverage option (A) of hit 0
#   (m0.1 traj 1000-4580 = 180 cfgs, m0.4 1000-8680 = 385 cfgs); override with CONF_MAX=... .
#   ONLY=<index> picks one ensemble (0 = m0.1, 1 = m0.3, 2 = m0.4); WALL=240m overrides the 480 m wall;
#   DISC_TPT_SECONDS (optional) is passed on as the blocker bootstrap.
# Usage (tuolumne login, from su4_32c/Grid/scripts):
#   ONLY=0 WALL=240m bash run_disc_mixedprec_tuo_claude.sh   # m0.1 hit 0, M5 1.8
#   ONLY=2 WALL=240m bash run_disc_mixedprec_tuo_claude.sh   # m0.4 hit 0, M5 1.8
# Each call adds ONE link per selected ensemble, chained (afterany) behind active jobs of the same name.
# Claude does NOT submit -- run this yourself.

date; hostname
basedir=$(pwd)
# source env.sh
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
builddir=/usr/workspace/lsd/matsumoto5/su4_32c/build
script=submit_disc_mixedprec_tuolumne_claude.sh

WALL=${WALL:-}
walltime=""
if [ -n "${WALL}" ]; then
    walltime="-t ${WALL}"
fi
ONLY=${ONLY:-}

masses=(0.1     0.3     0.4)
massstrs=(0p1000 0p3000 0p4000)
betas=(10.865   11.035  11.045)
betastrs=(10p865 11p035 11p045)
# valence M5 = sea M5 (Sungwoo's XMLs, grid_claude/sungwoo_xml_params_claude.txt)
M5s=(1.8        1.5     1.8)
# obsdir/jobname tag per ensemble (approved name _M5p1800; empty = old dir)
m5tags=("_M5p1800" ""   "_M5p1800")
# option (A) hit-0 coverage for the M5 1.8 ensembles (exclusive upper bound); empty = binary default (all configs)
confmaxs=(4581  ""      8681)

jmax=${#masses[@]}
for((j=0;j<$jmax;j++)); do
    if [ -n "${ONLY}" ] && [ "${ONLY}" != "${j}" ]; then
        continue
    fi
    cd ${basedir}
    # mass=${masses[$j]}; massstr=${massstrs[$j]}
    # beta=${betas[$j]};  betastr=${betastrs[$j]}
    mass=${masses[$j]}
    massstr=${massstrs[$j]}
    beta=${betas[$j]}
    betastr=${betastrs[$j]}
    M5=${M5s[$j]}
    m5tag=${m5tags[$j]}
    confmax=${CONF_MAX:-${confmaxs[$j]}}
    cfgfilename="conf_nc4nf1_2448_b${betastr}_m${massstr}"
    latdir="/p/lustre5/matsumoto5/conf_nc4nf1_2448/${cfgfilename}"
    # obsdir="/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b${betastr}_m${massstr}"
    obsdir="/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b${betastr}_m${massstr}${m5tag}"

    # rundir=$obsdir; mkdir -p ${rundir}; cp $script $rundir; cd ${rundir}
    rundir=$obsdir
    mkdir -p ${rundir}
    cp $script $rundir
    cd ${rundir}
    # jobname="discmp_${betastr}_${massstr}"
    jobname="discmp_${betastr}_${massstr}${m5tag}"
    deps=""
    for id in $(flux jobs --filter=pending,running --no-header --format="{id.dec} {name}" 2>/dev/null | awk -v n="$jobname" '$2==n{print $1}'); do
        deps="${deps} --dependency=afterany:${id}"
    done
    if [ "$#" -eq 1 ]; then
        deps="${deps} --dependency=afterany:$1"
    fi
    extra=""
    if [ -n "${confmax}" ]; then
        extra="${extra} --env=CONF_MAX=${confmax}"
    fi
    if [ -n "${DISC_TPT_SECONDS:-}" ]; then
        extra="${extra} --env=DISC_TPT_SECONDS=${DISC_TPT_SECONDS}"
    fi

    echo "submitting ${cfgfilename} M5=${M5} CONF_MAX=${confmax:-all} -> ${obsdir} as ${jobname}${deps:+ (deps:${deps# })}"
    # flux batch --job-name=${jobname} ${deps} \
    #     --env=builddir=$builddir --env=mass=$mass --env=beta=$beta \
    #     --env=latdir=$latdir --env=obsdir=$obsdir $script
    flux batch --job-name=${jobname} ${deps} ${walltime} \
        --env=builddir=$builddir --env=mass=$mass --env=beta=$beta --env=M5=${M5} ${extra} \
        --env=latdir=$latdir --env=obsdir=$obsdir $script
done
