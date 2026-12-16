#!/bin/bash
#
# Driver (run from workdir) for the momentum-projected CONNECTED meson correlator,
# modeled on run_disc_multipleGamma_binary_claude_tuo.sh. Loops over the ensembles
# listed below, submitting one flux batch job per ensemble (one shared build).
# Each job runs submit_meson_momproj_tuolumne_claude.sh, which loops the configs
# in latdir and writes per-config h5 into obsdir.
#
# Output h5 land next to the disc traces in obs_nc4nf1_2448_b<betastr>_m<massstr>/.
# Configs whose output already exists are skipped, so re-running resumes.
# To run a subset, comment out array entries (keep mass/beta indices aligned).
#
# 2026-12-15 (plan meson_m5_per_ensemble_impl_plan_claude.md, chunk 2): VALENCE M5 PER ENSEMBLE.
#   24c m0.4 (b11p045) / m0.1 (b10p865) have sea M5 = 1.8 -> --M5 1.8, h5 into NEW obsdirs
#   obs_nc4nf1_2448_<ens>_M5p1800 (next to the M5 1.8 disc traces); m0.2/m0.3 unchanged.
#   ONLY=<index> picks one ensemble (0 = m0.4, 1 = m0.3, 2 = m0.2, 3 = m0.1). The binary loops every config in
#   latdir (m0.1: Sungwoo's stream ends at lat.4640; configs of the M5 1.8 HMC restart that appear later are
#   the same sea action and are measured too).
#   e.g.  ONLY=0 bash run_meson_momproj_tuo_claude.sh   # m0.4 conn, M5 1.8
#         ONLY=3 bash run_meson_momproj_tuo_claude.sh   # m0.1 conn, M5 1.8

date; hostname

basedir=$(pwd)

source env.sh
# Build the meson binary with the incremental in-place Makefile_claude (only
# recompiles when the .cc changed; original Makefile rebuilt every time).
make -C /usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4 -f Makefile_claude baryons_0000_dirac_claude
BIN=/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/baryons_0000_dirac_claude

# Domain-wall height (fixed for this ensemble set).
# M5=1.5
# 2026-12-15: per ensemble (index-aligned with masses below); valence M5 = sea M5
M5s=(1.8        1.5     1.5     1.8)
m5tags=("_M5p1800" ""   ""      "_M5p1800")
ONLY=${ONLY:-}

# Ensembles to process (index-aligned arrays).
masses=(0.4     0.3     0.2     0.1)
massstrs=(0p4000 0p3000 0p2000 0p1000)
betastrs=(11p045 11p035 10p990 10p865)

# script=submit_meson_momproj_tuolumne_claude.sh   # old per-config (one flux run/config)
script=submit_meson_momproj_loop_claude.sh         # binary internal --dir loop (no re-skip tax)

jmax=${#masses[@]}
for((j=0;j<$jmax;j++))
do
    if [ -n "${ONLY}" ] && [ "${ONLY}" != "${j}" ]; then
        continue
    fi
    cd ${basedir}

    mass=${masses[$j]}
    M5=${M5s[$j]}
    m5tag=${m5tags[$j]}
    massstr=${massstrs[$j]}
    betastr=${betastrs[$j]}

    cfgfilename="conf_nc4nf1_2448_b${betastr}_m${massstr}"
    latdir="/p/lustre5/matsumoto5/conf_nc4nf1_2448/${cfgfilename}"
    # obsdir="/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b${betastr}_m${massstr}"
    obsdir="/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b${betastr}_m${massstr}${m5tag}"

    rundir=$obsdir
    mkdir -p ${rundir}
    cp $script $rundir
    cd ${rundir}

    # Per-ensemble job name so resubmissions can find their predecessor.
    # jobname="conn_${betastr}_${massstr}"
    jobname="conn_${betastr}_${massstr}${m5tag}"

    # Auto-chain: depend (afterany) on any ACTIVE (pending/running) job of the
    # same name, so a re-run queues BEHIND a still-running job for this ensemble
    # instead of racing it. Plus an optional explicit dependency: pass a jobid as
    # $1 to the driver. If flux is unreachable the query yields nothing and the
    # job is submitted with no dependency.
    deps=""
    for id in $(flux jobs --filter=pending,running --no-header --format="{id.dec} {name}" 2>/dev/null | awk -v n="$jobname" '$2==n{print $1}'); do
        deps="${deps} --dependency=afterany:${id}"
    done
    if [ "$#" -eq 1 ]; then
        deps="${deps} --dependency=afterany:$1"
    fi

    # echo "submitting ${cfgfilename} as ${jobname}${deps:+ (deps:${deps# })}"
    echo "submitting ${cfgfilename} M5=${M5} -> ${obsdir} as ${jobname}${deps:+ (deps:${deps# })}"
    flux batch --job-name=${jobname} ${deps} --env=BIN=$BIN --env=M5=$M5 --env=mass=$mass --env=cfgfilename=$cfgfilename --env=latdir=$latdir --env=obsdir=$obsdir $script
done
