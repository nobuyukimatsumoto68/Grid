#!/bin/bash
# run_disc_hit_mixedprec_tuo_claude.sh
# Driver for an ADDITIONAL noise hit (DISC_HIT, default 1) of the disc loops on the HEAVY
# ensembles m=0.1/0.2/0.3/0.4 with the mixed-precision disc binary
# (Grid/examples/disc_second_hit_impl_plan_claude.md). Side-by-side copy of
# run_disc_mixedprec_tuo_claude.sh (hit 0, left intact). The binary seeds the noise with
# cfg_path + "_hit<N>" and writes into <obsdir>_hit<N>/ itself; obsdir passed here is the
# hit-0 dir (never written). Self-skips done configs -> re-run to extend / resume.
# Usage (tuolumne login, from su4_32c/Grid/scripts, after build_disc_hit_claude.sh):
#   bash run_disc_hit_mixedprec_tuo_claude.sh            # all four ensembles, hit 1
#   ONLY=3 bash run_disc_hit_mixedprec_tuo_claude.sh     # m0.4 only (index into masses)
#   DISC_HIT=2 bash run_disc_hit_mixedprec_tuo_claude.sh # a third hit
# Optional explicit predecessor jobid as $1. Claude does NOT submit -- run this yourself.
#
# 2026-12-21 (plan chunk 6, user-approved): SMALLER LINKS + PARALLEL SUB-CHAINS.
#   NODES (default 8) and MPIGRID (default per NODES: 8 -> 2.2.2.4, 4 -> 2.2.2.2, 2 -> 1.2.2.2) -> flux batch -N/-n.
#   PART=<k> + CONF_MIN + CONF_MAX (both REQUIRED with PART): a sub-chain on a DISJOINT config range, job name
#   suffix _p<k>, so K sub-chains of one chain run in parallel. GUARD: a PART submission is refused while the
#   un-suffixed full-range chain of the same ensemble/hit is pending/running, and a full-range submission is refused
#   while any _p<k> sub-chain is active (no two jobs may compute the same config: done = all 10 traces exist,
#   checked at config start, written at the end). Defaults = the old 8-node single-chain behaviour.
#
# 2026-12-15 (plan meson_m5_per_ensemble_impl_plan_claude.md, chunk 2): VALENCE M5 PER ENSEMBLE.
#   24c m0.1 / m0.4 (sea M5 1.8) are measured with --M5 1.8; the base obsdir gets the suffix _M5p1800, so hit N
#   lands in obs_nc4nf1_2448_<ens>_M5p1800_hit<N> (the binary appends _hit<N>). m0.2/m0.3 unchanged.
#   Default CONF_MAX for the M5 1.8 ensembles reproduces the user's option (A) hit-1 coverage
#   (m0.1 traj 1000-4360 = 169 cfgs, m0.4 1000-5820 = 242 cfgs); override with CONF_MAX=... .
#   DISC_TPT_SECONDS (optional) is passed on as the blocker bootstrap.
#   e.g.  ONLY=0 WALL=240m bash run_disc_hit_mixedprec_tuo_claude.sh   # m0.1 hit 1, M5 1.8
#         ONLY=3 WALL=240m bash run_disc_hit_mixedprec_tuo_claude.sh   # m0.4 hit 1, M5 1.8

date; hostname
basedir=$(pwd)
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
builddir=/usr/workspace/lsd/matsumoto5/su4_32c/build
script=submit_disc_mixedprec_tuolumne_claude.sh

DISC_HIT=${DISC_HIT:-1}
# optional wall override (default = the submit script's #FLUX -t 480m). Random mid-job hangs (2026-11-07..09, m0.4:
# 3-15 configs then a stall until the wall) make shorter walls cheaper, e.g. WALL=240m. Done configs are skipped.
WALL=${WALL:-}
walltime=""
if [ -n "${WALL}" ]; then
    walltime="-t ${WALL}"
fi
ONLY=${ONLY:-}
NODES=${NODES:-8}
case "${NODES}" in
    8) mpidef=2.2.2.4 ;;
    4) mpidef=2.2.2.2 ;;
    2) mpidef=1.2.2.2 ;;
    *) mpidef="" ;;
esac
MPIGRID=${MPIGRID:-${mpidef}}
if [ -z "${MPIGRID}" ]; then
    echo "ERROR: set MPIGRID for NODES=${NODES} (4*NODES ranks over 24.24.24.48)" >&2
    exit 1
fi
PART=${PART:-}
if [ -n "${PART}" ] && { [ -z "${CONF_MIN:-}" ] || [ -z "${CONF_MAX:-}" ]; }; then
    echo "ERROR: PART=${PART} needs explicit CONF_MIN and CONF_MAX (disjoint ranges)" >&2
    exit 1
fi
parttag=""
if [ -n "${PART}" ]; then
    parttag="_p${PART}"
fi               # empty = all; 0 = m0.1, 1 = m0.2, 2 = m0.3, 3 = m0.4

masses=(0.1     0.2     0.3     0.4)
massstrs=(0p1000 0p2000 0p3000 0p4000)
betas=(10.865   10.99   11.035  11.045)
betastrs=(10p865 10p990 11p035 11p045)
# valence M5 = sea M5 (Sungwoo's XMLs, grid_claude/sungwoo_xml_params_claude.txt)
M5s=(1.8        1.5     1.5     1.8)
# obsdir/jobname tag per ensemble (approved name _M5p1800; empty = old dir)
m5tags=("_M5p1800" ""   ""      "_M5p1800")
# option (A) hit-1 coverage for the M5 1.8 ensembles (exclusive upper bound); empty = binary default (all configs)
confmaxs=(4361  ""      ""      5821)

if [ "${DISC_HIT}" -lt 1 ]; then
    echo "ERROR: DISC_HIT must be >= 1 (hit 0 = run_disc_mixedprec_tuo_claude.sh)" >&2
    exit 1
fi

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
    M5=${M5s[$j]}
    m5tag=${m5tags[$j]}
    confmax=${CONF_MAX:-${confmaxs[$j]}}
    cfgfilename="conf_nc4nf1_2448_b${betastr}_m${massstr}"
    latdir="/p/lustre5/matsumoto5/conf_nc4nf1_2448/${cfgfilename}"
    # obsdir="/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b${betastr}_m${massstr}"
    obsdir="/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b${betastr}_m${massstr}${m5tag}"

    # job logs go into the hit-N dir (the binary writes its traces there too)
    rundir=${obsdir}_hit${DISC_HIT}
    mkdir -p ${rundir}
    cp ${script} ${rundir}
    cd ${rundir}
    # jobname="discmp_hit${DISC_HIT}_${betastr}_${massstr}"
    basename_job="discmp_hit${DISC_HIT}_${betastr}_${massstr}${m5tag}"
    # jobname="discmp_hit${DISC_HIT}_${betastr}_${massstr}${m5tag}"
    jobname="${basename_job}${parttag}"
    active=$(flux jobs --filter=pending,running --no-header --format="{name}" 2>/dev/null)
    if [ -n "${PART}" ] && echo "${active}" | grep -qx "${basename_job}"; then
        echo "GUARD: full-range chain ${basename_job} is still active -> cancel it before sub-chains; NOT submitted" >&2
        continue
    fi
    if [ -z "${PART}" ] && echo "${active}" | grep -q "^${basename_job}_p"; then
        echo "GUARD: sub-chains ${basename_job}_p* are active -> full-range link NOT submitted" >&2
        continue
    fi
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
    if [ -n "${CONF_MIN:-}" ]; then
        extra="${extra} --env=CONF_MIN=${CONF_MIN}"
    fi
    extra="${extra} --env=NODES=${NODES} --env=MPIGRID=${MPIGRID}"

    # echo "submitting ${cfgfilename} hit ${DISC_HIT} as ${jobname}${deps:+ (deps:${deps# })}"
    echo "submitting ${cfgfilename} hit ${DISC_HIT} M5=${M5} CONF_MIN=${CONF_MIN:-auto} CONF_MAX=${confmax:-all} NODES=${NODES} MPI=${MPIGRID} -> ${rundir} as ${jobname}${deps:+ (deps:${deps# })}"
    # flux batch --job-name=${jobname} ${deps} \
    # flux batch --job-name=${jobname} ${deps} ${walltime} \
    #     --env=builddir=$builddir --env=mass=$mass --env=beta=$beta \
    #     --env=latdir=$latdir --env=obsdir=$obsdir --env=DISC_HIT=${DISC_HIT} $script
    # flux batch --job-name=${jobname} ${deps} ${walltime} \
    #         --env=builddir=$builddir --env=mass=$mass --env=beta=$beta --env=M5=${M5} ${extra} \
    flux batch --job-name=${jobname} ${deps} ${walltime} -N ${NODES} -n $(( 4 * NODES )) \
        --env=builddir=$builddir --env=mass=$mass --env=beta=$beta --env=M5=${M5} ${extra} \
        --env=latdir=$latdir --env=obsdir=$obsdir --env=DISC_HIT=${DISC_HIT} $script
done
