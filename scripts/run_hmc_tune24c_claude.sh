#!/bin/bash
#
# run_hmc_tune24c_claude.sh
# Driver (login node) for the 24c HMC pdebug TUNING runs (plan Grid/scripts/hmc_24c_retune_impl_plan_claude.md,
# chunk 2; user go-ahead 2026-12-14 via the Global organizer). ONE call = ONE stream x setting = ONE pdebug job
# (submit_hmc_tune24c_tuolumne_claude.sh, 2 nodes, 60 min). Claude does NOT submit; the user runs this.
#   - tune dir /p/lustre5/matsumoto5/conf_nc4nf1_2448_tune/<STREAM>/<SETTING>/ (created with mkdir -p);
#   - seed: the LATEST lat + rng of the production stream, COPIED with cp -n (only when the tune dir has no config):
#       m0p0100 / m0p0500 / m0p1000 from the continuation dirs conf_nc4nf1_2448_cont/<cfgname>/,
#       m0p3000 / m0p4000 from Sungwoo's original dirs conf_nc4nf1_2448/<cfgname>/ (read only);
#     production dirs are only READ (ls, cp -n source); nothing is written there;
#   - the XML (template ip_hmc_mobius_24c_claude.xml, placeholders filled, MDsteps / trajL / saveInterval set) and a
#     settings record settings_claude.txt are written ONCE per tune dir; a later call with DIFFERENT settings for the same
#     tune dir is REFUSED (use a new SETTING name), so a tune dir always holds one setting;
#   - resumable: re-running the same call submits the next pdebug job, which continues from the latest saved config;
#     CHAIN=<n> submits n jobs, each --dependency=afterany on the previous one (and on DEP if given).
#
# Env (defaults in brackets):
#   STREAM   m0p0100 | m0p0500 | m0p1000 | m0p3000 | m0p4000                       (required)
#   SETTING  name of the setting, e.g. v5ref, v6base, itol1e-5, md12               (required)
#   BIN      v6 | v5 | hasen | <full path>                                         [v6]
#   MDSTEPS [16]  TRAJL [1.0]  GAUGE_MULT [10]  SAVEINT [1]
#   v6 solver knobs (passed only when set): HMC_ACTION_TOL HMC_FORCE_TOL MP_MAX_INNER MP_INNER_TOL_ACTION
#     MP_INNER_TOL_FORCE MP_OUTER_NORM_MULT MP_HEATBATH; Hasenbusch binary: M1_HASEN
#   TUNE_TARGET (stop at this trajectory number)  TUNE_NTRAJ_MAX (max trajectories per job)  TPT_OVERRIDE (s per traj)
#   CHAIN [1]  DEP (jobid to wait for)  DRYRUN [0]: 1 = print the flux batch command only
#
# Examples (from su4_32c/Grid/scripts on tuolumne):
#   STREAM=m0p0100 SETTING=v5ref BIN=v5 bash run_hmc_tune24c_claude.sh
#   STREAM=m0p0100 SETTING=v6base bash run_hmc_tune24c_claude.sh
#   STREAM=m0p0100 SETTING=itolA1e-5 MP_INNER_TOL_ACTION=1e-5 bash run_hmc_tune24c_claude.sh

set -u

STREAM=${STREAM:?set STREAM}
SETTING=${SETTING:?set SETTING}
BIN=${BIN:-v6}
MDSTEPS=${MDSTEPS:-16}
TRAJL=${TRAJL:-1.0}
GAUGE_MULT=${GAUGE_MULT:-10}
SAVEINT=${SAVEINT:-1}
CHAIN=${CHAIN:-1}
DEP=${DEP:-}
DRYRUN=${DRYRUN:-0}
QUEUE=${QUEUE:-pdebug}
WALL=${WALL:-60m}
WALL_SECONDS=${WALL_SECONDS:-3600}

SU4=/usr/workspace/lsd/matsumoto5/su4_32c
BINDIR=${SU4}/Grid_sdm_build/src/gauge_gen_Nc4/bin
case "${BIN}" in
    v6)
        APP_BIN=${BINDIR}/dweofa_mobius_HSDM_v6_claude
        ;;
    v5)
        APP_BIN=${BINDIR}/dweofa_mobius_HSDM_v5_gmult_claude
        ;;
    hasen)
        APP_BIN=${BINDIR}/dweofa_mobius_HSDM_hasenbusch_claude
        ;;
    *)
        APP_BIN=${BIN}
        ;;
esac
if [ ! -x "${APP_BIN}" ]; then
    echo "ERROR: binary not found: ${APP_BIN} (build it first, e.g. build_dweofa_v6_claude.sh)" >&2
    exit 1
fi

# stream table: beta, mass, cfgname, seed directory, bootstrap seconds per trajectory (trajL 1, MD16)
# sea M5 per stream (Sungwoo's 24c XMLs; user 2026-12-15): 1.5 unless the stream sets 1.8 below
m5=1.5
case "${STREAM}" in
    m0p0100)
        beta=10.8
        mass=0.01
        betastr=10p800
        tpt=900
        seedtop=/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont
        ;;
    m0p0500)
        beta=10.84
        mass=0.05
        betastr=10p840
        tpt=450
        seedtop=/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont
        ;;
    m0p1000)
        beta=10.865
        mass=0.1
        betastr=10p865
        tpt=300
        m5=1.8   # Sungwoo's m0.1 XMLs (2026-12-15); cont configs 4641-4880 (M5 1.5) archived
        seedtop=/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont
        ;;
    m0p3000)
        beta=11.035
        mass=0.3
        betastr=11p035
        tpt=200
        seedtop=/p/lustre5/matsumoto5/conf_nc4nf1_2448
        ;;
    m0p4000)
        beta=11.045
        mass=0.4
        betastr=11p045
        tpt=200
        m5=1.8   # Sungwoo's m0.4 XMLs (2026-12-15)
        seedtop=/p/lustre5/matsumoto5/conf_nc4nf1_2448
        ;;
    *)
        echo "ERROR: STREAM must be m0p0100 m0p0500 m0p1000 m0p3000 m0p4000 (got ${STREAM})" >&2
        exit 1
        ;;
esac
cfgname=conf_nc4nf1_2448_b${betastr}_m${STREAM#m}
seeddir=${seedtop}/${cfgname}
tunedir=/p/lustre5/matsumoto5/conf_nc4nf1_2448_tune/${STREAM}/${SETTING}
basedir=$(pwd)
xml=ip_hmc_mobius_24c_claude.xml
script=submit_hmc_tune24c_tuolumne_claude.sh
for f in ${xml} ${script}; do
    if [ ! -f "${basedir}/${f}" ]; then
        echo "ERROR: ${basedir}/${f} not found (run from su4_32c/Grid/scripts)" >&2
        exit 1
    fi
done

# bootstrap seconds per trajectory, scaled with trajL x MDsteps/16
TPT_BOOT=$(awk -v t=${tpt} -v l=${TRAJL} -v n=${MDSTEPS} 'BEGIN{printf "%d", t * l * n / 16 + 1}')

# settings record (one setting per tune dir)
rec="BIN=${APP_BIN} MDSTEPS=${MDSTEPS} TRAJL=${TRAJL} GAUGE_MULT=${GAUGE_MULT} SAVEINT=${SAVEINT}"
# M5 enters the record only when it is not 1.5, so the existing M5 1.5 tune dirs still resume, while an old m0.1 / m0.4
# tune dir (run at M5 1.5) is REFUSED for M5 1.8 (use a new SETTING name)
if [ "${m5}" != "1.5" ]; then
    rec="${rec} M5=${m5}"
fi
envs="--env=APP_BIN=${APP_BIN} --env=GAUGE_MULT=${GAUGE_MULT} --env=WALL_SECONDS=${WALL_SECONDS} --env=TPT_BOOT=${TPT_BOOT}"
for v in HMC_ACTION_TOL HMC_FORCE_TOL MP_MAX_INNER MP_INNER_TOL_ACTION MP_INNER_TOL_FORCE MP_OUTER_NORM_MULT MP_HEATBATH M1_HASEN; do
    if [ -n "${!v:-}" ]; then
        rec="${rec} ${v}=${!v}"
        envs="${envs} --env=${v}=${!v}"
    fi
done
for v in TUNE_TARGET TUNE_NTRAJ_MAX TPT_OVERRIDE; do
    if [ -n "${!v:-}" ]; then
        envs="${envs} --env=${v}=${!v}"
    fi
done

mkdir -p ${tunedir}
if [ -f ${tunedir}/settings_claude.txt ]; then
    old=$(cat ${tunedir}/settings_claude.txt)
    if [ "${old}" != "${rec}" ]; then
        echo "ERROR: ${tunedir} already holds a different setting:" >&2
        echo "  existing: ${old}" >&2
        echo "  this call: ${rec}" >&2
        echo "  use a new SETTING name" >&2
        exit 1
    fi
else
    echo "${rec}" > ${tunedir}/settings_claude.txt
fi

# seed (copy, never overwrite; production dirs only read)
have=$(ls ${tunedir}/${cfgname}_lat.* 2>/dev/null | wc -l)
if [ "${have}" -eq 0 ]; then
    seed=$(ls ${seeddir}/${cfgname}_lat.* 2>/dev/null | sed 's/.*\.//' | sort -n | tail -n1)
    if [ -z "${seed}" ] || [ ! -f ${seeddir}/${cfgname}_rng.${seed} ]; then
        echo "ERROR: no lat/rng pair to seed from in ${seeddir}" >&2
        exit 1
    fi
    cp -n ${seeddir}/${cfgname}_lat.${seed} ${tunedir}/
    cp -n ${seeddir}/${cfgname}_rng.${seed} ${tunedir}/
    echo "seeded ${tunedir} from ${seeddir} traj ${seed}"
fi

# XML once per tune dir (placeholders, MDsteps, trajL, saveInterval)
if [ ! -f ${tunedir}/${xml} ]; then
    cp -n ${basedir}/${xml} ${tunedir}/
    sed -i "s/@BETA@/${beta}/" ${tunedir}/${xml}
    sed -i "s/@MASS@/${mass}/" ${tunedir}/${xml}
    sed -i "s/@SAVEINT@/${SAVEINT}/" ${tunedir}/${xml}
    sed -i "s/@CFGNAME@/${cfgname}/g" ${tunedir}/${xml}
    sed -i "s/@M5@/${m5}/" ${tunedir}/${xml}
    sed -i "/<MDsteps>/{s/>[0-9]*</>${MDSTEPS}</}" ${tunedir}/${xml}
    sed -i "/<trajL>/{s/>[0-9.]*</>${TRAJL}</}" ${tunedir}/${xml}
fi

cd ${tunedir}
jobname=tune24_${STREAM}_${SETTING}
prev="${DEP}"
n=1
while [ "${n}" -le "${CHAIN}" ]; do
    deps=""
    if [ -n "${prev}" ]; then
        deps="--dependency=afterany:${prev}"
    fi
    cmd="flux batch --job-name=${jobname} ${deps} -q ${QUEUE} -t ${WALL} ${envs} ${basedir}/${script}"
    if [ "${DRYRUN}" = "1" ]; then
        echo "DRYRUN (in ${tunedir}): ${cmd}"
        prev="dryrun${n}"
    else
        prev=$(${cmd})
        echo "${jobname} link ${n}/${CHAIN}: ${prev}  (${rec})"
    fi
    n=$(( n + 1 ))
done
cd ${basedir}
