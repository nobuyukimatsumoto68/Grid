#!/bin/bash
#FLUX: -t 60m
#FLUX: --output=hmc_tune24c_{{id}}
#FLUX: -q pdebug
#FLUX: -N 2
#FLUX: -n 8
#FLUX: -g 1
#FLUX: --exclusive
#
# submit_hmc_tune24c_tuolumne_claude.sh
# FLUX batch job for ONE pdebug TUNING allocation of a 24^3x48 HMC stream x setting (plan
# Grid/scripts/hmc_24c_retune_impl_plan_claude.md, chunk 2). Copy of submit_hmc_prod24c_tuolumne_claude.sh (untouched);
# changes: pdebug 60 min; runs in the TUNE dir (cwd, prepared by run_hmc_tune24c_claude.sh, never a production dir);
# binary + solver knobs from --env (v6: HMC_ACTION_TOL HMC_FORCE_TOL MP_MAX_INNER MP_INNER_TOL_ACTION MP_INNER_TOL_FORCE
# MP_OUTER_NORM_MULT MP_HEATBATH; GAUGE_MULT; M1_HASEN for the Hasenbusch binary); no overall target unless TUNE_TARGET
# is set (resumable chunks: each job continues from the latest saved config + rng in the tune dir; saveInterval 1 by
# default so every trajectory is a resume point and a config for the Wilson flow).
#   1. latest saved trajectory in cwd -> CheckpointStart / StartTrajectory=<latest> / NoMetropolisUntil=0;
#   2. if TUNE_TARGET is set and reached -> exit;
#   3. wall blocker: Trajectories = whole saveInterval blocks that fit (TPT_OVERRIDE, else the max measured in prior
#      hmc_tune24c_* logs of this dir x 1.2, else TPT_BOOT from the driver);
#   4. run; the log hmc_tune24c_<id> is read by hmc_tune24c_summary_claude.py.

date
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off

XML=ip_hmc_mobius_24c_claude.xml

source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
APP=${APP_BIN:?APP_BIN not set (use run_hmc_tune24c_claude.sh)}
export GAUGE_MULT=${GAUGE_MULT:-10}
echo "binary: ${APP}"
echo "tune dir: $(pwd)"
echo "GAUGE_MULT=${GAUGE_MULT}"
for v in HMC_ACTION_TOL HMC_FORCE_TOL MP_MAX_INNER MP_INNER_TOL_ACTION MP_INNER_TOL_FORCE MP_OUTER_NORM_MULT MP_HEATBATH M1_HASEN; do
    if [ -n "${!v:-}" ]; then
        export ${v}
        echo "${v}=${!v}"
    fi
done
grep -h "<MDsteps>\|<trajL>\|<saveInterval>\|<gauge_beta>\|<mass>" ${XML}

echo "--start " `date` `date +%s`

OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem  --shm 2048 --shm-mpi 1"
PARAMS=" --grid 24.24.24.48 --mpi 1.2.2.2 --threads 8 --accelerator-threads 8 ${OPTIONS} --ParameterFile ${XML}"

# ---- runtime resume from the latest saved config in the tune dir ----
PREFIX=$(grep -oP '(?<=<config_prefix>)[^<]+' ${XML} | head -1)
latest=$(ls ${PREFIX}.* 2>/dev/null | sed 's/.*\.//' | sort -n | tail -n1)
latest=${latest:-0}
CUR_START=$(grep -oP '(?<=<StartTrajectory>)[0-9]+' ${XML} | head -1)
CUR_START=${CUR_START:-0}
if [ "${latest}" -gt 0 ]; then
    sed -i "/<StartTrajectory>/{s/>${CUR_START}</>${latest}</}" ${XML}
    sed -i "/<StartingType>/{s/HotStart/CheckpointStart/}" ${XML}
    sed -i "/<NoMetropolisUntil>/{s/>[0-9]*</>0</}" ${XML}
    echo "resume: latest checkpoint = ${latest} -> CheckpointStart"
else
    echo "ERROR: no checkpoint ${PREFIX}.* in $(pwd); seed the tune dir first (run_hmc_tune24c_claude.sh)." >&2
    echo "--end " `date` `date +%s`
    exit 1
fi

# ---- optional total target (trajL Q-proxy chains) ----
if [ -n "${TUNE_TARGET:-}" ] && [ "${latest}" -ge "${TUNE_TARGET}" ]; then
    echo "tune target reached (${latest} >= ${TUNE_TARGET}); nothing to do."
    echo "--end " `date` `date +%s`
    exit 0
fi

# ---- wall blocker ----
OVERHEAD_SECONDS=${OVERHEAD_SECONDS:-300}
if [ -n "${TPT_OVERRIDE:-}" ]; then
    TPT_SECONDS=${TPT_OVERRIDE}
    echo "blocker: TPT_OVERRIDE -> ${TPT_SECONDS}s"
else
    measured=$(grep -hoE "Total time for trajectory \(s\): [0-9]+" hmc_tune24c_* 2>/dev/null | grep -oE "[0-9]+$" | sort -n | tail -n1)
    if [ -n "${measured}" ]; then
        TPT_SECONDS=$(( measured * 12 / 10 ))
        echo "blocker: measured per-traj (max of prior jobs here) ${measured}s -> TPT ${TPT_SECONDS}s"
    else
        TPT_SECONDS=${TPT_BOOT:-900}
        echo "blocker: no prior timing here -> bootstrap TPT ${TPT_SECONDS}s"
    fi
fi
TIMELEFT=$(flux job timeleft 2>/dev/null)
case "${TIMELEFT}" in
    ''|*[!0-9.]*)
        TIMELEFT=${WALL_SECONDS:-3600}
        ;;
esac
TIMELEFT=${TIMELEFT%.*}
SAVEINT=$(grep -oP '(?<=<saveInterval>)[0-9]+' ${XML} | head -1)
SAVEINT=${SAVEINT:-1}
CUR_TRAJ=$(grep -oP '(?<=<Trajectories>)[0-9]+' ${XML} | head -1)
NFIT=$(( (TIMELEFT - OVERHEAD_SECONDS) / TPT_SECONDS ))
if [ ${NFIT} -lt 0 ]; then
    NFIT=0
fi
NFIT=$(( (NFIT / SAVEINT) * SAVEINT ))
if [ -n "${TUNE_TARGET:-}" ] && [ $(( latest + NFIT )) -gt "${TUNE_TARGET}" ]; then
    NFIT=$(( TUNE_TARGET - latest ))
fi
if [ -n "${TUNE_NTRAJ_MAX:-}" ] && [ ${NFIT} -gt "${TUNE_NTRAJ_MAX}" ]; then
    NFIT=${TUNE_NTRAJ_MAX}
fi
echo "blocker: timeleft=${TIMELEFT}s latest=${latest} saveInt=${SAVEINT} TPT=${TPT_SECONDS}s -> run ${NFIT} trajectories"
if [ ${NFIT} -le 0 ]; then
    echo "blocker: not enough time for one trajectory block; stopping."
    echo "--end " `date` `date +%s`
    exit 0
fi
sed -i "/<Trajectories>/{s/>${CUR_TRAJ}</>${NFIT}</}" ${XML}

# ---- run ----
flux run -N 2 --tasks-per-node=4 --verbose --exclusive --setopt=mpibind=verbose:1 $APP $PARAMS

echo "--end " `date` `date +%s`
