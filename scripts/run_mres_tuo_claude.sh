#!/bin/bash
#
# Driver (run from workdir) for the residual-mass (mres) measurement (2026-12-16: ALL six 24c ensembles, see the
# arrays below; originally on the two LIGHT
# 24^3x48 ensembles (b10p800_m0p0100, b10p840_m0p0500 -- same beta/mass as the 32c
# production point), via Mobius_mesons_xt. Modeled on run_meson_momproj_tuo_claude.sh.
# Builds the binary on the login node, then flux-batches submit_mres_tuolumne_claude.sh
# per ensemble; each job processes the LAST 20 saved configs and writes mres.<conf>.h5
# into the obs dir. Ls=16 (hardcoded in the binary), M5=1.5, valence mass = sea mass.
#
# Analysis: mres(t) = sum_t PJ5q_t / sum_t G5_G5_t, plateau at large t.

date; hostname

basedir=$(pwd)

source env.sh
# Build the mres binary from its own Makefile (pattern rule -> ./bin/).
make -C /usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4 Mobius_mesons_xt_claude
BIN=/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/bin/Mobius_mesons_xt_claude

# Domain-wall height (fixed for this ensemble set).
# M5=1.5

# Ensembles to process (index-aligned arrays) -- the two light ensembles.
# masses=(0.01     0.05)
# massstrs=(0p0100 0p0500)
# betastrs=(10p800 10p840)

# 2026-12-16 (user, plan Grid/scripts/mres_24c_impl_plan_claude.md): ALL six 24c ensembles at their SEA M5 (Sungwoo's
# XMLs: 1.8 for m0.1 / m0.4, 1.5 otherwise); 20 configs EVENLY SPACED over the analysis span of each ensemble
# (index round(k (N-1)/19), k = 0..19, of the analysis config list; Sungwoo's configs only, no continuation configs);
# output into the DEDICATED dir obs_mres_2448/b.._m../ (old m0.01 / m0.05 files in the meson obs dirs untouched).
masses=(0.01     0.05     0.1      0.2      0.3      0.4)
massstrs=(0p0100 0p0500   0p1000   0p2000   0p3000   0p4000)
betastrs=(10p800 10p840   10p865   10p990   11p035   11p045)
m5s=(1.5         1.5      1.8      1.5      1.5      1.8)
clists=(
  "160 192 224 256 284 316 348 380 412 444 472 504 536 568 600 632 660 692 724 756"
  "500 580 660 740 824 904 984 1064 1144 1224 1308 1388 1468 1548 1628 1708 1792 1872 1952 2032"
  "1000 1200 1400 1560 1760 1960 2160 2360 2520 2720 2920 3120 3280 3480 3680 3880 4080 4240 4440 4640"
  "1000 1200 1400 1600 1760 1960 2160 2360 2560 2760 2920 3120 3320 3520 3720 3920 4080 4280 4480 4680"
  "1000 1400 1720 2120 2440 2840 3160 3560 3960 4280 4680 5000 5400 5800 6120 6520 6840 7240 7560 7960"
  "1000 1480 1960 2440 2920 3320 3800 4280 4760 5240 5720 6200 6680 7160 7640 8040 8520 9000 9480 9960"
)
ONLY=${ONLY:-}               # empty = all six; else the array index (0 = m0.01 ... 5 = m0.4)
DRYRUN=${DRYRUN:-0}          # 1 = print the flux command, do not submit

script=submit_mres_tuolumne_claude.sh

jmax=${#masses[@]}
for((j=0;j<$jmax;j++))
do
    cd ${basedir}
    if [ -n "${ONLY}" ] && [ "${ONLY}" != "${j}" ]; then
        continue
    fi

    mass=${masses[$j]}
    M5=${m5s[$j]}
    CLIST=${clists[$j]}
    massstr=${massstrs[$j]}
    betastr=${betastrs[$j]}

    cfgfilename="conf_nc4nf1_2448_b${betastr}_m${massstr}"
    latdir="/p/lustre5/matsumoto5/conf_nc4nf1_2448/${cfgfilename}"
    # obsdir="/p/lustre5/matsumoto5/obs_nc4nf1_2448/obs_nc4nf1_2448_b${betastr}_m${massstr}"
    obsdir="/p/lustre5/matsumoto5/obs_mres_2448/b${betastr}_m${massstr}"

    rundir=$obsdir
    mkdir -p ${rundir}
    cp $script $rundir
    cd ${rundir}

    # auto-chain (mirrors conn/disc): queue BEHIND any still-active same-name mres job so a
    # re-run never races. Optional explicit predecessor: pass a jobid as $1.
    jobname=mres_${betastr}_${massstr}
    deps=""
    for id in $(flux jobs --filter=pending,running --no-header --format="{id.dec} {name}" 2>/dev/null | awk -v n="$jobname" '$2==n{print $1}'); do
        deps="${deps} --dependency=afterany:${id}"
    done
    if [ "$#" -eq 1 ]; then
        deps="${deps} --dependency=afterany:$1"
    fi

    echo "submitting mres ${cfgfilename} (M5 ${M5}, 20 cfgs ${CLIST%% *}..${CLIST##* }) -> ${obsdir} as ${jobname}${deps:+ (deps:${deps# })}"
    # flux batch --job-name=${jobname} ${deps} --env=BIN=$BIN --env=M5=$M5 --env=mass=$mass --env=cfgfilename=$cfgfilename --env=latdir=$latdir --env=obsdir=$obsdir $script
    if [ "${DRYRUN}" = "1" ]; then
        echo "DRYRUN: flux batch --job-name=${jobname} ${deps} --env=M5=$M5 --env=mass=$mass --env=CLIST=\"${CLIST}\" ... $script"
        continue
    fi
    flux batch --job-name=${jobname} ${deps} --env=BIN=$BIN --env=M5=$M5 --env=mass=$mass --env=cfgfilename=$cfgfilename --env=latdir=$latdir --env=obsdir=$obsdir "--env=CLIST=${CLIST}" $script
done
