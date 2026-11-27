#!/bin/bash
# check_meson_32c_claude.sh
# Status check of the 32c meson measurements (plan meson_32c_impl_plan_claude.md, commands
# meson_32c_submit_commands_claude.md). Read-only: lists, greps and counts; submits / changes nothing.
# Usage (tuolumne login):  bash check_meson_32c_claude.sh     -> also written to check_meson_32c_claude.log
#   1. light LMA NEV=100 TIMING vs plain reference (32 nodes): eigensolve wall, 4-group solve walls, errors
#   2. connected: mesons_conn.<conf>.h5 count per ensemble + dataset count of the newest file
#   3. heavy disc: configs done per (hit, ensemble) + links still needed at the measured configs/job
# Then paste check_meson_32c_claude.log back.

set -u
LOG=check_meson_32c_claude.log
SCR=/usr/workspace/lsd/matsumoto5/su4_32c/Grid/scripts
OBS=/p/lustre5/matsumoto5/obs_nc4nf1_3264
LMA=/p/lustre5/matsumoto5/lma_nc4nf1_3264

{
echo "===== check_meson_32c $(date) ====="

echo "===== 1. light LMA TIMING (lma32_prod_*) and plain references (disc32_mp_* in ${SCR}) ====="
for f in ${SCR}/lma32_prod_* ${SCR}/disc32_mp_* ${SCR}/plainref32_*; do
    [ -f "${f}" ] || continue
    echo "--- ${f##*/}"
    grep -E "knobs:|latdir|conf_min|BuildLowModes wall|using Nuse|Nconv|TIMING|took|--start|--end|ERROR|assert|Abort|hipError|out of memory|CpuPtr|blocker" "${f}"
done

echo "===== 2. connected: mesons_conn.*.h5 per ensemble ====="
for d in ${OBS}/obs_nc4nf1_3264_b10p800_m0p0100 ${OBS}/obs_nc4nf1_3264_b10p840_m0p0500 ${OBS}/obs_nc4nf1_3264_b10p865_m0p1000 \
         ${OBS}/obs_nc4nf1_3264_b10p990_m0p2000 ${OBS}/obs_nc4nf1_3264_b11p035_m0p3000 ${OBS}/obs_nc4nf1_3264_b11p045_m0p4000; do
    n=$(ls ${d}/mesons_conn.*.h5 2>/dev/null | wc -l)
    newest=$(ls -t ${d}/mesons_conn.*.h5 2>/dev/null | head -1)
    nds=0
    if [ -n "${newest}" ]; then
        nds=$(h5ls -r ${newest} 2>/dev/null | wc -l)
    fi
    echo "${d##*/}: ${n} h5 files; newest ${newest##*/} has ${nds} datasets"
    ls -t ${d}/meson32_loop_* 2>/dev/null | head -1 | while read lf; do
        echo "   log ${lf##*/}: $(grep -c -E 'ERROR|Abort|hipError|out of memory' ${lf}) error lines; last: $(tail -n 1 ${lf})"
    done
done

echo "===== 3. heavy disc: configs done per (hit, ensemble); links needed at k cfgs/job ====="
# k = configs per 8 h job from the measured timing (m0.1 6, m0.2 8, m0.3 10, m0.4 11); ONLY index for the driver
for entry in "0 10p865_m0p1000 6 99" "1 10p990_m0p2000 8 100" "2 11p035_m0p3000 10 100" "3 11p045_m0p4000 11 100"; do
    set -- ${entry}
    only=$1
    tag=$2
    k=$3
    ntot=$4
    for h in 0 1; do
        d=${OBS}/obs_nc4nf1_3264_b${tag}
        if [ ${h} -ge 1 ]; then
            d=${d}_hit${h}
        fi
        done_n=$(ls ${d}/traces.g5.* 2>/dev/null | wc -l)
        left=$(( ntot - done_n ))
        need=$(( (left + k - 1) / k ))
        if [ ${left} -le 0 ]; then
            need=0
        fi
        pend=$(flux jobs --filter=pending,running --no-header --format="{name}" 2>/dev/null | grep -c "^disc32_hit${h}_${tag%%_*}_${tag#*_m}$")
        nerr=0
        for lf in ${d}/disc32_mp_*; do
            [ -f "${lf}" ] || continue
            c=$(grep -c -E "ERROR|Abort|hipError|out of memory" ${lf})
            nerr=$(( nerr + c ))
        done
        echo "hit${h} ${tag} (ONLY=${only}): ${done_n}/${ntot} cfgs done, ${pend} links queued, ${need} more links needed (k=${k}), error lines in logs: ${nerr}"
    done
done

echo "===== 3b. heavy disc: per-config wall from the production logs ('conf N took Xs') + tail of the newest log ====="
for tag in 10p865_m0p1000 10p990_m0p2000 11p035_m0p3000 11p045_m0p4000; do
    for suf in "" "_hit1"; do
        d=${OBS}/obs_nc4nf1_3264_b${tag}${suf}
        ts=$(cat ${d}/disc32_mp_* 2>/dev/null | sed -n 's/.*conf [0-9]* took \([0-9]*\)s.*/\1/p' | sort -n)
        nt=$(echo "${ts}" | grep -c .)
        med=$(echo "${ts}" | awk 'NF{a[++n]=$1} END{if(n) print a[int((n+1)/2)]; else print "-"}')
        mx=$(echo "${ts}" | tail -1)
        echo "${tag}${suf}: ${nt} configs timed, median ${med} s, max ${mx} s"
        lf=$(ls -t ${d}/disc32_mp_* 2>/dev/null | head -1)
        if [ -n "${lf}" ]; then
            echo "   newest log ${lf##*/}, last 3 lines:"
            tail -n 3 ${lf} | sed 's/^/      /'
        fi
    done
done
d=${OBS}/obs_nc4nf1_3264_b10p800_m0p0100
lf=$(ls -t ${d}/meson32_loop_* 2>/dev/null | head -1)
if [ -n "${lf}" ]; then
    echo "conn m0.01 newest log ${lf##*/}: $(grep -c 'blocker' ${lf}) blocker lines; $(grep -E 'blocker' ${lf} | tail -1)"
fi

echo "===== 4. LMA output dirs (production not started yet) ====="
ls -d ${LMA}/* 2>/dev/null
echo "===== done ====="
} 2>&1 | tee ${LOG}
