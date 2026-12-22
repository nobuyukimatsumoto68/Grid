#!/bin/bash
# check_restart24c_claude.sh  (run on tuolumne / oslic; read only)
# Summary of the 24c continuation streams after the 2026-12-15 restart (v6 hbmix, M5 per stream; plan
# Grid/scripts/hmc_24c_retune_impl_plan_claude.md Sec. 7 "Production restart"). Per stream: XML M5 / MDsteps, latest
# checkpoint, and for each hmc_prod24c_* log of the restart (newer than the template copy): resume line, blocker
# line, trajectory range, ACCEPTED / REJECTED counts, mean s/traj, last dH.
# Usage: bash check_restart24c_claude.sh
set -u
TOP=/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont
for cfg in conf_nc4nf1_2448_b10p800_m0p0100 conf_nc4nf1_2448_b10p840_m0p0500 conf_nc4nf1_2448_b10p865_m0p1000; do
    d=${TOP}/${cfg}
    echo "=================== ${cfg}"
    echo "XML (comments stripped): $(sed 's/<!--.*-->//' ${d}/ip_hmc_mobius_24c_claude.xml | grep -hoE '<M5>[^<]*</M5>|<MDsteps>[^<]*</MDsteps>' | paste -sd' ')"
    echo "latest checkpoint: $(ls ${d}/${cfg}_lat.* 2>/dev/null | sed 's/.*\.//' | sort -n | tail -n1)"
    for f in $(ls -tr ${d}/hmc_prod24c_* 2>/dev/null | tail -n 3); do
        echo "--- $(basename ${f})"
        grep -hE "^resume:|^blocker:|binary:" ${f}
        first=$(grep -hoE "Plaquette: \[ [0-9]+ \]" ${f} | head -n1 | grep -oE "[0-9]+")
        last=$(grep -hoE "Plaquette: \[ [0-9]+ \]" ${f} | tail -n1 | grep -oE "[0-9]+")
        echo "traj ${first:-?} .. ${last:-?} | ACCEPTED $(grep -c ACCEPTED ${f}) REJECTED $(grep -c REJECTED ${f})"
        grep -hoE "Total time for trajectory \(s\): [0-9.]+" ${f} | awk '{s+=$NF; n++} END{if(n) printf "s/traj mean %.0f over %d traj\n", s/n, n}'
        grep -hoE "dH = [-0-9.e]+" ${f} | tail -n1
    done
done
