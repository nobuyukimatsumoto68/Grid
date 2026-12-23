#!/bin/bash
# check_m5_subchains_claude.sh
# Progress of the 24c m0.1 / m0.4 valence-M5-1.8 disc sub-chains (plan meson_m5_per_ensemble_impl_plan_claude.md,
# chunk 6; commands meson_m5_submit_commands_claude.md Sec. 8). Read-only. Run on tuo from any dir:
#   bash check_m5_subchains_claude.sh
# Per sub-chain: configs done (g5 trace present) / configs in its range, plus the active flux jobs of the chains and
# the last per-config times of each sub-chain log.

set -u

OBS=/p/lustre5/matsumoto5/obs_nc4nf1_2448
# chain dir | part | CONF_MIN | CONF_MAX (exclusive) -- the Sec. 8 ranges (stride 20)
RANGES="
obs_nc4nf1_2448_b10p865_m0p1000_M5p1800 1 1000 2341
obs_nc4nf1_2448_b10p865_m0p1000_M5p1800 2 2360 3461
obs_nc4nf1_2448_b10p865_m0p1000_M5p1800 3 3480 4581
obs_nc4nf1_2448_b10p865_m0p1000_M5p1800_hit1 1 1000 2281
obs_nc4nf1_2448_b10p865_m0p1000_M5p1800_hit1 2 2300 3321
obs_nc4nf1_2448_b10p865_m0p1000_M5p1800_hit1 3 3340 4361
obs_nc4nf1_2448_b11p045_m0p4000_M5p1800 1 1000 3881
obs_nc4nf1_2448_b11p045_m0p4000_M5p1800 2 3900 6281
obs_nc4nf1_2448_b11p045_m0p4000_M5p1800 3 6300 8681
obs_nc4nf1_2448_b11p045_m0p4000_M5p1800_hit1 1 1000 2921
obs_nc4nf1_2448_b11p045_m0p4000_M5p1800_hit1 2 2940 4381
obs_nc4nf1_2448_b11p045_m0p4000_M5p1800_hit1 3 4400 5821
"

echo "==== totals (targets: m0.1 g5 180 / conn 183, m0.1_hit1 169, m0.4 g5 385 / conn 450, m0.4_hit1 242) ===="
for d in ${OBS}/obs_nc4nf1_2448_b1*_M5p1800*; do
    echo "  $(basename ${d}) g5 $(ls ${d} | grep -c '^traces\.g5\.') conn $(ls ${d} | grep -c '^mesons_conn\.')"
done

echo "==== per sub-chain (done / in range) ===="
echo "${RANGES}" | while read -r dir part cmin cmax; do
    [ -z "${dir}" ] && continue
    n_in=0
    n_done=0
    c=${cmin}
    while [ ${c} -lt ${cmax} ]; do
        n_in=$(( n_in + 1 ))
        if [ -f "${OBS}/${dir}/traces.g5.${c}" ]; then
            n_done=$(( n_done + 1 ))
        fi
        c=$(( c + 20 ))
    done
    printf "  %-46s p%s [%5s,%5s)  %4s / %4s\n" "${dir}" "${part}" "${cmin}" "${cmax}" "${n_done}" "${n_in}"
done

# 2026-12-22: a job killed at the wall while writing could leave a truncated trace that still counts as "done"
# (all 10 files exist). Every complete 24c trace is 10619328 bytes; list any other size (should print nothing).
echo "==== traces with a wrong size (expected 10619328 bytes; must be empty) ===="
for d in ${OBS}/obs_nc4nf1_2448_b1*_M5p1800*; do
    find ${d} -maxdepth 1 -name 'traces.*.*' ! -size 10619328c -printf "  %p %s bytes\n"
done

echo "==== active jobs ===="
flux jobs --filter=pending,running --no-header --format="{id.f58} {name} {status_abbrev} {runtime!F}" 2>/dev/null | grep "M5p1800"

echo "==== last per-config times per log (4-node links print NODES=4) ===="
for d in ${OBS}/obs_nc4nf1_2448_b1*_M5p1800*; do
    for f in $(ls -t ${d}/disc_mp_* 2>/dev/null | head -6); do
        echo "  $(basename ${d}) $(basename ${f}): $(grep -c ' took ' ${f}) cfgs; $(grep -E 'NODES=|CONF_MIN=' ${f} | head -2 | tr '\n' ' ')$(grep ' took ' ${f} | tail -2 | sed 's/.*conf/conf/' | tr '\n' ';')"
    done
done
