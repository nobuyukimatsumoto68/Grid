#!/bin/bash
# extract_sungwoo_logxml_all_claude.sh  (run on oslic, needs hsi / htar)
# Extract Sungwoo's archived HMC XML + logs for ALL six 24c production ensembles, each into its OWN directory
# (the logxml tars all unpack to xml/ + log_elcap/, so a shared directory mixes streams).
# Purpose: sea action per stream (M5, beta, mass, Ls, b, c, integrator) after the m0.4 (M5 1.8) and m0.1 (plaquette
# step at traj 4640 -> 4660 under our continuation) findings; plan Grid/scripts/hmc_24c_retune_impl_plan_claude.md.
# Writes only under /p/lustre5/matsumoto5/sungwoo_logxml_2448_byens/ (new); reads HPSS.
set -u
HPSS=/proj/lsd/SU4_sdm/conf_nc4nf1_2448
OUT=/p/lustre5/matsumoto5/sungwoo_logxml_2448_byens
LOG=${OUT}/extract_claude.log
mkdir -p ${OUT}
for e in conf_nc4nf1_2448_b10p800_m0p0100 conf_nc4nf1_2448_b10p840_m0p0500 conf_nc4nf1_2448_b10p865_m0p1000 \
         conf_nc4nf1_2448_b10p990_m0p2000 conf_nc4nf1_2448_b11p035_m0p3000 conf_nc4nf1_2448_b11p045_m0p4000; do
  echo "=== ${e} $(date)" | tee -a ${LOG}
  tarname=$(hsi -q ls -1 ${HPSS}/${e}/ 2>&1 | grep -oE "logxml\.[^ /]*\.tar$" | head -n1)
  if [ -z "${tarname}" ]; then
    echo "WARNING: no logxml tar found in ${HPSS}/${e}/" | tee -a ${LOG}
    continue
  fi
  echo "tar: ${tarname}" | tee -a ${LOG}
  mkdir -p ${OUT}/${e}
  cd ${OUT}/${e}
  htar -xf ${HPSS}/${e}/${tarname} 2>&1 | tail -n 3 | tee -a ${LOG}
  echo "xml files: $(find . -name '*.xml' | wc -l)" | tee -a ${LOG}
done
echo "=== other HPSS dirs (32c 3264 stream? M5_1.8?) $(date)" | tee -a ${LOG}
hsi -q ls -l /proj/lsd/SU4_sdm/ 2>&1 | tee -a ${LOG}
hsi -q ls -l /proj/lsd/SU4_sdm/M5_1.8/ 2>&1 | tee -a ${LOG}
hsi -q ls -l /proj/lsd/SU4_sdm/backup_rundir/ 2>&1 | tee -a ${LOG}
echo "=== DONE $(date)" | tee -a ${LOG}
