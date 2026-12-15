#!/bin/bash
# extract_sungwoo_logxml_finiteT_claude.sh  (run on oslic, needs hsi / htar)
# Extract ONLY the XML members of Sungwoo's archived logxml tars for the finite-T ensemble sets
#   /proj/lsd/SU4_sdm/{conf_nc4nf1_248, conf_nc4nf1_248_v4, conf_nc4nf1_328, conf_nc4nf1_328_v4, M5_1.8}/<ens>/logxml.*.tar
# each ensemble (and each logxml tar) into its OWN directory:
#   /p/lustre5/matsumoto5/sungwoo_logxml_finiteT/<set>/<ens>/<tar name without .tar>/...
# Purpose: sea M5 / beta / mass / Ls / b / c / integrator per stream (24c finding: m0.1 and m0.4 used M5 1.8; plan
# Grid/scripts/hmc_24c_retune_impl_plan_claude.md, 5.2 RESULT item 7). Reads HPSS, writes only under the new OUT dir.
# Ensembles with no logxml tar are reported (WARNING) and skipped. Resumable: an ensemble/tar whose output dir already
# holds XMLs is skipped.
# Usage (oslic):  bash extract_sungwoo_logxml_finiteT_claude.sh            (all sets)
#                 SETS="conf_nc4nf1_248" bash extract_sungwoo_logxml_finiteT_claude.sh   (subset)
set -u
HPSS=/proj/lsd/SU4_sdm
OUT=/p/lustre5/matsumoto5/sungwoo_logxml_finiteT
SETS=${SETS:-"conf_nc4nf1_248 conf_nc4nf1_248_v4 conf_nc4nf1_328 conf_nc4nf1_328_v4 M5_1.8"}
mkdir -p ${OUT}
LOG=${OUT}/extract_claude.log
echo "=== START $(date)  SETS=${SETS}" | tee -a ${LOG}

for set in ${SETS}; do
  echo "=== SET ${set} $(date)" | tee -a ${LOG}
  hsi -q ls -l ${HPSS}/${set}/ 2>&1 | tee -a ${LOG} > ${OUT}/listing_${set}_claude.txt
  # entries of the set dir (basename of the last field); sub-dirs are the ensembles
  entries=$(grep -E "^d" ${OUT}/listing_${set}_claude.txt | awk '{print $NF}' | sed -E 's|.*/||')
  if [ -z "${entries}" ]; then
    echo "WARNING: no sub-directories listed in ${HPSS}/${set}/" | tee -a ${LOG}
  fi
  for ens in ${entries}; do
    tars=$(hsi -q ls -1 ${HPSS}/${set}/${ens}/ 2>&1 | grep -oE "logxml[^ /]*\.tar$")
    if [ -z "${tars}" ]; then
      echo "WARNING: ${set}/${ens}: no logxml tar" | tee -a ${LOG}
      continue
    fi
    for tarname in ${tars}; do
      dest=${OUT}/${set}/${ens}/${tarname%.tar}
      if [ -d "${dest}" ] && [ -n "$(find ${dest} -name '*.xml' -print -quit)" ]; then
        echo "${set}/${ens}/${tarname}: already extracted, skip" | tee -a ${LOG}
        continue
      fi
      mkdir -p ${dest}
      cd ${dest}
      htar -tf ${HPSS}/${set}/${ens}/${tarname} 2>/dev/null | awk '{print $NF}' | grep -E "\.xml$" > xml_members_claude.txt
      nx=$(wc -l < xml_members_claude.txt)
      if [ "${nx}" -eq 0 ]; then
        echo "WARNING: ${set}/${ens}/${tarname}: no xml members" | tee -a ${LOG}
        continue
      fi
      xargs -a xml_members_claude.txt -n 200 htar -xf ${HPSS}/${set}/${ens}/${tarname} > /dev/null 2>&1
      echo "${set}/${ens}/${tarname}: ${nx} xml members, extracted $(find . -name '*.xml' | wc -l)" | tee -a ${LOG}
    done
  done
done
echo "=== DONE $(date)" | tee -a ${LOG}
