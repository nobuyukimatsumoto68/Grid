#!/bin/bash
# archive_m0p1_cont_m5wrong_claude.sh  (run on tuolumne / oslic)
# Move the 24c m0.1 CONTINUATION checkpoints with traj > 4640 (generated 2026-10 at M5 1.5; Sungwoo's m0.1 stream is
# M5 1.8; user 2026-12-15: "archive traj 4641-4880") out of the continuation stream dir into an archive dir, so the
# production driver resumes from Sungwoo's lat.4640 (the seed copy in the stream dir). MOVE only (mv -n: never
# overwrites); nothing is deleted. Logs / XML / scripts stay in the stream dir.
# Plan: Grid/scripts/hmc_24c_retune_impl_plan_claude.md, 5.2 RESULT items 6-7, Sec. 8 Q5.
# Usage: bash archive_m0p1_cont_m5wrong_claude.sh          (dry run: list only)
#        DO_MOVE=1 bash archive_m0p1_cont_m5wrong_claude.sh (move)
set -u
CFG=conf_nc4nf1_2448_b10p865_m0p1000
SRC=/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont/${CFG}
DST=/p/lustre5/matsumoto5/conf_nc4nf1_2448_cont_archive_M5wrong/${CFG}
KEEP_MAX=4640
DO_MOVE=${DO_MOVE:-0}

if [ ! -d "${SRC}" ]; then
    echo "ERROR: ${SRC} not found" >&2
    exit 1
fi
if [ ! -f "${SRC}/${CFG}_lat.${KEEP_MAX}" ] || [ ! -f "${SRC}/${CFG}_rng.${KEEP_MAX}" ]; then
    echo "ERROR: ${SRC} has no lat/rng.${KEEP_MAX} (the resume point); stopping" >&2
    exit 1
fi

files=""
for f in ${SRC}/${CFG}_lat.* ${SRC}/${CFG}_rng.*; do
    t=${f##*.}
    case "${t}" in
        ''|*[!0-9]*) continue ;;
    esac
    if [ "${t}" -gt "${KEEP_MAX}" ]; then
        files="${files} ${f}"
    fi
done
n=$(echo ${files} | wc -w)
echo "${n} files with traj > ${KEEP_MAX} in ${SRC}:"
for f in ${files}; do
    echo "  $(basename ${f})"
done
if [ "${DO_MOVE}" != "1" ]; then
    echo "dry run; DO_MOVE=1 to move them to ${DST}"
    exit 0
fi
mkdir -p ${DST}
for f in ${files}; do
    mv -n ${f} ${DST}/
done
left=0
for f in ${files}; do
    if [ -e "${f}" ]; then
        left=$((left + 1))
        echo "NOT MOVED (exists in ${DST}?): ${f}"
    fi
done
echo "moved $((n - left)) of ${n} to ${DST}"
echo "latest checkpoint now in ${SRC}: $(ls ${SRC}/${CFG}_lat.* | sed 's/.*\.//' | sort -n | tail -n1)"
