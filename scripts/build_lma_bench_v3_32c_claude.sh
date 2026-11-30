#!/bin/bash
# build_lma_bench_v3_32c_claude.sh
# Builds disc_lma_estimator_bench_v3_claude on tuolumne (plan Grid/examples/disc_lma_32c_bench_impl_plan_claude.md,
# chunk 2) with the single-file compile helper (Grid_sdm_build/compile_two_baryon_claude.sh, which now accepts an
# absolute source path) against the production Grid build su4_32c/build -- no Make.inc / automake change.
# Binary -> su4_32c/Grid/examples/bin/disc_lma_estimator_bench_v3_claude. Log -> build_lma_bench_v3_32c_claude.log.
# Run yourself on the login node (Claude does not compile):  bash build_lma_bench_v3_32c_claude.sh
# Needs the updated Grid (bench v3 source) AND Grid_sdm_build (compile helper) pulled first. No rm.

set -u

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
LOG=${ROOT}/Grid/scripts/build_lma_bench_v3_32c_claude.log
SRC=${ROOT}/Grid/examples/disc_lma_estimator_bench_v3_claude.cc

{
  echo "############ start $(date) ############"
  source ${ROOT}/env.sh
  GRID=${ROOT}/build GRID_SRC=${ROOT}/Grid bash ${ROOT}/Grid_sdm_build/compile_two_baryon_claude.sh ${SRC} || { echo "FAILED: compile"; exit 1; }
  ls -l ${ROOT}/Grid/examples/bin/disc_lma_estimator_bench_v3_claude || { echo "FAILED: binary missing"; exit 1; }
  echo "BUILD OK"
  echo "############ end $(date) ############"
} 2>&1 | tee ${LOG}
