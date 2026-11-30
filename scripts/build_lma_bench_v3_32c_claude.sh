#!/bin/bash
# build_lma_bench_v3_32c_claude.sh
# Builds disc_lma_estimator_bench_v3_claude on tuolumne (plan Grid/examples/disc_lma_32c_bench_impl_plan_claude.md,
# chunk 2) against the production Grid build su4_32c/build. SELF-CONTAINED (2026-11-30): compiles with grid-config
# directly, the same recipe as Grid_sdm_build/compile_two_baryon_claude.sh (Grid's CXXLINK rule: object before libs;
# Grid source tree first on the include path; build/Grid for Config.h), so only the Grid repo needs to be pulled.
# No Make.inc / automake change. Binary -> su4_32c/Grid/examples/bin/disc_lma_estimator_bench_v3_claude.
# Run yourself on the login node (Claude does not compile):  bash build_lma_bench_v3_32c_claude.sh
# Log -> build_lma_bench_v3_32c_claude.log. No rm.

set -u

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
GRID=${ROOT}/build
GRID_SRC=${ROOT}/Grid
LOG=${ROOT}/Grid/scripts/build_lma_bench_v3_32c_claude.log
SRC=${ROOT}/Grid/examples/disc_lma_estimator_bench_v3_claude.cc
BIN_DIR=${ROOT}/Grid/examples/bin
BIN=${BIN_DIR}/disc_lma_estimator_bench_v3_claude

{
  echo "############ start $(date) ############"
  source ${ROOT}/env.sh
  CONFIG=${GRID}/grid-config
  if [ -f "${GRID}/bin/grid-config" ]; then
      CONFIG=${GRID}/bin/grid-config
  fi
  [ -f "${CONFIG}" ] || { echo "FAILED: grid-config not found under ${GRID}"; exit 1; }
  [ -f "${SRC}" ] || { echo "FAILED: source not found: ${SRC} (git pull the Grid repo)"; exit 1; }
  CXX="$(${CONFIG} --cxx)"
  CXXFLAGS="$(${CONFIG} --cxxflags)"
  LDFLAGS="$(${CONFIG} --ldflags)"
  LIBS="$(${CONFIG} --libs)"
  CXXFLAGS="-I${GRID_SRC} ${CXXFLAGS}"
  if [ -f "${GRID}/Grid/Config.h" ]; then
      CXXFLAGS="-I${GRID}/Grid ${CXXFLAGS}"
  fi
  mkdir -p ${BIN_DIR}
  echo "Compiler : ${CXX}"
  echo "Source   : ${SRC}"
  echo "Output   : ${BIN}"
  ${CXX} ${CXXFLAGS} ${LDFLAGS} "${SRC}" ${LIBS} -o "${BIN}" || { echo "FAILED: compile"; exit 1; }
  ls -l ${BIN} || { echo "FAILED: binary missing"; exit 1; }
  echo "BUILD OK"
  echo "############ end $(date) ############"
} 2>&1 | tee ${LOG}
