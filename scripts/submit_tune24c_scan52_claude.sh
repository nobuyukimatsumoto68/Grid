#!/bin/bash
#
# submit_tune24c_scan52_claude.sh
# 24c HMC retune, scan 5.2 (step sizes), batch 1 (plan Grid/scripts/hmc_24c_retune_impl_plan_claude.md, Sec. 7
# "5.2 batch 1"; user GO 2026-12-15: m0.01 both force tolerances, m0.3 / m0.4 now with hbmix).
# One run_hmc_tune24c_claude.sh call per stream x setting = one pdebug job (2 nodes, 60 min); 19 jobs, ~38 node-h.
# Every setting of a stream starts from the SAME production seed (lat + rng), so the first trajectory has the same
# momenta in all settings of that stream (paired dH vs N_MD).
# Already done in 5.1 (not resubmitted): m0p0100 hbmix (16/10), m0p0100 hbftol1e-7 (16/10), m0p0500 hbmix (16/10),
# m0p1000 hbmix (16/10).
# Setting names: <solver>_md<N_MD>_gm<GAUGE_MULT>.
#   hbmix      = MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5 (force tol 1e-6)
#   hbftol1e-7 = hbmix + HMC_FORCE_TOL=1e-7
# Run on tuolumne from su4_32c/Grid/scripts:  bash submit_tune24c_scan52_claude.sh
# DRYRUN=1 bash submit_tune24c_scan52_claude.sh prints the flux commands only.

set -u

export DRYRUN=${DRYRUN:-0}

HB="MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5"
HBF7="MP_HEATBATH=1 MP_INNER_TOL_ACTION=1e-5 HMC_FORCE_TOL=1e-7"

# m0.01: hbmix (force tol 1e-6)
env ${HB} STREAM=m0p0100 SETTING=hbmix_md14_gm10 MDSTEPS=14 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p0100 SETTING=hbmix_md12_gm10 MDSTEPS=12 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p0100 SETTING=hbmix_md16_gm6 MDSTEPS=16 GAUGE_MULT=6 bash run_hmc_tune24c_claude.sh

# m0.01: hbftol1e-7 (force tol 1e-7)
env ${HBF7} STREAM=m0p0100 SETTING=hbftol1e-7_md14_gm10 MDSTEPS=14 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HBF7} STREAM=m0p0100 SETTING=hbftol1e-7_md12_gm10 MDSTEPS=12 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HBF7} STREAM=m0p0100 SETTING=hbftol1e-7_md10_gm10 MDSTEPS=10 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HBF7} STREAM=m0p0100 SETTING=hbftol1e-7_md16_gm6 MDSTEPS=16 GAUGE_MULT=6 bash run_hmc_tune24c_claude.sh

# m0.05: hbmix
env ${HB} STREAM=m0p0500 SETTING=hbmix_md12_gm10 MDSTEPS=12 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p0500 SETTING=hbmix_md10_gm10 MDSTEPS=10 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p0500 SETTING=hbmix_md12_gm6 MDSTEPS=12 GAUGE_MULT=6 bash run_hmc_tune24c_claude.sh

# m0.1: hbmix
env ${HB} STREAM=m0p1000 SETTING=hbmix_md12_gm10 MDSTEPS=12 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p1000 SETTING=hbmix_md10_gm10 MDSTEPS=10 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p1000 SETTING=hbmix_md12_gm6 MDSTEPS=12 GAUGE_MULT=6 bash run_hmc_tune24c_claude.sh

# m0.3: hbmix, continuation settings (originals' XML settings added later, plan Sec. 8 Q3)
env ${HB} STREAM=m0p3000 SETTING=hbmix_md16_gm10 MDSTEPS=16 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p3000 SETTING=hbmix_md12_gm10 MDSTEPS=12 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p3000 SETTING=hbmix_md10_gm10 MDSTEPS=10 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh

# m0.4: hbmix, continuation settings
env ${HB} STREAM=m0p4000 SETTING=hbmix_md16_gm10 MDSTEPS=16 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p4000 SETTING=hbmix_md12_gm10 MDSTEPS=12 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
env ${HB} STREAM=m0p4000 SETTING=hbmix_md10_gm10 MDSTEPS=10 GAUGE_MULT=10 bash run_hmc_tune24c_claude.sh
