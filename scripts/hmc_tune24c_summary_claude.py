#!/usr/bin/env python3
# hmc_tune24c_summary_claude.py
#
# Summary of the 24c HMC pdebug TUNING runs (plan Grid/scripts/hmc_24c_retune_impl_plan_claude.md, chunk 2). Reads the
# pulled tune tree <root>/<stream>/<setting>/ (job logs hmc_tune24c_<id> + settings_claude.txt, written by
# run_hmc_tune24c_claude.sh / submit_hmc_tune24c_tuolumne_claude.sh) and prints, per stream x setting:
#   - trajectories, t_traj (mean, error), dH of the FIRST trajectory (v5-vs-v6 reproduction check on the same seed);
#   - <dH^2>, predicted acceptance P = erfc(sqrt(<dH^2>/8)) (Gaussian dH with <dH> = <dH^2>/2; M. Creutz, Phys. Rev. D38
#     (1988) 1228), counted acceptance, <exp(-dH)> (should be ~1);
#   - solver work per trajectory: plain double CG solves + iterations (heatbath / action, outside mixed blocks); mixed
#     solves split into "action" (outer tolerance <= 1e-8) and "force", with single-precision inner iterations, double
#     outer HermOps (restarts + 1) and final double patch-up iterations;
#   - c_sp = (single time per inner iteration) / (double time per double iteration), median over mixed blocks, from the
#     block timings ("Total time", "Inner CG total", "Precision change"); double-equivalent HermOps per trajectory
#     N_eq = c_sp * n_single + n_double (n_double = plain + outer + final).
# One CG iteration = one HermOp of the Schur operator. Logs of one setting are ordered by their "--start" epoch.
#
# Usage (repo root after the pull): python3 Grid/scripts/hmc_tune24c_summary_claude.py [--root hmc_tune24c_claude]
# Output: <root>/hmc_tune24c_summary_claude.txt

import argparse
import glob
import math
import os
import re
import numpy as np

RE_DH = re.compile(r"Total H after trajectory\s*=\s*\S+\s+dH\s*=\s*(\S+)")
RE_ACC = re.compile(r"Metropolis_test -- (ACCEPTED|REJECTED)")
RE_TT = re.compile(r"Total time for trajectory \(s\):\s*([0-9.]+)")
RE_MPSTART = re.compile(r"Starting mixed precision CG with outer tolerance (\S+) and inner tolerance (\S+)")
RE_MPEND = re.compile(r"MixedPrecisionConjugateGradient: Inner CG iterations (\d+) Restarts (\d+) Final CG iterations (\d+)")
RE_MPTIME = re.compile(r"MixedPrecisionConjugateGradient: Total time (\S+) s Precision change (\S+) s Inner CG total (\S+) s")
RE_CG = re.compile(r"ConjugateGradient Converged on iteration (\d+)")
RE_START = re.compile(r"^--start .* (\d+)\s*$")
RE_V6 = re.compile(r"v6 solver settings: (.*)$")
ACTION_TOL_MAX = 1e-8


def new_traj():
  return {"plain_n": 0, "plain_it": 0, "act_n": 0, "act_in": 0, "act_out": 0, "act_fin": 0,
          "frc_n": 0, "frc_in": 0, "frc_out": 0, "frc_fin": 0, "dH": None, "acc": None, "t": None}


def parse_log(path):
  """list of trajectory dicts (complete ones only), c_sp samples, start epoch, v6 settings line."""
  trajs = []
  csp = []
  cur = new_traj()
  in_mp = False
  mp_kind = None
  start = None
  v6 = ""
  for line in open(path, errors="ignore"):
    m = RE_START.search(line)
    if m and start is None:
      start = int(m.group(1))
    m = RE_V6.search(line)
    if m:
      v6 = m.group(1).strip()
    m = RE_MPSTART.search(line)
    if m:
      in_mp = True
      mp_kind = "act" if float(m.group(1)) <= ACTION_TOL_MAX else "frc"
      continue
    m = RE_MPEND.search(line)
    if m and in_mp:
      ni = int(m.group(1))
      nr = int(m.group(2))
      nf = int(m.group(3))
      cur[mp_kind + "_n"] += 1
      cur[mp_kind + "_in"] += ni
      cur[mp_kind + "_out"] += nr + 1
      cur[mp_kind + "_fin"] += nf
      last_block = (ni, nr + 1 + nf)
      continue
    m = RE_MPTIME.search(line)
    if m and in_mp:
      ttot = float(m.group(1))
      tpc = float(m.group(2))
      tin = float(m.group(3))
      ni, nd = last_block
      if ni > 0 and nd > 0 and ttot - tin - tpc > 0:
        csp.append((tin / ni) / ((ttot - tin - tpc) / nd))
      in_mp = False
      continue
    m = RE_CG.search(line)
    if m and not in_mp:
      cur["plain_n"] += 1
      cur["plain_it"] += int(m.group(1))
      continue
    m = RE_DH.search(line)
    if m:
      cur["dH"] = float(m.group(1))
      continue
    m = RE_ACC.search(line)
    if m:
      cur["acc"] = (m.group(1) == "ACCEPTED")
      continue
    m = RE_TT.search(line)
    if m:
      cur["t"] = float(m.group(1))
      if cur["dH"] is not None:
        trajs.append(cur)
      cur = new_traj()
  return trajs, csp, start, v6


def mean_err(x):
  x = np.asarray(x, dtype=float)
  if len(x) == 0:
    return float("nan"), float("nan")
  if len(x) == 1:
    return float(x[0]), float("nan")
  return float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x)))


def summarize(sdir):
  logs = sorted(glob.glob(os.path.join(sdir, "hmc_tune24c_*")))
  parsed = []
  for p in logs:
    tr, cs, st, v6 = parse_log(p)
    parsed.append((st if st is not None else 0, p, tr, cs, v6))
  parsed.sort()
  trajs = [t for x in parsed for t in x[2]]
  csp = [c for x in parsed for c in x[3]]
  v6 = next((x[4] for x in parsed if x[4]), "")
  rec = ""
  rp = os.path.join(sdir, "settings_claude.txt")
  if os.path.exists(rp):
    rec = open(rp).read().strip()
  out = {"ntraj": len(trajs), "nlogs": len(logs), "rec": rec, "v6": v6}
  if not trajs:
    return out
  dh = np.array([t["dH"] for t in trajs])
  out["t"] = mean_err([t["t"] for t in trajs])
  out["dH1"] = trajs[0]["dH"]
  out["dH2"] = float(np.mean(dh ** 2))
  out["pacc"] = math.erfc(math.sqrt(out["dH2"] / 8.0))
  acc = [t["acc"] for t in trajs if t["acc"] is not None]
  out["acc"] = (sum(acc) / len(acc)) if acc else float("nan")
  out["expdH"] = float(np.mean(np.exp(-dh)))
  n = len(trajs)
  for k in ("plain_n", "plain_it", "act_n", "act_in", "act_out", "act_fin", "frc_n", "frc_in", "frc_out", "frc_fin"):
    out[k] = sum(t[k] for t in trajs) / n
  out["csp"] = float(np.median(csp)) if csp else float("nan")
  nsingle = out["act_in"] + out["frc_in"]
  ndouble = out["plain_it"] + out["act_out"] + out["act_fin"] + out["frc_out"] + out["frc_fin"]
  out["nsingle"] = nsingle
  out["ndouble"] = ndouble
  out["neq"] = out["csp"] * nsingle + ndouble if np.isfinite(out["csp"]) else float("nan")
  return out


def main():
  a = argparse.ArgumentParser()
  a.add_argument("--root", default="hmc_tune24c_claude")
  args = a.parse_args()
  lines = []
  for stream in sorted(os.listdir(args.root)) if os.path.isdir(args.root) else []:
    sp = os.path.join(args.root, stream)
    if not os.path.isdir(sp):
      continue
    lines.append("== %s" % stream)
    for setting in sorted(os.listdir(sp)):
      sdir = os.path.join(sp, setting)
      if not os.path.isdir(sdir):
        continue
      r = summarize(sdir)
      lines.append("-- %s  (%d logs, %d complete trajectories)" % (setting, r["nlogs"], r["ntraj"]))
      lines.append("   settings: %s" % (r["rec"] or "(no settings_claude.txt)"))
      if r["v6"]:
        lines.append("   v6 print: %s" % r["v6"])
      if r["ntraj"] == 0:
        continue
      lines.append("   t_traj %.1f(%.1f) s | first-traj dH %.6g | <dH^2> %.4g -> predicted acc %.3f | counted acc %.3f | <exp(-dH)> %.3f"
                   % (r["t"][0], r["t"][1], r["dH1"], r["dH2"], r["pacc"], r["acc"], r["expdH"]))
      lines.append("   per traj: plain double %.1f solves / %.0f it | mixed action %.1f solves: %.0f single + %.0f outer + %.0f final"
                   " | mixed force %.1f solves: %.0f single + %.0f outer + %.0f final"
                   % (r["plain_n"], r["plain_it"], r["act_n"], r["act_in"], r["act_out"], r["act_fin"],
                      r["frc_n"], r["frc_in"], r["frc_out"], r["frc_fin"]))
      lines.append("   HermOps per traj: single %.0f, double %.0f; c_sp %.3f -> double-equivalent %.0f"
                   % (r["nsingle"], r["ndouble"], r["csp"], r["neq"]))
  text = "\n".join(lines) if lines else "no tune tree under %s" % args.root
  print(text)
  if os.path.isdir(args.root):
    with open(os.path.join(args.root, "hmc_tune24c_summary_claude.txt"), "w") as fh:
      fh.write(text + "\n")


if __name__ == "__main__":
  main()
