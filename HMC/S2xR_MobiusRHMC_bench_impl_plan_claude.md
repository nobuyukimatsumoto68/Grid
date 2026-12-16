# Impl plan: Mobius DWF RHMC benchmark driver on $S^2 \times \mathbb{R}$ (QED3 Type B, LQ2)

Status: **C1 + C2 BUILT OK** (2026-12-15, `build/bench_claude/S2xR_MobiusRHMC_bench_claude`; only library warning #611 partial-override). **C3 scripts written**: `HMC/run_bench_s2xr_claude.sbatch` (opp, srun + select-GPU wrapper, logs `/lustre2/qed3/nmatsum/typeB_bench/logs/`), `HMC/submit_stageA_claude.sh` (dry run default, `--apply`; runs A1-A6 Stage A, N1-N2 Nt=256 check). **Blocked on coupling files** (pattern `COEFF_PATTERN`, default `coeff_L{L}_g2as{G}.h5`). NM answered Q1-Q3, Q6, Q12 (see the decision log).
**Stage A first: find $L_s$ from $m_\text{res}$, then Stage B: RHMC cost.** Not thorough from the start.
Driver to write: `HMC/S2xR_MobiusRHMC_bench_claude.cc` (Grid `feature/S2xR` @ 09ffa17, built in `/project/qed3/Grid/build`).
Results go to `/project/qed3/Grid/typeB_benchmark_lq2_claude.md`, which the "Grid DWF type B continuation" session reads.

## Algorithm sources (cite in the code header too)

| Method | Source |
|---|---|
| Domain wall fermions | D. B. Kaplan, hep-lat/9206013; Y. Shamir, hep-lat/9303005; V. Furman and Y. Shamir, hep-lat/9405004 |
| Mobius kernel ($b$, $c$) | R. C. Brower, H. Neff, K. Orginos, hep-lat/0409118 and arXiv:1206.5214 |
| One-flavour RHMC, PV ratio $(V^\dagger V)^{1/4}(M^\dagger M)^{-1/2}(V^\dagger V)^{1/4}$ | M. A. Clark and A. D. Kennedy, hep-lat/0608015 (Grid `OneFlavourRationalRatioS2xRPseudoFermionAction`) |
| Rational approximation | Remez algorithm, Grid `AlgRemez` (after M. A. Clark's implementation) |
| Multi-shift CG | B. Jegerlehner, hep-lat/9612014 (Grid `ConjugateGradientMultiShift`) |
| Omelyan / 2nd-order minimum-norm integrator | I. P. Omelyan, I. M. Mryglod, R. Folk, Comput. Phys. Commun. 151 (2003) 272 (Grid `MinimumNorm2`) |
| Multiple time scales (option) | J. C. Sexton and D. H. Weingarten, Nucl. Phys. B380 (1992) 665 |
| Residual mass $m_\text{res}$ | T. Blum et al. (RBC), hep-lat/0007038; Grid `CayleyFermion5D::ContractJ5q` is the flat-space reference |
| Power method for $\lambda_\text{max}$ | Grid `PowerMethod` |
| $S^2 \times \mathbb{R}$ discretisation, measure-weighted mass | NM et al., arXiv:2510.03085; Grid `feature/S2xR` (P. Boyle) |

## Goal

Measure, for the LQ2 resource request, what one RHMC trajectory costs. Do this for each refinement $L$, each coupling, and each flavour number
$N_f' = 1,2,3$ (four-component, i.e. $N_f = 2,4,6$ two-component), with:

- seconds per trajectory, with breakdown into refresh, action and force per pseudofermion and per gauge term;
- trajectory length, integrator, step counts, $dH$, acceptance;
- Remez degree and range, CG iterations per multishift solve (action, MD), residuals;
- peak device and host memory per GPU, and the smallest number of GPUs that fits;
- strong scaling 1/2/4 GPUs on one node;
- exact configuration size in bytes;
- seconds per propagator inversion, and $m_\text{res}$ (NM request).

Physics content per pseudofermion: $\det(M^\dagger M)^{1/2} / \det(V^\dagger V)^{1/2}$, with $M$ the Mobius operator at wall mass $m$ and
$V$ the same at $m = 1$ (Pauli-Villars). That is one four-component flavour of the effective overlap operator. $N_f'$ flavours
are $N_f'$ independent copies of the term on the same MD level (NM: "all RHMC").

## Fixed by NM (relayed 2026-12-15)

| Item | Value |
|---|---|
| $L$ | 8, 16, 24, 32 (48 optional) |
| $N_t$ | $4L$; isotropic bare lattice $a_{t,0} = a_s = R/L$ |
| Coupling | $g^2 a_s \in \{0.1, 0.2, 0.3, 0.4\}$, i.e. `gsqR` $= g^2 a_s \cdot L$ in the coupling file |
| Kernel | Mobius, measure $m_\text{res}$ |
| $N_f'$ | 1, 2, 3, all one-flavour RHMC |
| QOS | `opp` on `qed3.lq2_gpu` (free, not preempted, 8 h wall; wait is the cost) |
| Cards | A100-SXM4-80GB, 4 per node |

## Driver design

Same skeleton as `tests/hmc/Test_hmc_S2xR_CayleyRHMC.cc`: grids, coupling file, `WilsonS2xRFermion` kernel at mass $-M_5$,
two `CayleyS2xRFermion` (wall mass $m$ and 1), `NonCompactU1S2xRGaugeAction`. The validation passes (step-size scan,
reversibility, Metropolis asserts) are dropped and replaced by the phases below.

**CLI** (all optional except the first two):
`--grid L.L.Nt.10 --coeff f.h5 --mpi 1.1.a.b --Ls --b --c --M5 --mass --Nfp {1,2,3} --tau --nsteps --nsteps-gauge
--nquench --nwarm --ntraj --degree --lo --hi --tol --mdtol --mres-src --seed`

**Phases:**

1. Setup. Log every parameter, the coupling-file attributes (`L`, `gsqR`, `atbare`, `a_s`), and `vComplex::Nsimd()`.
   Then `HostMemoryReport(..., "after setup")` and the exact gauge-field and 5D-fermion byte counts.
2. Quenched start. Cold start, then `--nquench` gauge-only HMC trajectories (`NonCompactU1S2xRGaugeAction` alone, cheap).
   This gives a representative gauge field, so CG counts are not free-field ones.
3. Spectral range. `PowerMethod` on $M^\dagger M$ and $V^\dagger V$ gives $\lambda_\text{max}$. Abort with a clear message if
   $\lambda_\text{max}$ exceeds `--hi`. The low end is covered by the action's own `BoundsCheckFreq` check.
4. RHMC. `--nwarm` trajectories with forced accept (`NoMetropolisUntil`-like), then `--ntraj` timed Metropolis trajectories.
   Manual loop as in the test, so each phase can be timed. Per trajectory, print one parseable line:
   `BENCH traj k  wall_s  dH  acc  refresh_s  S_s  deriv_s[per action]  peak_dev_GB`
   from `GridStopWatch` plus the `Action` base timers (`deriv_timer`, `S_timer`, `refresh_timer`, `deriv_max_average`).
5. Propagator and $m_\text{res}$, on the last configuration (equations below). Time each column solve; this is the
   "sec per propagator inversion".
6. Summary. One `BENCH_SUMMARY` line per run with the medians over timed trajectories, acceptance, CG iteration statistics,
   peak memory, config bytes, and $m_\text{res}$.

**CG iterations.** The multishift CGs live inside the action methods. Their counts appear in the log as
`CGMultiShift: All shifts have converged iteration k`, and single-shift solves as `ConjugateGradient Converged on iteration k`.
Plan: a small parser script reads them per phase (no change to Boyle's headers). See Q5.

**Config size.** S2xR has no configuration writer. The field type is fixed:
`Lattice<iImplGaugeField>` with 4 link slots (3 sphere + 1 time) of complex double on every vertex site, poles included:
$$B_\text{cfg} = 4 \cdot 16 \cdot (10L^2 + 2) \cdot N_t \ \text{bytes}$$
The driver prints `gsites * sizeof(scalar_object)` to confirm this. Writing files is out of scope (Q8).

## $m_\text{res}$ (point source at a regular vertex on $t = 0$)

For each spin column $\alpha$ of a point source $\eta$:

- $\psi = M^{-1} S[\eta]$, where $S$ is `ImportPhysicalSource`. Solve with CG on $M^\dagger M \psi = M^\dagger S[\eta]$.
- 4D quark $q = P_- \psi(0) + P_+ \psi(L_s - 1)$, which is `ExportPhysicalSolution`.
- Midpoint field $p = P_+ \psi(L_s/2 - 1) + P_- \psi(L_s/2)$, ported from `CayleyFermion5D::ContractJ5q` using `IcosahedralExtractSlice`.

The correlators are summed over spin columns and over the sphere slice (`GetSphereSlice` on a `localInnerProduct` density):
$$C_{PP}(t) = \sum_{\vec x} \sum_\alpha q_\alpha(\vec x, t)^\dagger q_\alpha(\vec x, t), \qquad C_{J5q}(t) = \sum_{\vec x} \sum_\alpha p_\alpha(\vec x, t)^\dagger p_\alpha(\vec x, t)$$
$$m_\text{res}(t) = \frac{C_{J5q}(t)}{C_{PP}(t)}, \qquad m_\text{res} = \text{plateau average over } t_\text{min} \le t \le N_t/2$$

Print the full $m_\text{res}(t)$ and the plateau value. One configuration with one source is a benchmark-grade
estimate, not a measurement with errors.

## Memory model (to be checked against `HostMemoryReport`)

One 5D field: $B_\text{5D} = 64 \cdot L_s \cdot (10L^2 + 2) \cdot N_t$ bytes. The peak is the MD multishift solve, about
$2 n_p + 6$ fields: two per pole, the CG vectors, and the operator temporaries. `CayleyS2xRFermion::M` allocates one temporary and `MdagM` another.
Add $N_f'$ pseudofermions plus 3 for the force. There is no red-black preconditioning, so each $M$ costs the full volume.

## Staging (NM 2026-12-15)

- **Stage A, $L_s$ scan.** Massless ($m = 0$), start at $L_s = 8$, $b = c = 1/2$, $M_5 = 1.2$, and scan $L_s$ upward.
  $m_\text{res}$ is measured on the same quenched configurations for every $L_s$ in `--Ls-list` (correlated comparison, cheap:
  no RHMC). Recommended points: $L = 8$ and 16, $g^2 a_s = 0.4$ (roughest) and 0.1. Quenched configurations are rougher than
  dynamical ones, so this is a conservative estimate. Confirm the chosen $L_s$ on RHMC configurations in Stage B.
- **Stage B, RHMC cost** at the chosen $L_s$: the timing matrix (Q12).
- **Temporal extent addition** (peer "Grid DWF type B continuation", agreed with NM, 2026-12-15). At $L = 16$, $a_{t,0} = a_s = R/16$,
  time $N_t = 4L = 64$ and $N_t = 16L = 256$ ($T/R = 4$ vs 16): sec/traj, CG iterations per solve (per pole set), acceptance,
  memory per GPU. $N_f' = 1$ at $g^2 a_s = 0.4$; add $N_f' = 3$ if cheap. Optional: $L = 24$, $N_t = 384$ on 2 GPUs.
  Question: is cost linear in $N_t$, and are CG counts flat (the gap is set by the $S^2$ scale $1/R$, not $T$)?
  Same coupling file for both: $a_t$ is unchanged, and the file holds one $S^2$ slice.
  Early, cheap answers before Stage B:
  - C1 `--mode setup` at both $N_t$: M$^\dagger$M time ratio, the pure linearity check.
  - C2 `--mode mres` at both $N_t$: CG iterations of the propagator solves on quenched configurations, a first look at flatness.
  Memory (peer, checked: $L_s = 16$, 14 poles): $L = 16$, $N_t = 256$: 23 GB; $L = 24$, $N_t = 384$: 77 GB; $L = 32$, $N_t = 512$: 182 GB.

Note: $b = c = 1/2$ gives $b + c = 1$, $b - c = 0$, so the kernel is $H = \gamma_5 D_W(-M_5)$: the Neuberger kernel, with
$\varepsilon_{L_s}$ the tanh approximation (truncated overlap, Borici). That is consistent with our overlap code.

## Implementation chunks (reordered for Stage A first)

**C1 -- skeleton and setup.** `BenchParams` (CLI), `CouplingFields` (owns the coupling-file fields), `MobiusLevel` (one per $L_s$ in
`--Ls-list`: 5D grid, $D_\text{dwf}(m)$, $D_\text{PV}(1)$). Setup log, memory report, exact byte counts, and timing of
`--napply` applications of $M^\dagger M$ per $L_s$ on a random gauge field. This gives early cost and scaling numbers before any physics.
Mode `--mode setup`.
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`, `tmp_claude.sh` (login-node compile with `build/grid-config`, not in `Make.inc`).

**C2 -- Stage A: quenched start and $m_\text{res}$.** Gauge-only HMC (`--nquench`, `--nmeas` configurations every `--nsep`).
Per configuration and per $L_s$: point-source propagator (4 column solves, timed), $C_{PP}$, $C_{J5q}$, $m_\text{res}(t)$.
Mode `--mode mres`.
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.

**C3 -- Stage A runs.** L=8, 16 coupling files (NM), sbatch for opp, parse, then choose $L_s$.
Files: `HMC/run_bench_s2xr_claude.sbatch`, `tmp_claude.sh`, `typeB_benchmark_lq2_claude.md`.

**C3b -- Stage B: RHMC phases and timing.** $N_f'$ one-flavour terms plus gauge, Remez, warm-up, timed Metropolis loop,
`BENCH` lines, `PowerMethod` range check, summary; $m_\text{res}$ on the last configuration. Mode `--mode rhmc`.
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.

**C4 -- validation (needs an L=8 coupling file).** NM runs these on 1 GPU under `opp`:
(a) $N_f' = 1$ at the test's parameters: $dH$ and acceptance consistent with `Test_hmc_S2xR_CayleyRHMC`;
(b) halve the step size: $dH$ falls by about 4;
(c) $N_f' = 2$: refresh and force time about $2\times$ the $N_f' = 1$ values;
(d) $m_\text{res}$ falls with $L_s$ (8 vs 16) roughly exponentially, and $m_\text{res}(t)$ has a plateau.
Files: `HMC/run_bench_s2xr_claude.sbatch` (opp, `qed3.lq2_gpu`, `--gres=gpu:N`, short wall, `--mpi` per GPU count), `tmp_claude.sh`.

**C5 -- benchmark matrix and collection.** Submit script for the matrix (scope per Q12). A parser turns `BENCH*` lines and
CG-iteration log lines into the results table in `typeB_benchmark_lq2_claude.md`.
Files: `HMC/run_bench_s2xr_claude.sbatch`, `HMC/submit_bench_matrix_claude.sh`, `HMC/parse_bench_claude.py`, `typeB_benchmark_lq2_claude.md`.

## Open questions for NM

- **Q1 Wall mass and $M_5$ on the curved geometry.** The Cayley operator takes a site-field wall mass $m(x)$, and the Wilson kernel
  has `mass` (uniform) plus `weighted_mass` times `MassWeight`. Options:
  (a) uniform $m$ and uniform $-M_5$, as in the Grid test;
  (b) $m(x) = m \cdot w_x$, with $w_x$ from the file's `mass_weight` (measure-weighted, as in our overlap code), and $M_5$ uniform;
  (c) both weighted.
  For the benchmark, cost is nearly the same either way; it matters for $m_\text{res}$ and physics. **Recommend (b) if
  `mass_weight` is your $A_y/\bar a_s$, else (a).**
- **Q2 Mobius parameters.** $L_s$, $b$, $c$ (usually $b - c = 1$, $b + c$ = scale), $M_5$, and the masses per $(L, g^2 a_s)$.
- **Q3 Integrator.** Single-level Omelyan with $\tau = 1$, as in the test, or the gauge term on a finer nested level
  (`--nsteps-gauge`)? Who sets `--nsteps`? **Recommend:** a short scan at $L = 8, 16$ targeting about 80% acceptance,
  then scale `nsteps` with $L$.
- **Q4 Thermalisation budget.** **Recommend** `--nquench 50 --nwarm 2 --ntraj 3` (benchmark, not physics).
- **Q5 CG iteration counts.** Log parsing (no library change; recommended) or counters added to
  `OneFlavourRationalRatioS2xRPseudoFermionAction` (edits Boyle's header)?
- **Q6 Solver tolerances and Remez.** The test uses tol $10^{-12}$ for both action and MD, which inflates CG counts versus production.
  **Recommend** action $10^{-10}$, MD $10^{-8}$, degree 14. $[lo, hi]$: `--hi` from `PowerMethod` with 20% margin; `--lo`
  from you, since it depends on $m$ and $M_5$.
- **Q7 $m_\text{res}$ details.** Plain site sum over the sphere slice (as in flat Grid) or area-weighted $\sum_x A_x$?
  How many sources (recommend 1)? Plateau window $t_\text{min}$?
- **Q8 Config writer.** Not needed for the request (the size is exact by formula). Skip?
- **Q9 Where the driver lives.** In the Grid checkout under `HMC/`, built standalone with `build/grid-config` and kept out of
  `Make.inc` (recommended), or in a separate tree outside the repo?
- **Q10 Mixed precision.** `IcosahedralNonCompactU1GimplF` exists, so a single-precision inner solve could save about 2x on
  bandwidth. Out of scope for this benchmark; mention in the proposal as a lever?
- **Q11 2-GPU layout.** Split $N_t$ (`--mpi 1.1.2.1`), split the patches (`1.1.1.2`), or both? 4 GPUs = `1.1.2.2`.
- **Q12 Matrix scope.** The full matrix is 4 $L$ x 4 couplings x 3 $N_f'$ = 48 points, times 1/2/4 GPUs.
  **Recommend:** all 48 on 1 GPU (memory allows up to $L = 32$), plus strong scaling at $g^2 a_s = 0.4$ only.

## Decision log

- 2026-12-15: NM params relayed (table above). Grid built on the login node (`lq1_cpu` rejects `qed3.lq1_cpu`).
- 2026-12-15: verified A100-80GB, opp not preempted. S2xR has no J5q, so the port is needed (C2).
- 2026-12-15 NM answers:
  - Q1: moot. Massless means wall mass $m = 0$, so there is no weighting question. $M_5$ stays uniform (Wilson `mass` $= -M_5$).
  - Q2: massless; start $L_s = 8$, $b = c = 1/2$, $M_5 = 1.2$; scan $L_s$ by $m_\text{res}$.
  - Q3, Q6, Q12: recommendations accepted (nsteps scan targeting about 80% acceptance; action tol $10^{-10}$, MD $10^{-8}$, degree 14;
    all 48 points on 1 GPU plus strong scaling at $g^2 a_s = 0.4$).
  - "Not thorough from the beginning": Stage A ($L_s$) first.
  - Still open: Q4, Q5, Q7-Q11, which take defaults: Q5 log parse, Q7 plain site sum with 1 source, Q8 skip writer,
    Q9 in-repo `HMC/` standalone, Q11 both 2-GPU layouts.
- Massless caveat: at $m = 0$ the smallest eigenvalue of $M^\dagger M$ is set by $m_\text{res}$ and the gauge field, so CG counts
  will be high and the Remez `--lo` must be small. Stage A's solves show how bad this is before Stage B.
- 2026-12-15 coupling files arrived (peer rsync): `/lustre2/qed3/nmatsum/S2xR_coeff/`, naive geometry, L=1,2,4,8 only, all g^2 a_s=0.5, a_t/R=0.2; docs `S2xR_number_tables_claude.md`. File `formulas` attribute: kappa=2A_l/(a_s ell), kappa_t=A_x/(a_s atbare) (only fermion a_t dependence), mass_weight=A_x/a_s, h spatial; spacing `a` -> a_s=R/L, `abar` -> 0.150.
- NM: variant **rescaled_a**; **as-is first**: X1 (setup) + X2 (m_res, Ls 8,12,16,24) on the L=8 file at g^2 a_s=0.5, a_t=0.2, Nt=32. Target-value files (and L=16) regenerated later by NM; A/N rows wait for them.
- 2026-12-16: X1 (job 1389962) FAILED in 4 s: plain `srun` gives OpenMPI 4.1.5 no PMI (Slurm MpiDefault unset, OMPI uses PMIx 4.2.6) -> sbatch now `srun --mpi=pmix` (old line kept commented). X2 (1389963) holds the old script copy -> NM to cancel/resubmit. Card confirmed A100-SXM4-80GB in the job log.
- 2026-12-16: **C3b written (not compiled)**: `RhmcBenchmark` (Nf' one-flavour terms + gauge, optional nested gauge level), PowerMethod lambda_max check vs --hi (clean abort), BENCH_PHASE/TRAJ/ACTION/SUMMARY lines, m_res on the last config. `--boundsfreq` added: Grid's Bounds.h GRID_ASSERTs the x^-1/2 Remez error < 100*tol, which may abort massless runs at small --lo, degree 14. Submit row R1 = RHMC smoke test (as-is L=8 file).
- 2026-12-16: NM: never touch GitHub (NM pushes manually). Benchmark moving to SCC (peer).
