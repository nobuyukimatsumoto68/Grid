# Impl plan: Hasenbusch mass preconditioning in the S2xR Mobius RHMC benchmark driver

Status: **PLAN, awaiting NM's go-ahead** (2026-12-16). Driver: `HMC/S2xR_MobiusRHMC_bench_claude.cc` (branch `feature/S2xR-bench`, after 573e4a59).

## Algorithm sources (cite in the driver header too)

| Method | Source |
|---|---|
| Mass preconditioning (Hasenbusch) | M. Hasenbusch, Phys. Lett. B 519 (2001) 177, hep-lat/0107019 |
| Mass preconditioning with multiple time scales | M. Hasenbusch and K. Jansen, Nucl. Phys. B 659 (2003) 299, hep-lat/0211042; C. Urbach, K. Jansen, A. Shindler, U. Wenger, Comput. Phys. Commun. 174 (2006) 87, hep-lat/0506011 |
| Multiple time scales | J. C. Sexton and D. H. Weingarten, Nucl. Phys. B380 (1992) 665 |
| One-flavour rational ratio (already used) | M. A. Clark and A. D. Kennedy, hep-lat/0608015 |
| Force-gradient integrator | A. D. Kennedy, M. A. Clark, P. J. Silva, arXiv:0910.2950; M. A. Clark, B. Joo, A. D. Kennedy, P. J. Silva, Phys. Rev. D 84 (2011) 071502, arXiv:1108.1828; H. Yin and R. D. Mawhinney (RBC), arXiv:1111.5059 |
| Inverse iteration, Rayleigh quotient ($\lambda_\text{min}$) | standard; G. H. Golub and C. F. Van Loan, *Matrix Computations*, ch. 7-8 |

## Goal

NM: for the massless overlap study, Hasenbusch splitting was necessary for MD stability. Give the DWF RHMC benchmark the same option, so that Stage B measures the production algorithm, not plain RHMC.

Per four-component flavour the driver now has one term, $\det(D(0)^\dagger D(0))^{1/2} / \det(V^\dagger V)^{1/2}$ with $V = D(1)$ the Pauli-Villars operator ($D(m)$ = `CayleyS2xRFermion` at wall mass $m$). With intermediate wall masses $0 = h_0 < h_1 < \dots < h_n < h_{n+1} = 1$ the same determinant is the telescoping product

$$
\frac{\det D(0)^\dagger D(0)}{\det D(1)^\dagger D(1)}
= \prod_{k=0}^{n} \frac{\det D(h_k)^\dagger D(h_k)}{\det D(h_{k+1})^\dagger D(h_{k+1})}
$$

(all to the power $1/2$). Factor $k$ is one `OneFlavourRationalRatioS2xRPseudoFermionAction` with `NumOp` $= D(h_{k+1})$ (the heavier, "V") and `DenOp` $= D(h_k)$ (the lighter, "M"). No library change: the ratio action already takes any two Cayley operators on the same 5D grid, and its force is tested for general numerator/denominator in `tests/forces/Test_S2xR_cayley_force.cc`.

The light factor ($k = 0$) is expensive (massless solve) but has a small force; the heavier factors are cheap with larger forces. So the light factor goes on the coarsest time scale and the heavier ones on finer levels, with gauge finest.

**This is Grid's native Hasenbusch pattern, not a new scheme.** Grid has no Hasenbusch class; its HMC drivers build the chain from a mass vector and distribute the ratio actions over the levels of the multilevel integrator (`ActionSet` of `ActionLevel`s, nested by each level's multiplier):
- `HMC/Mobius2p1f.cc:109-188`: `hasenbusch({0.1})`, `light_den = {m_l, h...}`, `light_num = {h..., m_PV}`, one `TwoFlavourEvenOddRatioPseudoFermionAction(Num[h], Den[h])` per pair, all on `Level1(1)`, gauge on `Level2(4)`.
- `HMC/Mobius2p1f_DD_RHMC.cc:99-258`: `hasenbusch({m_l, 0.04, 0.25, 0.4, 0.7, m_PV})`, three levels `Level1(1)`, `Level2(4)`, `Level3(8)`, quotients on `Level2`, gauge on `Level3`.
The S2xR version swaps the flat even-odd ratio action for `OneFlavourRationalRatioS2xRPseudoFermionAction` (no red-black on this geometry; one flavour each), and keeps the same `light_den` / `light_num` construction and level layout.

## Files

- `HMC/S2xR_MobiusRHMC_bench_claude.cc` (only file changed)
- `HMC/S2xR_MobiusRHMC_bench_hasenbusch_impl_plan_claude.md` (this plan)
- `/projectnb/qfe/nmatsum/qed3_fine/submit_stageA_scc_claude.sh` (new trial rows)

## Chunks

**H1: options and operators.**
New options: `--hb-masses h1.h2...` (strictly increasing in $(m, 1)$; empty = no splitting, the current behaviour) and `--nsteps-hb n` (steps of the heavy-ratio level per outer step; 1 = same level as the light factor).
`MobiusLevel` gets one extra `CayleyS2xRFermion` per $h_k$ (same `Dw`, same `Grid5`), held by `std::unique_ptr` in a vector, built only when `--hb-masses` is given.
Log the chain (`BENCH_HB k num_mass den_mass level`).
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.

**H2: chain and integrator levels in `RhmcBenchmark`.**
Per flavour $f$: factor 0 $(D(h_1), D(0))$ on the outer level; factors $1..n$ $(D(h_{k+1}), D(h_k))$ on a middle level with multiplier `--nsteps-hb`; gauge on the innermost level (multiplier `--nsteps-gauge`), or on the middle level when `--nsteps-gauge 1`.
The masses and all level multipliers are command-line options, not constants: NM expects to tune them per $L$ and possibly per $N_f'$.
All levels are members declared before `TheAction` (the ActionLevel lifetime rule, fix 253c67c9).
Without `--hb-masses` the code path must be the current one (same action set, same numbers).
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.

**H2b: force monitoring ($L_\infty$, NM).**
Grid already measures, per action and per force evaluation, $\Vert F\Vert_\infty = \max_x |F(x)|$ (`sqrt(maxLocalNorm2(force))`, `Integrator.h:161`), the per-site $L_2$ average, and the same for the impulse $F\,\delta t$, and accumulates them with `Action::deriv_log`. The driver prints only the run-long maximum `deriv_max_average()` (a maximum despite its name).
Change: reset the accumulators every trajectory and print one line per action (each Hasenbusch factor, labelled by its masses, and gauge) per trajectory: `BENCH_FORCE traj k action <name> num <h_{k+1}> den <h_k> level <l> Linf_max <...> L2_avg <...> Fdt_Linf_max <...> Fdt_L2_avg <...> nevals <...>`. The $L_\infty$ impulse per level is what sets MD stability: the step counts are tuned so that the factors' $\Vert F\,\delta t\Vert_\infty$ are balanced and bounded.
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.

**H2c: spectral range from thermalized configurations (NM), then per-factor rational approximation (Q3 below).**
New `--mode spectrum`: thermalize with the quench (`--nquench`, quenched is fine per NM), then on `--nmeas` configurations `--nsep` apart, for every operator of the chain $D(0), D(h_1), \dots, D(h_n), D(1)$:
- $\lambda_\text{max}(D^\dagger D)$ by Grid's `PowerMethod` (already used in rhmc mode);
- $\lambda_\text{min}(D^\dagger D)$ by inverse iteration: $v \leftarrow (D^\dagger D)^{-1} v / \Vert\cdot\Vert$ with CG to a loose tolerance, Rayleigh quotient $\lambda = v^\dagger D^\dagger D v$, stopped when it changes by less than 1%. The Rayleigh quotient approaches $\lambda_\text{min}$ from above, hence the margin. Cost: about 10-30 CG solves per operator per configuration (about 1-2 s each at $L = 8$), acceptable for a few configurations.
- one line per configuration and operator: `BENCH_SPECTRUM cfg <c> mass <h> lmin <...> lmax <...> iters <...>`, and a summary of $\min_c \lambda_\text{min}$ and $\max_c \lambda_\text{max}$ per operator.
Then set the range with a margin per factor $k$ (denominator $D(h_k)$, numerator $D(h_{k+1})$): $\text{lo}_k = \tfrac12 \min(\lambda_\text{min})$, $\text{hi}_k = 1.25 \max(\lambda_\text{max})$ over both operators and all configurations; pass them as `--hb-lo` / `--hb-hi` lists, and pick per-factor `--hb-degree` so that the bounds check passes at the action tolerance.
Measure per $L$ (and again on RHMC configurations once Stage B runs, since dynamical fields are smoother).
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.

**H2d: force-gradient integrator, default for Stage B (NM: RBC production uses it).** Today both the quench and the RHMC use Omelyan (`MinimumNorm2`). Add `--integrator fg|omelyan` (default `fg` for rhmc; the quench stays Omelyan, it is cheap) selecting Grid's native `ForceGradient` (lambda = 1/6, chi = 1/72), as in Grid's `HMC/Mobius2p1f*EOFA*` production drivers. Both work with the multilevel nesting. Checked: in `ForceGradient::FG_update_P` the force is evaluated at the displaced field, because `update_U` re-points `Smearer` (`Integrator.h:214`), so it is correct with `NoSmearing`. Cost per step: Grid notes 4 force evaluations where 3 would do (`Integrator_algorithm.h:230`); compare with Omelyan at equal acceptance in H3.
Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.

**H3: checks on the interactive GPU node, then trials, all on a thermalized quenched configuration (NM).**
The quench must be thermalized before the RHMC starts: run `--nquench` until the post-warm-up acceptance and the action have settled (currently about 25 trajectories leave the cold start; use 50 or more), and report the quench acceptance in blocks.
(a) Regression: no `--hb-masses`, fixed seed: identical `BENCH_TRAJ` $dH$ to the current binary.
(b) Hasenbusch chain: $dH$ falls about 4x when all step counts double (second-order integrator).
(c) `BENCH_FORCE`: heavy factors have the larger $\Vert F\Vert_\infty$ and the light factor the smaller, as expected; no single factor's $\Vert F\,\delta t\Vert_\infty$ dominates.
(d) Trial rows R2/R2b (Nt = 32/128, Ls 16) with and without Hasenbusch at equal cost, acceptance 0.7-0.8 post warm-up.
Files: `submit_stageA_scc_claude.sh`, results in `typeB_benchmark_scc_claude.md`.

## NM's coarse-lattice overlap setup (reference, read 2026-12-16)

Source: `/projectnb/qfe/nmatsum/qed3/src/production/includes/hasenbusch_ladder_claude.h` (single source of truth of the massless overlap HMC, production driver `src/production/hmc_hasenbusch_block_scc_claude.cu`; tuning tool `test_hasenbusch_tune_claude.cu`, window analysis `frozen_window_claude.md`). Details also requested from the "L1-L4 HMC acceptance rates" session.

| L | ladder (mass coefficients) | steps per stage | tau | gauge substeps per innermost step |
|---|---|---|---|---|
| 1 | {0, 1.0} | {2, 2} | 1.0 | 20 |
| 2 | {0, 1.0} | {3, 3} | 1.0 | 20 |
| 3 | {0, 0.4, 1.0} | {3,3,3} (Nf2), {4,4,4} (Nf4, 6) | 1.0 | 100 |
| 4 | {0, 0.4, 1.0} | {4,4,4} (Nf2), {5,5,5} (Nf4, 6) | 1.0 | 100 |

- Integrator `MinimumNorm2ML` (multilevel Omelyan, `includes/hmc_hasenbusch_ml_claude.h`, a verbatim copy of Grid's nesting: `eps /= 2*multiplier` per level, each outer step calls the inner level twice). The driver (`hmc_hasenbusch_block_scc_claude.cu:296-319`) puts **every frame on its own level**, lightest outermost, with multiplier steps[l]/steps[l-1] (= 1 for {4,4,4}), then **gauge as its own innermost level with multiplier MG**. Because of the factor 2 per nesting, multiplier 1 still halves the step: at L4 {4,4,4}, MG 100 the frames take 4, 8, 16 steps per trajectory and gauge 3200. (The organizer's summary "each heavier frame subdivides into n_{i+1}" is not what the code does.)
- Organizer reply (2026-12-16, "L1-L4 HMC acceptance rates"): massless overlap without Hasenbusch froze (near-zero kernel modes, sign approximation degrades, force spikes, one huge $dH < 0$ jump, then a locked chain); fixes were a frozen, wider sign window with more poles plus Hasenbusch with multiple time scales. Recomputing $\lambda_\text{max}$ during MD made the HMC inexact (dH floor): window frozen after the first thermalisation trajectories. Force tolerance never loosened (inner 1e-9, outer 1e-8); MD force uses a cruder sign approximation on a narrowed window $[2\lambda_\text{min}, \lambda_\text{max}]$. Heavy frame force $\gg$ massless frame force (L2 norm: L1 9.9 vs 0.55, L2 18.9 vs 1.1). Two-flavour pseudofermions (no RHMC). Code: `/mnt/barracuda22/qed3/qed3/src/production/` (workstation) and the SCC copy `/projectnb/qfe/nmatsum/qed3/src/production/`.
- Masses are measure-weighted: frame $i > 0$ has $m = c_i\,\mathrm{diag}(A_y/\bar A)$; frame 0 is the physical (massless) target.
- $c_1$ near the low-mode tail (towards $\sqrt{\lambda_\text{min}\lambda_\text{max}}$), from the Wilson low-mode distribution and a blow-up analysis.
- Gauge force dominates; a very fine gauge substep controls $dH$ cheaply (no CG).
- Two-operator force: the MD force uses a cruder sign approximation ($n_f = 11$ poles) than the action ($n = 25$-31); exact via Metropolis.
- Acceptance: L1 88-95%, L2 98%, L4 73-90% (lower at larger $N_f$).

Mapping to the DWF benchmark (proposal, for NM):
- Ladder: one intermediate mass $h \approx 0.4$ (2 factors D(0.4)/D(0), D(1)/D(0.4)), as at L3/L4. Consistent with the DWF spectrum: $\lambda_\text{min}$ saturates at about 0.14 from $h \approx 0.4$ (S1b). Our $L = 8$ is finer than L4, so a 4-mass ladder is probably not needed.
- Gauge: `--nsteps-gauge` 20-100 instead of 4 (gauge impulse dominates in R1c/R3/R4 too; gauge force costs about 1 ms per evaluation).
- Fermion factors each on their own nested level, lightest outermost, multiplier 1 (heavier factor gets 2x the steps through the nesting), 3-5 outer steps, tau 1. The driver now only nests the heavy factors when `--nsteps-hb` > 1; mirroring NM needs a separate level at multiplier 1 (small change: H2e below).
- Not yet mirrored: measure-weighted Hasenbusch masses (CayleyS2xRFermion accepts a site wall-mass field; the coupling file has `mass_weight`), and the cruder MD approximation (a lower MD Remez degree than the action degree).

## Q3 elaborated: rational approximation per Hasenbusch factor

Factor $k$ has $M_k = D(h_k)$ (denominator) and $V_k = D(h_{k+1})$ (numerator), and its action is

$$S_k = \phi_k^\dagger\,(V_k^\dagger V_k)^{1/4}\,(M_k^\dagger M_k)^{-1/2}\,(V_k^\dagger V_k)^{1/4}\,\phi_k .$$

The powers are applied as partial fractions from a Remez approximation on one interval $[\text{lo}, \text{hi}]$:

$$x^{-1/2} \approx c_0 + \sum_{j=1}^{n} \frac{c_j}{x + d_j}, \qquad x^{\pm 1/4} \text{ likewise},$$

evaluated with one multishift CG per application (Jegerlehner). Today every factor would share `--lo 1e-3 --hi 500 --degree 14`.

**Correctness.** The spectra of $M_k^\dagger M_k$ and $V_k^\dagger V_k$ must lie inside $[\text{lo}, \text{hi}]$. Below lo the approximation is wrong, so the action and force are wrong; Grid's bounds check catches this (and aborts) every `--boundsfreq` evaluations.

**Accuracy vs degree.** For the best rational approximation of $x^{-1/2}$ on $[\text{lo},\text{hi}]$ the error falls exponentially in the degree with a rate set by the logarithm of the condition number (Zolotarev):

$$\varepsilon_n \sim \exp\!\left(-\frac{c\, n}{\ln(\text{hi}/\text{lo})}\right), \qquad n \propto \ln(\text{hi}/\text{lo})\,\ln(1/\varepsilon).$$

So the degree needed for a fixed accuracy is proportional to $\ln(\text{hi}/\text{lo})$.

**What differs between factors.**
- $\lambda_\text{max}$ hardly depends on the wall mass: R1 measured 15.86 ($M^\dagger M$, $m = 0$) and 15.85 ($V^\dagger V$, $m = 1$) at $L = 8$, $L_s = 16$. So one `--hi` of about 20 serves every factor; 500 is 25x wider than needed.
- $\lambda_\text{min}$ grows with the denominator's wall mass. The 4D effective operator of $D(h)$ at $b = c = 1/2$ is $D_\text{ov}(h) = \frac{1+h}{2} + \frac{1-h}{2}\gamma_5\,\varepsilon_{L_s}(H)$ with $|\varepsilon| \le 1$, so its eigenvalues have modulus $\ge h$, i.e. $\lambda_\text{min}(D_\text{ov}^\dagger D_\text{ov}) \gtrsim h^2$. The 5D $M^\dagger M$ is related but not identical, so its $\lambda_\text{min}$ has to be measured; $h^2$ is the expected scale.
- Hence, with hi = 20: factor 0 (massless, lo set by $m_\text{res}$, the gauge field and the $S^2$ gap) keeps a small lo; factor with $h_k = 0.04$ has $\text{hi}/\text{lo} \sim 20/1.6\times10^{-3} \approx 10^4$; factor with $h_k = 0.7$ has $\text{hi}/\text{lo} \sim 20/0.49 \approx 40$. Compared with today's $500/10^{-3} = 5\times10^5$ ($\ln = 13.1$), these are $\ln \approx 9.4$ and $3.7$: the heaviest factors need roughly a third or less of the poles for the same accuracy.

**Why it matters.**
- Cost: each multishift CG iteration does one $M^\dagger M$ plus $O(n)$ vector updates per pole; the iteration count is set by the smallest shift, i.e. by lo and $\lambda_\text{min}$. Heavy factors with a large lo converge in few iterations.
- Memory: the multishift CG keeps about two 5D fields per pole. At $L = 8$, $N_t = 128$, $L_s = 16$ one field is 84 MB; at $L = 16$ it is about 8x larger, so 14 poles per factor times several factors becomes the dominant memory term at $L = 16$.
- Stability: an over-wide interval at fixed degree gives a less accurate approximation, which shows up as $dH$ noise and failed bounds checks, the massless worry.

**Measured (2026-12-16, `--mode spectrum`, L40S smoke test: L=8, $N_t = 32$, $L_s = 16$, as-is file, 1 thermalised quenched configuration):**

| operator | wall mass | $\lambda_\text{min}(D^\dagger D)$ | $\lambda_\text{max}$ |
|---|---|---|---|
| D(0) | 0 | 1.18e-3 | 15.84 |
| D(0.04) | 0.04 | 3.80e-3 | 15.84 |
| D(0.25) | 0.25 | 0.100 | 15.85 |
| D(0.4) | 0.4 | 0.138 | 15.85 |
| D(0.7) | 0.7 | 0.143 | 15.83 |
| D(1) (PV) | 1 | 0.144 | 15.83 |

Correction to the $h^2$ estimate above: $\lambda_\text{min}$ follows the wall mass only for small $h$; from $h \approx 0.4$ it saturates at about 0.14, the bulk floor of the 5D operator, not the 4D effective mass. Suggested ranges (lo $= 0.5\min\lambda_\text{min}$, hi $= 1.25\max\lambda_\text{max}$): factor 0 $[5.9\times10^{-4}, 19.8]$ ($\ln = 10.4$), factor 1 $[1.9\times10^{-3}, 19.8]$ (9.3), factors 2-4 $[0.05$-$0.07, 19.8]$ (5.6-6.0), against today's $[10^{-3}, 500]$ ($\ln = 13.1$). Note today's lo $= 10^{-3}$ is barely below the measured $\lambda_\text{min}(D(0)^\dagger D(0)) = 1.18\times10^{-3}$: too thin a margin. Needs several configurations, and per $L$.

**Proposal.** (i) Set `--hi` from the measured $\lambda_\text{max}$ (about 20 at $L = 8$; check per $L$). (ii) Print a $\lambda_\text{min}$ estimate per factor at setup (shifted power method on $\lambda_\text{max} - M_k^\dagger M_k$, cheap; Lanczos if that is too slow to converge). (iii) Per-factor `--hb-lo` (about $0.5\,\lambda_\text{min}$) and `--hb-degree`, chosen so that the bounds check passes at the action tolerance. Start with the same values for all factors (only `--hi` lowered), then tighten per factor.

## Open questions for NM

- **Q1 intermediate masses.** How many and which $h_k$? What did the overlap code use? Grid's own choices: `{0.1}` (Mobius2p1f) and `{0.04, 0.25, 0.4, 0.7}` (Mobius2p1f_DD_RHMC). Default proposal: start from the DD_RHMC set.
- **Q2 level layout.** Follow Mobius2p1f_DD_RHMC (quotients on a middle level, gauge finest), or split light factor outer / heavy factors middle / gauge finest? Level multipliers from the command line either way.
- **Q3 Remez per factor.** The heavier denominators $D(h_k)$, $k \ge 1$, have a larger lowest eigenvalue, so they could use a larger `--lo` and a lower degree (fewer poles, cheaper). Same parameters for all factors first (simplest), per-factor ranges later?
- **Q4 cold start (separate small fix).** The quench sits on the cold configuration for about 20 trajectories (all rejected) before it moves. A forced-accept phase in the quench (as `--nwarm` does for RHMC) or a random start would make the warm-up predictable. Add it with H1?

## Decision log

- 2026-12-16: NM asked for Hasenbusch ("for massless overlap, it was necessary for the stability"). Plan written; awaiting answers to Q1-Q4.
- 2026-12-16 NM answers:
  - Q1: start from Grid's `{0.04, 0.25, 0.4, 0.7}`; **monitor the $L_\infty$ norm of the forces** (chunk H2b).
  - Q2: tune the layout per $L$, maybe per $N_f'$: all masses and multipliers are options (H2).
  - Q3: asked to elaborate: written above (H2c).
  - Q4: test on a thermalized configuration; quenched is fine (H3).
  - Spectral range: measure on a few thermalized configurations, then set it with a margin (H2c, `--mode spectrum`).
  - Integrator: force gradient as the default for Stage B, as in RBC production (H2d).

- 2026-12-16 implemented (uncommitted in qed3_fine/Grid, NM commits):
  - H1: `--hb-masses`, chain operators `MobiusLevel::ChainOp(k)`, `BENCH_HB chain` log.
  - H2c: `--mode spectrum` (`MeasureSpectrum`: PowerMethod + inverse iteration), per-factor `--hb-lo/--hb-hi/--hb-degree`; the rhmc lambda_max check now uses the smallest hi in use. Results: S1b (job 9272242), in typeB_benchmark_scc_claude.md.
  - Quench: `--nquench-force` forced-accept warm-up, `BENCH_QUENCH_BLOCK` acceptance (Q4 / peer request).
  - H2: chain on levels (`FactorParams`, `FactorInfo`, `LevelHB` member, `--nsteps-hb`); without `--hb-masses` the action set is the old one.
  - H2b: `BENCH_FORCE` per term and gauge per trajectory: Linf_max, L2_avg, Fdt_Linf_max, Fdt_L2_avg, nevals.
  - Smoke test (L40S, L=8, Nt=8, Ls=8, 5 factors, nsteps 4, nsteps-hb 2): rc 0, dH 0.010 / -0.002; light factor Linf 0.05, heavy 0.18-0.33, gauge 9.6 (impulse 0.74 vs fermions 0.013-0.025): gauge needs its own finer level.
  - Batch tests submitted: R1reg (job 9272329, regression vs R1 9271787) and R2 (job 9272330, first Hasenbusch trial, Nt=32).
  - Regression R1reg: dH identical to R1 to all digits. R2: works, 139 s/traj, |dH| <= 0.007 (over-integrated; Grid's nested Omelyan runs 2 x multiplier inner steps per outer step); largest fermion force 1.21 (plain) -> 0.3 (chain). Tuning round 1: R1c, R3, R4.
  - H2d: `--integrator fg|omelyan` (default fg for rhmc; quench stays Omelyan), `IntegratorBaseType` pointer (Grid's `Integrator` has a virtual destructor), `BENCH_INTEGRATOR` line. Rebuilt only after R3/R4 had loaded the Omelyan-default binary. Earlier rhmc rows need `--integrator omelyan` to reproduce.

- 2026-12-16 after round 2 (NM): (1) fix the light-factor range and measure spectra on RHMC configurations: `--spec-every n` (`MonitorSpectrum`, `BENCH_SPECTRUM_RHMC`, `BENCH_SPECTRUM_WARN` against each factor's window); (3) then a reversibility test for the nested-Omelyan $dH < 0$ bias. H2e / R8 (ladder {0.4}, separate level, gauge x20) is tuning, later. A lower Remez degree for the MD force than for the action: yes (later). Measure-weighted Hasenbusch masses: no.

- 2026-12-18 (late): H7 bug `Coordinate orthog({t})` (size constructor) fixed at `S2xR_MobiusRHMC_bench_claude.cc:716`;
  ML8/ML16 done: $m_\text{res}$ independent of the source distance, equal at $L = 8, 16$ for fixed $g^2 a_s$, but rising
  x2.1 from the icosahedral vertices to the face centres on the naive mesh ($m_\text{res} \propto A_x^{1.7}$, $r \approx 0.6$).
  ST2: $\tau = 2$ gives no significant gain (1.10 +- 0.32): keep $\tau = 1$. NM: **optK is the production geometry**;
  H7, the L=16 spectra (R16 Remez bounds) and the M8/M16 $m_\text{res}$ scan are repeated on optK, naive kept for comparison.
  L=16 RHMC benchmark (R16a-d) waits for the optK spectrum.

## H4: tunable MD (force) Remez degree (NM 2026-12-17: "Sure. Can we make it a tunable parameter?")

Physics: the MD force may come from a cruder rational approximation than the action used in the heatbath and the accept/reject step. The integrator stays reversible and area-preserving (the force is the exact gradient of the cruder action), and the Metropolis step with the accurate action makes the chain exact (M. A. Clark and A. D. Kennedy, hep-lat/0608015; NM's overlap HMC does the same with an 11-pole force sign function). A lower MD degree means fewer shifts in the force multishift CGs (less vector work and memory per pole); the price is a larger $dH$.

Today `OneFlavourRationalRatioS2xRPseudoFermionAction` builds `MDPowerNegHalf` and `MDPowerQuarter` from the same Remez run as the action functions (only the CG tolerance differs, `mdtolerance`).

- **H4a** (library, NM-approved edit of Boyle's header): an optional constructor argument `mddegree` (0 = the action degree, i.e. unchanged). When it differs, two extra Remez runs ($x^{1/2}$ and $x^{1/4}$ at the MD degree, same $[\text{lo},\text{hi}]$) feed `MDPowerNegHalf` / `MDPowerQuarter`. The action functions and the bounds check are untouched. Old lines kept commented.
  Files: `Grid/qcd/action/pseudofermion/S2xRPseudoFermionAction.h`.
- **H4b** (driver): `--md-degree d` (global) and `--hb-md-degree d0,...,dn` (per factor); 0 or absent = the action degree. Logged in `BENCH_HB term` lines.
  Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`.
- **H4c** (tests, batch): regression without the options = R5 (job 9273001) arguments, $dH$ identical; then R5 with `--md-degree` 10 and 8: $dH$, sec/traj, force-CG time.
  Files: `/projectnb/qfe/nmatsum/qed3_fine/submit_stageA_scc_claude.sh`.
- Possible extension (NM's overlap): a narrowed MD window (e.g. $[2\lambda_\text{min}, \lambda_\text{max}]$); not now.

## H7: residual mass vs spatial separation (NM 2026-12-18, via the Type B session; for the proposal)

Definition (point source $\eta$ at sphere site $y_0$, time $t_0$; the same propagators as `--mode mres`; T. Blum et al., hep-lat/0007038):

$$
C_{PP}(x,t) = \sum_\alpha |q_\alpha(x,t)|^2, \qquad C_{J5q}(x,t) = \sum_\alpha |p_\alpha(x,t)|^2,
\qquad
m_\text{res}(x) = \frac{\sum_{t \in W} C_{J5q}(x,t)}{\sum_{t \in W} C_{PP}(x,t)}
$$

with $q = P_-\psi(0) + P_+\psi(L_s-1)$, $p = P_+\psi(L_s/2-1) + P_-\psi(L_s/2)$ and $W$ the plateau window $t_\text{min} \le t - t_0 \le N_t - t_\text{min}$ (as the sphere-summed estimator). The sphere sum of the numerator and denominator reproduces the existing $m_\text{res}$ up to the ratio-of-sums vs mean-of-ratios order. Geodesic distance $d(x, y_0) = \arccos(\hat r_x\cdot\hat r_{y_0})$ in units of $R$ from the coupling file's `map/position`.

- Per site: jackknife over configurations. Bins in $d \in [0,\pi]$ (`--mres-bins`, default 16): mean of the per-site values in the bin, jackknife error.
- Sources: the regular site (`--src`, default $(L/2, L/2, 0)$) and, with `--src-vertex 1`, a 5-fold icosahedral vertex found from the coupling file (the first non-pole row with exactly 5 non-zero `fermion/kappa` legs).
- Options: `--mres-local 1`, `--src-vertex 1`, `--mres-out <prefix>`, `--mres-bins n`. Off by default: `--mode mres` unchanged.
- Output per (Ls, source): `<prefix>_L<L>_Nt<Nt>_Ls<Ls>_<site|vertex>_sites.dat` (row, x, y, patch, $\hat r$, $d$, $m_\text{res}$, err) and `..._bins.dat`; `BENCH_MRES_LOCAL_BIN` log lines.
- Plots (`/projectnb/qfe/nmatsum/qed3_fine/plot_mres_local_claude.py`): $m_\text{res}$ vs $d$, regular source red circles, vertex source blue squares, per-site points light and bins with errors; plus a sphere map per source. PNG and PDF, one figure per file.
- Runs (dry-run rows, NM submits or approves): L = 8 ($N_t = 128$) and L = 16 ($N_t = 256$), $L_s$ 12 and 16, $g^2a_s = 0.4$ production-setup files (L=8: the s2xr_gen file until the exporter's arrives), quenched as M8/M16.
  Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`, `/projectnb/qfe/nmatsum/qed3_fine/submit_stageA_scc_claude.sh`, `/projectnb/qfe/nmatsum/qed3_fine/plot_mres_local_claude.py`.

## H6: trajectory length (s_tot) scan (NM 2026-12-17: fixed step size, flow time 1.0)

Mirrors NM's coarse design (`qed3/src/both_3d/hasenbusch_massless_impl_plan_claude.md:459-475`, driver `test_hasenbusch_stot_claude.cu`): decorrelation per cost from single trajectories, no $\tau_\text{int}$.

- `--mode stot`: thermalise (quench, then `--nwarm` forced RHMC trajectories with the tuned setup), keep the configuration $A_0$. For momentum draw $m = 0..$`--stot-momenta`$-1$ and each step count $n$ in `--stot-steps` (default 2.3.4.6): reseed the RNGs with a fixed seed per $m$ (same momenta and pseudofermions for every $n$), set `Integrator->Params` to $n$ steps and $\tau = n\,\delta t$ with the tuned $\delta t$ = `--tau`/`--nsteps` (1/3), integrate from $A_0$, record $dH$.
- Difference from the coarse scan: the coarse scan fixed the steps and grew $\tau$; here the tuned 3 steps are at the stability edge (2 steps fail), so the step size is fixed and the cost grows with $\tau$ (NM-approved: $\tau \in \{0.67, 1.0, 1.33, 2.0\}$).
- Decorrelation observable: the smeared gauge action after a spatial-only gradient flow to $t_\text{flow}$ = `--tflow` (1.0) in `--nflow` (100) Euler steps, as in NM's `includes/flow_claude.h`: $\theta \leftarrow \theta - \epsilon\,\partial S_\triangle/\partial\theta$ on the sphere links only (temporal links untouched). For the non-compact action $\partial S_\triangle/\partial\theta = \beta \sum_{\triangle\ni\ell} w\,\Theta$, i.e. $A_\text{sphere} \leftarrow A_\text{sphere} - \epsilon\,\beta\,$`SphereLoopSums(A_sphere, TriW)` (the triangle part of `NonCompactU1S2xRGaugeAction::deriv`). Report $|\Delta S_\triangle^\text{flow}|$ and $|\Delta S^\text{flow}|$ (full) between $A_0$ and the end of the trajectory, the unflowed $|\Delta S|$, $dH$, $\min(1, e^{-dH})$, seconds.
- Figure of merit: $\langle|\Delta S^\text{flow}|\rangle / \tau$ (decorrelation per unit cost at fixed step size) at acceptable $\langle\min(1,e^{-dH})\rangle$.
- Gradient flow: M. Luscher, JHEP 08 (2010) 071, arXiv:1006.4518 (here the abelian, linear case).
  Files: `HMC/S2xR_MobiusRHMC_bench_claude.cc`, `/projectnb/qfe/nmatsum/qed3_fine/submit_stageA_scc_claude.sh`.

## H5: NOT PURSUED (NM 2026-12-17: "We don't need to measure tau_int"). Kept for reference only.

## (was) H5 proposal: infrared observables for tau_int (organizer suggestion 2026-12-17)

Gauge-action $\tau_\text{int} \approx 1$ after thermalisation (LL1/LL2) is UV-dominated; the organizer's $\tau_\text{int} \propto L^2$ assumption is about IR modes. Candidates, per trajectory, with $\tau_\text{int}$ from the Sokal window (A. D. Sokal, Cargese lectures 1996):
- **(a) temporal holonomy**: `NonCompactU1S2xRGaugeAction::PolyakovAngle(A)` exists (sphere-averaged sum of the flat angles). In the non-compact action the constant $A_t$ mode costs no gauge action; only the fermion determinant pins it. Also `MaxAngle`. Cost: negligible. Small driver change.
- **(b) l=1 flux** (j_top): per time slice $\Phi_m(t) = \sum_f \theta_f\, Y_{1m}(\hat r_f)$ over the sphere triangles, i.e. the flux dipole $\sum_f \theta_f \hat r_f$, as a $t$-summed time series and a fixed-$t$ correlator. Needs triangle centres from the coupling file's vertex positions (`map/position`) and the edge-grid triangle ordering of `IcosahedralSupport::ForwardTriangles`. Medium work.
- **(c) flowed energy density** at flow time about $R^2$: Grid's `WilsonFlow` is Cartesian SU(N) only; an S2xR non-compact flow would be new code. Large; not proposed now.
- **(d) cheap connected correlator** at one fixed $t$ every n trajectories: reuse the m_res point-source solve (1.8 s per 4 columns at L8 Nt32, Ls 16). Small-medium.

- 2026-12-17/18: H4 (MD degree) done and committed by NM (ffbaedc9). H6 s_tot scan implemented and run (ST1); 16-draw
  rerun ST2 queued. H7 m_res vs distance implemented (uncommitted), built as a separate `_h7` binary; smoke test
  queued; ML8/ML16 rows await NM after the smoke test and plots. MRHS stacking measured (x1.07-1.09): dropped.

## Order of work

H1 (options, chain operators) -> H2c `--mode spectrum` (needs only H1; gives the ranges) -> H2 + H2b (chain on levels, force monitoring) -> H2d (FG default) -> H3 checks and trials. Each chunk: build and smoke-test on an interactive GPU node, report, then the next.
