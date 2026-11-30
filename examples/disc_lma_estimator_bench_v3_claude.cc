#include "disc_lma_v2_common_claude.h"
#include <sstream>
#include <algorithm>

// disc LMA -- ESTIMATOR bench v3 (plan: disc_lma_32c_bench_impl_plan_claude.md). Side-by-side copy of
// disc_lma_estimator_bench_v2_claude.cc (left untouched), for the 32c question "how much does LMA help with a
// SMALL number of low modes at <= 16 nodes" (user 2026-11-30). On ONE gauge config:
//   (1) ONE eigensolve (BuildLowModes, NSTOP = max of NEV_LIST) + physical A2A a_i, b_i, u_i, sigma_i;
//   (2) NESTED exact low loops L^low_N for every N in NEV_LIST (first N modes of the ascending list);
//   (3) NSRC noise samples, each = Z4 spin-colour + even/odd diluted sources on the time slices in BENCH_T only
//       (time dilution => the loop on slice t receives only the slice-t source, so a slice subset gives EXACT
//       per-slice estimates); per source ONE plain full solve S_full eta;
//   (4) LMA BY SUBTRACTION for every N from the same solve:
//         L^LMA_N = L^low_N + sum_dil tr[Gamma (S_full eta - S^N_low eta) eta^dag],
//       S^N_low eta = sum_{i<N} a_i (b_i^dag eta)/sigma_i (LowPartOnSource). This equals the source-PROJECTED LMA
//       (S_high eta = S_full eta - S_low eta, the existing DET GATE identity, exact to solver tol for ANY modes);
//   (5) per (Gamma, slice) sample variance plain vs LMA_N and their ratio, plus the slice-averaged ratio;
//   (6) SPEED / identity probe on SPEED_GROUPS (t,eo) groups: wall of the plain solve vs the true source-projected
//       solve with N modes, and the per-N gate ||S_full - (S_high^N + S_low^N)|| / ||S_full|| (column 0,0).
// Env knobs (new): NEV_LIST (default "10,20,40,60,100"), BENCH_T (default "0,16,32,48"), NSRC (default 8),
//   SPEED_GROUPS (default 1); eigensolve knobs as v2 (NSTOP/NK/NM/NEV/EIG_METHOD/...: ReadLMAEigParams).
// Output lines for grep: "# EIG", "# RESULT VAR", "# RESULT VARSUM", "# RESULT SPEED", "# RESULT MEAN".
// LMA: DeGrand-Schaefer hep-lat/0401011; Giusti et al hep-lat/0402002. Deflation: Luscher arXiv:0707.0131.
// Estimator infrastructure (source, solve, trace): disc_multipleGamma_binary_claude.cc via the common header.

using namespace std;
using namespace Grid;

// comma-separated integer list from an env variable (default string if unset)
static std::vector<int> ParseIntList(const char* key, const std::string& dflt)
{
  std::string s = dflt;
  const char* e = std::getenv(key);
  if(e) s = e;
  std::vector<int> out;
  std::stringstream ss(s);
  std::string item;
  while(std::getline(ss, item, ',')){
    if(!item.empty()) out.push_back(std::atoi(item.c_str()));
  }
  return out;
}

// source-PROJECTED high solve with only the FIRST nuse modes: copy of SolveHighProjected (common header) with a
// mode count, so one A2A set serves every N in NEV_LIST.
static void SolveHighProjectedN(MobiusFermionD &D,
                                SchurDiagMooeeOperator<MobiusFermionD,LatticeFermion> &HermOpEO,
                                const std::vector<LatticeFermion> &u, int nuse,
                                const LatticeFermion &eta4, LatticeFermion &out4)
{
  GridBase *FGrid   = D.FermionGrid();
  GridBase *FrbGrid = D.FermionRedBlackGrid();

  LatticeFermion src5(FGrid);
  D.ImportPhysicalFermionSource(eta4, src5);

  LatticeFermion src_e(FrbGrid);
  LatticeFermion src_o(FrbGrid);
  pickCheckerboard(Even, src_e, src5);
  pickCheckerboard(Odd , src_o, src5);

  LatticeFermion tmp_e(FrbGrid);
  LatticeFermion Mtmp(FrbGrid);
  LatticeFermion bo(FrbGrid);
  D.MooeeInv(src_e, tmp_e);
  D.Meooe(tmp_e, Mtmp);
  bo = src_o - Mtmp;

  for(int i=0; i<nuse; i++){
    ComplexD ci = innerProduct(u[i], bo);
    bo = bo - ci * u[i];
  }

  LatticeFermion src_tilde(FrbGrid);
  LatticeFermion sol_o(FrbGrid);
  HermOpEO.MpcDag(bo, src_tilde);
  ConjugateGradient<LatticeFermion> CG(1.0e-8, 100000);   // outer tol 1e-8 -- NEVER relax
  sol_o = Zero();
  CG(HermOpEO, src_tilde, sol_o);

  LatticeFermion te(FrbGrid);
  LatticeFermion sol_e(FrbGrid);
  LatticeFermion sol5(FGrid);
  D.Meooe(sol_o, te);
  te = src_e - te;
  D.MooeeInv(te, sol_e);
  sol5 = Zero();
  setCheckerboard(sol5, sol_e);
  setCheckerboard(sol5, sol_o);

  D.ExportPhysicalFermionSolution(sol5, out4);
}

int main(int argc, char** argv)
{
  Grid_init(&argc, &argv);   // FIRST: consume Grid's --grid/--mpi/... args

  std::string config = "";
  std::string eigref = "";
  double mass = 0.01;
  int    freeflag = 0;
  int    hotflag  = 0;
  ParseArgs(argc, argv, config, mass, eigref, freeflag, hotflag);

  // ---- fixed Mobius parameters (match the production disc binaries) ----------
  const int Ls = 16;
  RealD M5 = 1.5;
  RealD b = 1.5;
  RealD c = 0.5;
  std::vector<Complex> boundary = {1,1,1,-1};
  typedef MobiusFermionD FermionAction;
  typedef MobiusFermionF FermionActionF;
  FermionAction::ImplParams Params(boundary);

  const LMAEigParams P = ReadLMAEigParams();

  GridCartesian         * UGrid   = SpaceTimeGrid::makeFourDimGrid(GridDefaultLatt(),
                                       GridDefaultSimd(Nd,vComplex::Nsimd()), GridDefaultMpi());
  GridRedBlackCartesian * UrbGrid = SpaceTimeGrid::makeFourDimRedBlackGrid(UGrid);
  GridCartesian         * FGrid   = SpaceTimeGrid::makeFiveDimGrid(Ls,UGrid);
  GridRedBlackCartesian * FrbGrid = SpaceTimeGrid::makeFiveDimRedBlackGrid(Ls,UGrid);

  GridCartesian         * UGrid_f   = SpaceTimeGrid::makeFourDimGrid(GridDefaultLatt(),
                                         GridDefaultSimd(Nd,vComplexF::Nsimd()), GridDefaultMpi());
  GridRedBlackCartesian * UrbGrid_f = SpaceTimeGrid::makeFourDimRedBlackGrid(UGrid_f);
  GridCartesian         * FGrid_f   = SpaceTimeGrid::makeFiveDimGrid(Ls,UGrid_f);
  GridRedBlackCartesian * FrbGrid_f = SpaceTimeGrid::makeFiveDimRedBlackGrid(Ls,UGrid_f);

  const int Nt = UGrid->_fdimensions[Tdir];

  std::cout << GridLogMessage << "# LMA estimator bench v3: hot=" << hotflag << " free=" << freeflag
            << " config=" << config << " mass=" << mass << " Nev=" << P.Nev << " Nstop=" << P.Nstop
            << " eigref=" << eigref << std::endl;

  std::vector<RealD> lambda_ref;
  RealD lambda_max_ref = 0.0;
  bool have_ref = false;
  if(!eigref.empty()) have_ref = ReadEigref(eigref, lambda_ref, lambda_max_ref);

  LatticeGaugeField  Umu(UGrid);
  LatticeGaugeFieldF Umu_f(UGrid_f);
  SetupGauge(Umu, Umu_f, hotflag, freeflag, config);

  FermionAction  D  (Umu,   *FGrid,   *FrbGrid,   *UGrid,   *UrbGrid,   mass, M5, b, c, Params);
  FermionActionF D_f(Umu_f, *FGrid_f, *FrbGrid_f, *UGrid_f, *UrbGrid_f, mass, M5, b, c, Params);

  SchurDiagMooeeOperator<FermionAction,  LatticeFermion>  HermOpEO  (D);
  SchurDiagMooeeOperator<FermionActionF, LatticeFermionF> HermOpEO_f(D_f);

  // ---- (1) ONE eigensolve + A2A for the largest N ----------------------------
  std::vector<LatticeFermion> sub;
  std::vector<RealD>          eval_use;
  double t_eig0 = usecond();
  BuildLowModes(D, D_f, HermOpEO, HermOpEO_f, P, have_ref, lambda_ref, lambda_max_ref, sub, eval_use);
  double t_eig1 = usecond();

  std::vector<LatticeFermion> a, b4v, u;
  std::vector<RealD>          sigma;
  BuildA2ASet(D, HermOpEO, sub, eval_use, a, b4v, u, sigma);
  double t_eig2 = usecond();
  const int Nuse = (int)sub.size();
  std::cout << GridLogMessage << "# EIG Nuse=" << Nuse << " eigensolve wall=" << (t_eig1 - t_eig0)*1.0e-6
            << " s  A2A wall=" << (t_eig2 - t_eig1)*1.0e-6 << " s" << std::endl;

  // ---- knobs: nested N list (ascending, <= Nuse), slice subset, samples ----------
  std::vector<int> nev_raw = ParseIntList("NEV_LIST", "10,20,40,60,100");
  std::vector<int> nev_list;
  for(int k=0; k<(int)nev_raw.size(); k++){
    if(nev_raw[k] > 0 && nev_raw[k] <= Nuse) nev_list.push_back(nev_raw[k]);
  }
  std::sort(nev_list.begin(), nev_list.end());
  nev_list.erase(std::unique(nev_list.begin(), nev_list.end()), nev_list.end());
  const int NK = (int)nev_list.size();

  std::vector<int> t_raw = ParseIntList("BENCH_T", "0,16,32,48");
  std::vector<int> tlist;
  for(int k=0; k<(int)t_raw.size(); k++){
    if(t_raw[k] >= 0 && t_raw[k] < Nt) tlist.push_back(t_raw[k]);
  }
  const int NT_B = (int)tlist.size();
  const int NSRC = env_int("NSRC", 8);
  const int SPEED_GROUPS = env_int("SPEED_GROUPS", 1);

  std::cout << GridLogMessage << "# knobs: NEV_LIST(used)=";
  for(int k=0; k<NK; k++) std::cout << nev_list[k] << " ";
  std::cout << " BENCH_T=";
  for(int k=0; k<NT_B; k++) std::cout << tlist[k] << " ";
  std::cout << " NSRC=" << NSRC << " SPEED_GROUPS=" << SPEED_GROUPS << std::endl;

  const std::vector<Gamma::Algebra> gams = {
    Gamma::Algebra::Identity, Gamma::Algebra::Gamma5,
    Gamma::Algebra::GammaX,   Gamma::Algebra::GammaY,
    Gamma::Algebra::GammaZ,   Gamma::Algebra::GammaT,
    Gamma::Algebra::GammaXGamma5, Gamma::Algebra::GammaYGamma5,
    Gamma::Algebra::GammaZGamma5, Gamma::Algebra::GammaTGamma5,
  };
  const std::vector<std::string> gam_names = {"id","g5","gx","gy","gz","gt","gxg5","gyg5","gzg5","gtg5"};
  const int ngam = (int)gam_names.size();

  // ---- (2) NESTED exact low loops: llow[k][ig][t] (p=0 real part) ----------------
  std::vector<std::vector<std::vector<double>>> llow(NK, std::vector<std::vector<double>>(ngam, std::vector<double>(Nt, 0.0)));
  {
    std::vector<LatticeComplex> acc(ngam, LatticeComplex(UGrid));
    for(int ig=0; ig<ngam; ig++) acc[ig] = Zero();
    LatticeFermion Ga(UGrid);
    int k = 0;
    for(int i=0; i<Nuse && k<NK; i++){
      for(int ig=0; ig<ngam; ig++){
        Ga = Gamma(gams[ig]) * a[i];
        acc[ig] = acc[ig] + (1.0/sigma[i]) * localInnerProduct(b4v[i], Ga);
      }
      if(i + 1 == nev_list[k]){
        for(int ig=0; ig<ngam; ig++){
          std::vector<TComplex> tv;
          sliceSum(acc[ig], tv, Tdir);
          for(int t=0; t<Nt; t++) llow[k][ig][t] = real(TensorRemove(tv[t]));
        }
        k++;
      }
    }
  }

  // ---- (3)-(4) samples: plain + LMA-by-subtraction for every N -------------------
  // accumulators [ig][it] (plain) and [k][ig][it] (LMA_N): sum, sum of squares
  std::vector<std::vector<double>> sp (ngam, std::vector<double>(NT_B, 0.0));
  std::vector<std::vector<double>> sp2(ngam, std::vector<double>(NT_B, 0.0));
  std::vector<std::vector<std::vector<double>>> sl (NK, std::vector<std::vector<double>>(ngam, std::vector<double>(NT_B, 0.0)));
  std::vector<std::vector<std::vector<double>>> sl2(NK, std::vector<std::vector<double>>(ngam, std::vector<double>(NT_B, 0.0)));

  GridParallelRNG RNG4(UGrid);
  RNG4.SeedFixedIntegers({11,12,13,14});
  double plain_wall = 0.0;
  int    plain_n = 0;
  const int NSC = Nd * Nc;
  // work fields allocated ONCE (no per-group allocation churn -- the 24c AccCache lesson)
  std::vector<LatticeFermion> etacol(NSC, LatticeFermion(UGrid));
  std::vector<LatticeFermion> lowcol(NSC, LatticeFermion(UGrid));
  LatticePropagator source(UGrid);
  LatticePropagator StochProp(UGrid);
  LatticePropagator LowProp(UGrid);
  LatticeComplex tr(UGrid);

  for(int isrc=0; isrc<NSRC; isrc++){
    for(int it=0; it<NT_B; it++){
      const int t = tlist[it];
      std::vector<double> plain_val(ngam, 0.0);
      std::vector<std::vector<double>> lowst(NK, std::vector<double>(ngam, 0.0));
      for(int eo=0; eo<=1; eo++){
        StochasticDilutedSource(RNG4, source, UrbGrid, t, eo);

        // S_full eta (plain full solve)
        double ts0 = usecond();
        Solve(D, source, StochProp);
        double ts1 = usecond();
        plain_wall += (ts1 - ts0)*1.0e-6;
        plain_n++;

        for(int ig=0; ig<ngam; ig++){
          TraceField(tr, gams[ig], StochProp, source);
          std::vector<TComplex> tv;
          sliceSum(tr, tv, Tdir);
          plain_val[ig] += real(TensorRemove(tv[t]));
        }

        // nested S^N_low eta for all 16 spin-colour columns, trace at each N in the list
        for(int s=0; s<Nd; s++){
          for(int cc=0; cc<Nc; cc++){
            PropToFerm<MobiusFermionD>(etacol[s*Nc+cc], source, s, cc);
            lowcol[s*Nc+cc] = Zero();
          }
        }
        int i0 = 0;
        for(int k=0; k<NK; k++){
          for(int col=0; col<NSC; col++){
            for(int i=i0; i<nev_list[k]; i++){
              ComplexD bi = innerProduct(b4v[i], etacol[col]);
              lowcol[col] = lowcol[col] + (bi/sigma[i]) * a[i];
            }
          }
          i0 = nev_list[k];
          for(int s=0; s<Nd; s++){
            for(int cc=0; cc<Nc; cc++){
              FermToProp<MobiusFermionD>(LowProp, lowcol[s*Nc+cc], s, cc);
            }
          }
          for(int ig=0; ig<ngam; ig++){
            TraceField(tr, gams[ig], LowProp, source);
            std::vector<TComplex> tv;
            sliceSum(tr, tv, Tdir);
            lowst[k][ig] += real(TensorRemove(tv[t]));
          }
        }
      }
      for(int ig=0; ig<ngam; ig++){
        double vp = plain_val[ig];
        sp[ig][it]  += vp;
        sp2[ig][it] += vp*vp;
        for(int k=0; k<NK; k++){
          double vl = llow[k][ig][t] + plain_val[ig] - lowst[k][ig];
          sl[k][ig][it]  += vl;
          sl2[k][ig][it] += vl*vl;
        }
      }
    }
    std::cout << GridLogMessage << "# sample " << (isrc+1) << "/" << NSRC << " done; plain solve wall/group so far "
              << plain_wall/std::max(plain_n,1) << " s" << std::endl;
  }

  // ---- (5) variance report ---------------------------------------------------
  std::cout << GridLogMessage << "# ===== VARIANCE over NSRC=" << NSRC << " samples, slices " << NT_B << " =====" << std::endl;
  if(NSRC >= 2){
    const double Nm1  = (double)(NSRC - 1);
    const double Ninv = 1.0/(double)NSRC;
    for(int ig=0; ig<ngam; ig++){
      for(int k=0; k<NK; k++){
        double sum_vp = 0.0;
        double sum_vl = 0.0;
        for(int it=0; it<NT_B; it++){
          double mp = sp[ig][it]*Ninv;
          double ml = sl[k][ig][it]*Ninv;
          double vp = (sp2[ig][it] - sp[ig][it]*sp[ig][it]*Ninv)/Nm1;
          double vl = (sl2[k][ig][it] - sl[k][ig][it]*sl[k][ig][it]*Ninv)/Nm1;
          double ratio = (vp > 0.0) ? vl/vp : 0.0;
          sum_vp += vp;
          sum_vl += vl;
          std::cout << GridLogMessage << "# RESULT VAR " << gam_names[ig] << " N=" << nev_list[k] << " t=" << tlist[it]
                    << " mean_plain=" << mp << " mean_lma=" << ml << " var_plain=" << vp << " var_lma=" << vl
                    << " ratio=" << ratio << std::endl;
        }
        double rsum = (sum_vp > 0.0) ? sum_vl/sum_vp : 0.0;
        std::cout << GridLogMessage << "# RESULT VARSUM " << gam_names[ig] << " N=" << nev_list[k]
                  << " var_plain=" << sum_vp/NT_B << " var_lma=" << sum_vl/NT_B << " ratio=" << rsum << std::endl;
      }
    }
  }
  std::cout << GridLogMessage << "# RESULT PLAINWALL per (t,eo) group = " << plain_wall/std::max(plain_n,1)
            << " s over " << plain_n << " groups (double CG, tol 1e-8)" << std::endl;

  // ---- (6) SPEED / identity probe: plain vs source-projected solve per N -------------
  for(int g=0; g<SPEED_GROUPS && NT_B>0; g++){
    const int t = tlist[g % NT_B];
    StochasticDilutedSource(RNG4, source, UrbGrid, t, 0);
    LatticePropagator full(UGrid);
    double tp0 = usecond();
    Solve(D, source, full);
    double tp1 = usecond();
    double t_plain = (tp1 - tp0)*1.0e-6;
    LatticeFermion eta4(UGrid);
    LatticeFermion full4(UGrid);
    PropToFerm<MobiusFermionD>(eta4, source, 0, 0);
    PropToFerm<MobiusFermionD>(full4, full, 0, 0);
    for(int k=0; k<NK; k++){
      const int nk = nev_list[k];
      LatticeFermion src4(UGrid);
      LatticeFermion res4(UGrid);
      LatticeFermion high00(UGrid);
      double th0 = usecond();
      for(int s=0; s<Nd; s++){
        for(int cc=0; cc<Nc; cc++){
          PropToFerm<MobiusFermionD>(src4, source, s, cc);
          SolveHighProjectedN(D, HermOpEO, u, nk, src4, res4);
          if(s == 0 && cc == 0) high00 = res4;
        }
      }
      double th1 = usecond();
      double t_proj = (th1 - th0)*1.0e-6;
      LatticeFermion low4(UGrid);
      low4 = Zero();
      for(int i=0; i<nk; i++){
        ComplexD bi = innerProduct(b4v[i], eta4);
        low4 = low4 + (bi/sigma[i]) * a[i];
      }
      LatticeFermion resid(UGrid);
      resid = full4 - high00 - low4;
      RealD gate = std::sqrt(norm2(resid) / norm2(full4));
      std::cout << GridLogMessage << "# RESULT SPEED group " << g << " t=" << t << " N=" << nk
                << " t_plain=" << t_plain << " s t_proj=" << t_proj << " s speedup=" << t_plain/t_proj
                << " gate=" << gate << std::endl;
    }
  }

  std::cout << GridLogMessage << "# estimator bench v3 done." << std::endl;
  Grid_finalize();
  return 0;
}
