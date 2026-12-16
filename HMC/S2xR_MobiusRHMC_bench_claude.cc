/*************************************************************************************
    _claude -- Benchmark driver: Mobius domain wall fermions, RHMC, on S2 x R (QED3 Type B, LQ2).
    Plan: HMC/S2xR_MobiusRHMC_bench_impl_plan_claude.md

    Built on Grid feature/S2xR (P. Boyle): WilsonS2xRFermion, CayleyS2xRFermion,
    OneFlavourRationalRatioS2xRPseudoFermionAction, NonCompactU1S2xRGaugeAction.
    Skeleton follows tests/hmc/Test_hmc_S2xR_CayleyRHMC.cc.

    Algorithm sources:
      domain wall fermions : D. B. Kaplan, hep-lat/9206013; Y. Shamir, hep-lat/9303005;
                             V. Furman and Y. Shamir, hep-lat/9405004
      Mobius kernel        : R. C. Brower, H. Neff, K. Orginos, hep-lat/0409118, arXiv:1206.5214
      one flavour RHMC     : M. A. Clark and A. D. Kennedy, hep-lat/0608015
      multi-shift CG       : B. Jegerlehner, hep-lat/9612014
      Omelyan integrator   : I. P. Omelyan, I. M. Mryglod, R. Folk, Comput. Phys. Commun. 151 (2003) 272
      residual mass        : T. Blum et al. (RBC), hep-lat/0007038
      S2 x R discretisation: arXiv:2510.03085

    Modes:
      --mode setup : (C1) parameters, coupling file, grids, memory, exact byte counts, and the time of
                     --napply applications of Mdag M per Ls on a random gauge field.
      --mode mres  : (C2) setup, then quenched configurations (gauge-only HMC: --nquench, then --nmeas
                     configurations every --nsep trajectories, --qsteps Omelyan steps, --tau), and for every
                     Ls in --Ls-list on the SAME configurations: point-source propagator (4 spin columns, CG on
                     Mdag M to --tol, timed), C_PP(t), C_J5q(t), m_res(t) and its plateau (jackknife over configs).
      --mode rhmc  : (C3b) setup, quenched start (--nquench), PowerMethod check of lambda_max vs --hi, then
                     Nf' one flavour RHMC terms + gauge (nested with --nsteps-gauge n > 1): --nwarm forced-accept
                     and --ntraj timed Metropolis trajectories (BENCH_TRAJ / BENCH_ACTION / BENCH_SUMMARY), then m_res
                     and propagator timing on the last configuration. Uses the first Ls of --Ls-list.

    Usage:
      S2xR_MobiusRHMC_bench_claude --grid L.L.Nt.10 --mpi 1.1.a.b --coeff f.h5 [--mode setup|mres]
          [--Ls-list 8.12.16] [--b 0.5] [--c 0.5] [--M5 1.2] [--mass 0.0] [--napply 10] [--seed 1]
          [--nquench 50] [--nmeas 1] [--nsep 10] [--qsteps 10] [--tau 1.0]
          [--src x.y.patch (default L/2.L/2.0)] [--tsrc 0] [--tmin (default max(2,Nt/8))] [--tol 1e-10] [--maxiter 50000]
          rhmc: [--Nfp 1] [--nsteps 12] [--nsteps-gauge 1] [--nwarm 2] [--ntraj 3] [--degree 14] [--lo 1e-3] [--hi 500]
                [--tol 1e-10 (action)] [--mdtol 1e-8] [--boundsfreq 20 (0 = off; the check ABORTS if the
                 Remez x^-1/2 error > 100 tol, likely for massless at small --lo and degree 14)]

    m_res (T. Blum et al., hep-lat/0007038; port of Grid CayleyFermion5D::ContractJ5q):
      psi = M^-1 ImportPhysicalSource(eta), eta = point source, spin column alpha
      q   = P_- psi(0) + P_+ psi(Ls-1)               (ExportPhysicalSolution)
      p   = P_+ psi(Ls/2-1) + P_- psi(Ls/2)          (midpoint)
      C_PP(t) = sum_x sum_alpha |q|^2 ,  C_J5q(t) = sum_x sum_alpha |p|^2 ,  m_res(t) = C_J5q(t)/C_PP(t)
      plain site sums over the sphere slice, poles included (plan Q7 default)

    Conventions (CayleyS2xRFermion.h): M = D_W(-M5) (b + c S) + 1 - S, wall mass m couples s=0 and s=Ls-1.
    b = c = 1/2 gives the kernel H = \gamma_5 D_W(-M5) (Neuberger kernel, tanh approximation).
*************************************************************************************/
#include <Grid/Grid.h>
#include <Grid/qcd/action/gauge/NonCompactU1S2xRGaugeAction.h>
#include <Grid/qcd/action/fermion/CayleyS2xRFermion.h>
#include <Grid/qcd/utils/IcosahedralCouplingFile.h>

using namespace std;
using namespace Grid;

#ifdef HAVE_HDF5

typedef IcosahedralNonCompactU1Gimpl Gimpl;
typedef Gimpl::Field                 Field;
typedef Gimpl::ComplexField          ComplexField;
typedef Gimpl::TriangleWeightField   TriangleWeightField;
typedef Gimpl::RectangleWeightField  RectangleWeightField;
typedef WilsonS2xRFermion<Gimpl>     WilsonOperator;
typedef CayleyS2xRFermion<Gimpl>     CayleyOperator;
typedef WilsonOperator::LegField     LegField;
typedef CayleyOperator::FermionField FermionField;

////////////////////////////////////////////////////////////////////////////////////////
// Command line
////////////////////////////////////////////////////////////////////////////////////////
struct BenchParams {
  std::string coeff;
  std::string mode = "setup";
  std::vector<int> LsList = {8};
  RealD b      = 0.5;
  RealD c      = 0.5;
  RealD M5     = 1.2;
  RealD mass   = 0.0;       // massless (NM 2026-12-15)
  int   napply = 10;
  int   seed   = 1;
  // Stage A, m_res (C2)
  int   nmeas  = 1;
  int   nsep   = 10;
  int   qsteps = 10;
  std::vector<int> src;     // x.y.patch; empty = L/2.L/2.0, resolved in main
  int   tsrc   = 0;
  int   tmin   = -1;        // -1 = max(2,Nt/8)
  // RHMC (C3b); parsed and logged now
  int   Nfp          = 1;
  RealD tau          = 1.0;
  int   nsteps       = 12;
  int   nsteps_gauge = 1;   // gauge steps per fermion step; 1 = single level
  int   nquench      = 50;
  int   nwarm        = 2;
  int   ntraj        = 3;
  int   degree       = 14;
  RealD lo           = 1.0e-3;
  RealD hi           = 500.0;
  RealD tol          = 1.0e-10;
  RealD mdtol        = 1.0e-8;
  int   maxiter      = 50000;
  int   boundsfreq   = 20;     // every n-th action evaluation: GRID_ASSERTs |approx error| < 100 tol; 0 = off

  void Parse(int argc,char **argv)
  {
    auto has = [&] (const std::string &o) { return GridCmdOptionExists(argv,argv+argc,o); };
    auto str = [&] (const std::string &o) { return GridCmdOptionPayload(argv,argv+argc,o); };
    auto getI = [&] (const std::string &o,int &v)   { if ( has(o) ) v = std::stoi(str(o)); };
    auto getR = [&] (const std::string &o,RealD &v) { if ( has(o) ) v = std::stod(str(o)); };
    GRID_ASSERT(has("--coeff"));
    coeff = str("--coeff");
    if ( has("--mode") )    mode = str("--mode");
    if ( has("--Ls-list") ) GridCmdOptionIntVector(str("--Ls-list"),LsList);
    getR("--b",b);   getR("--c",c);   getR("--M5",M5);   getR("--mass",mass);
    getI("--napply",napply);   getI("--seed",seed);
    getI("--nmeas",nmeas);   getI("--nsep",nsep);   getI("--qsteps",qsteps);
    getI("--tsrc",tsrc);   getI("--tmin",tmin);
    if ( has("--src") ) GridCmdOptionIntVector(str("--src"),src);
    getI("--Nfp",Nfp);   getR("--tau",tau);   getI("--nsteps",nsteps);   getI("--nsteps-gauge",nsteps_gauge);
    getI("--nquench",nquench);   getI("--nwarm",nwarm);   getI("--ntraj",ntraj);
    getI("--degree",degree);   getR("--lo",lo);   getR("--hi",hi);
    getR("--tol",tol);   getR("--mdtol",mdtol);   getI("--maxiter",maxiter);   getI("--boundsfreq",boundsfreq);
    GRID_ASSERT(LsList.size()>0);
    GRID_ASSERT((mode=="setup")||(mode=="mres")||(mode=="rhmc"));
  }
  void Log(void) const
  {
    std::cout << GridLogMessage << "BENCH_PARAM coeff "<<coeff<<" mode "<<mode<<" Ls-list";
    for(auto ls : LsList) std::cout << " "<<ls;
    std::cout << " b "<<b<<" c "<<c<<" M5 "<<M5<<" mass "<<mass<<" napply "<<napply<<" seed "<<seed<<std::endl;
    std::cout << GridLogMessage << "BENCH_PARAM nmeas "<<nmeas<<" nsep "<<nsep<<" qsteps "<<qsteps<<" src";
    for(auto x : src) std::cout << " "<<x;
    std::cout << " tsrc "<<tsrc<<" tmin "<<tmin<<std::endl;
    std::cout << GridLogMessage << "BENCH_PARAM Nfp "<<Nfp<<" tau "<<tau<<" nsteps "<<nsteps<<" nsteps_gauge "<<nsteps_gauge
	      << " nquench "<<nquench<<" nwarm "<<nwarm<<" ntraj "<<ntraj
	      << " degree "<<degree<<" lo "<<lo<<" hi "<<hi<<" tol "<<tol<<" mdtol "<<mdtol<<" maxiter "<<maxiter<<" boundsfreq "<<boundsfreq<<std::endl;
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Coupling file fields. Owned here, borrowed by the actions and operators: must outlive them.
////////////////////////////////////////////////////////////////////////////////////////
struct CouplingFields {
  TriangleWeightField  TriW;
  RectangleWeightField RectW;
  LegField     Kappa;
  LegField     Tangent;
  LegField     SpinPhase;
  ComplexField H;
  ComplexField MassWeight;
  WilsonS2xRGeometry<Gimpl> Geometry;

  CouplingFields(IcosahedralCouplingFile &File,GridBase *EdgeGrid,GridBase *VertexGrid)
    : TriW(EdgeGrid), RectW(EdgeGrid),
      Kappa(VertexGrid), Tangent(VertexGrid), SpinPhase(VertexGrid),
      H(VertexGrid), MassWeight(VertexGrid)
  {
    File.FillTriangleWeights(TriW);
    File.FillRectangleWeights(RectW);
    File.FillFermionFields(Kappa,Tangent,SpinPhase,H,MassWeight);
    Geometry.Kappa      = &Kappa;
    Geometry.Tangent    = &Tangent;
    Geometry.SpinPhase  = &SpinPhase;
    Geometry.H          = &H;
    Geometry.MassWeight = &MassWeight;
  }
  CouplingFields(const CouplingFields &) = delete;
  CouplingFields &operator=(const CouplingFields &) = delete;
};

////////////////////////////////////////////////////////////////////////////////////////
// One Ls: 5D grid, the Mobius operator at wall mass m and its Pauli-Villars partner (wall mass 1).
// The 4D Wilson kernel Dw is shared by every Ls and borrowed.
////////////////////////////////////////////////////////////////////////////////////////
struct MobiusLevel {
  int Ls;
  GridCartesianCrossIcosahedron Grid5;
  CayleyOperator Ddwf;
  CayleyOperator Dpv;

  static Coordinate Latt5(int Ls,const Coordinate &l) { return Coordinate({Ls,l[0],l[1],l[2],l[3]}); }
  static Coordinate Simd5(void)                       { return Coordinate({1,1,1,vComplex::Nsimd(),1}); }
  static Coordinate Mpi5 (const Coordinate &m)        { return Coordinate({1,m[0],m[1],m[2],m[3]}); }

  MobiusLevel(int Ls_,const Coordinate &latt,const Coordinate &mpi,WilsonOperator &Dw,const BenchParams &P)
    : Ls(Ls_),
      Grid5(Latt5(Ls_,latt),Simd5(),Mpi5(mpi),IcosahedralVertices,1),
      Ddwf(&Dw,&Grid5,P.b,P.c,P.mass),
      Dpv (&Dw,&Grid5,P.b,P.c,1.0)
  {
  }
  MobiusLevel(const MobiusLevel &) = delete;
  MobiusLevel &operator=(const MobiusLevel &) = delete;

  RealD FermionBytes(void) { return (RealD)Grid5.gSites()*sizeof(FermionField::scalar_object); }

  // Seconds per application of Mdag M (Ddwf) on a gaussian 5D field, after one untimed warm-up call
  RealD TimeMdagM(GridParallelRNG &pRNG,GridBase *VertexGrid,int napply)
  {
    FermionField x(&Grid5);
    FermionField y(&Grid5);
    S2xRGaussianPseudoFermion(pRNG,VertexGrid,x);
    S2xRMdagMOperator<CayleyOperator> MdagM(&Ddwf);
    MdagM.HermOp(x,y);
    RealD t0 = usecond();
    for(int n=0;n<napply;n++){
      MdagM.HermOp(x,y);
    }
    RealD t1 = usecond();
    GRID_ASSERT(norm2(y)>0.0);
    return (t1-t0)/1.0e6/napply;
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Gauge-only HMC: non-compact U(1) with the coupling-file weights (beta = 1, weights carry the couplings),
// Omelyan integrator (Omelyan, Mryglod, Folk, CPC 151 (2003) 272), Metropolis as in Test_hmc_S2xR_CayleyRHMC.
////////////////////////////////////////////////////////////////////////////////////////
typedef Representations<EmptyRep<Field> >                       RepresentationPolicy;
typedef NoSmearing<Gimpl>                                       SmearingPolicy;
typedef ActionSet<Field,RepresentationPolicy>                   ActionSetType;
typedef ActionLevel<Field,RepresentationPolicy>                 ActionLevelType;
typedef MinimumNorm2<Gimpl,SmearingPolicy,RepresentationPolicy> OmelyanType;

struct QuenchedHMC {
  NonCompactU1S2xRGaugeAction<Gimpl> GaugeAction;
  // ActionLevel::actions is a reference to the level's own vector (ActionSet.h), and a copy keeps referring
  // to the original. The level pushed into TheAction must therefore outlive the Integrator: a member declared
  // before TheAction, as in tests/hmc/Test_hmc_S2xR_NonCompactU1.cc. A constructor-local level dangles
  // (SCC job 9270454: segfault in Integrator::refresh, the action pointer read back as the vtable address).
  ActionLevelType Level;
  ActionSetType  TheAction;
  SmearingPolicy Smearing;
  std::unique_ptr<OmelyanType> Integrator;
  int ntraj   = 0;
  int naccept = 0;

  QuenchedHMC(GridBase *VertexGrid,CouplingFields &C,IcosahedralSupport<Gimpl> &Support,int nsteps,RealD tau)
    : GaugeAction(1.0,&C.TriW,&C.RectW,&Support),
      Level(1)
  {
    // ActionLevelType Level(1);
    Level.push_back(&GaugeAction);
    TheAction.push_back(Level);
    IntegratorParameters MD(nsteps,tau);
    Integrator.reset(new OmelyanType(VertexGrid,MD,TheAction,Smearing));
  }
  // TheAction holds a pointer to GaugeAction and refers to Level: not copyable
  QuenchedHMC(const QuenchedHMC &) = delete;
  QuenchedHMC &operator=(const QuenchedHMC &) = delete;
  void Trajectory(Field &A,GridSerialRNG &sRNG,GridParallelRNG &pRNG)
  {
    Field Anew(A.Grid());
    Anew = A;
    RealD t0 = usecond();
    Integrator->refresh(Anew,sRNG,pRNG);
    RealD H0 = Integrator->S(Anew);
    Integrator->integrate(Anew);
    RealD H1 = Integrator->S(Anew);
    RealD dH = H1-H0;
    RealD rn;
    random(sRNG,rn);
    bool accept = (dH<0.0) || (rn < exp(-dH));
    if ( accept ) {
      A = Anew;
      naccept++;
    }
    ntraj++;
    std::cout << GridLogMessage << "BENCH_QUENCH traj "<<ntraj<<" dH "<<dH<<(accept ? " accepted" : " rejected")
	      << " sec "<<(usecond()-t0)/1.0e6<<" acc_rate "<<(RealD)naccept/ntraj<<std::endl;
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Time-slice sums of a site density, poles included. LatticeCoordinate fills the pole sites with their
// time coordinate (Lattice_coordinate.h); the sum is a host loop over the local sites plus a global sum.
// CheckCounts() verifies the lane handling: a field of ones must give 10 L^2 + 2 on every slice.
////////////////////////////////////////////////////////////////////////////////////////
struct TimeSlicer {
  GridBase *grid;
  int Nt;
  ComplexField tc;

  TimeSlicer(GridBase *grid_,int Nt_) : grid(grid_), Nt(Nt_), tc(grid_)
  {
    LatticeCoordinate(tc,2);
  }
  std::vector<RealD> Sum(const ComplexField &d)
  {
    std::vector<RealD> s(Nt,0.0);
    autoView(d_v,d ,CpuRead);
    autoView(t_v,tc,CpuRead);
    for(int o=0;o<(int)grid->oSites();o++){
      for(int l=0;l<(int)grid->iSites();l++){
	int t = (int)std::lround(real(TensorRemove(extractLane(l,t_v[o]))));
	GRID_ASSERT((t>=0)&&(t<Nt));
	s[t] += real(TensorRemove(extractLane(l,d_v[o])));
      }
    }
    grid->GlobalSumVector(&s[0],Nt);
    return s;
  }
  void CheckCounts(int NV)
  {
    ComplexField one(grid);
    one = ComplexD(1.0);
    std::vector<RealD> s = Sum(one);
    for(int t=0;t<Nt;t++){
      if ( std::fabs(s[t]-NV) > 0.5 ) {
	std::cout << GridLogMessage << "TimeSlicer: slice "<<t<<" has "<<s[t]<<" sites, expected "<<NV<<std::endl;
	GRID_ASSERT(0);
      }
    }
    std::cout << GridLogMessage << "TimeSlicer: every slice has "<<NV<<" sites (poles included): OK"<<std::endl;
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// m_res for one Ls: point-source propagators on each configuration, correlators relative to the source
// time, plateau with a jackknife over configurations (T. Blum et al., hep-lat/0007038).
////////////////////////////////////////////////////////////////////////////////////////
struct MresAccumulator {
  int Ls;
  int Nt;
  int tsrc;
  int tmin;
  std::vector<std::vector<RealD> > CPP;   // [cfg][dt]
  std::vector<std::vector<RealD> > CJ;    // [cfg][dt]
  std::vector<int>   iters;               // per column solve
  std::vector<RealD> secs;                // per column solve

  MresAccumulator(int Ls_,int Nt_,int tsrc_,int tmin_) : Ls(Ls_), Nt(Nt_), tsrc(tsrc_), tmin(tmin_) {}

  void Measure(MobiusLevel &lev,GridBase *VertexGrid,TimeSlicer &T,const Coordinate &src,const BenchParams &P,int cfg)
  {
    Gamma G5(Gamma::Algebra::Gamma5);
    FermionField eta(VertexGrid);
    FermionField q(VertexGrid);
    FermionField a(VertexGrid);
    FermionField b(VertexGrid);
    FermionField g5(VertexGrid);
    FermionField p(VertexGrid);
    FermionField src5(&lev.Grid5);
    FermionField rhs(&lev.Grid5);
    FermionField psi(&lev.Grid5);
    FermionField chk(&lev.Grid5);
    ComplexField dPP(VertexGrid);
    ComplexField dJ(VertexGrid);
    dPP = Zero();
    dJ  = Zero();
    S2xRMdagMOperator<CayleyOperator> MdagM(&lev.Ddwf);
    ConjugateGradient<FermionField> CG(P.tol,P.maxiter,false);

    for(int alpha=0;alpha<Ns;alpha++){
      // Solve M psi = S[eta] as Mdag M psi = Mdag S[eta]
      FermionField::scalar_object s = Zero();
      s()(alpha)(0) = ComplexD(1.0);
      eta = Zero();
      pokeSite(s,eta,src);
      lev.Ddwf.ImportPhysicalSource(eta,src5);
      lev.Ddwf.Mdag(src5,rhs);
      psi = Zero();
      RealD t0 = usecond();
      CG(MdagM,rhs,psi);
      RealD sec = (usecond()-t0)/1.0e6;
      lev.Ddwf.M(psi,chk);
      chk = chk - src5;
      RealD resid = std::sqrt(norm2(chk)/norm2(src5));
      iters.push_back(CG.IterationsToComplete);
      secs.push_back(sec);
      std::cout << GridLogMessage << "BENCH_PROP cfg "<<cfg<<" Ls "<<Ls<<" alpha "<<alpha
		<< " iters "<<CG.IterationsToComplete<<" sec "<<sec<<" true_resid_M "<<resid
		<< (CG.IterationsToComplete>=P.maxiter ? " NOT_CONVERGED" : "")<<std::endl;

      // 4D quark and midpoint field
      lev.Ddwf.ExportPhysicalSolution(psi,q);
      IcosahedralExtractSlice(a,psi,Ls/2-1);
      IcosahedralExtractSlice(b,psi,Ls/2);
      g5 = G5*a;
      p  = (a+g5)*0.5;
      g5 = G5*b;
      p  = p + (b-g5)*0.5;
      dPP = dPP + localInnerProduct(q,q);
      dJ  = dJ  + localInnerProduct(p,p);
    }

    std::vector<RealD> spp = T.Sum(dPP);
    std::vector<RealD> sj  = T.Sum(dJ);
    std::vector<RealD> cpp(Nt), cj(Nt);
    for(int t=0;t<Nt;t++){
      int dt = (t-tsrc+Nt)%Nt;
      cpp[dt] = spp[t];
      cj[dt]  = sj[t];
    }
    CPP.push_back(cpp);
    CJ.push_back(cj);
    for(int dt=0;dt<Nt;dt++){
      std::cout << GridLogMessage << "BENCH_MRES_T cfg "<<cfg<<" Ls "<<Ls<<" dt "<<dt
		<< " C_PP "<<cpp[dt]<<" C_J5q "<<cj[dt]<<" mres "<<cj[dt]/cpp[dt]<<std::endl;
    }
  }

  // Plateau: mean of C_J5q(dt)/C_PP(dt) over tmin <= dt <= Nt-tmin
  RealD Plateau(const std::vector<RealD> &pp,const std::vector<RealD> &j) const
  {
    RealD s = 0.0;
    int   n = 0;
    for(int dt=tmin;dt<=Nt-tmin;dt++){
      s += j[dt]/pp[dt];
      n++;
    }
    return s/n;
  }

  void Report(int L,const Coordinate &mpi) const
  {
    int ncfg = CPP.size();
    std::vector<RealD> totPP(Nt,0.0), totJ(Nt,0.0);
    for(int k=0;k<ncfg;k++){
      for(int dt=0;dt<Nt;dt++){
	totPP[dt] += CPP[k][dt];
	totJ[dt]  += CJ[k][dt];
      }
    }
    RealD mres = Plateau(totPP,totJ);
    RealD err  = 0.0;
    if ( ncfg > 1 ) {
      std::vector<RealD> jk(ncfg);
      RealD mean = 0.0;
      for(int k=0;k<ncfg;k++){
	std::vector<RealD> pp(Nt), j(Nt);
	for(int dt=0;dt<Nt;dt++){
	  pp[dt] = totPP[dt]-CPP[k][dt];
	  j[dt]  = totJ[dt] -CJ[k][dt];
	}
	jk[k] = Plateau(pp,j);
	mean += jk[k]/ncfg;
      }
      for(int k=0;k<ncfg;k++){
	err += (jk[k]-mean)*(jk[k]-mean);
      }
      err = std::sqrt(err*(ncfg-1)/ncfg);
    }
    RealD itmean = 0.0, secmean = 0.0;
    int itmax = 0;
    for(size_t i=0;i<iters.size();i++){
      itmean  += (RealD)iters[i]/iters.size();
      secmean += secs[i]/secs.size();
      itmax    = std::max(itmax,iters[i]);
    }
    for(int dt=0;dt<Nt;dt++){
      std::cout << GridLogMessage << "BENCH_MRES_AVG Ls "<<Ls<<" dt "<<dt<<" mres "<<totJ[dt]/totPP[dt]<<std::endl;
    }
    std::cout << GridLogMessage << "BENCH_MRES L "<<L<<" Nt "<<Nt<<" Ls "<<Ls<<" mpi "<<mpi
	      << " mres "<<mres<<" err "<<err<<" ncfg "<<ncfg<<" window "<<tmin<<".."<<Nt-tmin
	      << " cg_iters_mean "<<itmean<<" cg_iters_max "<<itmax
	      << " sec_per_column "<<secmean<<" sec_per_propagator(4 col) "<<4.0*secmean<<std::endl;
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Stage B: Nf' one flavour rational ratio terms (Clark and Kennedy, hep-lat/0608015) of the Mobius operator
// over its Pauli-Villars partner, plus the gauge action. Remez via AlgRemez, multishift CG (Jegerlehner,
// hep-lat/9612014). Single MD level, or with --nsteps-gauge n > 1 the gauge action on a nested level with
// n substeps per fermion step (Sexton and Weingarten, Nucl. Phys. B380 (1992) 665). Omelyan on every level.
// CG iteration counts come from the solvers' own log lines; BENCH_PHASE markers attribute them to phases.
////////////////////////////////////////////////////////////////////////////////////////
typedef OneFlavourRationalRatioS2xRPseudoFermionAction<CayleyOperator> FermionActionType;

struct RhmcBenchmark {
  NonCompactU1S2xRGaugeAction<Gimpl> GaugeAction;
  std::vector<std::unique_ptr<FermionActionType> > FermionActions;
  // Levels are members declared before TheAction: ActionLevel::actions refers to the level itself (see QuenchedHMC)
  ActionLevelType Level1;
  ActionLevelType Level2;
  ActionSetType  TheAction;
  SmearingPolicy Smearing;
  std::unique_ptr<OmelyanType> Integrator;
  OneFlavourRationalParams Params;
  RealD remezSec = 0.0;
  // timed (Metropolis) trajectories
  std::vector<RealD> secTraj;
  std::vector<RealD> dHs;
  int naccept = 0;

  RhmcBenchmark(GridBase *VertexGrid,CouplingFields &C,IcosahedralSupport<Gimpl> &Support,MobiusLevel &lev,const BenchParams &P)
    : GaugeAction(1.0,&C.TriW,&C.RectW,&Support),
      Level1(1),
      Level2((P.nsteps_gauge > 1) ? P.nsteps_gauge : 1)
  {
    Params.lo              = P.lo;
    Params.hi              = P.hi;
    Params.MaxIter         = P.maxiter;
    Params.tolerance       = P.tol;
    Params.mdtolerance     = P.mdtol;
    Params.degree          = P.degree;
    Params.precision       = 64;
    Params.BoundsCheckFreq = P.boundsfreq;   // Bounds.h GRID_ASSERTs the x^-1/2 approximation to 100*tol
    RealD t0 = usecond();
    for(int f=0;f<P.Nfp;f++){
      FermionActions.emplace_back(new FermionActionType(&lev.Dpv,&lev.Ddwf,Params));
    }
    remezSec = (usecond()-t0)/1.0e6;
    std::cout << FermionActions[0]->LogParameters();
    std::cout << GridLogMessage << "BENCH_REMEZ Nfp "<<P.Nfp<<" degree "<<P.degree<<" lo "<<P.lo<<" hi "<<P.hi
	      << " sec(all Nfp terms) "<<remezSec<<std::endl;

    // ActionLevelType Level1(1);
    for(auto &fa : FermionActions) Level1.push_back(fa.get());
    if ( P.nsteps_gauge <= 1 ) {
      Level1.push_back(&GaugeAction);
      TheAction.push_back(Level1);
    } else {
      // ActionLevelType Level2(P.nsteps_gauge);
      Level2.push_back(&GaugeAction);
      TheAction.push_back(Level1);
      TheAction.push_back(Level2);
    }
    IntegratorParameters MD(P.nsteps,P.tau);
    Integrator.reset(new OmelyanType(VertexGrid,MD,TheAction,Smearing));
  }
  // TheAction holds pointers to members: not copyable
  RhmcBenchmark(const RhmcBenchmark &) = delete;
  RhmcBenchmark &operator=(const RhmcBenchmark &) = delete;

  // One trajectory; metropolis = false forces acceptance (warm-up)
  void Trajectory(Field &A,GridSerialRNG &sRNG,GridParallelRNG &pRNG,bool metropolis,int k)
  {
    const char *kind = metropolis ? "timed" : "warm";
    for(auto &fa : FermionActions) fa->reset_timer();
    GaugeAction.reset_timer();

    Field Anew(A.Grid());
    Anew = A;
    RealD t0 = usecond();
    std::cout << GridLogMessage << "BENCH_PHASE "<<kind<<" traj "<<k<<" refresh"<<std::endl;
    Integrator->refresh(Anew,sRNG,pRNG);
    RealD t1 = usecond();
    std::cout << GridLogMessage << "BENCH_PHASE "<<kind<<" traj "<<k<<" S_start"<<std::endl;
    RealD H0 = Integrator->S(Anew);
    RealD t2 = usecond();
    std::cout << GridLogMessage << "BENCH_PHASE "<<kind<<" traj "<<k<<" integrate"<<std::endl;
    Integrator->integrate(Anew);
    RealD t3 = usecond();
    std::cout << GridLogMessage << "BENCH_PHASE "<<kind<<" traj "<<k<<" S_end"<<std::endl;
    RealD H1 = Integrator->S(Anew);
    RealD t4 = usecond();
    std::cout << GridLogMessage << "BENCH_PHASE "<<kind<<" traj "<<k<<" done"<<std::endl;

    RealD dH = H1-H0;
    bool accept = true;
    if ( metropolis ) {
      RealD rn;
      random(sRNG,rn);
      accept = (dH<0.0) || (rn < exp(-dH));
      secTraj.push_back((t4-t0)/1.0e6);
      dHs.push_back(dH);
      if ( accept ) naccept++;
    }
    if ( accept ) A = Anew;

    std::cout << GridLogMessage << "BENCH_TRAJ "<<kind<<" "<<k<<" sec "<<(t4-t0)/1.0e6
	      << " refresh "<<(t1-t0)/1.0e6<<" S_start "<<(t2-t1)/1.0e6<<" integrate "<<(t3-t2)/1.0e6
	      << " S_end "<<(t4-t3)/1.0e6<<" dH "<<dH<<(accept ? " accepted" : " rejected")<<std::endl;
    for(size_t f=0;f<FermionActions.size();f++){
      auto &fa = FermionActions[f];
      std::cout << GridLogMessage << "BENCH_ACTION "<<kind<<" "<<k<<" fermion "<<f
		<< " deriv_s "<<fa->deriv_timer()/1.0e6<<" S_s "<<fa->S_timer()/1.0e6
		<< " refresh_s "<<fa->refresh_timer()/1.0e6<<" force_max "<<fa->deriv_max_average()<<std::endl;
    }
    std::cout << GridLogMessage << "BENCH_ACTION "<<kind<<" "<<k<<" gauge"
	      << " deriv_s "<<GaugeAction.deriv_timer()/1.0e6<<" S_s "<<GaugeAction.S_timer()/1.0e6
	      << " force_max "<<GaugeAction.deriv_max_average()<<std::endl;
  }

  void Summary(int L,int Nt,int Ls,const Coordinate &mpi,const BenchParams &P) const
  {
    int n = secTraj.size();
    if ( n==0 ) return;
    std::vector<RealD> s = secTraj;
    std::sort(s.begin(),s.end());
    RealD median = (n%2) ? s[n/2] : 0.5*(s[n/2-1]+s[n/2]);
    RealD mean = 0.0, expdH = 0.0;
    for(int i=0;i<n;i++){
      mean  += secTraj[i]/n;
      expdH += exp(-dHs[i])/n;
    }
    std::cout << GridLogMessage << "BENCH_SUMMARY L "<<L<<" Nt "<<Nt<<" Ls "<<Ls<<" mpi "<<mpi
	      << " Nfp "<<P.Nfp<<" b "<<P.b<<" c "<<P.c<<" M5 "<<P.M5<<" mass "<<P.mass
	      << " tau "<<P.tau<<" nsteps "<<P.nsteps<<" nsteps_gauge "<<P.nsteps_gauge
	      << " degree "<<P.degree<<" lo "<<P.lo<<" hi "<<P.hi<<" tol "<<P.tol<<" mdtol "<<P.mdtol
	      << " ntimed "<<n<<" sec_traj_median "<<median<<" sec_traj_mean "<<mean
	      << " acc "<<(RealD)naccept/n<<" exp_mdH "<<expdH<<" remez_sec "<<remezSec<<std::endl;
  }
};

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);

  BenchParams P;
  P.Parse(argc,argv);
  P.Log();

  ///////////////////////////////////////////////////////////
  // Grids. SIMD lanes run in the flat (time) direction only.
  ///////////////////////////////////////////////////////////
  Coordinate latt_size   = GridDefaultLatt();
  Coordinate simd_layout({1,1,vComplex::Nsimd(),1});
  Coordinate mpi_layout  = GridDefaultMpi();
  GRID_ASSERT(latt_size.size()==4);
  GRID_ASSERT(latt_size[0]==latt_size[1]);
  GRID_ASSERT(latt_size[3]==10);
  const int L  = latt_size[0];
  const int Nt = latt_size[2];
  std::cout << GridLogMessage << "BENCH_GRID L "<<L<<" Nt "<<Nt<<" mpi "<<mpi_layout
	    << " ranks "<<mpi_layout[0]*mpi_layout[1]*mpi_layout[2]*mpi_layout[3]
	    << " Nsimd "<<vComplex::Nsimd()<<" local Nt "<<Nt/mpi_layout[2]<<std::endl;

  GridCartesianCrossIcosahedron EdgeGrid  (latt_size,simd_layout,mpi_layout,IcosahedralEdges);
  GridCartesianCrossIcosahedron VertexGrid(latt_size,simd_layout,mpi_layout,IcosahedralVertices);
  IcosahedralSupport<Gimpl> Support(&VertexGrid,&EdgeGrid);

  ///////////////////////////////////////////////////////////
  // Couplings
  ///////////////////////////////////////////////////////////
  IcosahedralCouplingFile File;
  File.Read(P.coeff);
  GRID_ASSERT(File.L==L);
  const int NV = 10*L*L+2;
  GRID_ASSERT(File.Nvertex()==NV);
  std::cout << GridLogMessage << "BENCH_COEFF L "<<File.L<<" gsqR "<<File.gsqR<<" atbare "<<File.atbare<<" a_s "<<File.a_s
	    << " g2as(gsqR*a_s, a_s in units of R) "<<File.gsqR*File.a_s<<" geometry "<<File.geometry<<" normalisation "<<File.normalisation
	    << " spacing "<<File.spacing<<std::endl;
  CouplingFields Couplings(File,&EdgeGrid,&VertexGrid);

  ///////////////////////////////////////////////////////////
  // Gauge field, Wilson kernel (mass -M5), one Mobius level per Ls
  ///////////////////////////////////////////////////////////
  std::vector<int> pseeds({P.seed,P.seed+1,P.seed+2,P.seed+3});
  std::vector<int> sseeds({P.seed+4,P.seed+5,P.seed+6,P.seed+7});
  GridParallelRNG pRNG(&EdgeGrid);
  pRNG.SeedFixedIntegers(pseeds);
  GridSerialRNG sRNG;
  sRNG.SeedFixedIntegers(sseeds);

  Field A(&VertexGrid);
  Gimpl::ColdConfiguration(pRNG,A);
  WilsonOperator Dw(A,&Support,Couplings.Geometry,-P.M5);

  std::vector<std::unique_ptr<MobiusLevel> > Levels;
  for(auto Ls : P.LsList){
    Levels.emplace_back(new MobiusLevel(Ls,latt_size,mpi_layout,Dw,P));
    std::cout << GridLogMessage << "Ls "<<Ls<<" : "<<Levels.back()->Ddwf.Description()<<std::endl;
  }

  ///////////////////////////////////////////////////////////
  // Exact sizes (formula vs Grid's site count; poles included)
  ///////////////////////////////////////////////////////////
  RealD gaugeBytes   = (RealD)VertexGrid.gSites()*sizeof(Field::scalar_object);
  RealD gaugeFormula = 64.0*NV*Nt;
  std::cout << GridLogMessage << "BENCH_BYTES gauge "<<gaugeBytes<<" formula 64*NV*Nt "<<gaugeFormula
	    << " vertex gSites "<<VertexGrid.gSites()<<" NV*Nt "<<(RealD)NV*Nt<<std::endl;
  for(auto &lev : Levels){
    std::cout << GridLogMessage << "BENCH_BYTES Ls "<<lev->Ls<<" fermion5D "<<lev->FermionBytes()
	      << " formula 64*Ls*NV*Nt "<<64.0*lev->Ls*NV*Nt<<std::endl;
  }
  HostMemoryReport(&VertexGrid,GridLogMessage,"after setup");

  ///////////////////////////////////////////////////////////
  // Mdag M timing on a random (not cold) gauge field
  ///////////////////////////////////////////////////////////
  Gimpl::RandomConfiguration(pRNG,A,0.3,1);
  Dw.ImportGauge(A);
  for(auto &lev : Levels){
    RealD sec = lev->TimeMdagM(pRNG,&VertexGrid,P.napply);
    std::cout << GridLogMessage << "BENCH_MDAGM L "<<L<<" Nt "<<Nt<<" Ls "<<lev->Ls<<" mpi "<<mpi_layout
	      << " sec_per_MdagM "<<sec<<" sites5D_per_sec "<<(RealD)lev->Grid5.gSites()/sec<<std::endl;
  }
  HostMemoryReport(&VertexGrid,GridLogMessage,"after MdagM timing");

  ///////////////////////////////////////////////////////////
  // Stage A: m_res on quenched configurations, every Ls on the same configurations (C2)
  ///////////////////////////////////////////////////////////
  // Point source and m_res plateau window (used by mres, and by rhmc on its last configuration)
  std::vector<int> ssrc = P.src;
  if ( ssrc.size()==0 ) ssrc = {L/2,L/2,0};
  GRID_ASSERT(ssrc.size()==3);
  GRID_ASSERT((ssrc[0]>=0)&&(ssrc[0]<L)&&(ssrc[1]>=0)&&(ssrc[1]<L)&&(ssrc[2]>=0)&&(ssrc[2]<10));
  GRID_ASSERT((P.tsrc>=0)&&(P.tsrc<Nt));
  Coordinate src({ssrc[0],ssrc[1],P.tsrc,ssrc[2]});   // x, y, t, patch
  int tmin = (P.tmin>=0) ? P.tmin : std::max(2,Nt/8);
  GRID_ASSERT(2*tmin<=Nt);
  std::cout << GridLogMessage << "BENCH_MRES_SETUP src "<<src<<" plateau window "<<tmin<<".."<<Nt-tmin<<std::endl;

  if ( P.mode == "mres" ) {
    TimeSlicer T(&VertexGrid,Nt);
    T.CheckCounts(NV);

    std::vector<MresAccumulator> Mres;
    for(auto &lev : Levels){
      Mres.emplace_back(lev->Ls,Nt,P.tsrc,tmin);
    }

    Gimpl::ColdConfiguration(pRNG,A);
    QuenchedHMC Quench(&VertexGrid,Couplings,Support,P.qsteps,P.tau);
    for(int traj=0;traj<P.nquench;traj++){
      Quench.Trajectory(A,sRNG,pRNG);
    }
    for(int cfg=0;cfg<P.nmeas;cfg++){
      if ( cfg>0 ) {
	for(int traj=0;traj<P.nsep;traj++){
	  Quench.Trajectory(A,sRNG,pRNG);
	}
      }
      Dw.ImportGauge(A);   // shared 4D kernel of every Ls
      for(size_t i=0;i<Levels.size();i++){
	Mres[i].Measure(*Levels[i],&VertexGrid,T,src,P,cfg);
      }
      if ( cfg==0 ) HostMemoryReport(&VertexGrid,GridLogMessage,"after first propagators");
    }
    for(auto &m : Mres){
      m.Report(L,mpi_layout);
    }
    std::cout << GridLogMessage << "BENCH_QUENCH_SUMMARY ntraj "<<Quench.ntraj<<" acc_rate "<<(RealD)Quench.naccept/Quench.ntraj<<std::endl;
  }

  ///////////////////////////////////////////////////////////
  // Stage B: RHMC cost at one Ls (the first of --Ls-list) (C3b)
  ///////////////////////////////////////////////////////////
  if ( P.mode == "rhmc" ) {
    if ( Levels.size()>1 ) {
      std::cout << GridLogMessage << "rhmc: --Ls-list has "<<Levels.size()<<" entries; using the first, Ls "<<Levels[0]->Ls<<std::endl;
    }
    MobiusLevel &lev = *Levels[0];

    // Quenched start
    Gimpl::ColdConfiguration(pRNG,A);
    {
      QuenchedHMC Quench(&VertexGrid,Couplings,Support,P.qsteps,P.tau);
      for(int traj=0;traj<P.nquench;traj++){
	Quench.Trajectory(A,sRNG,pRNG);
      }
    }
    Dw.ImportGauge(A);

    // Spectral range check: the Remez interval [lo,hi] must contain the spectra of Mdag M and Vdag V.
    // Only the top can be checked cheaply here; the action's BoundsCheckFreq check covers the approximation.
    {
      FermionField x(&lev.Grid5);
      S2xRGaussianPseudoFermion(pRNG,&VertexGrid,x);
      S2xRMdagMOperator<CayleyOperator> MdagM(&lev.Ddwf);
      S2xRMdagMOperator<CayleyOperator> VdagV(&lev.Dpv);
      PowerMethod<FermionField> Power;
      RealD lmaxM = Power(MdagM,x);
      RealD lmaxV = Power(VdagV,x);
      std::cout << GridLogMessage << "BENCH_SPECTRUM Ls "<<lev.Ls<<" lambda_max MdagM "<<lmaxM<<" VdagV "<<lmaxV
		<< " Remez [lo,hi] = ["<<P.lo<<","<<P.hi<<"]"<<std::endl;
      if ( std::max(lmaxM,lmaxV) > P.hi ) {
	std::cout << GridLogMessage << "BENCH_ABORT lambda_max "<<std::max(lmaxM,lmaxV)<<" exceeds --hi "<<P.hi
		  << ": rerun with a larger --hi (20% margin suggested)"<<std::endl;
	Grid_finalize();
	return 1;
      }
    }

    RhmcBenchmark R(&VertexGrid,Couplings,Support,lev,P);
    for(int k=0;k<P.nwarm;k++){
      R.Trajectory(A,sRNG,pRNG,false,k);
      if ( k==0 ) HostMemoryReport(&VertexGrid,GridLogMessage,"after first RHMC trajectory");
    }
    for(int k=0;k<P.ntraj;k++){
      R.Trajectory(A,sRNG,pRNG,true,k);
      if ( (k==0) && (P.nwarm==0) ) HostMemoryReport(&VertexGrid,GridLogMessage,"after first RHMC trajectory");
    }
    R.Summary(L,Nt,lev.Ls,mpi_layout,P);

    // m_res and one propagator timing on the last configuration
    TimeSlicer T(&VertexGrid,Nt);
    T.CheckCounts(NV);
    MresAccumulator M(lev.Ls,Nt,P.tsrc,tmin);
    Dw.ImportGauge(A);
    M.Measure(lev,&VertexGrid,T,src,P,0);
    M.Report(L,mpi_layout);
  }
  std::cout << GridLogMessage << "BENCH_DONE mode "<<P.mode<<std::endl;
  Grid_finalize();
}

#else

int main (int argc, char ** argv)
{
  Grid_init(&argc,&argv);
  std::cout << GridLogMessage << "S2xR_MobiusRHMC_bench_claude needs Grid configured with HDF5" << std::endl;
  Grid_finalize();
}

#endif
