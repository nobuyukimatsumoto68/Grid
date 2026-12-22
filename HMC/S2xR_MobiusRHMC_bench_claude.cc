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
      mass preconditioning : M. Hasenbusch, hep-lat/0107019; M. Hasenbusch and K. Jansen, hep-lat/0211042
                             (chain operators only so far; plan HMC/S2xR_MobiusRHMC_bench_hasenbusch_impl_plan_claude.md)
      lambda_min           : inverse iteration with Rayleigh quotient (Golub and Van Loan, Matrix Computations, ch. 7-8)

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
      --mode spectrum : (H2c) setup, quenched configurations as in mres, and for every Ls and every operator of the
                     Hasenbusch chain D(mass), D(h_1), ..., D(h_n), D(1) (--hb-masses h_1,...,h_n; empty = D(mass), D(1)):
                     lambda_max (PowerMethod) and lambda_min (inverse iteration) of Ddag D per configuration, the extremes
                     over configurations, and per chain factor a suggested Remez range lo = 0.5 min lambda_min,
                     hi = 1.25 max lambda_max over its numerator and denominator.
      Quench thermalisation (mres, rhmc, spectrum): --nquench-force forced-accept trajectories from the cold start,
                     then --nquench Metropolis ones; acceptance reported in blocks of 10 (BENCH_QUENCH_BLOCK).

    Usage:
      S2xR_MobiusRHMC_bench_claude --grid L.L.Nt.10 --mpi 1.1.a.b --coeff f.h5 [--mode setup|mres]
          [--Ls-list 8.12.16] [--b 0.5] [--c 0.5] [--M5 1.2] [--mass 0.0] [--napply 10] [--seed 1]
          [--nquench 50] [--nmeas 1] [--nsep 10] [--qsteps 10] [--tau 1.0]
          [--src x.y.patch (default L/2.L/2.0)] [--tsrc 0] [--tmin (default max(2,Nt/8))] [--tol 1e-10] [--maxiter 50000]
          mres: [--mres-local 1 (m_res per sink site vs geodesic distance, plan H7)] [--src-vertex 1 (second source
                 at a 5-fold vertex)] [--mres-bins 16] [--mres-out prefix]
          rhmc: [--Nfp 1] [--nsteps 12] [--nsteps-gauge 1] [--nwarm 2] [--ntraj 3] [--degree 14] [--lo 1e-3] [--hi 500]
                [--tol 1e-10 (action)] [--mdtol 1e-8] [--boundsfreq 20 (0 = off; the check ABORTS if the
                 Remez x^-1/2 error > 100 tol, likely for massless at small --lo and degree 14)]
          [--nquench-force 0] [--hb-masses 0.04,0.25,0.4,0.7] [--nsteps-hb 1]
          [--hb-lo l0,...,ln] [--hb-hi h0,...,hn] [--hb-degree d0,...,dn] (one per Hasenbusch factor)
          [--md-degree d] [--hb-md-degree d0,...,dn] (MD force Remez degree, global / per factor; 0 = action degree)
          rhmc: [--integrator fg|omelyan (default fg: Grid ForceGradient; the quench always uses Omelyan)]
          spectrum: [--spec-cgtol 1e-6] [--spec-maxit 50] [--spec-rtol 1e-3]
          rhmc: [--spec-every n (0 = off): chain spectra on the evolving configuration every n timed trajectories,
                 with BENCH_SPECTRUM_WARN when an operator leaves the Remez window of a factor that uses it]
                [--reverse-test n (0 = off): after the warm-up, n times: fresh momenta, integrate forward, flip P,
                 integrate back, flip P (BENCH_REVERSE: forward dH, H_back - H0, relative change of A and P)]
      --mode stot : (H6) trajectory-length scan at fixed step size tau/nsteps from one thermalised configuration:
                 [--stot-steps 2.3.4.6] [--stot-momenta 4] [--tflow 1.0] [--nflow 100]; same momenta and pseudofermions
                 for every length; decorrelation = |Delta S| of the spatially flowed gauge action (BENCH_STOT)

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
  // Quench thermalisation: forced-accept trajectories from the cold start before the Metropolis ones
  int   nquench_force = 0;
  // Hasenbusch wall masses h_1 < ... < h_n in (mass,1); empty = no splitting (plan H1)
  std::vector<RealD> hbMasses;
  // Hasenbusch layout and per-factor Remez (plan H2, H2c): factor k = D(h_{k+1}) / D(h_k), k = 0..n.
  // nsteps_hb > 1 puts factors 1..n on their own level with that many steps per outer step.
  // hbLo / hbHi / hbDegree: one entry per factor (n+1); empty = the global --lo / --hi / --degree.
  int   nsteps_hb = 1;
  // RHMC integrator (plan H2d): fg = Grid ForceGradient (default, as in RBC production), omelyan = MinimumNorm2
  std::string integrator = "fg";
  std::vector<RealD> hbLo;
  std::vector<RealD> hbHi;
  std::vector<int>   hbDegree;
  // MD (force) Remez degree (plan H4): global and per factor; 0 / empty = the action degree of that factor
  int   md_degree = 0;
  std::vector<int>   hbMdDegree;
  // --mode spectrum (plan H2c): inverse iteration for lambda_min
  RealD spec_cgtol = 1.0e-6;
  int   spec_maxit = 50;
  RealD spec_rtol  = 1.0e-3;
  // rhmc: measure the chain spectra on the evolving configuration every n timed trajectories (0 = off)
  int   spec_every = 0;
  // rhmc: number of reversibility tests after the warm-up (0 = off); they do not change the configuration
  int   reverse_test = 0;
  // --mode stot (plan H6): step counts at fixed step size tau/nsteps, momentum draws, spatial flow
  std::vector<int> stotSteps = {2,3,4,6};
  int   stot_momenta = 4;
  RealD tflow = 1.0;
  int   nflow = 100;
  // --mode mres, plan H7: m_res per sink site vs geodesic distance; second source at a 5-fold vertex
  int   mres_local = 0;
  int   src_vertex = 0;
  int   mres_bins  = 16;
  std::string mres_out = "mres_local";
  // --mode iotest (production I/O check, plan P1): Grid's BinaryHmcCheckpointer calls on the vertex-grid field
  std::string io_file = "";   // file prefix: <io_file>.lat (gauge), .rng (RNG), .x1 (field drawn after the RNG save)
  int   io_write = 0;
  int   io_read  = 0;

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
    getI("--nquench-force",nquench_force);
    if ( has("--hb-masses") ) {
      std::vector<std::string> hs;
      GridCmdOptionCSL(str("--hb-masses"),hs);
      for(auto &h : hs){
	hbMasses.push_back(std::stod(h));
      }
    }
    getI("--nsteps-hb",nsteps_hb);
    if ( has("--integrator") ) integrator = str("--integrator");
    GRID_ASSERT((integrator=="fg")||(integrator=="omelyan"));
    if ( has("--hb-lo") ) {
      std::vector<std::string> s;
      GridCmdOptionCSL(str("--hb-lo"),s);
      for(auto &x : s){
	hbLo.push_back(std::stod(x));
      }
    }
    if ( has("--hb-hi") ) {
      std::vector<std::string> s;
      GridCmdOptionCSL(str("--hb-hi"),s);
      for(auto &x : s){
	hbHi.push_back(std::stod(x));
      }
    }
    if ( has("--hb-degree") ) {
      std::vector<std::string> s;
      GridCmdOptionCSL(str("--hb-degree"),s);
      for(auto &x : s){
	hbDegree.push_back(std::stoi(x));
      }
    }
    getI("--md-degree",md_degree);
    if ( has("--hb-md-degree") ) {
      std::vector<std::string> s;
      GridCmdOptionCSL(str("--hb-md-degree"),s);
      for(auto &x : s){
	hbMdDegree.push_back(std::stoi(x));
      }
    }
    getR("--spec-cgtol",spec_cgtol);
    getI("--spec-maxit",spec_maxit);
    getR("--spec-rtol",spec_rtol);
    getI("--spec-every",spec_every);
    getI("--reverse-test",reverse_test);
    if ( has("--stot-steps") ) GridCmdOptionIntVector(str("--stot-steps"),stotSteps);
    getI("--stot-momenta",stot_momenta);
    getR("--tflow",tflow);
    getI("--nflow",nflow);
    getI("--mres-local",mres_local);
    getI("--src-vertex",src_vertex);
    getI("--mres-bins",mres_bins);
    if ( has("--mres-out") ) mres_out = str("--mres-out");
    if ( has("--io-file") ) io_file = str("--io-file");
    getI("--io-write",io_write);
    getI("--io-read",io_read);
    GRID_ASSERT(LsList.size()>0);
    // GRID_ASSERT((mode=="setup")||(mode=="mres")||(mode=="rhmc"));
    // GRID_ASSERT((mode=="setup")||(mode=="mres")||(mode=="rhmc")||(mode=="spectrum"));
    // GRID_ASSERT((mode=="setup")||(mode=="mres")||(mode=="rhmc")||(mode=="spectrum")||(mode=="stot"));
    GRID_ASSERT((mode=="setup")||(mode=="mres")||(mode=="rhmc")||(mode=="spectrum")||(mode=="stot")||(mode=="iotest"));
    if ( mode=="iotest" ) {
      GRID_ASSERT(io_file.size()>0);
      GRID_ASSERT(io_write||io_read);
    }
    // Hasenbusch masses strictly increasing inside (mass,1)
    RealD below = mass;
    for(auto h : hbMasses){
      GRID_ASSERT(h>below);
      GRID_ASSERT(h<1.0);
      below = h;
    }
    // Per-factor Remez lists: one entry per factor, or empty
    size_t nfactor = hbMasses.size()+1;
    GRID_ASSERT((hbLo.size()==0)||(hbLo.size()==nfactor));
    GRID_ASSERT((hbHi.size()==0)||(hbHi.size()==nfactor));
    GRID_ASSERT((hbDegree.size()==0)||(hbDegree.size()==nfactor));
    GRID_ASSERT((hbMdDegree.size()==0)||(hbMdDegree.size()==nfactor));
    GRID_ASSERT(md_degree>=0);
    GRID_ASSERT(nsteps_hb>=1);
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
    std::cout << GridLogMessage << "BENCH_PARAM nquench_force "<<nquench_force<<" hb-masses";
    for(auto h : hbMasses) std::cout << " "<<h;
    std::cout << " integrator "<<integrator<<" nsteps_hb "<<nsteps_hb<<" hb-lo";
    for(auto x : hbLo) std::cout << " "<<x;
    std::cout << " hb-hi";
    for(auto x : hbHi) std::cout << " "<<x;
    std::cout << " hb-degree";
    for(auto x : hbDegree) std::cout << " "<<x;
    std::cout << " md-degree "<<md_degree<<" hb-md-degree";
    for(auto x : hbMdDegree) std::cout << " "<<x;
    std::cout << " spec_cgtol "<<spec_cgtol<<" spec_maxit "<<spec_maxit<<" spec_rtol "<<spec_rtol<<" spec_every "<<spec_every<<" reverse_test "<<reverse_test<<std::endl;
    std::cout << GridLogMessage << "BENCH_PARAM stot-steps";
    for(auto n : stotSteps) std::cout << " "<<n;
    std::cout << " stot_momenta "<<stot_momenta<<" tflow "<<tflow<<" nflow "<<nflow<<std::endl;
    std::cout << GridLogMessage << "BENCH_PARAM mres_local "<<mres_local<<" src_vertex "<<src_vertex
	      << " mres_bins "<<mres_bins<<" mres_out "<<mres_out<<std::endl;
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
  // Hasenbusch chain (plan H1): D(h_k) for --hb-masses, same Dw and Grid5. chainMass = {mass, h_1, ..., h_n, 1}
  std::vector<std::unique_ptr<CayleyOperator> > Dhb;
  std::vector<RealD> chainMass;

  static Coordinate Latt5(int Ls,const Coordinate &l) { return Coordinate({Ls,l[0],l[1],l[2],l[3]}); }
  static Coordinate Simd5(void)                       { return Coordinate({1,1,1,vComplex::Nsimd(),1}); }
  static Coordinate Mpi5 (const Coordinate &m)        { return Coordinate({1,m[0],m[1],m[2],m[3]}); }

  MobiusLevel(int Ls_,const Coordinate &latt,const Coordinate &mpi,WilsonOperator &Dw,const BenchParams &P)
    : Ls(Ls_),
      Grid5(Latt5(Ls_,latt),Simd5(),Mpi5(mpi),IcosahedralVertices,1),
      Ddwf(&Dw,&Grid5,P.b,P.c,P.mass),
      Dpv (&Dw,&Grid5,P.b,P.c,1.0)
  {
    chainMass.push_back(P.mass);
    for(auto h : P.hbMasses){
      Dhb.emplace_back(new CayleyOperator(&Dw,&Grid5,P.b,P.c,h));
      chainMass.push_back(h);
    }
    chainMass.push_back(1.0);
  }
  // Chain operator k = 0 .. ChainSize()-1: D(mass), D(h_1), ..., D(h_n), D(1)
  int ChainSize(void) const { return (int)chainMass.size(); }
  CayleyOperator &ChainOp(int k)
  {
    GRID_ASSERT((k>=0)&&(k<ChainSize()));
    if ( k==0 ) {
      return Ddwf;
    }
    if ( k==ChainSize()-1 ) {
      return Dpv;
    }
    return *Dhb[k-1];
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
// Force-gradient integrator (plan H2d; A. D. Kennedy, M. A. Clark, P. J. Silva arXiv:0910.2950; M. A. Clark, B. Joo,
// A. D. Kennedy, P. J. Silva arXiv:1108.1828; RBC: H. Yin, R. D. Mawhinney arXiv:1111.5059), Grid's native ForceGradient
typedef ForceGradient<Gimpl,SmearingPolicy,RepresentationPolicy> ForceGradientType;
typedef Grid::Integrator<Gimpl,SmearingPolicy,RepresentationPolicy> IntegratorBaseType;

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
  // Metropolis decisions in order (forced trajectories excluded), for the acceptance in blocks
  std::vector<int> acceptLog;
  int nforce = 0;

  // metropolis = false: forced accept (thermalisation from the cold start); not counted in the acceptance
  void Trajectory(Field &A,GridSerialRNG &sRNG,GridParallelRNG &pRNG,bool metropolis = true)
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
    if ( !metropolis ) {
      A = Anew;
      nforce++;
      std::cout << GridLogMessage << "BENCH_QUENCH forced "<<nforce<<" dH "<<dH<<" sec "<<(usecond()-t0)/1.0e6<<std::endl;
      return;
    }
    if ( accept ) {
      A = Anew;
      naccept++;
    }
    ntraj++;
    acceptLog.push_back(accept ? 1 : 0);
    std::cout << GridLogMessage << "BENCH_QUENCH traj "<<ntraj<<" dH "<<dH<<(accept ? " accepted" : " rejected")
	      << " sec "<<(usecond()-t0)/1.0e6<<" acc_rate "<<(RealD)naccept/ntraj<<std::endl;
  }
  // Acceptance of the Metropolis trajectories in blocks (the cumulative rate hides a slow warm-up)
  void ReportBlocks(int block) const
  {
    for(size_t first=0;first<acceptLog.size();first+=block){
      size_t last = std::min(first+block,acceptLog.size());
      int nacc = 0;
      for(size_t i=first;i<last;i++){
	nacc += acceptLog[i];
      }
      std::cout << GridLogMessage << "BENCH_QUENCH_BLOCK traj "<<first+1<<".."<<last<<" acc "<<nacc<<"/"<<last-first<<std::endl;
    }
  }
};

////////////////////////////////////////////////////////////////////////////////////////
// Spatial-only gradient flow (plan H6; M. Luscher, arXiv:1006.4518, abelian case), as NM's coarse
// includes/flow_claude.h: Euler steps theta <- theta - eps dS_triangle/dtheta on the sphere links only, temporal
// links untouched. For the non-compact action dS_triangle/dtheta = beta sum_{triangles} w Theta, and
// SphereLoopSums returns sum w (i Theta) per link, so A_sphere <- A_sphere - eps beta SphereLoopSums (beta = 1 here:
// the coupling-file weights carry the couplings, as in NonCompactU1S2xRGaugeAction::deriv).
////////////////////////////////////////////////////////////////////////////////////////
static void SpatialFlow(Field &A,IcosahedralSupport<Gimpl> &Support,CouplingFields &C,RealD tflow,int nflow)
{
  GridBase *EdgeGrid   = Support.EdgeGrid;
  GridBase *VertexGrid = Support.VertexGrid;
  Gimpl::SphereGaugeField Asphere(EdgeGrid);
  Gimpl::LinkField        Aflat(VertexGrid);
  Gimpl::LinkField        sumX(EdgeGrid);
  Gimpl::LinkField        sumY(EdgeGrid);
  Gimpl::LinkField        sumD(EdgeGrid);
  Gimpl::LinkField        link(EdgeGrid);
  const RealD eps = tflow/nflow;
  for(int i=0;i<nflow;i++){
    Gimpl::Split(A,Asphere,Aflat);
    Support.SphereLoopSums(Asphere,C.TriW,sumX,sumY,sumD);
    link = PeekIndex<LorentzIndex>(Asphere,IcosahedronPatchX);
    link = link - eps*sumX;
    PokeIndex<LorentzIndex>(Asphere,link,IcosahedronPatchX);
    link = PeekIndex<LorentzIndex>(Asphere,IcosahedronPatchY);
    link = link - eps*sumY;
    PokeIndex<LorentzIndex>(Asphere,link,IcosahedronPatchY);
    link = PeekIndex<LorentzIndex>(Asphere,IcosahedronPatchDiagonal);
    link = link - eps*sumD;
    PokeIndex<LorentzIndex>(Asphere,link,IcosahedronPatchDiagonal);
    Gimpl::Merge(A,Asphere,Aflat,0.0);
  }
}

// Quench thermalisation: --nquench-force forced-accept trajectories, then --nquench Metropolis ones
static void Thermalise(QuenchedHMC &Quench,Field &A,GridSerialRNG &sRNG,GridParallelRNG &pRNG,const BenchParams &P)
{
  for(int traj=0;traj<P.nquench_force;traj++){
    Quench.Trajectory(A,sRNG,pRNG,false);
  }
  for(int traj=0;traj<P.nquench;traj++){
    Quench.Trajectory(A,sRNG,pRNG,true);
  }
  Quench.ReportBlocks(10);
}

////////////////////////////////////////////////////////////////////////////////////////
// Spectral range of Ddag D for one chain operator (--mode spectrum, plan H2c)
//   lambda_max : Grid PowerMethod
//   lambda_min : inverse iteration v <- (Ddag D)^-1 v / |.|, CG to --spec-cgtol, Rayleigh quotient
//                v^dag Ddag D v, stopped when it changes by less than --spec-rtol (relative).
//                The Rayleigh quotient approaches lambda_min from above: the Remez lo needs a margin.
//   (inverse iteration and Rayleigh quotient: Golub and Van Loan, Matrix Computations, ch. 7-8)
////////////////////////////////////////////////////////////////////////////////////////
struct SpectrumResult {
  RealD lmin;
  RealD lmax;
  int   nit;
  int   cgIters;
  RealD lastChange;
  RealD sec;
};

static SpectrumResult MeasureSpectrum(CayleyOperator &D,GridBase *Grid5,GridBase *VertexGrid,GridParallelRNG &pRNG,const BenchParams &P)
{
  SpectrumResult r;
  RealD t0 = usecond();
  S2xRMdagMOperator<CayleyOperator> DdagD(&D);

  FermionField x(Grid5);
  S2xRGaussianPseudoFermion(pRNG,VertexGrid,x);
  PowerMethod<FermionField> Power;
  r.lmax = Power(DdagD,x);

  ConjugateGradient<FermionField> CG(P.spec_cgtol,P.maxiter,false);
  FermionField v(Grid5);
  FermionField w(Grid5);
  FermionField Av(Grid5);
  S2xRGaussianPseudoFermion(pRNG,VertexGrid,v);
  v = v*(1.0/std::sqrt(norm2(v)));
  r.lmin       = 0.0;
  r.nit        = 0;
  r.cgIters    = 0;
  r.lastChange = 1.0;
  RealD previous = 0.0;
  for(int it=0;it<P.spec_maxit;it++){
    w = Zero();
    CG(DdagD,v,w);
    r.cgIters += CG.IterationsToComplete;
    v = w*(1.0/std::sqrt(norm2(w)));
    DdagD.HermOp(v,Av);
    r.lmin = real(innerProduct(v,Av));
    r.nit  = it+1;
    if ( it>0 ) {
      r.lastChange = std::fabs(r.lmin-previous)/r.lmin;
      if ( r.lastChange < P.spec_rtol ) {
	break;
      }
    }
    previous = r.lmin;
  }
  r.sec = (usecond()-t0)/1.0e6;
  return r;
}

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
  // plan H7 (--mres-local): per sink site, sums over the plateau window of C_PP(x,t) and C_J5q(x,t), in the
  // coupling file's row order (GetSphereSlice: hypercuboid rows, then south and north pole)
  bool local = false;
  std::string tag = "site";               // source label in the output files
  std::vector<std::vector<RealD> > sitePP; // [cfg][row]
  std::vector<std::vector<RealD> > siteJ;  // [cfg][row]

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

    // plan H7: per-site sums over the plateau window, one sphere slice per time in the window
    if ( local ) {
      std::vector<ComplexField::scalar_object> slice;
      std::vector<RealD> pp;
      std::vector<RealD> jj;
      for(int dt=tmin;dt<=Nt-tmin;dt++){
	int t = (tsrc+dt)%Nt;
	// Coordinate orthog({t});   // wrong: {t} selects the size constructor, a vector of length t
	Coordinate orthog(1);
	orthog[0] = t;
	GetSphereSlice(dPP,slice,orthog);
	if ( pp.size()==0 ) {
	  pp.assign(slice.size(),0.0);
	  jj.assign(slice.size(),0.0);
	}
	for(size_t r=0;r<slice.size();r++){
	  pp[r] += real(TensorRemove(slice[r]));
	}
	GetSphereSlice(dJ,slice,orthog);
	for(size_t r=0;r<slice.size();r++){
	  jj[r] += real(TensorRemove(slice[r]));
	}
      }
      sitePP.push_back(pp);
      siteJ.push_back(jj);
    }
  }

  // plan H7: m_res per sink site (ratio of plateau sums), jackknife over configurations, binned in the geodesic
  // distance to the source row; files <prefix>_L<L>_Nt<Nt>_Ls<Ls>_<tag>_{sites,bins}.dat written by the boss rank
  void ReportLocal(const IcosahedralCouplingFile &File,int srcRow,int L,const BenchParams &P,GridBase *grid) const
  {
    const int ncfg = sitePP.size();
    if ( ncfg==0 ) return;
    const int n = sitePP[0].size();
    GRID_ASSERT(n==File.Nvertex());
    std::vector<RealD> totPP(n,0.0);
    std::vector<RealD> totJ(n,0.0);
    for(int k=0;k<ncfg;k++){
      for(int r=0;r<n;r++){
	totPP[r] += sitePP[k][r];
	totJ[r]  += siteJ[k][r];
      }
    }
    std::vector<RealD> m(n);
    std::vector<RealD> err(n,0.0);
    std::vector<std::vector<RealD> > jk(ncfg,std::vector<RealD>(n));
    for(int r=0;r<n;r++){
      m[r] = totJ[r]/totPP[r];
    }
    if ( ncfg>1 ) {
      for(int k=0;k<ncfg;k++){
	for(int r=0;r<n;r++){
	  jk[k][r] = (totJ[r]-siteJ[k][r])/(totPP[r]-sitePP[k][r]);
	}
      }
      for(int r=0;r<n;r++){
	RealD mean = 0.0;
	for(int k=0;k<ncfg;k++) mean += jk[k][r]/ncfg;
	RealD s = 0.0;
	for(int k=0;k<ncfg;k++) s += (jk[k][r]-mean)*(jk[k][r]-mean);
	err[r] = std::sqrt(s*(ncfg-1)/ncfg);
      }
    }
    // geodesic distance to the source row
    std::vector<RealD> d(n);
    for(int r=0;r<n;r++){
      RealD c = 0.0;
      for(int i=0;i<3;i++) c += File.Position(r,i)*File.Position(srcRow,i);
      c = std::max(-1.0,std::min(1.0,c));
      d[r] = std::acos(c);
    }
    // bins in [0,pi]: mean of the per-site values, jackknife over configurations
    const int nb = P.mres_bins;
    std::vector<int>   cnt(nb,0);
    std::vector<RealD> bm(nb,0.0);
    std::vector<RealD> be(nb,0.0);
    std::vector<std::vector<RealD> > bjk(ncfg,std::vector<RealD>(nb,0.0));
    for(int r=0;r<n;r++){
      int b = std::min(nb-1,(int)(d[r]/M_PI*nb));
      cnt[b]++;
      bm[b] += m[r];
      for(int k=0;k<ncfg;k++) bjk[k][b] += (ncfg>1) ? jk[k][r] : m[r];
    }
    for(int b=0;b<nb;b++){
      if ( cnt[b]==0 ) continue;
      bm[b] /= cnt[b];
      if ( ncfg>1 ) {
	RealD mean = 0.0;
	for(int k=0;k<ncfg;k++) mean += bjk[k][b]/cnt[b]/ncfg;
	RealD s = 0.0;
	for(int k=0;k<ncfg;k++) s += (bjk[k][b]/cnt[b]-mean)*(bjk[k][b]/cnt[b]-mean);
	be[b] = std::sqrt(s*(ncfg-1)/ncfg);
      }
      std::cout << GridLogMessage << "BENCH_MRES_LOCAL_BIN L "<<L<<" Nt "<<Nt<<" Ls "<<Ls<<" src "<<tag<<" bin "<<b
		<< " d "<<(b+0.5)*M_PI/nb<<" nsites "<<cnt[b]<<" mres "<<bm[b]<<" err "<<be[b]<<" ncfg "<<ncfg<<std::endl;
    }
    if ( grid->IsBoss() ) {
      std::string base = P.mres_out+"_L"+std::to_string(L)+"_Nt"+std::to_string(Nt)+"_Ls"+std::to_string(Ls)+"_"+tag;
      std::ofstream fs(base+"_sites.dat");
      fs << "# m_res per sink site (plan H7): row x y patch(-1 S pole, -2 N pole) rx ry rz d(geodesic, units of R) mres err ; ncfg "
	 << ncfg<<" src_row "<<srcRow<<" window "<<tmin<<".."<<Nt-tmin<<"\n";
      fs << std::setprecision(10);
      for(int r=0;r<n;r++){
	fs << r<<" "<<File.vertex[r*4+0]<<" "<<File.vertex[r*4+1]<<" "<<File.vertex[r*4+2]<<" "
	   << File.Position(r,0)<<" "<<File.Position(r,1)<<" "<<File.Position(r,2)<<" "<<d[r]<<" "<<m[r]<<" "<<err[r]<<"\n";
      }
      std::ofstream fb(base+"_bins.dat");
      fb << "# m_res binned in geodesic distance (plan H7): bin d_center d_lo d_hi nsites mres err ; ncfg "<<ncfg<<"\n";
      fb << std::setprecision(10);
      for(int b=0;b<nb;b++){
	if ( cnt[b]==0 ) continue;
	fb << b<<" "<<(b+0.5)*M_PI/nb<<" "<<b*M_PI/nb<<" "<<(b+1)*M_PI/nb<<" "<<cnt[b]<<" "<<bm[b]<<" "<<be[b]<<"\n";
      }
      std::cout << GridLogMessage << "BENCH_MRES_LOCAL_FILES "<<base<<"_sites.dat "<<base<<"_bins.dat"<<std::endl;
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
	      << " sec_per_column "<<secmean<<" sec_per_propagator(4 col) "<<4.0*secmean<<" src "<<tag<<std::endl;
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

// Remez parameters of Hasenbusch factor k (plan H2c): per-factor lists if given, else the global values
static OneFlavourRationalParams FactorParams(const BenchParams &P,int k)
{
  OneFlavourRationalParams p;
  p.lo              = (P.hbLo.size()>0)     ? P.hbLo[k]     : P.lo;
  p.hi              = (P.hbHi.size()>0)     ? P.hbHi[k]     : P.hi;
  p.degree          = (P.hbDegree.size()>0) ? P.hbDegree[k] : P.degree;
  p.MaxIter         = P.maxiter;
  p.tolerance       = P.tol;
  p.mdtolerance     = P.mdtol;
  p.precision       = 64;
  p.BoundsCheckFreq = P.boundsfreq;   // Bounds.h GRID_ASSERTs the x^-1/2 approximation to 100*tol
  return p;
}

// MD (force) Remez degree of factor k (plan H4): per-factor list, else the global --md-degree; 0 = the action degree
static int FactorMdDegree(const BenchParams &P,int k)
{
  int d = (P.hbMdDegree.size()>0) ? P.hbMdDegree[k] : P.md_degree;
  if ( d<=0 ) {
    d = FactorParams(P,k).degree;
  }
  return d;
}

// One pseudofermion term: Hasenbusch factor k of flavour f, num D(h_{k+1}) over den D(h_k), on integrator level
struct FactorInfo {
  int   flavour;
  int   k;
  RealD numMass;
  RealD denMass;
  int   level;
  OneFlavourRationalParams params;
  int   mddegree;
};

////////////////////////////////////////////////////////////////////////////////////////
// --mode iotest (plan P1, HMC/S2xR_production_io_gauss_impl_plan_claude.md): can Grid's existing checkpoint path
// be reused for the vertex-grid gauge field? Same calls as Grid/qcd/hmc/checkpointers/BinaryCheckpointer.h:
// BinaryIO::writeLatticeObject / readLatticeObject with BinarySimple(Un)Munger in IEEE64BIG, and
// BinaryIO::writeRNG / readRNG. The vertex grid stores the two pole sites beyond the L x L x Nt x 10 hypercuboid,
// so the read field is compared with the in-memory one on all sites AND separately on the poles (peekPole).
// The RNG check draws a field after the save (written as <io_file>.x1) and again after the restore.
// Write and read may run with different --mpi layouts (decomposition independence).
////////////////////////////////////////////////////////////////////////////////////////
static bool IoFileExists(const std::string &f)
{
  std::ifstream in(f);
  return in.good();
}

// max over t and both poles of |a - b| (b = 0: pole norm)
static RealD IoPoleMaxDiff(const Field &A,const Field &B,int Nt)
{
  typedef Field::scalar_object sobj;
  RealD maxd = 0.0;
  for(int t=0;t<Nt;t++){
    Coordinate orthog(1);
    orthog[0] = t;
    for(int ns=0;ns<2;ns++){
      NorthSouth pole = (ns==0) ? South : North;
      sobj a;
      sobj b;
      peekPole(a,A,orthog,pole);
      peekPole(b,B,orthog,pole);
      sobj d = a-b;
      RealD dd = std::sqrt(real(TensorRemove(innerProduct(d,d))));
      maxd = std::max(maxd,dd);
    }
  }
  return maxd;
}

static void IoReport(const std::string &what,const Field &ref,const Field &got,int Nt)
{
  Field D(ref.Grid());
  Field Z(ref.Grid());
  D = ref-got;
  Z = Zero();
  RealD rel   = std::sqrt(norm2(D)/norm2(ref));
  RealD pdiff = IoPoleMaxDiff(ref,got,Nt);
  RealD pnorm = IoPoleMaxDiff(ref,Z,Nt);
  std::cout << GridLogMessage << "BENCH_IO_RESULT "<<what<<" rel_diff_all_sites "<<rel<<" pole_max_diff "<<pdiff
	    << " pole_max_norm "<<pnorm<<" "<<(((rel==0.0)&&(pdiff==0.0)) ? "PASS" : "FAIL")<<std::endl;
}

static void IoTest(Field &A,GridSerialRNG &sRNG,GridParallelRNG &pRNG,GridBase *VertexGrid,int Nt,const BenchParams &P)
{
  typedef Field::vector_object vobj;
  typedef vobj::scalar_object sobj;
  typedef sobj::DoublePrecision sobj_double;

  std::string fileU = P.io_file+".lat";
  std::string fileR = P.io_file+".rng";
  std::string fileX = P.io_file+".x1";
  std::string format = "IEEE64BIG";
  uint32_t nersc_csum;
  uint32_t scidac_csuma;
  uint32_t scidac_csumb;
  Field Z(VertexGrid);
  Z = Zero();
  std::cout << GridLogMessage << "BENCH_IO field norm2 "<<norm2(A)<<" pole_max_norm "<<IoPoleMaxDiff(A,Z,Nt)
	    << " gSites "<<VertexGrid->gSites()<<std::endl;

  if ( P.io_write ) {
    // never overwrite an existing file
    GRID_ASSERT(!IoFileExists(fileU));
    GRID_ASSERT(!IoFileExists(fileR));
    GRID_ASSERT(!IoFileExists(fileX));
    BinarySimpleUnmunger<sobj_double,sobj> unmunge;
    BinaryIO::writeRNG(sRNG,pRNG,fileR,0,nersc_csum,scidac_csuma,scidac_csumb);
    std::cout << GridLogMessage << "BENCH_IO wrote RNG "<<fileR<<" csum "<<std::hex<<nersc_csum<<"/"<<scidac_csuma<<"/"<<scidac_csumb<<std::dec<<std::endl;
    BinaryIO::writeLatticeObject<vobj,sobj_double>(A,fileU,unmunge,0,format,nersc_csum,scidac_csuma,scidac_csumb);
    std::cout << GridLogMessage << "BENCH_IO wrote gauge "<<fileU<<" csum "<<std::hex<<nersc_csum<<"/"<<scidac_csuma<<"/"<<scidac_csumb<<std::dec<<std::endl;
    Field X1(VertexGrid);
    gaussian(pRNG,X1);
    RealD xs;
    random(sRNG,xs);
    std::cout << GridLogMessage << "BENCH_IO drawn after RNG save: norm2 "<<norm2(X1)<<" serial sample "<<std::setprecision(16)<<xs<<std::endl;
    BinaryIO::writeLatticeObject<vobj,sobj_double>(X1,fileX,unmunge,0,format,nersc_csum,scidac_csuma,scidac_csumb);
    std::cout << GridLogMessage << "BENCH_IO wrote x1 "<<fileX<<std::endl;
  }

  if ( P.io_read ) {
    BinarySimpleMunger<sobj_double,sobj> munge;
    Field B(VertexGrid);
    B = Zero();
    BinaryIO::readLatticeObject<vobj,sobj_double>(B,fileU,munge,0,format,nersc_csum,scidac_csuma,scidac_csumb);
    std::cout << GridLogMessage << "BENCH_IO read gauge "<<fileU<<" csum "<<std::hex<<nersc_csum<<"/"<<scidac_csuma<<"/"<<scidac_csumb<<std::dec
	      << " norm2 "<<norm2(B)<<std::endl;
    IoReport("gauge",A,B,Nt);

    BinaryIO::readRNG(sRNG,pRNG,fileR,0,nersc_csum,scidac_csuma,scidac_csumb);
    Field X2(VertexGrid);
    gaussian(pRNG,X2);
    RealD xs;
    random(sRNG,xs);
    std::cout << GridLogMessage << "BENCH_IO drawn after RNG restore: norm2 "<<norm2(X2)<<" serial sample "<<std::setprecision(16)<<xs<<std::endl;
    Field X1(VertexGrid);
    X1 = Zero();
    BinaryIO::readLatticeObject<vobj,sobj_double>(X1,fileX,munge,0,format,nersc_csum,scidac_csuma,scidac_csumb);
    IoReport("rng",X1,X2,Nt);
  }
}

////////////////////////////////////////////////////////////////////////////////////////
// Spectrum monitor on the evolving RHMC configuration (--spec-every, plan H2c): lambda_min / lambda_max of every
// chain operator, checked against the Remez window [lo_k, hi_k] of each factor k that uses it (operator k is the
// denominator of factor k and the numerator of factor k-1). The approximation is only valid inside the window;
// Grid's bounds check aborts when it is violated badly, this warns as soon as an extreme value leaves it.
////////////////////////////////////////////////////////////////////////////////////////
static void MonitorSpectrum(MobiusLevel &lev,GridBase *VertexGrid,GridParallelRNG &pRNG,const BenchParams &P,int traj)
{
  const int nfactor = lev.ChainSize()-1;
  for(int k=0;k<lev.ChainSize();k++){
    SpectrumResult r = MeasureSpectrum(lev.ChainOp(k),&lev.Grid5,VertexGrid,pRNG,P);
    std::cout << GridLogMessage << "BENCH_SPECTRUM_RHMC traj "<<traj<<" op "<<k<<" mass "<<lev.chainMass[k]
	      << " lmin "<<r.lmin<<" lmax "<<r.lmax<<" inv_iters "<<r.nit<<" cg_iters "<<r.cgIters
	      << " last_rel_change "<<r.lastChange<<" sec "<<r.sec<<std::endl;
    // factors using operator k: k-1 (numerator) and k (denominator)
    for(int f=k-1;f<=k;f++){
      if ( (f<0) || (f>=nfactor) ) {
	continue;
      }
      OneFlavourRationalParams p = FactorParams(P,f);
      if ( r.lmin < p.lo ) {
	std::cout << GridLogMessage << "BENCH_SPECTRUM_WARN traj "<<traj<<" op "<<k<<" mass "<<lev.chainMass[k]
		  << " lmin "<<r.lmin<<" below lo "<<p.lo<<" of factor "<<f<<std::endl;
      }
      if ( r.lmax > p.hi ) {
	std::cout << GridLogMessage << "BENCH_SPECTRUM_WARN traj "<<traj<<" op "<<k<<" mass "<<lev.chainMass[k]
		  << " lmax "<<r.lmax<<" above hi "<<p.hi<<" of factor "<<f<<std::endl;
      }
    }
  }
}

////////////////////////////////////////////////////////////////////////////////////////
// RHMC with Hasenbusch mass preconditioning (plan H2; M. Hasenbusch hep-lat/0107019, with multiple time
// scales: Hasenbusch and Jansen hep-lat/0211042). Grid's native pattern (HMC/Mobius2p1f.cc,
// HMC/Mobius2p1f_DD_RHMC.cc): per flavour, factors D(h_{k+1})/D(h_k), k = 0..n, of the chain
// mass = h_0 < h_1 < ... < h_n < h_{n+1} = 1, distributed over the levels of the multilevel integrator:
//   level 0 (1 step)              : factor 0 of every flavour (the light, expensive factor)
//   level 1 (--nsteps-hb steps)   : factors 1..n, only when --nsteps-hb > 1 (else on level 0)
//   last level (--nsteps-gauge)   : gauge, only when --nsteps-gauge > 1 (else on the innermost fermion level)
// Without --hb-masses: one factor D(1)/D(mass) per flavour, the plain one-flavour RHMC as before.
////////////////////////////////////////////////////////////////////////////////////////
struct RhmcBenchmark {
  NonCompactU1S2xRGaugeAction<Gimpl> GaugeAction;
  std::vector<std::unique_ptr<FermionActionType> > FermionActions;
  std::vector<FactorInfo> Factors;   // one per FermionActions entry
  // Levels are members declared before TheAction: ActionLevel::actions refers to the level itself (see QuenchedHMC)
  ActionLevelType Level1;
  ActionLevelType LevelHB;
  ActionLevelType Level2;
  ActionSetType  TheAction;
  SmearingPolicy Smearing;
  // std::unique_ptr<OmelyanType> Integrator;
  std::unique_ptr<IntegratorBaseType> Integrator;   // ForceGradient or MinimumNorm2 (--integrator)
  OneFlavourRationalParams Params;
  RealD remezSec = 0.0;
  // timed (Metropolis) trajectories
  std::vector<RealD> secTraj;
  std::vector<RealD> dHs;
  int naccept = 0;

  RhmcBenchmark(GridBase *VertexGrid,CouplingFields &C,IcosahedralSupport<Gimpl> &Support,MobiusLevel &lev,const BenchParams &P)
    : GaugeAction(1.0,&C.TriW,&C.RectW,&Support),
      Level1(1),
      LevelHB((P.nsteps_hb > 1) ? P.nsteps_hb : 1),
      Level2((P.nsteps_gauge > 1) ? P.nsteps_gauge : 1)
  {
    // Params.lo              = P.lo;
    // Params.hi              = P.hi;
    // Params.MaxIter         = P.maxiter;
    // Params.tolerance       = P.tol;
    // Params.mdtolerance     = P.mdtol;
    // Params.degree          = P.degree;
    // Params.precision       = 64;
    // Params.BoundsCheckFreq = P.boundsfreq;   // Bounds.h GRID_ASSERTs the x^-1/2 approximation to 100*tol
    // RealD t0 = usecond();
    // for(int f=0;f<P.Nfp;f++){
    //   FermionActions.emplace_back(new FermionActionType(&lev.Dpv,&lev.Ddwf,Params));
    // }
    Params = FactorParams(P,0);
    const int  nfactor = lev.ChainSize()-1;            // n+1 factors per flavour
    const bool splitHB = (nfactor>1) && (P.nsteps_hb>1);
    RealD t0 = usecond();
    for(int f=0;f<P.Nfp;f++){
      for(int k=0;k<nfactor;k++){
	FactorInfo fi;
	fi.flavour = f;
	fi.k       = k;
	fi.numMass = lev.chainMass[k+1];
	fi.denMass = lev.chainMass[k];
	fi.level   = (splitHB && (k>0)) ? 1 : 0;
	fi.params  = FactorParams(P,k);
	fi.mddegree = FactorMdDegree(P,k);
	Factors.push_back(fi);
	// FermionActions.emplace_back(new FermionActionType(&lev.ChainOp(k+1),&lev.ChainOp(k),fi.params));
	FermionActions.emplace_back(new FermionActionType(&lev.ChainOp(k+1),&lev.ChainOp(k),fi.params,fi.mddegree));
      }
    }
    remezSec = (usecond()-t0)/1.0e6;
    std::cout << FermionActions[0]->LogParameters();
    std::cout << GridLogMessage << "BENCH_REMEZ Nfp "<<P.Nfp<<" factors_per_flavour "<<nfactor<<" degree "<<P.degree
	      << " lo "<<P.lo<<" hi "<<P.hi<<" sec(all terms) "<<remezSec<<std::endl;

    // ActionLevelType Level1(1);
    // for(auto &fa : FermionActions) Level1.push_back(fa.get());
    // if ( P.nsteps_gauge <= 1 ) {
    //   Level1.push_back(&GaugeAction);
    //   TheAction.push_back(Level1);
    // } else {
    //   // ActionLevelType Level2(P.nsteps_gauge);
    //   Level2.push_back(&GaugeAction);
    //   TheAction.push_back(Level1);
    //   TheAction.push_back(Level2);
    // }
    for(size_t a=0;a<FermionActions.size();a++){
      if ( Factors[a].level==1 ) {
	LevelHB.push_back(FermionActions[a].get());
      } else {
	Level1.push_back(FermionActions[a].get());
      }
    }
    // Gauge: its own innermost level, or the innermost fermion level
    int gaugeLevel;
    if ( P.nsteps_gauge > 1 ) {
      Level2.push_back(&GaugeAction);
      gaugeLevel = splitHB ? 2 : 1;
    } else if ( splitHB ) {
      LevelHB.push_back(&GaugeAction);
      gaugeLevel = 1;
    } else {
      Level1.push_back(&GaugeAction);
      gaugeLevel = 0;
    }
    TheAction.push_back(Level1);
    if ( splitHB ) {
      TheAction.push_back(LevelHB);
    }
    if ( P.nsteps_gauge > 1 ) {
      TheAction.push_back(Level2);
    }
    for(size_t a=0;a<Factors.size();a++){
      const FactorInfo &fi = Factors[a];
      std::cout << GridLogMessage << "BENCH_HB term "<<a<<" flavour "<<fi.flavour<<" factor "<<fi.k
		<< " num_mass "<<fi.numMass<<" den_mass "<<fi.denMass<<" level "<<fi.level
		<< " lo "<<fi.params.lo<<" hi "<<fi.params.hi<<" degree "<<fi.params.degree<<" md_degree "<<fi.mddegree<<std::endl;
    }
    std::cout << GridLogMessage << "BENCH_HB gauge level "<<gaugeLevel<<" levels "<<TheAction.size()
	      << " multipliers 1 "<<(splitHB ? P.nsteps_hb : 0)<<" "<<((P.nsteps_gauge>1) ? P.nsteps_gauge : 0)
	      << " (0 = level absent)"<<std::endl;
    IntegratorParameters MD(P.nsteps,P.tau);
    // Integrator.reset(new OmelyanType(VertexGrid,MD,TheAction,Smearing));
    if ( P.integrator=="fg" ) {
      Integrator.reset(new ForceGradientType(VertexGrid,MD,TheAction,Smearing));
    } else {
      Integrator.reset(new OmelyanType(VertexGrid,MD,TheAction,Smearing));
    }
    std::cout << GridLogMessage << "BENCH_INTEGRATOR "<<Integrator->integrator_name()<<" nsteps "<<P.nsteps<<" tau "<<P.tau<<std::endl;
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

    // Force norms over this trajectory (plan H2b; Grid measures them per force evaluation in Integrator::update_P):
    //   Linf = max_x |F(x)|, L2 = sqrt(sum_x |F(x)|^2 / V); Fdt = the impulse F times the level's step.
    //   *_max = maximum over the evaluations, *_avg = average over them.
    for(size_t f=0;f<FermionActions.size();f++){
      auto &fa = FermionActions[f];
      const FactorInfo &fi = Factors[f];
      int nev = fa->deriv_num;
      std::cout << GridLogMessage << "BENCH_FORCE "<<kind<<" "<<k<<" term "<<f<<" flavour "<<fi.flavour<<" factor "<<fi.k
		<< " num "<<fi.numMass<<" den "<<fi.denMass<<" level "<<fi.level
		<< " Linf_max "<<fa->deriv_max_average()<<" L2_avg "<<((nev>0) ? fa->deriv_norm_average() : 0.0)
		<< " Fdt_Linf_max "<<fa->Fdt_max_average()<<" Fdt_L2_avg "<<((nev>0) ? fa->Fdt_norm_average() : 0.0)
		<< " nevals "<<nev<<std::endl;
    }
    int nevg = GaugeAction.deriv_num;
    std::cout << GridLogMessage << "BENCH_FORCE "<<kind<<" "<<k<<" gauge"
	      << " Linf_max "<<GaugeAction.deriv_max_average()<<" L2_avg "<<((nevg>0) ? GaugeAction.deriv_norm_average() : 0.0)
	      << " Fdt_Linf_max "<<GaugeAction.Fdt_max_average()<<" Fdt_L2_avg "<<((nevg>0) ? GaugeAction.Fdt_norm_average() : 0.0)
	      << " nevals "<<nevg<<std::endl;
  }

  // Reversibility test (NM item 3; same check as tests/hmc/Test_hmc_S2xR_*.cc): fresh momenta and pseudofermions,
  // integrate forward, flip P, integrate back, flip P. A reversible integrator returns A, P and H to solver
  // accuracy. Works on a copy: the configuration A is not changed.
  void ReverseTest(Field &A,GridSerialRNG &sRNG,GridParallelRNG &pRNG,int r)
  {
    typedef decltype(Integrator->P) MomentaFieldType;
    Field Anew(A.Grid());
    Anew = A;
    RealD t0 = usecond();
    Integrator->refresh(Anew,sRNG,pRNG);
    MomentaFieldType P0(A.Grid());
    P0 = Integrator->P;
    RealD H0 = Integrator->S(Anew);
    Integrator->integrate(Anew);
    RealD H1 = Integrator->S(Anew);
    Integrator->reverse_momenta();
    Integrator->integrate(Anew);
    Integrator->reverse_momenta();
    RealD H2 = Integrator->S(Anew);

    Field dA(A.Grid());
    dA = Anew - A;
    MomentaFieldType dP(A.Grid());
    dP = Integrator->P - P0;
    RealD relA = std::sqrt(norm2(dA)/norm2(A));
    RealD relP = std::sqrt(norm2(dP)/norm2(P0));
    std::cout << GridLogMessage << "BENCH_REVERSE "<<r<<" integrator "<<Integrator->integrator_name()
	      << " dH_forward "<<H1-H0<<" H_back-H0 "<<H2-H0<<" rel_dA "<<relA<<" rel_dP "<<relP
	      << " sec "<<(usecond()-t0)/1.0e6<<std::endl;
  }

  // Trajectory-length scan (plan H6; NM's coarse s_tot design): from the configuration A0, for every momentum draw m
  // and step count n in --stot-steps, one trajectory of n steps and length n * (tau/nsteps), with the RNGs reseeded per
  // m so that every length starts from the same momenta and pseudofermions. Decorrelation = |Delta S| of the spatially
  // flowed gauge action between A0 and the trajectory end. A0 is not changed.
  void StotScan(Field &A0,GridSerialRNG &sRNG,GridParallelRNG &pRNG,IcosahedralSupport<Gimpl> &Support,
		CouplingFields &C,const BenchParams &P)
  {
    const RealD eps = P.tau/P.nsteps;
    const int ns = (int)P.stotSteps.size();
    // Flowed and unflowed gauge actions of the start configuration
    Field Aflow(A0.Grid());
    Aflow = A0;
    SpatialFlow(Aflow,Support,C,P.tflow,P.nflow);
    RealD tri0;
    RealD rect0;
    GaugeAction.LoopAction(Aflow,tri0,rect0);
    RealD raw0 = GaugeAction.S(A0);
    RealD triraw0;
    RealD rectraw0;
    GaugeAction.LoopAction(A0,triraw0,rectraw0);
    // check of the flow: the triangle action must decrease (flow time 0 -> tflow)
    std::cout << GridLogMessage << "BENCH_STOT_START eps "<<eps<<" tflow "<<P.tflow<<" nflow "<<P.nflow
	      << " S_raw "<<raw0<<" S_triangle raw "<<triraw0<<" flowed "<<tri0<<" S_rect raw "<<rectraw0<<" flowed "<<rect0
	      << (tri0<triraw0 ? "" : " FLOW_DID_NOT_DECREASE_TRIANGLE_ACTION")<<std::endl;

    std::vector<RealD> sumAbsDH(ns,0.0);
    std::vector<RealD> sumAcc(ns,0.0);
    std::vector<RealD> sumDtri(ns,0.0);
    std::vector<RealD> sumDfull(ns,0.0);
    std::vector<RealD> sumDraw(ns,0.0);
    std::vector<RealD> sumSec(ns,0.0);
    for(int m=0;m<P.stot_momenta;m++){
      for(int i=0;i<ns;i++){
	const int n = P.stotSteps[i];
	// identical momenta and pseudofermions for every length at this m
	std::vector<int> ps({P.seed+100+m,P.seed+200+m,P.seed+300+m,P.seed+400+m});
	std::vector<int> ss({P.seed+500+m,P.seed+600+m,P.seed+700+m,P.seed+800+m});
	pRNG.SeedFixedIntegers(ps);
	sRNG.SeedFixedIntegers(ss);
	Integrator->Params.MDsteps = n;
	Integrator->Params.trajL   = n*eps;

	Field A(A0.Grid());
	A = A0;
	RealD t0 = usecond();
	Integrator->refresh(A,sRNG,pRNG);
	RealD H0 = Integrator->S(A);
	Integrator->integrate(A);
	RealD H1 = Integrator->S(A);
	RealD sec = (usecond()-t0)/1.0e6;
	RealD dH = H1-H0;

	RealD raw = GaugeAction.S(A);
	Aflow = A;
	SpatialFlow(Aflow,Support,C,P.tflow,P.nflow);
	RealD tri;
	RealD rect;
	GaugeAction.LoopAction(Aflow,tri,rect);
	RealD dtri  = std::fabs(tri-tri0);
	RealD dfull = std::fabs((tri+rect)-(tri0+rect0));
	RealD draw  = std::fabs(raw-raw0);
	RealD acc   = std::min(1.0,std::exp(-dH));
	std::cout << GridLogMessage << "BENCH_STOT m "<<m<<" nsteps "<<n<<" tau "<<n*eps<<" dH "<<dH<<" accprob "<<acc
		  << " dS_flow_triangle "<<dtri<<" dS_flow_full "<<dfull<<" dS_raw "<<draw<<" sec "<<sec<<std::endl;
	sumAbsDH[i] += std::fabs(dH);
	sumAcc[i]   += acc;
	sumDtri[i]  += dtri;
	sumDfull[i] += dfull;
	sumDraw[i]  += draw;
	sumSec[i]   += sec;
      }
    }
    const RealD nm = (RealD)P.stot_momenta;
    for(int i=0;i<ns;i++){
      const int n = P.stotSteps[i];
      RealD tau = n*eps;
      std::cout << GridLogMessage << "BENCH_STOT_SUMMARY nsteps "<<n<<" tau "<<tau
		<< " mean|dH| "<<sumAbsDH[i]/nm<<" mean_accprob "<<sumAcc[i]/nm
		<< " mean_dS_flow_triangle "<<sumDtri[i]/nm<<" mean_dS_flow_full "<<sumDfull[i]/nm<<" mean_dS_raw "<<sumDraw[i]/nm
		<< " dS_flow_full_per_tau "<<sumDfull[i]/nm/tau<<" dS_flow_full_per_sec "<<sumDfull[i]/sumSec[i]
		<< " mean_sec "<<sumSec[i]/nm<<std::endl;
    }
    // restore the tuned trajectory parameters
    Integrator->Params.MDsteps = P.nsteps;
    Integrator->Params.trajL   = P.tau;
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
	      << " tau "<<P.tau<<" nsteps "<<P.nsteps<<" nsteps_hb "<<P.nsteps_hb<<" nsteps_gauge "<<P.nsteps_gauge
	      << " hb_factors "<<P.hbMasses.size()+1<<" integrator "<<P.integrator<<" md_degree "<<P.md_degree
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
  for(int k=0;k<Levels[0]->ChainSize();k++){
    std::cout << GridLogMessage << "BENCH_HB chain operator "<<k<<" wall mass "<<Levels[0]->chainMass[k]<<std::endl;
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

  if ( P.mode == "iotest" ) {
    IoTest(A,sRNG,pRNG,&VertexGrid,Nt,P);
    std::cout << GridLogMessage << "BENCH_DONE iotest" << std::endl;
    Grid_finalize();
    return 0;
  }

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
    // plan H7: per-site output, and a second source at a 5-fold vertex (first non-pole row of the coupling file with
    // exactly 5 non-zero kappa legs; the 12 icosahedron vertices are the only 5-fold sites)
    const int srcRow = ssrc[0] + L*(ssrc[1] + L*ssrc[2]);
    int vtxRow = -1;
    Coordinate srcV(4);
    std::vector<MresAccumulator> MresV;
    if ( P.src_vertex ) {
      for(int r=0;r<10*L*L;r++){
	int nz = 0;
	for(int k=0;k<6;k++){
	  if ( File.kappa[r*6+k]!=0.0 ) nz++;
	}
	if ( nz==5 ) {
	  vtxRow = r;
	  break;
	}
      }
      GRID_ASSERT(vtxRow>=0);
      srcV = Coordinate({File.vertex[vtxRow*4+0],File.vertex[vtxRow*4+1],P.tsrc,File.vertex[vtxRow*4+2]});
      std::cout << GridLogMessage << "BENCH_MRES_SETUP vertex source row "<<vtxRow<<" coordinate "<<srcV
		<< " (5 non-zero kappa legs); regular source row "<<srcRow<<std::endl;
      for(auto &lev : Levels){
	MresV.emplace_back(lev->Ls,Nt,P.tsrc,tmin);
	MresV.back().tag = "vertex";
	MresV.back().local = (P.mres_local!=0);
      }
    }
    for(auto &m : Mres){
      m.local = (P.mres_local!=0);
    }

    Gimpl::ColdConfiguration(pRNG,A);
    QuenchedHMC Quench(&VertexGrid,Couplings,Support,P.qsteps,P.tau);
    // for(int traj=0;traj<P.nquench;traj++){
    //   Quench.Trajectory(A,sRNG,pRNG);
    // }
    Thermalise(Quench,A,sRNG,pRNG,P);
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
      for(size_t i=0;i<MresV.size();i++){
	MresV[i].Measure(*Levels[i],&VertexGrid,T,srcV,P,cfg);
      }
      if ( cfg==0 ) HostMemoryReport(&VertexGrid,GridLogMessage,"after first propagators");
    }
    for(auto &m : Mres){
      m.Report(L,mpi_layout);
      if ( m.local ) {
	m.ReportLocal(File,srcRow,L,P,&VertexGrid);
      }
    }
    for(auto &m : MresV){
      m.Report(L,mpi_layout);
      if ( m.local ) {
	m.ReportLocal(File,vtxRow,L,P,&VertexGrid);
      }
    }
    Quench.ReportBlocks(10);
    std::cout << GridLogMessage << "BENCH_QUENCH_SUMMARY ntraj "<<Quench.ntraj<<" acc_rate "<<(RealD)Quench.naccept/Quench.ntraj
	      << " forced "<<Quench.nforce<<std::endl;
  }

  ///////////////////////////////////////////////////////////
  // Spectral range of every Hasenbusch chain operator on thermalised quenched configurations (plan H2c)
  ///////////////////////////////////////////////////////////
  if ( P.mode == "spectrum" ) {
    Gimpl::ColdConfiguration(pRNG,A);
    QuenchedHMC Quench(&VertexGrid,Couplings,Support,P.qsteps,P.tau);
    Thermalise(Quench,A,sRNG,pRNG,P);

    // Extremes over the configurations, per Ls and chain operator
    std::vector<std::vector<RealD> > lminAll(Levels.size());
    std::vector<std::vector<RealD> > lmaxAll(Levels.size());
    for(size_t i=0;i<Levels.size();i++){
      lminAll[i].assign(Levels[i]->ChainSize(),1.0e30);
      lmaxAll[i].assign(Levels[i]->ChainSize(),0.0);
    }

    for(int cfg=0;cfg<P.nmeas;cfg++){
      if ( cfg>0 ) {
	for(int traj=0;traj<P.nsep;traj++){
	  Quench.Trajectory(A,sRNG,pRNG);
	}
      }
      Dw.ImportGauge(A);   // shared 4D kernel of every chain operator and Ls
      for(size_t i=0;i<Levels.size();i++){
	MobiusLevel &lev = *Levels[i];
	for(int k=0;k<lev.ChainSize();k++){
	  SpectrumResult r = MeasureSpectrum(lev.ChainOp(k),&lev.Grid5,&VertexGrid,pRNG,P);
	  std::cout << GridLogMessage << "BENCH_SPECTRUM_OP cfg "<<cfg<<" Ls "<<lev.Ls<<" op "<<k<<" mass "<<lev.chainMass[k]
		    << " lmin "<<r.lmin<<" lmax "<<r.lmax<<" inv_iters "<<r.nit<<" cg_iters "<<r.cgIters
		    << " last_rel_change "<<r.lastChange<<(r.lastChange<P.spec_rtol ? "" : " NOT_CONVERGED")
		    << " sec "<<r.sec<<std::endl;
	  lminAll[i][k] = std::min(lminAll[i][k],r.lmin);
	  lmaxAll[i][k] = std::max(lmaxAll[i][k],r.lmax);
	}
      }
    }

    for(size_t i=0;i<Levels.size();i++){
      MobiusLevel &lev = *Levels[i];
      for(int k=0;k<lev.ChainSize();k++){
	std::cout << GridLogMessage << "BENCH_SPECTRUM_RANGE L "<<L<<" Nt "<<Nt<<" Ls "<<lev.Ls<<" op "<<k<<" mass "<<lev.chainMass[k]
		  << " lmin(min over cfg) "<<lminAll[i][k]<<" lmax(max over cfg) "<<lmaxAll[i][k]<<" ncfg "<<P.nmeas<<std::endl;
      }
      // Factor k: numerator D(chainMass[k+1]), denominator D(chainMass[k]); range with margin 0.5 below, 1.25 above
      for(int k=0;k+1<lev.ChainSize();k++){
	RealD lo = 0.5*std::min(lminAll[i][k],lminAll[i][k+1]);
	RealD hi = 1.25*std::max(lmaxAll[i][k],lmaxAll[i][k+1]);
	std::cout << GridLogMessage << "BENCH_SPECTRUM_FACTOR L "<<L<<" Nt "<<Nt<<" Ls "<<lev.Ls<<" factor "<<k
		  << " num_mass "<<lev.chainMass[k+1]<<" den_mass "<<lev.chainMass[k]
		  << " suggested lo "<<lo<<" hi "<<hi<<" ln(hi/lo) "<<std::log(hi/lo)<<std::endl;
      }
    }
    Quench.ReportBlocks(10);
    std::cout << GridLogMessage << "BENCH_QUENCH_SUMMARY ntraj "<<Quench.ntraj<<" acc_rate "<<(RealD)Quench.naccept/Quench.ntraj
	      << " forced "<<Quench.nforce<<std::endl;
  }

  ///////////////////////////////////////////////////////////
  // Trajectory-length scan (plan H6): thermalise as rhmc, then StotScan from the final configuration
  ///////////////////////////////////////////////////////////
  if ( P.mode == "stot" ) {
    MobiusLevel &lev = *Levels[0];
    Gimpl::ColdConfiguration(pRNG,A);
    {
      QuenchedHMC Quench(&VertexGrid,Couplings,Support,P.qsteps,P.tau);
      Thermalise(Quench,A,sRNG,pRNG,P);
    }
    Dw.ImportGauge(A);
    RhmcBenchmark R(&VertexGrid,Couplings,Support,lev,P);
    for(int k=0;k<P.nwarm;k++){
      R.Trajectory(A,sRNG,pRNG,false,k);
    }
    R.StotScan(A,sRNG,pRNG,Support,Couplings,P);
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
      // for(int traj=0;traj<P.nquench;traj++){
      // 	Quench.Trajectory(A,sRNG,pRNG);
      // }
      Thermalise(Quench,A,sRNG,pRNG,P);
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
      // With per-factor --hb-hi the smallest of them must exceed lambda_max (lambda_max barely depends on the wall mass)
      RealD hiCheck = P.hi;
      for(auto h : P.hbHi){
	hiCheck = std::min(hiCheck,h);
      }
      std::cout << GridLogMessage << "BENCH_SPECTRUM Ls "<<lev.Ls<<" lambda_max MdagM "<<lmaxM<<" VdagV "<<lmaxV
		<< " Remez [lo,hi] = ["<<P.lo<<","<<P.hi<<"] smallest hi in use "<<hiCheck<<std::endl;
      // if ( std::max(lmaxM,lmaxV) > P.hi ) {
      if ( std::max(lmaxM,lmaxV) > hiCheck ) {
	std::cout << GridLogMessage << "BENCH_ABORT lambda_max "<<std::max(lmaxM,lmaxV)<<" exceeds hi "<<hiCheck
		  << ": rerun with a larger --hi / --hb-hi (20% margin suggested)"<<std::endl;
	Grid_finalize();
	return 1;
      }
    }

    RhmcBenchmark R(&VertexGrid,Couplings,Support,lev,P);
    for(int k=0;k<P.nwarm;k++){
      R.Trajectory(A,sRNG,pRNG,false,k);
      if ( k==0 ) HostMemoryReport(&VertexGrid,GridLogMessage,"after first RHMC trajectory");
    }
    for(int r=0;r<P.reverse_test;r++){
      R.ReverseTest(A,sRNG,pRNG,r);
    }
    for(int k=0;k<P.ntraj;k++){
      R.Trajectory(A,sRNG,pRNG,true,k);
      if ( (k==0) && (P.nwarm==0) ) HostMemoryReport(&VertexGrid,GridLogMessage,"after first RHMC trajectory");
      if ( (P.spec_every>0) && ((k+1)%P.spec_every==0) ) {
	Dw.ImportGauge(A);   // the current (accepted or kept) configuration; the actions re-import at their next refresh
	MonitorSpectrum(lev,&VertexGrid,pRNG,P,k);
      }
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
