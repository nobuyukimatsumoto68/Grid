// s2geom.h
//
// Standalone generator for the refined-icosahedron discretization of S^2 (level L,
// N = 10 L^2 + 2 sites, 20 L^2 triangles) with an I_h-symmetric vertex placement given per
// orbit in barycentric coordinates (naive, optimized, or read from a file), plus the derived
// qed3 production quantities. Header-only, Eigen only.
//
// Plan / derivations / validation: s2ising/s2geom_standalone_impl_plan_claude.md.
//
// Sources:
// - Refinement and site/face/link numbering reproduce newQFE QfeLatticeS2 (E. S. Owen;
//   qed3/qfe_mod/include/s2.h constructor, lattice.h AddFace/AddLink), base icosahedron from
//   qfe_mod/grp/lattice/o3q5.dat.
// - File layouts reproduce qed3/geometry/get_geometry.cc (N. Matsumoto); dual links from face
//   adjacency (same set and order as the original distance-threshold loop on the naive mesh).
// - Orbit (barycentric) parametrization and orbit dof classification: R. Misra,
//   IsingS2/src/S2_refine.cc + include/S2Routine.h.
// - Link angles alpha / spin connection omega: qed3/geometry/simp.cc (N. Matsumoto), omega in the
//   closed form of s2ising/geom_opt_impl_plan_claude.md.
// - Equal spherical-area optimization: s2ising/geom_opt_impl_plan_claude.md (spherical-triangle
//   area: A. van Oosterom, J. Strackee, IEEE Trans. Biomed. Eng. BME-30 (1983) 125; line search:
//   L. Armijo, Pacific J. Math. 16 (1966) 1).

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

namespace s2geom {

using Vec3 = Eigen::Vector3d;
using Int2 = std::array<int, 2>;
using Int3 = std::array<int, 3>;
using Real3 = std::array<double, 3>;


// base icosahedron, qfe_mod/grp/lattice/o3q5.dat: site (theta, phi) and faces (site triples)
static const double kBaseTheta[12] = {
  +0.000000000000000000,
  +2.034443935795702707,
  +2.034443935795702707,
  +1.107148717794090409,
  +2.034443935795702707,
  +1.107148717794090409,
  +3.141592653589793116,
  +2.034443935795702707,
  +1.107148717794090409,
  +1.107148717794090409,
  +2.034443935795702707,
  +1.107148717794090409
};

static const double kBasePhi[12] = {
  +0.000000000000000000,
  +3.141592653589793116,
  -1.884955592153875870,
  +1.256637061435917246,
  -0.628318530717958623,
  +2.513274122871834493,
  +0.000000000000000000,
  +0.628318530717958623,
  -2.513274122871834493,
  -1.256637061435917246,
  +1.884955592153875870,
  +0.000000000000000000
};

static const int kBaseFaces[20][3] = {
  {0, 3, 5},
  {0, 3, 11},
  {0, 5, 8},
  {0, 8, 9},
  {0, 9, 11},
  {1, 2, 6},
  {1, 2, 8},
  {1, 5, 8},
  {1, 5, 10},
  {1, 6, 10},
  {2, 4, 6},
  {2, 4, 9},
  {2, 8, 9},
  {3, 5, 10},
  {3, 7, 10},
  {3, 7, 11},
  {4, 6, 7},
  {4, 7, 11},
  {4, 9, 11},
  {6, 7, 10}
};


// snap to the poles as qfe does (AlmostEq: |v1.v2 - 1| < 1e-14)
static Vec3 SnapPoles(const Vec3& v)
{
  const Vec3 north(0.0, 0.0, 1.0);
  const Vec3 south(0.0, 0.0, -1.0);
  if (std::abs(v.dot(north) - 1.0) < 1.0e-14) {
    return north;
  }
  if (std::abs(v.dot(south) - 1.0) < 1.0e-14) {
    return south;
  }
  return v;
}


// spherical-triangle area on the unit sphere (vertices unit vectors):
// \tan(\Omega/2) = |u_1.(u_2 x u_3)| / (1 + u_1.u_2 + u_2.u_3 + u_3.u_1)
// (A. van Oosterom, J. Strackee, IEEE Trans. Biomed. Eng. BME-30 (1983) 125)
static double SphTriangleArea(const Vec3& r1, const Vec3& r2, const Vec3& r3)
{
  const Vec3 u1 = r1.normalized();
  const Vec3 u2 = r2.normalized();
  const Vec3 u3 = r3.normalized();

  const double num = std::abs(u1.dot(u2.cross(u3)));
  const double den = 1.0 + u1.dot(u2) + u2.dot(u3) + u3.dot(u1);

  return 2.0 * std::atan2(num, den);
}


// geodesic distance on the unit sphere, atan2(|x cross y|, x.y) (well conditioned for short links,
// unlike acos(x.y) used in production)
static double GeodesicLength(const Vec3& x, const Vec3& y)
{
  const Vec3 u = x.normalized();
  const Vec3 v = y.normalized();
  return std::atan2(u.cross(v).norm(), u.dot(v));
}


// d A / d r_1 of SphTriangleArea (u = r / |r|)
static Vec3 SphVertexDerivative(const Vec3& r1, const Vec3& r2, const Vec3& r3)
{
  const Vec3 u1 = r1.normalized();
  const Vec3 u2 = r2.normalized();
  const Vec3 u3 = r3.normalized();

  const double N = u1.dot(u2.cross(u3));
  const double sgn = (N >= 0.0) ? 1.0 : -1.0;
  const double num = sgn * N;
  const double den = 1.0 + u1.dot(u2) + u2.dot(u3) + u3.dot(u1);
  const double norm2 = num * num + den * den;

  const Vec3 dnum = sgn * u2.cross(u3);
  const Vec3 dden = u2 + u3;
  const Vec3 dOmega_du1 = 2.0 * (den * dnum - num * dden) / norm2;

  const Eigen::Matrix3d P = Eigen::Matrix3d::Identity() - u1 * u1.transpose();
  return (P * dOmega_du1) / r1.norm();
}


// spherical angle at r_a of the triangle (r_a, r_b, r_c), degrees
static double SphAngleDeg(const Vec3& ra, const Vec3& rb, const Vec3& rc)
{
  const Vec3 ua = ra.normalized();
  const Vec3 ub = rb.normalized();
  const Vec3 uc = rc.normalized();

  const Vec3 tb = (ub - ua * ua.dot(ub)).normalized();
  const Vec3 tc = (uc - ua * ua.dot(uc)).normalized();

  double c = tb.dot(tc);
  c = std::max(-1.0, std::min(1.0, c));

  return std::acos(c) * 180.0 / std::acos(-1.0);
}


// link angles: same arithmetic as namespace Sphere in qed3/geometry/simp.cc (N. Matsumoto);
// path p(s~) = normalize(r1 + s~ (r2 - r1)), local frame (e_theta, e_phi)
namespace link_angle {

static Vec3 ptilde(const Vec3& r1, const Vec3& r2, const double stilde)
{
  return r1 + stilde * (r2 - r1);
}

static Vec3 p(const Vec3& r1, const Vec3& r2, const double stilde)
{
  const Vec3 tmp = ptilde(r1, r2, stilde);
  return tmp / tmp.norm();
}

static Vec3 etilde(const Vec3& r1, const Vec3& r2, const double stilde)
{
  const Vec3 dp = r2 - r1;
  const Vec3 p_ = p(r1, r2, stilde);
  const Vec3 ptilde_ = ptilde(r1, r2, stilde);
  const double tmp = p_.dot(dp);
  return (dp - tmp * p_) / ptilde_.norm();
}

static Vec3 dtheta_dp(const Vec3& r)
{
  const double sqrt_xsq_ysq = std::sqrt(r(0) * r(0) + r(1) * r(1));
  const double normsq = r.squaredNorm();
  const double dtheta_dx = r(0) * r(2) / normsq / sqrt_xsq_ysq;
  const double dtheta_dy = r(1) * r(2) / normsq / sqrt_xsq_ysq;
  const double dtheta_dz = -sqrt_xsq_ysq / normsq;
  return Vec3(dtheta_dx, dtheta_dy, dtheta_dz);
}

static Vec3 dphi_dp(const Vec3& r)
{
  const double dphi_dx = -r(1) / (r(0) * r(0) + r(1) * r(1));
  const double dphi_dy = r(0) / (r(0) * r(0) + r(1) * r(1));
  return Vec3(dphi_dx, dphi_dy, 0.0);
}

static double theta(const Vec3& r)
{
  return std::acos(r[2]);
}

static double phi(const Vec3& r)
{
  return std::atan2(r[1], r[0]);
}

static double dtheta_dstilde(const Vec3& r1, const Vec3& r2, const double stilde)
{
  return etilde(r1, r2, stilde).dot(dtheta_dp(p(r1, r2, stilde)));
}

static double dphi_dstilde(const Vec3& r1, const Vec3& r2, const double stilde)
{
  return etilde(r1, r2, stilde).dot(dphi_dp(p(r1, r2, stilde)));
}

// angle of the path direction at p(s~), measured from e_theta toward e_phi
static double alpha(const Vec3& r1, const Vec3& r2, const double stilde)
{
  const double xx = dtheta_dstilde(r1, r2, stilde);
  const double yy = std::sin(theta(p(r1, r2, stilde))) * dphi_dstilde(r1, r2, stilde);
  return std::atan2(yy, xx);
}

// a - floor(a / b) b
static double Mod(const double a, const double b)
{
  const int q = int(std::floor(a / b));
  return a - q * b;
}

}  // namespace link_angle


// rows of whitespace-separated values, formatted as qed3/geometry/get_geometry.cc does
template <typename Row>
static void WriteRows(const std::string& path, const std::vector<Row>& rows)
{
  std::ofstream ofs(path);
  if (!ofs) {
    throw std::runtime_error("cannot open " + path);
  }
  ofs << std::scientific << std::setprecision(25);
  for (const Row& row : rows) {
    for (const auto& elem : row) {
      ofs << std::setw(50) << elem << " ";
    }
    ofs << std::endl;
  }
}


class S2Geometry {
public:
  int L;
  int n_sites;

  std::vector<Vec3> base_r;                 // 12 icosahedron vertices (unit sphere)
  std::vector<Vec3> r;                      // site positions (unit sphere)
  std::vector<Int3> faces;                  // qfe face order and vertex order
  std::vector<Int2> links;                  // qfe AddLink order (order of alpha/omega files)
  std::vector<std::vector<int>> nbr;        // neighbors per site, qfe order (nns file)
  std::vector<std::vector<int>> nbr_link;   // link index for each neighbor

  std::vector<int> site_bface;              // base face that created the site
  std::vector<Int3> site_n;                 // integer barycentric weights on that base face (sum L)

  // I_h orbits: one per descending integer triple (n0 >= n1 >= n2, sum L)
  std::vector<Int3> orbit_key;              // descending integer triple
  std::vector<Real3> orbit_xi;              // barycentric coordinates aligned with orbit_key
  std::map<Int3, int> orbit_of_key;
  std::vector<int> site_orbit;              // orbit of each site
  std::vector<Int3> site_rank;              // rank[a] = position of corner a in the sorted triple

  // free directions of each orbit in xi space (each sums to zero), see BuildOrbitDofs
  std::vector<std::vector<Real3>> orbit_dir;
  std::vector<int> orbit_dof;               // index of the orbit's first dof, -1 if fixed
  int n_dof;

  explicit S2Geometry(const int L_)
    : L(L_), n_sites(0), n_dof(0)
  {
    if (L < 1) {
      throw std::runtime_error("L must be >= 1");
    }

    for (int v = 0; v < 12; v++) {
      const double th = kBaseTheta[v];
      const double ph = kBasePhi[v];
      Vec3 x(std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th));
      base_r.push_back(SnapPoles(x.normalized()));
    }

    if (L == 1) {
      BuildBase();
    } else {
      BuildRefined();
    }

    BuildOrbits();
    BuildOrbitDofs();
    SetNaive();
  }

  int NumOrbits() const
  {
    return int(orbit_key.size());
  }

  // naive placement: xi = integer triple / L
  void SetNaive()
  {
    for (int o = 0; o < NumOrbits(); o++) {
      for (int i = 0; i < 3; i++) {
        orbit_xi[o][i] = double(orbit_key[o][i]) / double(L);
      }
    }
    UpdatePositions();
  }

  // per orbit "n0 n1 n2 xi0 xi1 xi2" (descending integer triple, xi aligned), any line order; e.g.
  // written by WriteTriples or s2ising/geom_direct_claude.cc (SphAreaOpt::SaveTriples)
  void ReadTriples(const std::string& path)
  {
    FILE* file = fopen(path.c_str(), "r");
    if (file == nullptr) {
      throw std::runtime_error("cannot open " + path);
    }

    std::vector<int> seen(NumOrbits(), 0);
    Int3 key;
    Real3 xi;
    while (fscanf(file, "%d %d %d %lf %lf %lf", &key[0], &key[1], &key[2], &xi[0], &xi[1], &xi[2]) == 6) {
      const auto it = orbit_of_key.find(key);
      if (it == orbit_of_key.end()) {
        fclose(file);
        throw std::runtime_error("unknown orbit in " + path);
      }
      orbit_xi[it->second] = xi;
      seen[it->second]++;
    }
    fclose(file);

    for (int o = 0; o < NumOrbits(); o++) {
      if (seen[o] != 1) {
        throw std::runtime_error("orbit missing or repeated in " + path);
      }
    }
    UpdatePositions();
  }

  void WriteTriples(const std::string& path) const
  {
    FILE* file = fopen(path.c_str(), "w");
    if (file == nullptr) {
      throw std::runtime_error("cannot open " + path);
    }
    for (int o = 0; o < NumOrbits(); o++) {
      fprintf(file, "%d %d %d %.17e %.17e %.17e\n",
              orbit_key[o][0], orbit_key[o][1], orbit_key[o][2],
              orbit_xi[o][0], orbit_xi[o][1], orbit_xi[o][2]);
    }
    fclose(file);
  }

  // r_s = normalize( \sum_a xi_{rank(a)} V_{corner a} ) on the site's base face
  void UpdatePositions()
  {
    r.resize(n_sites);
    for (int s = 0; s < n_sites; s++) {
      r[s] = SnapPoles(UnnormalizedPos(s).normalized());
    }
  }

  // ------------------------------------------------------------------------------------------
  // Equal-area optimization (s2ising/geom_opt_impl_plan_claude.md, s2geom plan chunk 2):
  // minimize \sum_t (A_t - \bar A)^2 over the spherical-triangle areas A_t of base face 0 (faces
  // 0 .. L^2-1; all 20 base faces are equivalent under I_h), over the free orbit directions.
  // Gauss-Newton (J J^T + \mu) s = -J (a - \bar a), sparse LDLT, Armijo backtracking
  // (L. Armijo, Pacific J. Math. 16 (1966) 1). Acute test: an accepted step with any spherical
  // angle >= 90 deg is rejected and the optimization stops (status 3).
  // ------------------------------------------------------------------------------------------

  struct OptResult {
    int status;               // 0 converged, 1 max_iter, 2 no improving step, 3 obtuse (stopped)
    int iterations;
    double rel_spread_init;   // sigma_A / mean A, base face 0
    double rel_spread_final;
    double max_angle_deg;     // max spherical angle, base face 0
  };

  int NumFace0() const
  {
    return L * L;
  }

  Eigen::VectorXd Face0Areas() const
  {
    Eigen::VectorXd a(NumFace0());
    for (int t = 0; t < NumFace0(); t++) {
      a[t] = SphTriangleArea(r[faces[t][0]], r[faces[t][1]], r[faces[t][2]]);
    }
    return a;
  }

  double Face0Cost() const
  {
    const Eigen::VectorXd a = Face0Areas();
    return (a.array() - a.mean()).square().sum();
  }

  double Face0RelSpread() const
  {
    const Eigen::VectorXd a = Face0Areas();
    const double mean = a.mean();
    return std::sqrt((a.array() - mean).square().mean()) / mean;
  }

  double Face0MaxAngleDeg() const
  {
    double max_angle = 0.0;
    for (int t = 0; t < NumFace0(); t++) {
      for (int i = 0; i < 3; i++) {
        const double ang = SphAngleDeg(r[faces[t][i]], r[faces[t][(i + 1) % 3]], r[faces[t][(i + 2) % 3]]);
        max_angle = std::max(max_angle, ang);
      }
    }
    return max_angle;
  }

  // J(dof, t) = d A_t / d q_dof for the faces of base face 0
  Eigen::SparseMatrix<double> Face0Jacobian() const
  {
    std::vector<Eigen::Triplet<double>> triplets;

    for (int t = 0; t < NumFace0(); t++) {
      for (int i = 0; i < 3; i++) {
        const int s = faces[t][i];
        const int o = site_orbit[s];
        if (orbit_dof[o] < 0) {
          continue;
        }

        const Vec3 dAdr = SphVertexDerivative(r[s], r[faces[t][(i + 1) % 3]], r[faces[t][(i + 2) % 3]]);

        // r = v / |v|  =>  d r / d q = (1 - r r^T) (d v / d q) / |v|
        const Vec3 v = UnnormalizedPos(s);
        const double vn = v.norm();
        const Vec3 rs = v / vn;

        for (size_t k = 0; k < orbit_dir[o].size(); k++) {
          const Vec3 dv = DvDq(s, orbit_dir[o][k]);
          const Vec3 drdq = (dv - rs * rs.dot(dv)) / vn;
          triplets.push_back(Eigen::Triplet<double>(orbit_dof[o] + int(k), t, drdq.dot(dAdr)));
        }
      }
    }

    Eigen::SparseMatrix<double> J(n_dof, NumFace0());
    J.setFromTriplets(triplets.begin(), triplets.end());
    return J;
  }

  // xi_o += \sum_k q_{dof(o)+k} dir_{o,k}
  void ApplyDofStep(const Eigen::VectorXd& q)
  {
    for (int o = 0; o < NumOrbits(); o++) {
      if (orbit_dof[o] < 0) {
        continue;
      }
      for (size_t k = 0; k < orbit_dir[o].size(); k++) {
        const double qk = q[orbit_dof[o] + int(k)];
        for (int i = 0; i < 3; i++) {
          orbit_xi[o][i] += qk * orbit_dir[o][k][i];
        }
      }
    }
    UpdatePositions();
  }

  // max |J_fd - J| / max |J| with central differences (dense; small L only)
  double CheckJacobianFD(const double h)
  {
    const Eigen::MatrixXd J = Eigen::MatrixXd(Face0Jacobian());
    const std::vector<Real3> xi0 = orbit_xi;
    double max_diff = 0.0;

    for (int d = 0; d < n_dof; d++) {
      Eigen::VectorXd e = Eigen::VectorXd::Zero(n_dof);

      e[d] = h;
      ApplyDofStep(e);
      const Eigen::VectorXd ap = Face0Areas();
      orbit_xi = xi0;

      e[d] = -h;
      ApplyDofStep(e);
      const Eigen::VectorXd am = Face0Areas();
      orbit_xi = xi0;

      const Eigen::VectorXd fd = (ap - am) / (2.0 * h);
      max_diff = std::max(max_diff, (fd - J.row(d).transpose()).cwiseAbs().maxCoeff());
    }

    UpdatePositions();
    return max_diff / J.cwiseAbs().maxCoeff();
  }

  OptResult OptimizeEqualArea(const int max_iter = 100, const bool verbose = false)
  {
    OptResult res;
    res.status = 1;
    res.iterations = 0;
    res.rel_spread_init = Face0RelSpread();

    double F_old = Face0Cost();
    int n_small = 0;

    for (int it = 0; it < max_iter && n_dof > 0; it++) {
      const std::vector<Real3> xi_prev = orbit_xi;

      const Eigen::VectorXd a = Face0Areas();
      const Eigen::VectorXd resid = (a.array() - a.mean()).matrix();
      const double F0 = resid.squaredNorm();

      const Eigen::SparseMatrix<double> J = Face0Jacobian();
      const Eigen::VectorXd Jres = J * resid;
      const Eigen::VectorXd grad = 2.0 * Jres;

      Eigen::SparseMatrix<double> H = J * J.transpose();
      double hmax = 0.0;
      for (int d = 0; d < n_dof; d++) {
        hmax = std::max(hmax, H.coeff(d, d));
      }
      for (int d = 0; d < n_dof; d++) {
        H.coeffRef(d, d) += 1.0e-12 * hmax;
      }

      Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
      solver.compute(H);
      if (solver.info() != Eigen::Success) {
        throw std::runtime_error("LDLT failed");
      }
      const Eigen::VectorXd step = solver.solve(-Jres);
      const double slope = grad.dot(step);
      if (slope >= 0.0) {
        res.status = 2;
        break;
      }

      // Armijo backtracking
      double eps = 1.0;
      bool accepted = false;
      while (eps > 1.0e-14) {
        ApplyDofStep(eps * step);
        const double F1 = Face0Cost();
        if (F1 <= F0 + 1.0e-4 * eps * slope) {
          accepted = true;
          break;
        }
        orbit_xi = xi_prev;
        UpdatePositions();
        eps *= 0.5;
      }
      if (!accepted) {
        res.status = 2;
        break;
      }

      res.iterations = it + 1;
      const double max_angle = Face0MaxAngleDeg();
      const double F_new = Face0Cost();
      if (verbose) {
        printf("  iter %3d cost %.12e eps %.3e rel_spread %.10e max_angle %.6f\n",
               it, F_new, eps, Face0RelSpread(), max_angle);
      }

      if (max_angle >= 90.0) {
        orbit_xi = xi_prev;
        UpdatePositions();
        res.status = 3;
        break;
      }

      const double rel_dec = (F_old - F_new) / F_old;
      F_old = F_new;
      if (rel_dec < 1.0e-12) {
        n_small++;
      } else {
        n_small = 0;
      }
      if (n_small >= 3) {
        res.status = 0;
        break;
      }
    }

    if (n_dof == 0) {
      res.status = 0;
    }
    res.rel_spread_final = Face0RelSpread();
    res.max_angle_deg = Face0MaxAngleDeg();
    return res;
  }

  // dual links = pairs of faces sharing an edge, lexicographic (f1 < f2); simp_links[i] = the
  // shared edge (min, max) of dual_links[i] (qed3 links_n / dual_links_n order)
  void DualLinks(std::vector<Int2>& dual_links, std::vector<Int2>& simp_links) const
  {
    std::map<Int2, std::vector<int>> edge_faces;
    for (int f = 0; f < int(faces.size()); f++) {
      for (int e = 0; e < 3; e++) {
        const int a = faces[f][e];
        const int b = faces[f][(e + 1) % 3];
        const Int2 edge = {std::min(a, b), std::max(a, b)};
        edge_faces[edge].push_back(f);
      }
    }

    std::map<Int2, Int2> dual_to_simp;
    for (const auto& kv : edge_faces) {
      if (kv.second.size() != 2) {
        throw std::runtime_error("edge not shared by exactly two faces");
      }
      const int f1 = std::min(kv.second[0], kv.second[1]);
      const int f2 = std::max(kv.second[0], kv.second[1]);
      dual_to_simp[Int2{f1, f2}] = kv.first;
    }

    dual_links.clear();
    simp_links.clear();
    for (const auto& kv : dual_to_simp) {
      dual_links.push_back(kv.first);
      simp_links.push_back(kv.second);
    }
  }

  // qed3 files written by get_geometry.cc that depend only on the primal mesh and the dual links
  void WriteQed3Primal(const std::string& dir) const
  {
    std::filesystem::create_directories(dir);
    const std::string n = std::to_string(L);

    std::vector<Real3> pts(n_sites);
    for (int s = 0; s < n_sites; s++) {
      for (int i = 0; i < 3; i++) {
        pts[s][i] = r[s][i];
      }
    }
    WriteRows(dir + "/pts_n" + n + ".dat", pts);
    WriteRows(dir + "/nns_n" + n + ".dat", nbr);
    WriteRows(dir + "/face_n" + n + ".dat", faces);

    std::vector<Int2> dual_links;
    std::vector<Int2> simp_links;
    DualLinks(dual_links, simp_links);
    WriteRows(dir + "/dual_links_n" + n + ".dat", dual_links);
    WriteRows(dir + "/links_n" + n + ".dat", simp_links);
  }

  // ------------------------------------------------------------------------------------------
  // Dual lattice and areas (s2geom plan chunk 3), reproducing qed3/geometry/get_geometry.cc
  // (pts_dual, nns_dual, face_dual) and dual.cc (dualtriangleareas)
  // ------------------------------------------------------------------------------------------

  // dual site of a face: flat circumcenter of the chord triangle, projected to the sphere
  // (same arithmetic as circumcenter() in get_geometry.cc)
  std::vector<Vec3> DualSites() const
  {
    std::vector<Vec3> dual(faces.size());
    for (size_t f = 0; f < faces.size(); f++) {
      const Vec3& r0 = r[faces[f][0]];
      const Vec3& r1 = r[faces[f][1]];
      const Vec3& r2 = r[faces[f][2]];

      const Vec3 r10 = r1 - r0;
      const Vec3 r20 = r2 - r0;
      const Vec3 tmp1 = r10.squaredNorm() * r20 - r20.squaredNorm() * r10;
      const Vec3 cross = r10.cross(r20);
      const Vec3 numer = tmp1.cross(cross);
      const double denom = 2.0 * cross.squaredNorm();
      const Vec3 p = numer / denom + r0;

      dual[f] = p / p.norm();
    }
    return dual;
  }

  // faces sharing an edge with each face, ascending (nns_dual)
  std::vector<std::vector<int>> DualNeighbors() const
  {
    std::vector<Int2> dual_links;
    std::vector<Int2> simp_links;
    DualLinks(dual_links, simp_links);

    std::vector<std::vector<int>> nn(faces.size());
    for (const Int2& dl : dual_links) {
      nn[dl[0]].push_back(dl[1]);
      nn[dl[1]].push_back(dl[0]);
    }
    for (std::vector<int>& v : nn) {
      std::sort(v.begin(), v.end());
    }
    return nn;
  }

  // dual face of each site: the ring of faces around it, oriented counterclockwise seen from
  // outside, starting as in get_geometry.cc (face_dual)
  std::vector<std::vector<int>> DualFaces(const std::vector<Vec3>& dual) const
  {
    // faces containing each site, ascending
    std::vector<std::vector<int>> site_faces(n_sites);
    for (size_t f = 0; f < faces.size(); f++) {
      for (int i = 0; i < 3; i++) {
        site_faces[faces[f][i]].push_back(int(f));
      }
    }

    const std::vector<std::vector<int>> nn = DualNeighbors();

    std::vector<std::vector<int>> rings(n_sites);
    for (int s = 0; s < n_sites; s++) {
      const std::vector<int>& fs = site_faces[s];

      // dual links among the faces around s, in (i < j) pair order
      std::vector<Int2> facelink;
      for (size_t i = 0; i < fs.size(); i++) {
        for (size_t j = i + 1; j < fs.size(); j++) {
          if (std::find(nn[fs[i]].begin(), nn[fs[i]].end(), fs[j]) != nn[fs[i]].end()) {
            facelink.push_back(Int2{fs[i], fs[j]});
          }
        }
      }

      // walk the ring with the orientation sign of get_geometry.cc
      size_t il = 0;
      while (true) {
        const Int2 fl = facelink[il];
        facelink.erase(facelink.begin() + il);

        const Vec3& x0 = r[s];
        const Vec3& x1 = dual[fl[0]];
        const Vec3& x2 = dual[fl[1]];
        const double orient = ((x1 - x0).cross(x2 - x1)).dot(x0);

        Int2 sgnd = fl;
        if (orient < 0.0) {
          sgnd = Int2{fl[1], fl[0]};
        }
        rings[s].push_back(sgnd[0]);

        if (facelink.empty()) {
          break;
        }
        const int next = sgnd[1];
        for (size_t jl = 0; jl < facelink.size(); jl++) {
          if (facelink[jl][0] == next || facelink[jl][1] == next) {
            il = jl;
          }
        }
      }
    }
    return rings;
  }

  // intrinsic (spherical-triangle) area of each face (dualtriangleareas); van Oosterom-Strackee
  // instead of dual.cc's L'Huilier on acos edge lengths (same quantity, better conditioned)
  std::vector<double> TriangleAreas() const
  {
    std::vector<double> area(faces.size());
    for (size_t f = 0; f < faces.size(); f++) {
      area[f] = SphTriangleArea(r[faces[f][0]], r[faces[f][1]], r[faces[f][2]]);
    }
    return area;
  }

  void WriteQed3Dual(const std::string& dir) const
  {
    std::filesystem::create_directories(dir);
    const std::string n = std::to_string(L);

    const std::vector<Vec3> dual = DualSites();
    std::vector<Real3> pts_dual(dual.size());
    for (size_t f = 0; f < dual.size(); f++) {
      for (int i = 0; i < 3; i++) {
        pts_dual[f][i] = dual[f][i];
      }
    }
    WriteRows(dir + "/pts_dual_n" + n + ".dat", pts_dual);
    WriteRows(dir + "/nns_dual_n" + n + ".dat", DualNeighbors());
    WriteRows(dir + "/face_dual_n" + n + ".dat", DualFaces(dual));

    // dual.cc format: one value per line, %.15e in width 25
    const std::vector<double> area = TriangleAreas();
    std::ofstream ofs(dir + "/dualtriangleareas_n" + n + ".dat");
    if (!ofs) {
      throw std::runtime_error("cannot open dualtriangleareas file in " + dir);
    }
    ofs << std::scientific << std::setprecision(15);
    for (const double a : area) {
      ofs << std::setw(25) << a << std::endl;
    }
  }

  // ------------------------------------------------------------------------------------------
  // Link angles alpha and spin connection omega (s2geom plan chunk 4), reproducing
  // qed3/geometry/simp.cc in its frame Q = R_y(1/L) and link order (qfe AddLink order), with
  // omega from the closed-form consistency relation
  //   omega_{xy} = wrap_(-pi,pi](alpha_{xy} - alpha_{yx} - pi) - 2 pi [link crosses phi_0 = pi/48]
  // (s2ising/geom_opt_impl_plan_claude.md, section "simp at L=64")
  // ------------------------------------------------------------------------------------------

  // sites in simp.cc's rotated frame Q
  std::vector<Vec3> SitesQ() const
  {
    const double tht = 1.0 / L;
    Eigen::Matrix3d rot;
    rot << std::cos(tht), 0.0, std::sin(tht),
      0.0, 1.0, 0.0,
      -std::sin(tht), 0.0, std::cos(tht);

    std::vector<Vec3> q(n_sites);
    for (int s = 0; s < n_sites; s++) {
      q[s] = rot * r[s];
    }
    return q;
  }

  // per link l = (x, y) in qfe order: alpha0[l] = alpha_{xy}, alpha1[l] = alpha_{yx}, omega[l] = omega_{xy}
  void AlphaOmega(std::vector<double>& alpha0, std::vector<double>& alpha1, std::vector<double>& omega) const
  {
    const double pi = std::acos(-1.0);
    const std::vector<Vec3> q = SitesQ();

    alpha0.resize(links.size());
    alpha1.resize(links.size());
    omega.resize(links.size());

    for (size_t l = 0; l < links.size(); l++) {
      const Vec3& x1 = q[links[l][0]];
      const Vec3& x2 = q[links[l][1]];

      const double alpha_1 = link_angle::alpha(x1, x2, 0.0);
      const double alpha_2 = link_angle::alpha(x1, x2, 1.0) + pi;

      double omega12 = alpha_1 - alpha_2 - pi;
      while (omega12 > pi) {
        omega12 -= 2.0 * pi;
      }
      while (omega12 <= -pi) {
        omega12 += 2.0 * pi;
      }

      // branch cut at phi_0 = pi/48 (simp.cc)
      const double phi0 = pi / 48.0;
      double dphi1 = link_angle::phi(x1) - phi0;
      double dphi2 = link_angle::phi(x2) - phi0;
      double dphi = link_angle::phi(x1) - link_angle::phi(x2);
      if (dphi1 >= pi) {
        dphi1 -= 2.0 * pi;
      } else if (dphi1 < -pi) {
        dphi1 += 2.0 * pi;
      }
      if (dphi2 >= pi) {
        dphi2 -= 2.0 * pi;
      } else if (dphi2 < -pi) {
        dphi2 += 2.0 * pi;
      }
      if (dphi >= pi) {
        dphi -= 2.0 * pi;
      } else if (dphi < -pi) {
        dphi += 2.0 * pi;
      }
      if (std::abs(dphi1) + std::abs(dphi2) - std::abs(dphi) < 1.0e-14) {
        omega12 -= 2.0 * pi;
      }

      alpha0[l] = alpha_1;
      alpha1[l] = alpha_2;
      omega[l] = omega12;
    }
  }

  // simp.cc "checking deficits": the oriented sum of omega around each face, mod 4 pi, lies in
  // (-1.5 * 4 pi / n_faces, 0). Returns the number of failing faces.
  int CheckDeficits(const std::vector<double>& omega) const
  {
    const double pi = std::acos(-1.0);
    const std::vector<Vec3> q = SitesQ();
    const double lower = -1.5 * 4.0 * pi / double(faces.size());
    int n_fail = 0;

    for (size_t f = 0; f < faces.size(); f++) {
      const Vec3& x0 = q[faces[f][0]];
      const Vec3& x1 = q[faces[f][1]];
      const Vec3& x2 = q[faces[f][2]];
      double sign = 1.0;
      if ((x1 - x0).cross(x2 - x0).dot(x0 + x1 + x2) < 0.0) {
        sign = -1.0;
      }

      double sum = 0.0;
      for (int i = 0; i < 3; i++) {
        const int ix = faces[f][i];
        const int jx = faces[f][(i + 1) % 3];
        const int l = FindLink(ix, jx);
        if (links[l][0] == ix) {
          sum += omega[l];
        } else {
          sum -= omega[l];
        }
      }
      sum *= sign;

      double mod = link_angle::Mod(sum, 4.0 * pi);
      if (mod > 2.0 * pi) {
        mod -= 4.0 * pi;
      }
      if (!(lower < mod && mod < 0.0)) {
        n_fail++;
      }
    }
    return n_fail;
  }

  // simp.cc formats: omega "x y omega_xy", alpha "x y alpha_xy" then "y x alpha_yx" per link
  void WriteQed3AlphaOmega(const std::string& dir) const
  {
    std::filesystem::create_directories(dir);
    const std::string n = std::to_string(L);

    std::vector<double> alpha0;
    std::vector<double> alpha1;
    std::vector<double> omega;
    AlphaOmega(alpha0, alpha1, omega);

    const int n_fail = CheckDeficits(omega);
    if (n_fail > 0) {
      throw std::runtime_error("deficit check failed on " + std::to_string(n_fail) + " faces");
    }

    std::ofstream ofs_o(dir + "/omega_n" + n + ".dat");
    std::ofstream ofs_a(dir + "/alpha_n" + n + ".dat");
    if (!ofs_o || !ofs_a) {
      throw std::runtime_error("cannot open alpha/omega files in " + dir);
    }
    ofs_o << std::scientific << std::setprecision(15);
    ofs_a << std::scientific << std::setprecision(15);

    for (size_t l = 0; l < links.size(); l++) {
      const int ix1 = links[l][0];
      const int ix2 = links[l][1];

      ofs_o << std::setw(25) << ix1 << " ";
      ofs_o << std::setw(25) << ix2 << " ";
      ofs_o << std::setw(25) << omega[l] << std::endl;

      ofs_a << std::setw(25) << ix1 << " ";
      ofs_a << std::setw(25) << ix2 << " ";
      ofs_a << std::setw(25) << alpha0[l] << std::endl;
      ofs_a << std::setw(25) << ix2 << " ";
      ofs_a << std::setw(25) << ix1 << " ";
      ofs_a << std::setw(25) << alpha1[l] << std::endl;
    }
  }

  // ------------------------------------------------------------------------------------------
  // Production geometry quantities (s2geom plan chunk 6a): the definitions of S2Simp in
  // qed3 src/production/includes/s2n_simp.h (vols, set_ell_linkvols, set_dual_areas), evaluated
  // with GeodesicLength / SphTriangleArea instead of acos lengths + L'Huilier (NM 2026-12-17, Q6a).
  //   ell[l]         geodesic length of file link l (links_n order)
  //   link_volume[l] kite area = area(x, y, d_A) + area(x, y, d_B), d_A/d_B = dual sites of the two
  //                  faces sharing link l (dual_links_n[l], min / max)
  //   dual_area[s]   sum over the face_dual ring (d_i, d_{i+1}) of area(s, d_i, d_{i+1})
  //   face_area[f]   area of face f
  // ------------------------------------------------------------------------------------------

  struct ProdGeometry {
    std::vector<Int2> dual_links;     // dual_links_n order
    std::vector<Int2> file_links;     // links_n order (shared edge of dual_links[l], min/max)
    std::map<Int2, int> link_of;      // directed (x, y) and (y, x) -> file link index
    std::vector<Vec3> dual;           // dual sites
    std::vector<std::vector<int>> rings;
    std::vector<double> ell;
    std::vector<double> link_volume;
    std::vector<double> dual_area;
    std::vector<double> face_area;
    double mean_ell;
    double mean_dual_area;
  };

  ProdGeometry ProductionGeometry() const
  {
    ProdGeometry g;
    DualLinks(g.dual_links, g.file_links);
    g.dual = DualSites();
    g.rings = DualFaces(g.dual);
    g.face_area = TriangleAreas();

    const size_t n_links = g.file_links.size();
    g.ell.resize(n_links);
    g.link_volume.resize(n_links);
    g.mean_ell = 0.0;

    for (size_t l = 0; l < n_links; l++) {
      const Vec3& x = r[g.file_links[l][0]];
      const Vec3& y = r[g.file_links[l][1]];
      const Vec3& pA = g.dual[g.dual_links[l][0]];
      const Vec3& pB = g.dual[g.dual_links[l][1]];

      g.ell[l] = GeodesicLength(x, y);
      g.link_volume[l] = SphTriangleArea(x, y, pA) + SphTriangleArea(x, y, pB);
      g.mean_ell += g.ell[l];

      g.link_of[g.file_links[l]] = int(l);
      g.link_of[Int2{g.file_links[l][1], g.file_links[l][0]}] = int(l);
    }
    g.mean_ell /= double(n_links);

    g.dual_area.assign(n_sites, 0.0);
    g.mean_dual_area = 0.0;
    for (int s = 0; s < n_sites; s++) {
      const std::vector<int>& ring = g.rings[s];
      for (size_t i = 0; i < ring.size(); i++) {
        const Vec3& d1 = g.dual[ring[i]];
        const Vec3& d2 = g.dual[ring[(i + 1) % ring.size()]];
        g.dual_area[s] += SphTriangleArea(r[s], d1, d2);
      }
      g.mean_dual_area += g.dual_area[s];
    }
    g.mean_dual_area /= double(n_sites);

    return g;
  }

  // directed alpha / omega as production reads them (dirac_simp.h): alpha(x, y) per directed
  // link, omega(x, y) = omega_l, omega(y, x) = -omega_l for qfe link l = (x, y)
  void DirectedAlphaOmega(std::map<Int2, double>& alpha, std::map<Int2, double>& omega) const
  {
    std::vector<double> alpha0;
    std::vector<double> alpha1;
    std::vector<double> om;
    AlphaOmega(alpha0, alpha1, om);

    alpha.clear();
    omega.clear();
    for (size_t l = 0; l < links.size(); l++) {
      const int x = links[l][0];
      const int y = links[l][1];
      alpha[Int2{x, y}] = alpha0[l];
      alpha[Int2{y, x}] = alpha1[l];
      omega[Int2{x, y}] = om[l];
      omega[Int2{y, x}] = -om[l];
    }
  }

private:
  // v_s = \sum_a xi_{rank(a)} V_{corner a}
  Vec3 UnnormalizedPos(const int s) const
  {
    const Real3& xi = orbit_xi[site_orbit[s]];
    const Int3& rank = site_rank[s];
    const int* c = kBaseFaces[site_bface[s]];

    Vec3 v = Vec3::Zero();
    for (int a = 0; a < 3; a++) {
      v += xi[rank[a]] * base_r[c[a]];
    }
    return v;
  }

  // d v_s / d q for an orbit direction dir (in sorted xi components)
  Vec3 DvDq(const int s, const Real3& dir) const
  {
    const Int3& rank = site_rank[s];
    const int* c = kBaseFaces[site_bface[s]];

    Vec3 dv = Vec3::Zero();
    for (int a = 0; a < 3; a++) {
      dv += dir[rank[a]] * base_r[c[a]];
    }
    return dv;
  }

  void BuildOrbits()
  {
    site_orbit.resize(n_sites);
    site_rank.resize(n_sites);
    for (int s = 0; s < n_sites; s++) {
      Int3 rank;
      const Int3 key = SortedDesc(site_n[s], rank);
      site_rank[s] = rank;

      const auto it = orbit_of_key.find(key);
      if (it == orbit_of_key.end()) {
        const int o = NumOrbits();
        orbit_of_key[key] = o;
        orbit_key.push_back(key);
        orbit_xi.push_back(Real3{0.0, 0.0, 0.0});
        site_orbit[s] = o;
      } else {
        site_orbit[s] = it->second;
      }
    }
  }

  // free directions of an orbit with descending triple (n0, n1, n2), as in R. Misra's
  // InitializeOrbitInformation (S2Routine.h):
  //   corner (L,0,0), edge midpoint (a,a,0), face center (a,a,a): fixed
  //   edge point (a,b,0), a > b > 0:     (1,-1,0)   (stays on the face edge)
  //   median (a,b,b), a > b > 0:          (2,-1,-1)
  //   median (a,a,b), a > b > 0:          (1,1,-2)
  //   generic a > b > c > 0:              (1,0,-1), (0,1,-1)
  void BuildOrbitDofs()
  {
    orbit_dir.assign(NumOrbits(), std::vector<Real3>());
    orbit_dof.assign(NumOrbits(), -1);
    n_dof = 0;

    for (int o = 0; o < NumOrbits(); o++) {
      const Int3& n = orbit_key[o];

      if (n[2] == 0) {
        if (n[1] > 0 && n[0] != n[1]) {
          orbit_dir[o].push_back(Real3{1.0, -1.0, 0.0});
        }
      } else if (n[0] == n[1] && n[1] == n[2]) {
        // face center: fixed
      } else if (n[0] == n[1]) {
        orbit_dir[o].push_back(Real3{1.0, 1.0, -2.0});
      } else if (n[1] == n[2]) {
        orbit_dir[o].push_back(Real3{2.0, -1.0, -1.0});
      } else {
        orbit_dir[o].push_back(Real3{1.0, 0.0, -1.0});
        orbit_dir[o].push_back(Real3{0.0, 1.0, -1.0});
      }

      if (!orbit_dir[o].empty()) {
        orbit_dof[o] = n_dof;
        n_dof += int(orbit_dir[o].size());
      }
    }
  }

  // descending sort of the integer weights; rank[a] = position of component a in the sorted
  // triple (stable for ties, whose xi are equal by symmetry)
  static Int3 SortedDesc(const Int3& n, Int3& rank)
  {
    // stable insertion sort of the three indices by descending weight
    Int3 idx = {0, 1, 2};
    for (int i = 1; i < 3; i++) {
      int j = i;
      while (j > 0 && n[idx[j - 1]] < n[idx[j]]) {
        std::swap(idx[j - 1], idx[j]);
        j--;
      }
    }

    Int3 key;
    for (int i = 0; i < 3; i++) {
      key[i] = n[idx[i]];
      rank[idx[i]] = i;
    }
    return key;
  }

  // exact identity of a site shared by several base faces: sorted (base vertex, weight) pairs
  static std::array<int, 6> SiteKey(const int* corners, const Int3& w)
  {
    std::vector<Int2> pairs;
    for (int a = 0; a < 3; a++) {
      if (w[a] > 0) {
        pairs.push_back(Int2{corners[a], w[a]});
      }
    }
    std::sort(pairs.begin(), pairs.end());

    std::array<int, 6> key;
    key.fill(-1);
    for (size_t i = 0; i < pairs.size(); i++) {
      key[2 * i] = pairs[i][0];
      key[2 * i + 1] = pairs[i][1];
    }
    return key;
  }

  int NewSite(const int bface, const Int3& w)
  {
    const int s = n_sites;
    n_sites++;
    site_bface.push_back(bface);
    site_n.push_back(w);
    nbr.push_back(std::vector<int>());
    nbr_link.push_back(std::vector<int>());
    return s;
  }

  // QfeLattice::FindLink
  int FindLink(const int a, const int b) const
  {
    for (size_t n = 0; n < nbr[a].size(); n++) {
      if (nbr[a][n] == b) {
        return nbr_link[a][n];
      }
    }
    return -1;
  }

  // QfeLattice::AddLink
  int AddLink(const int a, const int b)
  {
    const int l = int(links.size());
    links.push_back(Int2{a, b});
    nbr[a].push_back(b);
    nbr_link[a].push_back(l);
    nbr[b].push_back(a);
    nbr_link[b].push_back(l);
    return l;
  }

  // QfeLattice::AddFace (triangle): links a-b, b-c, c-a on first appearance
  void AddFace(const int a, const int b, const int c)
  {
    faces.push_back(Int3{a, b, c});
    if (FindLink(a, b) == -1) {
      AddLink(a, b);
    }
    if (FindLink(b, c) == -1) {
      AddLink(b, c);
    }
    if (FindLink(c, a) == -1) {
      AddLink(c, a);
    }
  }

  // L = 1: the base lattice itself (QfeLatticeS2::ReadBaseLattice)
  void BuildBase()
  {
    for (int v = 0; v < 12; v++) {
      int bface = -1;
      Int3 w = {0, 0, 0};
      for (int f = 0; f < 20 && bface < 0; f++) {
        for (int a = 0; a < 3; a++) {
          if (kBaseFaces[f][a] == v) {
            bface = f;
            w[a] = 1;
          }
        }
      }
      NewSite(bface, w);
    }
    for (int f = 0; f < 20; f++) {
      AddFace(kBaseFaces[f][0], kBaseFaces[f][1], kBaseFaces[f][2]);
    }
  }

  // L >= 2: QfeLatticeS2(5, L) constructor loop
  void BuildRefined()
  {
    std::map<std::array<int, 6>, int> site_of_key;
    const int k1 = L + 1;

    for (int f = 0; f < 20; f++) {
      const int* c = kBaseFaces[f];
      std::vector<std::vector<int>> xy_list(k1, std::vector<int>(k1, -1));

      // sites of this face: v = ((L-x-y) V_0 + x V_1 + y V_2) / L
      for (int xy = 0; xy <= k1 * k1; xy++) {
        const int x = xy % k1;
        const int y = xy / k1;
        if (x + y > L) {
          continue;
        }

        const Int3 w = {L - x - y, x, y};
        const std::array<int, 6> key = SiteKey(c, w);

        int s = -1;
        const auto it = site_of_key.find(key);
        if (it == site_of_key.end()) {
          s = NewSite(f, w);
          site_of_key[key] = s;
        } else {
          s = it->second;
        }
        xy_list[x][y] = s;
      }

      // faces of this face
      for (int xy = 0; xy <= k1 * k1; xy++) {
        const int x = xy % k1;
        const int y = xy / k1;
        if (x + y > L) {
          continue;
        }

        if (x + y != L) {
          AddFace(xy_list[x][y], xy_list[x][y + 1], xy_list[x + 1][y]);
        }
        if (x != 0 && y != 0) {
          AddFace(xy_list[x][y], xy_list[x][y - 1], xy_list[x - 1][y]);
        }
      }
    }

    if (n_sites != 10 * L * L + 2) {
      throw std::runtime_error("site count mismatch");
    }
  }
};

}  // namespace s2geom
