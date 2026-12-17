// s2xr_coeffs.h
//
// S^2 x R coupling coefficients in Grid's (site, leg) layout, from an S2Geometry. Eigen only.
// Same datasets, formulas and checks as DWF's exporter export_s2xr_coeffs_claude.cc
// (qed3 worktree dwf-check, commit 29d7974; build_grid_data / write_set), with the geometry quantities of
// S2Geometry::ProductionGeometry instead of the production text files.
//
// Physics conventions (exporter header; free paper Boyle, Brower, Fleming, Katz, Matsumoto, Misra,
// arXiv:2510.03085, Sec. IV): Omega_{x->y} = cos(omega/2) - sin(omega/2) g1 g2, hop
// -kappa/2 (1 - e.gamma) U Omega with e.gamma = cos(alpha) g1 + sin(alpha) g2, Wilson r = 1,
// site diagonal h_x sum_legs kappa + kappa_t (+ M).
//   kappa_l = 2 A_l / (a_s ell_l),  kappa_t = A_x / (a_s a_t),  mass_weight = A_x / a_s,
//   beta_triangle = a_t / (A_f g^2 R),  beta_rectangle = (2 / a_t) A_l / ell_l^2 / (g^2 R),
//   rescaled: v_x = A_x / mean A_x, kappa -> kappa / sqrt(v_x v_y), kappa_t, mass_weight -> / v_x,
//   h = 1/2 (raw, rescaled b) or (1/2) sum kappa_raw / v_x / sum kappa_new (rescaled a).
// Lengths and areas in units of R. Plan: s2ising/s2geom_standalone_impl_plan_claude.md, chunk 6c.

#pragma once

#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "s2geom.h"
#include "grid_ico.h"

namespace s2geom {

struct S2xRParams {
  double gsqR;                 // g^2 R
  double atbare;               // a_t / R
  std::string normalisation;   // "raw" or "rescaled"
  char rescaled_version;       // 'a' or 'b' (rescaled only)
  std::string spacing;         // "abar" (a_s = mean link length) or "a" (a_s = R / L)
  std::string geometry;        // label, e.g. "naive", "optK"
};

struct S2xRCoeffs {
  int L;
  int n;        // 10 L^2 + 2
  int n_cart;   // 10 L^2
  double a_s;
  std::vector<std::array<int, 4>> vertex;        // x, y, patch (-1 south, -2 north pole), s2geom site
  std::vector<std::array<double, 3>> position;
  std::vector<std::array<double, 6>> kappa;
  std::vector<std::array<double, 6>> alpha;
  std::vector<std::array<double, 6>> omega;
  std::vector<double> kappa_t;
  std::vector<double> h;
  std::vector<double> mass_weight;
  std::vector<std::array<double, 2>> beta_triangle;
  std::vector<std::array<double, 3>> beta_rectangle;
};


// representative in (-pi, pi]
static double Wrap2Pi(double x)
{
  const double pi = std::acos(-1.0);
  x = std::fmod(x, 2.0 * pi);
  if (x > pi) {
    x -= 2.0 * pi;
  }
  if (x <= -pi) {
    x += 2.0 * pi;
  }
  return x;
}


// representative in (-2 pi, 2 pi]
static double Wrap4Pi(double x)
{
  const double pi = std::acos(-1.0);
  x = std::fmod(x, 4.0 * pi);
  if (x > 2.0 * pi) {
    x -= 4.0 * pi;
  }
  if (x <= -2.0 * pi) {
    x += 4.0 * pi;
  }
  return x;
}


static void ReportCheck(int& n_fail, const int L, const char* name, const bool ok, const double value, const double bound)
{
  printf("L=%d  %-58s %s  (value %.3e, bound %.1e)\n", L, name, ok ? "PASS" : "FAIL", value, bound);
  if (!ok) {
    n_fail++;
  }
}


// %.6f, as in the exporter's file names
static std::string Fmt6(const double x)
{
  char buf[64];
  snprintf(buf, sizeof(buf), "%.6f", x);
  return std::string(buf);
}


// exporter file-name pattern
static std::string S2xRFileName(const int L, const S2xRParams& par)
{
  return "s2xr_coeffs_gsqR" + Fmt6(par.gsqR) + "_L" + std::to_string(L) + "_atbare" + Fmt6(par.atbare)
         + "_" + par.geometry + "_" + par.normalisation + "_" + par.spacing + ".h5";
}


// Builds all coefficients; n_fail counts failed checks (exporter C2 tests + area sums)
static S2xRCoeffs BuildS2xRCoeffs(const S2Geometry& geom, const S2xRParams& par, int& n_fail)
{
  const double pi = std::acos(-1.0);
  const double tol = 1.0e-8;
  const int L = geom.L;

  if (par.normalisation != "raw" && par.normalisation != "rescaled") {
    throw std::runtime_error("normalisation must be raw or rescaled");
  }
  if (par.normalisation == "rescaled" && par.rescaled_version != 'a' && par.rescaled_version != 'b') {
    throw std::runtime_error("rescaled_version must be a or b");
  }
  if (par.spacing != "abar" && par.spacing != "a") {
    throw std::runtime_error("spacing must be abar or a");
  }

  const S2Geometry::ProdGeometry pg = geom.ProductionGeometry();
  std::map<Int2, double> alpha_xy;
  std::map<Int2, double> omega_xy;
  geom.DirectedAlphaOmega(alpha_xy, omega_xy);

  // area sums
  double sum_face = 0.0;
  for (const double a : pg.face_area) {
    sum_face += a;
  }
  double sum_link = 0.0;
  for (const double a : pg.link_volume) {
    sum_link += a;
  }
  double sum_dual = 0.0;
  for (const double a : pg.dual_area) {
    sum_dual += a;
  }
  ReportCheck(n_fail, L, "sum of face areas = 4 pi", std::abs(sum_face - 4.0 * pi) < tol, std::abs(sum_face - 4.0 * pi), tol);
  ReportCheck(n_fail, L, "sum of link (kite) areas = 4 pi", std::abs(sum_link - 4.0 * pi) < tol, std::abs(sum_link - 4.0 * pi), tol);
  ReportCheck(n_fail, L, "sum of dual (site) areas = 4 pi", std::abs(sum_dual - 4.0 * pi) < tol, std::abs(sum_dual - 4.0 * pi), tol);

  // Grid mesh and map
  const grid::Mesh g(L);
  const std::vector<int> g2p = grid::BuildGridMap(g, geom);

  S2xRCoeffs c;
  c.L = L;
  c.n = g.n_sites;
  c.n_cart = g.n_cart;
  c.a_s = (par.spacing == "abar") ? pg.mean_ell : 1.0 / L;

  const bool rescaled = (par.normalisation == "rescaled");
  std::vector<double> v(c.n, 1.0);
  if (rescaled) {
    for (int s = 0; s < c.n; s++) {
      v[s] = pg.dual_area[g2p[s]] / pg.mean_dual_area;
    }
  }

  // vertex map and positions
  c.vertex.resize(c.n);
  c.position.resize(c.n);
  for (int s = 0; s < c.n; s++) {
    std::array<int, 4> vx;
    if (s == g.south_pole) {
      vx[0] = -1;
      vx[1] = -1;
      vx[2] = -1;
    } else if (s == g.north_pole) {
      vx[0] = -1;
      vx[1] = -1;
      vx[2] = -2;
    } else {
      const grid::Coor cc = g.coor(s);
      vx[0] = cc[0];
      vx[1] = cc[1];
      vx[2] = cc[2];
    }
    vx[3] = g2p[s];
    c.vertex[s] = vx;
    for (int i = 0; i < 3; i++) {
      c.position[s][i] = geom.r[g2p[s]][i];
    }
  }

  // fermion coefficients per leg
  const std::array<double, 6> zero6 = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  c.kappa.assign(c.n, zero6);
  c.alpha.assign(c.n, zero6);
  c.omega.assign(c.n, zero6);
  c.kappa_t.resize(c.n);
  c.h.resize(c.n);
  c.mass_weight.resize(c.n);
  std::vector<std::array<double, 6>> kvol_over_ell(c.n, zero6);

  for (int s = 0; s < c.n; s++) {
    const int x = g2p[s];
    double sum_k_raw = 0.0;
    double sum_k_new = 0.0;

    for (int k = 0; k < grid::NLegs; k++) {
      const int t = g.nbr[s][k];
      if (t == grid::NoSite) {
        continue;
      }
      const int y = g2p[t];
      const int il = pg.link_of.at(Int2{x, y});

      kvol_over_ell[s][k] = pg.link_volume[il] / pg.ell[il];
      const double k_raw = 2.0 * kvol_over_ell[s][k] / c.a_s;
      const double k_new = k_raw / std::sqrt(v[s] * v[t]);

      c.kappa[s][k] = k_new;
      c.alpha[s][k] = alpha_xy.at(Int2{x, y});
      c.omega[s][k] = omega_xy.at(Int2{x, y});
      sum_k_raw += k_raw;
      sum_k_new += k_new;
    }

    const double ax = pg.dual_area[x];
    c.kappa_t[s] = ax / (c.a_s * par.atbare) / v[s];
    c.mass_weight[s] = ax / c.a_s / v[s];
    c.h[s] = 0.5;
    if (rescaled && par.rescaled_version == 'a') {
      c.h[s] = 0.5 * sum_k_raw / v[s] / sum_k_new;
    }
  }

  // exporter C2 tests 1, 3, 4 in Grid leg order
  double max_sym = 0.0;
  double max_rev = 0.0;
  double max_tet = 0.0;
  for (int s = 0; s < c.n; s++) {
    for (int k = 0; k < grid::NLegs; k++) {
      const int t = g.nbr[s][k];
      if (t == grid::NoSite) {
        continue;
      }
      const int kr = g.reverse_leg(s, t);
      max_sym = std::max(max_sym, std::abs(kvol_over_ell[s][k] - kvol_over_ell[t][kr]));
      max_rev = std::max(max_rev, std::abs(c.omega[t][kr] + c.omega[s][k]));
      max_tet = std::max(max_tet, std::abs(Wrap2Pi(c.alpha[t][kr] + pi + c.omega[s][k] - c.alpha[s][k])));
    }
  }
  ReportCheck(n_fail, L, "C2 test 1: kappa symmetric over reverse legs", max_sym < 1.0e-14, max_sym, 1.0e-14);
  ReportCheck(n_fail, L, "C2 test 3: omega_yx = -omega_xy (exact, cut included)", max_rev < 1.0e-14, max_rev, 1.0e-14);
  ReportCheck(n_fail, L, "C2 test 4: alpha_yx + pi + omega_xy = alpha_xy mod 2pi", max_tet < tol, max_tet, tol);

  // gauge weights; exporter C2 test 5 (spinor holonomy per Grid triangle)
  std::map<Int3, int> face_index;
  for (int f = 0; f < int(geom.faces.size()); f++) {
    Int3 key = geom.faces[f];
    std::sort(key.begin(), key.end());
    face_index[key] = f;
  }

  c.beta_triangle.resize(c.n_cart);
  c.beta_rectangle.resize(c.n_cart);
  double sum_theta = 0.0;
  long n_theta_out = 0;
  const double theta_max = 1.5 * 4.0 * pi / double(geom.faces.size());

  for (int z = 0; z < c.n_cart; z++) {
    for (int k = 0; k < 2; k++) {
      const std::array<int, 3> tri = g.triangle_ccw(z, k);
      Int3 key = {g2p[tri[0]], g2p[tri[1]], g2p[tri[2]]};
      Int3 sorted = key;
      std::sort(sorted.begin(), sorted.end());
      const int f = face_index.at(sorted);

      c.beta_triangle[z][k] = par.atbare / (pg.face_area[f] * par.gsqR);

      double sum_omega = 0.0;
      for (int i = 0; i < 3; i++) {
        sum_omega += omega_xy.at(Int2{key[i], key[(i + 1) % 3]});
      }
      const double theta = -Wrap4Pi(sum_omega);
      sum_theta += theta;
      if (!(theta > 0.0 && theta < theta_max)) {
        n_theta_out++;
      }
    }

    const int legs[3] = {grid::Xp, grid::Yp, grid::Dp};
    for (int j = 0; j < 3; j++) {
      const int t = g.nbr[z][legs[j]];
      const int il = pg.link_of.at(Int2{g2p[z], g2p[t]});
      c.beta_rectangle[z][j] = 2.0 / par.atbare * pg.link_volume[il] / (pg.ell[il] * pg.ell[il]) / par.gsqR;
    }
  }
  ReportCheck(n_fail, L, "C2 test 5: theta = -sum omega (ccw, mod 4pi) in (0, 1.5*4pi/N_f)", n_theta_out == 0, double(n_theta_out), 0.0);
  ReportCheck(n_fail, L, "C2 test 5: sum over triangles of theta = 4 pi", std::abs(sum_theta - 4.0 * pi) < tol, std::abs(sum_theta - 4.0 * pi), tol);

  return c;
}

}  // namespace s2geom
