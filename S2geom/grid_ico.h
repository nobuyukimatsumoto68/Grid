// grid_ico.h
//
// Grid's icosahedral vertex mesh (one S^2 slice) and the map Grid site -> s2geom (qed3) site.
//
// Mesh: verbatim from DWF's grid_ico_connectivity_claude.h (qed3 worktree dwf-check), itself a 1:1
// port of Grid branch feature/S2xR (P. Boyle) Grid/stencil/IcosahedralStencil.h @ c6e88d9a
// (GetNbrFor* rules, pole legs of NearestNeighbourStencil, leg order Xp Yp Dp Xm Ym Dm) and
// Grid/cartesian/CartesianCrossIcosahedron.h (10 patches, south = 0..4, north = 5..9).
// Site numbering here: Cartesian (x, y, patch) -> x + L (y + L patch), south pole 10 L^2, north pole
// 10 L^2 + 1; pole legs 0..4 = hemi-patch, leg 5 missing.
// Inside a Grid build this connectivity can be taken from IcosahedralStencil instead.
//
// Map: BuildGridMap, the method of DWF's grid_qed3_map_claude.h build_map (rotation-system
// propagation, both meshes counterclockwise seen from outside; seed: Grid south pole -> degree-5
// site with the lowest z, its leg 0 -> that site's lowest-index neighbour), applied to an
// S2Geometry directly.

#pragma once

#include <array>
#include <cassert>
#include <map>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#include "s2geom.h"

namespace s2geom {
namespace grid {

const int IcosahedralPatches = 10;
const int HemiPatches = IcosahedralPatches / 2;
const int NorthernHemisphere = HemiPatches;
const int SouthernHemisphere = 0;
const int NLegs = 6;
const int NoSite = -1;

enum Leg { Xp = 0, Yp = 1, Dp = 2, Xm = 3, Ym = 4, Dm = 5 };

using Coor = std::array<int, 3>; // (x, y, patch)

inline int periAdd(int A, int inc, int L) {
  return (A + inc + L) % L;
}

struct Mesh {
  int L;
  int n_cart;
  int south_pole;
  int north_pole;
  int n_sites;
  std::vector<std::array<int, NLegs>> nbr; // nbr[site][leg], NoSite if missing

  explicit Mesh(const int L_)
    : L(L_)
    , n_cart(IcosahedralPatches * L_ * L_)
    , south_pole(IcosahedralPatches * L_ * L_)
    , north_pole(IcosahedralPatches * L_ * L_ + 1)
    , n_sites(IcosahedralPatches * L_ * L_ + 2)
  {
    build();
  }

  int index(const Coor& c) const {
    return c[0] + L * (c[1] + L * c[2]);
  }

  Coor coor(const int site) const {
    assert(site >= 0 && site < n_cart);
    Coor c;
    c[0] = site % L;
    c[1] = (site / L) % L;
    c[2] = site / (L * L);
    return c;
  }

  bool is_pole(const int site) const {
    return site == south_pole || site == north_pole;
  }

  // ---- ported neighbour rules (vertex mesh). isPole as in Grid: the neighbour is the pole of this hemisphere. ----

  void GetNbrForPlusX(const Coor& c, Coor& n, int& isPole) const {
    const int patch = c[2];
    const int north = patch / HemiPatches;
    const int south = 1 - north;
    const int HemiPatch = patch % HemiPatches;
    n = c;
    isPole = 0;
    if (c[0] < (L - 1)) {
      n[0] = c[0] + 1;
      return;
    }
    if (north) {
      n[0] = 0;
      n[2] = periAdd(HemiPatch, +1, HemiPatches) + SouthernHemisphere;
      return;
    }
    if (south) {
      if (c[1] == 0) {
        isPole = 1;
        return;
      }
      n[1] = 0;
      n[0] = L - c[1];
      n[2] = periAdd(HemiPatch, +1, HemiPatches) + SouthernHemisphere;
      return;
    }
    assert(0);
  }

  void GetNbrForPlusY(const Coor& c, Coor& n, int& isPole) const {
    const int patch = c[2];
    const int north = patch / HemiPatches;
    const int south = 1 - north;
    const int HemiPatch = patch % HemiPatches;
    n = c;
    isPole = 0;
    if (c[1] < (L - 1)) {
      n[1] = c[1] + 1;
      return;
    }
    if (south) {
      n[1] = 0;
      n[2] = HemiPatch + NorthernHemisphere;
      return;
    }
    if (north) {
      if (c[0] == 0) {
        isPole = 1;
        return;
      }
      n[0] = 0;
      n[1] = L - c[0];
      n[2] = periAdd(HemiPatch, +1, HemiPatches) + NorthernHemisphere;
      return;
    }
    assert(0);
  }

  void GetNbrForMinusX(const Coor& c, Coor& n) const {
    const int patch = c[2];
    const int north = patch / HemiPatches;
    const int south = 1 - north;
    const int HemiPatch = patch % HemiPatches;
    n = c;
    if (c[0] > 0) {
      n[0] = c[0] - 1;
      return;
    }
    if (south) {
      n[0] = L - 1;
      n[2] = periAdd(HemiPatch, -1, HemiPatches) + NorthernHemisphere;
      return;
    }
    if (north) {
      n[0] = L - 1 - c[1];
      n[1] = L - 1;
      n[2] = periAdd(HemiPatch, -1, HemiPatches) + NorthernHemisphere;
      return;
    }
    assert(0);
  }

  void GetNbrForMinusY(const Coor& c, Coor& n) const {
    const int patch = c[2];
    const int north = patch / HemiPatches;
    const int south = 1 - north;
    const int HemiPatch = patch % HemiPatches;
    n = c;
    if (c[1] > 0) {
      n[1] = c[1] - 1;
      return;
    }
    if (north) {
      n[1] = L - 1;
      n[2] = HemiPatch + SouthernHemisphere;
      return;
    }
    if (south) {
      n[1] = L - 1 - c[0];
      n[0] = L - 1;
      n[2] = periAdd(HemiPatch, -1, HemiPatches) + SouthernHemisphere;
      return;
    }
    assert(0);
  }

  void GetNbrForMinusDiagonal(const Coor& c, Coor& n, int& missingLink) const {
    const int patch = c[2];
    const int north = patch / HemiPatches;
    const int south = 1 - north;
    const int HemiPatch = patch % HemiPatches;
    n = c;
    missingLink = 0;
    if (c[0] == 0 && c[1] == 0) {
      missingLink = 1;
      return;
    }
    if ((c[0] > 0) && (c[1] > 0)) {
      n[0] = c[0] - 1;
      n[1] = c[1] - 1;
      return;
    }
    if (north) {
      if (c[0] == 0) {
        n[2] = periAdd(HemiPatch, -1, HemiPatches) + NorthernHemisphere;
        n[0] = L - c[1];
        n[1] = L - 1;
        return;
      }
      assert((c[0] > 0) && (c[1] == 0));
      n[2] = HemiPatch + SouthernHemisphere;
      n[0] = c[0] - 1;
      n[1] = L - 1;
      return;
    }
    if (south) {
      if (c[1] == 0) {
        n[2] = periAdd(HemiPatch, -1, HemiPatches) + SouthernHemisphere;
        n[0] = L - 1;
        n[1] = L - c[0];
        return;
      }
      assert((c[0] == 0) && (c[1] > 0));
      n[2] = periAdd(HemiPatch, -1, HemiPatches) + NorthernHemisphere;
      n[0] = L - 1;
      n[1] = c[1] - 1;
      return;
    }
    assert(0);
  }

  void GetNbrForPlusDiagonal(const Coor& c, Coor& n) const {
    const int patch = c[2];
    const int north = patch / HemiPatches;
    const int south = 1 - north;
    const int HemiPatch = patch % HemiPatches;
    n = c;
    if ((c[0] < L - 1) && (c[1] < L - 1)) {
      n[0] = c[0] + 1;
      n[1] = c[1] + 1;
      return;
    }
    if (north) {
      if (c[1] == (L - 1)) {
        n[2] = periAdd(HemiPatch, +1, HemiPatches) + NorthernHemisphere;
        n[0] = 0;
        n[1] = (L - 1) - c[0];
        return;
      }
      assert(c[0] == (L - 1) && c[1] < (L - 1));
      n[2] = periAdd(HemiPatch, +1, HemiPatches) + SouthernHemisphere;
      n[0] = 0;
      n[1] = c[1] + 1;
      return;
    }
    if (south) {
      if (c[0] == (L - 1)) {
        n[2] = periAdd(HemiPatch, +1, HemiPatches) + SouthernHemisphere;
        n[0] = (L - 1) - c[1];
        n[1] = 0;
        return;
      }
      assert((c[1] == L - 1) && (c[0] < (L - 1)));
      n[2] = HemiPatch + NorthernHemisphere;
      n[0] = c[0] + 1;
      n[1] = 0;
      return;
    }
    assert(0);
  }

  // ---- assemble the vertex-mesh neighbour table ----

  void build() {
    nbr.assign(n_sites, std::array<int, NLegs>{NoSite, NoSite, NoSite, NoSite, NoSite, NoSite});

    for (int site = 0; site < n_cart; site++) {
      const Coor c = coor(site);
      const int north = c[2] / HemiPatches;
      Coor n;
      int isPole = 0;
      int missing = 0;

      GetNbrForPlusX(c, n, isPole);
      if (isPole) {
        assert(!north);
        nbr[site][Xp] = south_pole;
      }
      else {
        nbr[site][Xp] = index(n);
      }

      GetNbrForPlusY(c, n, isPole);
      if (isPole) {
        assert(north);
        nbr[site][Yp] = north_pole;
      }
      else {
        nbr[site][Yp] = index(n);
      }

      GetNbrForPlusDiagonal(c, n);
      nbr[site][Dp] = index(n);

      GetNbrForMinusX(c, n);
      nbr[site][Xm] = index(n);

      GetNbrForMinusY(c, n);
      nbr[site][Ym] = index(n);

      GetNbrForMinusDiagonal(c, n, missing);
      if (!missing) {
        nbr[site][Dm] = index(n);
      }
    }

    // pole legs (IcosahedralStencil.h:819-920): leg = hemi-patch index, leg 5 missing
    for (int h = 0; h < HemiPatches; h++) {
      Coor cs;
      cs[0] = L - 1;
      cs[1] = 0;
      cs[2] = h + SouthernHemisphere;
      nbr[south_pole][h] = index(cs);

      Coor cn;
      cn[0] = 0;
      cn[1] = L - 1;
      cn[2] = h + NorthernHemisphere;
      nbr[north_pole][h] = index(cn);
    }
  }

  int degree(const int site) const {
    int d = 0;
    for (int k = 0; k < NLegs; k++) {
      if (nbr[site][k] != NoSite) {
        d++;
      }
    }
    return d;
  }

  // leg of site y that points back to x; NoSite if none
  int reverse_leg(const int x, const int y) const {
    int found = NoSite;
    for (int k = 0; k < NLegs; k++) {
      if (nbr[y][k] == x) {
        assert(found == NoSite);
        found = k;
      }
    }
    return found;
  }

  // Grid's two forward triangles at Cartesian site z (Test_icosahedron.cc ForwardTriangles):
  //   k = 0: z -> z+x -> z+x+y  (counterclockwise in the patch net, NM figure comm_pattern_v3.pdf)
  //   k = 1: z -> z+y -> z+x+y  (clockwise in the patch net)
  // Returned in the patch-net counterclockwise order for both k.
  std::array<int, 3> triangle_ccw(const int z, const int k) const {
    std::array<int, 3> t;
    t[0] = z;
    if (k == 0) {
      t[1] = nbr[z][Xp];
      t[2] = nbr[z][Dp];
    }
    else {
      t[1] = nbr[z][Dp];
      t[2] = nbr[z][Yp];
    }
    return t;
  }
};

} // namespace grid
} // namespace s2geom

// ---------------------------------------------------------------------------------------------
// Grid site -> s2geom site (method of DWF grid_qed3_map_claude.h build_map)
// ---------------------------------------------------------------------------------------------

namespace s2geom {
namespace grid {

using Edge = std::pair<int, int>;

// counterclockwise rotation system of Grid's mesh from its forward triangles
static std::map<Edge, int> GridNext(const Mesh& g)
{
  std::map<Edge, int> nx;
  for (int z = 0; z < g.n_cart; z++) {
    for (int k = 0; k < 2; k++) {
      const std::array<int, 3> t = g.triangle_ccw(z, k);
      nx[std::make_pair(t[0], t[1])] = t[2];
      nx[std::make_pair(t[1], t[2])] = t[0];
      nx[std::make_pair(t[2], t[0])] = t[1];
    }
  }
  return nx;
}

// counterclockwise rotation system of the s2geom mesh: faces oriented so that
// (r1 - r0) x (r2 - r0) . (r0 + r1 + r2) > 0 (seen from outside)
static std::map<Edge, int> GeomNext(const S2Geometry& geom)
{
  std::map<Edge, int> nx;
  for (const Int3& t : geom.faces) {
    int a = t[0];
    int b = t[1];
    int c = t[2];
    const Vec3& r0 = geom.r[a];
    const Vec3& r1 = geom.r[b];
    const Vec3& r2 = geom.r[c];
    if ((r1 - r0).cross(r2 - r0).dot(r0 + r1 + r2) < 0.0) {
      std::swap(b, c);
    }
    nx[std::make_pair(a, b)] = c;
    nx[std::make_pair(b, c)] = a;
    nx[std::make_pair(c, a)] = b;
  }
  return nx;
}

// g2p[grid site] = s2geom site; throws on any inconsistency (the map is then bijective and
// orientation preserving)
static std::vector<int> BuildGridMap(const Mesh& g, const S2Geometry& geom)
{
  const int n = g.n_sites;
  if (geom.n_sites != n) {
    throw std::runtime_error("BuildGridMap: site count mismatch");
  }

  const std::map<Edge, int> gnext = GridNext(g);
  const std::map<Edge, int> pnext = GeomNext(geom);

  // Grid south pole -> degree-5 site with the lowest z (ties: lowest index)
  int p_seed = -1;
  for (int i = 0; i < n; i++) {
    if (geom.nbr[i].size() != 5) {
      continue;
    }
    if (p_seed < 0 || geom.r[i][2] < geom.r[p_seed][2]) {
      p_seed = i;
    }
  }
  if (p_seed < 0) {
    throw std::runtime_error("BuildGridMap: no degree-5 site");
  }
  int q_seed = geom.nbr[p_seed][0];
  for (const int q : geom.nbr[p_seed]) {
    if (q < q_seed) {
      q_seed = q;
    }
  }

  std::vector<int> g2p(n, -1);
  std::vector<int> p2g(n, -1);
  g2p[g.south_pole] = p_seed;
  p2g[p_seed] = g.south_pole;
  const int g_seed_nbr = g.nbr[g.south_pole][0];
  g2p[g_seed_nbr] = q_seed;
  p2g[q_seed] = g_seed_nbr;

  // mapped directed edges (a, b): walk around a counterclockwise starting at b
  std::queue<Edge> todo;
  todo.push(std::make_pair(g.south_pole, g_seed_nbr));
  todo.push(std::make_pair(g_seed_nbr, g.south_pole));
  std::map<Edge, bool> done;

  while (!todo.empty()) {
    const Edge e = todo.front();
    todo.pop();
    if (done.count(e)) {
      continue;
    }
    done[e] = true;

    const int a = e.first;
    int b = e.second;
    const int deg = g.degree(a);
    for (int step = 0; step < deg; step++) {
      const int c = gnext.at(std::make_pair(a, b));
      const int pc = pnext.at(std::make_pair(g2p[a], g2p[b]));
      if (g2p[c] == -1) {
        if (p2g[pc] != -1) {
          throw std::runtime_error("BuildGridMap: not injective");
        }
        g2p[c] = pc;
        p2g[pc] = c;
        todo.push(std::make_pair(c, a));
      } else if (g2p[c] != pc) {
        throw std::runtime_error("BuildGridMap: inconsistent rotation systems");
      }
      b = c;
    }
  }

  for (int i = 0; i < n; i++) {
    if (g2p[i] < 0) {
      throw std::runtime_error("BuildGridMap: unmapped site");
    }
  }
  return g2p;
}

} // namespace grid
} // namespace s2geom
