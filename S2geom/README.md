# S2geom: S^2 geometry and S^2 x R coupling generator

A standalone generator, for any refinement level $L$, of:
- the refined-icosahedron discretization of $S^2$: $N = 10L^2+2$ sites, $20L^2$ triangles, $I_h$
  symmetric;
- the derived geometry: dual lattice, areas, link angles $\alpha$, spin connection $\omega$;
- the $S^2\times\mathbb{R}$ coupling file that Grid (`feature/S2xR`) reads, in Grid's (site, leg)
  layout.

Dependencies: Eigen for the headers; the HDF5 C library for `s2xr_h5.h` / `s2xr_gen` only. C++17.
It needs no data files, no qfe/newQFE, no GSL and no Grid.

## Files

| file | content |
|---|---|
| `s2geom.h` | `s2geom::S2Geometry(L)`: mesh in the qed3/newQFE numbering; vertex placement per $I_h$ orbit (`naive`, `optK` via `OptimizeEqualArea()`, or an orbit file); dual sites/links/faces; areas; $\alpha$, $\omega$; qed3 text-file writers |
| `grid_ico.h` | Grid's icosahedral vertex mesh (neighbour rules of `IcosahedralStencil.h`) and `BuildGridMap` (Grid site -> `S2Geometry` site) |
| `s2xr_coeffs.h` | `BuildS2xRCoeffs`: kappa, alpha, omega, kappa_t, h, mass_weight, beta_triangle, beta_rectangle in Grid order, plus consistency checks |
| `s2xr_h5.h` | `WriteS2xRH5`: the HDF5 coupling file (never overwrites) |
| `s2xr_gen.cc` | driver: coupling h5 (optionally also the qed3 text files) |
| `s2geom_gen.cc` | driver: qed3 text files only |
| `tests/` | `run_regression.sh` and the 8 production reference files (`reference_h5/`) |

## Build and run

```
make EIGEN_INC=<eigen3 include dir> HDF5_DIR=<hdf5 prefix>
make test EIGEN_INC=... HDF5_DIR=...

./s2xr_gen <L> <naive | optK | orbit file> <out dir> <gsqR> <atbare> <raw | rescaled_a | rescaled_b> <abar | a> [--qed3txt]
./s2geom_gen <L> <naive | optK | orbit file> <out dir> [fdcheck]
```

- `gsqR` $= g^2R$ and `atbare` $= a_t/R$.
- `abar` sets $a_s$ = the mean link length; `a` sets $a_s = R/L$.
- Output file: `s2xr_coeffs_gsqR<gsqR>_L<L>_atbare<atbare>_<geometry>_<norm>_<spacing>.h5`.
- Orbit file: one line per orbit, `n0 n1 n2 xi0 xi1 xi2`. Here $n_0\ge n_1\ge n_2$ is the integer
  barycentric triple (sum $L$) and $\xi$ are the barycentric coordinates in the same order.

## Geometry

- **Placement.** Each site is $\hat r = \mathrm{normalize}(\sum_a \xi_a V_a)$ on its icosahedron face,
  with one $\xi$ per $I_h$ orbit, which makes the mesh exactly $I_h$ symmetric.
  - `naive`: $\xi = n/L$, i.e. flat subdivision projected radially.
  - `optK`: minimizes the variance of the intrinsic (spherical-triangle) areas. Gauss-Newton with
    an analytic Jacobian, a sparse LDLT solve and Armijo backtracking; any spherical angle
    $\ge 90^\circ$ aborts. The optimum is the same from every start tested. The relative area spread
    is $\approx 0.186/L$ (naive: 0.133), and the largest angle is $72^\circ$ (at the 12 corners).
- **Numbering.** Sites, faces, links and neighbour order reproduce newQFE `QfeLatticeS2(5, L)`, so
  the qed3 files are byte-identical in connectivity.
- **Dual sites.** Projected flat circumcenters.
- **Lengths and areas.** Lengths use $\mathrm{atan2}(|x\times y|, x\cdot y)$; areas use the
  van Oosterom-Strackee solid angle. Both are better conditioned than the production
  acos/L'Huilier; the relative difference is about 1e-12 at L=64.
- **$\alpha$ and $\omega$.** In the frame $R_y(1/L)$ of qed3 `simp.cc`, with
  $\omega_{xy} = \mathrm{wrap}_{(-\pi,\pi]}(\alpha_{xy}-\alpha_{yx}-\pi) - 2\pi\,[\text{cut at } \phi_0=\pi/48]$.

## Couplings (`s2xr_coeffs.h`)

$$
\kappa_\ell = \frac{2A_\ell}{a_s\,\ell_\ell},\quad
\kappa_t = \frac{A_x}{a_s a_t},\quad
m_w = \frac{A_x}{a_s},\quad
\beta_\triangle = \frac{a_t}{A_f\, g^2R},\quad
\beta_\square = \frac{2}{a_t}\,\frac{A_\ell}{\ell_\ell^2\, g^2R}
$$

- $A_\ell$ is the link (kite) area, $A_x$ the site (dual) area, $A_f$ the face area and
  $\ell_\ell$ the link length, in units of $R$.
- `rescaled`: $v_x = A_x/\overline{A_x}$, $\kappa\to\kappa/\sqrt{v_xv_y}$, $\kappa_t$ and
  $m_w\to/v_x$.
- $h$: $h=\tfrac12$ for `raw` and version b; for version a,
  $h=\tfrac12\sum\kappa_\text{raw}/v_x/\sum\kappa_\text{new}$.
- Conventions: $\Omega_{x\to y}=\cos(\omega/2)-\sin(\omega/2)\gamma_1\gamma_2$; the hop is
  $-\tfrac{\kappa}{2}(1-e\cdot\gamma)U\Omega$ with $e\cdot\gamma=\cos\alpha\,\gamma_1+\sin\alpha\,\gamma_2$.
  The h5 attributes `convention` and `formulas` record these.
- h5 layout:
  - rows in Grid vertex order: $x + L(y + L\,\text{patch})$, then the south and north poles;
  - legs Xp Yp Dp Xm Ym Dm (poles: legs 0-4 = hemi-patch, leg 5 missing);
  - datasets `map/{vertex,position}`, `fermion/{kappa,alpha,omega,kappa_t,h,mass_weight}`,
    `gauge/{beta_triangle,beta_rectangle}`;
  - attributes `L`, `gsqR`, `atbare`, `a_s`, `geometry`, `normalisation`, `rescaled_version`,
    `spacing`.

## Validation (2026-12-17)

- **Production coupling files:** `make test` regenerates the 8 production reference files (naive
  L=2,4). `map/vertex` is identical and every dataset agrees within 1e-11.
- **qed3 geometry files** (checked during development): connectivity byte-identical to qed3
  `get_geometry` for L=1..64 (naive and optK). Positions and dual sites agree to 6e-16, and
  $\alpha$, $\omega$ to 4e-14. The `simp.cc` deficit check passes up to L=256.
- **Timing:** L=256 optK coupling file in about 19 s on one core.

## Sources

- Refinement and numbering: E. S. Owen, newQFE `QfeLatticeS2` (base icosahedron
  `grp/lattice/o3q5.dat`).
- qed3 geometry/connection: N. Matsumoto, qed3 `geometry/{get_geometry,simp,dual}.cc`.
- Orbit parametrization: R. Misra, `IsingS2/src/S2_refine.cc`.
- Grid mesh: P. Boyle, Grid `feature/S2xR` `IcosahedralStencil.h` @ c6e88d9a.
- Grid map and coupling layout: the qed3 exporter `export_s2xr_coeffs_claude.cc` @ 29d7974.
- Physics conventions: Boyle, Brower, Fleming, Katz, Matsumoto, Misra, arXiv:2510.03085, Sec. IV.
- Solid angle: A. van Oosterom, J. Strackee, IEEE Trans. Biomed. Eng. BME-30 (1983) 125.
- Line search: L. Armijo, Pacific J. Math. 16 (1966) 1.
