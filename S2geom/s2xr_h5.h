// s2xr_h5.h
//
// HDF5 writer for S2xRCoeffs (HDF5 C API). Layout of DWF's exporter
// (exporter bundle README_claude.md, qed3 worktree dwf-check, commit 29d7974):
//   map/vertex [n][4] int32, map/position [n][3], fermion/{kappa,alpha,omega} [n][6],
//   fermion/{kappa_t,h,mass_weight} [n], gauge/beta_triangle [10L^2][2],
//   gauge/beta_rectangle [10L^2][3] (float64); root attributes L (int32), gsqR, atbare, a_s
//   (float64), geometry, normalisation, rescaled_version (rescaled only), spacing, convention,
//   formulas, generator, created (variable-length UTF-8 strings).
// Read by DWF's S2xRCouplingFile_claude.h / S2xR_coupling_import_handoff_claude.cc.

#pragma once

#include <ctime>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include <hdf5.h>

#include "s2xr_coeffs.h"

namespace s2geom {

static void H5Check(const bool ok, const std::string& what)
{
  if (!ok) {
    throw std::runtime_error("HDF5 error: " + what);
  }
}


static void H5WriteDataset(const hid_t loc, const std::string& name, const hid_t mem_type, const void* data,
                           const int rank, const hsize_t* dims)
{
  const hid_t space = H5Screate_simple(rank, dims, nullptr);
  H5Check(space >= 0, "dataspace " + name);

  hid_t file_type = H5T_IEEE_F64LE;
  if (H5Tequal(mem_type, H5T_NATIVE_INT) > 0) {
    file_type = H5T_STD_I32LE;
  }

  const hid_t dset = H5Dcreate2(loc, name.c_str(), file_type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Check(dset >= 0, "create dataset " + name);
  H5Check(H5Dwrite(dset, mem_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0, "write dataset " + name);

  H5Dclose(dset);
  H5Sclose(space);
}


static void H5AttrInt(const hid_t loc, const std::string& name, const int value)
{
  const hid_t space = H5Screate(H5S_SCALAR);
  const hid_t attr = H5Acreate2(loc, name.c_str(), H5T_STD_I32LE, space, H5P_DEFAULT, H5P_DEFAULT);
  H5Check(attr >= 0, "attribute " + name);
  H5Check(H5Awrite(attr, H5T_NATIVE_INT, &value) >= 0, "write attribute " + name);
  H5Aclose(attr);
  H5Sclose(space);
}


static void H5AttrDouble(const hid_t loc, const std::string& name, const double value)
{
  const hid_t space = H5Screate(H5S_SCALAR);
  const hid_t attr = H5Acreate2(loc, name.c_str(), H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT);
  H5Check(attr >= 0, "attribute " + name);
  H5Check(H5Awrite(attr, H5T_NATIVE_DOUBLE, &value) >= 0, "write attribute " + name);
  H5Aclose(attr);
  H5Sclose(space);
}


// variable-length UTF-8 string
static void H5AttrString(const hid_t loc, const std::string& name, const std::string& value)
{
  const hid_t type = H5Tcopy(H5T_C_S1);
  H5Tset_size(type, H5T_VARIABLE);
  H5Tset_cset(type, H5T_CSET_UTF8);

  const hid_t space = H5Screate(H5S_SCALAR);
  const hid_t attr = H5Acreate2(loc, name.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT);
  H5Check(attr >= 0, "attribute " + name);
  const char* cstr = value.c_str();
  H5Check(H5Awrite(attr, type, &cstr) >= 0, "write attribute " + name);

  H5Aclose(attr);
  H5Sclose(space);
  H5Tclose(type);
}


// Writes one coupling file; refuses to overwrite an existing file (exporter policy)
static void WriteS2xRH5(const std::string& path, const S2xRCoeffs& c, const S2xRParams& par)
{
  if (std::filesystem::exists(path)) {
    throw std::runtime_error(path + " exists; not overwritten");
  }

  const hid_t file = H5Fcreate(path.c_str(), H5F_ACC_EXCL, H5P_DEFAULT, H5P_DEFAULT);
  H5Check(file >= 0, "create " + path);

  const hid_t g_map = H5Gcreate2(file, "map", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  const hid_t g_fermion = H5Gcreate2(file, "fermion", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  const hid_t g_gauge = H5Gcreate2(file, "gauge", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  H5Check(g_map >= 0 && g_fermion >= 0 && g_gauge >= 0, "groups");

  const hsize_t n = hsize_t(c.n);
  const hsize_t nc = hsize_t(c.n_cart);

  // std::array rows are contiguous: write the row vectors as [rows][cols]
  const hsize_t dims_vertex[2] = {n, 4};
  H5WriteDataset(g_map, "vertex", H5T_NATIVE_INT, c.vertex.data(), 2, dims_vertex);
  const hsize_t dims_pos[2] = {n, 3};
  H5WriteDataset(g_map, "position", H5T_NATIVE_DOUBLE, c.position.data(), 2, dims_pos);

  const hsize_t dims_leg[2] = {n, 6};
  H5WriteDataset(g_fermion, "kappa", H5T_NATIVE_DOUBLE, c.kappa.data(), 2, dims_leg);
  H5WriteDataset(g_fermion, "alpha", H5T_NATIVE_DOUBLE, c.alpha.data(), 2, dims_leg);
  H5WriteDataset(g_fermion, "omega", H5T_NATIVE_DOUBLE, c.omega.data(), 2, dims_leg);

  const hsize_t dims_site[1] = {n};
  H5WriteDataset(g_fermion, "kappa_t", H5T_NATIVE_DOUBLE, c.kappa_t.data(), 1, dims_site);
  H5WriteDataset(g_fermion, "h", H5T_NATIVE_DOUBLE, c.h.data(), 1, dims_site);
  H5WriteDataset(g_fermion, "mass_weight", H5T_NATIVE_DOUBLE, c.mass_weight.data(), 1, dims_site);

  const hsize_t dims_tri[2] = {nc, 2};
  H5WriteDataset(g_gauge, "beta_triangle", H5T_NATIVE_DOUBLE, c.beta_triangle.data(), 2, dims_tri);
  const hsize_t dims_rect[2] = {nc, 3};
  H5WriteDataset(g_gauge, "beta_rectangle", H5T_NATIVE_DOUBLE, c.beta_rectangle.data(), 2, dims_rect);

  H5AttrDouble(file, "gsqR", par.gsqR);
  H5AttrInt(file, "L", c.L);
  H5AttrDouble(file, "atbare", par.atbare);
  H5AttrDouble(file, "a_s", c.a_s);
  H5AttrString(file, "geometry", par.geometry);
  H5AttrString(file, "normalisation", par.normalisation);
  if (par.normalisation == "rescaled") {
    H5AttrString(file, "rescaled_version", std::string(1, par.rescaled_version));
  }
  H5AttrString(file, "spacing", par.spacing);
  H5AttrString(file, "convention",
               "production sign: Omega_{x->y} = exp(-omega/4 [g1,g2]) = cos(omega/2) - sin(omega/2) g1 g2; "
               "hop -kappa/2 (1 - e.gamma) U Omega, e.gamma = cos(alpha) g1 + sin(alpha) g2; r = 1; "
               "site diagonal = h_x sum_legs kappa + kappa_t + M; flat legs -kappa_t/2 (1 -+ g3) U; "
               "Grid legs Xp,Yp,Dp,Xm,Ym,Dm (pole: legs 0..4 = hemi-patch, leg 5 missing); omega includes the cut");
  H5AttrString(file, "formulas",
               "areas: A_l = link (kite) area, A_x = site (dual) area, A_f = face area; ell = link length; "
               "kappa = 2 A_l/(a_s ell); kappa_t = A_x/(a_s atbare); mass_weight = A_x/a_s; "
               "beta_triangle = atbare/(A_f gsqR); beta_rectangle = (2/atbare) A_l/ell^2/gsqR; lengths and areas in units of R; "
               "rescaled: v = A_x/mean(A_x), kappa -> kappa/sqrt(v_x v_y), kappa_t, mass_weight -> /v_x, "
               "h = 1/2 (version b) or (1/2) sum kappa_raw / v_x / sum kappa_new (version a); beta unchanged; "
               "s2geom: lengths atan2(|x cross y|, x.y), areas van Oosterom-Strackee");
  H5AttrString(file, "generator", "s2geom s2xr_gen (s2geom.h, grid_ico.h, s2xr_coeffs.h, s2xr_h5.h)");

  const std::time_t now = std::time(nullptr);
  char date[64];
  std::strftime(date, sizeof(date), "%Y-%m-%d %H:%M:%S", std::localtime(&now));
  H5AttrString(file, "created", date);

  H5Gclose(g_gauge);
  H5Gclose(g_fermion);
  H5Gclose(g_map);
  H5Fclose(file);
}

}  // namespace s2geom
