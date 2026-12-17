// s2xr_gen.cc
//
// Usage:
//   s2xr_gen <L> <naive | optK | triples file> <out dir> <gsqR> <atbare> <raw | rescaled_a | rescaled_b> <abar | a> [--qed3txt]
//
// Builds the level-L S^2 geometry (s2geom.h), maps it to Grid's icosahedral mesh (grid_ico.h),
// computes the S^2 x R coupling coefficients (s2xr_coeffs.h) and writes them to
// <out dir>/s2xr_coeffs_gsqR<gsqR>_L<L>_atbare<atbare>_<geometry>_<norm>_<spacing>.h5 (s2xr_h5.h),
// in the layout of DWF's exporter. Never overwrites an existing file. --qed3txt also writes the
// qed3 text files and the orbit file to <out dir>/qed3_<geometry>/.
// Exit status: 0 ok, 1 usage / error, 2 a check failed (no h5 written), 3 optK acute test failed.

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "s2geom.h"
#include "grid_ico.h"
#include "s2xr_coeffs.h"
#include "s2xr_h5.h"


int main(int argc, char* argv[])
{
  if (argc < 8) {
    fprintf(stderr, "usage: %s <L> <naive | optK | triples file> <out dir> <gsqR> <atbare> "
                    "<raw | rescaled_a | rescaled_b> <abar | a> [--qed3txt]\n", argv[0]);
    return 1;
  }

  const int L = atoi(argv[1]);
  const std::string placement = argv[2];
  const std::string out_dir = argv[3];
  const std::string norm = argv[6];
  const bool qed3txt = (argc >= 9 && std::string(argv[8]) == "--qed3txt");

  s2geom::S2xRParams par;
  par.gsqR = atof(argv[4]);
  par.atbare = atof(argv[5]);
  par.spacing = argv[7];
  par.rescaled_version = 0;
  if (norm == "raw") {
    par.normalisation = "raw";
  } else if (norm == "rescaled_a") {
    par.normalisation = "rescaled";
    par.rescaled_version = 'a';
  } else if (norm == "rescaled_b") {
    par.normalisation = "rescaled";
    par.rescaled_version = 'b';
  } else {
    fprintf(stderr, "normalisation must be raw, rescaled_a or rescaled_b\n");
    return 1;
  }

  if (placement == "naive" || placement == "optK") {
    par.geometry = placement;
  } else {
    par.geometry = "file";
  }

  const auto t0 = std::chrono::steady_clock::now();

  s2geom::S2Geometry geom(L);
  if (placement == "optK") {
    const s2geom::S2Geometry::OptResult res = geom.OptimizeEqualArea(100, false);
    printf("optK: status %d iterations %d rel_spread %.10e -> %.10e max_angle %.6f deg\n",
           res.status,
           res.iterations,
           res.rel_spread_init,
           res.rel_spread_final,
           res.max_angle_deg);
    if (res.status == 3) {
      fprintf(stderr, "optK acute test failed; nothing written\n");
      return 3;
    }
  } else if (placement != "naive") {
    geom.ReadTriples(placement);
  }

  const auto t1 = std::chrono::steady_clock::now();

  int n_fail = 0;
  const s2geom::S2xRCoeffs c = s2geom::BuildS2xRCoeffs(geom, par, n_fail);

  const auto t2 = std::chrono::steady_clock::now();

  if (n_fail != 0) {
    fprintf(stderr, "%d checks failed; no h5 written\n", n_fail);
    return 2;
  }

  std::filesystem::create_directories(out_dir);
  const std::string path = out_dir + "/" + s2geom::S2xRFileName(L, par);
  s2geom::WriteS2xRH5(path, c, par);

  if (qed3txt) {
    const std::string txt_dir = out_dir + "/qed3_" + par.geometry;
    geom.WriteQed3Primal(txt_dir);
    geom.WriteQed3Dual(txt_dir);
    geom.WriteQed3AlphaOmega(txt_dir);
    geom.WriteTriples(txt_dir + "/triples_n" + std::to_string(L) + ".dat");
  }

  const auto t3 = std::chrono::steady_clock::now();

  printf("wrote %s\n", path.c_str());
  printf("L %d a_s %.15e place %.3f s coeffs %.3f s write %.3f s\n",
         L,
         c.a_s,
         std::chrono::duration<double>(t1 - t0).count(),
         std::chrono::duration<double>(t2 - t1).count(),
         std::chrono::duration<double>(t3 - t2).count());

  return 0;
}
