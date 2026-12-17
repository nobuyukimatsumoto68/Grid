// s2geom_gen.cc
//
// Usage: s2geom_gen <L> <naive | optK | triples file> <out dir> [fdcheck]
//
// Builds the level-L refined icosahedron (qed3/newQFE numbering) with the requested I_h orbit
// placement and writes the qed3 geometry files (primal + dual + dualtriangleareas + alpha/omega) plus the orbit
// file triples_n<L>.dat.
//   naive  : xi = integer barycentric triple / L
//   optK   : equal spherical-area optimum (S2Geometry::OptimizeEqualArea, from naive)
//   <file> : orbit file "n0 n1 n2 xi0 xi1 xi2"
// See s2geom.h and s2ising/s2geom_standalone_impl_plan_claude.md.

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "s2geom.h"


int main(int argc, char* argv[])
{
  if (argc < 4) {
    fprintf(stderr, "usage: %s <L> <naive | optK | triples file> <out dir> [fdcheck]\n", argv[0]);
    return 1;
  }

  const int L = atoi(argv[1]);
  const std::string placement = argv[2];
  const std::string out_dir = argv[3];
  const bool fdcheck = (argc >= 5 && std::string(argv[4]) == "fdcheck");

  const auto t0 = std::chrono::steady_clock::now();

  s2geom::S2Geometry geom(L);
  printf("L %d sites %d faces %zu links %zu orbits %d dofs %d placement %s\n",
         L,
         geom.n_sites,
         geom.faces.size(),
         geom.links.size(),
         geom.NumOrbits(),
         geom.n_dof,
         placement.c_str());

  if (fdcheck && geom.n_dof > 0) {
    printf("FD Jacobian check (h=1e-6) at naive: max|J_fd - J| / max|J| = %.3e\n", geom.CheckJacobianFD(1.0e-6));
  }

  int status = 0;
  if (placement == "optK") {
    const s2geom::S2Geometry::OptResult res = geom.OptimizeEqualArea(100, false);
    printf("optK: status %d iterations %d rel_spread %.10e -> %.10e max_angle %.6f deg\n",
           res.status,
           res.iterations,
           res.rel_spread_init,
           res.rel_spread_final,
           res.max_angle_deg);
    if (fdcheck && geom.n_dof > 0) {
      printf("FD Jacobian check (h=1e-6) at optK: max|J_fd - J| / max|J| = %.3e\n", geom.CheckJacobianFD(1.0e-6));
    }
    if (res.status == 3) {
      status = 3;
    }
  } else if (placement != "naive") {
    geom.ReadTriples(placement);
  }

  const auto t1 = std::chrono::steady_clock::now();

  geom.WriteQed3Primal(out_dir);
  geom.WriteQed3Dual(out_dir);
  geom.WriteQed3AlphaOmega(out_dir);
  geom.WriteTriples(out_dir + "/triples_n" + std::to_string(L) + ".dat");

  const auto t2 = std::chrono::steady_clock::now();

  printf("build+place %.3f s write %.3f s\n",
         std::chrono::duration<double>(t1 - t0).count(),
         std::chrono::duration<double>(t2 - t1).count());

  return status;
}
