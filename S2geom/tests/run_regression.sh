#!/bin/bash
set -u
# Regression of s2xr_gen against tests/reference_h5: the 8 coupling files written on 2026-12-09 by
# the production exporter (export_s2xr_coeffs_claude.cc, commit 29d7974) for naive L = 2 (gsqR = 1)
# and L = 4 (gsqR = 2), atbare = 0.2, {raw, rescaled version a} x {abar, a}.
# Pass criteria: map/vertex identical, every other dataset within absolute 1e-11 (h5diff -d), equal
# numeric attributes. Then an optK smoke test (L = 8, all internal checks must pass).
# Writes into a fresh tests/out_<timestamp>/ (s2xr_gen never overwrites a file).
# Usage: H5DIFF=/path/to/h5diff bash tests/run_regression.sh   (run from the package directory)

cd "$(dirname "$0")/.."
H5DIFF="${H5DIFF:-h5diff}"
REF=tests/reference_h5
OUT="tests/out_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$OUT"

if [ ! -x ./s2xr_gen ]; then
  echo "s2xr_gen not built (run make first)"
  exit 1
fi

DSETS="/map/position /fermion/kappa /fermion/alpha /fermion/omega /fermion/kappa_t /fermion/h /fermion/mass_weight /gauge/beta_triangle /gauge/beta_rectangle"
N_FAIL=0

for L in 2 4; do
  if [ "$L" = 2 ]; then
    G=1
  else
    G=2
  fi
  for N in raw rescaled_a; do
    if [ "$N" = raw ]; then
      TAG=raw
    else
      TAG=rescaled
    fi
    for S in abar a; do
      ./s2xr_gen "$L" naive "$OUT" "$G" 0.2 "$N" "$S" > "$OUT/naive_L${L}_${N}_${S}.out" 2>&1
      if [ $? -ne 0 ]; then
        echo "FAIL  L=$L $N $S: s2xr_gen error (see $OUT/naive_L${L}_${N}_${S}.out)"
        N_FAIL=$((N_FAIL + 1))
        continue
      fi
      F=$(ls "$OUT"/s2xr_coeffs_*_L${L}_*_naive_${TAG}_${S}.h5)
      R=$(ls "$REF"/s2xr_coeffs_*_L${L}_*_naive_${TAG}_${S}.h5)

      BAD=0
      "$H5DIFF" "$F" "$R" /map/vertex /map/vertex > /dev/null
      if [ $? -ne 0 ]; then
        BAD=$((BAD + 1))
      fi
      for D in $DSETS; do
        "$H5DIFF" -d 1e-11 "$F" "$R" "$D" "$D" > /dev/null
        if [ $? -ne 0 ]; then
          echo "  $D differs beyond 1e-11"
          BAD=$((BAD + 1))
        fi
      done

      if [ "$BAD" = 0 ]; then
        echo "PASS  L=$L $N $S"
      else
        echo "FAIL  L=$L $N $S ($BAD datasets)"
        N_FAIL=$((N_FAIL + 1))
      fi
    done
  done
done

./s2xr_gen 8 optK "$OUT" 4 0.2 raw abar > "$OUT/optK_L8.out" 2>&1
if [ $? -eq 0 ] && [ "$(grep -c FAIL "$OUT/optK_L8.out")" = 0 ]; then
  echo "PASS  optK L=8 smoke test"
else
  echo "FAIL  optK L=8 smoke test (see $OUT/optK_L8.out)"
  N_FAIL=$((N_FAIL + 1))
fi

echo "failures: $N_FAIL"
if [ "$N_FAIL" != 0 ]; then
  exit 1
fi
exit 0
