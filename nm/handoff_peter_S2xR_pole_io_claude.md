# S2xR vertex-grid fields: pole sites collide with patch-0 sites in Grid's lexicographic I/O

For: Peter Boyle. From: Nobuyuki Matsumoto (BU), 2026-12-22. Branch `feature/S2xR` at 2d821f9a (our fork,
`feature/S2xR-bench`).

## Summary

Writing and reading an icosahedral **vertex-grid** field with Grid's existing binary I/O (`BinaryIO::writeLatticeObject`
/ `readLatticeObject`, i.e. what `BinaryHmcCheckpointer` does) corrupts the field: the pole sites overwrite some
patch-0 hypercuboid sites. The file has the right size and the checksums of write and read agree, so nothing reports it.
The cause is in `unvectorizeToLexOrdArray` / `vectorizeFromLexOrdArray` (`Grid/lattice/Lattice_transfer.h`). A fix of
about 60 lines is below; it leaves every non-icosahedral grid untouched. The RNG I/O (`writeRNG` / `readRNG`) is fine.

## Symptom

Test: a random vertex-grid gauge field ($L = 8$, $N_t = 160$, 1 rank, A100), written and read back with exactly the calls of
`BinaryHmcCheckpointer` (BinarySimple(Un)Munger, IEEE64BIG):

- file size $l\text{Sites} \times 64$ B = 102,720 x 64 = 6,574,080 B (poles included, as intended);
- NERSC / SciDAC checksums of write and read identical;
- read-back field: relative difference **0.062** over all sites, **0** on the poles. $0.062^2 = 0.0039 \approx 320/102{,}720$:
  320 = 2 poles x $N_t/N_\text{simd}$ = 40 pole osites x 4 lanes.

## Cause

The vertex grid stores the poles as extra outer sites, by design: `InitPoles()` appends a south block and a north block
of `OrthogSize` osites after the `CartesianOsites()` hypercuboid osites, so `oSites()`, `lSites()` and `gSites()` include
them. `unvectorizeToLexOrdArray` and `vectorizeFromLexOrdArray` loop over all `oSites()` and compute each lane's
lexicographic slot from `oCoorFromOindex(ocoor, oidx)`. That calls `Lexicographic::CoorFromIndex`
(`Grid/util/Lexicographic.h:11`), which reduces the **last** coordinate modulo its dimension too. So for a pole osite
`oidx = CartesianOsites() + k` the patch coordinate wraps, `ocoor` equals that of hypercuboid osite `k` (patch 0), and
pole and patch-0 site get the same slot:

- write: the pole value overwrites the patch-0 site's slot; the real pole slots at the end of the array stay zero;
- read: the patch-0 site receives the pole value (the poles themselves come back right).

## Fix (in `Grid/lattice/Lattice_transfer.h`)

A helper gives a pole lane its own slot after the hypercuboid,
$$\text{slot} = V_\text{cart} + n_\text{pole} V_\text{flat} + \text{lex}_\text{flat} ,$$
with $V_\text{cart} = \prod$ `_ldimensions`, $n_\text{pole}$ = 0 (south) / 1 (north), $V_\text{flat}$ the local volume of the flat
dimensions and $\text{lex}_\text{flat}$ the lexicographic index of the lane's local flat coordinates. The flat coordinates
of a pole osite are the inverse of `PoleIdxForOcoor` (`CoorFromIndex` over the flat `_rdimensions`); flat dimensions are
those of `isFlatDimension` (all but the two sphere dimensions and the patch dimension, using
`IcosahedralLeadingFlatDimensions()`). `lSites()` already counts these slots, so the file layout is "hypercuboid exactly as
before, then the poles".

```cpp
inline int64_t IcosahedralPoleLexIndex(GridBase *grid,int64_t oidx,const Coordinate &icoor)
{
  // flat dimensions as in isFlatDimension; V_cart, V_flat
  ...
  // south block [SouthPoleOsite, +SouthPoleOsites), north block [NorthPoleOsite, +NorthPoleOsites)
  ...
  Lexicographic::CoorFromIndex(oflat,p,rflat);          // inverse of PoleIdxForOcoor
  cflat[f] = oflat[f] + rflat[f]*icoor[flatdims[f]];    // lane -> local flat coordinate
  Lexicographic::IndexFromCoor(cflat,lexflat,lflat);
  return vcart + npole*vflat + lexflat;
}
```

and in both loops:

```cpp
const bool pole = grid->isIcosahedralVertex() && (oidx >= grid->CartesianOsites());
...
if ( pole ) {
  lex = (int)IcosahedralPoleLexIndex(grid,oidx,icoor[lane]);
} else {
  // unchanged: lcoor = ocoor + rdims*icoor; IndexFromCoor(lcoor, lex, ldims)
}
```

The full diff (88 insertions, 12 deletions; the original lines are kept commented) is `git diff -- Grid/lattice/Lattice_transfer.h`
on our branch, attached as `S2xR_pole_io_fix_claude.diff`.

## Verification

Same test after the fix (job 9373000, 1 rank, A100 node scc-215; random vertex-grid gauge field, written and read
with the `BinaryHmcCheckpointer` calls; RNG check = field drawn after `writeRNG` vs after `readRNG`):

| case | rel. difference, all sites | max difference on the poles | checksums write / read | result |
|---|---|---|---|---|
| $L$ = 8, $N_t$ = 160, gauge field | 0 | 0 (pole norm 0.70) | e6b62a0d/263530df/3a8bf5ff, identical | PASS |
| $L$ = 8, RNG restore | 0 | 0 | | PASS |
| $L$ = 12, $N_t$ = 240, gauge field | 0 | 0 (pole norm 0.63) | 37a29cce/49a42d07/346bd6ca, identical | PASS |
| $L$ = 12, RNG restore | 0 | 0 | | PASS |

Before the fix the same $L$ = 8 test gave 0.062 / 0 (FAIL). The file sizes are unchanged ($l\text{Sites} \times 64$ B:
6,574,080 B at $L$ = 8, 22,149,120 B at $L$ = 12); only the order of the pole data in the file differs (checksum
a6fbe78f before, e6b62a0d after).

Not yet tested: 5D vertex-grid fields (leading s dimension, our DWF fermions) and edge-grid fields (unchanged code path).

The test is `--mode iotest` of our benchmark driver `HMC/S2xR_MobiusRHMC_bench_claude.cc` (function `IoTest`), on the
`feature/S2xR-bench` branch of our fork.

## Notes and open points

1. **Only 1 rank tested.** Runs with 2 ranks abort earlier, in `Grid/stencil/IcosahedralStencil.h`
   (`grid->ProcessorCount()==1`): the icosahedral stencil is single-process for now. For more ranks, `IOobject` builds the
   MPI-IO file view from `GlobalDimensions()` (the hypercuboid) and the pole slots would need their own place in the
   global file (e.g. after the global hypercuboid, written by the pole-owning ranks). Not needed for us yet (one GPU per
   ensemble).
2. **Reverse-lexicographic variants not touched.** `unvectorizeToRevLexOrdArray` / `vectorizeFromRevLexOrdArray` have
   the same pattern but use the old `in._grid` / `_odata` members and have no callers, so they are never instantiated.
3. **Leading flat dimensions** (5D fields with the s dimension first): the helper follows `isFlatDimension` and the
   pole-block layout of `InitPoles`, so it should hold, but only 4D vertex-grid fields were tested.
4. **Files written before the fix** from vertex-grid fields are damaged on those 320 (L = 8, $N_t$ = 160) sites and cannot
   be repaired (the pole data overwrote them). Non-icosahedral files are unaffected (their code path is unchanged).
5. **Checksums** did not catch it because write and read used the same (colliding) slots; a round-trip comparison like
   ours (all sites plus `peekPole` on both poles) would make a good regression test in `tests/IO/`.
