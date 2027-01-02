# Experimental Results — iPIC3D Rectangular Partitioning (RPP)

All measurements taken 2027-01-02 on a MacBook Air M1 (8 cores, 16 GB RAM),
local build `cmake -DUSE_HDF5=OFF -DCMAKE_BUILD_TYPE=Release`, OpenMPI (Homebrew).
Branch `image_production`. Run data lives in `runs/` (gitignored, local only);
each table below names its run directory and input deck.

**Measurement rules.** Count-based measurements only (per-cell and per-rank
particle counts, conserved quantities, field comparisons). No cross-rank
wall-clock comparisons: the M1 mixes performance/efficiency cores and 32-rank
runs use `mpirun --oversubscribe`. Wall times are reported as indicative only.
Imbalance factor **IF = max/mean per-rank particle load**.

---

## 1. Load-map instrumentation

`main/LoadMapDumper.cpp` (opt-in via `IPIC_LOADMAP_CYCLES` / `IPIC_LOADMAP_DIR`
/ `IPIC_LOADMAP_DEBUG`): per-cycle per-cell particle counts as parallel VTK
(`ParticleCount` + `Rank` cell data, per-rank `.vtr` pieces, rank-0 `.pvtr`
master), dumped after the particle mover.

- **ParaView rendering bug found and fixed**: piece `.vtr` files declared the
  global `WholeExtent` instead of their own piece extent (serial XML files must
  have `WholeExtent == Piece Extent`). Fixed in the writer; existing datasets
  patched in place (metadata only). Verified by structural QA
  (`scratchpad/loadmap_check.py`): pieces tile the global extent with no gaps or
  overlaps, coordinate arrays correct, per-cell counts sum exactly to the
  per-rank debug-log totals at every cycle.
- Particle→cell mapping uses `Grid3DCU::get_safe_cell_coordinates`, consistent
  with charge deposition and migration ownership tests.

## 2. GEM imbalance characterization

Run `runs/loadmap`, deck `inputfiles/LoadMap.inp`: 64×64×8 cells, 8 ranks
(4×2×1), 108 particles/cell (3×3×3 × 4 species), 3,538,944 particles total,
800 cycles, snapshots at 0/200/400/600/799. Indicative wall time 269 s.

| Cycle | IF (max/mean) | per-rank min–max | per-cell min–max | total particles |
|---|---|---|---|---|
| 0 | 1.0000 | 442368–442368 | 108–108 | 3,538,944 |
| 200 | 1.0013 | 441676–442947 | 52–170 | 3,538,944 |
| 400 | 1.0020 | 441720–443240 | 54–179 | 3,538,944 |
| 600 | 1.0022 | 441045–443329 | 49–204 | 3,538,944 |
| 799 | 1.0027 | 441128–443550 | 45–207 | 3,538,944 |

**Finding:** GEM is count-balanced at rank level on this grid (IF ≈ 1.00).
Per-cell counts vary up to 4.6× (45–207) but average out within ranks. The
deck loads particles uniformly per cell by design — GEM's density variation is
carried by particle charge, not count — so exact uniformity at cycle 0 is
expected, not a bug. Total particle count exactly constant (closed system).

## 3. Rank-count sensitivity (GEM)

Run `runs/loadmap-iter`, deck `inputfiles/LoadMapIter.inp`: same grid, 32 ranks
(4×4×2, `mpirun --oversubscribe`), 32 particles/cell (2×2×2 × 4 species),
1,048,576 particles, 200 cycles, snapshots 0/100/199. Indicative wall time 27 s.

| Cycle | IF | per-rank min–max |
|---|---|---|
| 0 | 1.0000 | 32768–32768 |
| 100 | 1.0051 | 32608–32936 |
| 199 | 1.0124 | 32387–33173 |

**Finding:** finer decomposition exposes more imbalance (IF 1.003 → 1.012 at
comparable cycles) — consistent with per-cell variance no longer averaging out.
Caveat: this pair is confounded (rank count, ppc, and RNG realization all
changed); a ranks-only variant is needed for a clean comparison.

**RNG realization depends on decomposition.** `Particles3D.cpp` seeds
`srand(cart_rank + 2)` per rank. Runs `runs/local-test/data` (1 rank) vs
`data4` (4 ranks), same GEM deck otherwise: total energy differs by 4.2e-4
relative at cycle 0 (0.0748325 vs 0.0748008) and 4.9e-4 at cycle 5. Consequence
(adopted as project decision): uniform cuts at fixed process grid must match
bitwise; non-uniform cuts are compared statistically.

## 4. Dipole (concentrating workload) characterization

Run `runs/loadmap-dipole`, deck `inputfiles/LoadMapDipole.inp`
(magnetosphere-like: planetary cavity + solar-wind inflow/outflow, open
boundaries): 64×64×8 cells, 8 ranks (4×2×1), 54 particles/cell
(3×3×3 × 2 species), 400 cycles, snapshots 0/100/200/300/399. Indicative wall
time ~53 s.

| Cycle | IF | per-rank min–max | zero cells (cavity) | per-cell max | total particles |
|---|---|---|---|---|---|
| 0 | 1.0718 | 191443–221184 | 1717 | 54 | 1,650,950 |
| 100 | 1.1260 | 173152–228819 | — | — | 1,625,752 |
| 200 | 1.2225 | 159468–243746 | — | — | 1,595,032 |
| 300 | 1.3298 | 148951–261399 | — | — | 1,572,597 |
| 399 | 1.4268 | 140199–281034 | 1847 | 217 | 1,575,699 |

Per-rank loads at cycle 399 (rank = ix·2 + iy): 278474, 281034, 208832,
201301, 140199, 149855, 161167, 154837 — load decreases with x (dense inflow
left, cavity mid-domain, absorbing outflow right). IF grows monotonically.
Particle total declines then rises slightly (open inflow/outflow boundaries).

## 5. RPP API verification

Implementation: `CUT_X/CUT_Y/CUT_Z` deck keys (global cell index where each new
subdomain starts; exactly `LEN-1` values, strictly increasing, in `[1, N-1]`;
absent key = legacy uniform decomposition). Boundaries unified in `Collective`;
`Grid3DCU`, load-map dumper, and pvtk output views read cut-derived extents.

| Test | Run dir / deck | Result |
|---|---|---|
| Regression: no cuts, new vs pre-change binary | `runs/regress-nocuts` vs `runs/loadmap-iter` | load maps, SimulationData, debug totals **byte-identical** |
| pvtk regression: no cuts, new vs old binary | `runs/fieldtest-nocuts` vs `runs/local-test/data4` | all 6 field files (B, E, Je, Ji × cycles 0/5) **bitwise identical** (6144 floats each) |
| Explicit uniform cuts vs no cuts | `runs/regress-uniformcuts`, `LoadMapIterUniformCuts.inp` (`CUT_X=16 32 48`, `CUT_Y=16 32 48`, `CUT_Z=4`) | **byte-identical** on every fingerprint |
| Non-uniform cuts correctness | `runs/cuts-nonuniform`, `LoadMapIterNonUniformCuts.inp` (`CUT_X=8 32 56`, widths 8/24/24/8) | pieces tile exactly; particle total conserved (1,048,576 every cycle); cycle-0 IF **exactly 1.5000** = 24/16 cell ratio; cycle-199 IF 1.5151 |
| Field output with cuts | `runs/fieldtest-cuts` (4-rank GEM deck, `CUT_X=8 32 56`) | file sizes match baseline; 0 NaN/Inf/garbage in any region; B relL2 0.0026 vs no-cuts (realization noise); conserved quantities: main columns <1e-2 rel, smallest per-species columns ≤4.6e-2 |
| Input validation | 3 invalid decks (wrong count, non-increasing, out-of-range) | all abort (exit 134) with descriptive errors from `Collective::init_boundaries` |

Note: the load-map decks have diagnostics output disabled, so their
`ConservedQuantities.txt` files are empty; the non-vacuous fingerprints there
are the load maps, SimulationData, and debug totals. The 4-rank GEM deck
produces real conserved quantities (used above).

## 6. Dipole with offline-optimized cuts — first quantitative RQ answer

Method: frozen per-cell count maps from §4 → (x,y) marginal → exhaustive search
over global cut lines (4×2 process grid) minimizing IF
(`scratchpad/opt_cuts.py`). **Predictor validated exactly**: applying uniform
cuts to the frozen maps reproduces every measured baseline IF of §4 to all
four decimals.

Two cut sets, both run live (8 ranks, 400 cycles, snapshots 0/100/200/300/399;
QA passed on both — exact tiling, totals match debug logs):

- **Cuts A** — `inputfiles/LoadMapDipoleCuts399.inp`: `CUT_X = 11 23 44`,
  `CUT_Y = 31` (optimized on the cycle-399 map). Run `runs/dipole-cuts399`.
- **Cuts B** — `inputfiles/LoadMapDipoleCuts200.inp`: `CUT_X = 13 27 47`,
  `CUT_Y = 32` (optimized on the cycle-200 map). Run `runs/dipole-cuts200`.

Measured IF (predicted IF in parentheses):

| Cycle | Baseline | Cuts A | Cuts B |
|---|---|---|---|
| 0 | 1.0718 | 1.3805 (1.3805) | 1.1388 (1.1388) |
| 100 | 1.1260 | 1.3205 (1.3208) | 1.1071 (1.1072) |
| 200 | 1.2225 | 1.2133 (1.2107) | 1.0257 (1.0270) |
| 300 | 1.3298 | 1.1044 (1.1030) | 1.0651 (1.0673) |
| 399 | 1.4268 | **1.0400** (1.0409) | 1.1459 (1.1483) |

**Findings:**
- At fixed process count (8) and fixed resolution, offline-computed rectangular
  cuts reduce IF from **1.4268 → 1.0400** at cycle 399 (excess imbalance cut
  ~10×), or keep IF ≤ 1.146 across the whole run (Cuts B).
- The offline predictor matches live measurement **exactly at cycle 0**
  (deterministic initial state: sub-lattice positions, position-based cavity)
  and within ~0.003 at later cycles — the frozen-map prediction transfers to
  the live run almost perfectly.
- **Static cuts are snapshot-specific**: Cuts A win late (1.04) but lose early
  (1.38 vs 1.07 at cycle 0) because the load pattern migrates (inflow → cavity
  growth). Cuts B are the robust static compromise. This time-dependence
  motivates weight-derivation heuristics and, eventually, repartitioning.

## 7. Known limitations

- HDF5 output and restart paths are not cut-aware yet (local build is
  `NO_HDF5`); restart falls back to uniform decomposition with a warning.
- Non-uniform cuts give statistical equivalence only (per-rank RNG seeding,
  §3); bitwise equivalence holds for uniform cuts at fixed process grid.
- Wall-clock numbers are indicative only (oversubscription, mixed P/E cores);
  no timing-based conclusions are drawn.
- Cut optimization used particle counts as weights; cost-model weighting
  (field work vs particle work vs interface) is future work.

## Appendix: run/deck index

| Run dir | Deck | What it is |
|---|---|---|
| `runs/loadmap` | `inputfiles/LoadMap.inp` | GEM characterization, 8 ranks, 800 cycles |
| `runs/loadmap-iter` | `inputfiles/LoadMapIter.inp` | GEM, 32 ranks oversubscribed, reduced ppc, 200 cycles (pre-RPP-change binary) |
| `runs/loadmap-dipole` | `inputfiles/LoadMapDipole.inp` | Dipole characterization, 8 ranks, 400 cycles |
| `runs/local-test` | `gem_local.inp`, `gem4ranks.inp` | 1-rank vs 4-rank GEM (RNG realization evidence); `data4` = old-binary pvtk reference |
| `runs/regress-nocuts` | `LoadMapIter.inp` | RPP regression, no cuts, new binary |
| `runs/regress-uniformcuts` | `LoadMapIterUniformCuts.inp` | explicit uniform cuts equivalence |
| `runs/cuts-nonuniform` | `LoadMapIterNonUniformCuts.inp` | non-uniform cuts correctness (GEM) |
| `runs/fieldtest-nocuts`, `runs/fieldtest-cuts` | `gem.inp` (4-rank GEM ± `CUT_X=8 32 56`) | pvtk field output regression and cuts field sanity |
| `runs/dipole-cuts399`, `runs/dipole-cuts200` | `LoadMapDipoleCuts399.inp`, `LoadMapDipoleCuts200.inp` | dipole with offline-optimized cuts |
