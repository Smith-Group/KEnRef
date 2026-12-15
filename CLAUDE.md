# KEnRef — project conventions

C++ (Eigen) port of the R `ke` package for kinetic ensemble refinement. Core numerical code lives
in `src/core/KEnRef.cpp` with declarations in `include_core/core/` (`KEnRef.h`, `IoUtils.h`,
`NamedMatrix.h`). The GROMACS/PLUMED interface is built separately (`BUILD_KENREF_GMX`).

## Project layout (three projects)
KEnRef is consumed by two MD engines, so changes to the core's public API ripple into both:
- **kenref_core** — the numerical library (`src/core/`, `include_core/core/`). Holds each energy model's
  compute/backprop: PLATEAUS (`coord_array_to_g_energy`), SIGMA (`coord_array_to_sigma_energy`), RELAX
  (`coord_array_to_relax_energy`). Each model is one self-registering `EnergyModel` subclass
  (`SigmaModel`/`PlateausModel`/`RelaxModel`) in the `ModelRegistry`.
- **kenref_gmx** — GROMACS integration: `KEnRefForceProvider` (`src/gmxinterface/`, `BUILD_KENREF_GMX`,
  build dir `cmake-build-*-gmx-2025.4`).
- **plumed_kenref** — the PLUMED fork at **`/home/amr/git/plumed2`** (separate git repo) with `KEnRefBias`.

The model-abstraction restructure is DONE: all three consumers (the offline tools, the GROMACS force
provider, and PLUMED `KEnRefBias`) select the model by NAME via `ModelRegistry` and run it through the
shared `KEnRefDriver`/`buildModelIndexing` — no per-model enum or switch. **SIGMA + PLATEAUS + RELAX are
all wired** in every consumer; adding a model = one `EnergyModel` subclass + one CMake list entry, no
consumer edit.

## Build & test
- Build dir: `cmake-build-debug` (ninja). Core lib target `kenref_core`; test exe target
  `Google_tests_kenref_core_exe` (gtests live in `google_tests/`, fixtures in `res/google_tests/`).
- Build the tests: `ninja -C cmake-build-debug Google_tests_kenref_core_exe`
- Run one test: `cd cmake-build-debug/google_tests && ./Google_tests_kenref_core_exe --gtest_filter="..."`
- The `TestCoordArrayToSigmaEnergyFD` finite-difference test is slow (~200s); exclude it with
  `--gtest_filter="-KEnRefTestSuite.TestCoordArrayToSigmaEnergyFD"` for quick runs, but run it before
  claiming a numerical kernel is correct.
- Scalar type is `KEnRef_Real_t`, set by the `KENREF_DOUBLE` compile option (double by default).
- SIMD width comes from the `ACCEL` cmake option's `-march` (default `AVX2_256`; also `AVX_512`,
  `AVX_256`).
- Eigen is pinned (`KENREF_EIGEN_GIT_TAG` in `cmake/Dependencies.cmake`, 5.0.1), because its alignment is part
  of libkenref_core's ABI. **Review the pin every six months**: `.github/workflows/eigen-release-check.yml`
  (master) opens an issue on 1 January and 1 July when Eigen has a newer release. Moving the pin also means
  re-measuring the per-width reference energies, updating the archive SHA-256, and adding the new archive to a
  `deps/eigen-<ver>` mirror release on this repository.

## Numerical correctness: validate against R
Every numerical function is a faithful port of an R `ke` reference and must be validated against
R-generated ground truth (energy/gradient/intermediate values), not just self-consistency. The R
package is at `/home/amr/PycharmProjects/ke` (load with `pkgload::load_all(...)`, not `library(ke)`).
The `port-ke-function` skill documents the full porting + fixture-generation + test workflow. Do not
optimize or refactor a kernel in a way that breaks the bit-for-bit match with R.

**But R ground truth cannot catch a derivation error R shares.** It catches a PORT error. If the R
reference omits a term from an analytical gradient, the port omits the same term, the two agree to the
last digit, and both are wrong — agreement mistaken for correctness again. Finite differences of the
total energy are the independent check, because they see every dependence the energy actually has.
There are FD gradient tests for all three models: `TestCoordArrayToSigmaEnergyFD`,
`TestCoordArrayToGEnergyFD`, `TestCoordArrayToRelaxEnergyFD`. Keep ≥ 2 members in any of them — with
one member every cross-replica derivative term vanishes identically and the test goes blind to the
whole class of error it exists to detect.

**Measured 2026-10-07.** SIGMA and PLATEAUS agree with FD to ~1e-8 relative, including the
cross-replica term through the group-averaged interaction tensor (so KEnRef does *not* have the bug
PLUMED fixed in #1462). RELAX agrees to 2e-9 for **isotropic** rotational diffusion and disagrees by
**3.5%** for anisotropic — because `coord_array_to_relax_energy` back-propagates
`a_int → g_matrix → d_array → r_array → coords` and never through `a_overall`, the overall-tumbling
amplitudes, which `dxyz_dunit_to_overall_modes` computes from the coordinates and which has no
gradient parameter at all. R omits the identical term (`ke.R` calls `r_array_to_d_array(..., unit =
TRUE)` for the unit tensors without passing `gradient`).

Why it has stayed invisible: for isotropic D the single overall mode is `mean_m(Σ of all five squared
tensor components)`, a rotational **invariant** — measured to move by 6.7e-16 under a rigid rotation —
so the omitted derivative is identically zero and omitting it is *exact*. The anisotropic branches
instead pick out individual components, which move by 0.56 under the same rotation. The committed
fixture and `RelaxModel`'s built-in defaults are isotropic (`Dx=Dy=Dz=2.5e8`), so the defect is
unreachable by default — but `RATES_FILE` lets a user supply anisotropic `Dx/Dy/Dz` and **nothing
checks for it**, so that user silently gets incomplete forces. `RelaxOverallModesCoordinateDependence`
pins the mechanism; the anisotropic leg of the FD test pins the discrepancy as a range so it cannot
drift unnoticed in either direction. NOT FIXED — fixing it means deriving the missing term and
re-validating against R.

## Periodic boundaries: the restrained molecule must be WHOLE
KEnRef restrains a *whole* molecule — the Kabsch superposition and the pair distances are global and
have **no cutoff**. A molecule split across a periodic boundary therefore does not fail; it quietly
returns a different energy and different forces. This is the project's characteristic failure mode and
it was live until 2026-08: every serial run against the committed GB3 sets was refining a torn protein
(`res/PBC-BROKEN.md` has the measurements).

- **The GROMACS engine repairs it** from the topology's bond connectivity (`KEnRefMoleculeGraph`,
  a BFS spanning tree; bonds are ~0.1 nm so the periodic image is never ambiguous). It runs
  unconditionally and is a **bitwise no-op** on already-whole input — so it must stay that way; any
  change that perturbs whole input is a bug. `KENREF_NO_MAKEWHOLE=1` turns the repair off, so the same
  binary can be run twice — once repairing, once not — to see exactly what the repair changed, and to
  reproduce pre-2026-08 numbers.
- **No distance-only heuristic works.** Both were implemented and measured, and both broke
  already-whole structures. "Nearest image to my predecessor" fails because the restrained selections
  are *sparse*: the guide list holds selected C-alphas, so two entries that are adjacent **in the list**
  can be far apart **in the molecule** — entries 5 and 6 are atoms 116 and 233, 117 atoms apart — and the
  rule then re-images atoms that were correctly placed. "Nearest image to a shared anchor" fails because
  GB3 reaches marginally further from its centroid (2.171 nm) than half its shortest box vector
  (2.165 nm), past which the nearest image is simply the wrong one. Connectivity is not optional.
- **On the PLUMED side the repair is now OURS, as of plumed/plumed2#1515.** `KEnRefBias` builds a
  Euclidean minimum spanning tree over the requested atoms at setup, from the reference structure, and
  `makeRequestedAtomsWhole` walks it parents-before-children placing every atom at the image nearest
  its parent. #1515 (merged 2026-10-19, PLUMED `1e03000ea`) calls it from `getLocalModelX()` and
  switches `getGuideAtomsX`/`fillSubAtomsX` to the repaired `wholePositions_` buffer. **It had zero
  call sites until then** (measured 2026-10-13 at 1dccb2d) — defined in our half of the module,
  `src/plumedinterface/KEnRefBias_setup.cpp`, while every per-step reader lived in PLUMED's half,
  `src/kenref/KEnRefBias.cpp`, and read `getPositions()` directly. That is why PLUMED inputs used to
  need `MOLINFO STRUCTURE=<whole reference> WHOLE` + `WHOLEMOLECULES ENTITY0=…` above the `KENREF`
  line, and why both gates generated them; they are gone now, deliberately, because PLUMED's own
  make-whole would mask ours. Measured through our repair on the re-pinned lab install (2026-10-25):
  3.65155e-05 on the torn GB3 fixture, matching GROMACS to the last digit, and a no-op on whole
  ubiquitin (7.18869e-08 unchanged).
  **The version is not visible in any version string** — both kernels define the symbol; only the call
  count differs. Check the binary, not `plumed info`: `nm -D libplumedKernel.so` for the symbol, then
  `objdump -d --no-show-raw-insn | grep -cE '(call|jmp).*<sym>'` — 0 before #1515, 1 after (measured
  both ways: the deployed 684c3c255 kernel gives 0, `main.1e03000ea` gives 1). `rt_validate_plumed.sh`
  does exactly this and REFUSES on an older kernel rather than falling back to MOLINFO, because a
  fallback would silently go back to testing PLUMED's repair instead of ours.
  The setup log line `KEnRef periodic repair: spanning tree over N requested atoms` is printed when the
  tree is BUILT, so it is **not** evidence that any repair ran — it was read that way once, which is
  how this survived a whole staging tier.
- **Either way the reference is load-bearing, and for PLUMED's repair too.** A reference that is itself
  split has no near neighbour for its wrapped fragment, so a tree built from it reaches across the box
  to link that fragment and every frame is then walked through the bad edge. `makeRequestedAtomsWhole`
  carries a guard for exactly this — it refuses at the first step if the longest tree edge is not less
  than half the smallest box width, and the thresholds are right (longest edge 2.73 Å from the repaired
  reference against 31.49 Å from the broken one, either side of a 30.61 Å half-box). Since #1515 that
  guard is **reachable, and measured firing**: the PLUMED gate's case C is refused by it at an edge of
  31.491270 Å. Reaching it is itself the proof that the repair ran, because the guard lives *inside*
  `makeRequestedAtomsWhole`. PLUMED has the same weakness, in `WHOLEMOLECULES`: with
  MOLINFO it walks a tree over the *reference* too, and when the reference is
  broken the same way as the frames the fragment is linked by an edge shorter than half the box, so
  minimum-image leaves it in place (measured: 29.17 Å against a 30.61 Å half-box) — in fact it can leave
  the set *worse* than no repair at all (span 67.7628 against 64.6615). Reported as plumed/plumed2#1492
  and fixed by #1494, both closed 2026-10-31: PLUMED now **warns** where we refuse, checking each chain
  of the reference in file order against the minimum image of the CRYST1 box and naming the atoms.
  **Mind which action you mean.** `ActionAtomistic::makeWhole()` — what `CENTER`, `RMSD`, `GYRATION`,
  `FIT_TO_TEMPLATE`, `SAXS` and others call — is a *different* path, and with `MOLINFO ... WHOLE` it did
  nothing at all until #1538 (merged 2026-10-31), so those actions silently computed on split molecules
  (#1496). The 29.17 Å measurement above is `WHOLEMOLECULES`, not `makeWhole()`.
  Our own guard catches it; `KEnRefDriver`'s split check remains the backstop under it.
- **`KEnRefDriver` still refuses as the backstop** (`enablePeriodicSplitCheck`, enabled by both
  engines): repair first, refuse second. It tests for a **tear**, not a size — per lattice direction it
  compares the extent as delivered against the smallest extent any choice of images could give (1 minus
  the largest *cyclic* gap in fractional coordinates). These are equal exactly for a whole set, and
  differ only when the largest gap is an interior void. The earlier version compared each atom's
  distance from the centroid against half the smallest box vector, which is a test of SIZE and aborted
  whole GB3 at ~step 120 of a 500-step run (21.657 vs a 21.6561 Å half-box).
- **The reference files are now whole.** `GB3_27_10us.pdb` was split — 12 LYS10/THR11 side-chain atoms —
  and was repaired 2026-08-23; the original is preserved beside it as `GB3_27_10us_PBC-BROKEN.pdb` in
  all five sets. Its *guide* atoms happened to be whole, which is the only reason the fit ever survived.
  Check any new reference the same way.

**Testing rule:** never validate on the broken fixture alone. Every test contrasts
`md-00_PBC-BROKEN.tpr` against a known-whole system (ubiquitin: `res/10nsstart+fitting/t000.00.tpr`).
Agreement between two computations sharing one broken input looks exactly like correctness — which is
how this survived engine-vs-engine, byte-identity and R-ground-truth checks for so long.

**The two runtime gates** do exactly that, one per engine, both self-contained on committed fixtures:
`./rt_validate.sh` (GROMACS: repaired → 3.65155e-05, ubiquitin → 7.18869e-08, `KENREF_NO_MAKEWHOLE=1`
→ refuses) and `PLUMED=<plumed> ./rt_validate_plumed.sh` (the same two energies through PLUMED, plus a
broken *reference* → refuses). The energies matching across the two scripts is the engine-agreement
check. **The PLUMED gate needs PLUMED ≥ `1e03000ea`** (#1515) and refuses anything older by inspecting
the kernel, as above. The requirement is the call added by #1515, which landed on PLUMED master on
2026-10-19. **2.11 is the first PLUMED release to carry the kenref module at all** — #1436 merged to
master 2026-09-09, after v2.10 was branched — so every 2.11 build has the repair and no 2.10.x build has
the module. Still check the kernel rather than a release number: the symbol is present either way, and
only the call count differs.

**Tolerances: one comparison is relative, everything else is exact.** The energies quoted in this file
are the AVX_512 values. Each gate holds a per-SIMD-width table (GB3 3.65155e-05 / 3.6515e-05 /
3.65161e-05 for AVX_512 / AVX2_256 / AVX_256; ubiquitin 7.18869e-08 at every width) and picks the row
from the binary's path, or from `ACCEL`. The repaired-GB3 SIGMA step-0 energy is a near-zero residual,
so its last printed digit moves with the hardware: two identical CI runners gave 3.6515e-05 and
3.65151e-05, 2.7e-06 apart relative. It is therefore compared against the table within a relative
`KN_GB3_RTOL=1e-05` (3.65e-10 absolute) in `rt_validate.sh`, `rt_validate_plumed.sh`, `dd_validate.sh`
and `smoke_test_installs.sh`. Everything else stays exact: ubiquitin, PLUMED against GROMACS on the same
frame, and the domain-decomposed cells among themselves. There is one more place the tolerance applies.
In `dd_validate.sh` on AVX_256, the GB3 serial energy sits 2.7e-06 relative from every DD rank count,
while np=2 and np=4 agree with each other exactly. So np=2 is compared with np=1 within the same
tolerance, and np=4 and np=4/`-npme 1` are compared with np=2 exactly. The tolerance still rejects what
it has to: the torn protein (0.00125246, 33 relative away; `rt_validate.sh` case D requires that
rejection on every run) and a wrong AVX width's table entry (the nearest is ~1.4e-05 away). It does NOT
separate REFERENCE (the conda-forge build, 3.65157e-05) from AVX_512 (3.65155e-05): they are 5.5e-06
apart, so for that pair only the path or `ACCEL=` picks the row. The margin over
the observed spread is only ~3.7x, and it was estimated from two CI samples. If a run lands beyond
1e-05, collect more samples before changing anything, and do not widen past ~1.4e-05 without a new check
that the gate still catches a broken build.

Two things about the PLUMED gate, both learned the hard way. **It covers OUR make-whole, not PLUMED's**
— since #1515 it carries no `MOLINFO`/`WHOLEMOLECULES` at all, because those would mask what is under
test. Mind the history, because it is the same trap twice: as committed before 2026-10-13 the gate also
carried no such lines, but back then the call did not ship, so it passed only against a local PLUMED
build holding an unshipped patch — from committed sources it could not pass, and the first install
built from committed sources alone turned it red. A gate whose green lives outside the repository is
the `KENREF_DD_FAULT` trap again. It lives outside again now, in a sense — the pin, not a patch — which
is why the kernel check refuses loudly instead of degrading to MOLINFO. And **case C asserts which
message refused**, because a crash and a refusal both abort `plumed driver` with rc=134: it requires
either our guard's text (`cannot be used to repair periodic images` — which since #1515 is the expected
refusal, and reaching it proves the repair ran) or the split-check backstop's (`the 'sub' atoms are
SPLIT`), and reports anything else as a crash. The
earlier version matched `ERROR in input to action KENREF`, which a missing exp-data folder also prints,
so a setup failure passed as "REFUSED as required" — verified by injecting one.

**The PLUMED gate cannot be run at 500 steps, because it runs no MD at all.** It emits frame 0 with
`-nsteps 0` and feeds that single frame to `plumed driver`. (An earlier version of this file said to
"run the PLUMED one at 500 steps too, not 10"; there is no step count to raise.) `rt_validate.sh` does
run MD — 2 steps by default, so `NSTEPS=500 ./rt_validate.sh` is the long GROMACS run — and the long
PLUMED run is `smoke_test_installs.sh`, which drives `mdrun -plumed` for 500 steps. That is where the
~step-120 class of failure shows, invisible below ~120, so a long run on each engine means those two.

**Feed `plumed driver` a `.trr`, never a `.gro`.** GRO carries 0.001 nm. On these fixtures the step-0
SIGMA energy is a near-zero residual, and that rounding alone moves 3.65155e-05 to 3.4e-03 — a factor
of 90, with nothing actually wrong. `rt_validate_plumed.sh` emits the frame by running the tpr for zero
steps for this reason.

## Domain decomposition (GROMACS)
Supported **when the topology is available**, which is how the coordinates get repaired; refused
otherwise. "Topology" here means GROMACS's in-memory `gmx_mtop_t`, which it builds from the **tpr** —
no separate `.top` is needed at run time, and it is therefore present in any normal run. KEnRef gets it
by subscribing to the simulation-setup notification *itself* from its own `mdrun.cpp`, because GROMACS
2025 does not deliver notifications to externally added modules (2026 does, so there the module is
asked twice and ignores the repeat — `testSubscribeOnce.cpp`); so "topology unavailable" in practice means
that subscription has regressed, not that the user did anything wrong. PLUMED is different: it receives
positions and the box, never a topology, which is why it repairs from the reference structure instead
(and refuses when that reference is itself unusable). `KENREF_DD_SELFCHECK=1` verifies the property the parallel design rests on — that every row
of a gathered set is written by exactly one rank. It was proven to actually FIRE, once, by fault
injection — but **that hook was never committed**: it lived only as a working-tree edit carrying the
comment *"Remove before committing"*, which is exactly why. The check that stays true:

```
git log -S KENREF_DD_FAULT --all -- '*.cpp' '*.h'   # empty: never in any compiled source
git log -S KENREF_DD_SELFCHECK --all               # non-empty: the positive control
```

Scope it to source. Unscoped, the only hit is *this file* — the paragraph you are reading, added
2026-09-09 — which reads as if the hook were still there.

**The property is now covered by a deterministic test.** `kenref::verifyExactlyOneWriter`
(`gmxinterface/KEnRefOwnership.h`) holds the pure decision — owner-count vector in,
`{unowned, contested, firstBad}` out — and `google_tests/testOwnershipCheck.cpp` drives it with
hand-built vectors **and against the pre-extraction loop over randomly generated ones**, including the
never-committed hook's two fault modes reproduced verbatim (`counts[0] += 1`, and
`counts[size()-1] = 0`), so the replacement covers what the original demonstration covered rather than
merely resembling it. The MPI reduction above it is left to `dd_validate.sh`'s real 1/2/4-rank runs.
The hook's text was recovered 2026-09-09 and is quoted in that header's comment, so the demonstration
no longer depends on a session transcript.

Until then, do not cite the self-check as evidence without saying that the demonstration behind it has to
be re-applied by hand. And the scratch `run_fault.sh` is worse than stale — it still sets
`KENREF_DD_FAULT`, which is silently ignored against an unpatched tree, so the run succeeds and it prints
"(NO self-check failure reported!)". That reads as the self-check being broken when the self-check is
fine; anyone re-deriving this from that script reaches the opposite of the truth.
Verified rank-count independent: 1, 2, 4 and `-npme 1` give bit-identical step-0 energies on AVX_512 and
AVX2_256, and the DD rank counts agree exactly with each other at every width. *(Corrected 2026-10-26: on
AVX_256 the GB3 serial energy differs from the DD ones by 2.7e-06 relative; see "Tolerances" above.)*
Note `mpi_comm_mygroup` excludes PME-only ranks, so the reductions never involve them.

## Hot-kernel / OpenMP conventions
KEnRef kernels run inside MD refinement (per step, over many atom pairs × models), so inner kernels
in `KEnRef.cpp` are hot. Optimize them — but only after a correct, R-validated baseline exists.

- **`numOmpThreads` parameter**: every kernel takes `int numOmpThreads`, forwarded to
  `num_threads(...)`. `0` means **"use all available threads"** — NEVER treat `0` as serial.
- **Determinism**: prefer deterministic paths (BLAS-style GEMM/GEMV reformulations of accumulator
  loops; OpenMP parallelism over *free* axes with disjoint output writes). Atomic/reduction
  accumulation is ULP-nondeterministic — if a kernel uses it, document that bitwise-reproducible
  output requires `numOmpThreads=1` / `OMP_NUM_THREADS=1`.
- **Performance idioms** (reference kernel: `a_matrix_to_relax`): hoist loop-invariants; cache-block
  on the ColMajor-contiguous (pairs/rows) axis (e.g. 128-row blocks); size-gate parallelism with an
  env-configurable threshold (e.g. `KENREF_RELAX_PARALLEL_THRESHOLD`, default 256) so small inputs
  stay serial; write Eigen array expressions rather than scalar loops or hardcoded intrinsics.
- **OpenMP race-safety**: no `#pragma omp atomic` on an Eigen row (use per-scalar atomics); no
  structured-binding capture inside omp regions (use `std::get<>`); never
  `reduction(+:<dynamic-size Eigen>)` (the private copy default-constructs empty → crash; use
  thread-local + `critical`, sized with `Matrix::Zero(r,c)`); parallelize free axes, not the
  reduction axis.
- After optimizing, re-run the R-ground-truth test at **both** full threads and `OMP_NUM_THREADS=1`;
  passing serial + failing threaded ⇒ a race.

## Git
- **`master` is the development trunk** — new work lands there. Release branches are cut from it and stay
  quiet: `release/1.x` (tags `v1.0.0`, `v1.1.0`) and `release/2.x` (tag `v2.0.0`). The branches are
  named for the MAJOR line, not one version, because each accumulates minor releases.
- **Fixes flow forward, never backward** (PLUMED's model, which this mirrors): a fix goes on the *oldest*
  release branch it applies to, then is merged up the ladder, so nothing on an older branch is ever missing
  from a newer one. New features go straight to `master`.
  ```
  release/1.x  ──►  release/2.x  ──►  master
  ```
  Invariant, checkable any time: `git merge-base --is-ancestor release/1.x release/2.x` and
  `... release/2.x master` must both hold.
- Tags live on the release branches. Install directory names in the deployment tree come from
  `git describe --tags --always`, so an untagged commit deploys as `2.0.0-7-gabc123456` rather than `2.0.0`
  — which is how you tell a release apart from a snapshot.
- Commit/push only when asked.
