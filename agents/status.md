# Status, history and measured facts

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when working on tracking, `track`, closed orbit, dynamic aperture, contexts, the precompile workload, performance history, comparisons with other codes, or anything not covered by another file.
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

### Source details

- `src/closed_orbit.jl`: `find_closed_orbit` (BatchSolve Newton over `track!` with `scalar_params=true`, 
  kernels to set/subtract coordinates), `coast_check` (Jacobian row 6). Each kernel's body is an
  `@inline` function of the particle index (`_set_v!`, ...): GPU arrays (`use_KA=true`, the
  default there) launch it as a KernelAbstractions kernel, CPU arrays run it in a loop
  (`_CPUKernel`, `_cpu_launch!`; Dec 6 2026, as BeamTracking's `launch!`): 64-byte SIMD vectors
  of particles when all arrays are contiguous with one SIMD.jl scalar type (`_simd_arrays`), the
  remainder and Duals one by one. `track_spin!` does the same with `_rotate_spin!`. Why: KA 0.10
  compiles CPU kernels with POCL/GPUCompiler. On Julia 1.10 a CPU kernel in the precompile
  workload left device symbols in SciBmad's image, which Windows can't link (fixed in 0.7.1 by
  broadcasts on Windows only; upstream reproducer `~/scibmad-release/windows-lts-issue.md`), and
  in the distribution 0.9.1 build 1 every CPU kernel (`twiss`) failed to load PoCL from the build
  machine's path (KA's `const libopencl`; patched in `distribution/meta/patches`). Bitwise equal
  to the kernels (30 cases: coasting and 6D, radiation, batches of 1-37 particles, BatchParams,
  Float32, twiss with `chrom=2` and spin, DAs, `track_spin`, Metal; skipping the SIMD vectors
  breaks the 6 cases that have full ones). Copies alone (M4, 1000 particles): 1.35 vs 1.57 µs
  (KA), 0.003 vs 0.05 µs for one particle; the SIMD vectors buy 1.6x (Float64) and 3.3x
  (Float32) over a plain loop. `find_closed_orbit` unchanged within noise (tracking dominates),
  `track_spin` of 1000 particles 21.7 -> 12.3 µs, first call without the workload 6.2 -> 5.7 s.
  With the workload (Julia 1.10, fresh processes, ESR): first `find_closed_orbit` 0.55 -> 0.01 s,
  `twiss` 0.82 -> 0.30 s, `track_spin` 0.50 -> 0.00 s (the POCL compilation is gone); workload
  build 135 s and image 647 MB both, peak 13.2-14.6 GB (the spread between runs either way).
  Trap: a function that only passes `args...` or a function argument on to another call is not
  specialized on them (`_cpu_launch!` needs `f!::F`, `Vararg{Any,N}`): without it the loop
  allocated 6 KB per call and was 4-8x slower than the kernels.
- Phase trombones (maintainer, Nov 23 2026): the map is a matrix A R A⁻¹ applied around the
  closed orbit, both computed once by `phase_trombone!` (with its `rf_on`), so it is invisible to
  the closed orbit and keeps the lattice functions only while the orbit and the optics stay as
  they were. They are applied at the very end, after orbit correction (ring design chapter 14
  takes them out and puts them back). No trombone-specific code in `twiss`/`track`/etc.: a
  rebuild per call was implemented and reverted (hooks in `twiss`, `track`, `find_closed_orbit`;
  `twiss` 117 -> 177 ms on the tutorial ring); building the map lazily in a `DefExpr` of
  `MapParams` needs no hooks but runs at every preparation (3 per `twiss`, 4 per `chrom=2` or
  `value_and_jacobian`, 2 per `find_closed_orbit`), one `twiss` per trombone each, and cannot see
  the call's `rf_on`, `start`/`stop`, `initial`.
  The map computes its angles as `2*(convert(float(eltype(p)), pi)*p)` (Nov 30 2026, uncommitted
  on `match-reuse-jacobian`): `2*pi*p` is Float64 for a Float32 phase (`2*pi` is a Float64
  constant in the map's code, which `num_lower` cannot reach; an `Int` default `phi3=0` is not
  lowered either, so the defaults are `0.0`), and Metal cannot compile Float64. Equal to the old
  code for Float64 (bitwise over 10^6 phases and through the ESR's trombones), SIMD `Vec`s, TPS,
  `Dual`s; `2*(pi*p)` fails for a SIMD `Vec` (no `Irrational * Vec`). A test is still missing.
- `track`'s turn loop (Dec 14 2026) is one prepared `track!(b, chains; n_turns, before_turn)`
  call (two when `step_start > 0`: the first turn from `first_chain` by itself), so the threads of
  `use_cpu_multithreading` are started once per call (BeamTracking's `agents/kernels.md`, "Kernel
  chains and prepared tracking": chunks of a multiple of 16 Float64 (32 Float32) rows, about one
  per thread, each through all turns by one task; from about 100 particles on ESR it pays; with
  IBS and several chunks each launch threaded as before; TPS serially; on GPUs and through
  KernelAbstractions nothing changes).
  `before_turn` saves the rows of its chunk at the turn's start location and sets `slot`, the
  saved turn's slot, now one entry per particle (chunks are in different turns); the callback
  reads `slot[_first_particle(i)]` (a chunk is a multiple of the SIMD lanes); the reference time
  and beta_gamma are written with the first particle. `dynamic_aperture` tracks through `track`.
  Bitwise against the previous `track`, serial and threaded (-t 4) against serial: 20 cases (ESR
  and FODO, Float32, spin, `step_start`, `save_every`, `at`, a `BatchParam` reference; rerun
  with 301 particles, 4 chunks of 80/80/80/61 rows on 4 threads: threaded equal to serial).
  Chunks of 128 particles were tried and not kept (slower up to 1000 ESR particles on 10
  threads; BeamTracking's `agents/kernels.md`).
  Speedups (prototype of the BeamTracking design, ESR Float64, Apple M4, per turn, serial /
  threads per launch / chunks): 100 particles 7.41 / 28.5 / 2.85 ms, 10^4 699 / 147 / 73 ms;
  `track` itself: to be measured.

### Contexts (Beamlines 0.13, Nov 2026)

- `GLOBAL_CONTEXTS` is gone (it could not override a Beamline's own value: a context looked at its
  own variables first). Each `Context` has a `saved` stack: `push!(c; k=v, ...)` sets values and
  remembers the old ones (or that a variable was new), `pop!(c)` restores, `withvalues(f, c; ...)`
  restores in `finally`, also what `f` pushed and did not pop. A typed context coerces all values
  before setting any. `merge`/`copy` start with nothing saved.
- Lookup is the context's own variables, then `DEFAULT_CONTEXT`'s (converted to the context's
  type; Beamlines 0.14, maintainer). Elements not in a Beamline (and a `DefExpr` called
  without a context, `deval` without one) use `DEFAULT_CONTEXT` (maintainer's choice, instead of
  an error); BeamTracking's `track!` of a single element too. `NULL_CONTEXT` stays as the empty
  context the members of a Branch/Lattice store.
- DataStructures is no longer a Beamlines dependency. Checked: Beamlines (1,486 + 3,718),
  BeamTracking (all) and SciBmad suites; the twiss bitwise suite; the `defexpr.md` page and Beamlines'
  quickstart blocks as scripts. SciBmad, BeamTracking's src and the matching engine never used
  the stack. Julia 1.10 and 1.13.
- **Julia 1.13.3 bug:** a `while` loop inside a `finally` block segfaults when the `try` block
  throws (plain Julia: `try return f() finally while length(v) > n; pop!(v) end end` with
  `f() = error()`; also without `return`; 1.10 is fine). A function called from `finally` that
  runs the loop works: `withvalues` uses `_pop_to!`. Don't write loops in `finally` blocks.

### Comparison with other codes

ESR (SciBmad's, 6,271 elements) without radiation against Xsuite (xtrack 0.118.7) and MAD-NG (1.1.15, a native arm64 build in
`~/madng-arm64`), each converged to the same 1000-turn error with its cheapest settings (integrator
order and steps per element kind), one thread, Apple M4. Scripts, the settings that make the codes
compute the same physics (exact Hamiltonian everywhere, hard-edge fringes, MAD-NG `frngmax = 3` on
each sextupole, sub-1e-10 m drifts removed for MAD-NG's `minlen`) and the method are in
`~/scibmad-benchmarks/esr-codes/` (README). The converged codes agree to ~3e-10 (round-off floor
~3e-9 of the metric). Nov 2026, ms per turn at a 1000-turn error ≤ 1e-7 (SciBmad: quads MatrixKick
order 6 Yoshida x4, sextupoles DriftKick order 6):

| Particles | SciBmad | Xsuite | MAD-NG (best of 5 processes) |
|---|---|---|---|
| 1 | 1.31 | 1.02 | 5.58 |
| 10 | 4.92 | 7.67 | 6.89 |
| 100 | 40.3 | 77.5 | 39.1 |
| 1000 | 387 | 776 | 676 |

At 1e-5 and 1e-8 the pattern is the same (SciBmad fastest at 10 and 1000 particles, level with
MAD-NG at 100, 1.3-1.5x behind Xsuite for one particle). Rerun SciBmad's side after tracking
changes (`time_sci.jl`, `tN_sci.jl`; settings may need re-selecting with `pareto.py`).

### Status (Nov 2026)

SciBmad 0.7 (branch `v0.7.0`) works with BeamTracking 0.9 / Beamlines 0.12: `check_bl_bunch!` 
replaced (`track!(…; notify=false)`, `BTBL.resolve_reference!`), `Beamlines.R_to_beta_gamma`, 
`LineElement` → `LatElement`, callback counting from `UniversalParams` (above), explicit 
`SolenoidKick()` for the workload's solenoid elements (no default picks it from the fields any more). 
ESR `twiss` is bitwise equal to SciBmad 0.6 on BeamTracking 0.8.7; the workload's FODO differs by 
≤1e-15, from its RF cavity (order 4 instead of 2) and its straight-dipole kicker (a Sextupole kind, 
now DriftKick; the old default used the exact dipole solution: 1.3e-18 there, but strong kickers of 
Sextupole/kicker kinds are now approximated by kicks).

Tracking (BeamTracking's `test/lattices/esr.jl`, 4,891 elements; SciBmad's has 6,271 and is used
for `twiss`, `find_closed_orbit` and first calls; Julia 1.10, Apple M4, per turn): `track` (prepared) 0.50/1.3/8.0/75 ms for
1/10/100/1000 particles, 36 ms for 1000 in Float32 (`track!` per turn: 3.2 ms for one particle).

ESR, Julia 1.10, Apple silicon: `find_closed_orbit` 38 → 17 ms (BeamTracking 0.9); `twiss` 374 → 
352 ms (0.9) → 287 ms (row caches shared by the columns) → 254 ms (NNF `inv!`: `inv(A)` once, work 
buffers only for maxord > 1; bitwise); `chrom=2` case 891 → 839 → 685 ms (the `inv!` change does 
not help at order 2). Phases of `twiss` at order 1: closed orbit 18 ms, tracking the maps 50 ms, 
`push` ~120 ms (mostly `factorise`: 14 µs and ~300 allocations per row), table 56 ms. Through
`track` (Nov 2026; 267-274 -> 261-265 ms, `chrom=2` 692-720 -> 658-676 ms): closed orbit 15 ms,
tracking the identity 46 ms (3 ms of it saving the rows), maps 3 ms, composing 4 ms, `factorise`
per row 155 ms, table ~60 ms. Nov 17 2026 (profile of 233 ms): `factorise` 36% (its two
vector-field exponentials of a coasting beam 17%), tracking 23%, table 20% -> after the blocked
table 214 ms (table 11 ms); `chrom=2`: `factorise` 30%, tracking 26%, table 17%, 690 ms.

Fixed on the way (with tests): rows after the first started with the previous row's cache (with 
`base_cols=String[]` row 2 repeated row 1, 2.5% off in a FODO); `twiss(…; spin=true)` NaN for an 
exactly vertical `n0` (NNF `normal`); `twiss` failed for `DefExpr` element lengths (now evaluated 
with the Beamline's context, as in tracking); `getterm(…; as_taylor_series=true)` with all orders 0 
dropped the constant term (`TI.cycle!` started at 0 skips index 0: start at -1 to include it); 
`twiss` mutated a user-supplied `v0`; `track` printed the reference messages of `track!` on every 
turn (now `notify` only on the first); the first three `transport_map_params` of 
`phase_trombone!` are the tune changes (units of 2π, as its keywords; they were stored in 
radians), tested; parametric (TPS) element lengths are supported (the Bunch `t_ref`, `s` and 
`t_ref` storage have the type the lengths sum to, Float64 for ordinary lattices; dq1/dL and 
dbeta1/dL agree with finite differences); `track` rejected a weight vector; `at=[last element]` 
also returned the end row; selected elements had `s` one ulp off the full table.

`alphac` was the slip factor: the one-turn change of z is -L(δ) + L0 β(δ)/β0, so α_c = η + 1/γ² 
at first order (`_velocity_slip` adds the velocity part). `_slip_rel_p` gives β for both: when 
the change of z (`phi3`) is a Taylor series in δ (coasting, order > 1) β must be one too, from 
`twi.fac[j].a0.v[6]` (the cached `pz` column is only the value of δ); when it is the change per δ 
(order 1) β is the value on the orbit (with parameters the cached `pz` column is a TPS containing 
δ, and `etac` was the δ-derivative of 1/β, ~0). Checked against Bmad (10 MeV electron FODO: 
`Alpha_p` 2.54269e-2, `Eta_p` 2.28225e-2), the δ dependence to δ³ against a polynomial fit of 
one-turn tracking, parameter derivatives against finite differences; tested ("Momentum compaction 
and slip factor"). With RF the 6D `etac` uses the B3[5,6] sin(2πQs) approximation (3e-4 relative 
from the coasting value in that ring).

Precompile workload (`src/SciBmad.jl`), Julia 1.10, Apple silicon, measured as in "Compile cost is 
performance too" with each call in its own fresh process. It saves 15–20 s on the first call of 
`twiss`/`track`/`dynamic_aperture`; what remains is compiled per element shape (kind, tracking 
method and which parameter groups are set, e.g. `AlignmentParams` for a tilt, no 
`BMultipoleParams` without strength) and per call path (`track!` of a Bunch has other keyword 
argument methods than `track`). `--trace-compile` on a first call shows what is still compiled. 
With BeamTracking `noinline2` and a tilted quadrupole, a quadrupole without strength, `track!` of a 
Bunch and a small `dynamic_aperture` added to the workload: precompile 72 → 83 s, 8.6 → 8.5 GB, 
binary 315 → 356 MB; first calls on ESR: `twiss` 1.5 → 0.30 s (its run time is 0.26 s), 
`find_closed_orbit` 1.1 → 0.02 s, `track` 1.0 → 0.46 s, `track!` 1.6 → 0.40 s, `dynamic_aperture` 
3.1 → 1.1 s; `twiss(…; order=2, spin=true)` 2.9 s is its run time. Without the workload these are 
17–23 s. Each workload call compiles a distinct path (rf on/off, spin, orders, `chrom`, parametric), 
calls that repeat compiled paths cost ~0.01 s. The SIMD and remainder loops of `launch!` are both 
compiled whatever the number of particles.
Nov 2026 (prepared tracking, 64-byte SIMD lanes): the workload also tracks a FODO with apertures 
on every element with length (and `twiss`), with radiation damping (and `twiss`), and with 
Float32 coordinates. First calls on ESR with radiation 3.45 -> 0.21 s, apertures 1.94 -> 0.21 s, 
Float32 6.29 -> 0.21 s; RCSV5S0 (apertures on 5032 elements) `track`/`twiss`/`find_closed_orbit` 
1.52/2.14/1.40 -> 0.36/1.01/0.74 s. Cost: precompile 174 -> 198 s, binary 484 -> 659 MB, peak 
memory unchanged (12.5 GB). All three SIMD loops of `launch!` (64-byte, native width, scalar) 
are compiled with `launch!`: first calls with 1/3/9/17/100 Float64 and 1/5/17/100 Float32 
particles take 0.06-0.08 s. Already covered (first calls <= 1 s): AGS, ESR v6.3.1 and tapered 
`track`/`twiss`/`find_closed_orbit`, AGS spin, `dynamic_aperture`; `twiss(…; order=2)` on ESR 
v6.3.1 takes 2.2 s (1.6 s run time). Time dependent parameters can't be covered in general (the 
function is part of the type).
Dec 13 2026 (maintainer): Float32 tracking is out of the workload again (SciBmad#213). Images
(with BeamTracking#411) 452.8 -> 407.5 MB on Julia 1.10, 329.7 -> 305.4 MB on 1.13; peak memory
10.2 -> 7.3 and 11.5 -> 6.6 GB (one build each); build time unchanged (~110 s). First Float32
`track` of ESR 0.17 -> 3.4-3.5 s; the other first calls unchanged.
**Results depend on whether the code came from the image** (found with this change, Julia
1.10): the same inferred code compiles to different machine code in a package image than in the
JIT. `sincu(::Vec{16,Float32})` inlines the SIMD `sin` of SIMDMathFunctions/VectorizationBase,
whose IR carries `contract` flags (260 instructions), 8 `fmuladd` and 12 `fma`: the image's code
has 40 fused multiply-adds, the JIT's 104 (`fmla`/`fmls`); the scalar instance is identical. So
SIMD-lane tracking (Float64 too) through elements using it (ESR solenoids first) differs by
rounding between image-compiled and JIT-compiled kernels: after two ESR turns up to ~1e4 ulp of
each coordinate's largest value in either precision (1e-12 relative in Float64). One particle,
the closed orbit and `twiss` (no lanes) are bitwise. Shown with `--pkgimages=no` (the image's
inferred code compiled by the JIT; it gives the JIT results, and the stored inferred code of 2954
Float32 instances equals a fresh `code_typed`) and per instance with `dladdr` + `objdump` of the
image against `code_native`. Image and JIT have the same CPU target (apple-m1). Not found: why
LLVM fuses less in the image (Julia 1.10 builds image code with `CodeGenOpt::Aggressive`,
`aotcompile.cpp`; the JIT with the `-O` level, `Default` at -O2; untested). Consequence for
bitwise checks: compare runs that compile the same kernels the same way (a workload change moves
kernels between image and JIT).

Open items:
- GTPSA aborts the Julia process (no exception) when two Descriptors are mixed or an invalid
  monomial is indexed. A Float64 stored next to a TPS in a parameter group is converted with
  `GTPSA.desc_current`, so the Descriptor used for parameters must be the current one when they
  are set (creating another Descriptor in between changes it). Setting a number back into a
  parameter group that held a TPS keeps the TPS type: `scalarize!(ele)` (20 µs) is needed.
- The first design draft of the matching interface (before the implementation, with the
  evidence for the two items above): https://claude.ai/artifact/FDK4ajRV3EWLhVaf4j5PLW.
- Locations (Nov 18 2026): `_twiss_assemble_locations` is gone; `twiss`, `track`, the column
  types and the engine all use `src/locations.jl`. Old bugs fixed with it (tests, negative
  controls on the old code: 19 failures and 6 errors of 56 checks in "Twiss table indexed with
  locations", 9 of 33 in "Twiss of a part of the beamline"): an element in `at` lost its entrance
  row when an s-range had other steps of it; a table whose first row was inside the first
  element gave that row phase 0 (now the full table's phases, bitwise); part tables failed for
  `:`, s-ranges, names and elements placed outside the part; `[end, k]` ignored `k`; names in
  `at` were ignored silently without `start`/`stop`; only one level of copies was followed.
  Bitwise against the previous state on 31 cases (ESR default, `chrom=2`, sparse; FODOs with all
  default columns, Taylor series, order 2, `chrom=3`, spin, RF, `r`/`m` columns, parts, open
  lines, `track` with `at`, `value`/`value_and_jacobian` incl. a part): equal except `s` in the
  last bits (≤ 4.4e-16 on the FODO, 2.3e-13 on an ESR part; ESR itself bitwise) and the
  explained row changes above; `alphac` divides by `s[end]` (1.7e-23 -> 1.4e-23 on a ring
  without bends). Performance (ESR, Julia 1.10, alternating fresh processes): `_line_steps` 0.88
  ms against 1.5-1.8 ms of `_twiss_assemble_locations`; `twiss` 241.6-244.0 ms vs 240.2-246.8,
  `chrom=2` 696-701 vs 711-712, part 111-114 vs 113-114, sparse 79.6-81.2 vs 82.6-84.5, `track`
  with `at=:` 7.4-8.3 vs 8.5; `value` without GC 60.9-61.3 vs 63.9-64.4 (the same call allocates
  87-186 MB from call to call in both versions, so the minimum of 15 samples with GC is noisy;
  the mean of 60 calls with GC: 108-110 vs 111-114 ms); an integer index 0.45 vs 0.36 µs.
  Finding an element is a scan of the line through the copy chains (`_is_or_inherits`, 0.67 ms
  per element on ESR's 6,271 elements). The elements of a vector index or of `at` are found in
  one pass (`_placements`, Nov 19 2026): ESR, 50 elements, `tw.beta1[eles]` 34 -> 1.1 ms,
  `twiss(at=eles)` 111 -> 82 ms, `track(at=eles)` 42 -> 8.2 ms; results equal, bitwise suite
  unchanged; test with nested, repeated and copied elements (walking only the element itself
  fails 7 of 74). `get` instead of `haskey` + `getindex` on the `pdict` was slower for one
  element (0.88 ms) and equal in the pass. A single element stays one scan: a cache per Beamline
  would need invalidation when the line changes (not done).
- After the `track`/`twiss` rework (Nov 2026): notebooks rerun (Nov 17; the spin
  notebooks read `track_spin(res.q, …)[particle=1][2, :]` (Julia; changed Nov 22 without a
  rerun, the expressions checked equal) and `track_spin(res.data.q, …)` (Python); the
  Python `nonlinear-twiss` notebook, legacy for SciBmad < 0.5.0, was removed);
  Julia 1.13 suite as 1.10 (725 passed, 4 broken). BeamTracking's `test/performance_test.jl`
  still allows 2 allocations per prepared chain, now 5 per ESR turn in total: a bound independent
  of the number of elements would catch a regression of the boxed `Coords`.
- First calls with the precompile workload (Nov 17 2026, Julia 1.10, M4, fresh processes; build
  149 s, 13.1 GB peak, 625 MB image), ESR: `twiss` 0.99 s (run 0.42), `chrom=2` 1.72 (0.70),
  `find_closed_orbit` 0.73 (0.02), `track` 0.09, reading a `TrackResult` 0.22, `match!` (docs
  FODO) 1.19, `value_and_jacobian` 1.93 (0.21), `dynamic_aperture` 4.9 (0.13). `main` (0.7.1,
  BeamTracking 0.9.2) in the same way: `find_closed_orbit` 0.83, `twiss` 1.14, `track` 0.08,
  `dynamic_aperture` 1.92. Without the workload `twiss` was 16.7-17.1 s (14.7-14.9 s before
  `twiss` tracked with `track`; the extra host-side compile was not found).
  - KernelAbstractions 0.10: the closed-orbit kernels were compiled through POCL/SPIR-V on the
    first call instead of coming from the image: `find_closed_orbit` 0.73 s, with KA 0.9.48
    0.02 s (`twiss` 0.99 -> 0.25 s). Since Dec 6 2026 the CPU runs loops instead (0.01 s; see
    `src/closed_orbit.jl` above).
  - `dynamic_aperture` first call (coasting rings, e.g. the ESR test lattice, whose 18
    cavities leave it coasting) was 4.9 s: its batched closed orbits evaluate the residual in
    Float64 with plain `track!` of a Bunch (DI's sparse `value_and_jacobian!` calls f! for the
    value, then the Jacobian with Duals: two trackings per Newton iteration), which `main`'s
    workload covered with `track!(b, fodo)`. The workload now runs `dynamic_aperture` with
    `delta_dependent_orbits=true` (the user-facing path; `track!` itself stays out): first call
    0.90 s (`main` 1.92 s), batched closed orbits 4.17 -> 0.05 s; image 624.9 -> 678.2 MB
    (`main` 665 MB), build 129-133 s and 13.1-13.2 GB either way. Not done: BatchSolve's
    AutoBatch taking the value from the Dual pass would make the Float64 tracking (and its
    image cost) unnecessary and save one tracking per batched iteration.
  - GPU tracking (Nov 17 2026, Metal, tapered ESR v6.3.1 with radiation, Float32): it was
    host-bound, ~1 s per turn for 2,000 and for 20,000 particles alike, because `launch!` waited
    for each of the 6,271 kernels of a turn. BeamTracking now waits once at the end of `track!`
    (`synchronize_launches`): 0.147 s per turn for 2,000, 0.155 s for 20,000 particles; bitwise
    equal (prepared and plain tracking, `track` at locations with transforms and the reference,
    `dynamic_aperture`, IBS, whose statistics are read on the host between kernels: Metal waits
    for the queue before host access). The `track` callback then cost +88% at 20,000 particles:
    `_track_copy!`/`_track_reference!` were `@noinline` calls, which cost registers in GPU kernels
    even where not taken. `_call_or_inline` keeps the call on the CPU (`_PtrArray`, `Array`: CPU
    code and the image unchanged, 624.9 MB) and inlines on GPU arrays: +14% (0.177 s). The GPU
    `dynamic_aperture` example: 1.25-1.34 -> 0.205 s per turn (0.7: 1.03-1.09 s). The remaining
    14% was taken apart (20,000 particles, interleaved, medians +-1%): an empty callback +0.4%;
    the per-step check with any store in its branch +4.7-5.8% (also with `j` captured by value
    instead of `slot[1]`, and with an empty `location_of_step`); the full save +13.6-14.1%, with
    or without the transform code. Likely the compiler must assume the stores alias the
    coordinates (not proven). Not removable inside the kernel (a runtime flag leaves the code in);
    only by tracking without the callback when no location is inside an element (segments of
    chains, copies between them), which adds a kernel set: not done.
    Measure GPU changes interleaved in one process: separate processes scattered by 10-30% while
    the tracking was host-bound.
- `factorise` speed: the remaining cost is ~19 temporary maps per call (inversions, compositions, 
  `exp!` work maps; sharing the two `exp!` calls' work maps would save ~2) and GTPSA arithmetic; 
  further gains need structural changes. A separate order-1 path based on Duals (GPU batchable) is 
  planned as its own implementation: don't build it as part of other work. The `chrom=2` case 
  (order 2) has not been profiled yet.
- `twiss` table: was one dynamic call per cell; now per column and block of rows (`twiss` 5.).
  Specializing the row loop on the column set compiles per column set (5 s for the default set):
  rejected.
- Checked as necessary in the TrackPoint PR (Nov 2026, ESR, Julia 1.10): BeamTracking's
  `LaunchOptions` (without it the keywords that `track` passes allocate per chain: 4,901
  allocations and 0.52-0.54 instead of 0.42-0.46 ms per turn for one particle; equal without
  keywords and at 100 particles); the lazy `p.t_ref` (eager: ~5% slower for one particle, bitwise
  equal); SciBmad's `_PtrArray` (3-6% for 1 and 10 particles; checked again Dec 13 2026 after
  BeamTracking#411, where only the integrators and the per-element functions see the callbacks:
  plain `Array`s in the callback cost 11-13% for one particle and 6-10% for ten (`track` on ESR,
  `at = []` and `:`), with GC frames in `launch!` (+49% instructions) and the kernel wrappers,
  so it stays). `PreKernelChain.step_exit` is used
  by `track`'s `start`; `s_exit` and setting the Bunch's position after prepared tracking are only
  for consistency with plain tracking (tested in "Callback steps", read by nothing else): kept
  (maintainer, Nov 2026). The precompile workload no longer has `track!` of a Bunch: `track!` is
  not exposed to users, and `track` always tracks with its callback (other kernels), so it is
  not to be restored (maintainer, Nov 2026).
- `factorise(…; compute_r=Val(false))` (NNF, Nov 2026) leaves out `r` (an inverse of the
  canoniser, which `twiss` never uses; still computed at canonise 2 for the phase of a coasting
  beam). A `Val`, so that the result type is inferred. `twiss` uses it: bitwise (29 cases), ESR
  217-227 -> 210-211 ms, `chrom=2` 690-700 -> 662-665 ms.
- `coast_check` and the Newton of `find_closed_orbit` computed the same Jacobian at the zero
  orbit. Since Nov 30 2026 (BatchSolve 0.1.9 `newton!(…; initial=(y0, jac0))`),
  `find_closed_orbit` runs the check itself (`coasting_beam=nothing` by default; `_coast_check`
  also returns the residual and Jacobian) and, from the zero guess for one particle, gives them
  to Newton (the transverse 4x4 block for a coasting beam). Bitwise equal (11 cases: ESR with and
  without RF, a ring with a kick in 6D and coasting, an off-momentum guess, a batch, `twiss`
  incl. `chrom=2`); ESR `find_closed_orbit` 12.9 -> 6.9 ms, `twiss` 232-236 -> 217-224 ms. Test
  "Closed orbit: the coasting check's evaluation is Newton's first" (the wrong block: 2 fail).
- Closed orbit: `coast_check` and Newton compute the same Jacobian (~8 ms on ESR). Prepared tracking 
  does not help `find_closed_orbit` on ESR: it tracks each coordinate type (numbers, and Duals for 
  each Jacobian) once (Newton converges in one step from the zero guess), and preparing costs 
  5.5-6 ms per type, more than the plain turn (13.3 -> 14.4 ms; reverted). It would pay off only 
  with two or more evaluations per type (several Newton iterations).
- `dynamic_aperture` (Nov 22 2026; there were no tests, now testset "dynamic_aperture"): the
  boundary along each angle is the first lost particle of the grid (checked against tracking the
  grid points with `track`), `Inf` if none, a zero column if the particle on the closed orbit is
  lost; `n_r` counts the radius 0. Fixed: `coordinates_number_type` was ignored on the CPU (Float32
  now half the time); `theta_lims` beyond π failed the sanity check (angles now compared modulo
  2π); `verbose=false` still printed; `BatchParam`s in the lattice gave a meaningless result
  silently (each grid particle saw another entry), now an error (`_has_batches`: the prepared
  chains' arguments and reference, ~60 ms on ESR, first call 4.62 -> 4.78 s). Default results
  bitwise unchanged (coasting, 6D, limited angles). With `delta_dependent_orbits` forced on a ring
  with RF, the orbits are computed without RF but tracking runs with RF on unless `rf_on=false` is
  passed: intentional (maintainer, Nov 2026; documented). A ramped reference energy fails in the
  closed orbit (not defined): left as is (maintainer).
- `Experimental.dynamic_aperture` sets `RFParams = nothing` on the cavities and restores them only 
  after steps that can throw (the main `dynamic_aperture` uses `rf_on=false` instead).
- Batched element lengths and reference energies: `find_closed_orbit` gives its Bunch a
  `BatchParam` `t_ref` (and `p_over_q_ref` for a batched energy) as `track` does (Nov 22 2026;
  `_co_reference`, computed once per call and passed to the residuals: before, both failed). Each
  entry equals the unbatched lattice's orbit (coasting and 6D; test "Closed orbit with batched
  lengths and energies", which errors without the fix); unbatched results bitwise unchanged (11
  cases incl. ESR and `twiss`); detecting batched lengths costs ~0.4 ms on ESR (`find_closed_orbit`
  13.3 -> 13.7-14.1 ms; summing the lengths, as `track` does, cost 0.8 ms). Still open: `twiss`
  with `batch_index` fails for batched lengths (it would need each length's `batch_index` entry
  for `s`) and for batched reference energies (`Cannot convert BatchParam to Float64`); batched
  element strengths work.
  `batch_dynamic_aperture(ring, names, X; ...)` (Dec 1 2026, `src/dynamic_aperture.jl`, from
  the prototype in `~/Documents/ESR/v7.0.0/18GeV/cpu-errors/da-tools.jl`): versions of the ring
  as the rows of `X` and the first index of the results (column `j` of `X`: the batch of
  `names[j]`, as a Bunch's `v[particle, coord]`; maintainer, Dec 1 2026), values of the context
  variables `names`, set as `BatchParam`s (with
  `withvalues`, so restored); one batched closed orbit (per version, or per version and δ with
  `delta_dependent_orbits`), one bunch (particles ordered version, δ, grid); the keywords of
  `dynamic_aperture` except `output_file`. Beam sizes are those of the ring as called; a version
  without a closed orbit gets zero columns (no error). Equal to `dynamic_aperture` per version
  to rounding: the beam sizes from `twiss` depend on sextupole strengths in the last bits even at
  an exactly zero closed orbit (β1 7.912967160251452/…388 for two settings of the docs ring,
  8e-15; not investigated), so the results differ by 1 ulp where a beam size does. Testset
  "batch_dynamic_aperture" (82 checks: per version against `dynamic_aperture`, coasting and
  6D; other optics and orbits against `track` of the grid points; no closed orbit; reversal;
  Float32; restored context; errors); negative control (`outer` instead of `inner` for the
  versions of the tracking): 56 fail. Docs: `dynamic-aperture.md`, "Many versions of a ring".
  **No code may rely on `BatchParam` indexing wrapping around** (particle i seeing entry
  mod1(i, length) when there are more particles than entries; maintainer, Dec 2 2026: it may be
  removed). Build every `BatchParam` with one entry per particle, as `batch_dynamic_aperture`
  does (`repeat(X[:, j], inner=...)`). Only `track`'s reference saving (`_set_reference!`,
  `_reference_result`), its batched `t_ref` (length of the batch) and the `batch_start`
  docstrings mirror the wrap: update them if it goes.
  Idea, not done (maintainer, Dec 1 2026: leave it for now): batches through `Knob`s (element
  properties, vector entries) instead of context variables only. Element `BatchParam`s work
  (batched closed orbit and tracking; a version bitwise equal to the unbatched lattice), but
  setting the number back leaves the group `BatchParam`-typed (`BMultipoleParams{BatchParam}`,
  `Kn1 = BatchParam(0.37)`), which `scalarize!` does not undo and `_has_batches` does not see;
  it would need e.g. `Beamlines.scalarize(::BatchParam)` in BeamTracking, and a decision on
  restoring `DefExpr` parameters (the knob rule replaces them).
  CPU, one thread, the docs example (3 versions): 3.38 s batched, 3.39 s as a loop of
  `dynamic_aperture` (no gain on the CPU; the point is large bunches on a GPU, not measured
  here). First call in a fresh process ~18 s (not in the precompile workload).
  On a GPU `backend` (Dec 1 2026) the closed orbits are found there too, in
  `coordinates_number_type` (CPU: Float64 as before, bitwise). Needed: BatchSolve's
  `BatchSolveMetalExt` (Metal has no batched linear solver: `b` is copied to the CPU, solved
  with the CPU solver, `x` copied back; the Jacobian of the batched AD already is a CPU
  `SparseMatrixCSC`), and Float64 constants out of GPU code (BatchSolve's batched convergence
  check, SciBmad's `_coast_check` tolerance: converted to the arrays' types). **Round-off floors
  of the closed-orbit Newton** (ESR with one quadrupole offset, ‖y‖ of the batch): Float64
  falls quadratically to 6e-16, then wanders 5e-14 to 3.3e-13 (so the default `abstol=1e-13`
  sits inside the Float64 noise: it passed at 8.9e-14); Float32 on Metal reaches ~1e-6 and
  wanders 6e-7 to 1.2e-6 (orbit 4e-7 m, δ 4e-6 off the Float64 one; negligible for a DA in
  units of σ). Neither is a fixed multiple of eps(T) (1500 vs 10). So BatchSolve's `newton!`
  got a round-off rule (`stalltol`, default eps(T)^(3/4): 1.8e-12, 6.3e-6): when ‖y‖ does not
  decrease and the previous ‖y‖ was below `stalltol`, the previous iterate is returned as
  converged. `abstol`/`reltol` keep their meaning (maintainer: some studies want a deliberately
  unconverged orbit, given by a larger `abstol` or a small `maxiter`). The 11 closed-orbit
  bitwise cases are unchanged; BatchSolve test "Convergence at round-off (stalltol)" (Float32
  x^2 - c, batched and not; `stalltol=0`: maxiter). Metal and CPU Float32 batch DA bitwise
  equal on the testset's ring (coasting and 6D, a setting without closed orbit), all entries
  equal to Float64. Needs BatchSolve 0.1.10 (PR #42, not released); no Metal test on
  CI. Speed against the CPU closed orbit not measured yet.
- `twiss` without `order` and `chrom` takes the orders the columns need (`_twiss_auto_orders`,
  from `_col_order` as `TwissExpr`): driving terms raise `order`, the other columns `chrom`; with
  synchrotron motion both. Default columns: order 1 (bitwise unchanged). Summary values (e.g. the
  chromaticities) still need `chrom` given. A term of an amplitude-dependent value that the
  truncation does not resolve is an error (`_adv_get`; before silently 0 or inexact): δ-terms need
  the maximum order 1+delta+2ΣJ and δ to order delta, amplitude terms all phase space variables to
  that order (with mixed orders J1·J2 was 5e-7 off). Checked on 90 term/setting combinations
  against order 6: every accepted value agrees, 29 formerly silent wrong values are errors, 2 right
  ones (δ·J1 with mixed orders) are rejected. `getterm` of a plain number (order 1) explains.
  The spin tune comes from the constant part of the spin map, so its terms need one order less
  (`degree0` = 0 in `AmplitudeDependentValue`, 1 otherwise): measured on a coasting and a 6D ring
  (11 terms, 14 settings), the rule accepts only exact values and rejects every wrong one; with
  the orbital rule `getterm(qspin, delta=1, J1=1)` at order 3 was rejected (nonlinear-twiss
  notebook). Damping has no amplitude terms (no nonlinear normal form with damping).
  `TwissExpr` takes the same order (`_leaf_order`; tested, one order lower fails 2 checks).
  Terms (maintainer, Nov 2026): indexing an amplitude-dependent value gives a derivative,
  `q1[delta=2]` = ∂²q1/∂δ² (the coefficient times the factorials; first-order terms are
  unchanged), in tables and `TwissExpr` (factor in `_to_p`), consistent with `dx_n`; `getterm`
  stays the Taylor coefficient (as printed). `dq1_n`, `dq2_n` = `q[delta=n]` in both;
  `te.dq1[J1=1]` is an error (it silently gave q1[J1=1], dropping the δ). `value` and
  `value_and_jacobian` return complex values and Jacobians for complex expressions (h terms);
  targets and `minimize` still need `abs`/`real`/`imag`. Idea, not done: split a complex target or
  `minimize` expression into its real and imaginary parts automatically (smooth residuals; `abs`
  has a kink at 0) — measure against `abs` on a sextupole match first. The table column type
  is `TwissColumn` (was `TwissColumnVector`; `TwissExpr`'s internal one is `_TwissExprColumn`),
  and the tracking types are `TrackResult`, `TrackConfig`, `TrackColumn` (Nov 2026). `Experimental` (`one-torus.jl`, `coord == 0`
  with `ais`) uses `tw.table.a[1]`, which does not exist (`tw.df`). `max_one_torus(…;
  verbose=false)` still prints every turn.
- Precompile workload and MatrixKick's two paths (Nov 30 2026): an upright quadrupole (also
  Kn1 < 0) compiles the plane-by-plane kernel (`ks1 = nothing`), a skew or tilted one the coupled
  kernel. `qd1` (`tilt1=1e-3`) and `qd` (`Ks1=1e-4`, with `Ks20`) of the workload FODO are coupled
  (1 and 2 multipoles); `qf`, `qf1` upright (before, `qd1` and `qd` compiled the rotation path,
  and nothing the coupled kernel). One build each (Julia 1.10, M4): 187 -> 196 s, peak 14.8 ->
  12.4 GB (both within the spread between runs), image 589 -> 656 MB; first calls on a line with
  coupled quadrupoles `twiss` 1.97 -> 1.45 s, `track` 1.00 -> 0.77 s; ESR unchanged (0.81, 0.06).
- Knobs on quadrupoles of zero strength (Kn1 or Ks1, MatrixKick) work since Nov 30 2026
  (BeamTracking: no rotation into the magnet's frame, see "Parametric derivatives at nearly equal
  tunes"); before, GTPSA aborted Julia in `sqrt(+0)`. Tested against differences ("Derivatives at
  equal tunes and at zero quadrupole strength"). Still not analytic at zero field: a straight
  BendKick dipole with a skew component (rotated by `atan(ks, kn)`).
- `_dampdec` returns an `Int` 0 without radiation; 
  `coast_check` ignores its `v0`; derivative columns have no units; to check: the 6D dispersion 
  `H3[k,6]` without normalization by `H3[6,6]`.
- Docs (`docs/`) were updated page by page in TOC order (`docs/toctree.md`, see "Writing docs"); 
  all pages are done (README, `lattices/RCSV5S0.jl` too). A second review in the settled style
  (Nov 22 2026) went through every page (twiss, parametric-nf, optimize, fma rewritten; physics
  pages checked against the kernels); Sphinx builds without warnings. Release texts for 0.8:
  `~/scibmad-release/scibmad-0.8-release-notes.md`, `scibmad-0.8-pr.md` (the whole branch),
  `slack-0.8.md`. `coordinates.md` no longer describes 
  what SciBmad does not have (floor coordinates, `FloorParams`, `Girder`, `Fork`, reversed 
  elements, reflection patches); it keeps the frame math the misalignment sections use. 
  `twiss.md` has an open-lattice example (`initial` and `a_initial`, tested in "Open-lattice Twiss"
  and "Open-line Twiss from initial Twiss parameters").
  Open for the maintainer:
  - A showcase draft (README gallery, first-look example, Speed section, a Performance page with
    figures) is on the local branch `docs-showcase`, not for release; figure data and scripts in
    `~/scibmad-benchmarks/docs-figures/`.
  - SaganCavity: an element with `dE_ref` carries `InitialBeamlineParams`, so it must be the first
    element of a `Beamline` (a `Branch` splits there; BeamTracking's tests use `Branch`). On crest
    (default `zero_phase`), 1 MV gives an electron 1 MeV: `dE_ref = 1e6` leaves pz at 5e-17
    (checked Nov 22 2026; the old docs example had 1 MV with `dE_ref = 0.1e9`, pz −0.09). The
    tracking and physics pages were checked against the kernels (cells, `L_active`, edge,
    energy and ponderomotive kicks, misalignment frames of `coordinates.md`: all agree).
  - SaganCavity spin: the energy kick rotates the spin twice (before and after the kick) with the 
    full `dE*c/P0c` field each time, i.e. twice ∫E_z (the fringe uses half of its field each 
    time). Bmad's lcavity (`this_energy_kick` in `track_a_lcavity.f90`) does the same; tracked 
    alone, the kick rotates exactly 2x the Thomas-BMT angle as dE → 0, and with half the field 
    it matches to the trapezoidal error. Reported to Bmad; fix both after confirmation.
- Python (juliacall) has no keywords in indexing: `res.x[turn=3]` is written
  `jl.getindex(res.x, turn=3)` (juliacall passes Python keywords as Julia keywords; checked Nov 22
  2026 for `res.x` with and without a location and `tw.q1[delta=1]`). `installation.md` ("Using
  SciBmad from Python") states this generally, without results the reader does not know yet.
  Twiss columns index as usual (`tw.beta1[jl.qd]`; `np.asarray(tw.beta1)` is a float64 array).
  Idea (maintainer, Nov 2026: in the Python wrapper, no Julia changes; not done): the wrapper
  would wrap result objects so that `res.x(qd, turn=3)` and
  `tw.beta1(qd, "exit")` call it, translating a name for `end`, `slice(None)`/"all" to a Julia
  colon, Python ranges/lists to Julia vectors, strings like "exit" to symbols.
- Notebooks (`examples/julia`) are rerun with `jupyter nbconvert --to notebook --execute --inplace` 
  (condamatt env) and `JUPYTER_PATH=<scratch>/jupyter`, holding a kernelspec with the notebooks' 
  kernel name that runs a scratch environment (plus Plots, CairoMakie, LaTeXStrings, Metal, IJulia),
  so the notebook metadata and `~/Library/Jupyter` stay unchanged. Check every number quoted in 
  the markdown against the new output (orbit-response quoted a stale dy/dtilt, 3% off).
  The kernelspec needs `--color=yes` in its `argv` (as IJulia's `installkernel` writes it):
  without it `Base.have_color` is `nothing`, IJulia passes that as `:color` of its stderr, and
  GPUCompiler's `__init__` fails ("Cannot convert Nothing to Bool") on `using SciBmad`. Execute into
  the scratch directory first (`--output-dir`), compare the outputs with the committed notebook,
  then copy it back. nbconvert stores every `\r` progress update (`dynamic_aperture`'s "Finished
  turn ...") as its own output; merge consecutive stream outputs and keep the text after the last
  `\r` per line, as the committed notebooks have it. The login shell sets
  `PYTHON_JULIACALL_PROJECT` and `PYTHON_JULIACALL_EXE` to empty strings, which juliacall rejects:
  set them (to the scratch environment and its Julia) along with the `PYTHON_JULIAPKG_*` ones.
  Last run Nov 22 2026, all six notebooks: outputs identical to the committed ones except
  `ags-spin-ramp` (Julia: the `TrackResult` display and the elapsed time; committed).
  IJulia ≥ 1.34 has no `src/kernel.jl`: the kernelspec runs `-e "import IJulia;
  IJulia.run_kernel()" {connection_file}`. The Python notebooks run through juliacall with
  `PYTHON_JULIAPKG_PROJECT=<env>`, `PYTHON_JULIAPKG_OFFLINE=yes`, `PYTHON_JULIAPKG_EXE=<julia>`;
  PythonCall in that env must be juliacall's version (0.9.31 for condamatt's juliacall; with a
  newer one Python fails to start: "initialization of math did not return an extension module").
