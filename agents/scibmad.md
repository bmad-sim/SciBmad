# SciBmad: source layout and verification

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when changing SciBmad's
own source. Paths of SciBmad's source are relative to `julia/`.
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

## Source layout

- `src/SciBmad.jl`: module, re-exports, includes, the precompile workload.
- `src/closed_orbit.jl`: `find_closed_orbit` (BatchSolve Newton over `track!`), `coast_check`;
  its kernels run as loops on the CPU (why: `agents/status.md`, "Source details").
- `src/track.jl`: `track`, `TrackConfig`, `TrackResult`, `track_spin`. `track` and 
  `dynamic_aperture` build the kernel chains once per call (`BTBL.prepare`) and run all turns in 
  one `track!(bunch, chains; n_turns, before_turn, <launch keywords>)` call (two when 
  `step_start > 0`; bitwise equal to `track!` per turn); `track`'s `elapsed_time` excludes 
  building them (about one turn of one particle).
- `src/locations.jl`: the locations of a Beamline for `twiss`, `track`, their results and
  `TwissExpr` (rules: `agents/matching.md`).
- `src/twiss/`: `twiss.jl` (`twiss` and its phases), `twiss_operators.jl` (one function per 
  column, `_beta1(j, twi, cache, Val{as_tps})` etc.), `twiss_map.jl` (column name → function, units), 
  `twiss_df.jl` (`_twiss_df`, the row/column loop), `twiss_types.jl` (`Twiss`, `TwissSummary`, 
  `TwissInternal`, `TwissCache`).
- `src/match/`: matching and optimization (see `agents/matching.md`). `expressions.jl`
  (`LatticeExpr` nodes, `Knob`/`@knob`, `TwissExpr` and its locations, `ExprVector`, `lazy`,
  `deriv`), `engine.jl` (`value`, `value_and_jacobian`: plan, seed, one `twiss` per
  `TwissExpr`, extract, restore), `match.jl` (`Target`, `OptimizeProblem`, `optimize!`, `GN`,
  `LM`, `OptimizeResult`), `da_source.jl` (`lz_dynamic_aperture`), `cmaes.jl` (`CMAES`,
  `pareto_front`).
- `src/dynamic_aperture.jl`, `src/trombone.jl` (`phase_trombone!`: a `MapParams` map from the 
  linear normal form), `src/adv.jl` (`AmplitudeDependentValue`), `src/utils.jl` (`grad`, `jac`, `val`), 
  `src/experimental/` (submodule `Experimental`).
- `const BTBL = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)`: SciBmad uses
  `BTBL.prepare` to build the kernel chains once per call (see `src/track.jl` above).

## SciBmad: verification

- Bitwise `twiss` suite (recreate as a script): ESR default and `rf_on=false, chrom=1` with 
  chromatic columns; an asymmetric FODO (two quads, sextupoles one tilted, a bend, a tiny skew 
  multipole) with all linear and de Moivre columns, `as_taylor_series=true`, order 2 with driving 
  terms, `chrom=2`, `base_cols=String[]`; the same with an RF cavity (6D: `phi3`, crab dispersion 
  `zx…`, H3/B3/E3, order 2); spin (`n0x…`, `nx…`, `lx…`, `l0x…`, `phispin`, `as`) on the docs FODO with and without RF, orders 1 
  and 2; the three parametric normal-form cases of the precompile workload. Store each table column 
  and summary value (TPS as coefficient vectors).
- `chrom` changed its meaning in 0.10 (`chrom=n` was `chrom=n+1`), and `twiss` took more terms than a
  column needs before: compare with older versions column by column, not the printed series.
- Column names that need specific settings: crab dispersion and `phi3`/H3 need synchrotron motion 
  (RF on); `h<ijklmn>` needs `order` ≥ total order − 1. A small ring with RF needs a sensible 
  synchrotron tune, and the `zero_phase` must match the ring's side of transition (a ring without 
  bends is below transition).
- Benchmarks: ESR `twiss(ring)` and `twiss(ring; rf_on=false, cols=["beta1", "dx", "dbeta1"])`, 
  `find_closed_orbit(ring)`, with `ring = include("test/lattices/esr.jl")`. `benchmark/benchmarks.jl` 
  (`SUITE`) has these plus FODO cases (order 2, spin, parametric); `.github/workflows/Benchmark.yml` 
  runs it for a PR and its base branch on the same runner (results in the job summary;
  AirspeedVelocity.jl, used before, cannot benchmark a package in a subdirectory). The script runs on both revisions, so it may only use API that exists in both 
  (check it against the base branch's environment), or choose between the two (as for the
  Descriptor, renamed in 0.10). Locally: `include("julia/benchmark/benchmarks.jl"); run(SUITE)`.
