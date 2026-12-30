# Matching and optimization

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when working on `src/match/` (optimize!, lazy sources, GN/LM/CMAES, knobs, the engine).
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

### Matching (`src/match/`)

- **Redesign settled with the maintainer (Dec 2 2026):** `optimize!` replaces `match!`
  (removed), `minimize` holds objectives (the old least squares is `minimize=sum(abs2, exprs)`),
  solver types `GN()`/`LM()` (later `CMAES()`), lazy sources `lz_twiss`/`lz_dynamic_aperture`
  indexed like the real results (phase B). **Phase A (the API) is done** (Dec 2 2026, branch
  `da-optimize`); bullets below that say `match!`, `MatchProblem` or `solver=:gauss_newton`
  describe the same solvers, now `optimize!` with `GN()`/`LM()` and `OptimizeProblem`.
- **Phase B (sources, Dec 2 2026, branch `optimize-sources` from `da-optimize`):**
  - Engine: `_Group(src, leaves)` for any source. A source type has `_source(leaf)`,
    `_source_inputs` (keyword arguments that are expressions), `_source_order`,
    `_source_beamlines`, `_leaf_vector`, `_run_group!(st, src, leaves, D, dzero, pzero)`, and
    optionally `_run_group_batch(src, leaves, knobs, X)` (all candidates from one run).
    `_evaluate(...; known)` skips sources whose leaf values are given. A/B against phase A (ESR,
    5 rows, two alternating fresh processes): `value` 68.9/68.6 ms, `value_and_jacobian` 2/10/40
    knobs 164.5/166.2, 241.8/243.4, 517.3/516.9 ms, first calls equal: within the 1.5% spread;
    results bitwise.
  - `lz_twiss(bl; ...)` replaces the constructor `TwissExpr(bl; ...)`; `TwissExpr` (the type)
    is not exported. In prose: "a lazy twiss".
  - `dynamic_aperture` returns a `DynamicAperture` (`x`, `y`, `r`, `area`, `reach`,
    `resolution`, `lost[k, θ, δ]`, `orbit_lost`, `grid_x`/`grid_y`, `thetas`, `deltas`,
    `min_area`), with the definitions of the ESR DA optimization: r = min(√((x/max_sig_x)² +
    (y/max_sig_y)²), 1), area = mean of r² over the angles, reach = the δ where area first falls
    below `min_area`, interpolated (default `min_area = resolution = 1/((n_r - 1) n_theta)`,
    maintainer). `batch_dynamic_aperture` returns a `Vector{DynamicAperture}` sharing one grid
    (maintainer, after weighing array of structures against structure of arrays). x and y
    bitwise as before (11 cases). `plot(da; delta=i)` with Makie or Plots (both checked by
    rendering; Makie's `axislegend` does not see labels inside a recipe): survivors green, lost
    red, the boundary; the data comes from `_da_plot_points`.
  - `lz_dynamic_aperture(ring; kw...)` (`DAExpr`, `_DALeaf`): indexed by position with Julia's
    own rules (the linear indexes of an array of the same shape are indexed), values only (a
    Jacobian, `deriv`, GN or LM: an error before any knob is set). Batched `value(prob, X)`
    (`_evaluate_batch`): a DA source runs `batch_dynamic_aperture` once when every knob is a
    variable of its ring's context, else one `dynamic_aperture` per candidate; a failing
    candidate is `Inf`; the knobs are set back. The batched path is exactly
    `batch_dynamic_aperture` (maintainer: the same code, so that its beam sizes, those of the
    ring as called, change in one place when `batch_twiss` exists). Measured: the 34 ESR DA knobs
    change β1, β2, η at the start by ~2e-12 relative over their ranges (round-off: zero orbit there,
    and trombones keep the lattice functions outside themselves).
  - Verified against the archive of an ESR CMAES run (Metal Float32): its F
    and G written as expressions of two lazy dynamic apertures (rings sharing one Context),
    `value(prob, X)` bitwise equal in all 7 columns for generation 40 (300 turns) and 160 (100
    turns), 96 candidates each. The ESR scripts use the 0.8 API (`TwissExpr`, `match!`): the
    check script shims them.
- **Phase C (population solvers, Dec 2 2026, branch `optimize-population` from
  `optimize-sources`):**
  - Periodic knobs: `Knob(...; periodic=true)` (finite `lower < upper`). `setknobs!` wraps into
    [lower, upper) (a value inside is left as is: `lower + mod(x - lower, w)` changes 0.1 in the
    last bit; `mod(-1e-17, 1.0) == 1.0`, so a result equal to `upper` becomes `lower`). GN and
    LM see no bounds for them (`_solver_bounds`) and report the wrapped value; GN predicts with
    the unwrapped step. `_evaluate_batch` wraps `X` before batched sources. 188 matches bitwise.
  - `src/match/cmaes.jl`. Core `_CMARun`, `_cma_ask`, `_cma_tell!`: the arithmetic of
    the ESR prototype's `cmaes`, bitwise (every generation, also continued); the key type is
    generic. Solver `CMAES(; lambda, sigma=0.3, repeats, weights, reference, rng, archive,
    restarts=:ipop, repair=true, fidelity, ftol)`: knobs scaled to [0, 1] (finite bounds
    required), one `value(prob, X)` per generation and fidelity level. Key per candidate
    `(infeasible::Bool, mean violation or max wᵢ(fᵢ - zᵢ) + penalty)` (NaN violation: Inf).
    Bounds: evaluated at the clamped point plus γ d², γ = 2 IQR(values of the run's generation,
    feasible and infeasible separately)/(σ² mean diag C) (Hansen's boundary handling): the
    testset passes with γ ×0.2 and ×5. A run's best is recorded as the point computed (placed
    into the bounds and the repaired targets; recording the raw sample made `res.x` 24.1 where
    its values were those of 25, found by the fidelity test). The default rng (TaskLocalRNG)
    gives a seed per call (copying it made consecutive calls identical); another rng is copied.
    `OptimizeResult` got `archive` (x, f, g, t, run, generation, level), `runs` (statistics,
    with `distance`: RMS of the scaled best knobs from the group's best run) and `state`
    (continuation, bitwise); `res.x` is the best of the first weight vector's runs at their
    highest level; `pareto_front` over the archive's highest level. `callback` only with CMAES.
    Checked: constrained Rosenbrock 3D (x1 <= 0.5) 0.80693069 against SciPy SLSQP
    0.806930693 (same from 100 starts; the 4D version has a local minimum 3.7014 that a single
    run can end in); Chebyshev points exactly where expected; failed/NaN candidates rank last.
  - Restarts (Hansen, BBOB-2009 BIPOP paper): TolX (σ max(|pc|, √diag C) < 1e-12 σ₀),
    cond(C) > 1e14, or stagnation (window 20% of the generations, ≥ 120 + 30n/λ, ≤ 20000; the
    median of the newest 30% of the best and of the median values not better than the oldest
    30%); IPOP doubles λ, a run keeps its best and its level. Rastrigin 8D: IPOP 0, none 2.98-12.9 (all of :none and :same on 4D and 8D: 0.99-12.9).
    λ grows without limit with IPOP (8192 after 10 restarts on Rastrigin 4D).
  - Repair of linear targets: expressions of knobs, `lazy` getters and arithmetic, exact
    Jacobian equal at the current knobs and two random points (Xoshiro(0)) and predicting the
    values (1e-10); none with a periodic knob or a zero gradient. Dykstra in the scaled knobs,
    stopped when neither x nor the corrections change (x alone repeats earlier: from (-1, 2) it
    stopped at a violation of 0.4). Function knobs on a `Vector{Float64}` cannot hold Taylor
    series: such targets are not detected (not repaired).
  - Fidelity: `value(prob, X; fidelity)` sets the keywords on every source that takes them
    (`_fidelity_keys`; DA: not `deltas`, `n_theta`, `theta_lims`) and restores them. Per-run
    levels; a run moves up when (`_cma_moveup`) over W = 10 + ⌈30n/λ⌉ generations its best
    improved by less than the ftol of the active objective (default: the resolution of a DA leaf,
    its negative, min/max) and its generation's median candidate is feasible. The candidates of
    that generation are computed at the new level (start its best; Spearman correlation in
    `res.state.switches`, warning below 0.5; since phase D from earlier candidates, see there).
    Replay of the ESR archive: the
    rule never moves up within the 160 cheap generations (best still improving 0.08-0.17 per
    window; no feasible median), a flat best alone would have moved run 1 at generation 117 on
    its plateau with 0-1 of 48 feasible (the lesson: the scheduled switch at 160 made run 1
    infeasible again); Hansen's stagnation never fires (a fixed patience of 30 would have).
  - Metal: CMAES on a lazy DA with `backend=MetalBackend()`, Float32 (test ring, fidelity
    levels, 2 runs): the archive is bitwise `value(prob, X)` on Metal, the areas equal the CPU
    Float64 ones for the candidates checked.
  - Precompile workload (measured Dec 2 2026, Julia 1.10, M4, one build each): the current
    workload 124 s, 14.5 GB peak, 668.9 MB; with a CMAES call added (2 generations, λ = 4, the
    workload FODO, a linear knob target and a tune constraint) 127 s, 14.5 GB, 676.7 MB. First
    CMAES calls in fresh processes: Rosenbrock 4D 2.6 -> 0.12 s, a lazy-twiss problem 3.1 ->
    0.75 s (without any workload 8.2 s; a first GN call 0.08 s). Surprise, not investigated: with
    CMAES in the workload the repeated Rosenbrock call took 0.16 s instead of 0.03 s (~50 instead
    of 9 µs per candidate; overhead only toy problems see). Added to the workload (maintainer,
    Dec 2 2026).
  - Not done in phase C: a Metaheuristics extension (optional in the plan; still not done, the
    docs show NSGA-II with `value(prob, X)` instead), docs pages (phase D).
- **Phase D (docs and validation, Dec 2 2026, branch `optimize-docs` from
  `optimize-population`):**
  - Test case (testset "CMAES on a dynamic aperture"; also the docs example): two cells of the
    ring of `optimize-dynamic-aperture.md` (Kn1 ±1.2, bends π/16, 3 GeV electrons; q 0.459/0.422,
    natural dq -0.42/-0.44), one context variable per sextupole (±12 sf, ±18 sd), dq ≥ 0.5,
    reach ≥ 2% (min_area 0.1), objectives -area at δ = 0 and 2%; 50 turns, n_r 11, n_theta 5
    (resolution 0.02); start (9, -15, 0, 0): areas 0.118/0.070/0.026. `CMAES(repeats=2)`, 60
    generations: 7 s; 10.9 s in the suite. All assertions hold for 12 seeds (results checked
    with `dynamic_aperture` and `twiss` of the lattice left at `res.x`). Negative controls:
    constraints left out of the ranking dq1 = -0.61; the sum of the objectives instead of their
    maximum: best -0.58 against max(-areas) -0.22. With bounds ±20/±30, 2 of 8 seeds left a run
    stuck where area(δ=0) < min_area (reach 0 for every candidate: a flat violation); 25 turns:
    repeats disagree more. **The repeats agree in value, not in knobs** (distance 0.006-0.19):
    the cells are identical, so the chromaticities depend only on ksf1 + ksf2 and ksd1 + ksd2;
    along ksd1 - ksd2 (sum -13, ksf 3.8) the area at 2% is 0.20-0.26 on the test grid, not
    monotonic (grid noise), and 0.16-0.20 (smooth, flat top for ksd1 -2.5 to -7) on 41 radii,
    15 angles, 200 turns. A second kind of solution has all |k| ≈ 8.5 and dq1 ≈ 2. The grid's
    resolution does not shrink during a run (σ does): a fidelity level with a larger `n_r`
    refines it (`n_theta` and `deltas` cannot change).
  - **Rank correlation at a move up (fix):** computed from the generation's candidates, it was
    noise by construction (the rule moves a run up when its best is flat, so they differ by
    about the resolution): -0.62 with a false warning in the docs case (50 -> 200 turns and
    n_r 21) and -0.47 (20 -> 50 turns), where samples from the run's history give 0.97/0.99.
    Now (`_cma_switch_sample`): the best candidate inside the bounds of each generation of the
    run at its level (`_CMAState.hpoints`), only those feasible (infeasible ones rank by
    violations that need not depend on the level, e.g. the chromaticity: with them 2 -> 50
    turns gave 0.78), each value once, up to 16 spread over their range, computed at the new
    level (≤ 16 more evaluations per move); NaN, no warning, if fewer than 3 or their values
    span < 4 ftol (a two-knob case and the existing fidelity test: their feasible history spans
    1-2 grid steps, where the old code gave -1.0 ... 1.0). Results: good proxies 0.94/0.96,
    poor ones (2 -> 50, 5 -> 50 turns) 0.60/0.63, max_sig 20/100 -> 80/500 0.83; threshold left
    at 0.5. Trajectories bitwise unchanged (archive, runs, x, values, history, continuation;
    two fidelity cases).
  - **Saving (`state`):** JLD2 stores an `OptimizeResult` only with warnings: the problem holds
    the lattice, whose deferred expressions are anonymous functions (stored by name, not
    restorable). `res.state` (`_CMAState`) is plain data (runs, rng, archive, linear-target
    matrices, switches). `optimize!(...; state)` (CMAES only; checked against the knob, target
    and objective counts, weight vectors and levels) continues from it with the problem built
    again: saved with JLD2 at generation 30 by `callback`, continued in a new process, bitwise
    equal to 60 uninterrupted generations (with fidelity levels and a repaired linear target);
    without `state`: different. Test in "CMAES" (from `deepcopy(res.state)`, a new problem).
    `optimize!(res)` now passes `res.state` (`_optimize!`'s `from` is the state).
  - Docs: `optimize-dynamic-aperture.md` built on the two-cell beamline (~80 s), sections
    first run, targets, repeats (finer-grid check), objectives (`pareto_front`), fidelity
    levels, linear targets and periodic knobs, restarts, saving; `SciBmad.OptimizeProblem`
    only on `optimize-external.md` (maintainer: users should basically never need it; the
    stepwise orbit correction uses `optimize!(sres)`); GN/LM-only wording fixed in
    `optimize.md`, `optimize-setup.md`, `optimize-external.md` and the docstrings of `Knob`
    (`step`: GN/LM only), `Target` (`weight`), `OptimizeResult` (`converged`). NSGA-II
    (Metaheuristics) with `value(prob, X)`: N candidates first, then 2N per generation; with
    the default `f_calls_limit` it stopped after 9 of 15 iterations.
  - ESR on the API: an ESR DA optimization written with `lz_twiss`/`optimize!` reproduces F and G
    of an earlier CMAES run's saved state bitwise (96 candidates of generation 40 at 300 turns and
    of generation 160 at 100 turns, Metal Float32; 611 s and 201 s). A real run not started.
  - Trap: `lazy(() -> sf1.Kn2)` with `sf1` from `@elements` reads the element as defined, which
    is in no Beamline: its `DefExpr` is evaluated in `DEFAULT_CONTEXT` ("Variable kf is not
    defined"), every candidate fails (Inf). Read the placement, `cells[sf1].Kn2`.
  - Docs results depend on the lattice's history in the last bits: the beam sizes for the batch
    come from the lattice as called (sextupole strengths change them in the last bits), so the
    same CMAES run after another optimization diverges (-0.252 vs -0.270 for the Targets
    example run alone). Quoted numbers on the page may need a check after the CI docs build.
- User level: `tw = lz_twiss(bl; twiss kwargs...)`; `tw.beta1[ele]` etc. are `LatticeExpr`s
  (nothing is computed), arithmetic builds trees, `==`/`<=`/`>=` make `Target`s;
  `optimize!(vary=[@knob(qf.Kn1), ...], targets=[...], minimize=..., solver=GN(), maxiter=50)`,
  `optimize!(prob)`, `optimize!(res)` (continues with `res.solver`, `res.maxiter`);
  `value(exprs)`, `value_and_jacobian(exprs, knobs)`. Exports (maintainer, Dec 2 2026):
  `optimize!`, `GN`, `LM`, `OptimizeResult`, `Target`, `Knob`, `@knob`, `TwissExpr`, `lazy`,
  `value`, `setknobs!`, `undo!`; not exported: `OptimizeProblem` (Optimization.jl has an
  `OptimizationProblem`), `LatticeExpr`, `ExprVector` (engine internals), `residuals`,
  `residuals_and_jacobian`, `penalty` (as `value_and_jacobian`). JuMP and Metaheuristics also
  export `optimize!`: users of both qualify it (maintainer: fine). For other optimizers
  `SciBmad.OptimizeProblem` gives `value(prob, x) -> (f, g)` (objective values; per target g =
  weight × (distance − tolerance), met where g ≤ 0; `Inf` where the evaluation fails, but a complex
  objective is an error) and, for least-squares problems, `residuals`, `residuals_and_jacobian`,
  `penalty` (checked with NonlinearSolve, Optim LBFGS, Metaheuristics DE). Everything has a
  function form (`Knob(obj, :prop)`, `Target(expr, value)`) for a later Python wrapper. Docs: the
  "Optimization" section, `docs/src/optimize.md` (first match, quantities, derivatives),
  `optimize-setup.md` (targets, objectives, knobs, solvers), `optimize-applications.md` (orbit
  correction, LOCO, open lines), `optimize-external.md` (other optimizers, how it works).
- Least squares (phase A): GN and LM take targets and at most one objective that is a sum of
  squares. There is no node type for it: `sum(f, a::AbstractArray{<:LatticeExpr})` is
  `sum(map(f, a))`, so `sum(abs2, v)` is `_Call(_esum, [_Call(_eabs2, [e])...])` (the same tree,
  and bitwise the same value, as the old `sum(map(abs2, v))`), and `_sum_of_squares` recognizes
  it, `abs2(e)`, and `c*`, `*c`, `/c` with a finite `c > 0` (residuals √c·e). Anything else (a
  vector `minimize`, two objectives, `-sum`, `sum + 1`, `sum(abs, …)`, `0*sum`) is an error of
  `_least_squares` before any knob is set. `OptimizeResult.values` holds the target values, then
  the objective (c times the sum of the squared terms from the last evaluation). Verified: 188
  benchmark results (33 problems × GN/LM × reuse on/off, 8 sequences of 5 steps, the docs'
  orbit loop, 3 continuations) bitwise equal to `match!`
  with `minimize=sum(abs2, old)`; the tutorial chain to chapter 14 bitwise (14,308 element
  strengths and context variables); negative controls on the testset (no √c: 10 fail; c ≤ 0
  accepted: 4; g without tol: 2; objective without c: 1). The docs' comments `3e-15` and `8e-13`
  were stale on `main` already (4.5e-15, 4e-12 there too; updated).
- Engine (`_evaluate`, 0.10): collect the leaves per `TwissExpr` (dependencies such as
  `a_initial=tw.a[end]` first); the knobs that carry derivatives are those varied (order 1) plus
  those of `deriv` (their own orders). A `TwissExpr` has TPSAs of its own. Exceptions: sources that are none, and with
  derivatives of order 2 and higher in the knobs open lines and the rings they start from, share one Descriptor with
  **all six variables at order v+n** (v: the largest order a quantity needs; n: the total order in the knobs), with the
  knobs set in the lattice. All others:
  - Lengths as knobs (`_Knobs.lengths`): `s` of the rows (`_rows_s`; the circumference, `alphac`, the spin phase) and the
    reference time (`_t_ref0`; `etac`, elements that depend on the time) are Taylor series in the knobs of a chunk. In
    `_twiss_variation` the change of the reference time is summed up with [w; σ], and chains are compared without the position.
  - Open lines (Dec 2026): `_start_map` gives a at the start in a TPSA with some of the knobs: `initial` evaluated with these
    set, or the map of the source before, which `_store_leaves!` keeps in the shared Descriptor with all knobs
    (`_redescribe` moves the parameters). Sources are computed in the order of their dependence, with the orders (v, d, s)
    and the spin that all lines behind them need (`_needs`: spin follows from the quantities, as the orders; without this ∂²β/∂δ² behind a ring was wrong by its own size). `twiss` tracks
    the orbit a0 of that map and composes it with the rest, as for a ring, so `_twiss_variation` only differs by
    `_twiss_closure` (the change of the fixed point). `initial` must be read while the knobs are set: a `Context` gives the
    values of the moment (a knob on its `pz` was a silent 0 in a first version).
    Half of the ESR as an open line, ∂²β/∂δ² in 30 knobs, one thread: 1.93 s in one TPSA, 0.16 s now; behind the ring that
    gives its start 6.4 s and 0.54 s.
  - `_split_leaves`: quantities with derivatives in δ and those without (h terms, tunes) in one or two
    `twiss` calls; `_chunks`: the knobs together with δ a variable (`Descriptor(6, …)`), or one by one
    with δ a parameter (`Descriptor(5, …)`: δ·k needs `ko` = d+1, which with several knobs would keep all
    products of knobs), whichever `_pass_time` estimates faster (from the number of products of
    coefficients). High orders in δ: one by one; h terms: together. Several threads: chunks too.
    Both are still needed next to `_twiss_variation` (measured Dec 23 2026, ESR): without the layout with one knob per
    tracking a single knob with derivatives in δ is 7-22% slower, and many knobs where `_twiss_variation` is not possible
    (then `in_body_coordinates`, no exception any more) 50 s instead of 31 s; without the splitting, driving terms of order 4 together with ∂³β/∂δ³ take 1.3
    (2 knobs) to 1.75 times (10 knobs) as long. For low orders neither matters.
  - `_TwissTask`: `twiss` with `_knobs` does all that reads the lattice as numbers and returns the
    rest as a task. `_twiss_fixed` finds the fixed point as a function of δ and the knobs (linear maps, then
    Taylor series in the parameters alone), and the table comes from one tracking around it.
  - `_twiss_variation` (first derivatives; if `_variation_time` is less): ONE
    tracking without the knobs, one order higher in x, and each element that a knob changes tracked alone with it.
    ∂F_r/∂k = DF_r (w₀ + Σ w_i), w_i = DF_i⁻¹ V_i, with DF_i the derivatives of the map in x (6x6 always; a real inverse, so
    radiation and other maps that are not symplectic are no exception). Spin: ∂Q_r/∂k = DQ_r (w₀ + Σ w_i) + Q_r Σ σ_i,
    σ_i = Q_i⁻¹ (V_q,i - DQ_i w_i), the quaternion of a later element on the left (as everywhere in `twiss`: with a transport
    map that multiplies q from the right, n0 of `twiss` itself is not periodic). Changed elements are found by comparing the
    prepared chains of all their slices (`!==`). Rows within a changed element: its own tracking is saved there too. The
    trackings with knobs are done instead if a "coasting" map depends on z or a knob changes pz. A changed element starts with
    the reference momentum that `track` saved at its entrance (`reference`), so that it can change along the line: now only
    as a function of the time (a ramp); for branches of Beamlines with different ones `prepare` needs that of the Beamline of the
    element. The changed elements are found at a constant reference (chains with a time dependent one are only complete at
    the call). Not computed: a length as a knob in a ramp (the reference would depend on the knob; an error). `JULIA_DEBUG=SciBmad` (the `@debug` messages of `_run_tasks!`, on which the tests rely) says which way was
    taken; `_VARIATION` forces one or the other in tests. Cost hardly depends on the number of knobs: 252 chromatic and
    driving terms in 34 knobs on an ESR with 5507 elements, 1.13, one thread: 5.5 s (52 s with the knobs in the
    TPSA; 0.9.4: 143 s); agrees with 0.9.4 to 2e-9.
    With synchrotron motion and spin on the ESR (one thread, 30 knobs): q1, q3, β 0.15 s (0.30 with the knobs in the TPSA),
    ∂q1/∂J1 0.87 (7.1), qspin and n0 0.33 (0.83), with RF 0.33 (0.95), ∂²n0/∂δ² 0.51 (3.3).
    `_pass_time` chose the faster way in 46 of 48 cases (2 to 30 knobs, 1 and 10 threads; the others: 2 knobs, 4% and 22%).
  - Simultaneous calls: the knobs are set in a `withvalues` of Beamlines (`_with_knobs`) during each tracking
    (`_tracking_with`), so that only the task that does it sees them, in elements, contexts and Controllers, also in
    what a `DefExpr` or a function captured; the lattice is never changed. All of the tracking, not only
    `BTBL.prepare`: a transport map or a time dependent parameter can read a knob (it gave derivatives of 0). For the
    same reason `_twiss_variation` tracks elements with functions (`_has_functions`) with every knob.
    `_at(f, knobs, x)` is an evaluation at `x`. Only `optimize!` sets the knobs, at its end (`_optimize_and_set!`;
    `set_knobs=false`: not). `_registered`: an `optimize!` that sets them and another call at the same time that uses
    what it changes are an error. What it changes: the private copies after setting the knobs once in a `withvalues`
    (`_changed_by`); what the other one uses: the elements and Contexts of its Beamlines (not: elements of other
    Beamlines that a `DefExpr` or a getter captured), `DEFAULT_CONTEXT` always. An `optimize!` in a `withvalues`
    changes only its private values (`into`). One with shared knobs disturbs every call with several evaluations.
    The end of an optimization therefore need not wait for others,
    but with shared knobs. (Waiting always, a first version, could hang with an `optimize!` in getters, and wait for
    ever while others run.) A callback sees and changes the lattice itself (`_outside`).
  - Knobs whose state is not in the lattice (`_is_shared`: function knobs, objects of the user) cannot be private: an
    evaluation with one runs alone (`_exclusive`; all others wait, as they may read what it sets: `DefExpr(() ->
    mine.k)`), in one thread (`_serial`). Two evaluations at the same time that both start one with a shared knob in a
    getter would wait for each other: with n of them, all but one are errors (`_in_circle`). Not seen: a getter whose
    evaluation is done by a task started before it (e.g. a worker that reads a Channel); it can wait for ever.
  - A transport map or time dependent parameter that reads a knob is an error (a MethodError, or of GTPSA) where the knobs are set
    for the whole twiss: open lines with derivatives of order 2 and higher. A `DefExpr` works there.
  - A Python function can only be called in Python's thread: elsewhere `PyFunction` throws `_OneThread`, and
    `_map_threads` then computes everything in the thread of the caller (else a segmentation fault).
  - A function knob or a Controller can set parameters to other values than they have: `_evaluate` sets them first
    (private), else the trackings with and without the knobs are of different lattices.
  - A number next to a TPS takes its Descriptor with `TI.like(x, refs...)` (parameter groups in Beamlines, strengths in
    BeamTracking, `_line_s`, `_setknob!`): never convert it by the type (`convert`, `T(x)`, `T[...]`), which uses the
    current Descriptor. Only numbers that functions of the user convert (`[c.k, 0.0]`) need the current one.
  - The current Descriptor is that of `GTPSA.withdesc` in `_with_knobs` and `_twiss_track` (a transport map
    can convert numbers). `_map_threads` waits for all tasks before an error goes on, and `cancel` stops the others.
  - `_check_controller`: a `Controller` whose functions use the present value of what they set (`ele.Kn1 + d`) is an
    error as a knob: the lattice depends on how often it was set, so that the evaluation was at another point.
  Each leaf is reduced to a Taylor series in the knobs alone (`_to_p`, `_store_leaves!`: the part without phase
  space dependence, in a parameter-only Descriptor), and the trees are evaluated with these (`_peval`);
  `deriv` is `GTPSA.deriv` there. Keywords of a periodic lazy twiss that depend on a knob, and a knob on
  the reference energy, are errors.
- Rows: a location is (beamline index, step); the end of an element is the beginning of the next
  (-1: the end of the beamline). The engine passes exactly the locations of its expressions to
  `twiss` (`at=_Locations(...)`, internal); the rows of the result are found with `Twiss.rows`.
  (Before Nov 18 2026 it asked for every step of an element for one step, and for everything
  within 1e-9 m of the end, e.g. zero-length end markers: 2 extra rows on ESR.)
- Locations are the same for `TwissExpr` and `twiss` tables (maintainer, Nov 2026: "everything in
  TwissExpr accessible identically in regular twiss"): `_column_locations(bl, part, args...)` in
  `locations.jl` turns any index (integer = beamline index, element, name, vector, range,
  `[ele, :exit]`, `[ele, :]`, `[ele, k]`, s-range, `:`, `begin`/`end` of the beamline or of
  `start`/`stop`) into locations (beamline index, step in the element) and says whether it is one
  value. `at` of `twiss` and `track` is resolved by the same code (`_at_locations`: each entry as
  one index, but an element is every placement; integers outside a part are left out). Rules
  (maintainer, Nov 19 2026; the shape depends only on the type of the index, as for Julia arrays):
  an integer (also `begin`, `end`, `[5, :exit]`, `[5, 2]`) and an element (`[qd]`, `[qd, :exit]`,
  `[qd, 2]`) give one value; an element must have exactly one placement in the table (or the part;
  copies, also of copies, count as placements: `_is_or_inherits`), else an error naming the
  beamline indexes (`_one_placement`), also with a position (`[b, :]` too); in a vector,
  `[[qd]]`, `[[qd], :exit]`, `[[qd], :]`, it gives every placement. (Nov 18 an element always
  gave a vector: the docs needed `only(...)` in ten places, and an outside reviewer objected to
  dereferencing the common single value.) Beamlines (0.14) indexes a `Beamline` the same way:
  `bl[ele]` is one element (an error if placed several times or not at all), `bl[[ele, 3]]` every
  placement in order (an element of `bl.line` is its own placement; not placed: an error).
  Names, s-ranges and `:` give vectors; `end` is the
  beamline index n+1 (or the index of `stop`), so `end-1` is the last
  element, and the end is like a zero-length element (`[end]`, `[end, :entrance]`,
  `[end, :exit]`, `[end, 1]` are the same location; `[end, :]` is a 1-vector; other positions
  error; in a part table `[end, :exit]` is the exit of `stop`, outside the part: an error); `[]`
  is an error (for `TrackColumn` it is the only saved location); in a part table (`start`,
  `stop`) vectors keep only the locations in the part and an integer outside it is an error; `at`
  entries not in the beamline (unknown names, indexes, elements) are errors. The s of every
  location is s at the beginning of its element as Beamlines sums it (`ele.s`) plus k*L/n, for
  the table and for indexing alike (`_line_steps`; the table used to sum the steps, which differs
  in the last bits where L/n is not exact: 257 of 281 rows on a FODO with L/3 and L/7 steps, and
  an s-range starting at a row's own `s` did not start at that row for 95 of them; `s` of a part
  table was `ele.s` of `start` plus the part's own sums). `twiss` stores the row of every location
  of its table (`Twiss.rows`), with `start` and
  `stop`; `_twiss_row(tw, loc)` finds a row (also for the engine, replacing its search by s;
  `value`/`value_and_jacobian` bitwise unchanged). A table column (`TwissColumn`) is
  therefore not an `AbstractVector` (an integer is not a row): it iterates, broadcasts, compares
  (`==`, `≈`) and displays as the vector of all rows; `collect(tw.beta1)` or `tw.df.beta1` is that
  vector. Plotting it works through package extensions (`SciBmadMakieExt`:
  `Makie.convert_single_argument`; `SciBmadRecipesBaseExt`: a type recipe for Plots), checked with
  CairoMakie 0.24 and Plots. Tests compare expressions with raw rows (`t.df.beta1[r]`) to stay
  independent of the shared code. The docs present this once, in `twiss.md` ("Reading the
  results"); the Quickstart introduces it and `optimize.md` refers to it.
- Tunes and phases: `twiss` gives their whole turns itself with any rows (`_twiss_turns`, see
  `twiss` 4.), so the engine adds no rows for `q1`, `q2`, `phi1`, `phi2` (the earlier
  `phase_rows`/`_StalePhaseRows` of the `TwissExpr` are gone). ESR, 5 rows, 10 quadrupole knobs
  (Nov 19 2026, without GC): `value` 62.3 ms, with the tunes 61.2 ms; `value_and_jacobian`
  260.9 ms, with the tunes 262.4 ms.
- Open lines are checked with numbers first (`_check_open_line`: the initial orbit and the
  transfer matrix by differences, 13 particles): with wild knob values the tracked map overflows
  and the normal form fails (`invsqrt(NaN)`; an error since GTPSA 2, before it ended the process),
  which a solver step can cause
  (seen with BatchSolve's Levenberg-Marquardt on the four-quadrupole line of the docs). Periodic
  lattices throw before that (closed orbit, unstable one-turn map).
- BatchSolve's `levenberg_marquardt!(val!, val_and_jac!, y, jac, x)` runs a `MatchProblem` as it
  is (failed evaluations as NaN residuals). Compared with `match!` on the test problems
  (evaluations, residual-only + with Jacobian): tunes 5 vs 4+5; a first step into instability 13
  vs 17+10; two targets with one knob 108 vs 23+19; four-quadrupole line to β = 10 m 7 vs 7+8;
  ESR tunes 5 vs 4+5; a tune with max β <= 6: met vs not met; three problems neither solves. It
  evaluates the residual at the trial point and then residual and Jacobian again at the same
  point; it has no bounds and no step limits.
- (Before phase A, Dec 1 2026: `solver` took `:gn`/`:lm` and `MatchResult.settings` held the
  settings for `match!(res)`. Now the solver object holds them and `OptimizeResult` stores it and
  `maxiter`.)
- `match!` defaults to the own method below (`solver=:gauss_newton`, maintainer's decision Nov
  23 2026); BatchSolve's `levenberg_marquardt!` is `solver=:levenberg_marquardt`. Evidence: on the
  11 problems of the "match!" test set plus ESR tunes and the four-quadrupole waist, Gauss-Newton
  met every target that can be met with as many or fewer evaluations, except the inconsistent
  least-squares problem (1 knob, 2 targets: 108 vs 34); LM failed "q1 + max β ≤ 6" without a
  weight. On the 9 matches of the ring design tutorial GN met 9, LM 7 (it crawls along a curved
  valley in the IR matches, λ 40-450, until maxiter: not a bug); GN found Bmad's root of the
  matching section, LM another. With more knobs than targets, only Gauss-Newton takes minimum-norm
  steps (Nov 22 2026, one tune with two quadrupoles: the change is along the gradient, cos 1.0000;
  Levenberg-Marquardt: cos 0.39). BatchSolve's LM clamped diag(JᵀJ) to an absolute [1e-6, 1e16]
  for its damping scale, so a knob in volts (dq3/dV ~ 1e-8) took 45 evaluations instead of 4;
  the bounds are now relative to the largest entry (Nov 23 2026, test "the units of the unknowns
  do not change the iteration"). `value(prob, x)`, `value_and_jacobian` and
  `penalty` leave the knobs at `x` (documented in `optimize.md`).
- A knob on a parameter set to a deferred expression replaces the expression by a constant, also
  in `value`/`value_and_jacobian` (maintainer, Nov 22 2026: making it a knob sets it, as
  `qf.Kn1 = 0.38` does, which breaks the dependence by design; not a bug). On an element that is
  in no Beamline it errors only because DEFAULT_CONTEXT lacks the variable. Setting a number into
  a parameter group that held a `DefExpr` stores a constant `DefExpr`, so `rawget(...) isa
  DefExpr` does not tell a real expression; `_knob_value`'s `x isa DefExpr` check is unreachable
  for element parameters (`getproperty` evaluates). Setting a dependent property (e.g. `Kn1`
  when `Bn1` is stored) makes it the stored one, by the same rule.
  If a `DefExpr` ever needs to know that it is a constant, do it as `TimeDependentParam` does
  (maintainer, Nov 22 2026; `BeamTracking/src/time.jl`): a `_isconst::Bool` field, not another
  type or type parameter. It is `true` when built from a number (`DefExpr{T}(a::Number)`, `convert`,
  `zero`, `one`), inherited by conversions, kept by an operation with a number, and `true` for an
  operation of two only if both are constant; comparisons (`==`, `isapprox`) are then
  meaningful only for constants.
- `match!` (`solver=:gauss_newton`): residuals = weight × distance from the goal (zero inside an interval, its Jacobian
  row zero) and `minimize_weight` × the expressions to minimize; steps from the SVD of the
  Jacobian of the knobs not held at a bound. Trials per iteration: the Gauss-Newton step, 1/2,
  1/4, 1/8 of it, then Levenberg-Marquardt steps (Nielsen's update); the first trial is evaluated
  with its Jacobian. Measured on the test problems: pure LM stalls at stability limits (a failed
  evaluation counts as infinite), pure step halving stalls on ill-conditioned problems and takes
  108 evaluations for an inconsistent least-squares problem (9 with LM); neither is best
  everywhere. A weight of 1e-5 for `minimize` (to hold the targets exactly) made LM stall: the
  default is 1, and targets that must hold get a larger weight (constrained minimization would
  need a null-space step: not done).
- Jacobian reuse (`reuse_jacobian=true`, default since Nov 30 2026; both solvers): after an
  accepted step with ρ = actual/predicted reduction of the sum of squares ≥ `_REUSE_RATIO`
  (0.9) the Jacobian and its SVD are kept, and the next step is only the Gauss-Newton step with
  them, its trial evaluated without the Jacobian; where ρ is lower, or a step with a kept
  Jacobian is rejected or small, or its gradient looks stationary, the Jacobian is computed at
  the current point (so "no further improvement possible" is only decided with a new one).
  Without reuse the trial sequence and the first trial's Jacobian are as before (29 matches
  bitwise: status, iterations, evaluations, x, values, history). LM: BatchSolve 0.1.9
  `reuse_jac`/`reuse_ratio` (a rejected step with a kept Jacobian leaves λ, ν unchanged; a pass
  that only computes the Jacobian counts as an iteration). Measured (Nov 30 2026, Julia 1.10, M4;
  29 matches: the `match!` test problems, `optimize.md`, the ring design tutorial lattices, each
  from the same start as without reuse): GN 40.0 -> 33.6 s, LM 54.9 -> 23.4 s (its orbit
  correction 43.5 -> 15.8 s, 11 -> 3 Jacobians; GN's 27 -> 21 s, 6 -> 4); the same matches
  converge. Ratio 0.5 and 0.75: long tails (33 iterations for the test tunes at 0.5), totals
  34.3/34.0 s (GN), 23.9 s (LM 0.75). A Jacobian costs 3-16x a value evaluation on these
  problems. Negative control: without the three "not with a kept Jacobian" stops in GN, 4 of 53
  checks of the testset fail. Iterations go up (tutorial sextupoles 12 -> 23): mind `maxiter`.
  End of a least-squares match (Nov 30 2026): before evaluating trials, GN compares the
  reduction the Gauss-Newton step predicts (Σ c_k² over the kept singular values, the most any
  trial can predict) with 1e-13 f (the threshold of the small-improvement stop): below it, end
  (fresh Jacobian) or recompute the Jacobian first (kept one). The tutorial's orbit correction
  spent 10 evaluations and a Jacobian on trials that only saw the rounding of f (~1e-12
  relative; predictions 2e-16 to 5e-15 of f): with reuse 19 -> 9 evaluations, without reuse 11
  evaluations/7 Jacobians -> 4/4 (25.5 -> 13.7 s); the other 27 matches unchanged bitwise, two
  changed at rounding level (f 4e-14 and 3e-13 relative). Test: continuing a converged
  least-squares match costs 1 evaluation (without the rule: fails).
  Across calls (maintainer's decision, Nov 30 2026): `MatchProblem` keeps the last Jacobian
  (field `jacobian`, a Ref), and `match!(prob)`/`match!(res)` (GN, `reuse_jacobian`) start from
  it as a kept one; `final_jacobian=false` (default true) lets a kept Jacobian end the match.
  Measured on a ring of 10 cells (sextupoles turned on in 10 steps, misaligned quadrupoles): orbit
  at 20 BPMs with 10 correctors: no reuse 21 Jacobians, a new problem each step 21, the same
  problem 21 (strict ending needs two fresh Jacobians per call, and the cache adds value-only
  steps: 70 evaluations instead of 34), the same problem with `final_jacobian=false` 3; f within
  1.8e-10 relative of no reuse (the strict variants differ by 1.5-2.6e-10 among themselves).
  Tunes as targets: 22 / 10 / 1 Jacobians (no reuse / new problem / same problem). Tutorial ring,
  orbit correction over 5 steps of the sextupoles turned on: new problem each step 10 Jacobians, 42 s;
  same problem with `final_jacobian=false` 3, 15 s, f equal to 7 digits. The loose ending relies
  on the end rule (without it 12 Jacobians instead of 3). Tests in "match!" (without the cache 2
  fail, without the rule 2 fail). Levenberg-Marquardt has both since BatchSolve 0.1.9
  (`initial=(y0, jac0)` with `initial_fresh=false`, `final_jac`): on the 10-cell orbit case a new
  problem each step 32 Jacobians, the same problem 18, with `final_jacobian=false` 13 (f within
  3.1e-10); without the cache bitwise unchanged (29 matches).
  Jacobian counts at the end of a converged match depend on rounding, so on the hardware (Dec 1
  2026, orbit steps of the "match!" testset with `final_jacobian=false`): Gauss-Newton 3 of 13 on
  arm64 and x86-64 under Rosetta, 6 of 12 on the Windows CI runner (and 6 on arm64 without the
  cache); Levenberg-Marquardt 6 of 11 (arm64, with or without the cache: its saving there is
  `final_jacobian=false`), 6 of 10 (Rosetta), 10 and 9 of 12 (Ubuntu, Windows CI). The final f
  agrees to 1e-8 but differs by ~1e-10 relative between arm64 and x86-64, far above the 1e-13
  thresholds of the end decisions. Maintainer: not worth solving; the count tests allow for it
  (orbit: GN < 2/3, LM <= fresh), and the tune counts (robust on all runners) check the cache.
  The savings measured above are from the M4. Documented on `optimize.md` (orbit
  correction with the sextupoles turned on in steps; "ramp" is reserved for a time dependent
  reference energy in the SciBmad docs).
- **Target tolerances and the end of a match (Dec 7 2026, maintainer's choices; PR #209):**
  - `Target(...; atol, rtol)`: met when |v − c| ≤ max(atol, rtol·|c|), c the goal or the
    violated bound (`_tol(t, v)`; `tol` is another name for `atol`, both given: an error).
    Defaults kept at 1e-8 and 0. Names `atol`/`rtol` (as `isapprox`), not `abstol`/`reltol`:
    those are the solvers' convergence tolerances (`find_closed_orbit`, BatchSolve: `reltol`
    is a step tolerance), a different quantity. With the defaults the 188 benchmark matches are
    bitwise unchanged; without `rtol` in `_tol` 7 checks of the testset fail.
  - Met targets do not end `GN` or `LM` (design B; maintainer: results must not depend on a
    tolerance, and a match at `maxiter` continues with `optimize!(res)` without changing one).
    The tolerance only decides "met" (`converged`, the table, CMAES feasibility). `GN`: once
    met, a step reducing f by less than a factor 10 ends it, and no fresh Jacobian is computed
    to confirm (the three "fresh ||" stops accept `targets_met`). `LM`: `abstol=0` (was the
    smallest tol·weight), ending by its step/gradient tests. Each part was needed: without the
    factor rule GN accepted noise "improvements" at round-off (tutorial FODO 17 iterations);
    with the fresh-Jacobian confirmation, re-matching tunes on the same problem over 5 lattice
    steps took 6 Jacobians instead of 1 (the "match!" cache test fails). Measured on the 188
    benchmark matches (M4, Julia 1.10): converged 175 → 175 (same problems), GN evaluations
    1266 → 1485, Jacobians 1079 → 1182, time 151.6 → 161.3 s; median final f of the met ones
    8.6e-19 → 1.7e-30. The extra steps are linear convergence with a kept Jacobian (about a
    factor 20 per step from "met" to round-off). `optimize.md`'s first tune: 0.2500000029 →
    0.25; LOCO in `optimize-applications.md` finds the errors to 6e-16 (was 4e-12).
    Negative control: the early stop restored, 2 checks fail.
  - Rejected: tighter defaults. `atol=1e-13, rtol=1e-15` made 9 round-off-limited tutorial
    matches "not converged" (+14% evaluations): floors seen β difference (β 27 m, goal 0)
    3e-13, `dq1 == 1` 1.75e-13, W functions 2e-12. Rounding scales with the terms that cancel,
    which a Target cannot see: the chapter 12 chromaticity (+1 from natural −81/−90 and
    sextupole families +25 … −113) scatters by 1.9e-13 rms (dq2 5.5e-14) per ulp of a
    sextupole strength, detrended (AD has no truncation error; this is rounding). Relative to
    the goal is the wrong scale for `a == b` (goal 0).
  - Other codes (read from source): one uses an absolute 1e-8 per constraint times its weight,
    another an absolute 1e-9; both stop when all are met; Tao has no per-datum tolerance (`lm`
    runs `n_opti_cycles = 20`, stops at damping > 1e10; `merit_stop_value`, `dmerit_stop_value`
    default 0 = off).
  - Ring design chapters 6 and 7 match parts of the ring (`lz_twiss(ring, start, stop)`)
    instead of separate beamlines: IPF `start=qef1, stop=ip6`, IPR from `ip6` to the first
    element after the IR; tune cell between the first two placements of `qfss_2`. Bitwise
    equal to separate beamlines (the chapter 14 lattice, 3,575 elements). One part through the
    whole IR changes the IPR strengths by ~1 ulp (the IP is not a restart from `a_initial`
    there): kept as two parts. Open: target names show only the location, so both sides of
    a chapter 7 target print `beta1[qfss_2#257]` (same place, two lazy twisses).
- Parametric derivatives at nearly equal tunes (found Nov 30 2026; root cause below): in
  the straight-section FODO cell of the ring design tutorial (`cell_ssf`/`cell_ss2`: quads
  ±0.352, L 0.5, 7.705 m drifts; tunes 0.25, equal at kd = -kf by mirror symmetry), dβ1/dkf from
  `value_and_jacobian` is wrong when |q1 - q2| is tiny: 4353 at 4.5e-13, 3.2e11 at 4.4e-15,
  ±4.5e16 (or exactly 0 with the drifts merged) at ~1e-16, against -3.4005 from central
  differences of plain `twiss` (smooth; right to 1e-8 at |q1 - q2| = 4.5e-9). The error grows
  about as |q1 - q2|^-4. Reproduced standalone. Not in another FODO cell
  (2 m drifts) with exactly equal tunes, 0.25 or 0.2: derivatives right to all digits, so it
  depends on round-off. **Root cause:** MatrixKick tracks a quadrupole with Kn1 < 0 as a
  focusing one rotated by `tilt1 = atan2(Ks1, Kn1)/2` = π/2 (`matrixkick_bl.jl`, `k1 =
  sqrt(Kn1^2 + Ks1^2)`), and the rotation is not exact (cos(π/2) = 6.1e-17): one defocusing
  quadrupole of the cell has x-y terms of 7.8e-17 in its matrix (focusing ones and drifts: 0),
  the tracked one-turn matrix (ForwardDiff, zero orbit) 5.5e-15 (2 m cell: 1.9e-15). Near equal
  tunes this spurious coupling c mixes the eigenvectors by ~c/Δλ (5.9e-4 at ε = 1e-12, fully at
  ε = 0; none in the 2 m cell, not explained), and the derivatives of the mixing (~c/Δλ²) are
  the wrong Taylor coefficients; `mat_eigen` and the normal form are right for the matrix they
  get. Experiment (reverted): `k1 = Kn1` and no rotation when `Ks1 == 0` gives x-y terms 0 and
  dβ1/dkf -3.371 = differences at every ε, but q1 - q2 = 1.66e-4 in the mirror-symmetric cell
  (must be 0): `quadrupole_matrix!` is wrong for k1 < 0, a dead branch today (its only caller
  passes k1 ≥ 0). `sincos_quaternion(x)` = (sin√x/√x, cos√x) continues to (sinh, cosh) for
  x < 0, so the formulas are right for either sign without the `focus` swaps, which exchange the
  planes once more for k1 < 0 (cos where cosh belongs). **Fixed Nov 30 2026** (BeamTracking
  `AGENTS.md`, "Quadrupoles and straight dipoles in any orientation"): no rotation, signed k1 for
  upright quadrupoles, a rotation-free coupled solution for skew/tilted ones. The cell now has
  q1 - q2 ~ 1e-16 and dβ1/dkf = -3.400514 at every ε (also exactly equal tunes), as the
  differences; tested in "Derivatives at equal tunes and at zero quadrupole strength" (old
  tracking: -4.5e16, 2 of 3 fail). Effect on the tutorial: chapter 1 matches this cell to
  q1 = q2 = 0.25, whose solution is exactly symmetric; how close the match lands depends on
  round-off. Without reuse it stopped at kf + kd = 1.2e-14 (|q1 - q2| 2e-14): the chapter 7
  match (which varies qfss_2, qdss_2) then started with a Jacobian already wrong by ~1e9 in
  those columns (largest singular value 2.7e9) and still converged (12 iterations, 58
  evaluations), because `rcond` kept the other directions. With `reuse_jacobian=true` (default)
  it stops at kf + kd = 1.1e-16: 5e16, `rcond` (1e-10 of it) drops every other direction, and
  the match stops at iteration 0 with either solver, with or without reuse from that start.
  With the fix the tutorial converges with the defaults: chapter 7 in 6 iterations, 1 Jacobian,
  0.28 s (baseline: 12 iterations, 58 evaluations, 4.0 s, from the corrupted Jacobian); the 29
  benchmark matches 40.0 -> 25.4 s (reuse and fix together).
- ESR (5 rows, quadrupole strengths as knobs, Julia 1.10, Apple M4): `value` 60 ms;
  `value_and_jacobian` with 2/10/40 knobs 127/197/478 ms (the tunes, then 85 ms and
  231/315/587 ms, now cost nothing extra: see "Tunes and phases");
  the same Jacobian by forward differences would take 3/11/41 × 60 ms. A tune match with 4
  quadrupoles: 4 iterations, 1.6 s.
- `_check_cachable` (twiss): the single-tracking path (track the identity once, compose the maps
  with `a`) is now also used when the six variables have the maximum order and parameters lower
  ones (it required all orders equal). The composition loses nothing then, because `a` has no
  constant part. Agrees with the previous path (tracking `a`) to round-off (1e-13 relative on
  small rings with and without RF and spin, chromatic terms, a chain, `deriv`; ESR 4e-14, 8e-15
  absolute on an `alpha1` of 4e-7), and halves the cost of a Jacobian (ESR, 10 knobs: 395 ->
  208 ms).
- Not supported in expressions yet: matrix columns (`N`, `H1`, ...); maps only as inputs of
  another `TwissExpr`. Not done: tracking quantities (`track` at locations as expressions), a
  `start`/`stop` range for `twiss`, chunks of knobs, knob generation.
- Precompile workload: two small `match!` calls (tunes with context knobs and an inequality,
  chromaticities) and a `value` on the parametric FODO. First `match!` in a fresh process (docs
  FODO, element knobs): 16 s without any workload, 3.4 s with the workload before, 1.3 s now;
  `value` 0.17 -> 0.00 s; a tune match on ESR 2.0 s either way (its run time). Cost (two runs
  each, Julia 1.10): precompile 174-179 s both, binary 602 -> 608 MB, peak memory 13.8 and
  15.8 GB before, 16.2 and 15.4 GB now (the spread between runs is larger than the difference).
- Knobs on vectors (maintainer, Nov 2026): `@knob ring.context.coilstrengths` is one knob per
  entry (`Knob.index`; `_knobs` expands it, names `coilstrengths[i]`, the same bounds);
  `@knob obj.prop[i]` is one entry. `_setknob!` writes an entry in place when the vector can
  hold the value, else into a promoted copy. `_evaluate` replaces each vector with varied entries
  by a copy holding the Taylor series and puts the original object back afterwards (writing
  numbers back into the Taylor-series vector would leave the `DefExpr`s returning Taylor series,
  and the next plain tracking is an error in GTPSA). Bitwise equal to separate scalar variables
  (values, Jacobian, `match!`).
- Function knobs (`Knob(get, set)`) may set element parameters the engine does not know about:
  after evaluating with one, every element of the evaluated beamlines is `scalarize!`d (ESR:
  1.8 ms). Before (Nov 2026), the elements kept Taylor-series parameters and the next plain
  `twiss` failed ("descriptors differ").
- `MatchResult` display: the REPL (`text/plain` with `:limit`) fits each table into the terminal
  height; `print` (two-argument `show`) shows every row (was 30 rows always).
  Test "Knobs on vectors, function knobs, display of many knobs" (negative controls: without
  putting the vector back 2 fail and 3 error, without the copy 1 fails, without the element
  reset the next `twiss` fails).
