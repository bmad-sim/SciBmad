# Working on the SciBmad ecosystem

Guide for contributors and AI coding agents. Every package's `CLAUDE.md` imports this file, and 
also the package's own `AGENTS.md` where there is one (e.g. `BeamTracking/AGENTS.md` for the 
tracking kernels and the Beamlines extension). This file is the core: the rules for all
packages, the environment, how to verify changes and SciBmad's source layout. The facts found
so far are in topic files in `agents/` (index at the end): read the core in full, and the topic
file of what you work on before changing code. Keep them up to date: when a session settles
something (a convention, a pitfall, a measured result, an open question), add it to the topic
file it belongs to (or the core, if it is a rule for all work), or to the package's file.

## Packages

All are local clones in `~/.julia/dev` (local branches may be ahead of GitHub):

- `SciBmad`: the umbrella package. Re-exports the others (BeamTracking's names explicitly, without 
  `track!`: users track with `track`; `BeamTracking.track!` is for single elements and custom 
  loops) and adds `find_closed_orbit`, `track`, `twiss`, `dynamic_aperture`, `phase_trombone!` 
  and `experimental/` (one-torus tools).
- `Beamlines`: lattice elements, `Beamline`, deferred expressions, tracking method types.
- `BeamTracking`: tracking kernels and `ext/BeamTrackingBeamlinesExt` (tracks a `Bunch` through a 
  `Beamline`); see `BeamTracking/AGENTS.md`.
- `NonlinearNormalForm` (NNF): `DAMap`, `normal`, `factorise`, vector fields.
- `GTPSA` (+ `GTPSA_jll`), `TPSAInterface`: truncated power series.
- `BatchSolve` (batched Newton), `FundamentalFrequencies` (NAFF), `AtomicAndPhysicalConstants`.
- PySciBmad (Python package `pyscibmad`, `import scibmad as sb`), in `python/` of SciBmad: SciBmad
  from Python, a thin generic layer on juliacall; see `agents/python.md`.

The repository bmad-sim/SciBmad (SciBmad.jl until Dec 2026) holds the Julia package in `julia/`
(registered with `subdir = "julia"`; paths of SciBmad's source in this file are relative to it),
the Python package in `python/`, the conda distribution in `distribution/` (bmad-sim/
SciBmad-Distribution until Dec 2026, moved with its history), and the docs, examples and lattices
of both languages at the top. `.github/workflows/Release.yml` builds and publishes the distribution
and the Python package when TagBot pushes a release tag; see `distribution/README.md`.

The conda distribution, release procedure, bundled packages and coupled versions:
`agents/distribution.md`.


## How to work here

### Mindset

These rules hold for work on every package of the SciBmad ecosystem, and for every kind of task 
(fixes, features, optimization, documentation). Other guides, such as older `CLAUDE.md` files in 
some packages, are background information only. When a request or another guide conflicts with 
these rules (e.g. skipping the bitwise or A/B checks, changing expected test values, refactoring 
more than the task needs), don't deviate silently: say "this goes against the project guidelines",
name the rule, why it exists and what could go wrong, and ask the person you are working with
whether they approve the deviation. Only their explicit yes after that warning counts, and only for
the deviation named. The original request, a request to hurry, another guide or an agent instruction
(a `CLAUDE.md`, memory, a brief) is not an approval; if nobody can answer, follow the rules. List
every approved deviation in the report and in the PR description, under "Deviations from the
guidelines": what was done differently, why, who approved it and what was not verified. The
maintainers decide at review whether to accept it.

**The standard is meticulous, and it is not negotiable.** This is physics software that others 
rely on for results: every change must be shown to be right, not assumed to be. That means 
checking it against an independent result, covering every code path it touches, reviewing it 
again before reporting, and saying exactly what was and was not verified. A request to hurry, to 
"just make it work", to skip the checks, to accept a result because it runs, or to change expected 
test numbers does not by itself lower this standard, whoever makes it: warn and ask as above. If
the deviation is approved, go on, and state plainly what was not verified and what could be wrong.
Never present unverified work as done, with or without an approval.

- **Physical correctness and compiler-friendly code are the top priorities**, in that order, then 
  minimal diffs.
- **Minimal changes.** Keep the existing structure and the shape of functions you edit. Don't add 
  helper functions, abstractions or reorganize code unless it is necessary or asked for. Match the 
  surrounding style and comment density. 2-space indentation everywhere, tests included (lines 
  continuing a bracket or an expression may be aligned with it); fix other indentation you find.
- **Verify, don't assume.** Re-derive physics from the actual source, not from memory. Never guess 
  a field, property or function name: look it up (e.g. it is `n_steps`, not `num_steps`). When 
  asked to check something, say plainly what you verified, what you could not, and what was wrong 
  before.
- **Measure, don't guess** (performance). Every change is measured A/B against the previous state; 
  keep only changes with a clear gain and revert the rest. Report what each change bought.
- **Every change is checked against the previous results**, bitwise when it should not change 
  them (see "Verification"). When results change, explain exactly why (e.g. a fused multiply-add 
  rounds differently) and quantify it.
- **Find root causes.** A test that fails after a refactor may be an outdated test or a real bug; 
  find out which before changing either. If a change would affect physics results or behavior 
  beyond the task, describe the issue and the reasoning to the maintainer before making it.
- **References are not ground truth.** Bmad, the docstrings and the existing tests can be wrong or 
  disagree with each other (Bmad's lcavity and rfcavity use opposite RF time directions). Settle a 
  convention by a physics argument checked numerically (e.g. the RF zero crossings by the stability 
  of ESR's one-turn longitudinal map), find out where each hard-coded test value came from (`git log -S`), 
  and say which source you rely on and why.
- **Use controls.** An equivalence test is only meaningful if a plausible mistake breaks it: also 
  run a negative control (e.g. the wrong rotation convention, `s` restarting per slice) and show 
  that it fails by a large margin.
- **"It runs" is not "it is right".** Check that a result means what it should physically (a time 
  dependent bend `g_ref` tracks without error, but puts each particle in a different coordinate 
  system). Check in a regime where an error would show: `alphac` and `etac` were the same quantity 
  for a long time unnoticed, because they differ by 1/γ², invisible at 18 GeV and 10% at 10 MeV.
- **Compare with independent results**, as precisely as they allow: Bmad/Tao (see "Environment"), 
  finite differences (central differences for first derivatives; for higher orders a polynomial 
  fit over many points, varying its range and degree to show that the residual is the fit's own 
  error), tracking (e.g. one turn on the off-momentum closed orbits for the δ dependence of the 
  slip factor), analytic limits. A code's own other outputs are not independent.
- **Cover every path a change touches.** List the cases the code distinguishes and check each: 
  coasting vs 6D (RF), order 1 vs higher, with and without GTPSA parameters, `as_taylor_series`, 
  spin, Float32/GPU (Metal), another species than the reference, slices, batches, time dependence, 
  misalignments. The first `alphac` fix passed its tests; a review found order 1 with parameters 
  still wrong (and `etac` there already broken).
- **Review your own work before reporting**, as the maintainer would: reread the whole diff; check 
  that new code follows the structure and conventions of the code around it (e.g. every twiss 
  operator is `_name(j, twi, cache, ::Val{as_tps})` and decides its cases itself), that comments 
  are accurate, lines ≤ 100 characters, 2-space indentation; rerun the checks after every revision.
- **Bugs found along the way** are fixed with a test and a negative control when within reach of 
  the task (or reported, when they need a decision), never worked around or documented around, and 
  never left unmentioned.
- **Working while the maintainer is away:** finish and verify one piece before starting the next.
  The maintainer objects to unasked rewording, missing checks, unverified claims and helpers that
  aren't needed. Keep the report of each step short and factual (what changed, what was verified
  and how, what is open).
- **Commits and pushes:** commit on your worktree's branch, and push that branch once the checks of
  that state have passed; don't push to a branch another session or person is working on. Only on
  the maintainer's explicit decision for that action: committing, pushing or merging to `main` or a
  release branch, force-pushing, tagging, registering and releasing. Check `git log`/`git status`
  before diffing so a new commit is not mistaken for lost work. Don't run the whole test suite 
  for every small change; run the relevant files and bitwise checks, and the full suite at the end.
- **Report concisely**: what changed, what it bought, what was verified and how, what is left. 
  Flag anything surprising found along the way (bugs elsewhere, performance oddities) without 
  necessarily fixing it.
- **PR descriptions** (when asked): a Markdown file outside the repository covering everything on the 
  branch relative to `main` (`git log main..HEAD` plus uncommitted changes), with the sections Summary, 
  Breaking/Behavior changes (each quantified), Fixes, Internal changes, Tests, Verification,
  Deviations from the guidelines (if any), Open.
  Only claim test runs that have finished.

### Environment

- Keep scripts, environments, logs and serialized results outside the repositories (a scratch 
  directory); they are not kept between sessions, so recreate them as below.
- Scratch environment: `Pkg.develop` the local clones (SciBmad's `julia/`, BeamTracking, Beamlines, 
  AtomicAndPhysicalConstants, BatchSolve, FundamentalFrequencies, GTPSA, GTPSA_jll, 
  NonlinearNormalForm, TPSAInterface) and add BenchmarkTools, Profile, Test, DelimitedFiles (for 
  BeamTracking's own tests, its test dependencies: see `BeamTracking/AGENTS.md`). One environment 
  per Julia version.
- **Work in a `git worktree`** (outside the repositories) of the branch the work lands on (the
  open PR branch, or the release branch), with its own scratch environment developing it; for
  local commits, a new local branch (the PR branch may be checked out elsewhere). The clones in
  `~/.julia/dev` are shared with other sessions and may be on other branches or hold their
  uncommitted work: don't change their branches or files.
  Once your branch is merged and the target is pushed, remove your worktree and its local branch
  without asking. First check that the pushed target contains every commit (`git merge-base
  --is-ancestor <branch> origin/<target>`) and look at `git status --ignored`: git deletes ignored
  files without warning. Move results, logs or scripts that are still needed (e.g. named in a
  handoff) elsewhere. Never force it (`--force`, `-D`): if git refuses, ask. Leave worktrees you
  did not create alone.
- **Precompilation of SciBmad's workload is off in scratch environments** (it takes very long): 
  put `[SciBmad]` / `precompile_workload = false` in the environment's `LocalPreferences.toml`, and 
  run Pkg operations with `JULIA_PKG_PRECOMPILE_AUTO=0`. The dependencies keep their caches; 
  SciBmad itself then precompiles in ~45 s.
- SciBmad tests: `julia --project=<env> -e 'include("<worktree>/julia/test/runtests.jl")'`.
  The precompile workload (`@compile_workload` block in `src/SciBmad.jl`) exercises many more paths 
  (tracking with spin, `twiss` orders 1–2, `chrom`, spin, parametric normal forms): run its body as 
  a script after changes, inside the module (`using SciBmad; Core.eval(SciBmad, quote … end)`: 
  it calls `track!`, which SciBmad does not export). `experimental/` is not in the workload and 
  must stay out of it, but it must keep working (smoke test `Experimental.dynamic_aperture`, 
  `max_one_torus`).
- The previous release for comparisons: a `git worktree` of the last commit (outside the repo, 
  remove it when done) in its own environment with the registered versions it was written for 
  (e.g. SciBmad 0.6: BeamTracking 0.8.7, Beamlines 0.11, AtomicAndPhysicalConstants 0.11). In 
  older versions `n_steps` etc. were tracking-method fields and the element type was `LineElement`.
- Julia versions (`juliaup`): `+lts` (1.10, aarch64), `+release` (1.13), `+1.10.13~x64` (x86-64 
  under Rosetta, for x86 `code_native`; no substitute for x86 CI). CI of SciBmad and BeamTracking 
  runs `lts` and `1`; check both when allocations, inference or timings matter.
- Bmad/Tao for comparisons: `tao` from the Bmad distribution (e.g. its conda package),
  `tao -lat <file.bmad> -noplot -command "show universe; quit"` (tunes, chromaticities, `Alpha_p`
  momentum compaction, `Eta_p` slip factor, ...); `show lat -pipe ...` for tables (see the
  header of `test/runtests.jl`). Write the Bmad lattice to match the SciBmad one exactly (Bmad
  `k1` is `Kn1`).
- One SciBmad testset alone: copy the `@testset` block from `test/runtests.jl` into a script 
  starting with `using SciBmad, GTPSA, Test` and run it (the full file takes minutes). For a 
  negative control, run the same script with the fix reverted: copy the changed files aside,
  `git restore --source=<commit before the fix> -- <files>`, run, copy them back and check them with
  `git diff`. Not `git stash`: all worktrees of a repository share one stash list.
- In scripts, `2f0` is the Float32 literal 2.0, not `2*f0`.
- Reference source: `git clone --depth 1` of the `bmad-sim` repositories. Bmad's Fortran source 
  (`bmad-sim/bmad-ecosystem`, e.g. `bmad/low_level/track_a_rfcavity.f90`) is the reference for Bmad 
  conventions (see "References are not ground truth").

### Verification

- **Bitwise checks against the previous state:** a script that computes a fixed set of results 
  and `serialize`s them to a file given as argument; run it before the change (copies of single
  files, or a worktree of the last commit before it) and after, compare with `isequal` per case,
  and rerun the "before" once to make sure the results are deterministic. Taylor series (`TPS`) 
  are compared coefficient by coefficient (`[t[i] for i in 0:GTPSA.numcoefs(t)-1]`). 
  Package-specific recipes: `BeamTracking/AGENTS.md` (tracking), "SciBmad: verification" below.
- **Equivalence tests** are the strongest physics checks (e.g. an element with `n_slices = 2` 
  tracks and `twiss`es bitwise like two half elements). For a fix of a degenerate case, show that 
  the result is the limit of nearby non-degenerate cases (differences proportional to the 
  perturbation), plus a negative control.
- **Compare against the previous release** (see "Environment") for behavior that should not change, 
  and trace every difference to its cause.
- **Keep the expected numbers of existing tests.** Hard-coded results (from Bmad, or regression 
  values) are only meaningful if they come from an independent source, so never regenerate them 
  by rerunning the changed code. When a fix changes what an input means (a convention, a sign, a 
  default), change the test's inputs so that it describes the same physical setup, and check that 
  the old numbers then match bitwise (e.g. the RF phase fix swapped `AboveTransition` and 
  `BelowTransition` in `BeamTracking/test/lattices/sagan_cavity_lat.jl`). Change the numbers only if 
  the physics they encode was wrong, and then from an independent calculation, saying so to the 
  maintainer.
- **Performance:** alternate A/B runs in fresh processes at least twice and use the minimum 
  (`@belapsed … samples=7 evals=1`) for code that does not allocate (the tracking kernels). For
  allocating code (`twiss`, TPS) the minimum after a garbage collection depends on the live heap
  of the process, not on the code: a process that compiled more at run time collects less often
  inside the timed call (a `twiss` "1.36x slower from package images" was this, Dec 2026). Time
  such code in steady state (many calls back to back, collections included), report the GC time
  and the number of pauses with the times, and compare processes with similar heaps. Break a slow
  function into its phases and time each before optimizing. In profiles, garbage collection is
  attributed to whichever line allocates, so per-line shares of allocating code mislead: confirm
  with BenchmarkTools on the individual pieces, and measure the GC share with `@timed`.
- **A slowdown needs a mechanism before it is reported:** instruction counts (`perf stat` on
  Linux), allocations, GC time and pauses, run-time compilation (`--trace-compile`). Equal
  instruction counts with different times point to the environment (heap, GC, node), not the
  code. Settle a cause with a control that changes only it (e.g. a large unused array raises the
  live heap without changing any code).
- **Changes meant to cost nothing (refactors, image size): compare the machine code first, time
  second.** Timings cannot show a cost of 1-2%. The recipe (instruction mix per compiled method
  instance, its noise, GC frames), merging type variants and what a package image is made of:
  `agents/performance.md`.
- **Compile cost is performance too.** Users pay it on every first call and on every precompile 
  (the SciBmad workload needed 12 GB of memory before the integrators of BeamTracking were 
  restructured). For changes to inlining, `@generated` code, kernels or anything type-parametric, 
  also measure the first-call time in a fresh process and, when it matters, the precompile 
  workload (time, peak memory, size of the compiled binary; recipe in `BeamTracking/AGENTS.md`, 
  "Verification"), in a separate environment so the other scratch environments keep the workload 
  off. Keep runtime and compile cost in balance: prefer changes that reduce code size without 
  slowing the default paths, and report both.


## SciBmad

### Source layout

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

### SciBmad: verification

- Bitwise `twiss` suite (recreate as a script): ESR default and `rf_on=false, chrom=2` with 
  chromatic columns; an asymmetric FODO (two quads, sextupoles one tilted, a bend, a tiny skew 
  multipole) with all linear and de Moivre columns, `as_taylor_series=true`, order 2 with driving 
  terms, `chrom=3`, `base_cols=String[]`; the same with an RF cavity (6D: `phi3`, crab dispersion 
  `zx…`, H3/B3/E3, order 2); spin (`n0x…`, `nx…`, `as`) on the docs FODO with and without RF, orders 1 
  and 2; the three parametric normal-form cases of the precompile workload. Store each table column 
  and summary value (TPS as coefficient vectors).
- Column names that need specific settings: crab dispersion and `phi3`/H3 need synchrotron motion 
  (RF on); `h<ijklmn>` needs `order` ≥ total order − 1. A small ring with RF needs a sensible 
  synchrotron tune, and the `zero_phase` must match the ring's side of transition (a ring without 
  bends is below transition).
- Benchmarks: ESR `twiss(ring)` and `twiss(ring; rf_on=false, chrom=2, cols=["beta1", "dx", "dbeta1"])`, 
  `find_closed_orbit(ring)`, with `ring = include("test/lattices/esr.jl")`. `benchmark/benchmarks.jl` 
  (`SUITE`) has these plus FODO cases (order 2, spin, parametric); `.github/workflows/Benchmark.yml` 
  runs it for a PR and its base branch on the same runner (results in the job summary;
  AirspeedVelocity.jl, used before, cannot benchmark a package in a subdirectory). The script runs on both revisions, so it may only use API that exists in both 
  (check it against the base branch's environment). Locally: `include("julia/benchmark/benchmarks.jl"); run(SUITE)`.


### Working with subagents (AI agents)

Subagents load this core at their start and resend their whole context with every tool call, so
the cost of a subagent is (its start context + its output) x (its tool calls). Keep both small:
- The lead agent designs, decides and reviews; subagents are workers for steps that run in
  parallel and are independent (analyses, prototypes in their own worktrees and environments).
  Serial work (timing on a quiet machine, a fix, commits) stays with the lead or one worker.
- A brief is self-contained and short (goal, exact paths and commands, pass criteria, what to
  report). It names the one topic file the step needs; it never says "read the handoff and the
  AGENTS.md files first". Check every fact in a brief (variants, file versions, what earlier rounds
  measured) against the record before sending it: workers inherit the lead's mistakes.
- Before fanning out: check the preconditions (cluster maintenance, quotas and concurrency limits
  of CI runners, permission for every remote step, load on a shared machine), build the
  infrastructure and any shared harness serially and pass one small pilot run, then submit in
  priority order (the blocking items first).
- Outward-facing actions belong to the lead: pushing a worktree branch as allowed in "Mindset";
  publishing and creating repositories only with the maintainer's approval. A brief may use only a
  channel the maintainer approved for agents, named with its limits.
- Choose the model and effort per step: running briefed scripts and reporting numbers (a cheaper
  model, low effort); implementing or analyzing (the lead's model, medium effort); adversarial
  review of physics claims (high effort). Read-only searches: an agent type without project
  instructions (Claude Code's Explore).
- Workers keep their context small (logs to files, `tail`/`grep`, several steps per call) and
  return structured results; the lead keeps the record (handoff file, topic file). One writer per
  file: never two concurrent agents or workflows editing the same file. Subagents return their
  reports as text; the lead saves them.
- Never message a running agent of a workflow (Claude Code's `SendMessage`): it starts a second
  copy that edits the same files. Message an agent only after it has stopped; unfinished agents
  of a workflow that were never messaged restart from their saved state when it is resumed.

## Topic files (`agents/`)

| File | Read when working on |
|---|---|
| `agents/twiss.md` | `twiss` (phases, orders, fixed point, `initial`, `r`/`m` columns, table), columns and their physics, NonlinearNormalForm |
| `agents/matching.md` | `src/match/`: `optimize!`, lazy sources, GN/LM/CMAES, knobs, the engine, tolerances |
| `agents/status.md` | tracking, `track`, closed orbit, dynamic aperture, contexts, trombones, precompile workload, measured performance and history, open items |
| `agents/performance.md` | refactors meant to cost nothing, compile cost, package image size |
| `agents/docs.md` | documentation pages, docstrings, notebooks, the Julia and Python versions of the pages |
| `agents/python.md` | PySciBmad (`python/`) |
| `agents/distribution.md` | the conda distribution, releases, version coupling |

