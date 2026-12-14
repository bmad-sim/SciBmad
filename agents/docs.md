# Writing docs

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when working on documentation pages, docstrings, notebooks or the Julia/Python versions of the pages.
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

### Writing docs

This is how the maintainer wants documentation written. It was worked out page by page with them
(Nov 2026), above all on `docs/src/twiss.md`, which is the model page: read it before writing a
page. The maintainer rejected several drafts before this; the rules below are what made the
difference. Docstrings follow the same rules.

**The goal.** Two readers must both be served. A newcomer, who knows nothing about SciBmad's
internals and often little physics, must be able to follow from top to bottom. An expert, who
reads every word, must not find any statement imprecise, awkward or slightly wrong. Keep the
physics light, but every nuance correct. Text that reads like generic AI output (long sentences
of clauses chained with commas, semicolons and colons; vague words; explanations of everything
up front) is rejected: the maintainer said such a paragraph made them feel their "brain
dissociating".

**Structure of a page** (as `track.md` and `twiss.md`):
- A short introduction: what the function or feature is for, in one or two paragraphs. Not a
  summary of every option.
- Then a `Basics` section that starts with the simplest call and its output, and only then
  explains that output (what is shown, what it means, how it was computed).
- Every further section starts with an example of its case, then explains it, then shows the next
  complication. Never explain all concepts up front and give the examples afterwards: the
  maintainer asked twice to "break up the paragraphs around the whole page for a simpler build
  up".
- Ideas go where they are first needed. E.g. on `twiss.md` the modes are introduced in Basics
  where `q1`/`beta2` first appear, `chrom` in the chromatic section, `initial` in Open lines,
  `start`/`stop` in their own section after Open lines (because its open-line example uses
  `initial`).
- Lists of options, columns, values or rules go in a table or a bulleted list, not in one long
  sentence. The `{docstring}` reference goes at the end of the page (or of its section).

**Sentences and paragraphs.**
- One idea per paragraph. Short sentences. Avoid chains like "A, so B; C (D), and E: F".
  Rejected example (the location rules on `twiss.md`): "An element gives one value, so it must be
  in the beamline once (else it is an error); in a vector, `tw.beta1[[d]]`, it gives one value
  per placement, in beamline order. Names, vectors and ranges always give a vector. The end of
  the beamline is like a zero-length element: ..." Accepted: "If an element is placed more than
  once in the beamline, `tw.beta1[d]` is an error, because it is not clear which placement is
  meant. `tw.beta1[[d]]` gives the values at all of them. Names, vectors and ranges always give a
  vector, even if they match only one location." (and the corner case left to the docstring).
- No vague words or placeholders: "the central one", "stuff", "etc." for something that matters.
- Say *why* where it helps the reader decide (e.g. "the chromaticities need a beam without
  synchrotron motion, in which δ stays constant").
- Keep the tone of the surrounding pages. Don't add exclamations or marketing.
- Describe the physics and the method where the reader needs them (what `twiss` computes and
  how), but not software internals: say what a feature does for the reader in plain words (e.g.
  "with 32-bit coordinates all numbers in the tracking are 32-bit", not how they are lowered).

**Precision.** Every statement must be exactly true, including its scope:
- Name the conditions: tunes exist only for periodic beamlines (an open line has phase advances);
  the normal-form motion is "a rotation in each mode (a damped one with radiation damping)";
  "rotation by the tunes" is wrong at higher orders (the angle depends on the amplitude); the
  actions J "measure" the amplitudes (they are not the amplitudes); resonance driving terms are
  part of the nonlinear motion, not "a dependence on the amplitudes".
- Describe what the code really does. `twiss` does not "bring the map to normal form": it finds
  the closed orbit, computes the map once through the beamline as a Taylor series, computes its
  normal form (tunes and normalizing map), then tracks the normalizing map through the beamline
  and computes the lattice functions from it. Read the source before describing a method.
- Never overclaim. Measure before stating ("more knobs than targets: the knobs change as little
  as possible" was false for the default solver), and quantify approximations ("hardly depends on
  the misalignments (here 2e-4 of its size)" instead of "does not depend").
- Distinguish derivatives from Taylor coefficients, a column from a summary value, the stored
  value of a parameter from a derived one.
- Every number has its units; every printed value in a comment matches the output.

**Terminology** (use consistently on every page and in docstrings):
- "Twiss parameters" are only β, α and γ = (1+α²)/β. Phase advances, dispersion, coupling and
  tunes are not: say "lattice functions", "optics", "linear optics", or "what `twiss` computes".
- "Periodic" (or "closed") beamline, never "ring" for it: one cell of a ring can be analyzed as a
  periodic beamline by itself. "Ring" only for an actual ring. Open line: a transfer line, or a
  section of a ring given starting values.
- "Summary values" for the values for the whole beamline (`tw.q1`, `tw.etac`, ...); "columns" for
  the table; "normalizing map"; "mode 1 (horizontal-like)", "mode 2 (vertical-like)", "mode 3
  (longitudinal-like, synchrotron motion, only with RF cavities)".
- δ is the relative momentum deviation, the coordinate `pz`. "Branch" coordinates: a `Beamline`
  is a branch of a lattice (Beamlines' `Branch`), so the term is kept on the physics pages.
- One name per concept on a page; define it once.

**Nothing before its introduction.** Read the page in order and check that every term, keyword
argument, function, variable and symbol is introduced before it is used, in text and in code
cells (found on `twiss.md`: `chrom` used in a cell before it was explained, `rf_on`, "the map",
γ in `etac` (say "the Lorentz factor"), "invariant spin field"). Don't reuse a variable name for
something else later on the same page (`twc` was the chromatic table and later a cell's table;
redefining `qf` in a later section changed an earlier example's digits): give new objects new
names (`qa`, `twcell`, `thincell`). A later section may use objects from Basics.

**Examples (code cells).**
- Physically sensible values. Checked cases: an RF cavity with a realistic voltage for its length
  and a frequency that is a harmonic of the revolution frequency (`harmon=15`); `dE_ref` equal to
  the energy gain (the old example had 100 times the voltage); "another species" with the same
  sign of charge as the reference (muons in an electron ring, not positrons).
- The plain call, with the result in a comment next to it (`tw.beta1[qd] # 6.695 at the beginning
  of qd`). Round comment values to what matters (4 digits) unless the digits are the point. No
  helper functions; plain `for` loops, not `foreach(...) do`.
- Use the `remove-cell` tag only for setup the reader does not need (and save and restore real
  values there, never hard-code numbers that can drift).
- Prefer an example that also checks something independent where it is cheap (e.g. `fma.md`
  compares NAFF of tracked particles with the tune of `twiss`; `twiss.md` compares the `h3000`
  column with the thin-sextupole formula).

**Verify every claim.**
- Run every code cell of a changed page as a script (`awk` the `{code-cell}` blocks; to print the
  commented values, wrap each commented expression line in `println`), and compare every number
  in the text and comments with the output.
- Check every statement by running it, including "X cannot be done" and "X is an error", and
  check against the source that it is what happens and why (e.g. that the parent element of a
  placement errors for another reason than the one the test comment claimed).
- Check physics against an independent result: finite differences (with a convergence check in
  the step), tracking (orbits at ±δ, NAFF), Tao/Bmad, analytic formulas. Record the facts and
  numbers in this file (a physics guide is planned: keep derivations, conventions and measured
  facts here, e.g. the fixed-point refinement of `twiss`, the RF phase convention, the slip
  factor, the `h` columns, the detuning check against NAFF).
- Check docstrings against the code while documenting (`phase_trombone!` described its stored
  parameters wrongly) and fix them in the same round. Bugs found this way are fixed with a test
  and a negative control (or reported when they need a decision), not documented around. When
  the maintainer decides a behavior is intended (e.g. a knob replaces a deferred expression, as
  setting the parameter does), document it as the rule.
- Say in the report what was verified and how, and what was not (e.g. CUDA could not be tested).

**The maintainer's own edits.** They often edit a page while it is being reviewed. Their wording
is the source of truth: keep it, build around it, and only fix what is wrong (a typo, an inverted
condition such as "mode 3 if no RF cavities", a missing word) and say so in the report. Rewrap
their lines to 100 characters without changing words. When told "do it like I would", apply all
of the above to the whole page, not only to the paragraph mentioned.

**Process for a page.**
1. Back up the page to the scratch directory.
2. Read it in full as a newcomer and as a careful reader; list every problem (wrong, unclear,
   used before introduced, terminology, overclaims, examples that are not physical).
3. Run its code and check its claims (above), including against the source.
4. Rewrite: keep correct text unless the structure or style rules require a change; then reread
   the whole page imagining the maintainer's objections (run-on paragraphs, explanations before
   examples, undefined terms, awkward wording for experts, vague words, "ring" for periodic, a
   misused "Twiss parameters", an unverified number) and fix them.
5. Rerun the code; check line lengths (≤ 100 characters except tables); check links and labels
   with Sphinx (below).
6. Report concisely: what changed and why, what was verified and how, what is open.

**Mechanics.**
- MyST heading anchors are off: link to `(label)=` targets (`[Open lines](#twiss.open)`), and
  give sections that are linked to a label (`(twiss.orders)=`). Link to a page by file
  (`[Twiss](twiss.md)`) when its label has the page's name (`(twiss)=`): `#twiss` is ambiguous.
- Pages with code cells have the jupytext front matter and the `remove-cell` setup cell (see
  `twiss.md`).
- Check links, labels and MyST syntax with Sphinx alone, without executing code and without
  touching `docs/Project.toml` or the user's kernelspecs (which `docs/build.py` changes): a venv in
  the scratch directory with `docs/requirements.txt`, an `rsync` copy of the repository, and
  `sphinx-build -b html -D nb_execution_mode=off -q . <out>` in its `docs/src`. Only the
  `{docstring}` lookups warn then (they need the docs' Julia environment). For the full build
  as CI runs it (every page executed, docstrings, Documenter), run `docs/build.py` on an `rsync`
  copy that is made a throwaway Git repository (`git init`, `remote add origin` the GitHub URL, one
  commit: Documenter needs it), with `PATH` starting with a directory holding `pip` and
  `sphinx-build` of the venv and a `julia` script that execs the Julia 1.13 binary by its full
  path (CI uses Julia `1`; a script calling `julia +release` finds itself and loops), with
  `JUPYTER_DATA_DIR`/`JUPYTER_PATH` in the scratch directory (the IJulia kernel goes there), and
  with the local clones developed into the copy's `docs` environment first (unregistered
  versions). Nov 22 2026: builds; the only warning is the highlighting of the intended error's
  traceback on `tracking-methods.md` (relaxed mode, cosmetic). The `{docstring}`
  directive evaluates the name in `Main` after `using SciBmad`: unexported names need the module
  (`{docstring} SciBmad.value_and_jacobian`).
- Every name used in examples must work as written after `using SciBmad` (unexported functions
  are written with `SciBmad.`, e.g. `SciBmad.value_and_jacobian`, which is not exported because
  DifferentiationInterface exports a function of the same name).

**Julia and Python versions of the pages** (`docs/_ext/dual_language.py`, Nov 2026): the site is
built twice from the same pages, Julia at the root and Python under `python/` (`sphinx-build -D
docs_language=python`, done by `docs/build.py`), with a "Julia | Python" switch in the top bar
(`_static/language-switch.js`: same page and section, the choice remembered in localStorage).
- Every Julia `{code-cell}` is followed by its Python version, a `{code-cell} python` (also the
  hidden `remove-cell` setup cells); a ```` ```julia ```` block by a ```` ```python ```` block.
  The Python build fails on a Julia cell without one (unless tagged `julia-only`).
- Text for one language: `:::{only} julia` / `:::{only} python` blocks (the closing `:::` alone on
  its line, and no headings inside: headings stay the same in both versions), inline
  `` {jl}`code` ``/`` {py}`code` `` (code) and `` {jltext}`...` ``/`` {pytext}`...` `` (text).
  In the Python build, `` `true` ``, `` `false` ``, `` `nothing` `` in inline code become `True`,
  `False`, `None` by themselves; `docs_python_rewrites` in `conf.py` maps paths (the tutorial's
  `lattices/05-ring.jl` -> `lattices/ch05_ring.py`, `examples/julia/` -> `examples/python/`).
- The Python version talks to Python users as the Julia version talks to Julia users
  (maintainer, Dec 3 2026): it shows how to do things in Python, at the same ease, and never
  compares with Julia ("as in Julia", "in Julia `x[turn=n]`", "Julia's `@knob`"). Python users
  do not know Julia and should not need to. Julia is named only where the reader must act on it
  (callbacks are Julia code, `sb.julia.package`, the speed of Python functions in `sb.DefExpr`).
  The Julia-to-Python rules and the interface's internals are on `developers.md` ("For
  Developers", in About), not in the user pages; the page "SciBmad from Python" and the
  tutorial's Python appendix were removed for this. Installation: conda or pip, not both.
- The Python examples follow PySciBmad's rules (`docs/src/developers.md`, "What Python Writes
  Differently"): `import scibmad as sb`,
  `with sb.elements():`, `sb.Knob(qf, "Kn1")`, `res.x(turn=3)`, `-1` for `end`, `0:1.23` for an
  s-range, `"exit"` for `:exit`, `sb.optimize`, `sb.sum(sb.abs2, exprs)` for a sum of squares,
  NumPy, Matplotlib (`matplotlib.figure.Figure`, which a notebook shows once when it is the cell's
  value), `np.random.default_rng` (not Julia's RNG; no prose quotes the random numbers), except
  where the result must equal Julia's: `CMAES(rng=sb.julia.package("Random").Xoshiro(1))`.
- Check a page's Python version by running its cells as a notebook would, against the Julia
  output: every page and the whole Ring Design tutorial gave the Julia numbers (bitwise where
  compared: the chapter 14 lattice, all matched knobs and columns; Dec 2 2026, for 0.9: every
  number the Python cells print appears in the Julia output of the same cell, to the digits
  shown, on the optimization pages (CMAES runs with `Xoshiro(1)` included), the dynamic
  aperture, quickstart, parametric normal form and tutorial pages). Recipe (scratch scripts):
  apply `transform(text, "python")` of the extension, `exec` each python cell, `eval` the last
  expression; and build both versions with Sphinx without execution (no warnings besides the
  docstring lookups).
- The example notebooks have Python versions in `examples/python` (each built from the Julia
  notebook: its markdown, Python code; executed with nbconvert and `SCIBMAD_JULIA`/
  `SCIBMAD_PROJECT` set). The tutorial's lattices are the Python package
  `docs/src/ring-design/lattices` (`ch01_fodo.py` ...).
