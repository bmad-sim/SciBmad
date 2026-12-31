# PySciBmad

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when working on the Python package (`python/`).
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

## PySciBmad

`python/` of this repository (its README describes the layout). It was the repository
bmad-sim/PySciBmad until Dec 2026 (moved with its history; its PRs are `bmad-sim/PySciBmad#n`).
One PR changes SciBmad and its Python side together; `.github/workflows/Python.yml` tests the
package against the checkout, and `docs/build.py` installs it from `python/`. Both are
GPL-3.0-or-later (maintainer, Dec 2026; SciBmad.jl was LGPL-2.1-or-later, and PySciBmad's LICENSE
file was the LGPL-2.1 text while its metadata said GPL-3.0-or-later). Facts and decisions
(Nov 2026):
- Generic: no list of SciBmad's API. Proxies by category of the Julia value (number-like when
  `+(::T, ::Float64)` exists, array, collection, function/type, module); attributes are Julia
  properties, `obj[...]` Julia indexing (negative integers from `end`, `sb.end`/`sb.begin`,
  slices of floats are s-ranges), `obj(...)` a call, or indexing with keywords when the value is
  not callable. Julia arrays of plain numbers are NumPy arrays (CPU: views of Julia's memory);
  other arrays index from 0 like NumPy. Beamline indexes, particle numbers and the entry of
  `Knob(obj, prop, i)` stay Julia's (from 1): translating them would need knowledge of every
  index-like value (e.g. `beamline_index`) and break with new ones (decision to confirm).
- Strings are passed as Symbols where a function has no String method (`callfunc` in
  `_glue.jl`: retry on a MethodError of the called function, or a keyword TypeError).
- `sb.DefExpr(f)` calls `f` once with symbolic context variables (`ctxvar`) and keeps the Julia
  `DefExpr` built by the operators: no Python at evaluation (traced and Julia closures gave
  bitwise equal tutorial results); `math.*`, `if`s, `np.clip` fall back to calling Python.
- Display: `show` with `IOContext(:python => true)`; SciBmad uses it for its hints of indexing
  with keywords (`_kwindex` in `track.jl`: `x(turn=n)` for Python, unchanged in Julia).
- Runtime: the Julia is chosen at `import scibmad` (explicit, env vars, config, juliacall's env
  vars, the conda distribution in the environment, the downloaded distribution, juliapkg).
  juliacall's Python package must be PythonCall's exact version (an assert): for a given project and
  the distribution, the copy in PythonCall's `pysrc` is put first on `sys.path`.
  `PYTHON_JULIACALL_HANDLE_SIGNALS=yes` by default: without Julia's signal handlers, any second
  Julia thread (threads > 1, and the wait thread of Metal.jl) crashes the process at a GC safepoint
  (SIGBUS in `ijl_process_events`, seen with the GPU dynamic aperture). Julia's SIGINT handler would
  then end the process on Ctrl-C (in Python code too), so Python's handler is put back after Julia
  starts: Ctrl-C raises KeyboardInterrupt when Julia returns (checked both ways). juliacall's
  IPython extension is not autoloaded (scibmad redirects Julia's stdout to the notebook itself,
  flushed after each cell; 90 kB of progress lines checked).
- The SciBmad distribution needs two PythonCall patches to be started from Python
  (`distribution/meta/patches/PythonCall`: `src/Core/stdlib.jl`, `ROOT_DIR` baked in;
  `src/C/C.jl`, no bundled Python when embedded). Tested on a hard-linked copy of the installed
  0.6 distribution.
- pip installations download the distribution (Dec 3 2026, maintainer: a pip install must not
  compile SciBmad, whose precompile needs 12-15 GB; `_runtime.py`, "Downloading the SciBmad
  distribution"): on the first use (`start()`, not at import), the conda package of the platform
  from the GitHub release `v{SCIBMAD_VERSION}`, found with the index `scibmad-<v>-index.json`
  that Release.yml attaches (file, sha256, size per conda platform; merged with the index on the
  release, so rebuilding some platforms keeps the others), else from the conda channel (only the
  newest releases). Unpacked with `zipfile` + `compression.zstd` (3.14) or `backports.zstd`
  (a pip dependency below 3.14) + `tarfile` (`filter="data"`, checks by hand where Python lacks
  it) into `distributions_dir()/<version>` (`~/.local/share/scibmad-dist`, short for Windows'
  259 characters: the payload's longest path has 160), renamed into place (no lock: concurrent
  processes each download, the first rename wins; retried on Windows). The package is
  relocatable (the recipe turns relocation and prefix detection off). PyPI wheels were the
  alternative: rejected for PyPI's limits (100 MB per file, 10 GB per project by default; ~1 GB
  per file needed), no symlinks in wheels, a copy per venv. A 404 for the index (version or
  platform not published) falls back to juliapkg with a notice; an unreachable release is an
  error (not a silent 12 GB compile). `SCIBMAD_DOWNLOAD=no`/`config --download no`,
  `SCIBMAD_DISTRIBUTIONS`/`config --distributions`, `SCIBMAD_DIST_URL` (tests, mirrors).
  macOS: files written by Python carry no quarantine mark (checked: `urllib`, `gh` downloads and
  the unpacked tree), so Gatekeeper does not check them; `julia` is signed by the Julia project,
  the pkgimages ad hoc by the linker; the marks are removed if the download has one. Measured
  (macOS arm64 package of the Release run on #183, SciBmad 0.8.0, local server): download +
  unpack + start + `using SciBmad` 33.6 s, 2.7 GB, nothing compiled into the user depot, first
  `twiss` q1 equal to the conda-style run. Tests `tests/test_download.py` (local HTTP server, fake
  packages; one negative control per safeguard fails one test each).
- 0.9 (Dec 2 2026, PySciBmad branch `scibmad-0.9`): `sb.optimize` (alias of `optimize!`;
  `sb.match` is gone with `match!`). Keyword arguments and properties named like a Python
  keyword take a trailing underscore (PEP 8), `sb.CMAES(lambda_=8)` (`_julia_name` in
  `_core.py`). The quantities of a lazy dynamic aperture (`_DAExprColumn`, e.g. `lda.area`) are
  arrays for Python (`LAZY_ARRAY` in `_glue.jl`), so they index from 0 like the NumPy arrays of
  `dynamic_aperture`'s result (`lda.area[0]` is `da.area[0]`); before, they took Julia's indexes.
  SciBmad takes for Python: fidelity levels as dictionaries with String keys (`_fidelity_level`),
  `CMAES(weights=...)` as a matrix with a weight vector per row (a Python list of lists is a
  matrix). `pareto_front(res).index` holds Julia row numbers of the archive (from 1): the docs
  use `.x` and `.f` (decision to confirm with the other index-like values above).
- `with sb.withvalues(obj, ...)`: Beamlines' private values, kept in a `contextvars.ContextVar` and used for
  every call of Julia in the block (`_core._call`, `PySciBmad.within`), but not for one from a Python function
  that Julia called in the block, which has the values of that place (e.g. those `optimize!` tries). Other
  Python threads can call Julia (`python/tests/test_threads.py`), one at a time (GIL): without `_runtime._outside_julia`
  Julia's garbage collector would wait for ever for the main thread, which it takes as running Julia code.
  `_core._IN_JULIA` lets only one thread in: while Julia calls back to Python (an error, a Python function), Python
  can go on with another thread, whose garbage collection would then wait for the first one. So every call of Julia
  goes through `_core._call`, `_jcall`, `_core.G` or `_core.jl`, and reading a value of juliacall (`np.asarray(v)`,
  `str(v)`, `iter(v)`: they enter Julia too) goes through `wrap` or has `with _IN_JULIA`. A missing lock shows only once
  in ~50 runs, but within seconds with `sys.setswitchinterval(1e-6)` (`test_reading_in_python_threads`).
- **Windows, end of the program:** Julia's exit hook stops the other threads. One that is just ending is then stopped in
  Julia's clean-up of it (DllMain, with Windows' loader lock), and `ExitProcess` waits for that lock for ever. Before
  Python 3.13, `Thread.join()` returns before Windows has ended the thread, so this was the rule after an error in a
  thread (12 of 12): `_windows.py` waits for these threads. Daemon threads that still call Julia at the end can hang on
  every version of Python. A bug of Julia (1.13), not reported yet.
- Tests: `python/tests` (each feature against Julia), with `SCIBMAD_JULIA`/`SCIBMAD_PROJECT`
  pointing to a Julia project with the dev'd packages and PythonCall. In this sandbox, Pkg
  operations that need the network hang when run in the background: run them in the foreground.
