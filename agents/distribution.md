# Distribution, releases and coupled versions

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when working on the conda distribution, releases or version bumps.
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

The conda channel is the organization `scibmad-forge` on anaconda.org (`CHANNEL` in Release.yml;
since Dec 3 2026: the login of the old `bmad-sim` organization there is lost, and it keeps 0.6.0).
conda-forge's `scibmad` 0.1.0 is an unrelated old Python wrapper (conda-forge/scibmad-feedstock).
The Distribution's bundled packages are stdlibs, and Pkg ignores registry compat on stdlibs it
cannot upgrade: until 0.9.1 build 1 `add Metal` installed Metal 1.12.1 (needs
KernelAbstractions 0.10) next to the bundled 0.9.48, which failed to load.
`distribution/meta/pkg_bundled.jl` makes Pkg enforce that compat and adds a note to resolver
errors naming the bundled packages. `startup.jl` includes it, and pyscibmad too: Julia started
from Python (juliacall, embedded) does not run `startup.jl`, so before pyscibmad 0.9.1.post1
neither this nor the emptied list of upgradable stdlibs (#189) applied from Python.
`meta/test_gpu_packages.jl` checks it on every build (Release.yml) and every week on the
published releases (GPU.yml, from Python).
In 0.9.1 build 1 every CPU kernel (so `twiss`) failed outside the build runner: KA 0.10.9 keeps
PoCL's path in a `const`, precompiled on the runner (`distribution/README.md`, "Patches", has the
patch). The Release test passed because the payload was still in place; it now moves the payload
away and runs `meta/conda/recipe/test_package.jl` (twiss and a CPU kernel). Any `const` holding
a JLL path or a depot path breaks the same way: look for them when bundling a package.
Turing is not bundled since 0.9.1 build 1: DynamicPPL ≥ 0.35 allows only KernelAbstractions
0.9 (weak compat), which held the bundle at 0.9. ChangesOfVariables, DensityInterface and Extents
(weak-dependency triggers that came with Turing) stay bundled: without them precompiling the
bundle fails (`KeyError` for ChangesOfVariables in `Base.Precompilation`, Julia 1.13.4; cause not
found). Before bundling a package, check that Metal and CUDA still resolve against the bundle
(`Pkg.add(...; preserve=Pkg.PRESERVE_ALL)` on a copy of its project).
Versions since Dec 2026: SciBmad.jl, the distribution (SciBmad's version + conda build number;
rebuilds are tags `distribution-v<version>-<build>`) and pyscibmad (SciBmad's version or
`.postN`; tags `python-v<version>`; `SCIBMAD_BUILD` in `_runtime.py` is the lowest distribution
build it downloads) are released separately; `docs/src/developers.md`, "Making a Release".

Versions are coupled: SciBmad 0.9.0 (as 0.8.1) needs BeamTracking 0.10.4, Beamlines 0.14.1,
AtomicAndPhysicalConstants 0.12, NonlinearNormalForm 0.5.5, GTPSA 1.5.6, TPSAInterface 0.3.1,
BatchSolve 0.1.10, FundamentalFrequencies 0.1.2 (SciBmad 0.7: BeamTracking 0.9, Beamlines 0.12).
BeamTracking 0.10.3 works with Beamlines 0.13 and 0.14 (its batch, time and Exact tests pass with
0.13.0, Nov 22 2026). Release order (Nov 30 2026): BeamTracking 0.10.4 (PR #405, merged,
registration requested) and BatchSolve 0.1.9 (PR #41, merged), BatchSolve 0.1.10 (Metal extension,
`stalltol`: PR mattsignorelli/BatchSolve.jl#42, open Dec 1), then SciBmad 0.8.1 (PR #176, open;
0.8.0, BeamTracking 0.10.3, Beamlines 0.14.1 and BatchSolve 0.1.8 are registered).
