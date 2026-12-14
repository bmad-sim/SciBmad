# Performance: machine code, compile cost, package images

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when working on refactors meant to cost nothing, compile cost or the package image size.
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

- **Changes meant to cost nothing (refactors, image size): compare the machine code first, time
  second.** Timings cannot show a cost of 1-2%: short runs spread by ±5% between fresh
  processes (ESR, 1-100 particles, quiet machine), so rounds of A/B timing stay ambiguous and
  invite explaining real costs away as noise. The machine code answers it exactly:
  1. In a fresh process per revision, run the same calls (e.g. prepared ESR tracking of Float64
     and Float32 bunches whose sizes reach every code path), then collect every compiled method
     instance the change can affect and count the instructions of each, per function name:
     ```julia
     using MethodAnalysis, InteractiveUtils
     for mi in methodinstances(BeamTracking)  # also the extension module
       occursin("VecRange", string(mi.specTypes)) || continue  # the instances touched
       st = mi.specTypes; io = IOBuffer()
       code_native(io, st.parameters[1].instance, Tuple{st.parameters[2:end]...}; debuginfo=:none)
       # add the mnemonics of `io` (first word of each instruction line) to mi.def.name's counts
     end
     ```
  2. Compare the counts per function between the revisions. The same mix means the same work
     (only registers or order may differ). For a function that differs, dump its code with
     `debuginfo=:source`, attribute each instruction to the innermost `@ file:line` above it, and
     compare per line: that names the source line (e.g. +67 integer multiplies at `int.jl:88`
     were index arithmetic). An extra `blr` at the function entry with hundreds more `ldr`/`str`
     is a GC frame: the function now keeps GC roots across its calls. Two processes compiling
     identical code differ by noise: one `stp` against two `str` (the same stores, paired or
     not), and `movk`/`mov`/`orr` counts (a 64-bit address takes 1-4 instructions depending on
     its bits, which change between processes). So compare the mnemonic mix, not only the
     totals, and run the baseline in the same session. MethodAnalysis 0.4.13 does not load on
     Julia 1.13: there, walk `names(mod; all=true)`, `methods` and `Base.specializations`.
  3. Compare every layer. Entry points can be thin wrappers around non-inlined bodies
     (BeamTracking's `_generic_kernel!` calls `__generic_kernel_noramp_body!`,
     `integrate_steps!`, ...); comparing only the wrapper once showed "identical" code that was
     not. Helper instances that inference created but that are inlined everywhere (small
     `@inline` functions) appear in the list: leave them out of the totals.
  4. Time only what the comparison leaves open (a different algorithm, or the same instructions
     with an unexplained timing difference): targeted cases, rotated orders (A S S A A S, three
     runs each, minimum and median), and a control that separates code from placement, e.g. the
     same case with the changed path switched off (`use_explicit_SIMD=false`), or padding the
     JIT with unrelated compiled functions before the run (±1% on ESR).
  Costs found this way that timing had left ambiguous (Dec 13 2026, BeamTracking): `GC.@preserve`
  around SIMD loads made `integrate_steps!` keep GC roots (+4% instructions, one more call), and
  a struct built per iteration and passed to a non-inlined call was written to the stack on
  every call (~5 ns, +5% for two particles); built inside the callee it cost nothing.
  The rule behind both: a struct holding references (arrays, closures) that a function builds
  and passes to a call that is not inlined needs a GC frame in that function (a call at its
  entry, zeroed root slots, pushing the frame: ~30 instructions per call; +7% for one particle
  when the chain loop of BeamTracking got one). Build such structs where a frame already exists,
  or inside the callee, and pass the ones you received on unchanged.
- **Merging type variants** (e.g. making a `Val` a value so that two compiled kernels become one):
  it pays only where the variants share code. Measure the native size for every number type the
  workload compiles (Float64/Float32 lanes, TPS, Duals), the compile time of the merged function
  (one function holding two different code paths compiled 14-28% slower than the two), and the
  SciBmad workload image and first calls: native code of one type can shrink while the image grows
  (inlined dead branches and many small specializations store inferred code; BeamTracking
  `AGENTS.md`, "One edge kernel for both ends": 817 -> 1008 MB for a variant whose native code was
  as small as intended).
- **What a package image is made of** (measured Dec 13 2026, SciBmad with its workload, Apple
  M4). Machine code is small: `size -m <image>.dylib` gives `__text` 15.3 MB (Julia 1.10, image
  453 MB) and 17.2 MB (1.13, 330 MB). The rest is serialized compiler data. On 1.10 it is mostly
  the compressed typed IR that Julia keeps for every compiled specialization with a concrete
  signature, inlineable or not, with the code of every function inlined into it: an `@inline`
  helper is stored once on its own and again in each caller's IR. 75% of those bytes are line
  tables (3.3 M statements, 9.7 M line-table entries: each inlined layer adds entries per copy),
  measured by recompressing each `CodeInfo` with a one-entry line table. On 1.13 the stored IR is
  far smaller (BeamTracking 187 -> 31 MB) and line information moved to a separate `debuginfo`,
  so the same change can save 10x more on 1.10 than on 1.13 (a step kernel taken out of line:
  21.9 vs 1.9 MB): measure both. Tools: PkgCacheInspector `info_cachefile` (v1.1 reads 1.10
  images, v1.3 is needed for 1.13), the image size from `Base.compilecache`, and
  `Base._uncompressed_ir(method, ci.inferred)` / `ccall(:jl_compress_ir, ...)` for the IR itself.
  `code_typed` returns `CodeInfo => type` pairs and has no line table unless
  `debuginfo=:source`.
- **Timing with GC off** separates compute from garbage collection where both versions
  allocate the same bytes (`@allocated`): `GC.gc(); GC.enable(false); t = @elapsed f();
  GC.enable(true)`, minimum of 9. Dec 13 2026: the twiss helpers taken out of line (SciBmad#213)
  measured `twiss` +1% with GC on, level with GC off (table phase -0.4 to +0.8%); the GC
  share of the table phase varied by ±20% between runs.
- **Profiles of host-side code compare inclusive samples per function, inlined frames
  included** (`Profile.getdict` lists them): a slowdown of `prepare` was attributed to the two
  helpers whose samples rose from ~5 to ~60 (BeamTracking#411), where the image breakdown
  could not say which.
