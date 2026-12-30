# `twiss`, its columns and the normal form

Part of the SciBmad agent guide: `AGENTS.md` at the top of the repository is the core (rules,
environment, verification) that every session loads; this file is read when working on `twiss`, its columns, `TwissExpr` columns or NonlinearNormalForm.
Sections quoted by name ("Verification", "twiss 4.", ...) are in the core or in another file of
`agents/`.

### `twiss`

**Truncation orders (0.10).** `chrom=n` is the number of δ derivatives of every quantity (default 0),
`order` the order in the phase space variables. Measurements below that are dated before Dec 2026
use the old meaning, the order of the map in δ: their `chrom=n` is `chrom=n-1` now. Each column gives
its orders (v, d, s) (`_col_orders`: v in the variables, d in δ, s in total), the columns of a table
the largest of each (`_twiss_auto_orders`), and `order`/`chrom` only raise them (`_explicit_orders`:
(order, chrom+1, order+chrom), as the dispersion and the slip are δ derivatives themselves).
`_twiss_tpsa` makes `Descriptor(5, v; np=1, po=d, to=max(v, d, s), no=[v, v, v, v, 1, d])` from them for a
coasting beam (δ is its parameter, the 6th differential), `Descriptor(6, max(v, s))` with
synchrotron motion. A user's `tpsa` replaces all of this. A term that the TPSA does not resolve is
an error (`_term_orders`, `_has_orders`).

1. `co_and_coast`: closed orbit and coasting check (`find_closed_orbit`).
2. Locations (`src/locations.jl`): `_at_locations` gives the rows (the locations of `at`), and
   `_location_info` the `s`, name, kind and tracking step (`step_save`) of each, plus the
   beginning and the end of the beamline, which are always tracked (`include_start`/`include_end`
   say whether they are rows). **The callback count per element must match BeamTracking
   exactly:** it is `n_slices*n_steps` (`UniversalParams`, `n_steps` per slice) for every
   element. BeamTracking guarantees it: elements tracked in one step (patches, maps,
   SaganCavity) error for `n_steps > 1` or `n_slices > 1`, and Beamlines forces
   `n_steps = n_slices = 1` for zero length.
   Verified per element with a counting callback on mixed lines and ESR.
3. Tracking with `track` (`_twiss_track`: `_track` at the rows, `save_reference=true` so that all
   of `twiss`'s tracking compiles the same kernels; the Bunch `t_ref = zero(s[1])` holds parametric
   lengths). All transverse variables at the total order (`_check_cachable`): the
   identity is tracked once, the saved maps are the maps
   from the start to the rows (`_twiss_maps`), the last one the one-turn map, which gives `a`
   (`normal`) and the tunes. Otherwise the one-turn map gives `a`, and the last tracking of the
   fixed point `a0` (see 4.) is saved at the rows: `a` there is the tracked `a0` composed with
   inv(`a0`) ∘ `a`, which has no constant part in the oscillating variables, so the missing x²
   terms of the tracked map only give x² terms, which are truncated anyway (Nov 2026; before, `a`
   was tracked once more). With an `a_initial` it is tracked itself.
   `beta_gamma_ref` and `t_ref` of the rows come from the result.
4. `factorise` (NNF) of `a`, then `_twiss_push_a`: per row `a = map ∘ a` and
   `factorise` (canonise level from `canonise_phase_damp`; 0 at order 1) with fresh phases: the
   phases from the start mod 1, unwrapped against the previous row; when the rows are not all
   integration steps, their whole turns come from the order-1 maps at every step (`_twiss_turns`,
   commit 182d287), so phases and tunes have their integer parts with any `at` (ESR `at=[]`:
   q1 48.08, as the full table).
   The slip of a coasting beam and the damping are totals. Old and new agree to round-off (23
   cases), except the self-detuning with variable orders below the total order (an artifact of the
   truncation either way; with complete orders they agree to all digits).
   **One way to the maps at the rows** (`_twiss_core`, Dec 2026): the translation `a0` to the orbit is tracked, `a` at a
   row is the map to it composed with inv(`a0`) ∘ `a`. Only where `a0` comes from differs: `a_initial` (an open line; until
   then `a` itself was tracked), `_twiss_a0` (`_twiss_fixed`), `_twiss_refined_a0` (a TPSA of the user), or none (uniform orders:
   the identity). Open lines agree with tracking `a` to 1e-13 of each column. Tables with few rows cost the same, full default
   tables of the ESR about 10% more (a composition per row: 99 -> 108 ms).
   **OpenBLAS:** `inv` of a triangular matrix (LinearAlgebra; the linear part of `a0`, or of `a1` without coupling) wakes the
   threads of OpenBLAS, also for 6x6, which then wait actively: a periodic table of the ESR took 2.3e9 cycles, 5 cores and
   4-10% more time. `NNF.matinv` (by LU: the same bits as `inv` for other matrices) does not: 0.47e9. Use it for every
   matrix here, and no `A \ B`. To compare versions within a few percent count instructions and cycles (`/usr/bin/time -l` on
   macOS, two numbers of calls).
   **Variables below the maximum order** (`chrom` of at least 1, or a Descriptor with GTPSA
   parameters and the variables at order 1): the one-turn map around the closed orbit then lacks
   the terms (x², ...) that the dependence of the fixed point on δ or on a parameter turns into
   terms of lower order in x, so `a` from it is only right to first order in them (docs FODO,
   dispersion 1.8 m at its start: dq1/dδ -0.0759 instead of 0.0875617, which tracking differences,
   `order=2` and Tao (0.087581) give; ESR from IP6, dispersion 5e-8, was right to 4e-8, the same
   ring started at its largest dispersion gave 1.4166 instead of 1.1693). `twiss` therefore refines
   the fixed point (Nov 2026): it tracks `a0` (the translation to the fixed point) and takes `a`
   from the one-turn map around it, ⌈log2(maximum order)⌉ times (the error of the fixed point is
   squared each time; the linear part is that at the previous fixed point, so its error lags one
   step: after k steps it is O(δ^(2^k)) in x·δ^(2^k) terms, which the truncation drops when
   2^k ≥ maximum order. The minimum, measured Nov 22 2026 on the docs FODO with a skew quadrupole,
   `chrom=3` against `order=3`: 0 steps dq1 0.12 off, 1 step dq1 exact but dq1_2 1.15 and
   dbeta1_2 1693 off, 2 steps all ≤ 2e-9, 3 steps no change). It must be `a0` and not `a`: with
   these Descriptors `a` carries incomplete
   second order terms (x·y but not x²), and composing with the first order part of the orbit
   in δ turns them into wrong first order terms (uncoupled lattices were right either way, coupled
   ones with dispersion wrong). With δ as the only parameter (every coasting `twiss` without knobs; 0.10),
   `_twiss_fixed` gives `a0` instead: Newton's method with the linear map and orbits tracked as
   Taylor series in δ alone (one order per iteration), then one tracking of `a0`. With GTPSA
   parameters it is refined max(1, ⌈log2(to − v + 1)⌉) times (`to` the total order, v that of the
   variables). `chrom=n` (old meaning) equals `order=n` to 1e-13 (n = 2, 3; coupled, with
   spin), the Descriptors of `parametric-nf.md` are right with a kicked orbit and with dispersion
   (dq1/dkqf 0.572409 against 0.572409 from tracking, 0.5566 before), also in 6D. Cost: ESR
   `chrom=2` 683 -> 774 ms (`order=2`: 1300 ms). Test "Chromatic and parametric functions with a
   parameter dependent closed orbit" (12 of 16 fail without the refinement). Uniform orders (as
   `value_and_jacobian` uses) never needed it. Taking the rows from the last tracking of `a0`
   (3.) instead of tracking `a` once more: ESR `chrom=2` 775 -> 690 ms, with 5 rows 337 -> 258 ms;
   round-off against tracking `a` (10 cases: `chrom` 2 and 3, coupled, spin, `delta0`, sparse
   `at`, parameters with the variables at order 1, 6D, ESR: ≤ 1.4e-12 of each column's scale),
   and as close to `order=2` as before (1e-15 to 2.5e-13); composing with `a` instead of
   inv(`a0`) ∘ `a` fails 17 of 27 checks of that test.
   **δ of a coasting beam (`delta0`):** in the maps δ is a parameter without a value (their sixth
   component has no constant part). `_twiss_track` adds the δ of the orbit to the tracked sixth
   coordinate, `_twiss_map` takes it off the tracked map again, and `TwissInternal.delta0` gives
   it to the `pz` column and to `_slip_rel_p`. (Before Nov 2026 the map was tracked at δ = 0
   around the orbit of δ: q1 0.05346401 instead of 0.05345806 at δ = 1e-4 on the docs FODO, `pz`
   0. Putting δ into the constant part of the identity's sixth component instead made order 1
   right but counted the orbit twice in `x` and broke order 2: the normal form takes that constant
   as a displacement.) Tested against tracking and the expansion in δ from δ = 0, orders 1 and 2
   and `chrom=2`.
   **Orbit-only rows (Nov 2026, maintainer: the same machinery for `twiss` and `TwissExpr`):** the
   orbit is `TwissInternal.a0[j]` (its own vector; `fac` holds the rest of `factorise`). When all
   columns only need the orbit (`_orbit_col`: base columns, `x`, `px`, `y`, `py`, `pz`; 6D also
   `z` and `a0`; a coasting beam also `dx` … `dpy`, `dx_n`; not spin), the rows between the first
   and the last only get `factorise_a0` (NNF: the first factor of `factorise`, the same code), and
   the last row's tunes get their whole turns from `_twiss_turns` (with rows at every step and
   uniform orders from the identity tracking already done, else the order-1 tracking of sparse
   rows); the longitudinal phase is unwrapped against the first row (`jprev`). Bitwise equal to the
   full path in every column and summary value (18 cases: coasting with dispersion and `dx_2`, 6D
   with `z` and `a0`, `delta0`, sparse rows, uniform and mixed parameter orders, an open line, the
   ESR; a wrong `a0` at the rows fails 15). For a coasting beam `z` and `a0` must take the full
   path: `factorise` canonises `a` first, and the canoniser's time-like row has a δ term, which
   changes their δ and parameter dependence (their values agree). ESR: orbit 210 -> 147 ms,
   orbit with `dx_2` (`chrom=2`) 690 -> 385 ms; `value_and_jacobian` of the orbit at 40 BPMs in
   40 correctors (vector knob) 168 -> 65 ms. Next (not done): unstable linear optics (the start
   from `normal(m, 0)`, Newton rounds for higher orders, summary `NaN`).
   **`initial` (Nov 2026, maintainer's choices):** the start of an open line by name, the names of
   the columns (`beta1`, `beta2` required; `alpha1`, `alpha2`, `c11` … `c22`, `dx` … `dpy`, `x`
   … `z`, `pz` = δ, else `delta0`; giving both, or `v0`, or `a_initial`, is an error). Anything
   with names: NamedTuple, Dict (Symbol or String keys: a Python dict through juliacall works,
   checked), a `Context` (its variables are then knobs of `TwissExpr`; the engine's
   `_check_open_line` takes the orbit from `_initial_v0`), a table row (other column names are
   ignored, unknown names are errors, via `_col_order`). `_twiss_initial_map` builds a coasting
   `a` = `factorise_a0`(orbit + η δ) ∘ (A = V N) and the rest is the `a_initial` path. **The `a` of
   `twiss` starts at the normal form origin (`v0` = 0) and the orbit is its constant part**
   (building it around the orbit as `v0` lost the orbit: β off by 0.19 with a kicked orbit). Values
   may be Taylor series in parameters (copied into the twiss TPS type: a static-Descriptor TPS
   plus a dynamic one is a MethodError), not in the variables or δ (error). The linear optics can
   only depend on parameters if the total order is ≥ 2 (x·p, the default of `Descriptor(6, 1; np)`):
   with `to=1` it gives numbers. RF cavities with voltage and `rf_on` are an error, for `initial` and a coasting
   `a_initial` alike (maintainer): the coasting map drops the energy change (an off-crest cavity:
   pz 0 instead of 2e-4, β1 off by 2.5e-4 and 3.7e-4). Zero-voltage cavities are allowed (the
   ESR test lattice has 20). Verified: periodic row 1 -> open twiss of a coupled ring
   (c11 0.78, dy 0.5) with a kicked orbit at δ = 1e-3 to 8e-14 (C negated: 1.6 off, transposed:
   0.12; the testset fails 20 of 100 with C transposed), thin-quadrupole Courant-Snyder, start/stop,
   `chrom=2` against differences in δ, parametric c12 and x against differences, `TwissExpr`
   `value` bitwise equal to `twiss`, its Jacobian in six initial values and a strength against
   differences (≤ 7e-9), `match!` of the start to a waist. Testset "Open-line Twiss from initial
   Twiss parameters"; the bitwise suite is unchanged (the `v0`/`delta0` defaults moved into the
   body).
   **Transfer matrix columns `r11` … `r66` (Nov 2026):** r_ik = ∂z_i/∂z_k from the start of the
   table. Only when asked for, the push loop
   stores per row `a_j ∘ inv(ã_1)` (`TwissInternal.transfer`), with `a` before `factorise`
   canonises it (the canonised `fac[j].a` include the rotation by the phase advance) and `ã_1` the
   first row's `a` without its parameter-dependent translation (a pure translation: a coasting
   `a0` also changes z with x and px). That is the map around the fixed point for the parameters,
   and the inverse has no constant part, so mixed orders lose nothing (composing the uncentred map
   with the translation afterwards lost the x² feed-down: dr11/dδ -0.116 instead of -0.065). Numbers
   without parameters are `NNF.jacobian`; with parameters or a coasting δ Taylor series
   (`_linear_coefficient`), and the δ column of a coasting beam r_i6 = η_i - Σ r_ik η0_k (η0 from
   `transfer[1]`, not `a0[1]`: with `a0` r56 was 3.9e-5 off). Checked against central differences of
   tracking (values to ~1e-9, the differences' own error in z; cases coasting, 6D, sparse rows,
   mixed orders, `start` with `a_initial`, open line), symplecticity 9e-16, d r12/dKn1 with an orbit
   that moves (twiss and `TwissExpr`) and the δ dependence of r11, r12, r16, r56 (mixed and uniform
   orders) against differences; testset "Transfer matrix columns" (uncentred: 10 of 15 fail;
   η0 from `a0`: 1 fails). **One-turn matrix `m11` … `m66`** (periodic tables only): M(s) =
   R(s) R(end) R(s)⁻¹; with parameters from the centred maps without their constant parts
   (`cj ∘ center(T_end) ∘ inv(cj)`), and for a coasting δ m_i6 = η_i − Σ m_ik η_k plus, in z, the
   δ-derivative of the slip per turn (z of the fixed point is not periodic: without it m56 was
   4.5e-2 off). Checked against one turn of tracking from the row (`start` at the row, turn 2),
   m at the first row = r at the end (9e-16), a periodic part, d m12/dKn1, δ dependence of m11,
   m16, m52, m56 (no slip term: 4 of 27 fail; R⁻¹ R(end) R: 3 fail).
   **NNF trap:** `copy` of a coasting `DAMap` shares the δ row (`v[6]`) with the original, so
   writing into the copy's `v[6]` changes the original.
5. `_twiss_df`: evaluates every column for every row. The caches in `TwissCache` hold one row's 
   intermediate results (`a1_mat`, H/B matrices, …) shared by its columns (`persistent_*` caches
   live for the whole table). The rows go in blocks of 64, column by column (`_twiss_df_column!`,
   a function barrier on the column function), each row of a block with its own caches: one
   dynamic call per column and block. Per cell, the 26 column functions at one call site missed
   Julia's call-site cache and took the slow method lookup (Nov 2026: ESR table 39.6 -> 11.2 ms,
   88 -> 30 MB, `twiss` 251 -> 214 ms; bitwise on 18 cases; first calls unchanged within their
   spread, 17 s ESR without the workload).
   The per-mode functions (`_betak`, `_alphak`, `_ckl`, `_Hk`, `_Bk`, ...) are not inlined
   into the column functions (SciBmad#213, Dec 13 2026): inlined, each column stored their
   code once more per `TwissInternal` type (image -19.7 MB on 1.10, -24.3 MB on 1.13; return
   types and allocations unchanged, twiss bitwise on 65 cases; `twiss` level with GC off).
   `_phi`, `_phi3` and `_dampdec` stay inlined: they read the field named by `k`, concrete only
   for a constant `k` (out of line: `Any` return types, 26 dynamic calls in the table).
6. `_twiss_summ`: tunes, `etac`, `alphac`, spin tune, damping, at the end row. It empties the row
   caches first: they hold the last row of the table, and with RF the 6D `etac`/`alphac` used `B3`
   of that row when the table did not end at the end (4.4e-5 relative on a test ring; fixed Nov
   2026, test "Phases and tunes with few rows" compares all summary values).

Callbacks get `(i, coords, p)` with a `TrackPoint` `p` (`p.s` and `p.step` from the beginning of 
the Beamline, `p.t_ref`, `p.beta_gamma_ref`, `p.last_ds_step`, `p.last_g`); `twiss` uses 
`transforms_out!(i, coords, p)`/`transforms_in!(i, coords, p)` to store maps in lab coordinates 
inside misaligned elements (unless `in_body_coordinates`). `track` saves its locations (`at`) with 
one callback (`_track_make_callback`): `location_of_step[p.step]` is the location or 0, `slot[1]` 
the column of the turn (0 if not saved, set before each turn); the location where a turn begins is 
copied before the turn (no callback runs at step 0). It always tracks with this callback (also 
with `at=[]`), so `track`, `twiss` and `dynamic_aperture` compile the same kernels. Saved: the 
initial particles (column 1, at every location the first turn reaches), then every
`save_every_n_turns`-th turn. With `start`, the locations before it are first reached in turn 2:
they are NaN/`STATE_PREBORN` in turns 0 and 1 (maintainer, Nov 22 2026; before, turn 0 held the
initial particles there, giving alive, NaN, alive). `res.start` is the start's beamline index
(1 for `twiss`'s internal tracking). `track(…; species)` sets the species of the default Bunch
(bitwise equal to `bunch=Bunch(…; species)`).
Reading a `TrackResult` (Nov 2026, maintainer's choices): `res.x` … `res.pz`, `res.v`,
`res.q`, `res.state`, `res.t_ref`, `res.beta_gamma_ref` are `TrackColumn`s read at the
locations of `twiss` (same `_column_locations`; no location = the only saved location, an error
if several were saved) with the
keywords `turn` (the turn number, 0 = initial) and `particle`: `res.x[qd, turn=2, particle=1]`
(`res.x[[d], turn=2]`, every placement of `d`, is [particle, location]).
Julia indexing takes keywords after a comma (`a[i, k=1]`), not a semicolon, and lowers `end`
with several indexes or keywords to `lastindex(a, 1)` (all column types define it). `TrackResult.rows`
maps (beamline index, step in the element) to the location number; `res.turns` lists
the saved turns. The saved arrays moved to `res.data` (`res.data.v[particle, coordinate,
location, saved turn]`, …; breaking) and are what internal code uses (`twiss` reads `tr.data`).
`track_spin(res.q, s0)` returns a `TrackColumn` named `:spin` (its array in the field `data`,
which is `nothing` for the columns read from `res.data`), read like `res.q`; `track_spin` of an
array (`res.data.q`, also what Python uses) returns the array. Tested against `res.data`
("Tracking results read at locations"; shifting the turn mapping fails 5 of 16).
`save_reference=true` also saves `p.t_ref` and `p.beta_gamma_ref` at the locations (one value per
location and turn, written by particle 1; per particle with `BatchParam`s, returned as
`BatchParam`s). It is off by default: the reference time is then computed at every integration
step (6% for one particle on ESR; `_DtRef`, a lazy time in BeamTracking, still left 3-6% from the
values kept alive for the save). With it off the kernels' native code is identical to without it.

### Columns: facts found by differentiating them (Nov 2026)

- `h` columns (`_make_h!`): exp(:h:) is the one-turn map around the fixed point, in the
  coordinates of the Courant-Snyder map (the part of `a1` linear in the oscillating variables)
  and with the linear rotation taken off. The rotation keeps its dependence on δ and parameters.
  The Courant-Snyder map is the one at δ = 0, and **with GTPSA parameters it keeps its dependence
  on them**: only then is `h` as a Taylor series in a parameter the series of the `h` computed at
  changed values of the parameter. With the map fixed at the expansion point (as it was) the
  derivative in a quadrupole strength was another quantity (docs FODO, d h3000/d kqf 1.84-2.00im
  instead of -2.52-1.59im), and so was any derivative with a kicked orbit; sextupole strengths
  around a zero orbit were right. Now they agree with central differences (to the step error,
  which goes to zero with the step) for h3000, h2100, h1020, h1011, h2200, h4000, dh2000, dh3000
  with a kicked orbit and coupling, and for 6D terms. Without parameters the code path is the
  previous one (bitwise).
  Convention (checked numerically, documented in `twiss.md`): the map is exp(:h:) first, then the
  rotation; h is in z₁ = (x̃+ip̃)/√2 = √J e^{-iφ}, z₂ its conjugate; to first order a thin normal
  multipole adds KnL Re(x+iy)^{n+1}/(n+1)! with x = √(β₁/2)(z₁e^{-iφ₁} + z₂e^{iφ₁}), φ the phase
  advance from the row to it: h3000 = K2L β^{3/2} e^{-3iφ}/(12√2), h2100 = 3× that with
  e^{-iφ}, h1020 = -K2L β₁^{1/2} β₂ e^{-i(φ₁+2φ₂)}/(4√2), h2200 = K3L β²/16, h4000 = K3L β²
  e^{-4iφ}/96 (all to 6 digits at several positions).
- `slip` column (coasting): d(z/β₀)/dδ from the start of the table = −c dΔt/dδ, so at the end
  `etac` = −slip/(c T₀). Checked against tracking the δ = ±1e-6 closed orbits (docs FODO, 18 GeV
  and 10 MeV, where z/β₀ and z differ: 1.0290 vs 1.0276 m). With RF it is `B3[5,6] sin(2π q3)/β`.
  As a Taylor series the column is this derivative too, a function of δ and of the amplitudes:
  `dslip_n` is its n-th derivative (before 0.10 the series was the whole change of z, so that
  `dslip_n` was the (n-1)-th).
  Orders needed: an n-th δ derivative of any quantity `chrom` = n; m derivatives in the
  amplitudes `order` = 2m+1 for the tunes and phases, 2m for the spin tune and phase, 2m and `chrom`
  one more for the slip, `etac` and `alphac` (`q1[delta=1, J1=1]`: `order=3, chrom=1`;
  `etac[J1=1]`: `order=2, chrom=1`).
- Advances as functions of δ and the amplitudes (0.10): `phi1`-`phi3`, `dampdec1`-`dampdec3`, `slip`,
  `zadv` (change of z of a coasting beam) and `phispin`, as `tw.phi1[loc, J1=1, delta=1]`, or the text
  `"phi1[delta=1, J1=1]"` in `cols` and the same indexing of a `TwissExpr` (`_parse_term`,
  `_term_col`; kept in `Twiss` by `_twiss_advances`). The amplitude part of the change of z is not
  taken from `factorise` but from the phases (`_z_advance`): the map is symplectic, so that
  ∂Δz/∂J_k = 2π ∂φ_k/∂δ (φ in turns), which saves an order in δ. Checked by tracking on tori. At the
  end of a periodic table they are the derivatives of `q1`, `qspin`, −`etac` c T₀. At a row within the
  ring `zadv[J1=1]` is, as the phases, that of the canonical coordinates of the normal form: the
  average of z over the phases differs from it by the average of the periodic z row of `a` (its x² and px²
  terms), row minus start. Terms that the truncation does not resolve are removed from the series
  (`_resolved`): GTPSA has them, but with wrong values.
  The exact drifts alone give detuning: h2200 = 0.265 in the thin-quadrupole cell of `twiss.md`
  (a thin octupole adds K3L β²/16 = 0.146 for K3L = 1, as the formula below).
- Damping decrements (`damp1`…, `dampdec1`…) are −ln|λ| of the one-turn matrix eigenvalues (to
  1e-10, docs FODO with RF and radiation): the amplitude falls by e^(−damp) per pass. `q3` is
  negative above transition and positive below (checked both sides). Spin tune of the docs FODO:
  +aγθ/2π up to a whole number, to 1e-9, δ term likewise (θ the total bending angle with its sign).
- Spin axes (0.10): n0 and −n0 are both periodic, with opposite spin tunes. `_twiss_n0` takes the one
  that points up in the bends (mean of n0y weighted by the horizontal bending angles; if that is
  small, as with snakes, up at the start, else along z, then x). `l`, `n`, `m` are the axes x, y, z
  rotated by the canonised spin part of `a`: periodic, l ⋅ (n × m) = 1. They jump where n0y crosses −1/2
  (canonisation), n and the spin tune do not. `l0`, `m0` start as l, m and are transported by the
  spin: l0 = cos(2πν) l + sin(2πν) m, with ν = `phispin`, known modulo 1 (from 0 to 1, as `qspin`: aγ
  modulo 1 in a flat ring with positive bends; no jump at 1/2, where rings with snakes and the ESR are).
  Without a spin rotation on the closed orbit (no bends) n0 is ŷ.
- z of a coasting beam starts at the value given (`v0`, 0) with any columns and orders. (With a fixed point as a
  function of δ, `a` kept z after one turn: until 0.9 with `chrom` ≥ 2.)
- Amplitude detuning checked against NAFF of tracking (Nov 22 2026, FODO of `fma.md`, sextupoles
  Kn2 20/−30, 1024 turns; NAFF converged to 1e-11 with 4096): `q1[J1=0] + q1[J1=1] J +
  q1[J1=2] J²/2` agrees to 4e-12 at x = 1 mm, 4e-9 at 3 mm, 3e-7 at 6 mm, **with J the nonlinear
  normal-form action** (from `inv(a)` of the `a` column at `order=5`). With the linear action
  γx²/2 it was off by 2-15% of the shift: the two differ at first order in the amplitude (2.4% at
  1 mm, 16% at 6 mm). `naff` fails on Metal (Float64 inside, and Metal.jl has no FFT).
- `etac` and `alphac` with RF: `B3[5,6] sin(2π q3)`. The branch with GTPSA parameters (maximum
  order above 1) lacked the sine: -0.666 instead of 0.0205 on a small ring. Fixed; values and
  derivatives in quadrupole strengths, a length and the RF voltage agree with differences.

### NonlinearNormalForm facts

- `factorise_a0(a)` (Nov 2026, NNF after 0.5.5, exported): `factorise`'s first factor `a0` alone
  (`a ∘ zero(a)` plus the identity; for a coasting beam with the time-like correction), the code
  `_factorise` itself calls (bitwise; NNF tests check it against `factorise(a).a0`). Note that
  `factorise` applies it to the canonised `a`. `normal(m, 0)` returns only the first-order
  parameter-dependent fixed point (`-(M_x - I)⁻¹ M_p`, before any eigen-decomposition): it needs
  no stable optics.
- `factorise(a; canonise, phase, damp, damping, spin_phase)` returns `(a0, a1, a2, a, r)` (plus `as` with spin): 
  canonise 0 = linear (order 1), 1 = linear with parameters, 2 = nonlinear. `twiss` uses `a`, `a0`, 
  `a1`, `a2`, `as`, never `r` (it calls it with `compute_r=Val(false)`). At order 1 it runs the general machinery (map inversions, compositions, 
  two vector-field exponentials for coasting beams in `_factorise`); the cost is many small 
  allocating steps.
- `normal`: the spin part rotates the closed-orbit spin axis `n0` onto ŷ, for `n0 = ±ŷ` exactly 
  (a flat ring) around x. The sign of `n0` is chosen in SciBmad (`_a_r_tunes`).
- NNF tests: `cd NonlinearNormalForm/test; julia --project=<env> -e 'include("runtests.jl")'` 
  (compares with FPP maps).
