# Case study: the EIC ESR at 18 GeV

The case study behind `../SKILL.md` (the general method): the EIC Electron Storage Ring (ESR) at
18 GeV, Dec 2026. The facts, numbers and history that the general rules are based on. The scripts
and detailed notes live in the project's own repository (folders `1_optimize/`, `1.5_direct-optimize/`,
`1.875_indicators/`, `2_errors/`), not here.

## The lattice

- 18 GeV electron ring, 6 arcs (along s from IP6: 7, 9, 11, 1, 3, 5), IR6 with large β, 14 RF
  cavities `rf0` at s = 617-663 m (straight between arcs 7 and 9), 56 MV total now (60 MV earlier).
- Working point q = (0.08, 0.14) (integer parts 45/44 and 42/41 depending on how twiss counts), so the
  split q2 - q1 = 0.060; qs = -0.0493 (signed) at 56 MV, so 2|qs| = 0.0986.
- Beam: ε1 = 30 nm, ε2 = 15 nm, emit_3 = 7.28e-6; DA grid 24σx × 33σy, δ = 0 ... 0.8%.
- Knobs: 22 free sextupole families (2 SF + 2 SD per arc) + 2 compensators in arc 5 (follow the
  others linearly to keep the chromaticity at +1, +1: a target within ±7), 12 phase trombones
  (ip2, ip8, ip10, ip12, mlrf_6, mlrr_6 in both planes; ip4 takes minus their sum). |k2| ≤ 7.
- Lattice files: `esr-main-raw.jl` (straight rectangular bends, DriftKick 6/8 now), `esr-main.jl`
  (`make_ring()`, `apply_trombones!(ring; rf_on)`, `remove_trombones!`). The trombones are built from
  the optics when applied: coasting analyses need `apply_trombones!(ring; rf_on=false)`.
- Errors (`2_errors/error-ring.jl`): all magnets except the 4 cold IR6 quads, multipoles from
  batchnew's tables, 200 µm offsets, 200 µrad tilts, systematics ramped in; corrections: orbit
  (threading + closed orbit, ramped), coupling toward the design c-matrix (equal-π bumps), tunes.
  No chromaticity correction (as in the user's earlier studies). ~45 min per lattice on a CPU core.

## Solutions (`1_optimize/solutions/`)

| name | how | ideal DA (safe σ at δ = 0 / 0.4 / 0.8%) | with errors |
|---|---|---|---|
| hand | user, weeks by hand (60 MV, older lattice) | 15.6 / 12.5 / 4.6 (collapses beyond 0.4%) | robust at 60 MV; now its orbit ends ≤ +0.8% on 9/16 seeds |
| da-3 | CMA-ES (Dec 1-5), 300 turns, one quad-gradient error seed | 24.3 / 17.2 / 9.9 | 16 seeds: 9.3-12.4σ on momentum, half collapse off momentum |
| da-1, 2, 4 | same CMA-ES | holes at 0.45-0.7% (Q1 = 2\|qs\|) | not run |
| direct-5 | LM from da-3 on D2/D3 at cavities + real-δ tunes | worse than da-3 everywhere | not run |
| ph-r3-d8 | from zero: main-staged-phi.jl, random start 3, stages 0 → ±0.8% | **14.2 / 11.1 / 4.2**, smooth | seed check pending (Dec 16) |
| ph-r4-d6, p2-r6-d0 | from zero, best ideal DA | 17.3 / 9.2 / 5.1; 16.0 / 9.1 / 5.5 | ideal q1 past 2\|qs\| at -0.8%: fragile |

## What was established (evidence for the general rules)

- da-3's off-momentum DA on its bad error seeds dies by synchro-betatron losses: coasting at fixed
  ±0.8% keeps ≥ 4σ, RF on loses 2σ (L0037 turn 255, L0045 turn 46); errors move its Q(δ): q1 max
  within ±0.8% 0.084-0.120 over seeds (often past 2|qs|).
- Lines: q1 = 2|qs| (da-3, da-4, da-3 seed L0037), q2 - q1 = |qs| (hand at 0.5%: NAFF locked on
  q1 - q2 + qs = 0.0000), q2 - q1 = 2|qs| (da-3 seed L0045). Working split 0.060 sits between 0.049
  and 0.099.
- Drive: D2 at the cavities (da-3 2.7 m, hand 97 m); hand's D2 wave ~15-18 (normalized) around the
  whole ring; da-3's 0.5-5.
- hand vs da-3 along s: hand's h2200 ~30× smaller and closed in every arc; h2020/h2002 brought down
  in arc 7 next to IP6; W1 by arc 7, W2 by arcs 7-9; h0022 IR6-dominated in both. da-3's smallness
  is one-turn cancellation (dphi1_2 one-turn 205 vs rms over s 2180).
- On 16 corrected error seeds: hand's chromaticity 0-2.7, da-3's -4.1 ... +5.3.
- User's practice (hand): small early indicators all around the ring (dphi_n to 3rd order, W,
  h2200, h0022), and the nonlinear coupling h2020/h2002 mattered more than dc (chromatic coupling).
- From-zero LM (main-staged-phi.jl), hand's rms as units: every start reached D2 0.1-0.5, W 0.5-1.0,
  h ~0.8-1.1, dphi 0.5-0.9 of hand; ideal DA 14-17σ on momentum, 0-5.5σ at 0.8%. Without the dphi
  terms the DA always died at 0.4-0.5%.
- Speed: ideal ring Metal F32 exact bends 5.4 µs/particle-turn (full DA 8 min); error lattice 118 µs;
  stage-1 LM stages 30 min - 8.4 h (Jacobian in 34 knobs ~2.5 min).
- Units used (hand's rms at the straights/arc ends): D2 11.2 √m (= 2σ orbit at 0.8%), W 34.8 (28%
  beta beat at 0.8%), h2200/h2020/h2002/h0022 7586, first-order h 0.1366, dphi 11.63/8.693,
  dphi_2 590.8/888.2, dphi_3 3.584e5/1.005e5, dc 10.47/64.07/3.746/5.005, dc_2 5549/4.114e4/1113/2391.

## Environment

- Runs used the latest mains of the SciBmad packages with SciBmad on v0.9.3, Julia 1.10, Metal 1.13
  on an Apple-silicon Mac (ideal-ring DAs, LM), and A100 GPUs on a cluster (error DAs).
- Error DAs: ~12 min each on an A100 (65 × 65 × 9, 2000 turns, F64 DriftKick).

## Open (Dec 16)

- Seed check and then error DAs of ph-r3-d8 (and the other ±0.8% solutions).
- The phi2 formulation (split box, chromatic coupling, h2020/h2002 weight 2) from random starts.
- Speed of the stage-1 LM; one script from zero to checked candidates.
- Why error lattices track 7.6× slower than the ideal ring.
