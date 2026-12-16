---
name: dynamic-aperture
description: Diagnoses and optimizes the dynamic aperture (DA) of a ring with SciBmad so that it stays robust with magnet errors - reading DA pictures, finding the resonance that kills the DA (coasting vs RF, NAFF, synchro-betatron lines), early indicators along the ring (second-order dispersion, Montague W, chromatic phase, RDTs), optimizing sextupoles and phase trombones from zero (staged LM with a real-delta tune box), checking robustness on error seeds, and refining on the DA with CMA-ES. Use when someone optimizes sextupoles for DA or momentum acceptance, asks why a DA is bad or degrades with errors, or sets up DA studies with errors, even if SciBmad is not named.
---

# Dynamic aperture: diagnosis and robust optimization with SciBmad

Draft skill (for review): the general method. Learned on the EIC ESR (18 GeV electron ring with RF,
Dec 2026); the ESR facts, numbers and history are in `references/esr.md`. Rules here are stated
generally, with the ESR evidence in brackets; they have not yet been checked on another lattice.

**Status of the evidence (Dec 16 2026).** Established: the diagnosis (sections 2-3), the fragility of
cancellation solutions, the tools. NOT yet established: that the from-zero method (section 6) gives
a solution that is robust with errors (no error DA of such a solution yet), that the twiss-based
robustness check (section 4) predicts error DAs (it explained some ESR seeds, not all), and the
stage-2 refinement (section 7: tried once, never feasible). Marked "(hypothesis)" or "(untested)"
where it applies. The ESR solutions are described by what they are; their project names (da-3,
hand, ph-r3-d8, ...) and numbers are in `references/esr.md`.

Use when: optimizing sextupoles (and phase trombones) of a ring for dynamic aperture (DA); deciding
why a DA is bad or why it degrades with errors; building an optimization that should give a DA
that holds up with errors, starting from no known solution.

## 1. What "robust" means and how to measure it

Typical requirements (ask the user for theirs):
- on momentum: a minimum DA in σ on every error seed (e.g. ≥ 10σx); on-momentum spikes are harmless;
- off momentum: no collapse or rays at one δ, contours nested and evenly spaced in δ, a usable DA
  at the largest δ (the momentum acceptance) on every seed;
- spread between error seeds small (e.g. ≤ 1σ at every angle and δ).
Treat these as graded penalties during a search (intermediate solutions may be spiky) and as
strict criteria only for the final pick, on error seeds not used during the search.

Metrics from `dynamic_aperture` results (n_theta × n_delta first-loss positions in σ units):
- radius along each angle: `r = da.r .* hypot.(da.max_sig_x .* cos.(da.thetas), da.max_sig_y .* sin.(da.thetas))`
- **safe DA** over seeds: per angle and δ the minimum radius over the seeds, the neighbouring angles
  (±1) and optionally the neighbouring δ. Inward rays and narrow δ bands pull it down, outward
  spikes do not count. The **gap** (median seed − safe) measures the spread. One summary per δ:
  the median over angles of the safe radius.
- evenness: the drop of the median radius between consecutive δ against the mean drop;
- reach: the largest δ with area above a threshold (`da.reach`); `da.area` per δ.
- A zero column at some δ means even the particle on the closed orbit was lost there.

## 2. Reading a DA picture (symptom → likely cause)

- Area not monotone in δ, a hole at one δ: a resonance crossed at that δ.
- Fine up to some δ, then rays at that δ and everything small beyond it: a line reached by the
  synchrotron swing at that δ̂ (every larger δ̂ crosses it too); in the ESR cases tested it was
  synchro-betatron (section 3). Test with coasting vs RF on before assuming.
- Off momentum only the near-vertical angles survive (a "mohawk"): a horizontal synchro-betatron
  resonance (it drives x; particles with small x escape).
- Spikes on momentum: transverse (no synchrotron amplitude at δ = 0): islands of a resonance the
  amplitude footprint crosses (NAFF shows a locked combination, e.g. 3q1 − 2q2 = 0.0000).
- Smooth overall shrinking off momentum: tune swing with δ and detuning, no single line.
- With RF, a particle started at δ oscillates over [−δ, δ]: the DA at δ samples all tunes q(δ') for
  |δ'| ≤ δ, including the negative side.
- Losses can be slow (hundreds to thousands of turns, many synchrotron periods): 100-300 turns
  miss them.

## 3. Synchro-betatron resonances (the usual off-momentum killer in a ring with RF)

- **Lines**: m·Q1 + n·Q2 + p·Qs = integer with p ≠ 0. Seen deadly [ESR]: Q1 = 2|Qs| (a CMA-ES
  solution on the ideal ring: NAFF lock; an error seed of another: inferred from its Q(δ) crossing
  and the RF-only loss), **Q2 − Q1 = |Qs|** (a hand-made solution: NAFF lock q1 − q2 + qs = 0.0000)
  and **Q2 − Q1 = 2|Qs|** (an error seed of the CMA-ES solution: NAFF, nearest at 0.0035) (the working point's split Q2 − Q1 = 0.060 sat between |Qs| = 0.049 and 2|Qs| = 0.099).
  Also Q1 = 3|Qs| (voltage scan), and Q1 ± Qs if there is dispersion at the cavities (theory).
- **What moves the tunes onto them**: the tune swing with δ (Q(δ) at real δ; at small amplitude
  q1[J3] in the 6D normal form ~ the second-order chromaticity), amplitude detuning (cross-detuning
  moves Q1 and Q2 toward each other), and errors (they change Q(δ) per seed).
- **What drives them**: with RF, δ changes at the cavities. Dispersion orbit there jumps each turn:
  D2 δ²/2 drives x at 2Qs, D3 at 3Qs, linear D at Qs (established for Q1 = 2|Qs|: D2 at the cavities
  ranked like the 6D term h100020). For the Q2 − Q1 lines the drive needs x-y coupling modulated by
  δ: chromatic coupling and the nonlinear coupling terms (h2020, h2002) are the candidates
  (hypothesis: not identified; the 6D h terms with the longitudinal indices would tell). The drive
  grows like δ̂^k: a crossing at small δ̂ is harmless (ESR: a seed crossing 2|Qs| at −0.45% was fine),
  at large δ̂ it kills even the on-orbit particle.
- The RF voltage moves the bands (Qs and the synchrotron amplitude at a given δ̂): a voltage scan is
  a clean test; solutions made at another voltage are not valid.

**Diagnosis recipe** (each step minutes):
1. DA per δ; find holes, collapses, mohawks.
2. Coasting vs RF on at the suspicious δ: `dynamic_aperture(...; rf_on=false, emit_3=0.0, sig_pz=...)`
   (trombones built with rf_on=false, voltage 0) against RF on. Coasting fine, RF on bad:
   synchro-betatron. Both bad: static (transverse/chromatic).
3. Track particles along x (y ≈ 0) and along y (x ≈ 0) at that δ with RF on; NAFF of x, y, z over
   the first ~512 turns; for each, the nearest m q1 + n q2 + p qs = integer (|m|+|n|+|p| ≤ 5).
   A locked one shows distance 0.0000.
4. For error seeds: the same on the corrected error lattice.
5. Optional: 6D normal form (twiss order 3 with RF) for q1[J3], h terms with longitudinal indices;
   RF voltage scan.

## 4. What makes a solution robust with errors

- **Cancellations are fragile.** A solution whose one-turn quantities are small because large
  contributions cancel around the ring (small one-turn, large along s) loses the cancellation with
  errors [ESR: a CMA-ES solution small by cancellation: chromaticity −4 … +5 and q1 max within
  ±0.8% 0.084-0.120 over 16 corrected seeds; a hand-made solution small along s: 0-2.7 and
  0.080-0.083]. Keep quantities small **along the ring**,
  ideally closed within each arc, the interaction-region terms compensated in the neighbouring arcs.
- **The ideal Q(δ) needs margin over the whole δ range**: Q1(δ) and the split Q2 − Q1(δ) inside a
  box away from the synchro-betatron lines, at real δ (`twiss(...; delta0)`), to the largest δ of
  the DA and beyond (heuristic: closed orbit existing to ~1.5× that δ; errors pulled the ESR orbit
  edge in by 0.1-0.4%). A solution with a fine ideal DA but Q1
  crossing a line just inside the δ range spreads across it on error seeds [ESR: a from-zero solution
  with its tunes held only to ±0.2%: ideal q1 0.1045 at −0.8%; on seeds 0.08-0.15, orbit lost at
  0.5-0.8%].
- **Robustness check without error DAs** (partly validated): Q(δ) and the split on N corrected
  error seeds, the solution swapped in and coupling/tunes re-corrected (the orbit correction carries
  over between solutions; coupling does not: sextupole feed-down). Look at WHERE each seed's tunes
  reach a line (a crossing at small δ̂ is harmless) and at both q1 and the split: on the ESR seeds of the
  CMA-ES solution the q1 range alone did not sort good from bad (a good seed had q1 up to 0.120, crossing at
  −0.45%; a bad seed had flat q1 and died on the split). Not yet checked against the error DAs of a
  new solution. Then error DAs for the survivors.
- An optimizer's error rings must look like the real errors (multipoles, misalignments, corrected
  orbit/coupling/tunes, several seeds) [ESR: a CMA-ES solution optimized with one seed of quad
  gradient errors and 300 turns collapsed off momentum on half of the realistic seeds].

## 5. Early indicators (computed with twiss in seconds)

Useful to keep small along the ring (rows: the middle of every straight, the start and end of
every arc; more rows inside arcs for chromatic terms):
- the second-order dispersion wave, normalized: (dx_2, α dx_2 + β dpx_2)/√β (drives synchro-betatron
  at the cavities, and its size anywhere is the leak of the arcs);
- Montague W (w1a, w1b, w2a, w2b) and its second order (dw);
- chromatic phase advance dphi1, dphi2 and their second and third δ-derivatives [ESR: essential;
  without them every from-zero solution's ideal DA died at 0.4-0.7%, with them it shrank smoothly
  toward 0.8%];
- detuning terms h2200, h0022, h1111; nonlinear coupling h2020, h2002 [the user's experience: these
  mattered more than the chromatic coupling]; first-order geometric RDTs h3000, h2100, h1020, h1002;
- chromatic coupling dc11 ... dc22 and second derivatives (rings with built-in coupling).
Normalize each group by a physical unit (or a reference solution's rms, as fixed numbers) so the
groups weigh comparably; give the user's priorities as weights.
On the ideal ring alone these rank DAs only partly [ESR: W and local dphi did not separate the
ideal DAs of five solutions]; their value is robustness with errors and the off-momentum DA from zero.

## 6. Optimizing from zero (stage 1: indicators, gradient)

1. Knobs: sextupole families (keep the chromaticity fixed with compensator families that follow
   the others linearly, as `DefExpr`s), phase trombones; bounds; all sextupole strengths within limits.
2. Start: zero knobs and several random starts within modest ranges (e.g. families ±2 m^-3, phases
   uniform). Random starts can be linearly unstable off momentum at small δ.
3. Stage 0: LM minimizing the indicator groups only (no tune targets).
4. Then the tune box at real δ as targets: Q1, Q2 and the split Q2 − Q1 inside their boxes at δ =
   ±0.1 ... ±δmax (twiss at fixed δ: the closed orbit must exist, which also pushes out the edge of
   off-momentum stability). Grow δmax in a few stages (a stage cannot start where the orbit does not
   exist yet): e.g. 0 → ±0.6 → ±0.8 (× the DA's largest δ / 0.8%) and then beyond, falling back to
   a smaller step if it cannot start (ESR: up to ±0.8% done; beyond not yet reached).
5. Run each stage in its own process from the previous stage's saved solution.
6. Different starts reach similar indicator values but different DAs: run several in parallel and
   pick by the ideal DA, then by the robustness check (section 4), then error DAs.
7. The best ideal DAs tended to have Q1 rising toward 2|Qs| at the negative end of the δ range;
   pulling them into the box by LM got stuck. The solution that met the box to ±0.8% kept a smooth
   DA with ~30% of its on-momentum radius at 0.8% [ESR: the best from-zero solution so far, 14.2σ → 4.2σ]. Whether it is robust:
   pending (untested).
Costs [ESR, 34 knobs]: one evaluation 3-12 s, the Jacobian ~2.5 min; LM keeps rejecting steps
after converging: stop a stage when the targets are met and the cost hardly changes (a hard maxiter
of 20 cost hours per stage).

## 7. Refining on the DA (stage 2: derivative-free) (untested: one ESR run, never feasible)

- CMA-ES on the ideal DA (areas on momentum and at the largest δ, with constraints: area never grows
  with δ, even drop, reach), the population tracked as one batched bunch on the GPU.
- **Keep the stage-1 indicators and the tune box as constraints**: CMA-ES on the ideal DA alone goes
  for a large ideal DA by moving Q1 onto a synchro-betatron line (fragile) [ESR: one refinement run].
- Start from a stage-1 solution that already meets the tune box over the whole δ range (the ESR run
  started from one that did not, and spent its generations on the tune constraints); refine in a
  small box around it (SciBmad's CMAES starts from a random mean within the bounds).
- DA fidelity that sees the mechanism: ≥ 1000-2000 turns, 13-21 angles (7 miss rays), δ grid
  ≤ 0.1% (bands can be 0.05% wide); fidelity levels by generation; final picks re-run at full
  fidelity.
- Optimize at the final RF voltage.

## 8. SciBmad recipes (checked on SciBmad v0.9.3)

```julia
# (numbers are example values: emittances, grid and δ range of your ring)
# DA (first-loss positions; σ units of the ring as called)
da = dynamic_aperture(ring; deltas=collect(0:8) .* 1e-3, n_r=65, n_theta=65, max_sig_x=24,
       max_sig_y=33, n_turns=2000, emit_1=30e-9, emit_2=15e-9, emit_3=7.28e-6,
       backend=MetalBackend(), coordinates_number_type=Float32)     # or use_cpu_multithreading=true
da.area; da.reach; da.r; da.x; da.y; da.thetas; da.deltas
# coasting at fixed δ (delta-dependent orbits): rf_on=false, emit_3=0.0, sig_pz=6.6e-4
# ideal ring, faster: bends exactly in one step (only without multipole errors)
for b in filter(e -> e.kind == "SBend", ring.line); b.tracking_method = BendKick(); b.n_steps = 1; end

# tunes and stability at a real δ (coasting); fails where there is no stable closed orbit
tw = twiss(ring; delta0=d, rf_on=false, at=[]); tw.q1; tw.q2
# s-dependent indicators (rows = beamline indices of elements, found by element s, not table rows)
tw = twiss(ring; rf_on=false, chrom=3, at=rows, cols=["dx_2", "dpx_2", "w1a", "dphi1_2", "dc12"])
tw = twiss(ring; rf_on=false, order=4, at=rows, cols=["h2200", "h2020", "h2002"])   # complex

# lazy versions for optimize! (one source for all columns; complex h terms via real/imag)
lt = lazy_twiss(ring; rf_on=false, order=4, chrom=3)
g = [lt.dx_2[rows] ./ sqrt.(b); real(lt.h2020[rows]); imag(lt.h2020[rows]); lt.dphi1_2[rows]]
q = [lazy_twiss(ring; rf_on=false, delta0=d).q1 for d in deltas]
# knobs: context variables of the ring (example names: a sextupole family, a trombone phase in turns)
vary = [Knob(ctx, :dksf1_1; lower=-5, upper=5), Knob(ctx, :dphi1_ip8; lower=-0.5, upper=0.5, periodic=true)]
targets = [Target(x - n1; lower=0.068, upper=0.092, weight=1000) for x in q]
res = optimize!(vary=vary, targets=targets, minimize=sum(abs2, g), solver=LM(), maxiter=12, verbose=true)
value(g)                                 # one evaluation of a vector (value.(g): one twiss each!)
SciBmad.value_and_jacobian(g, vary)      # for first-order tradeoff studies (SVD, null spaces)

# DA as an optimization source, batched over CMA-ES candidates
lda = lazy_dynamic_aperture(ring; deltas=..., n_r=25, n_theta=13, n_turns=1000, ..., backend=MetalBackend(),
        coordinates_number_type=Float32)
optimize!(vary=vary, targets=[targets; Target(lda.reach; lower=8e-3)], minimize=[-lda.area[1], -lda.area[end]],
          solver=CMAES(lambda=12, weights=[1, 1/0.3], fidelity=[(n_turns=300,), (n_turns=1000,)]),
          maxiter=40, callback=r -> jldsave(file; state=r.state))
# a DA ring and a coasting ring for the indicators can share one Context: coast.context = ring.context

# tracking + NAFF of particles (RF on)
co = find_closed_orbit(ring).v0                       # 6D; coasting: find_closed_orbit(ring; v0=[0 0 0 0 0 δ], rf_on=false)
res = track(ring; v0=v0, n_turns=2000, use_cpu_multithreading=true)
lost_turn = findfirst(!=(0x1), res.state[turn=:, particle=k])
x = res.x[turn=0:512, particle=k] .- co[1]; px = res.px[turn=0:512, particle=k] .- co[2]
fx, ax = naff(permutedims(x .- im .* (β .* px .+ α .* x)), 1)   # signed tune; z: naff of z .+ 0im
```

Other facts: `twiss(...; rf_on=false)` on a ring with RF needs any RF-dependent maps (e.g. phase
trombones) built coasting too; `s` is a default column; `naff` returns `(freqs, amps)`;
`optimize!`'s `callback` only works with CMAES; `batch_dynamic_aperture(ring, names, X)`: one row of X
per version, one column per name; lost particles are tracked to the end (DA time does not drop);
complex h terms in a target or objective need `real`/`imag`/`abs`.

## 9. Speed

- GPU (Metal F32 on a Mac, ~equal to F64 on an A100 to ~0.01 in area): ideal ring with exact bends
  5.4 µs per particle-turn with ~40k particles (a full 65 × 65 × 9 × 2000-turn DA ~8 min); with small
  bunches the GPU is underused (4× slower per particle-turn at 4k particles).
- Error lattices track much slower (ESR 7.6× with the same integrators; twiss ~30×): put error DAs
  on a cluster, and use the twiss-based robustness check in loops.
- CPU tracking uses threads only with `use_cpu_multithreading=true` (`julia -t N` alone does not).
- A100: one full DA ~12 min; two processes per GPU time-slice without MPS.

## 10. Pitfalls

- Optimizing a Taylor swing (q[delta=n]) instead of tunes at real δ: flat to third order, diving at
  the largest δ. Use real δ.
- Targets that no knob can change (linear dispersion D·δ in an off-momentum orbit difference, the
  fixed chromatic phase 2πξδ) at high weight fight the rest of the objective: give only the parts
  the knobs control.
- LM tune targets at δ where the start has no closed orbit: every step rejected; grow δ in stages.
- LM in chunks (repeated optimize! calls) restarts its damping and can repeat rejected steps.
- A wide CMA-ES box: every candidate loses its off-momentum orbit (all NaN); start narrow.
- Log long Julia runs through a pipe; LM verbose rows can still lag: check the process, not the log.
- One run of a multimodal optimizer is one sample: run several and compare.

## 11. Resonance bookkeeping and normal forms

- With normal multipoles only (no skew, no vertical orbit) only resonances with even vertical index
  n (m q1 + n q2 = p) are driven; odd-vertical h terms are ~1e-13. Errors bring the odd ones (e.g.
  2Q1 − Q2 on an error seed): check them separately with errors.
- `h_ijkl = conj(h_jilk)`: enumerate one of each pair, e.g. all of degree d:
  `[string(i,j,k,l) for i in 0:d, j in 0:d, k in 0:d, l in 0:d if i+j+k+l == d && (i,j,k,l) >= (j,i,l,k)]`;
  6D the same with 6 indices (the last pair the longitudinal mode).
- twiss h columns are one-turn values seen at s: |h(s)| changes only where there are sources, so
  "small along the ring" means the plateaus between arcs and the swings inside arcs are small.
- A static distance to a line at fixed δ can be harmless; crossing it repeatedly through the
  synchrotron motion is not. The linear detuning footprint out to the DA edge crosses many lines for
  good and bad solutions alike: as a criterion use it near the actual DA edge only.
- 6D normal form (`twiss(ring; order=3)` with RF): `q1[J3=1]` (keywords: `getindex(q; J3=1)`),
  longitudinal h terms `h<ijklmn>`; all 65 longitudinal terms of degree 3-4 at every element of a
  5500-element ring ~10 min; at one row much cheaper.
- First-order tradeoff studies: `SciBmad.value_and_jacobian` of the indicator groups at a solution,
  then least squares / null spaces over the knobs (which indicators can move together, which
  conflict) before choosing weights.

## 12. More CMA-ES notes

- A smoothness target for "roughly elliptical, no leaps": neighbouring-angle radius jumps or the
  residual of an ellipse fit (graded, not a gate).
- Constraints must be graded and of comparable size (fractions): an optimizer ranking infeasible
  candidates by mean violation stalls on a flat violation (e.g. "area at 0.8% > x" when all are 0);
  use e.g. the reach in δ instead.
- Different runs converging to different points means a multimodal landscape; the best of a proxy
  says nothing about the best of the real objective: re-check the top candidates at full fidelity.
- Two DA processes per GPU time-slice without MPS; bigger batches use a GPU better.
