---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
    format_version: 0.13
kernelspec:
  display_name: Julia
  language: julia
  name: julia
---

(track.methods)=
# Tracking Methods

```{code-cell} julia
:tags: [remove-cell]
using SciBmad
ENV["COLUMNS"] = 100
ENV["LINES"] = 30
```

```{code-cell} python
:tags: [remove-cell]
import numpy as np
import scibmad as sb
sb.options.display_width = 100
sb.options.display_height = 30
```

Every element has a `tracking_method`, which sets how particles are pushed through it. When
you construct an element with one of the element kinds, a default tracking method is chosen
for you (see the table of [Element Kinds](#element.kinds)), for example `MatrixKick()` for a
`Quadrupole` and `BendKick()` for an `SBend`. Any element with `L = 0` uses `Exact()`. The ends
of a magnet are tracked with its fringe field models instead (see [Fringe Tracking](#track.fringe)).

A bare `LatElement()` has no tracking method, so you must set one yourself before tracking. The default can always be overridden, either during construction or afterwards:

```{code-cell} julia
qf = Quadrupole(L=0.5, Kn1=0.36, tracking_method=DriftKick(order=6))
qf.tracking_method = MatrixKick()
```

```{code-cell} python
qf = sb.Quadrupole(L=0.5, Kn1=0.36, tracking_method=sb.DriftKick(order=6))
qf.tracking_method = sb.MatrixKick()
```

Since any element can contain any combination of parameters, not every tracking method can
handle every element. If it can't, tracking stops with an error telling you which tracking
method to use instead. For example, `DriftKick` cannot track through a solenoid field:

```{code-cell} julia
:tags: [raises-exception]
d = Drift(L=1.0, Ksol=0.1)
bl = Beamline([d], species_ref=Species("electron"), pc_ref=1e9)
track(bl, v0=zeros(1, 6))
```

```{code-cell} python
:tags: [raises-exception]
d = sb.Drift(L=1.0, Ksol=0.1)
bl = sb.Beamline([d], species_ref=sb.Species("electron"), pc_ref=1e9)
sb.track(bl, v0=np.zeros((1, 6)))
```

```{code-cell} julia
d.tracking_method = SolenoidKick()
track(bl, v0=[1e-3 0 0 0 0 0]).v[turn=1, particle=1]
```

```{code-cell} python
d.tracking_method = sb.SolenoidKick()
sb.track(bl, v0=[[1e-3, 0, 0, 0, 0, 0]]).v(turn=1, particle=1)
```

(track.steps)=
## Integration Steps and Slices

The tracking method decides *how* each integration step is taken. How many steps are taken,
and a few other settings, are set in the element's `UniversalParams`:

- `n_steps` or `ds_step`: the number of integration steps, or the largest length of each step.
  Setting one of these sets the other (`n_steps = ceil(L / n_slices / ds_step)`, and the
  steps all have the length `L / n_slices / n_steps`).
- `n_slices`: the number of slices to split the element into, each with `n_steps`
  integration steps. Collective effects (see [Collective Effects](collective.md)) and a
  ramping reference energy are recomputed and applied once per slice. If you only need more
  accuracy, increase `n_steps` instead, which is faster.
- `fringe_at`: which ends of the element include fringe fields (see
  [Fringe Tracking](#track.fringe)). Fringe fields are only included at the ends of the whole
  element, not between its slices.
- `rad_damping`: `true` if tracking should include the deterministic damping effect of radiation
- `rad_fluctuations`: `true` if tracking should include the stochastic kicks of radiation

```{code-cell} julia
sf = Sextupole(L=0.2, Kn2=1.2, n_steps=4, rad_damping=true)
```

```{code-cell} python
sf = sb.Sextupole(L=0.2, Kn2=1.2, n_steps=4, rad_damping=True)
```

Patches, maps, and elements tracked with `SaganCavity` (see [Sagan Cavity](#track.sagan) below,
whose kicks are set by `n_cells`) are always tracked in one step, so `n_steps` must be 1 for
them. Elements with a patch or a map, and presently elements tracked with `SaganCavity`, also
cannot be sliced.

(track.body)=
## Body Tracking

The tracking methods below track the body of an element, between its ends.

### Symplectic Integrators

`DriftKick`, `MatrixKick`, `BendKick`, `SolenoidKick`, and `Implicit` are the various symplectic
integrators provided in SciBmad. The first four split the motion through the element into a simple part that can be solved directly, and "kicks" with the rest in between. They differ in how the motion is split:

- `DriftKick`: drifts exactly, and kicks with all of the multipoles. This works for any
  straight element without a solenoid field, including RF cavities.
- `MatrixKick`: tracks an approximate energy-dependent quadrupole, and kicks with its
  corrections and other multipoles. This is usually the best choice for straight, aligned elements
  with a strong quadrupole field.
- `SolenoidKick`: tracks through the solenoid field exactly, and kicks with the rest of the
  multipoles. This works for any straight element, with or without a solenoid field,
  including RF cavities.
- `BendKick`: tracks through a bending coordinate system and dipole strength exactly, and kicks with 
  the rest of the multipoles. This is the usual choice for elements that bend the reference trajectory (see [BendParams](#bend.params)).
- `Implicit`: an implicit integrator for arbitrary electromagnetic fields defined by a
  four-potential (see `FourPotentialParams`). All fields in the element must be included in
  the four-potential.

All of these take the same two settings:

```{docstring} DriftKick
```

`Implicit` also has `use_newton` specifying if a Newton iteration should be used for implicit solve (default is `false`, to use fixed point iteration):

```{docstring} Implicit
```

A higher order integrator is more accurate per step, but each step takes longer: with the
optimized schemes, an order 4 step is made of 5 second order steps, and an order 6 step of
13. Whether you get more accuracy for the same speed by increasing the order or by
increasing the number of steps depends on the element, so it is worth checking for your
lattice.

If an element is a pure drift, a pure bend, or a pure solenoid, it is tracked through
exactly, and the order and number of steps don't change the result. The exception is when
radiation is included, because the radiation is applied at each integration step. The steps
are still taken in any case, so [callbacks](#track.callbacks) (e.g. used by `twiss` to
compute its results inside elements) are executed at every step.

### Exact

```{docstring} Exact
```

`Exact` is used for elements that are not integrated in steps: patches, maps, markers, and
thin (zero length) multipoles. It can also track exactly through a nonzero length element
with no field (a drift), only a solenoid field, only a dipole field (also in a bend), or only
an electric dipole field (`EMultipoleParams`). Setting the length of an element to zero
switches its tracking method to `Exact` automatically.

### Runge Kutta

```{docstring} RK4
```

`RK4` integrates the equations of motion through an arbitrary electromagnetic field, defined
as a function of the particle position and time in [EMFieldParams](#emfield.params),
together with any multipoles and bend in the element. It is not symplectic, and does not
support spin tracking at the moment.

(track.sagan)=
### Sagan Cavity

```{docstring} SaganCavity
```

See [SaganCavity Tracking](sagancavity-tracking.md) for how to use it, and
[SaganCavity Physics](sagancavity-physics.md) for the model.

(track.fringe)=
## Fringe Tracking

At the ends of a magnet, the field changes between zero and its value in the body. The two ends
are tracked with the element's fringe field models: `fringe_in` at the entrance and `fringe_out`
at the exit. Every element kind sets a default model for both ends, for example for the
quadrupole `qf` from the beginning of this page:

```{code-cell} julia
qf.fringe_in
```

```{code-cell} python
qf.fringe_in
```

At present the only model is `HardEdge`, the limit of a fringe field of zero length. Its
`max_bmultipole` is the highest multipole with an edge (2: up to the sextupole), and
`cylindrical_dipole` chooses the edge of a dipole field. For an `SBend` it is `false` by
default; the docstring below describes both settings in full.

The edges of a bend with face angles focus the beam. In this FODO cell the bends are rectangular:
their face angles `e1` and `e2` are each half the bend angle.

```{code-cell} julia
@elements begin
  qa = Quadrupole(Kn1=0.36, L=0.5)
  qb = Quadrupole(Kn1=-0.36, L=0.5)
  dc = Drift(L=1.0)
  br = SBend(L=2.0, angle=pi/20, e1=pi/40, e2=pi/40)
end
cell = Beamline([qa, dc, br, dc, qb, dc, br, dc], species_ref=Species("electron"), pc_ref=18e9)
tw = twiss(cell)
tw.q1, tw.q2 # (0.1272, 0.1489)
```

```{code-cell} python
with sb.elements():
    qa = sb.Quadrupole(Kn1=0.36, L=0.5)
    qb = sb.Quadrupole(Kn1=-0.36, L=0.5)
    dc = sb.Drift(L=1.0)
    br = sb.SBend(L=2.0, angle=np.pi/20, e1=np.pi/40, e2=np.pi/40)
cell = sb.Beamline([qa, dc, br, dc, qb, dc, br, dc], species_ref=sb.Species("electron"),
                   pc_ref=18e9)
tw = sb.twiss(cell)
tw.q1, tw.q2  # (0.1272, 0.1489)
```

Without the face angles, the tunes would be (0.1487, 0.1274). The horizontal edge focusing comes
from the face angles, and the vertical edge focusing from the fringe field of the dipole. With
`max_bmultipole = -1`, only a solenoid field keeps its edge, so the bends have no dipole edge. The
vertical edge focusing is then gone, and the horizontal edge focusing stays:

```{code-cell} julia
br.fringe_in = HardEdge(max_bmultipole=-1)
br.fringe_out = HardEdge(max_bmultipole=-1)
twm = twiss(cell)
twm.q1, twm.q2 # (0.1272, 0.1274)
```

```{code-cell} python
br.fringe_in = sb.HardEdge(max_bmultipole=-1)
br.fringe_out = sb.HardEdge(max_bmultipole=-1)
twm = sb.twiss(cell)
twm.q1, twm.q2  # (0.1272, 0.1274)
```

These models have `cylindrical_dipole = true`, the default of `HardEdge`, unlike the default model
of an `SBend`. Without a dipole edge this makes no difference here, but with `max_bmultipole` of 0
or more it would change the dipole edge: give `cylindrical_dipole = false` as well to keep the
dipole edge of an `SBend`.

An end has no fringe field at all if `fringe_at` leaves it out, or if its model is `nothing`.
The field then ends at the plane of the element's end, so the face angle of that end has no
effect either.

```{docstring} HardEdge
```
