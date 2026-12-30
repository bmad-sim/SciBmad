const TENG_EDWARDS_COAST = [   
  "beta1"  ,
  "phi1"   ,
  "dx"     ,
  "x"      ,
  "beta2"  ,
  "phi2"   ,
  "dy"     ,
  "y"      ,
  "slip"   ,
  "alpha1" ,
  "alpha2" ,
  "px"     ,
  "py"     ,
  "z"      ,
  "pz"     ,
  "dpx"    ,
  "dpy"    ,
  "gammac" ,
  "c11"    ,
  "c12"    ,
  "c21"    ,
  "c22"    ,
]

const TENG_EDWARDS = [   
  "beta1"  ,
  "phi1"   ,
  "dx"     ,
  "x"      ,
  "beta2"  ,
  "phi2"   ,
  "dy"     ,
  "y"      ,
  "slip"   ,
  "phi3"   ,
  "alpha1" ,
  "alpha2" ,
  "px"     ,
  "py"     ,
  "z"      ,
  "pz"     ,
  "dpx"    ,
  "dpy"    ,
  "gammac" ,
  "c11"    ,
  "c12"    ,
  "c21"    ,
  "c22"    ,
  "dampdec1",
  "dampdec2",
  "dampdec3",
]

base_cols::Vector{String} = ["index", "name", "kind", "s"]

"""
    twiss(bl::Beamline; kwargs...)

General function to compute the (parametric and nonlinear) optics of a `Beamline`. 
Returns a `Twiss` struct that contains the (amplitude-dependent) (spin) tunes/slip, and a 
dataframe of the lattice functions at each specified integration step. By default, lattice 
functions of the Sagan-Rubin/Edwards-Teng coupling formalism are computed in the dataframe 
at every integration step. The columns are read at locations of the beamline, e.g. 
`tw.beta1[qd]` at the beginning of the element `qd` (see [`TwissColumn`](@ref)), and the 
whole table is `tw.df`.

The `cols` keyword argument can be set to customize what quantities will be computed and 
stored as columns in the returned dataframe. E.g., 
```julia
tw = twiss(bl; cols=["beta1"])
```
will compute only the horizontal-like beta function. We can also specify so-called 
"resonance driving terms"/"detune coefficients" of the nonlinear effective Hamiltonian,
```julia
tw = twiss(bl; cols=["beta1", "h3000"])
```
The truncation orders of the Taylor series are chosen from the columns.

An arbitrary order chromatic derivative of any scalar-valued column can be taken using the 
syntax `d<column>_<order>`. If `order==1`, then the `_1` can be omitted. E.g., the linear and 
2nd order dispersions, as well as ∂β₁/∂δ can be computed with
```julia
tw = twiss(bl; cols=["dx", "dx_2","dbeta1"])
```
The summary values are not columns: `chrom=1` gives the chromaticities, `tw.dq1` and `tw.dq2`.

Chromatic derivatives need a beam without synchrotron motion: `rf_on=false` if there are RF
cavities.

To customize the output, such as computing higher order (chromatic) lattice functions, spin 
lattice functions/tune, amplitude-dependent tunes, and parametric quantities, see the 
keyword arguments:

## Keyword arguments
- `at::Union{Colon, AbstractVector}`: Where to compute the lattice functions (the rows of the
    table): a vector of locations, each as one index of a column (see [`TwissColumn`](@ref)):
    elements (at the beginning of each placement), beamline indexes, names (as for
    `findelements`), and s-ranges (tuples). Default `:`, every integration step and the end of
    the beamline. An entry that is not in the beamline is an error; in a part of the beamline
    (`start`, `stop`) only the locations in the part are computed.
- `start`, `stop`: Elements (or their beamline indexes) to compute the optics of only
    a part of the beamline: from the beginning of `start` (default: the first element) to the
    beginning of `stop` (default: the end of the beamline). Without `initial` or `a_initial`
    these are the periodic optics of that part by itself (e.g. of one cell of a ring),
    with them those of an open line that starts at `start`. `s` and `index` in the table are
    those of the whole beamline, phases are counted from `start`, and the last row is the
    beginning of `stop`.
- `in_body_coordinates::Bool`: If `true` the lattice functions inside misaligned elements are not
    transformed back to the reference curve coordinates. Default is `false`
- `rf_on::Bool`: If `false`, then any `RFParams` in any `LatElement`s are ignored for the 
    entirety of the Twiss tracking and calculation. Default is `true`
- `order::Integer`: The order in the phase space coordinates of the Taylor series of the map. The
    columns set the lowest one (e.g. 2 for "h3000"); a higher `order` gives the summary values as 
    functions of the amplitudes: the tunes to first order in the actions (`tw.q1[J1=1]`) need 3, 
    each further order 2 more. Default is 1
- `chrom::Integer`: The number of derivatives in δ that every quantity is computed with, for beams
    without synchrotron motion. With `chrom=1` these are the chromaticities (`tw.dq1`, `tw.q1[delta=1]`),
    and the first derivative of the slip factor (`tw.etac[delta=1]`); the dispersion is a quantity 
    of its own, computed by default. The columns set the lowest one (e.g. 1 for "dbeta1" and 
    "dx_2"). Default is 0
- `tpsa`: The definition of the TPSA (a GTPSA `Descriptor`) to use for the Twiss calculation, needed for
    parametric normal forms and lattice functions. Default is, without synchrotron motion, 
    `Descriptor(5, order; np=1, po=chrom+1, to=order+chrom, no=[order, order, order, order, 1, chrom+1])`
    (δ is a parameter of the TPSA, its 6th differential, and `z` is only needed to first order), or 
    lower orders if only columns are asked for; else `Descriptor(6, order)`.
- `initial`: The lattice functions at the start of an "open" line (e.g. a transfer line), by name:
    `beta1`, `beta2` (required), `alpha1`, `alpha2`, the coupling `c11`, `c12`, `c21`, `c22`, the
    dispersion `dx`, `dpx`, `dy`, `dpy`, and the orbit `x`, `px`, `y`, `py`, `z`, `pz` (all 0 if
    not given; `pz` is δ, else `delta0`), with the meanings of the columns of the same names.
    A `NamedTuple`, a `Dict` (with `Symbol` or `String` keys), a `Context` (whose variables can
    then be knobs of a match), or a row of another table (`tw.df[end, :]`; its other columns are
    ignored). The values may be Taylor series in GTPSA parameters, not in the phase space
    variables or δ. The beam has no synchrotron motion: RF cavities with voltage need
    `rf_on=false` (or a 6D `a_initial`).
    Default is `nothing`, to compute the periodic ("closed") lattice functions
- `a_initial::Union{DAMap,Nothing}`: A `DAMap` of the initial transformation from normal form 
    coordinates to laboratory coordinates, to compute the lattice functions of an "open" line
    (instead of `initial`). A coasting `a_initial` (without synchrotron motion) also needs
    `rf_on=false` if the line has RF cavities with voltage. Default is `nothing`
- `damping::Union{Bool,Nothing}`: Specifies if radiation damping is included. Default is `nothing`,
    which will auto-detect from `a_initial` or the periodic `a`.
- `delta0`: If the beam is coasting (no longitudinal oscillations), then the optics will 
    be computed around this delta-dependent orbit. Else, this will be an initial guess for the 
    6D closed orbit calculation. Default is `0.`. If `a_initial` is provided then this will be ignored, 
    UNLESS `a_initial` is coasting, in which case this will set the value for δ. With `initial`, it
    is δ if `initial` has no `pz`.
- `v0`: Initial guess for the closed orbit finder if `a_initial` is not provided, else setting this 
    will override the orbit expansion origin coordinates in `a_initial.v0`. Not with `initial`,
    which gives the orbit.
- `spin::Bool`: If `true`, spin is included in the Twiss calculation: the spin tune, and `n0x` ... `n0z`, `dnx` ... `dnz`,
    `lx` ... `mz` in the default table. Default is `false`, or `true` if 
    `a_initial` includes spin.
- `spin_phase`: The spin phasing function `phispin`, which chooses the periodic spin directions l and m: a function
    of `p`, with the fields `p.s` (from the start of the table), `p.C` (the length of the table, for a ring the
    circumference), `p.qspin` (the spin tune, from 0 to 1) and the vectors `p.n0`, `p.l0`, `p.m0`, that returns the
    phase on the closed orbit in units of 2π. From the start to the end it must change by `p.qspin`, up to a
    whole number. (They can be Taylor series in δ and parameters. The part of the spin tune that depends on the
    amplitudes is added in proportion to `p.s`.) Default is `p.qspin*p.s/p.C`. See the columns `lx` and `phispin` in the extended help.
- `base_cols`: A vector of "base columns", that will always be included in the Twiss dataframe regardless 
    of what is specified in `cols`. Defaults to the global variable `SciBmad.base_cols`, which defaults 
    to `["index", "name", "kind", "s"]`.
- `cols`: A vector of columns to include in the Twiss dataframe. See the extended help for all possible 
    columns.
- `as_taylor_series::Union{Bool,Nothing}`: If `true`, the lattice functions in the dataframe are 
    returned as Taylor series types - this will be necessary if doing parametric normal form. Default 
    is `nothing`, which autoselects to `false` if there are no parameters in the GTPSA, and `true` if 
    there are parameters.
- `coast_tol`: Tolerance for the first-order delta dependences on each of the phase space variables below 
    which coasting beam is assumed, passed to `find_closed_orbit`. Default is `1e-14`.
- `symplectic_tol::Float64`: Tolerance of symplectic condition violation, above which radiation damping 
    is assumed. Default is `1e-8`.
- `batch_index::Int`: If any element parameters are `BatchParam`, sets which index in the batch the `twiss`
    should be evaluated at. Default is `1`. Batched element lengths and a batched reference
    energy are not supported in `twiss` yet.

To see a description of all quantities available to include in `cols`, see the extended help 
section using `??twiss`

# Extended help

Columns to include in `cols` are detailed below. As a reminder, an arbitrary order chromatic derivative 
of *any* scalar-valued output can be computed using the syntax "d<column>_<order>" (e.g. "dx_1" is the 
linear dispersion). The advances (`phi1`, `phi2`, `phi3`, `slip`, `zadv`, `phispin`, `dampdec1` ...) also
have derivatives in the amplitudes (the actions J₁, J₂, and J₃ with synchrotron motion): e.g.
"phi1[J1=1]" is ∂φ₁/∂J₁ and "slip[delta=1, J2=1]" is ∂²slip/∂δ∂J₂, read with
`tw.phi1[location, J1=1]`. Between two rows they are those of the canonical normal form (see
`factorise`); over a whole turn they are the derivatives of the tunes.

- `index`  : Beamline index of the containing `LatElement`
- `name`   : Name of the containing `LatElement`
- `kind`   : Kind of the containing `LatElement`
- `s`      : s-position of the row (may be inside of `LatElement`)
- `beta1`  : Horizontal-like beta function of the Sagan-Rubin/Edwards-Teng coupling formalism
- `beta2`  : Vertical-like beta function of the Sagan-Rubin/Edwards-Teng coupling formalism
- `alpha1` : Horizontal-like alpha function of the Sagan-Rubin/Edwards-Teng coupling formalism
- `alpha2` : Vertical-like alpha function of the Sagan-Rubin/Edwards-Teng coupling formalism
- `phi1`   : Horizontal-like phase advance in units of [2π]
- `phi2`   : Vertical-like phase advance in units of [2π]
- `phi3`   : Longitudinal-like phase advance in units of [2π]
- `dampdec1`: Horizontal-like damping decrement
- `dampdec2`: Vertical-like damping decrement
- `dampdec3`: Longitudinal-like damping decrement
- `slip`   : Derivative of z/β with δ (β the velocity of the particle) from the start of the table (with `as_taylor_series=true` as
    a function of δ and of the amplitudes): -c times the change of the
    arrival time per unit δ [m]
- `zadv`   : Change of z from the start of the table without synchrotron motion [m]: of the orbit, and 
    with `delta`, `J1`, `J2` (below) as a function of δ and of the amplitudes. As the phases, it is 
    that of the canonical coordinates of the normal form; over whole turns the part with the amplitudes 
    is the average of the change of z over the phases of the oscillations
- `x`      : Orbit canonical x coordinate
- `px`     : Orbit canonical px coordinate
- `y`      : Orbit canonical y coordinate
- `py`     : Orbit canonical py coordinate
- `z`      : Orbit canonical z coordinate
- `pz`     : Orbit canonical pz coordinate
- `zx`     : Adiabatic dependence of x on initial longitudinal position/time (AKA "crab dispersion") 
- `zpx`    : Adiabatic dependence of px on initial longitudinal position/time (AKA "crab dispersion")
- `zy`     : Adiabatic dependence of y on initial longitudinal position/time (AKA "crab dispersion")
- `zpy`    : Adiabatic dependence of py on initial longitudinal position/time (AKA "crab dispersion")
- `nx`     : Invariant spin field x-component (recommended to use with `as_taylor_series=true`)
- `ny`     : Invariant spin field y-component (recommended to use with `as_taylor_series=true`)
- `nz`     : Invariant spin field z-component (recommended to use with `as_taylor_series=true`)
- `n0x`    : Closed orbit periodic spin direction x-component
- `n0y`    : Closed orbit periodic spin direction y-component
- `n0z`    : Closed orbit periodic spin direction z-component
- `l0x`, `l0y`, `l0z`, `m0x`, `m0y`, `m0z`: Two spin directions on the closed orbit orthogonal to n0 and to each
    other, transported by the spin from the start of the table (not periodic)
- `lx`, `ly`, `lz`, `mx`, `my`, `mz`: The two directions orthogonal to the invariant spin field n
    that complete the invariant frame field (l, n, m): one-turn periodic functions of phase space. On the closed
    orbit they are l0 and m0 turned back by the spin phase: l = cos(2πψ) l0 - sin(2πψ) m0 and
    m = sin(2πψ) l0 + cos(2πψ) m0, with ψ = `phispin`. By default ψ = qspin⋅s/C, so that a spin precesses at a
    constant rate around n0 with respect to l and m (Hoffstaetter, _High-Energy Polarized Proton Beams_,
    Eq. (2.50)). Another choice of ψ (`spin_phase`) gives other l and m, but the same n, l0, m0 and spin tune
- `phispin`: The spin phase ψ in units of [2π] (periodic tables only, see `lx`)
- `N`      : N matrix of the Sagan-Rubin coupling formalism
- `Vi`     : V⁻¹ matrix of the Sagan-Rubin coupling formalism
- `c11`    : [1,1] component of the Sagan-Rubin coupling matrix C
- `c12`    : [1,2] component of the Sagan-Rubin coupling matrix C
- `c21`    : [2,1] component of the Sagan-Rubin coupling matrix C
- `c22`    : [2,2] component of the Sagan-Rubin coupling matrix C
- `gammac` : Coupling factor of the Sagan-Rubin coupling formalism
- `r<ij>`  : Component [i,j] (i, j from 1 to 6) of the linear transfer matrix from the start of
    the table (the beginning of the beamline, `start`, or the start of an open line) to the
    row: ∂zᵢ/∂zⱼ, with z = (x, px, y, py, z, pz) at the row and zⱼ at the start, around the orbit
- `m<ij>`  : Component [i,j] of the periodic matrix at the row (periodic tables only: from the row
    once through the beamline, or the part from `start` to `stop`, back to the row)
- `w1a`    : Horizontal-like Montague function "a" component, from ∂α/∂δ and ∂β/∂δ
- `w2a`    : Vertical-like Montague function "a" component, from ∂α/∂δ and ∂β/∂δ
- `w1b`    : Horizontal-like Montague function "b" component, from ∂α/∂δ and ∂β/∂δ
- `w2b`    : Vertical-like Montague function "b" component, from ∂α/∂δ and ∂β/∂δ
- `w1`     : Horizontal-like Montague function, from ∂α/∂δ and ∂β/∂δ
- `w2`     : Vertical-like Montague function, from ∂α/∂δ and ∂β/∂δ
- `H1`     : De Moivre-Ripken H¹ matrix (see E. Forest, _From Tracking Code to Analysis_)
- `H2`     : De Moivre-Ripken H² matrix (see E. Forest, _From Tracking Code to Analysis_)
- `H3`     : De Moivre-Ripken H³ matrix (see E. Forest, _From Tracking Code to Analysis_)
- `B1`     : De Moivre-Ripken B¹ matrix (see E. Forest, _From Tracking Code to Analysis_)
- `B2`     : De Moivre-Ripken B² matrix (see E. Forest, _From Tracking Code to Analysis_)
- `B3`     : De Moivre-Ripken B³ matrix (see E. Forest, _From Tracking Code to Analysis_)
- `E1`     : De Moivre-Ripken E¹ matrix (see E. Forest, _From Tracking Code to Analysis_)
- `E2`     : De Moivre-Ripken E² matrix (see E. Forest, _From Tracking Code to Analysis_)
- `E3`     : De Moivre-Ripken E³ matrix (see E. Forest, _From Tracking Code to Analysis_)
- `a`      : (Nonlinear) map to transform from Floquet variables to laboratory variables
- `a0`     : (Nonlinear) map to transform to the parameter-dependent fixed point
- `a1`     : Linear normalizing map around the parameter-dependent fixed point, including nonlinear parameter dependence
- `a2`     : Nonlinear part of the normalizing map, around the parameter-dependent fixed point
- `as`     : (Nonlinear) spin normalizing map
- `h<ijkl>`   : The "ijkl" resonance driving term/detune coefficient/nonlinear effective Hamiltonian monomial for the coasting beam case
- `h<ijklmn>` : The "ijklmn" resonance driving term/detune coefficient/nonlinear effective Hamiltonian monomial including longitudinal oscillations
"""
function twiss(
  bl::Beamline; 

  at::Union{Colon, AbstractVector, _Locations} = :,
  start::Union{Nothing,Integer,LatElement} = nothing,
  stop::Union{Nothing,Integer,LatElement} = nothing,
  in_body_coordinates::Bool = false, 
  rf_on::Bool = true,

  # GTPSA truncation order sets:
  order::Union{Nothing,Integer} = nothing,
  chrom::Union{Nothing,Integer} = nothing,
  tpsa = nothing,
  # (internal, from expressions: the truncation orders needed, the knobs the lattice depends on, and for an open line
  # a_initial as a function of the TPSA and of the knobs in it: `initial` and `a_initial` are its values then)
  _orders::Union{Nothing,NTuple{3,Int}} = nothing,
  _knobs = nothing,
  _start = nothing,

  initial                           = nothing,
  a_initial::Union{Nothing,DAMap}   = nothing, 
  damping::Union{Nothing,Bool} = nothing, # nothing = auto-detect from a_initial

  # Initial input, CO guess if periodic, initial orbit if not periodic
  delta0::Union{Nothing,Number} = nothing, # (0 unless initial has pz)
  v0::Union{Nothing,Matrix} = nothing, # (from delta0 or a_initial, below)

  # The lattice functions to compute
  spin::Bool      = isnothing(a_initial) ? false : !isnothing(a_initial.q),
  spin_phase      = nothing, # (nothing: qspin*s/C)
  base_cols       = SciBmad.base_cols,
  cols            = nothing, # (de_moivre ? DE_MOIVRE : TENG_EDWARDS)..., (spin ? SPIN : Function[])...],\
  as_taylor_series::Union{Nothing,Bool} = nothing, # nothing = auto-select (if nn > 6, true, else false)

  coast_tol = 1e-14, 
  symplectic_tol = 1e-8, # Tolerance below which to include damping
  batch_index::Int=1,
  )

  if !isnothing(start) || !isnothing(stop)
    # A part of the beamline: the twiss of a Beamline of these elements (inheriting from those
    # of bl, with the same reference and context) at the locations of `at` in the part, with the
    # s and the indexes of the whole one
    n_ele = length(bl.line)
    i_start = isnothing(start) ? 1 : _element_index(bl, start, "start")
    i_stop = isnothing(stop) ? n_ele + 1 : _element_index(bl, stop, "stop")
    1 <= i_start < i_stop <= n_ele + 1 ||
      error(lazy"`start` must be before `stop` in the beamline (indexes $i_start and $i_stop)")
    part = Beamline(bl.line[i_start:i_stop-1]; species_ref=bl.species_ref,
                    p_over_q_ref=bl.p_over_q_ref, context=bl.context)
    ls = _line_steps(bl)
    locs = _at_locations(bl, (i_start, i_stop), at, ls)
    at_part = _Locations([i == -1 || i == i_stop ? (-1, 0) : (i - i_start + 1, k)
                          for (i, k) in locs])
    tw = twiss(part; at=at_part, in_body_coordinates, rf_on, order, chrom, tpsa,
               _orders, _knobs, _start, initial, a_initial, damping, delta0, v0, spin, spin_phase, base_cols, cols, as_taylor_series,
               coast_tol, symplectic_tol, batch_index)
    part_table(tw, s) = _twiss_part_table(tw, bl, i_start, i_stop, locs, s)
    if !(tw isa _TwissTask)
      s = first(_location_info(bl, locs, ls))
      return part_table(tw, hasproperty(tw.df, :s) && eltype(tw.df.s) <: TI.AbstractTPS ? s : scalar.(s))
    end
    return _TwissTask(tw.core, tw.setup, tw.orders, tw.fixed, tw.variation, tw.knobs,
                      (table, index) -> part_table(table, _rows_s(bl, locs, _knobs, tw.setup.tpsa, index)))
  end

  if !isnothing(initial)
    # The start of an open line by its Twiss parameters: a_initial is made from them below (with
    # the Descriptor), the orbit is v0
    isnothing(a_initial) || error("Give either `initial` or `a_initial`, not both")
    isnothing(v0) || error("`initial` gives the initial orbit (`x`, `px`, ...): `v0` is not used")
    spin && error("`initial` has no spin: for spin use `a_initial`")
    v0, tpsa_initial = _initial_v0(initial, delta0)
    if isnothing(tpsa)
      tpsa = tpsa_initial
    elseif !isnothing(tpsa_initial) && tpsa_initial != tpsa
      error("Specified `tpsa` disagrees with that of the values of `initial`")
    end
    v0_and_coast = (v0, true)
  else
    delta0 = something(delta0, 0.0)
    if isnothing(v0)
      v0 = [0. 0. 0. 0. 0. delta0]
      if !isnothing(a_initial)
        v0[1:length(a_initial.v0)] .= a_initial.v0
      end
    end
    if isnothing(a_initial)
      v0_and_coast = co_and_coast(bl, v0, rf_on, coast_tol, batch_index)
    else
      v0_and_coast = (v0, isodd(NNF.nvars(a_initial)))
    end
  end
  # An open line started without synchrotron motion (initial, a coasting a_initial): its maps
  # can't hold the energy change of a cavity, which would be lost silently
  if (!isnothing(initial) || !isnothing(a_initial)) && v0_and_coast[2] && rf_on &&
     any(ele -> !isnothing(ele.RFParams) && !(ele.voltage isa Number && iszero(ele.voltage)),
         bl.line)
    error("`initial` and a coasting `a_initial` describe a beam without synchrotron motion, " *
          "and this line has RF cavities with voltage: use `rf_on=false`, or a 6D `a_initial`")
  end

  coast = v0_and_coast[2]
  # The δ of the orbit of a coasting beam (delta0). In the maps δ is a parameter without a value:
  # it is added to the tracked coordinates and taken off the tracked maps again
  delta_orbit = coast ? Float64(v0_and_coast[1][6]) : 0.0

  default_cols = nothing
  if isnothing(cols)
    cols = coast ? TENG_EDWARDS_COAST : TENG_EDWARDS
    if spin
      # (l and m are periodic: not for an open line)
      cols = [cols; "n0x"; "n0y"; "n0z"; "dnx"; "dny"; "dnz";
              isnothing(a_initial) ? ["lx", "ly", "lz", "mx", "my", "mz"] : String[]]
    end
    default_cols = cols
  end

  cols = [_normalize_col(c) for c in cols]

  isnothing(spin_phase) || spin && isnothing(a_initial) ||
    error("`spin_phase` is for the spin directions l and m of a periodic table: it needs `spin=true`, and no `a_initial`")

  # Only the orbit asked for (for a coasting beam also its derivatives in δ, as the dispersion):
  # the rows only need the translation to the fixed point (see _twiss_push_a)
  orbit_only = !spin && all(c -> _orbit_col(c, coast), Iterators.flatten((base_cols, cols)))
  # The transfer matrix from the start and the one-turn matrix (r and m columns) need the map
  # from the start to every row
  transfer = any(c -> occursin(r"^d?[rm][1-6][1-6](?:_[1-9])?$", c),
                 Iterators.flatten((base_cols, cols)))

  # Without `order` and `chrom`, the truncation orders are those the columns need (as TwissExpr
  # chooses them); with synchrotron motion both are the same
  orders = isnothing(_orders) ? _twiss_auto_orders(cols) : _orders
  explicit_orders = !isnothing(order) || !isnothing(chrom)
  if explicit_orders
    order = something(order, 1)
    chrom = something(chrom, 0)
    orders = max.(orders, _explicit_orders(order, chrom))
  end

  if !isnothing(a_initial)
    if !isnothing(tpsa) && _tpsa(first(a_initial.v)) != tpsa
      error("Specified `tpsa` disagrees with that of `a_initial`")
    end
    isnothing(_start) && (tpsa = _tpsa(first(a_initial.v)))
    if spin && isnothing(a_initial.q)
      error("Unable to propagate spin: `a_initial` does not include spin")
    elseif !spin && !isnothing(a_initial)
      a_initial = DAMap(v0=a_initial.v0, v=a_initial.v, nv=NNF.nvars(a_initial), np=NNF.nparams(a_initial), s=a_initial.s)
    end
  end

  if isnothing(tpsa)
    # (withdesc: it does not become the current one)
    tpsa = GTPSA.withdesc(() -> isnothing(_knobs) ? _twiss_tpsa(orders, coast) : _knobs_tpsa!(_knobs, orders, coast))
  elseif explicit_orders
    @info "`tpsa` has been explicitly provided: ignoring `order`/`chrom` inputs"
  end

  # Of the default columns those that the TPSA has with their dependence on the parameters
  if coast && !isnothing(default_cols) && !_has_delta_params(tpsa)
    left_out = filter(c -> c in default_cols && _col_delta(c), cols)
    isempty(left_out) || @info "`tpsa` has no products of δ and the parameters: without the columns $(join(left_out, ", "))" maxlog=1
    setdiff!(cols, left_out)
  end

  if !coast && explicit_orders && chrom != 0
    error("""
    You specified `chrom`, but this beamline has synchrotron motion. Please turn off RF 
    cavities to get delta-dependent lattice functions.
    """)
  end

  if !isnothing(initial)
    a_initial = _twiss_initial_map(initial, tpsa)
  end

  # Check if output are TPSA in parameters (delta excluded)
  if isnothing(as_taylor_series)
    if TI.ndiffs(tpsa) > 6
      as_taylor_series = true
    else
      as_taylor_series = false
    end
  end

  # The rows of the table are the locations of `at`. The beginning and the end of the beamline
  # are always tracked: the first and the last location
  ls = _line_steps(bl)
  rows = _at_locations(bl, (1, length(bl.line) + 1), at, ls)
  include_start = !isempty(rows) && first(rows) == (1, 0)
  include_end = !isempty(rows) && last(rows) == (-1, 0)
  locs = [include_start ? Tuple{Int,Int}[] : [(1, 0)]; rows;
          include_end ? Tuple{Int,Int}[] : [(-1, 0)]]
  s, idxs, names, kinds, step_save, ele_steps = _location_info(bl, locs, ls)
  p_over_q_ref = bl.p_over_q_ref isa TimeDependentParam ? bl.p_over_q_ref(0) : bl.p_over_q_ref

  # The maps and the table are computed for the types of the lengths and of the reference, known
  # only at run time, and with coast, spin and as_taylor_series as types: through invokelatest,
  # which inference does not follow (else code inferred for any type, invalidated when packages
  # add methods, e.g. for GPU arrays, would be compiled)
  setup = (; bl, locs, p_over_q_ref, rf_on, batch_index, in_body_coordinates, s, idxs, names, kinds, step_save,
       ele_steps, rows, include_start, include_end, a_initial, tpsa,
       v0_and_coast, delta_orbit, damping, symplectic_tol, base_cols, cols, orbit_only,
       transfer, spin_phase, start=_start, fixed=nothing, knobs=nothing, variation=nothing)
  core(setup) = Base.invokelatest(_twiss_core, Val(coast), Val(spin), Val(as_taylor_series), setup)::Twiss
  isnothing(_knobs) && return core(setup)
  # With knobs (from expressions) a task, for _run_tasks!: the parts that follow do not read the lattice but
  # to track, so that several can run in threads
  # (of an open line only the linear maps, for the whole turns)
  fixed(every_step, order, index) = !isnothing(a_initial) ? (; tr_steps=every_step ? _twiss_linear_steps(Val(coast), setup) : nothing) :
    Base.invokelatest(_twiss_fixed, Val(coast), Val(spin), setup, _knobs, every_step, order, index)
  variation(fixed) = Base.invokelatest(_twiss_variation, Val(coast), Val(spin), setup, fixed, _knobs, orders)
  return _TwissTask(core, setup, orders, fixed, variation, _knobs, (table, index) -> table)
end

# A twiss call with knobs: the tables of the chunks of the knobs, post(core((; setup..., fixed, ...)), index), from the
# fixed point as a function of δ and the knobs (setup.start: from that map, of an open line)
struct _TwissTask
  core::Any
  setup::Any
  orders::NTuple{3,Int}
  fixed::Any
  variation::Any
  knobs::Any
  post::Any
end
# (whole turns of the phases, see _twiss_core)
_every_step(setup) = length(setup.step_save) < last(setup.step_save) + 1 || setup.orbit_only

function _twiss_core(::Val{coast}, ::Val{spin}, ::Val{as_taylor_series},
                     setup) where {coast, spin, as_taylor_series}
  (; bl, p_over_q_ref, rf_on, batch_index, in_body_coordinates, s, idxs, names, kinds, step_save,
     ele_steps, rows, include_start, include_end, a_initial, tpsa, v0_and_coast,
     delta_orbit, damping, symplectic_tol, base_cols, cols, orbit_only, transfer, spin_phase, start, fixed, knobs, variation) = setup
  isnothing(start) || (a_initial = start(tpsa, knobs.index))
  !isnothing(knobs) && knobs.all.lengths && (s = _rows_s(bl, setup.locs, knobs.all, tpsa, knobs.index))
  beta_gamma_ref = Vector{Float64}(undef, length(s)) # Store the reference energy at each step
  t_ref = Vector{eltype(s)}(undef, length(s)) # Store the reference time at each step (type of the lengths, e.g. TPS for parametric lengths)

  # z of a coasting beam at the start: given, with its dependence on the parameters
  z_start = !coast ? nothing : isnothing(a_initial) ? v0_and_coast[1][5] : _without_delta(a_initial.v[5])

  # The maps from the start to the rows are tracked with track, which saves them there (the steps step_save) with the
  # reference. Tracked is the translation a0 to the orbit as a function of δ and the parameters: the maps around that
  # orbit have no constant part, so that a at the start, without a0, composed with them loses no term, whatever the
  # orders of the TPSA. For an open line a0 is that of a_initial; for a periodic one it is found first. If all orders
  # of the TPSA are the same, the identity at the closed orbit (a0_rows is nothing) does as well.
  # The phases of the rows are known modulo 1 (see _store_twiss!). If the rows are not all integration steps they can
  # be more than half a turn apart, and whole turns come from the linear maps to every step (tr_steps, _twiss_turns)
  locations = (s, idxs, names, kinds, ele_steps)
  no_locations = (similar(s, 0), Int[], String[], String[], Int[])
  n_steps_total = last(step_save)
  sparse = length(step_save) < n_steps_total + 1
  periodic = isnothing(a_initial)
  tr_steps = isnothing(fixed) ? nothing : fixed.tr_steps
  eye = _twiss_make_identity(v0_and_coast[1], tpsa, Val{coast}(), Val{spin}())
  track_map(m, locations, steps; kw...) = _twiss_track(m, bl, rf_on, batch_index, zero(s[1]), locations, steps,
                                                       in_body_coordinates, delta_orbit, p_over_q_ref; kw...)
  one_turn(m, tr) = _twiss_map(m, view(tr.bunch.v, 1, :), _view_q(tr.bunch.q))
  if !periodic
    a0_rows = NNF.factorise_a0(a_initial)
  elseif isnothing(fixed) && _check_cachable(tpsa, coast)
    a0_rows = nothing
  elseif !isnothing(fixed) || (coast && TI.ndiffs(tpsa) == 6)
    # From the linear maps (to every step for the whole turns, if needed) and orbits as Taylor series in δ and the
    # knobs alone
    if isnothing(fixed)
      fixed = _twiss_fixed(Val{coast}(), Val{spin}(), setup, nothing, _every_step(setup),
                           TI.totalord(tpsa) - _order_of_vars(tpsa, 4))
      tr_steps = fixed.tr_steps
    end
    a0_rows = _twiss_a0(eye, fixed, knobs)
  else
    a0_rows = _twiss_refined_a0(m -> one_turn(m, track_map(m, no_locations, Int[])), eye, coast)
  end

  m_start = something(a0_rows, eye)
  if !isnothing(variation)
    tr, js = variation.tr, variation.js
    maps = _varied_maps(variation, m_start, knobs.index)
    m_turn = maps[end]
  else
    if isnothing(a0_rows) && sparse && !spin && TI.ndiffs(tpsa) == 6 && TI.totalord(tpsa) == 1
      # (this is the linear map: saved at every step for the whole turns)
      tr, js = track_map(m_start, no_locations, collect(0:n_steps_total)), step_save .+ 1
      tr_steps = tr
    else
      tr = track_map(m_start, locations, step_save;
                     with_knobs=isnothing(knobs) ? nothing : _tracking_with(knobs.all, tpsa, 6, knobs.index))
      js = axes(tr.data.v, 3)
    end
    maps = _twiss_maps(m_start, tr, js)
    m_turn = one_turn(m_start, tr)
  end

  r_and_tunes = nothing
  if periodic
    n0 = !spin ? nothing : !isnothing(fixed) ? fixed.n0 :
         _twiss_n0(bl, v0_and_coast[1], rf_on, batch_index, p_over_q_ref)
    b, r, tunes = _a_r_tunes(isnothing(a0_rows) ? m_turn : inv(a0_rows) ∘ m_turn, n0)
    a_initial = isnothing(a0_rows) ? b : a0_rows ∘ b
    r_and_tunes = (r, tunes)
  end

  if isnothing(damping)
    damping = norm(NNF.checksymp(NNF.jacobian(a_initial))) > symplectic_tol
  end

  # Determine canonization level
  canonise, phase, damp = canonise_phase_damp(tpsa, coast, damping)

  # The orbit is the translation a0 of the normalizing map, which the canonization does not change
  # (the canonizing map has no constant part). Only the summary values (tunes, damping) need it, so
  # with only the orbit asked for and a coasting beam with damping (whose canonization is not in
  # NNF), they are left out
  no_summary = orbit_only && !isnothing(damp) && coast && canonise > 0
  if !no_summary
    a_initial = factorise(a_initial; canonise=canonise, damping=isnothing(damp) ? false : true,
                          compute_r=Val{false}()).a
  end

  turns = nothing
  if (sparse || orbit_only) && !no_summary
    if isnothing(tr_steps) && !sparse && isnothing(a0_rows)
      tr_steps = tr # (the identity, tracked to every step)
    elseif isnothing(tr_steps)
      tr_steps = _twiss_linear_steps(Val{coast}(), setup)
    end
    turns = _twiss_turns(tr_steps, a_initial, step_save)
  end

  # a at every row
  fac, a0s, transfers, phi1, phi2, phi3_or_slip, damp1, damp2, damp3, phispin =
    _twiss_push_a(maps, isnothing(a0_rows) ? a_initial : inv(a0_rows) ∘ a_initial, canonise, phase, damp, coast, turns,
                  orbit_only, transfer, no_summary)
  coast && !orbit_only && _set_z!(fac, a0s, phi3_or_slip, z_start)
  _twiss_reference!(beta_gamma_ref, t_ref, tr, js, s[1])
  if !isnothing(variation) && eltype(t_ref) <: TI.AbstractTPS
    for (p, j) in enumerate(knobs.index), r in eachindex(t_ref)
      TI.seti!(t_ref[r], _sums_at(variation.changes[j], step_save[r]).t_ref, 6 + p)
    end
  end

  twi = TwissInternal(s, names, kinds, idxs, beta_gamma_ref, t_ref, fac, a0s, transfers, phi1,
                      phi2, phi3_or_slip, damp1, damp2, damp3, phispin, isnothing(phispin) ? nothing : similar(phispin),
                      r_and_tunes, delta_orbit)
  spin && !isnothing(r_and_tunes) && _set_spin_phase!(twi, spin_phase)

  # Finally, construct the summ and the dataframe (with provided columns)
  # And post-process with the provided columns
  # Need to do one row first then can construct the DataFrame
  df, cache = _twiss_df(vcat(base_cols, cols), twi, include_start, include_end, Val{as_taylor_series}())

  # q1, q2, slip factor eta_c, momentum compaction alpha_c, [q3, qspin]
  # only thing is with 3d motion, need to compute 
  summ = no_summary ?
         TwissSummary(LittleDict{Symbol,Union{Float64,AmplitudeDependentValue}}()) :
         _twiss_summ(twi, cache)
  # The row of each location (beamline index, step in the element) in the table
  return Twiss(summ, df, bl, 1, nothing,
               Dict{Tuple{Int,Int},Int}(l => r for (r, l) in enumerate(rows)),
               orbit_only ? Dict{String,Vector{AmplitudeDependentValue}}() :
               _twiss_advances(twi, cache, include_start, include_end))
end

# The linear maps around the orbit from the start to every step, for the whole turns of the phases (with the numbers of
# TPS parameters of the lattice, and a time of that type)
function _twiss_linear_steps(::Val{coast}, setup) where {coast}
  (; bl, p_over_q_ref, rf_on, batch_index, in_body_coordinates, s, step_save, v0_and_coast, delta_orbit) = setup
  eye = _twiss_make_identity(v0_and_coast[1], GTPSA.withdesc(() -> Descriptor(6, 1)), Val{coast}(), Val{false}())
  return _twiss_track(eye, bl, rf_on, batch_index, 0.0, (similar(s, 0), Int[], String[], String[], Int[]),
                      collect(0:last(step_save)), in_body_coordinates, delta_orbit, p_over_q_ref; scalar_params=true)
end

# s of the locations locs, as functions of the knobs index in the TPSA if lengths depend on knobs
_rows_s(bl, locs, knobs, tpsa, index) = (s() = first(_location_info(bl, locs, _line_steps(bl)));
                                         knobs.lengths ? _with_knobs(s, knobs, tpsa, 6, index) : s())
# The reference time 0 at the start, of the type of the lengths
_t_ref0(s, knobs, tpsa) = !isnothing(knobs) && knobs.lengths ? zero(TI.mono(tpsa, 1)) : zero(s[1])

# The terms of t in the parameters alone, without δ (and its value)
function _without_delta(t)
  out = zero(t)
  TI.foreach_term((mono, c) -> all(==(0), view(mono, 1:6)) && TI.setm!(out, c, mono), t)
  return out
end

# z of the orbit of a coasting beam at every row, as a function of the parameters: z_start and its change. (Nothing
# depends on z: normal and factorise leave a at the start, and so at every row, with any constant in z)
function _set_z!(fac, a0s, phi3_or_slip, z_start)
  z = [_without_delta(a0.v[5]) for a0 in a0s]
  is_series = TI.is_tps(phi3_or_slip[1]) isa TI.IsTPS # (else a number: the derivative in δ)
  for j in eachindex(z)
    dz = z_start + (is_series ? _without_delta(phi3_or_slip[j]) + (scalar(z[j]) - scalar(z[1])) : z[j] - z[1])
    for t in (a0s[j].v[5], fac[j].a.v[5])
      t0 = t - _without_delta(t) + dz # (a0 and a may share their series)
      TI.copy_tps!(t, t0)
    end
  end
  return
end

# The spin phase ψ at every row, as a function of δ, the amplitudes and the parameters (as the tunes): spin_phase
# gives it on the closed orbit, and the part of the tune with the amplitudes is added in proportion to s, so that l
# and m are periodic in all of phase space
function _set_spin_phase!(twi, spin_phase)
  # (only the terms that the truncation resolves. Order 1: numbers)
  number(x) = eltype(twi.phispin) <: TI.AbstractTPS ? _resolved(TI.like(x, twi.nuspin[1]), iscoasting(twi), :spin) : scalar(x)
  C = twi.s[end] - twi.s[1]
  tune = number(twi.r_and_tunes[2][end])
  qspin = TI.is_tps(tune) isa TI.IsTPS ? _linear_coefficient(tune, 0, nvars(twi)) : tune
  for j in eachindex(twi.s)
    s = twi.s[j] - twi.s[1]
    fraction = scalar(C) == 0 ? 0*C : s/C # (no length: l0 and m0)
    if isnothing(spin_phase)
      twi.phispin[j] = number(tune*fraction)
    else
      cache = (; tps=build_cache(typeof(twi.a0[1].v[1])))
      on_orbit(axis) = SVector(ntuple(k -> axis == 2 ? _n0k(j, twi, cache, Val{true}(), k) :
                                                       _lm0(j, twi, cache, Val{true}(), axis, k), 3))
      twi.phispin[j] = number(spin_phase((; s, C, qspin, n0=on_orbit(2), l0=on_orbit(1), m0=on_orbit(3))) +
                              (tune - qspin)*fraction)
    end
  end
  if !isnothing(spin_phase)
    d = twi.phispin[end] - twi.phispin[1] - tune
    d -= round(scalar(d))
    TI.norm_tps(d) < 1e-6*(1 + TI.norm_tps(qspin)) || error(LazyString("`spin_phase` changes by ",
      lazy"$(scalar(twi.phispin[end] - twi.phispin[1])) from the start to the end of the table. It must be the spin tune ",
      lazy"$(scalar(qspin)) up to a whole number (also in its dependence on δ and the parameters): else l ",
      "and m are not periodic"))
  end
  return
end

# The advances at the rows of the table as functions of δ and of the amplitudes (see Twiss)
function _twiss_advances(twi, cache, include_start, include_end)
  advances = Dict{String,Vector{AmplitudeDependentValue}}()
  TI.is_tps(twi.phi1[1]) isa TI.IsTPS || return advances
  coast = iscoasting(twi)
  rows = (include_start ? 1 : 2):(length(twi.s) - !include_end)
  for (name, quantity) in _ADVANCES
    name in (coast ? ("phi3",) : ("slip", "zadv")) && continue
    startswith(name, "dampdec") && isnothing(twi.damp1) && continue
    name == "phispin" && (isnothing(twi.phispin) || isnothing(twi.r_and_tunes)) && continue
    f = _TWISS_FCN_MAP[name]
    advances[name] = [AmplitudeDependentValue(f(j, twi, cache, Val{true}()), coast, quantity)
                      for j in rows]
    if name in ("slip", "zadv") # (their derivatives in the amplitudes: _term_reduced)
      for (k, key) in ((1, "$name/J1"), (2, "$name/J2"))
        advances[key] = [AmplitudeDependentValue(_dadvance(name, j, twi, cache, k), coast,
                                                 name == "slip" ? :ddphase : :dphase) for j in rows]
      end
    end
  end
  return advances
end

# The table of the part with the indexes and s of the whole beamline bl (the last row, the end of
# the part, is the beginning of the element i_stop), its rows at the locations locs of bl, with these s
function _twiss_part_table(tw, bl, i_start, i_stop, locs, s)
  df = tw.df
  ends = hasproperty(df, :index) ? findall(==(-1), df.index) : Int[]
  if hasproperty(df, :index)
    df.index .+= i_start - 1
  end
  if i_stop <= length(bl.line)
    up = bl.line[i_stop].UniversalParams::UniversalParams
    for r in ends
      df.index[r] = i_stop
      hasproperty(df, :name) && (df.name[r] = up.name)
      hasproperty(df, :kind) && (df.kind[r] = up.kind)
    end
  elseif hasproperty(df, :index)
    df.index[ends] .= -1
  end
  if hasproperty(df, :s)
    eltype(s) <: eltype(df.s) ? (df.s .= s) : (df.s = s) # (lengths before the part can depend on knobs, and those in it not)
  end
  stop = i_stop <= length(bl.line) ? i_stop : nothing
  rows = Dict{Tuple{Int,Int},Int}(l => r for (r, l) in enumerate(locs))
  return Twiss(tw.summ, df, bl, i_start, stop, rows, getfield(tw, :advances))
end

function co_and_coast(bl, v0, rf_on, coast_tol, batch_index)
  co_sol = find_closed_orbit(bl; v0=copy(v0), batch=Val{false}(), rf_on, batch_start=batch_index, coast_tol) # find_closed_orbit mutates v0
  if co_sol.sol.retcode != RETCODE_SUCCESS
    error("Closed orbit finder did not converge.")
  end
  return (co_sol.v0, co_sol.coasting_beam)
end

# A column that only needs the orbit (see orbit_only in twiss). For a coasting beam z and the map
# a0 are not: factorise canonises a first, which changes the dependence of their time-like row on δ
_orbit_col(col, coast) = col in ("index", "name", "kind", "s", "x", "px", "y", "py", "pz") ||
                         (coast ? occursin(r"^d(?:x|px|y|py)(?:_[1-9])?$", col) :
                                  col in ("z", "a0"))

# The truncation orders (v, d, s) that the columns need (_col_orders): of the phase space variables,
# of δ, and the total order
function _twiss_auto_orders(cols)
  orders = (1, 1, 1)
  for col in cols
    orders = max.(orders, try
      _col_orders(col)
    catch # not a column with orders (twiss reports it if it is none)
      (1, 1, 1)
    end)
  end
  return orders
end

# The TPSA of the orders (v, d, s). Without synchrotron motion δ is a parameter of it (its 6th
# differential in any case), so that the order v is that of the phase space variables alone. No map
# depends on z then, but for z itself
function _twiss_tpsa((v, d, s), coast)
  coast || return Descriptor(6, max(v, s))
  return Descriptor(5, v; np=1, po=d, to=max(v, d, s), no=[v, v, v, v, 1, d])
end

function _check_cachable(tpsa, coast)
  # check if we can cache_and_concat: the maps from the start composed with a lose no term if
  # all phase space variables have the maximum order (a has no constant part, so a term of total
  # order n of the composition only needs terms of the maps up to order n), but z of a coasting beam,
  # on which the maps do not depend. Parameters may have lower orders
  return all(i -> _has_power(tpsa, i, TI.totalord(tpsa)), 1:(coast ? 4 : 6))
end

# The translation a0 to the fixed point as a function of the parameters, for a TPSA of the user whose phase space
# variables have lower orders than the parameters. The one-turn map around the closed orbit (one_turn(eye)) then lacks
# terms (e.g. x^2) that the fixed point's dependence on the parameters turns into terms of lower order in x, so its a0
# is only right to first order in them. The one-turn map around a0 gives a better one, with the error squared each time
# (a Newton iteration). Around a fixed point right to order p the terms of order p+2 are wrong at the highest order v of
# the variables: p = to-v is enough
function _twiss_refined_a0(one_turn, eye, coast)
  tpsa = _tpsa(first(eye.v))
  a0 = factorise(normal(one_turn(eye)); compute_r=Val{false}()).a0
  for _ in 2:ceil(Int, log2(TI.totalord(tpsa) - _order_of_vars(tpsa, coast ? 4 : 6) + 1))
    a0 = factorise(a0 ∘ normal(inv(a0) ∘ one_turn(a0)); compute_r=Val{false}()).a0
  end
  return a0
end

# The highest order of all the variables that oscillate in the TPSA (the first nq: 4 for a coasting beam, else 6)
_order_of_vars(tpsa, nq) = findlast(n -> all(i -> _has_power(tpsa, i, n), 1:nq), 1:TI.totalord(tpsa))

# The fixed point as a function of the parameters (δ of a coasting beam and the knobs, if any), as terms:
# for each coordinate (orders of δ and of the knobs) => coefficient, from the linear map around the orbit
# and the tracking of coordinates that are Taylor series in the parameters alone. Newton's method with the
# derivative at the expansion point: each iteration gives one more order. Order to-v is enough for the
# terms of order v in the variables (the rest of the fixed point is found with the map around it).
# (n here.) With the linear maps, to every step if the whole turns of the phases need them (tr_steps), and n0
function _twiss_fixed(::Val{coast}, ::Val{spin}, setup, knobs, every_step, n,
                      index_all=isnothing(knobs) ? Int[] : eachindex(knobs.knobs)) where {coast, spin}
  (; bl, p_over_q_ref, rf_on, batch_index, in_body_coordinates, s, step_save, v0_and_coast,
     delta_orbit) = setup
  no_locations = (similar(s, 0), Int[], String[], String[], Int[])
  v0 = v0_and_coast[1]
  nq = coast ? 4 : 6 # (the coordinates that have a fixed point)
  n_knobs = length(index_all) # (all knobs or none)
  track(v, tpsa; kw...) = _twiss_track(v, nothing, bl, rf_on, batch_index, _t_ref0(s, knobs, tpsa), no_locations, Int[],
                                 in_body_coordinates, p_over_q_ref; kw...).bunch.v
  n0 = nothing
  if spin
    n0 = _twiss_n0(bl, v0, rf_on, batch_index, p_over_q_ref)
  end

  tpsa1 = GTPSA.withdesc(() -> isnothing(knobs) ? Descriptor(6, 1) : _linear_tpsa(knobs, n_knobs))
  eye1 = _twiss_make_identity(v0, tpsa1, Val{coast}(), Val{false}())
  tr_steps = _twiss_track(eye1, bl, rf_on, batch_index, _t_ref0(s, knobs, tpsa1), no_locations,
                          every_step ? collect(0:last(step_save)) : Int[], in_body_coordinates,
                          delta_orbit, p_over_q_ref; with_knobs=_tracking_with(knobs, tpsa1, 6, index_all))
  m1 = _twiss_map(eye1, view(tr_steps.bunch.v, 1, :), nothing)
  M = [TI.geti(m1.v[i], k) for i in 1:nq, k in 1:6+n_knobs]
  Ri = NNF.matinv(I - M[:,1:nq])
  eta = Ri*M[:,6:end] # (δ, then the knobs)
  coast || (eta[:,1] .= 0)
  terms = [Pair{Vector{Int},Float64}[[Int(i == p) for i in 1:1+n_knobs] => eta[k,p] for p in 1:1+n_knobs]
           for k in 1:nq]
  if n > 1
    # With the knobs index: in the TPSA of the parameters, δ (not used without a coasting beam), then them.
    # The order of the TPSA is that found
    function higher_orders(index)
      x = nothing
      for o in 2:n
        tpsa_p = GTPSA.withdesc(() -> isnothing(knobs) ? Descriptor(1, o) : _parameter_tpsa(knobs, index, o))
        p = [TI.mono(tpsa_p, i) for i in 1:1+length(index)]
        zer = zero(p[1])
        x = isnothing(x) ? [sum(eta[k,q]*p[i] for (i, q) in enumerate([1; 1 .+ index]); init=zer) for k in 1:nq] :
                           [_redescribe(t, zer) for t in x]
        v = [(k <= nq ? x[k] : k == 6 ? p[1] + delta_orbit : zer) + (k < 6 || !coast ? v0[k] : 0) for k in 1:6]
        out = track(reshape(v, 1, 6), tpsa_p; with_knobs=_tracking_with(knobs, tpsa_p, 1, index))
        res = [out[1,k] - v0[k] - x[k] for k in 1:nq]
        x = [x[k] + sum(Ri[k,l]*res[l] for l in 1:nq) for k in 1:nq]
      end
      return x
    end
    chunks = n_knobs == 0 ? [Int[]] : _fixed_chunks(knobs)
    series = isnothing(knobs) ? map(higher_orders, chunks) : _map_threads(higher_orders, knobs.cancel, chunks)
    terms = [Pair{Vector{Int},Float64}[] for _ in 1:nq]
    for (c, (index, x)) in enumerate(zip(chunks, series)), k in 1:nq
      TI.foreach_term(x[k]) do mono, v
        # (those in δ alone once)
        if !all(==(0), mono) && (c == 1 || any(!=(0), view(mono, 2:length(mono))))
          m = zeros(Int, 1 + n_knobs)
          m[1] = mono[1]
          m[1 .+ index] .= view(mono, 2:1+length(index))
          push!(terms[k], m => v)
        end
      end
    end
  end
  return (; tr_steps, n0, orbit=[k == 5 && coast ? v0[5] : TI.scalar(m1.v[k]) for k in 1:5+!coast], terms)
end

# [f(x) for x in xs], in threads if there are several. After an error the others are told to stop (cancel),
# and it is thrown when all have ended. If f calls something that needs the thread of the caller (_OneThread), all
# is computed there
function _map_threads(f, cancel, xs)
  if _n_threads() == 1 || length(xs) == 1
    return map(f, xs)
  end
  private = Beamlines._private() # (the values of the knobs. On Julia 1.10 a task does not inherit them in all cases)
  tasks = map(xs) do x
    Threads.@spawn try
      task_local_storage(:scibmad_thread, true)
      isnothing(private) ? f(x) : Beamlines._with_private(() -> f(x), private)
    catch
      cancel[] = true
      rethrow()
    end
  end
  interrupt = nothing
  for t in tasks
    while !istaskdone(t)
      try
        wait(t)
      catch err
        cancel[] = true
        err isa TaskFailedException || (interrupt = err)
      end
    end
  end
  isnothing(interrupt) || throw(interrupt)
  errors = [t.exception for t in tasks if istaskfailed(t)]
  if any(e -> e isa _OneThread, errors)
    _in_thread() && throw(_OneThread()) # (for the caller of all)
    cancel[] = false
    return _serial(() -> map(f, xs))
  end
  isempty(errors) || throw(errors[something(findfirst(e -> !(e isa _Cancelled), errors), 1)])
  return fetch.(tasks)
end
_serial(f) = task_local_storage(f, :scibmad_serial, true) # (f() with _map_threads in one thread)
_n_threads() = get(task_local_storage(), :scibmad_serial, false) ? 1 : Threads.nthreads() # (those of _map_threads)
# Thrown by a function that can only be called in the thread of the caller (a Python function), in a task of
# _map_threads (_in_thread) or another thread
struct _OneThread <: Exception end
Base.showerror(io::IO, ::_OneThread) = print(io, "A Python function was called in another thread than that of Python")
_in_thread() = get(task_local_storage(), :scibmad_thread, false)

# The translation a0 to the fixed point (_twiss_fixed) as a map like eye, with the knobs of a chunk
function _twiss_a0(eye, fixed, knobs)
  # (as from normal: from the origin of the normal form coordinates, the orbit is the constant part)
  a0 = one(eye)
  a0.v0 .= 0
  for (k, o) in enumerate(fixed.orbit)
    TI.seti!(a0.v[k], o, 0)
  end
  index = isnothing(knobs) ? Int[] : knobs.index
  ords = zeros(Int, TI.ndiffs(first(eye.v)))
  for (k, terms) in enumerate(fixed.terms), (mono, c) in terms
    ords[6] = mono[1]
    ords[7:6+length(index)] .= view(mono, 1 .+ index)
    sum(ords) == sum(mono) && TI.trysetm!(a0.v[k], c, ords) # (no other knob)
  end
  return NNF.factorise_a0(a0)
end

# The maps to the rows around the fixed point as functions of the knobs to first order, from ONE tracking without
# knobs. F_r(x): the coordinates at the row r as functions of those at the start, around the fixed point a0. A knob k
# that changes the element i, with the entrance coordinates F_(i-1), changes its exit by V_i = ∂/∂k element_i(F_(i-1)),
# and all rows behind it as if the coordinates at the start changed by w_i = (DF_i)^-1 V_i, with DF the derivatives
# in x: ∂F_r/∂k = DF_r (w_0 + sum of w_i of the elements before r). w_0 is the change of the orbit a0 at the start: that of
# the fixed point (_twiss_closure), or of the start of an open line. Only the elements that a knob changes are tracked with
# it, and the maps one order higher in x, which DF loses.
# Spin: the quaternion Q_r(x) = q_r ... q_1 from the start to r changes with x in the same way, and by the rotation σ_i
# that the element adds: ∂Q_r/∂k = DQ_r (w_0 + sum of w_i) + Q_r (sum of σ_i), σ_i = Q_i^-1 (∂/∂k (q_i Q_(i-1)) - DQ_i w_i).
# (As everywhere in twiss, an element multiplies the quaternion from the left.) Coordinates and quaternion are one
# vector here (1:6 and 7:10), and w and σ too. A length also changes the reference time behind the element, which only
# elements that depend on the time read.
# fixed: the fixed point without the knobs (_twiss_fixed; not used for an open line). Returns nothing if the
# beam does not coast although it should (see below), or if so many elements change that it is not faster
function _twiss_variation(::Val{coast}, ::Val{spin}, setup, fixed, knobs, orders) where {coast, spin}
  (; bl, p_over_q_ref, rf_on, batch_index, in_body_coordinates, s, step_save, v0_and_coast, delta_orbit, tpsa, start) = setup
  to = TI.totalord(tpsa)
  # (of the tracking without knobs, of its derivatives in x, and of the elements with a knob)
  tpsa_f, tpsa_w, tpsa_k = GTPSA.withdesc() do
    if coast
      v, d = orders[1], orders[2]
      Descriptor(5, v + 1; np=1, po=d, to=max(to, v + 1), no=[fill(v + 1, 4); 1; d]),
      Descriptor(5, v; np=1, po=d, to=max(v, min(to - 1, v + d)), no=[fill(v, 4); 1; d]),
      _layout(knobs, 1:1, orders, true, true)
    else
      Descriptor(6, to), Descriptor(6, to - 1), _layout(knobs, 1:1, orders, false, false)
    end
  end
  zero_w, zero_k = zero(TI.mono(tpsa_w, 1)), zero(TI.mono(tpsa_k, 1))
  n_knobs = length(knobs.knobs)
  # The chains of kernels of the elements index (one per slice), with this reference momentum
  begins = _line_steps(bl)[4]
  function prepare(index, reference, tpsa)
    isempty(index) && return Vector{BTBL.PreKernelChain}[]
    x = TI.mono(tpsa, 1)
    bunch = Bunch(v=reshape([TI.mono(tpsa, i) + 0.0 for i in 1:6], 1, 6), q=spin ? [one(x) zero(x) zero(x) zero(x)] : nothing,
                  t_ref=_t_ref0(s, knobs, tpsa), species=bl.species_ref, p_over_q_ref=p_over_q_ref)
    part = Beamline(bl.line[index]; species_ref=bl.species_ref, p_over_q_ref=reference, context=bl.context)
    slices = BTBL.prepare(bunch, part; scalar_params=false, rf_on, batch_start=batch_index)
    exits, ends = [c.step_exit for c in slices], cumsum(begins[index .+ 1] - begins[index])
    return [slices[searchsortedlast(exits, a)+1:searchsortedlast(exits, b)] for (a, b) in zip([0; ends], ends)]
  end
  # (all that the kernels use: not the position in the beamline)
  used(kc) = kc isa BeamTracking.KernelChain ? (kc.chain, kc.transforms_in, kc.transforms_out, kc.ref.L, kc.ref.g, kc.ref.ds_step) : kc
  differ(a, b) = any(((x, y),) -> used(x.kc) !== used(y.kc), zip(a, b))
  # The elements that a knob changes, and those that can read a knob while they are tracked. (Found at a constant reference
  # momentum, on which that does not depend: chains with one that is a function of the time are only complete at a time)
  line = eachindex(bl.line)
  chains0 = prepare(line, p_over_q_ref, tpsa_k)
  linear = _linear_tpsa(knobs)
  chains = _with_knobs(() -> prepare(line, p_over_q_ref, linear), knobs, linear)
  reads = [any(c -> _has_functions(ele, c.kc), cs) for (ele, cs) in zip(bl.line, chains0)]
  at = findall(i -> differ(chains[i], chains0[i]) || reads[i], line)
  # Which of them each knob changes. (Prepared with the knobs set: a function knob can replace the context)
  with(index) = _with_knobs(() -> prepare(at, p_over_q_ref, tpsa_k), knobs, tpsa_k, 6, index)
  none = with(Int[])
  changed = [(c = with([j]); [i for (k, i) in enumerate(at) if differ(c[k], none[k]) || reads[i]]) for j in 1:n_knobs]
  _variation_time(knobs, orders, knobs.delta, coast, sum(length, changed)/length(bl.line)) <
    last(_chunks(knobs, orders, knobs.delta, coast)) || return nothing

  steps = sort!(unique([step_save; begins[at]; begins[at .+ 1]]))
  row = Dict(step => j for (j, step) in enumerate(steps))
  no_locations = (similar(s, 0), Int[], String[], String[], Int[])
  orbit(tpsa, fixed, index) = !isnothing(start) ? NNF.factorise_a0(start(tpsa, index)) :
    _twiss_a0(_twiss_make_identity(v0_and_coast[1], tpsa, Val{coast}(), Val{spin}()), fixed, _KnobChunk(knobs, index))
  f0 = orbit(tpsa_f, fixed, Int[])
  tr = _twiss_track(f0, bl, rf_on, batch_index, zero(s[1]), no_locations, steps, in_body_coordinates, delta_orbit,
                    p_over_q_ref; with_knobs=_tracking_with(knobs, tpsa_f, 6, Int[]))
  # (that of the element before, which the coordinates at an entrance are relative to)
  reference(j) = bl.p_over_q_ref isa TimeDependentParam ? 
    Beamlines.pc_to_R(bl.species_ref, tr.data.beta_gamma_ref[j,2]*massof(bl.species_ref)) : p_over_q_ref
  saved(tr, j) = spin ? [tr.data.v[1,:,j,2]; tr.data.q[1,:,j,2]] : tr.data.v[1,:,j,2]
  F = [saved(tr, j) for j in eachindex(steps)]
  jacobian(f) = [_redescribe(TI.deriv(t, k), zero_w) for t in f, k in 1:6]
  # For a coasting beam δ is a parameter, and nothing may depend on z
  D_end = jacobian(last(F))
  !coast || all(k -> k == 5 || TI.norm_tps(D_end[k,5]) < 1e-14, axes(D_end, 1)) || return nothing

  # [w; σ] for the change y of f
  function pull(f, y)
    DF = jacobian(f)
    A = NNF.matinv([TI.scalar(DF[l,k]) for l in 1:6, k in 1:6])
    w = _times(A, y)
    for _ in 1:TI.totalord(tpsa_w) # (each gives one more order)
      w = w .+ _times(A, y .- _times(DF, w))
    end
    spin || return w
    q = Quaternion((_redescribe(t, zero_w) for t in f[7:10])...)
    σ = inv(q)*Quaternion((y .- _times(DF, w))[7:10]...)
    return [w; σ.q0; σ.q1; σ.q2; σ.q3]
  end
  dk(t) = _redescribe(TI.deriv(t, 7), zero_w)
  # The sums of [w; σ] and the change of the reference time for each knob, and the steps from which they hold: those saved
  # in and at the end of the elements it changes
  changes = _map_threads(knobs.cancel, 1:n_knobs) do j
    sums = [(; step=0, w=[zero(zero_w) for _ in first(F)], t_ref=0.0)]
    for i in changed[j]
      before = last(sums)
      step_in, step_out = begins[i], begins[i+1]
      inside = filter(step -> step_in < step <= step_out, steps)
      x = [_redescribe(t, zero_k) for t in F[row[step_in]]]
      out = _twiss_track(reshape(x[1:6], 1, 6), spin ? reshape(x[7:10], 1, 4) : nothing, bl, rf_on, batch_index,
                         tr.data.t_ref[row[step_in],2] + (knobs.lengths ? before.t_ref*TI.mono(tpsa_k, 7) : 0), no_locations, inside .- step_in, in_body_coordinates,
                         reference(row[step_in]); with_knobs=_tracking_with(knobs, tpsa_k, 6, [j]),
                         prepare_with=_ -> only(prepare([i], bl.p_over_q_ref, tpsa_k)))
      for (l, step) in enumerate(inside)
        V = dk.(saved(out, l))
        !coast || TI.norm_tps(V[6]) < 1e-14 || return nothing
        push!(sums, (; step, w=before.w .+ pull(F[row[step]], V),
                     t_ref=knobs.lengths ? TI.geti(out.data.t_ref[l,2], 7) : 0.0))
      end
    end
    sums
  end
  any(isnothing, changes) && return nothing

  if isnothing(start)
    fixed = _twiss_closure(fixed, D_end, [last(sums).w for sums in changes], coast ? 4 : 6, orders[2], tpsa)
  end
  # The change of the start, where the quaternion is 1
  coordinates(a0) = spin ? [a0.v[1:6]; [a0.q[k] for k in 1:4]] : a0.v[1:6]
  for j in 1:n_knobs
    w0 = pull(coordinates(f0), dk.(coordinates(orbit(tpsa_k, fixed, [j]))))
    for sums in changes[j]
      sums.w .= sums.w .+ w0
    end
  end
  js = [row[step] for step in step_save]
  return (; tr, fixed, step_save, js, F=F[js], DF=jacobian.(F[js]), changes)
end
# The fixed point with its first derivatives ξ in the knobs: ξ = R ξ + R w around x = 0, solved order by order in δ (up to
# d), with the one-turn matrix R (D_end) and the change w of the start that the elements amount to for each knob (ws).
# nq: the number of coordinates that have a fixed point
function _twiss_closure(fixed, D_end, ws, nq, d, tpsa)
  of_delta(t, m) = TI.geti(t, 0) * 0 + TI.getm(t, [0, 0, 0, 0, 0, m])
  n = TI.totalord(tpsa) - _order_of_vars(tpsa, nq) # (1 with synchrotron motion: δ is no parameter)
  R = [[of_delta(D_end[l,k], m) for l in 1:nq, k in 1:nq] for m in 0:min(n-1, d)]
  Ri = NNF.matinv(I - R[1])
  terms = deepcopy(fixed.terms)
  for t in terms, (m, _) in t
    append!(m, zeros(Int, length(ws)))
  end
  for (j, w) in enumerate(ws)
    Rw = _times(D_end, w)
    xi = Vector{Float64}[]
    for m in 0:length(R)-1
      y = [of_delta(Rw[l], m) for l in 1:nq]
      for q in 1:m
        y += R[q+1]*xi[m-q+1]
      end
      push!(xi, Ri*y)
      for l in 1:nq
        push!(terms[l], [m; [Int(i == j) for i in eachindex(ws)]] => xi[end][l])
      end
    end
  end
  return (; fixed..., terms)
end
# A x of a matrix A (numbers or Taylor series, 6 columns) and the first 6 of the Taylor series x
_times(A, x) = [sum(A[l,k]*x[k] for k in 1:6) for l in axes(A, 1)]
# t in the TPSA of zer
_redescribe(t::TI.AbstractTPS, zer) = (out = zero(zer); TI.copy_tps!(out, t); out)

# Whether the tracking of an element (kc: its chain of kernels) calls functions that can read anything: transport maps,
# field functions, time dependent parameters
_has_functions(ele, kc) = !isnothing(ele.MapParams) || !isnothing(ele.EMFieldParams) || !isnothing(ele.FourPotentialParams) ||
  !(kc isa BeamTracking.KernelChain) || # (built when it is tracked)
  any(call -> BeamTracking.static_timecheck(call.args), (kc.chain..., kc.transforms_in..., kc.transforms_out...))

# The sums (_twiss_variation) that hold at a step
_sums_at(sums, step) = sums[findlast(x -> x.step <= step, sums)]
# The maps (as template) to the rows with the knobs index as parameters
function _varied_maps(variation, template, index)
  (; step_save, F, DF, changes) = variation
  return map(eachindex(step_save)) do r
    f = [_redescribe(t, template.v[1]) for t in F[r]]
    ords = zeros(Int, TI.ndiffs(template.v[1]))
    for (p, j) in enumerate(index)
      w = _sums_at(changes[j], step_save[r]).w
      ords[7:end] .= 0
      ords[6+p] = 1
      df = _times(DF[r], w)
      if !isnothing(template.q)
        q = Quaternion((_redescribe(t, w[1]) for t in F[r][7:10])...)*Quaternion(w[7:10]...)
        df[7:10] .+= (q.q0, q.q1, q.q2, q.q3)
      end
      for (t, dt) in zip(f, df)
        TI.foreach_term(dt) do mono, c
          ords[1:6] .= view(mono, 1:6)
          TI.trysetm!(t, c, ords)
        end
      end
    end
    _twiss_map(template, f[1:6], isnothing(template.q) ? nothing : f[7:10])
  end
end

function _twiss_make_identity(v0, tpsa, ::Val{coast}, ::Val{spin}) where {coast,spin}
  nn = TI.ndiffs(tpsa)
  nv = 6
  np = nn-nv
  if coast
    nv -= 1
    np += 1
  end
  return DAMap(tpsa=tpsa, nv=nv, np=np, v0=view(v0, :, 1:nv), v_matrix=I, q=(spin ? I : nothing))
end

# The Twiss parameters that `initial` (see twiss) can give
const _INITIAL_KEYS = (:beta1, :alpha1, :beta2, :alpha2, :c11, :c12, :c21, :c22, :dx, :dpx, :dy,
                       :dpy, :x, :px, :y, :py, :z, :pz)

# A value of initial (a NamedTuple, a Dict with Symbol or String keys, e.g. from Python, a Context,
# a table row), or default
function _initial_get(initial, name::Symbol, default)
  if initial isa AbstractDict
    haskey(initial, name) && return initial[name]
    haskey(initial, String(name)) && return initial[String(name)]
    return default
  end
  return name in propertynames(initial) ? getproperty(initial, name) : default
end

# The initial orbit of `initial` (numbers: the values of Taylor series, whose parameter dependence
# goes into the map), and the TPSA of its Taylor series (nothing if none)
function _initial_v0(initial, delta0)
  names = initial isa AbstractDict ? Symbol.(keys(initial)) : propertynames(initial)
  for k in names # (other columns of a table row are ignored, e.g. name and phi1; typos are not)
    k in _INITIAL_KEYS || haskey(_TWISS_FCN_MAP, String(k)) ||
      (try _check_col(String(k)); true catch; false end) || # (e.g. dbeta1, dx_2, h3000)
      error(lazy"`initial` has no parameter `$k`")
  end
  for k in (:beta1, :beta2)
    isnothing(_initial_get(initial, k, nothing)) && error("`initial` needs `beta1` and `beta2`")
  end
  pz = _initial_get(initial, :pz, nothing)
  !isnothing(pz) && !isnothing(delta0) && error("Give δ either as `pz` of `initial` or `delta0`")
  any(d -> d isa TI.AbstractTPS && d != scalar(d), (pz, delta0)) && error(LazyString(
    "δ (`pz` of `initial`, or `delta0`) depends on a knob or a GTPSA parameter: derivatives in it are not computed. ",
    "Those in δ are columns, e.g. `cols=[\"dbeta1\"]`"))
  orbit = (_initial_get(initial, :x, 0.0), _initial_get(initial, :px, 0.0),
           _initial_get(initial, :y, 0.0), _initial_get(initial, :py, 0.0),
           _initial_get(initial, :z, 0.0), something(pz, delta0, 0.0))
  v0 = Float64[scalar(o) for _ in 1:1, o in orbit]
  tpsa = nothing
  for k in _INITIAL_KEYS
    v = _initial_get(initial, k, 0.0)
    v isa TI.AbstractTPS || continue
    isnothing(tpsa) && (tpsa = _tpsa(v))
    _tpsa(v) == tpsa || error("The values of `initial` have different GTPSA Descriptors")
  end
  return v0, tpsa
end

# The map a from normal form coordinates to the coordinates at the start of an open line with the
# Twiss parameters of `initial`, without synchrotron motion (δ a parameter). As the a of a periodic
# twiss, it starts at the origin of the normal form coordinates and the orbit is its constant part.
# a = a0 ∘ a1: a0 the translation to the orbit, linear in δ by the dispersion (with the time-like
# correction of factorise), a1 linear in x, px, y, py: A = V N, with N the normalizing
# Courant-Snyder matrices (N11 = sqrt(beta), N21 = -alpha/sqrt(beta), N12 = 0, N22 = 1/N11) and V
# the inverse of the Vi of the Sagan-Rubin coupling matrix C (see _Vi), [g I C; -C⁺ g I] with
# g = sqrt(1 - det C), as twiss computes these columns from a
function _twiss_initial_map(initial, tpsa)
  id = _twiss_make_identity(zeros(1, 6), tpsa, Val{true}(), Val{false}())
  xi = id.v
  vals = Dict(k => _initial_get(initial, k, 0.0) for k in _INITIAL_KEYS)
  vals[:pz] = 0.0 # (δ: v0)
  for (k, v) in vals
    if v isa TI.AbstractTPS
      _tpsa(v) == _tpsa(xi[1]) ||
        error(lazy"`initial`: `$k` is a Taylor series of another Descriptor than the twiss")
      any(i -> !iszero(TI.deriv(v, i)), 1:6) && error(LazyString(
        lazy"`initial`: `$k` may depend on GTPSA ",
        "parameters, not on the phase space variables or δ (give the dispersion as `dx`, ...)"))
      vals[k] = zero(xi[1]) # (the type of the twiss, e.g. from a TPS with a static Descriptor)
      TI.copy_tps!(vals[k], v)
    end
  end
  c11, c12, c21, c22 = vals[:c11], vals[:c12], vals[:c21], vals[:c22]
  detc = c11*c22 - c12*c21
  scalar(detc) < 1 || error("`initial`: the coupling matrix has a determinant >= 1")
  g = sqrt(1 - detc)
  # (Any: a literal with Taylor series would convert the zeros with the current Descriptor)
  V = Any[g 0 c11 c12; 0 g c21 c22; -c22 c12 g 0; c21 -c11 0 g]
  b1, b2 = sqrt(vals[:beta1]), sqrt(vals[:beta2])
  N = Any[b1 0 0 0; -vals[:alpha1]/b1 1/b1 0 0; 0 0 b2 0; 0 0 -vals[:alpha2]/b2 1/b2]

  a0 = one(id)
  a1 = one(id)
  orbit = (:x, :px, :y, :py, :z)
  for k in 1:4
    o = vals[orbit[k]]
    eta = vals[(:dx, :dpx, :dy, :dpy)[k]]
    TI.copy_tps!(a0.v[k], xi[k] + o + eta*xi[6])
    TI.copy_tps!(a1.v[k], sum(sum(V[k, l]*N[l, m] for l in 1:4)*xi[m] for m in 1:4))
  end
  a0 = NNF.factorise_a0(a0)
  # (z at the start is that given: not the terms of the time-like correction in the parameters alone)
  TI.copy_tps!(a0.v[5], a0.v[5] - _without_delta(a0.v[5]) + vals[:z])
  return a0 ∘ a1
end

# The map with the coordinates v (and quaternion q, or nothing) of a map like template, e.g.
# saved by track
function _twiss_map(template, v, q)
  map = zero(template)
  NNF.setray!(map.v, v=v)
  if NNF.nvars(map) == 5 # coasting: δ is a parameter of the map, without the value of the orbit
    TI.seti!(map.v[6], 0, 0)
  end
  if !isnothing(map.q)
    NNF.setquat!(map.q, q=q)
  end
  return map
end
_view_q(q, j) = isnothing(q) ? nothing : view(q, 1, :, j, 2)
# The maps saved by track at its locations js (with m: from the start)
_twiss_maps(m, tr, js) = [_twiss_map(m, view(tr.data.v, 1, :, j, 2), _view_q(tr.data.q, j))
                          for j in js]

# The reference at the rows (the locations js of track), saved by track
function _twiss_reference!(beta_gamma_ref, t_ref, tr, js, zer)
  beta_gamma_ref .= view(tr.data.beta_gamma_ref, js, 2)
  t_ref .= TI.like.(view(tr.data.t_ref, js, 2), Ref(zer)) # (with the type of the lengths, as zer)
  return nothing
end

# The phase advances of the two transverse modes from the start to the rows (the steps step_save),
# in turns, from the linear maps to every integration step (tr_steps: the identity tracked at
# order 1 and saved at the steps 0, 1, ...) and the linear part of a. The phase of mode k at a
# step is that of the canonical form of M*A (as factorise: its element [2k-1, 2k] vanishes); it
# is followed from step to step, which are much less than half a turn apart. Only the whole
# turns of the result are used (_store_twiss!)
function _twiss_turns(tr_steps, a, step_save)
  A = NNF.jacobian(a, NNF.VARS)
  nv = size(A, 1)
  turns = (zeros(length(step_save)), zeros(length(step_save)))
  for k in 1:2
    advance = 0.0
    previous = atan(A[2k-1,2k], A[2k-1,2k-1])/(2*pi)
    row = 2 # (the first row is the start)
    for step in 1:last(step_save)
      x = tr_steps.data.v[1, 2k-1, step+1, 2]
      a1 = 0.0
      a2 = 0.0
      for m in 1:nv
        c = TI.geti(x, m)
        a1 += c*A[m,2k-1]
        a2 += c*A[m,2k]
      end
      phi = atan(a2, a1)/(2*pi)
      advance += phi - previous - round(phi - previous)
      previous = phi
      if step == step_save[row]
        turns[k][row] = advance
        row += 1
      end
    end
  end
  return turns
end

# The functions at every row from the maps to the rows and a at the start. With only the orbit asked for (orbit_only),
# the rows only need a0 (the translation to the fixed point, as factorise gives it), and only the first and the
# last are factorised (for the summary; the last one's phases are unwrapped with turns, and the
# longitudinal one against the first row; with no_summary, none are). With transfer, also the map
# from the start to every row around the fixed point at the start (for the r columns): a (before
# factorise canonises it) composed with the inverse of a at the first row without its translation
# (which has no constant part, so that nothing is lost when the variables have lower orders than
# the parameters)
function _twiss_push_a(maps, a_initial, canonise, phase, damp, coast, turns, orbit_only,
                       transfer, no_summary=false)
  n = length(maps)
  fac, phi1, phi2, phi3_or_slip, damp1, damp2, damp3 = _twiss_make_base_columns(n, a_initial,
                                                                               phase, damp)
  phispin = isnothing(a_initial.q) ? nothing : Vector{eltype(phase)}(undef, n)
  a0s = Vector{typeof(a_initial)}(undef, n)
  transfers = Vector{typeof(a_initial)}(undef, transfer ? n : 0)
  a_start_inv = nothing
  for j in 1:n
    a = maps[j] ∘ a_initial
    if transfer
      if j == 1
        shift = one(a)
        for p in 1:NNF.nvars(a)
          t = _linear_coefficient(a.v[p], 0, NNF.nvars(a))
          shift.v[p] += t - scalar(t)
        end
        a_start_inv = inv(inv(shift) ∘ a)
      end
      transfers[j] = a ∘ a_start_inv
    end
    if orbit_only && (1 < j < n || no_summary)
      a0s[j] = factorise_a0(a)
    else
      _store_twiss!(fac, phi1, phi2, phi3_or_slip, damp1, damp2, damp3, phispin, a, canonise, phase, damp,
                    j, coast, turns; jprev=orbit_only ? 1 : j - 1)
      a0s[j] = fac[j].a0
    end
  end
  return fac, a0s, transfers, phi1, phi2, phi3_or_slip, damp1, damp2, damp3, phispin
end
_view_q(q) = isnothing(q) ? nothing : view(q, 1, :)

# Tracks the map m (its coordinates: the orbit plus the map) through bl with track, saving it at the
# rows (locations, at the steps step_save) with the reference there. (Always with the reference,
# so that all of twiss's tracking compiles the same kernels)
function _twiss_track(m::DAMap, bl, rf_on, batch_index, t_ref0, locations, step_save, in_body_coordinates,
                      delta_orbit, p_over_q_ref; scalar_params=false, with_knobs=nothing)
  if NNF.nvars(m) == 5
    v = reshape([(i < 5 ? m.v0[i]+copy(m.v[i]) : (i == 6 ? delta_orbit+m.v[i] : copy(m.v[i])))
                 for i in 1:6], 1, 6)
  else
    v = reshape([m.v0[i]+copy(m.v[i]) for i in 1:6], 1, 6)
  end
  q = isnothing(m.q) ? nothing : [copy(m.q[1]) copy(m.q[2]) copy(m.q[3]) copy(m.q[4])]
  return _twiss_track(v, q, bl, rf_on, batch_index, t_ref0, locations, step_save,
                      in_body_coordinates, p_over_q_ref; scalar_params, with_knobs)
end
# (the coordinates v and the quaternion q, or nothing. with_knobs(run): the tracking run() with knobs set, see
# _tracking_with; prepare_with: see _track)
function _twiss_track(v::Matrix, q, bl, rf_on, batch_index, t_ref0, locations, step_save,
                      in_body_coordinates, p_over_q_ref; scalar_params=false, with_knobs=nothing, prepare_with=nothing)
  # t_ref must hold the type of the lengths (p_over_q_ref: that of bl, at t = 0, from twiss)
  b0 = Bunch(v=v, q=q, t_ref=t_ref0, species=bl.species_ref, p_over_q_ref=p_over_q_ref)
  config = TrackConfig(; in_body_coordinates, rf_on, batch_start=batch_index,
                          save_reference=true, use_KA=false, scalar_params)
  n_steps_turn = isempty(step_save) ? 0 : last(step_save)
  run() = _track(bl, b0, config, nothing, 0, locations, step_save, n_steps_turn, Val(true); prepare_with)
  isnothing(with_knobs) || return with_knobs(run)
  # (a transport map can convert numbers to Taylor series)
  return eltype(v) <: TI.AbstractTPS ? GTPSA.withdesc(run, _tpsa(first(v))) : run()
end

# n0 on the closed orbit v0 at the start of a periodic beamline, with the sign for which it points up in
# the arcs: -n0 is as good an axis, with the opposite spin tune. That is the sign of the mean of n0y
# in the bends, weighted by their horizontal bending angles, from the spin tracked once along the closed
# orbit. If the mean is small (Siberian snakes), n0 points up at the start, or along z, then x, if it is
# nearly horizontal there. (nothing if every spin is periodic)
function _twiss_n0(bl, v0, rf_on, batch_index, p_over_q_ref)
  step0 = _line_steps(bl)[4]
  tr = _twiss_track(copy(v0), [1. 0. 0. 0.], bl, rf_on, batch_index, 0.0,
                    (Float64[], Int[], String[], String[], Int[]), step0, false, p_over_q_ref;
                    scalar_params=true)
  q(j) = Quaternion(ntuple(k -> tr.data.q[1,k,j,2], 4)...)
  n0 = NNF.vect(q(length(step0)))
  norm(n0) < 1e-12 && return nothing
  n0 = n0/norm(n0)
  n0y(j) = (p = q(j)*Quaternion(0., n0...)*inv(q(j)); p.q2)
  up = 0.0
  angles = 0.0
  for (i, ele) in enumerate(bl.line)
    angle = _horizontal_angle(ele)
    up += angle*(n0y(i) + n0y(i+1))/2
    angles += angle
  end
  if abs(up) <= 0.2*angles
    k = findfirst(i -> abs(n0[i]) > 0.1, (2, 3, 1))
    up = n0[(2, 3, 1)[k]]
  end
  return up < 0 ? -n0 : n0
end
# The angle by which the dipole field of ele bends horizontally (straight bends have no g_ref)
function _horizontal_angle(ele)
  isnothing(ele.BMultipoleParams) && return 0.0
  tilt = _number(ele.tilt0) + (isnothing(ele.BendParams) ? 0.0 : _number(ele.tilt_ref))
  return abs(_number(ele.Kn0L)*cos(tilt) + _number(ele.Ks0L)*sin(tilt))
end
_number(x::Number) = Float64(scalar(x))
_number(x::BatchParam) = Float64(first(x.batch))
_number(x) = 0.0 # (time dependent)

# The normalizing map a of the one-turn map m, its normal form r and the tunes, for spin with the axis n0
function _a_r_tunes(m::DAMap, n0=nothing)
  a = normal(m)
  if !isnothing(n0)
    q = Quaternion(ntuple(k -> TI.scalar(a.q[k]), 4)...)
    if dot(NNF.vect(q*Quaternion(0., 0., 1., 0.)*inv(q)), n0) < 0 # (ŷ rotated by the spin part: n0 of a)
      turn = one(a) # (the half turn around x reverses it, and the spin tune)
      NNF.setquat!(turn.q, q=[0, 1, 0, 0])
      a = a ∘ turn
    end
  end
  c = c_map(m) # Transform to phasor basis
  r = inv(c) ∘ inv(a) ∘ m ∘ a ∘ c
  # (without the terms lost in the division by the variable)
  Q_x = -TI.cutdiff(angle(TI.divdiff(r.v[1], 1))/(2*pi), 1)
  Q_y = -TI.cutdiff(angle(TI.divdiff(r.v[3], 3))/(2*pi), 3)
  if NNF.nvars(m) == 5
    Q_s = real(r.v[5])
    TI.seti!(Q_s, 0, 5) # subtract time identity
  else
    Q_s = -TI.cutdiff(angle(TI.divdiff(r.v[5], 5))/(2*pi), 5)
  end
  if isnothing(m.q)
    return a, r, SA[Q_x, Q_y, Q_s]
  else
    Q_spin = -atan(real(r.q.q2), real(r.q.q0))/pi # not two pi bc quaternion
    Q_spin = _mod1(Q_spin) # (from 0 to 1: no jump at 1/2)
    return a, r, SA[Q_x, Q_y, Q_s, Q_spin]
  end
end

function canonise_phase_damp(tpsa, coast, damping)
  if TI.totalord(tpsa) == 1
    canonise = 0
    phase = MVector{3,Float64}(0,0,0)
    damp = damping ? MVector{3,Float64}(0,0,0) : nothing
  else
    if coast && !any(i -> _has_power(tpsa, i, 2), 1:4)
      canonise = 1
    else
      canonise = 2
    end
    zer = TI.init_tps(Float64, tpsa)
    phase = MVector{3,typeof(zer)}(zer, zero(zer), zero(zer))
    damp = damping ? MVector{3,typeof(zer)}(zero(zer), zero(zer), zero(zer)) : nothing
  end
  return canonise, phase, damp
end

# The functions at row j from a, the map from the start: the phases (and damping) are those from
# the start, the oscillation phases (all but the slip of a coasting beam) mod 1. Whole turns are
# added so that the phase is next to that of the previous row jprev (which differs by less than
# half a turn if the rows are all integration steps), or for the transverse modes next to the phase
# advance turns[k][j] followed through every step (if given: rows that may be further apart)
function _store_twiss!(fac, phi1, phi2, phi3_or_slip, damp1, damp2, damp3, phispin, a, canonise, phase, damp, j,
                       coast, turns; jprev=j-1)
  damping = !isnothing(damp)
  _clear!(phase)
  damping && _clear!(damp)
  spin_phase = isnothing(phispin) ? nothing : [zero(phase[1])]
  facj = factorise(a; canonise=canonise, phase=phase, damp=damp, damping=damping,
                   spin_phase=spin_phase, compute_r=Val{false}())
  fac[j] = facj
  for (k, phi) in enumerate((phi1, phi2, phi3_or_slip))
    phi[j] = j == 1 ? zero(phase[k]) : k == 3 && coast ? _z_advance(phase..., coast) :
             _resolved(phase[k], coast, :phase)
    if j != 1 && k <= 2 && !isnothing(turns)
      phi[j] += round(turns[k][j] - TI.scalar(phi[j]))
    elseif j != 1 && (k <= 2 || !coast)
      phi[j] += round(TI.scalar(phi[jprev]) - TI.scalar(phi[j]))
    end
  end
  if !isnothing(phispin) # (the spin may turn by more than half a turn between rows: modulo 1)
    nu = only(spin_phase)
    phispin[j] = j != 1 ? _resolved(_mod1(nu), coast, :spin) : zero(nu)
  end
  if damping
    damp1[j] = j != 1 ? copy(damp[1]) : zero(damp[1])
    damp2[j] = j != 1 ? copy(damp[2]) : zero(damp[2])
    damp3[j] = j != 1 ? copy(damp[3]) : zero(damp[3])
  end
  return
end

# The change of z of a coasting beam as a function of δ and of the amplitudes, from the phases and the
# change of z of factorise. The latter gives the part without amplitudes. The part with them needs
# one order more in δ there (dφ/dδ of the phases φ); it is taken from the phases: the map is
# symplectic, so that they and the change of z are derivatives of one function of J and δ,
# ∂Δz/∂Jₖ = 2π ∂φₖ/∂δ. (In the variables of the phases, J₁ = z₁z₂ and J₂ = z₃z₄.)
# (1.0 for a tiny negative number is 0)
_mod1(t) = (r = t - floor(TI.scalar(t)); TI.scalar(r) < 1 ? r : r - 1)
_z_advance(phi1, phi2, z, coast) = z # (order 1: numbers)
function _z_advance(phi1::T, phi2::T, z::T, coast) where {T<:TI.AbstractTPS}
  out = zero(z)
  TI.foreach_term(z) do mono, v
    all(==(0), view(mono, 1:4)) && TI.setm!(out, v, mono)
  end
  for (k, phi) in ((1, phi1), (3, phi2))
    TI.foreach_term(phi) do mono, v
      d = Int(mono[6])
      # (J₁ᵃJ₂ᵇ with a > 0 from φ₁, J₂ᵇ from φ₂)
      if d > 0 && (k == 1 || mono[1] == 0) && mono[1] == mono[2] && mono[3] == mono[4]
        mono[k] += 1
        mono[k+1] += 1
        mono[6] -= 1
        TI.isvalidm(out, mono) && TI.setm!(out, 2*pi*d*v/Int(mono[k]), mono)
      end
    end
  end
  return _resolved(out, coast, :z)
end

# (in place: the TPS of an MVector can't be replaced)
function _clear!(x)
  for k in eachindex(x)
    if isbits(x[k])
      x[k] = zero(x[k])
    else
      TI.clear!(x[k])
    end
  end
  return x
end

function _twiss_make_base_columns(n, a::T, phase, damp) where {T}
  if !isnothing(a.q)
    fac = Vector{@NamedTuple{as::T, a0::T, a1::T, a2::T, a::T}}(undef, n)
  else
    fac = Vector{@NamedTuple{a0::T, a1::T, a2::T, a::T}}(undef, n)
  end
  phi1 = Vector{eltype(phase)}(undef, n)
  phi2 = Vector{eltype(phase)}(undef, n)
  phi3_or_slip = Vector{eltype(phase)}(undef, n) 
  if !isnothing(damp)
    damp1 = Vector{eltype(damp)}(undef, n) 
    damp2 = Vector{eltype(damp)}(undef, n) 
    damp3 = Vector{eltype(damp)}(undef, n) 
  else
    damp1 = nothing
    damp2 = nothing
    damp3 = nothing
  end
  return fac, phi1, phi2, phi3_or_slip, damp1, damp2, damp3
end

function _twiss_summ(twi, cache)
  j = length(twi.s)
  # The caches hold the last row of the table, which is not the end if the table does not include it
  empty!(cache.map)
  empty!(cache.tps)
  empty!(cache.float)
  empty!(cache.matrix)
  empty!(cache.vf)
  q1 = _phi1(j, twi, cache, Val{true}())
  coast = iscoasting(twi)
  oper = x -> (TI.is_tps(x) isa TI.IsTPS ? AmplitudeDependentValue(x, coast) : x)
  summ = LittleDict{Symbol,Union{Float64,AmplitudeDependentValue}}()
  summ[:q1] = oper(q1)
  summ[:q2] = oper(_phi2(j, twi, cache, Val{true}()))

  if !iscoasting(twi)
    summ[:q3] = oper(_phi3(j, twi, cache, Val{true}()))
  end

  etac = -_slip(j, twi, cache, Val{true}()) / (C_LIGHT * twi.t_ref[end])
  alphac = -_z_slip(j, twi, cache, Val{true}()) / twi.s[end] +
            _velocity_slip(j, twi, cache, Val{true}())
  if coast && TI.is_tps(alphac) isa TI.IsTPS
    alphac = TI.deriv(alphac, 6)
  end
  oper_slip = x -> (TI.is_tps(x) isa TI.IsTPS ? AmplitudeDependentValue(x, coast, :slip) : x)
  summ[:etac] = oper_slip(etac)
  summ[:alphac] = oper_slip(alphac)

  if !isnothing(twi.r_and_tunes) && length(twi.r_and_tunes[2]) == 4
    qspin = twi.r_and_tunes[2][end]
    if !(TI.is_tps(q1) isa TI.IsTPS) && !coast
      qspin = scalar(qspin)
    else
      qspin = AmplitudeDependentValue(qspin, coast, :spin)
    end
    summ[:qspin] = qspin
  end
  

  if !isnothing(twi.damp1)
    summ[:damp1] = oper(twi.damp1[end])
    summ[:damp2] = oper(twi.damp2[end])
    summ[:damp3] = oper(twi.damp3[end])
  end
  return TwissSummary(summ)
end
