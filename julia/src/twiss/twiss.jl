const TENG_EDWARDS_COAST = [   
  "beta1"  ,
  "phi1"   ,
  "dx"     ,
  "x"      ,
  "beta2"  ,
  "phi2"   ,
  "dy"     ,
  "y"      ,
  "dslip"  ,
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
  "dslip"  ,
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
whole table is `tw.df`. `twiss` computes in one thread, also if Julia has several.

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
- `tpsa`: The definition of the TPSA to use for the Twiss calculation, from any TPSA library that 
    satisfies [TPSAInterface](https://github.com/bmad-sim/TPSAInterface.jl): currently GTPSA, 
    whose definition is a `Descriptor`. Needed for parametric normal forms and lattice functions.
    Default is, without synchrotron motion, 
    `Descriptor(5, order; np=1, po=chrom+1, to=order+chrom, no=[order, order, order, order, 1, chrom+1])`
    (δ is a parameter of the TPSA, its 6th differential, and `z` is only needed to first order), or 
    lower orders if only columns are asked for; else `Descriptor(6, order)`. With parameters of the lattice, it
    must have their products with the terms that a column needs, e.g. δ times the parameter for the derivative
    of `dx`: `Descriptor(6, 1; np=1)`. (With δ as a parameter this needs `ko=2`, which has the products of all
    parameters: much slower with many of them.) Else it is an error if the column is in `cols`; in the default
    columns such a derivative is 0.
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
    `lx` ... `mz` in the default table (`lx` ... `mz` not for an open line). Default is `false`, or `true` if 
    `a_initial` includes spin.
- `spin_phase`: The spin phase `phispin`, which chooses the periodic spin directions l and m: a function of `p`, with
    the fields `p.s` (from the start of the table), `p.C` (the length of the table, for a ring the circumference),
    `p.qspin` (the spin tune) and the vectors `p.n0`, `p.l0`, `p.m0`, that returns the phase on the closed orbit in
    units of 2π. From the start to the end it must change by `p.qspin`, up to a whole number. (They can be Taylor
    series in δ and parameters. The part of the spin tune that depends on the amplitudes is added in proportion to
    `p.s`.) Default is `p.qspin*p.s/p.C`. See the columns `lx` and `phispin` in the extended help.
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
linear dispersion). The phases (`phi1`, `phi2`, `phi3`), `slip`, `phispin` and the damping decrements 
(`dampdec1`, ...) also have derivatives in the amplitudes (the actions J₁, J₂, and J₃ with synchrotron 
motion): e.g. "phi1[J1=1]" is ∂φ₁/∂J₁ and "slip[delta=1, J2=1]" is ∂²slip/∂δ∂J₂, read with 
`tw.phi1[location, J1=1]`. Between two rows they are those of the canonical normal form (see `factorise`), 
over a whole turn the derivatives of the tunes.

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
- `slip`   : Δz/β, with Δz the change of z from the start of the table and β the velocity: -c times the
    change of the arrival time. As the phases it is a function of δ and the amplitudes, e.g. with
    `as_taylor_series=true`; the number is its value on the orbit (without synchrotron motion) [m]
- `dslip`  : Derivative of `slip` with δ: -c times the change of the arrival time per unit δ [m]
- `x`      : Orbit canonical x coordinate
- `px`     : Orbit canonical px coordinate
- `y`      : Orbit canonical y coordinate
- `py`     : Orbit canonical py coordinate
- `z`      : Orbit canonical z coordinate. Without synchrotron motion it starts at the z given (`v0`,
    `initial`), by default 0, and is then how z changes along the closed orbit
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
- `lx`, `ly`, `lz`, `mx`, `my`, `mz`: The two directions orthogonal to the invariant spin field n that complete the
    invariant frame field (l, n, m): one-turn periodic functions of phase space. On the closed orbit they are l0 and m0
    turned back by the spin phase: l = cos(2πψ) l0 - sin(2πψ) m0 and m = sin(2πψ) l0 + cos(2πψ) m0, with ψ = `phispin`.
    By default ψ = qspin⋅s/C, so that a spin precesses at a constant rate around n0 with respect to l and m
    (Hoffstaetter, _High-Energy Polarized Proton Beams_, Eq. (2.50)). Another choice of ψ (`spin_phase`) gives other
    l and m, but the same n, l0, m0 and spin tune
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
               initial, a_initial, damping, delta0, v0, spin, spin_phase, base_cols, cols, as_taylor_series,
               coast_tol, symplectic_tol, batch_index)
    return _twiss_part_table(tw, bl, i_start, i_stop, locs, ls)
  end

  # (from the matching engine: the orders (v, d, s) that it needs, for a beam with or without synchrotron motion)
  orders_needed = tpsa isa Tuple ? tpsa : nothing
  tpsa = isnothing(orders_needed) ? tpsa : nothing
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

  by_name = !isnothing(cols)
  if isnothing(cols)
    if coast
      cols = TENG_EDWARDS_COAST
    else
      cols = TENG_EDWARDS
    end
  end

  cols, base_cols = [_normalize_col(c) for c in cols], [_normalize_col(c) for c in base_cols]
  requested = by_name ? cols : String[]
  isnothing(spin_phase) || spin && isnothing(a_initial) ||
    error("`spin_phase` is for the spin directions l and m of a periodic table: it needs `spin=true`, and no `a_initial`")
  if spin
    spinregex = r"^(?:phispin(?:\[.*)?|[lmn]0?[xyz]|d(?:phispin|[lmn]0?[xyz])(?:_[1-9])?)$"
    if !any(x->occursin(spinregex, x), cols)
      # Then add default cols:
      cols = vcat(cols, ["n0x", "n0y", "n0z", "dnx", "dny", "dnz"],
                  isnothing(a_initial) ? ["lx", "ly", "lz", "mx", "my", "mz"] : String[]) # (l and m are periodic)
    end
  end

  # Only the orbit asked for (for a coasting beam also its derivatives in δ, as the dispersion):
  # the rows only need the translation to the fixed point (see _twiss_push_a)
  orbit_only = !spin && all(c -> _orbit_col(c, coast), Iterators.flatten((base_cols, cols)))
  # The transfer matrix from the start and the one-turn matrix (r and m columns) need the map
  # from the start to every row
  transfer = any(c -> occursin(r"^d?[rm][1-6][1-6](?:_[1-9])?$", c),
                 Iterators.flatten((base_cols, cols)))

  # The truncation orders are those that the columns need, and with `order` and `chrom` the summary values
  explicit_orders = !isnothing(order) || !isnothing(chrom)
  if explicit_orders
    order = something(order, 1)
    chrom = something(chrom, 0)
  end
  orders = something(orders_needed, _twiss_auto_orders(cols, something(chrom, 0)))
  explicit_orders && (orders = max.(orders, _explicit_orders(order, chrom)))

  if !isnothing(a_initial)
    if !isnothing(tpsa) && _tpsa(first(a_initial.v)) != tpsa
      error("Specified `tpsa` disagrees with that of `a_initial`")
    end
    if spin && isnothing(a_initial.q)
      error("Unable to propagate spin: `a_initial` does not include spin")
    elseif !spin && !isnothing(a_initial)
      a_initial = DAMap(v0=a_initial.v0, v=a_initial.v, nv=NNF.nvars(a_initial), np=NNF.nparams(a_initial), s=a_initial.s)
    end
    tpsa = _tpsa(first(a_initial.v))
  end

  if isnothing(tpsa)
    tpsa = _twiss_tpsa(orders, coast)
  elseif explicit_orders
    @info "`tpsa` has been explicitly provided: ignoring `order`/`chrom` inputs"
  end
  foreach(col -> _check_parameters(col, tpsa, coast), requested)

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
  return Base.invokelatest(_twiss_core, Val(coast), Val(spin), Val(as_taylor_series),
    (; bl, p_over_q_ref, rf_on, batch_index, in_body_coordinates, s, idxs, names, kinds, step_save,
       ele_steps, rows, include_start, include_end, a_initial, tpsa,
       v0_and_coast, delta_orbit, coast_tol, spin_phase, damping, symplectic_tol, base_cols, cols, orbit_only,
       transfer))::Twiss
end

function _twiss_core(::Val{coast}, ::Val{spin}, ::Val{as_taylor_series},
                     setup) where {coast, spin, as_taylor_series}
  (; bl, p_over_q_ref, rf_on, batch_index, in_body_coordinates, s, idxs, names, kinds, step_save,
     ele_steps, rows, include_start, include_end, a_initial, tpsa, v0_and_coast,
     delta_orbit, damping, symplectic_tol, base_cols, cols, orbit_only, transfer, coast_tol, spin_phase) = setup
  beta_gamma_ref = Vector{Float64}(undef, length(s)) # Store the reference energy at each step
  t_ref = Vector{eltype(s)}(undef, length(s)) # Store the reference time at each step (type of the lengths, e.g. TPS for parametric lengths)

  # The maps are tracked with track, which saves them at the rows (the steps step_save) with the reference there. With
  # a_initial (an open line), a itself is tracked. A ring is tracked once with the identity if all oscillating variables
  # have the total order: the last map, the one-turn map, gives a, and the others composed with it a at the rows.
  # Else the closed orbit as a function of the parameters, a0, is found first and tracked instead (below)
  locations = (s, idxs, names, kinds, ele_steps)
  maps = nothing
  r_and_tunes = nothing
  tr = nothing
  # The phases of the rows are known modulo 1 (see _store_twiss!). If the rows are not all
  # integration steps they can be more than half a turn apart, and whole turns come from the
  # linear maps to every step (_twiss_turns). A linear twiss without parameters saves its own
  # tracking at every step for that (tr_steps); else the identity is tracked once more at order 1
  n_steps_total = last(step_save)
  sparse = length(step_save) < n_steps_total + 1
  no_locations = (similar(s, 0), Int[], String[], String[], Int[])
  tr_steps = nothing
  tr_rows = nothing # (the rows in tr, if it has more)
  a0_rows = nothing
  periodic = isnothing(a_initial)
  v0 = zeros(1, 6)
  if periodic
    v0 .= v0_and_coast[1]
  else
    # The orbit at the start is the constant part of a. (Also that of a map that has it in v0)
    n = NNF.nvars(a_initial)
    if !all(iszero, a_initial.v0)
      a_initial = DAMap(v0=zero(a_initial.v0), v=[copy(t) for t in a_initial.v], q=a_initial.q, s=a_initial.s, nv=n, np=NNF.nparams(a_initial))
      foreach(i -> TI.seti!(a_initial.v[i], TI.scalar(a_initial.v[i]) + v0_and_coast[1][1,i], 0), 1:n)
    end
    v0[1,1:n] .= scalar.(view(a_initial.v, 1:n))
    coast && _check_coasting(a_initial, coast_tol)
  end
  eye = _twiss_make_identity(v0, tpsa, Val{coast}(), Val{spin}())
  one_order = _order_of_vars(tpsa, coast) == TI.totalord(tpsa) # (of all variables and in total)
  # (for one tracking without the lattice parameters, if they are of first order. nothing: not possible)
  prepared = one_order && _parameters_once(tpsa) && p_over_q_ref isa Number && !in_body_coordinates ?
             _elements_with_parameters(bl, eye, rf_on, batch_index, zero(s[1]), p_over_q_ref) : nothing
  if !isnothing(prepared)
    start = _twiss_make_identity(v0, _descriptor(6, TI.totalord(tpsa)), Val{coast}(), Val{spin}())
    tr, maps, tr_rows, t_changes = _twiss_parameter_maps(eye, start, prepared, bl, rf_on, batch_index, zero(s[1]), step_save, delta_orbit, p_over_q_ref)
  end
  if periodic
    coast || _check_tpsa_rf(tpsa)
    if one_order || NNF.nparams(eye) == 0
      # A term of order n of maps ∘ a only needs terms of the maps up to order n, as a has no constant part. (And without
      # parameters nothing moves the orbit: whatever the orders, the terms up to that of all variables are right)
      if !isnothing(prepared)
        # (the maps are known)
      elseif sparse && !spin && TI.ndiffs(tpsa) == 6 && TI.totalord(tpsa) == 1
        tr = _twiss_track(eye, bl, rf_on, batch_index, zero(s[1]), no_locations,
                          collect(0:n_steps_total), in_body_coordinates, delta_orbit, p_over_q_ref)
        tr_steps = tr
        maps = _twiss_maps(eye, tr, step_save .+ 1)
      else
        tr = _twiss_track(eye, bl, rf_on, batch_index, zero(s[1]), locations, step_save,
                          in_body_coordinates, delta_orbit, p_over_q_ref)
        maps = _twiss_maps(eye, tr, axes(tr.data.v, 3))
      end
      coast && _check_coasting(maps[end], coast_tol)
      m_turn = maps[end]
      a_initial = normal(m_turn)
    else
      # The closed orbit moves with the parameters (δ without synchrotron motion, those of the lattice): x = x_β + η δ. The x²
      # of a sextupole then gives 2η δ x_β, but the maps of the identity lack x² if x has a lower order than x δ. The
      # tracking of the orbit a0 itself makes these terms. Then maps ∘ (inv(a0) ∘ a) lacks nothing, as inv(a0) ∘ a does not
      # move the orbit.
      # The linear map (also for the whole turns of the phases) gives a0 to first order. Taylor series of the
      # lattice have the TPSA of the user, which all trackings must have then
      own = NNF.nparams(eye) > coast # (parameters besides δ)
      if own
        tr1 = _twiss_track(eye, bl, rf_on, batch_index, zero(s[1]), no_locations, Int[], in_body_coordinates,
                           delta_orbit, p_over_q_ref)
        m1 = _twiss_map(eye, view(tr1.bunch.v, 1, :), _view_q(tr1.bunch.q))
      else
        eye1 = _twiss_make_identity(v0_and_coast[1], _descriptor(6, 1), Val{coast}(), Val{false}())
        tr_steps = _twiss_track(eye1, bl, rf_on, batch_index, zero(s[1]), no_locations,
                                sparse || orbit_only ? collect(0:n_steps_total) : Int[],
                                in_body_coordinates, delta_orbit, p_over_q_ref)
        m1 = _twiss_map(eye1, view(tr_steps.bunch.v, 1, :), nothing)
      end
      a0_rows = _twiss_closed_orbit(eye, m1, own, delta_orbit,
        x -> _twiss_track(x, nothing, bl, rf_on, batch_index, zero(s[1]), no_locations, Int[],
                          in_body_coordinates, p_over_q_ref).bunch.v)
      tr = _twiss_track(a0_rows, bl, rf_on, batch_index, zero(s[1]), locations, step_save,
                        in_body_coordinates, delta_orbit, p_over_q_ref)
      maps = _twiss_maps(a0_rows, tr, axes(tr.data.v, 3))
      m_turn = inv(a0_rows) ∘ _twiss_map(a0_rows, view(tr.bunch.v, 1, :), _view_q(tr.bunch.q))
      coast && _check_coasting(m_turn, coast_tol)
      a_initial = a0_rows ∘ normal(m_turn)
    end
  end

  if isnothing(damping)
    damping = norm(NNF.checksymp(NNF.jacobian(a_initial))) > symplectic_tol
  end

  # The dependence of z at the start of an open line on δ and parameters, as given (canonise takes it out of a). In the a
  # of a ring it has no meaning
  z_start = zero(first(a_initial.v))
  if coast && !periodic
    z_start = TI.par(a_initial.v[5], zeros(Int, 5))
    TI.seti!(z_start, 0, 0)
  end

  # Determine canonization level
  canonise, phase, damp = canonise_phase_damp(tpsa, coast, damping)

  # The orbit is the translation a0 of the normalizing map, which the canonization does not change
  # (the canonizing map has no constant part). Only the summary values (tunes, damping) need it, so
  # with only the orbit asked for and a coasting beam with damping (whose canonization is not in
  # NNF), they are left out
  no_summary = orbit_only && !isnothing(damp) && coast
  if !no_summary
    # In a ring also the spin, which chooses l and m at the start as functions of δ and the parameters (these from 1 on)
    a_initial = periodic && spin ?
      factorise(a_initial; canonise=max(canonise, 1), damping=!isnothing(damp), compute_r=Val{false}()).a :
      _canonise(a_initial; canonise=canonise, damping=!isnothing(damp)).a
  end

  # (a without the orbit a0_rows. With damping the canonization changes how the tunes depend on the amplitudes)
  a_right = isnothing(a0_rows) ? a_initial : inv(a0_rows) ∘ a_initial
  periodic && (r_and_tunes = _r_tunes(m_turn, a_right))

  turns = nothing
  if (sparse || orbit_only) && !no_summary
    if isnothing(tr_steps) && !sparse && !isnothing(maps) && isnothing(a0_rows) && isnothing(tr_rows)
      tr_steps = tr # (the identity, tracked to every step)
    elseif isnothing(tr_steps)
      eye1 = _twiss_make_identity(v0_and_coast[1], _descriptor(6, 1), Val{coast}(), Val{false}())
      # (with the numbers of TPS parameters of the lattice, and a time of that type)
      tr_steps = _twiss_track(eye1, bl, rf_on, batch_index, 0.0, no_locations,
                              collect(0:n_steps_total), in_body_coordinates, delta_orbit,
                              p_over_q_ref; scalar_params=true)
    end
    turns = _twiss_turns(tr_steps, a_initial, step_save)
  end

  # a at every row: the maps to the rows (from the start, or the tracked a0) composed with a (or
  # inv(a0) ∘ a), or a itself tracked
  if isnothing(maps)
    tr = _twiss_track(a_initial, bl, rf_on, batch_index, zero(s[1]), locations, step_save,
                      in_body_coordinates, delta_orbit, p_over_q_ref)
    fac, a0s, transfers, phi1, phi2, phi3_or_slip, damp1, damp2, damp3 =
      _twiss_push_a(tr, a_initial, canonise, phase, damp, coast, turns, orbit_only, transfer,
                    no_summary)
    coast && _check_coasting(_twiss_map(a_initial, view(tr.bunch.v, 1, :), _view_q(tr.bunch.q)), coast_tol)
  else
    fac, a0s, transfers, phi1, phi2, phi3_or_slip, damp1, damp2, damp3 =
      _twiss_push_a(maps, a_right, canonise, phase, damp, coast, turns, orbit_only, transfer,
                    no_summary)
  end
  if isnothing(tr_rows)
    _twiss_reference!(beta_gamma_ref, t_ref, tr, tr === tr_steps ? step_save .+ 1 : axes(tr.data.v, 3))
  else
    beta_gamma_ref .= view(tr.data.beta_gamma_ref, tr_rows, 2)
    t_ref .= t_changes .+ view(tr.data.t_ref, tr_rows, 2)
  end

  twi = TwissInternal(s, names, kinds, idxs, beta_gamma_ref, t_ref, fac, a0s, transfers, phi1,
                      phi2, phi3_or_slip, damp1, damp2, damp3, r_and_tunes, delta_orbit, z_start, spin_phase)
  isnothing(spin_phase) || _check_spin_phase(twi)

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
               Dict{Tuple{Int,Int},Int}(l => r for (r, l) in enumerate(rows)))
end

# The table of the part with the indexes and s of the whole beamline bl (the last row, the end of
# the part, is the beginning of the element i_stop), its rows at the locations locs of bl (ls:
# _line_steps of bl)
function _twiss_part_table(tw, bl, i_start, i_stop, locs, ls)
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
    s = first(_location_info(bl, locs, ls))
    df.s .= TI.is_tps(eltype(df.s)) isa TI.IsTPS ? s : TI.scalar.(s)
  end
  stop = i_stop <= length(bl.line) ? i_stop : nothing
  rows = Dict{Tuple{Int,Int},Int}(l => r for (r, l) in enumerate(locs))
  return Twiss(tw.summ, df, bl, i_start, stop, rows)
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
# of δ, and the total order. With chrom, for this number of derivatives in δ of each (of beta1 for dbeta1_2,
# but dx is a quantity of its own)
function _twiss_auto_orders(cols, chrom=0)
  orders = (1, 1, 1)
  for col in cols
    m = match(r"^d([^\[]+?)(?:_[1-9])?$", col) # (not dampdec1[J1=1])
    quantity = isnothing(m) || haskey(_TWISS_FCN_MAP, col) ? col : m.captures[1]
    orders = max.(orders, try
      max.(_col_orders(col), _col_orders(quantity) .+ (0, chrom, chrom))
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
  coast || return _descriptor(6, max(v, s))
  return _descriptor(5, v; np=1, po=d, to=max(v, d, s), no=[v, v, v, v, 1, d])
end

# A Descriptor, without making it GTPSA's current one
function _descriptor(args...; kw...)
  current = GTPSA.desc_current
  d = Descriptor(args...; kw...)
  GTPSA.desc_current = current
  return d
end

# With synchrotron motion δ and x turn into each other through z and the dispersion: next to parameters of the lattice they
# need the same orders. (Without such parameters the terms above the common order are left out)
function _check_tpsa_rf(tpsa)
  n = TI.ndiffs(tpsa)
  has(i, k, l, m) = TI.isvalidm(tpsa, [(j == i) + (j == k)*l + (j == n)*m for j in 1:n])
  all(has(1, k, l, m) == has(6, k, l, m) for k in 7:n, l in 0:TI.totalord(tpsa)-1, m in 0:1) ||
    error("With synchrotron motion δ is a variable as x, px, y, py and z: with parameters of the lattice they need the ",
          "same orders in `tpsa`, e.g. `Descriptor(6, 1; np=2)`, or give `rf_on=false`")
end

# The highest order up to which the TPSA has all monomials of the oscillating variables (x, px, y, py, and with
# synchrotron motion z, δ). What is above it is incomplete (e.g. x px without x²), and wrong after a composition
_order_of_vars(tpsa, coast) =
  something(findlast(n -> all(i -> _has_power(tpsa, i, n), 1:(coast ? 4 : 6)), 1:TI.totalord(tpsa)), 0)

# The closed orbit as a function of the parameters (δ without synchrotron motion, those of the lattice), as a map a0 like
# eye. m1: the one-turn map around the orbit of eye, of which the linear terms are used; track_v: tracks coordinates that
# are Taylor series in the parameters alone (in a TPSA of δ alone, or with own that of eye). Each tracking gives one
# order more. a0 is needed to order p = to-v: a term of order p+1 that is wrong moves the orbit, which changes x^(v+1),
# not in the TPSA, to x^v times it: of order v+p+1 > to
function _twiss_closed_orbit(eye, m1, own, delta_orbit, track_v)
  coast = NNF.iscoasting(eye)
  tpsa = _tpsa(first(eye.v))
  n = NNF.nhvars(eye)
  params = NNF.nvars(eye)+1:TI.ndiffs(tpsa)
  p = TI.totalord(tpsa) - _order_of_vars(tpsa, coast)
  M(js) = [TI.geti(m1.v[i], j) for i in 1:n, j in js]
  Ri = NNF.matinv(I - M(1:n))
  eta = Ri*M(params)
  # The differentials of the TPSA of the orbit that are the parameters
  orbit_tpsa, js = own ? (tpsa, params) : (_descriptor(1, p), 1:1)
  k = [TI.mono(orbit_tpsa, j) for j in js]
  x = [sum(eta[i,j]*k[j] for j in eachindex(k)) for i in 1:n]
  x0 = eye.v0[1:NNF.nvars(eye)] # (z of a coasting beam: that at the start, whatever it is after a turn)
  for _ in 2:p
    v = coast ? [x0[1:4] .+ x; 0*k[1]; delta_orbit + k[1]] : x0 .+ x
    out = track_v(reshape(v, 1, 6))
    dx = [out[1,i] - x0[i] - x[i] for i in 1:n]
    x = [x[i] + sum(Ri[i,j]*dx[j] for j in 1:n) for i in 1:n]
  end
  # (as from normal: from the origin of the normal form coordinates, the orbit is the constant part)
  a0 = one(eye)
  a0.v0 .= 0
  ords = zeros(Int, TI.ndiffs(tpsa))
  for i in 1:n
    TI.foreach_term(x[i]) do mono, c
      ords[params] .= view(mono, js)
      0 < sum(ords) <= p && TI.isvalidm(a0.v[i], ords) && TI.setm!(a0.v[i], c, ords)
    end
  end
  for i in eachindex(x0)
    TI.seti!(a0.v[i], x0[i], 0)
  end
  return NNF.factorise_a0(a0)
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
      (try _expr_orders(String(k)); true catch; false end) || # (e.g. dbeta1, dx_2, h3000)
      error(lazy"`initial` has no parameter `$k`")
  end
  for k in (:beta1, :beta2)
    isnothing(_initial_get(initial, k, nothing)) && error("`initial` needs `beta1` and `beta2`")
  end
  pz = _initial_get(initial, :pz, nothing)
  !isnothing(pz) && !isnothing(delta0) && error("Give δ either as `pz` of `initial` or `delta0`")
  TI.is_tps(pz) isa TI.IsTPS && error("`pz` of `initial` must be a number (also not a knob): derivatives in δ are e.g. `dbeta1`")
  orbit = (_initial_get(initial, :x, 0.0), _initial_get(initial, :px, 0.0),
           _initial_get(initial, :y, 0.0), _initial_get(initial, :py, 0.0),
           _initial_get(initial, :z, 0.0), something(pz, delta0, 0.0))
  v0 = Float64[TI.scalar(o) for _ in 1:1, o in orbit]
  tpsa = nothing
  for k in _INITIAL_KEYS
    v = _initial_get(initial, k, 0.0)
    TI.is_tps(v) isa TI.IsTPS || continue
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
    if TI.is_tps(v) isa TI.IsTPS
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
  TI.scalar(detc) < 1 || error("`initial`: the coupling matrix has a determinant >= 1")
  g = sqrt(1 - detc)
  # (Any: a literal with Taylor series would convert the zeros with GTPSA.desc_current)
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
  TI.copy_tps!(a0.v[5], xi[5] + vals[:z])
  return NNF.factorise_a0(a0) ∘ a1
end

# The map with the coordinates v (and quaternion q, or nothing) of a map like template, e.g.
# saved by track
function _twiss_map(template, v, q)
  map = zero(template)
  # (of a coasting beam not v[6]: δ is a parameter, which maps share. With radiation the tracked pz is another one)
  for i in 1:NNF.nvars(map)
    TI.copy_tps!(map.v[i], v[i])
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

# Whether the TPSA has parameters of the lattice, each to first order and without products of them
function _parameters_once(tpsa)
  n = TI.ndiffs(tpsa)
  has(i, k) = TI.isvalidm(tpsa, [(l == i) + (l == k) for l in 1:n])
  return n > 6 && !any(has(i, k) for i in 7:n for k in 7:i)
end

# The maps from the start to the rows as functions of the parameters of the lattice, to first order in them, from one
# tracking without them, that of start. (Also the tracking, the rows in it, and the change of the reference time at the rows,
# of the type of t0: with the parameters if lengths have them)
#
# M(x) is the map to a row, as a function of the coordinates x at the start, E that to the exit of an element i, all without
# the parameters. If a parameter k changes only this element, it adds a change V(x) at its exit: that of the element tracked
# alone, from the map to its entrance. The elements behind it cannot tell this from another start x + k w(x) with
# DE(x) w(x) = V(x), D the derivatives in x. So at all rows behind it
#   ∂M/∂k = DM w,  w = (DE)⁻¹ V.
# Several elements add up in w, to first order in k. With spin, E is also a quaternion q(x), and the start is turned by
# 1 + k σ(x) as well: the change of q is Dq w + q σ, so σ = q⁻¹ (V_q - Dq w). Nothing here depends on whether the map is symplectic.
function _twiss_parameter_maps(eye, start, (at, chains, chains_scalar), bl, rf_on, batch_index, t0, step_save, delta_orbit, p_over_q_ref)
  tpsa = _tpsa(first(eye.v))
  spin = !isnothing(eye.q)
  n, order = TI.ndiffs(tpsa), TI.totalord(tpsa)
  # (V, w and σ to one order less: they are multiplied by k)
  zero_w, zero_k = TI.init_tps(Float64, _descriptor(6, max(order - 1, 1))), TI.init_tps(Float64, tpsa)
  begins = _line_steps(bl)[4]
  no_locations = (Float64[], Int[], String[], String[], Int[])
  saved(tr, j) = spin ? [tr.data.v[1,:,j,2]; tr.data.q[1,:,j,2]] : tr.data.v[1,:,j,2]

  steps = sort!(unique([step_save; begins[at]; begins[at .+ 1]]))
  row = Dict(step => j for (j, step) in enumerate(steps))
  tr = _twiss_track(start, bl, rf_on, batch_index, 0.0, no_locations, steps, false, delta_orbit, p_over_q_ref;
                    scalar_params=true, chains=chains_scalar)
  jacobian(f) = [_redescribe(TI.deriv(t, l), zero_w) for t in f, l in 1:6]
  quaternion(f) = Quaternion((_redescribe(t, zero_w) for t in f[7:10])...)

  # The sum of [w; σ] over the elements before, for each parameter, and that of the changes of the reference time
  sums = [[zero(zero_w) for _ in 1:(spin ? 10 : 6)] for _ in 7:n]
  t_change = t0
  maps = Vector{typeof(eye)}(undef, length(step_save))
  t_changes = Vector{typeof(t0)}(undef, length(step_save))
  function map_at!(step, sums, t_change)
    f = saved(tr, row[step])
    out = [_redescribe(t, zero_k) for t in f]
    J = jacobian(f)
    for (k, w) in zip(7:n, sums)
      all(iszero ∘ TI.norm_tps, w) && continue
      change = _times(J, w)
      spin && (change[7:10] .+= collect(quaternion(f)*Quaternion(w[7:10]...)))
      for (o, c) in zip(out, change)
        TI.add!(o, o, _redescribe(c, zero_k)*TI.mono(tpsa, k))
      end
    end
    for j in findall(==(step), step_save)
      maps[j] = _twiss_map(eye, out[1:6], spin ? out[7:10] : nothing)
      t_changes[j] = t_change
    end
  end
  function pull(f, V)
    J = jacobian(f)
    A = NNF.matinv([TI.scalar(J[l,m]) for l in 1:6, m in 1:6])
    w = _times(A, V)
    for _ in 1:order-1 # (each gives one more order)
      w = w .+ _times(A, V .- _times(J, w))
    end
    spin || return w
    σ = inv(quaternion(f))*Quaternion((V .- _times(J, w))[7:10]...)
    return [w; collect(σ)]
  end
  rows = unique(step_save)
  foreach(step -> map_at!(step, sums, t_change), filter(<=(isempty(at) ? last(begins) : begins[first(at)]), rows))
  for (i, chain, next) in zip(at, chains, [at[2:end]; length(bl.line) + 1])
    entrance = row[begins[i]]
    inside = filter(step -> begins[i] < step <= begins[i+1], steps)
    x = [_redescribe(t, zero_k) for t in saved(tr, entrance)]
    # (the reference momentum at the entrance: a ramp or an element before can have changed it)
    reference = p_over_q_ref*(tr.data.beta_gamma_ref[entrance,2]/tr.data.beta_gamma_ref[1,2])
    out = _twiss_track(reshape(x[1:6], 1, 6), spin ? reshape(x[7:10], 1, 4) : nothing, bl, rf_on, batch_index,
                       tr.data.t_ref[entrance,2] + t0, no_locations, inside, false, reference; chains=chain)
    before, t_before = sums, t_change
    for (l, step) in enumerate(inside)
      f, changed = saved(tr, row[step]), saved(out, l)
      sums = map(7:n, before) do k, w
        V = [_redescribe(TI.deriv(t, k), zero_w) for t in changed]
        all(iszero ∘ TI.norm_tps, V) ? w : w .+ pull(f, V)
      end
      t_change = t_before + (out.data.t_ref[l,2] - tr.data.t_ref[row[step],2])
      step in rows && map_at!(step, sums, t_change)
    end
    until = next > length(bl.line) ? last(begins) : begins[next]
    foreach(step -> map_at!(step, sums, t_change), filter(step -> begins[i+1] < step <= until, rows))
  end
  return tr, maps, [row[step] for step in step_save], t_changes
end

# The elements whose kernels have parameters of the lattice (Taylor series in place of numbers), these kernels for each, and
# those of the whole line without the parameters. The kernels are those of the element in this line: they can depend on it,
# e.g. on the circumference (`harmon` of a cavity). nothing if an element calls a function of the user while it is tracked
# (a transport map, a field, a time dependent strength), as it is not known what that reads
function _elements_with_parameters(bl, eye, rf_on, batch_index, t0, p_over_q_ref)
  any(ele -> !isnothing(ele.MapParams) || !isnothing(ele.EMFieldParams) || !isnothing(ele.FourPotentialParams), bl.line) && return nothing
  begins = _line_steps(bl)[4]
  bunch(t0) = Bunch(v=reshape([t + 0.0 for t in eye.v[1:6]], 1, 6), q=isnothing(eye.q) ? nothing : reshape(collect(eye.q), 1, 4), t_ref=t0,
                    species=bl.species_ref, p_over_q_ref=p_over_q_ref)
  prepare(t0, scalar_params) = BTBL.prepare(bunch(t0), bl; scalar_params, rf_on, batch_start=batch_index)
  chains, chains_scalar = prepare(t0, false), prepare(0.0, true)
  # (all that the kernels use: not the position in the line and the reference time, which change behind an element whose length
  # has a parameter)
  used(kc) = (kc.chain, kc.transforms_in, kc.transforms_out, kc.ref.L, kc.ref.g, kc.ref.ds_step)
  at = Int[]
  for (a, b) in zip(chains, chains_scalar)
    # (the last: a number that is not one without the parameters, e.g. the frequency of a cavity with `harmon` and lengths)
    b.kc isa BeamTracking.KernelChain && !_time_dependent(b.kc, bunch(0.0)) && !_has_series(typeof(used(b.kc))) || return nothing
    typeof(used(a.kc)) === typeof(used(b.kc)) || push!(at, searchsortedfirst(begins, a.step_exit) - 1)
  end
  unique!(at)
  exits = [c.step_exit for c in chains]
  own = [chains[searchsortedlast(exits, begins[i])+1:searchsortedlast(exits, begins[i+1])] for i in at]
  return at, own, chains_scalar
end

# Whether the type is or contains a Taylor series
_has_series(::Type{T}) where {T} = TI.is_tps(T) isa TI.IsTPS || T isa DataType && any(p -> p isa Type && _has_series(p), T.parameters)

# A x of a matrix A (numbers or Taylor series, 6 columns) and the first 6 of the Taylor series x
_times(A, x) = [sum(A[l,k]*x[k] for k in 1:6) for l in axes(A, 1)]

# The reference at the rows (the locations js of track), saved by track
function _twiss_reference!(beta_gamma_ref, t_ref, tr, js)
  beta_gamma_ref .= view(tr.data.beta_gamma_ref, js, 2)
  t_ref .= view(tr.data.t_ref, js, 2)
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

# Without synchrotron motion nothing may depend on z, as the slip could not be taken out. Elements that depend on the
# time were found before: this is for maps of the user, as far as the orders of m show it (tol: as for the detection of
# synchrotron motion)
function _check_coasting(m, tol)
  t = [m.v[[1, 2, 3, 4, 6]]; isnothing(m.q) ? [] : [m.q[k] for k in 1:4]]
  all(x -> TI.norm_tps(TI.deriv(x, 5)) <= tol, t) ||
    error("This beamline has no synchrotron motion, but a map in it depends on z")
end

# The functions at every row from a at the start: composed with the maps to the rows, or a itself
# tracked (saved at the rows by track). With only the orbit asked for (orbit_only), the rows only
# need a0 (the translation to the fixed point, as factorise gives it), and only the first and the
# last are factorised (for the summary; the last one's phases are unwrapped with turns, and the
# longitudinal one against the first row; with no_summary, none are). With transfer, also the map
# from the start to every row around the fixed point at the start (for the r columns): a (before
# factorise canonises it) composed with the inverse of a at the first row without its translation
# (which has no constant part, so that nothing is lost when the variables have lower orders than
# the parameters)
function _twiss_push_a(maps_or_tr, a_initial, canonise, phase, damp, coast, turns, orbit_only,
                       transfer, no_summary=false)
  tracked = maps_or_tr isa TrackResult
  n = tracked ? size(maps_or_tr.data.v, 3) : length(maps_or_tr)
  fac, phi1, phi2, phi3_or_slip, damp1, damp2, damp3 = _twiss_make_base_columns(n, a_initial,
                                                                               phase, damp)
  a0s = Vector{typeof(a_initial)}(undef, n)
  transfers = Vector{typeof(a_initial)}(undef, transfer ? n : 0)
  a_start_inv = nothing
  for j in 1:n
    a = tracked ? _twiss_map(a_initial, view(maps_or_tr.data.v, 1, :, j, 2),
                             _view_q(maps_or_tr.data.q, j)) :
                  maps_or_tr[j] ∘ a_initial
    if transfer
      if j == 1
        shift = one(a)
        for p in 1:NNF.nvars(a)
          t = _linear_coefficient(a.v[p], 0, NNF.nvars(a))
          shift.v[p] += t - TI.scalar(t)
        end
        a_start_inv = inv(inv(shift) ∘ a)
      end
      transfers[j] = a ∘ a_start_inv
    end
    if orbit_only && (1 < j < n || no_summary)
      a0s[j] = factorise_a0(a)
    else
      _store_twiss!(fac, phi1, phi2, phi3_or_slip, damp1, damp2, damp3, a, canonise, phase, damp,
                    j, coast, turns; jprev=orbit_only ? 1 : j - 1)
      a0s[j] = fac[j].a0
    end
  end
  return fac, a0s, transfers, phi1, phi2, phi3_or_slip, damp1, damp2, damp3
end
_view_q(q) = isnothing(q) ? nothing : view(q, 1, :)

# Tracks the map m (its coordinates: the orbit plus the map) through bl with track, saving it at the
# rows (locations, at the steps step_save) with the reference there. (Always with the reference,
# so that all of twiss's tracking compiles the same kernels)
function _twiss_track(m::DAMap, bl, rf_on, batch_index, t_ref0, locations, step_save, in_body_coordinates,
                      delta_orbit, p_over_q_ref; scalar_params=false, chains=nothing)
  if NNF.nvars(m) == 5
    v = reshape([(i <= 5 ? m.v0[i]+copy(m.v[i]) : (i == 6 ? delta_orbit+m.v[i] : copy(m.v[i])))
                 for i in 1:6], 1, 6)
  else
    v = reshape([m.v0[i]+copy(m.v[i]) for i in 1:6], 1, 6)
  end
  q = isnothing(m.q) ? nothing : [copy(m.q[1]) copy(m.q[2]) copy(m.q[3]) copy(m.q[4])]
  return _twiss_track(v, q, bl, rf_on, batch_index, t_ref0, locations, step_save,
                      in_body_coordinates, p_over_q_ref; scalar_params, time_dependence=NNF.nvars(m) != 5, chains)
end
# (the coordinates v and the quaternion q, or nothing)
function _twiss_track(v::Matrix, q, bl, rf_on, batch_index, t_ref0, locations, step_save,
                      in_body_coordinates, p_over_q_ref; scalar_params=false, time_dependence=true, chains=nothing)
  # t_ref must hold the type of the lengths (p_over_q_ref: that of bl, at t = 0, from twiss)
  b0 = Bunch(v=v, q=q, t_ref=t_ref0, species=bl.species_ref, p_over_q_ref=p_over_q_ref)
  config = TrackConfig(; in_body_coordinates, rf_on, batch_start=batch_index,
                          save_reference=true, use_KA=false, scalar_params)
  n_steps_turn = isempty(step_save) ? 0 : last(step_save)
  return _track(bl, b0, config, nothing, 0, locations, step_save, n_steps_turn, Val(true); time_dependence, chains)
end

# r = inv(a) ∘ m ∘ a in phasors, and the tunes
function _r_tunes(m::DAMap, a)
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
    return r, SA[Q_x, Q_y, Q_s]
  else
    Q_spin = -atan(real(r.q.q2), real(r.q.q0))/pi # not two pi bc quaternion
    return r, SA[Q_x, Q_y, Q_s, Q_spin]
  end
end

function canonise_phase_damp(tpsa, coast, damping)
  if TI.totalord(tpsa) == 1
    canonise = 0
    phase = MVector{3,Float64}(0,0,0)
    damp = damping ? MVector{3,Float64}(0,0,0) : nothing
  else
    if coast && _order_of_vars(tpsa, coast) == 1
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

# As factorise with canonise, but the phase of the spin stays in a: factorise would take it out too, which is not
# defined where n0 points exactly down (e.g. between two Siberian snakes). n does not depend on it
_canonise(a; kw...) = isnothing(a.q) ? factorise(a; compute_r=Val{false}(), kw...) : _canonise_orbit(a; kw...)
function _canonise_orbit(a; kw...)
  fac = factorise(DAMap(a.v0, a.v, nothing, a.s); kw...)
  spin, spin_a, identity = one(a).q, one(a).q, one(a).q
  TI.compose!(spin_a, a.q, inv(fac.r).v)   # a = fac.a ∘ r
  TI.compose!(spin, spin_a, inv(fac.a).v)  # a = as ∘ (its orbital part)
  with_spin(m, q=identity) = DAMap(m.v0, m.v, q, m.s)
  return (; as=with_spin(one(a), spin), a0=with_spin(fac.a0), a1=with_spin(fac.a1), a2=with_spin(fac.a2),
          a=with_spin(fac.a, spin_a))
end

# The functions at row j from a, the map from the start: the phases (and damping) are those from
# the start, the oscillation phases (all but the slip of a coasting beam) mod 1. Whole turns are
# added so that the phase is next to that of the previous row jprev (which differs by less than
# half a turn if the rows are all integration steps), or for the transverse modes next to the phase
# advance turns[k][j] followed through every step (if given: rows that may be further apart)
function _store_twiss!(fac, phi1, phi2, phi3_or_slip, damp1, damp2, damp3, a, canonise, phase, damp, j,
                       coast, turns; jprev=j-1)
  damping = !isnothing(damp)
  _clear!(phase)
  damping && _clear!(damp)
  facj = _canonise(a; canonise=canonise, phase=phase, damp=damp, damping=damping)
  fac[j] = facj
  # A term of the phases comes from the terms of a with one variable more: without those that a lacks
  v = _order_of_vars(_tpsa(first(a.v)), coast)
  known(t) = v < TI.totalord(first(a.v)) ? _cut_vars(t, v - 1, coast) : copy(t)
  for (k, phi) in enumerate((phi1, phi2, phi3_or_slip))
    phi[j] = j == 1 ? zero(phase[k]) : k == 3 && coast ? _cut_slip(phase[k]) : known(phase[k])
    if j != 1 && k <= 2 && !isnothing(turns)
      phi[j] += round(turns[k][j] - TI.scalar(phi[j]))
    elseif j != 1 && (k <= 2 || !coast)
      phi[j] += round(TI.scalar(phi[jprev]) - TI.scalar(phi[j]))
    end
  end
  if damping
    damp1[j] = j != 1 ? known(damp[1]) : zero(damp[1])
    damp2[j] = j != 1 ? known(damp[2]) : zero(damp[2])
    damp3[j] = j != 1 ? known(damp[3]) : zero(damp[3])
  end
  return
end

# Without the terms of an order above n in the oscillating variables
_cut_vars(m::DAMap, n, coast) = DAMap(m.v0, [_cut_vars(t, n, coast) for t in m.v],
  isnothing(m.q) ? nothing : NNF.Quaternion((_cut_vars(m.q[k], n, coast) for k in 1:4)...), m.s)
function _cut_vars(t, n, coast)
  TI.is_tps(t) isa TI.IsTPS || return t
  out = zero(t)
  TI.foreach_term(t) do mono, v
    sum(view(mono, 1:(coast ? 4 : 6))) <= n && TI.setm!(out, v, mono)
  end
  return out
end

# The change of z of a coasting beam from factorise without the terms of the amplitudes that it does
# not resolve: they contain dφ/dδ of the phases φ, for which a term of the map with one order more in
# δ and one less in a variable is needed
function _cut_slip(t)
  TI.is_tps(t) isa TI.IsTPS || return copy(t)
  out = zero(t)
  TI.foreach_term(t) do mono, v
    i = findfirst(!=(0), view(mono, 1:4))
    needed = Int.(mono)
    if !isnothing(i)
      needed[i] -= 1
      needed[6] += 1
    end
    TI.isvalidm(t, needed) && TI.setm!(out, v, mono)
  end
  return out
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

  etac = -_dslip(j, twi, cache, Val{true}()) / (C_LIGHT * twi.t_ref[end])
  alphac = -_z_slip(j, twi, cache, Val{true}()) / twi.s[end] +
            _velocity_slip(j, twi, cache, Val{true}())
  if coast && TI.is_tps(alphac) isa TI.IsTPS
    alphac = TI.deriv(alphac, 6)
  end
  # (of a coasting beam: terms of the change of z without the variables, one more order in δ)
  oper_slip = x -> (TI.is_tps(x) isa TI.IsTPS ?
                    AmplitudeDependentValue(x, coast, coast ? 0 : 1, coast ? 1 : 0) : x)
  summ[:etac] = oper_slip(etac)
  summ[:alphac] = oper_slip(alphac)

  if !isnothing(twi.r_and_tunes) && length(twi.r_and_tunes[2]) == 4
    qspin = twi.r_and_tunes[2][end]
    qspin = _cut_vars(qspin, _order_of_vars(_tpsa(qspin), coast), coast)
    if !(TI.is_tps(q1) isa TI.IsTPS) && !coast
      qspin = TI.scalar(qspin)
    else
      qspin = AmplitudeDependentValue(qspin, coast, 0)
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
