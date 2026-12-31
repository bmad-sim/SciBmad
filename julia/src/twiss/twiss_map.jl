const _TWISS_FCN_MAP = Dict{String,Function}(
  "index"  => _index  ,
  "name"   => _name   ,
  "kind"   => _kind   ,
  "s"      => _s      ,    
  "beta1"  => _beta1  ,
  "beta2"  => _beta2  ,
  "alpha1" => _alpha1 ,
  "alpha2" => _alpha2 ,
  "phi1"   => _phi1   ,
  "phi2"   => _phi2   ,
  "phi3"   => _phi3   ,
  "slip"   => _slip   ,
  "x"      => _x      ,
  "px"     => _px     ,
  "y"      => _y      ,
  "py"     => _py     ,
  "z"      => _z      ,
  "pz"     => _pz     ,
  "dx"     => _dx     ,
  "dpx"    => _dpx    ,
  "dy"     => _dy     ,
  "dpy"    => _dpy    ,
  "dx_1"   => _dx     ,
  "dpx_1"  => _dpx    ,
  "dy_1"   => _dy     ,
  "dpy_1"  => _dpy    ,
  "zx"     => _zx     ,
  "zpx"    => _zpx    ,
  "zy"     => _zy     ,
  "zpy"    => _zpy    ,
  "nx"     => _nx     ,
  "ny"     => _ny     ,
  "nz"     => _nz     ,
  "n0x"     => _n0x   ,
  "n0y"     => _n0y   ,
  "n0z"     => _n0z   ,
  "lx"     => _lx    ,
  "ly"     => _ly    ,
  "lz"     => _lz    ,
  "mx"     => _mx    ,
  "my"     => _my    ,
  "mz"     => _mz    ,
  "l0x"    => _l0x   ,
  "l0y"    => _l0y   ,
  "l0z"    => _l0z   ,
  "m0x"    => _m0x   ,
  "m0y"    => _m0y   ,
  "m0z"    => _m0z   ,
  "phispin" => _phispin,
  "N"      => _N      ,
  "Vi"     => _Vi     ,
  "c11"    => _c11    ,
  "c12"    => _c12    ,
  "c21"    => _c21    ,
  "c22"    => _c22    ,
  "gammac" => _gammac ,
  "H1"     => _H1     ,
  "H2"     => _H2     ,
  "H3"     => _H3     ,
  "B1"     => _B1     ,
  "B2"     => _B2     ,
  "B3"     => _B3     ,
  "E1"     => _E1     ,
  "E2"     => _E2     ,
  "E3"     => _E3     ,  
  "w1a"    => _w1a    ,
  "w2a"    => _w2a    ,
  "w1b"    => _w1b    ,
  "w2b"    => _w2b    ,
  "w1"     => _w1     ,
  "w2"     => _w2     ,  
  "a"      => _a      ,
  "a0"     => _a0     ,
  "a1"     => _a1     ,
  "a2"     => _a2     ,
  "as"     => _as     ,
  "dampdec1" => _dampdec1,
  "dampdec2" => _dampdec2,
  "dampdec3" => _dampdec3,
)

# r11 ... r66: the transfer matrix from the start of the table; m11 ... m66: the one-turn matrix
for i in 1:6, k in 1:6
  f = Symbol("_r", i, k)
  @eval @inline $f(j, twi, cache, ::Val{as_tps}) where {as_tps} =
    _rik(j, twi, cache, Val{as_tps}(), $i, $k)
  _TWISS_FCN_MAP["r$i$k"] = @eval $f
  g = Symbol("_m", i, k)
  @eval @inline $g(j, twi, cache, ::Val{as_tps}) where {as_tps} =
    _mik(j, twi, cache, Val{as_tps}(), $i, $k)
  _TWISS_FCN_MAP["m$i$k"] = @eval $g
end

const _INVERTED_TWISS_FCN_MAP = Dict(value => key for (key, value) in _TWISS_FCN_MAP)

const _TWISS_COLUNIT_MAP = Dict{String,String}(
  "index"  => ""      ,
  "name"   => ""      ,
  "kind"   => ""      ,
  "s"      => "[m]"   ,    
  "beta1"  => "[m]"   ,
  "beta2"  => "[m]"   ,
  "alpha1" => "[1]"   ,
  "alpha2" => "[1]"   ,
  "phi1"   => "[2π]"  ,
  "phi2"   => "[2π]"  ,
  "phi3"   => "[2π]"  ,
  "slip"   => "[m]"   ,
  "x"      => "[m]"   ,
  "px"     => "[1]"   ,
  "y"      => "[m]"   ,
  "py"     => "[1]"   ,
  "z"      => "[m]"   ,
  "pz"     => "[1]"   ,
  "dx"     => "[m]"   ,
  "dpx"    => "[1]"   ,
  "dy"     => "[m]"   ,
  "dpy"    => "[1]"   ,
  "dx_1"   => "[m]"   ,
  "dpx_1"  => "[1]"   ,
  "dy_1"   => "[m]"   ,
  "dpy_1"  => "[1]"   ,
  "zx"     => "[1]"   ,
  "zpx"    => "[m⁻¹]" ,
  "zy"     => "[1]"   ,
  "zpy"    => "[m⁻¹]" ,
  "nx"     =>  ""     ,
  "ny"     =>  ""     ,
  "nz"     =>  ""     ,
  "n0x"     =>  ""    ,
  "n0y"     =>  ""    ,
  "n0z"     =>  ""    ,
  "lx"     =>  ""     ,
  "ly"     =>  ""     ,
  "lz"     =>  ""     ,
  "mx"     =>  ""     ,
  "my"     =>  ""     ,
  "mz"     =>  ""     ,
  "l0x"    =>  ""     ,
  "l0y"    =>  ""     ,
  "l0z"    =>  ""     ,
  "m0x"    =>  ""     ,
  "m0y"    =>  ""     ,
  "m0z"    =>  ""     ,
  "phispin" => "[2π]"  ,
  "N"      =>  ""  ,
  "Vi"     =>  ""  ,
  "c11"    =>  ""  ,
  "c12"    =>  ""  ,
  "c21"    =>  ""  ,
  "c22"    =>  ""  ,
  "gammac" =>  ""  ,
  "H1"     =>  ""  ,
  "H2"     =>  ""  ,
  "H3"     =>  ""  ,
  "B1"     =>  ""  ,
  "B2"     =>  ""  ,
  "B3"     =>  ""  ,
  "E1"     =>  ""  ,
  "E2"     =>  ""  ,
  "E3"     =>  ""  ,  
  "w1a"    =>  "[1]" ,
  "w2a"    =>  "[1]" ,
  "w1b"    =>  "[1]" ,
  "w2b"    =>  "[1]" ,
  "w1"     =>  "[1]" ,
  "w2"     =>  "[1]" ,
  "a0"     =>  ""    ,
  "a1"     =>  ""    ,
  "a2"     =>  ""    ,
  "as"     =>  ""    ,
  "dampdec1" => ""   ,
  "dampdec2" => ""   ,
  "dampdec3" => ""   ,
)
# (z = (x, px, y, py, z, pz): the odd ones in m, the even ones dimensionless)
for i in 1:6, k in 1:6
  _TWISS_COLUNIT_MAP["r$i$k"] = isodd(i) == isodd(k) ? "[1]" : isodd(i) ? "[m]" : "[1/m]"
  _TWISS_COLUNIT_MAP["m$i$k"] = _TWISS_COLUNIT_MAP["r$i$k"]
end

# The derivative of a column in the amplitudes (at 0), as a Taylor series in δ and the parameters. (A number, as dampdec1
# without damping, does not depend on them)
function _amplitude_derivative(cfcn, j, twi, cache, ::Val{as_tps}, J1, J2, J3) where {as_tps}
  x = cfcn(j, twi, cache, Val{true}())
  TI.is_tps(x) isa TI.IsTPS || return zero(x)
  out = zero(x)
  J = (J1, J1, J2, J2, J3, J3)[1:nhvars(twi)]
  TI.foreach_term(x) do mono, v
    if all(i -> mono[i] == J[i], eachindex(J))
      ords = copy(mono)
      ords[eachindex(J)] .= 0
      TI.setm!(out, factorial(J1)*factorial(J2)*factorial(J3)*v, ords)
    end
  end
  return as_tps ? out : scalar(out)
end

@inline function _chrom_derivative(cfcn, order, j, twi, cache, ::Val{as_tps}) where {as_tps}
  x = cfcn(j, twi, cache, Val{true}()) # as_tps=true !!!!!
  
  if as_tps
    for _ in 1:order
      x = TI.deriv(x, 6)            
    end
    return x
  else
    mono = zeros(UInt8, 6)
    mono[end] = order
    return factorial(order)*TI.getm(x, mono)
  end
end

# things like RDTs and arbitrary-order derivatives must be handled specially

function _twiss_map(cols, twi)
  fcn = Vector{Function}(undef, length(cols))
  unit = Vector{String}(undef, length(cols))
  for i in 1:length(cols)
    col = cols[i]
    fcn[i] = _twiss_map_fcn(col, twi) #col in keys(_TWISS_FCN_MAP) ? _TWISS_FCN_MAP[col] : error()
    unit[i] = col in keys(_TWISS_COLUNIT_MAP) ? _TWISS_COLUNIT_MAP[col] : ""
  end
  return fcn, unit
end 

function _twiss_map_fcn(col, twi)
  if haskey(_TWISS_FCN_MAP, col)
    _check_orders(col, twi)
    return _TWISS_FCN_MAP[col]
  end
  term = _parse_term(col)
  if !isnothing(term)
    name, (; delta, J1, J2, J3) = term[1], (; delta=0, J1=0, J2=0, J3=0, term[2]...)
    _check_amplitudes(iscoasting(twi), delta, J3)
    name == "slip" && !iscoasting(twi) && error("With synchrotron motion `slip` has no derivatives in the amplitudes")
    _check_orders(col, twi)
    cfcn = (j, twi, cache, vas_tps) -> _amplitude_derivative(_TWISS_FCN_MAP[name], j, twi, cache, vas_tps, J1, J2, J3)
    return delta == 0 ? cfcn : (j, twi, cache, vas_tps) -> _chrom_derivative(cfcn, delta, j, twi, cache, vas_tps)
  end
  m = match(r"^(d?)h([0-9]{4,6})(?:_([1-9]))?$", col)
  if !isnothing(m) && (m.captures[1] == "d" || isnothing(m.captures[3]))
    mono = [parse(Int, c) for c in m.captures[2]]
    if m.captures[1] == "d" && !iscoasting(twi)
      error(lazy"
        To compute the chromatic derivative $col, beam must be coasting (no longitudinal oscillations).
      ")
    elseif iscoasting(twi) && length(mono) != 4
      error(lazy"Invalid RDT/detune coefficient `$col`: length of monomial must be 4 (beam is coasting)")
    elseif !iscoasting(twi) && length(mono) != 6
      error(lazy"Invalid RDT/detune coefficient `$col`: length of monomial must be 6 (beam has longitudinal oscillations)")
    end
    _check_orders(col, twi)
    cfcn = (j, twi, cache, vas_tps) -> _h(j, twi, cache, vas_tps, mono)
    m.captures[1] == "d" || return cfcn
    order = isnothing(m.captures[3]) ? 1 : parse(Int, m.captures[3])
    return (j, twi, cache, vas_tps) -> _chrom_derivative(cfcn, order, j, twi, cache, vas_tps)
  end

  m = match(r"^d(.+?)(?:_([1-9]))?$", col)
  if !isnothing(m) && haskey(_TWISS_FCN_MAP, m.captures[1])
    order = isnothing(m.captures[2]) ? 1 : parse(Int, m.captures[2])
    cfcn = _TWISS_FCN_MAP[m.captures[1]]
    # note unlike others we can always compute dnx_1, dnx_2, dnx_5, etc. when coasting
    if !(cfcn in (_nx, _ny, _nz)) && !iscoasting(twi)
      error(lazy"
        To compute $col, beam must be coasting (no longitudinal oscillations).
        Try setting the twiss keyword argument `rf_on=false`
      ")
    end
    if cfcn in (_Vi, _N, _B1, _B2, _B3, _H1, _H2, _H3)
      error(lazy"
        Chromatic derivative-getting is currently only compatible with scalar-valued outputs, and 
        $(m.captures[1]) is a matrix/map.

        Try setting the `twiss` keyword argument `as_taylor_series=true` and include \"$(m.captures[1])\" 
        in the `cols`. The desired chromatic derivative can then be extracted
      ")
    end
    _check_orders(col, twi)
    return (j, twi, cache, vas_tps) -> _chrom_derivative(cfcn, order, j, twi, cache, vas_tps)
  end
  error(lazy"Unrecognized input col: $col")
end

# An error if the TPSA does not resolve the column (_col_orders)
function _check_orders(col, twi)
  col in ("index", "name", "kind") && return
  v, d, s = _col_orders(col)
  coast = iscoasting(twi)
  _has_orders(first(twi.a0[1].v), coast, v, d, s) ||
    error(lazy"The truncation orders are too low to compute $col: ", _orders_needed(coast, v, d, s))
end

# An error if the TPSA does not have the terms that give the first derivative of the column in a parameter of the lattice:
# those of the column (_col_orders) times the parameter. GTPSA drops products that it does not have, so the derivative
# would be 0. (Higher derivatives: only if the TPSA has their terms)
function _check_parameters(col, tpsa, coast)
  (col in ("index", "name", "kind", "s") || col in _MAP_COLS) && return
  n = TI.ndiffs(tpsa)
  n > 6 || return
  v, d, s = _col_orders(col)
  for k in 7:n, (x, delta) in (coast ? ((v, s - v), (0, d)) : ((max(v, s), 0),))
    TI.isvalidm(tpsa, [l == 1 ? x : l == 6 ? delta : l == k ? 1 : 0 for l in 1:n]) && continue
    power(name, m) = m == 0 ? "" : m == 1 ? "$name times " : "$name^$m times "
    error(LazyString("The derivative of `", col, "` in the parameter ", k - 6, " of the lattice comes from terms ", power("x", x),
                     power("δ", delta), "this parameter, which `tpsa` does not have, so it would be 0. Use e.g. `Descriptor(6, ",
                     max(v, s), "; np=", n - 6, ")`, or leave out this column"))
  end
end
