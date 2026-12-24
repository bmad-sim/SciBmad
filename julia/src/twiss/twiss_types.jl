struct TwissSummary
  sdict::LittleDict{Symbol,Union{Float64,AmplitudeDependentValue}}
end

Base.propertynames(summ::TwissSummary) = [keys(summ.sdict)...]
function Base.getproperty(summ::TwissSummary, s::Symbol)
  if s == :sdict
    return getfield(summ, :sdict)
  else
    getfield(summ, :sdict)[s]
  end
end
function _show_summ(summ::TwissSummary)
  io = IOBuffer()
  width = length(" alphac") # longest string 
  for (k,v) in summ.sdict
    println(io, rpad(" " * string(k), width), " = ", v isa AmplitudeDependentValue ? _show_adv(v) : repr(v))
  end
  count = length(keys(summ.sdict))
  return String(take!(io)), count
end

Base.show(io::IO, summ::TwissSummary) = print(io, "TwissSummary:\n", _show_summ(summ)[1])

struct Twiss
  summ::TwissSummary
  df::DataFrame         # s-dependent quantities
  bl::Union{Beamline,Nothing} # the Beamline, to find the rows of its elements
  start::Int                  # the beamline index of its beginning (of `start`)
  stop::Union{Int,Nothing}    # the beamline index of `stop` (nothing: the end of the beamline)
  rows::Dict{Tuple{Int,Int},Int} # the row of each location (beamline index, step in the element)
  # The advances (_ADVANCES) at every row as functions of δ and of the amplitudes, by their columns
  # (empty at the truncation order 1)
  advances::Dict{String,Vector{AmplitudeDependentValue}}
end
Twiss(summ, df, bl, start, stop, rows) =
  Twiss(summ, df, bl, start, stop, rows, Dict{String,Vector{AmplitudeDependentValue}}())
Twiss(summ, df) = Twiss(summ, df, nothing, 1, nothing, Dict{Tuple{Int,Int},Int}())

function Base.getproperty(tw::Twiss, s::Symbol)
  if s == :df
    return getfield(tw, :df)
  elseif s == :summ
    return getfield(tw, :summ)
  elseif s == :bl
    return getfield(tw, :bl)
  else
    summ = getfield(tw, :summ)
    df = getfield(tw, :df)
    endswith(String(s), "]") && (s = Symbol(_normalize_col(String(s)))) # (e.g. phi1[J1=1])
    if haskey(summ.sdict, s)
      return summ.sdict[s]
    elseif hasproperty(df, s)
      return TwissColumn(getproperty(df, s), tw, String(s))
    elseif haskey(_TWISS_FCN_MAP, String(s)) && _has_derivatives(tw, String(s))
      return _TwissDerivatives(tw, String(s))
    elseif (m = match(r"^dq([12])(?:_([1-9]))?$", String(s))) !== nothing
      # The chromaticities dq1, dq2 and their derivatives dq1_n = ∂ⁿq1/∂δⁿ
      q = summ.sdict[m.captures[1] == "1" ? :q1 : :q2]
      n = isnothing(m.captures[2]) ? 1 : parse(Int, m.captures[2])
      if !(q isa AmplitudeDependentValue) || !q.coast
        error(LazyString(
          lazy"The chromaticity `$s` needs `chrom` of at least $n and a ",
          "coasting beam (`rf_on=false` if there are RF cavities)"))
      end
      return q[delta=n]
    else
      error(lazy"Twiss does not have $s")
    end
  end
end

Base.propertynames(tw::Twiss) = vcat(propertynames(tw.summ), propertynames(tw.df))

"""
    TwissColumn

A column of a `Twiss` table (e.g. `tw.beta1`), indexed with locations of the beamline exactly as
the columns of [`lz_twiss`](@ref):

- `tw.beta1[qd]`, `tw.beta1[5]`: at the beginning of the element `qd` (one value; `qd` must be
  placed once in the beamline, else it is an error), or of the element with beamline index 5.
  Elements made from `qd` (copies, also of copies) are placements of `qd`
- `tw.beta1[[qd]]`: at the beginning of every placement of `qd`, in beamline order (a vector)
- `tw.beta1[begin]`, `tw.beta1[end]`: at the beginning and the end of the beamline (or of the part
  of it given with `start` and `stop`). As an index, `end` is the beamline index of the end (one
  more than the number of elements, or the index of `stop`), so `tw.beta1[end-1]` is at the
  beginning of the last element
- `tw.beta1[5, :exit]`, `tw.beta1[qd, :exit]`: at the end of the element (the beginning of the
  next one). The end of the beamline is like a zero-length element: `[end]`, `[end, :entrance]`
  and `[end, :exit]` are the same location
- `tw.beta1[5, :]`, `tw.beta1[qd, :]`: at every integration step of the element, both ends
  included (a vector)
- `tw.beta1[5, 2]`, `tw.beta1[qd, 2]`: two integration steps after the beginning of the element
- `tw.beta1["q*"]`, `tw.beta1[r"..."]`, `tw.beta1[[qf, qd]]`, `tw.beta1[2:5]`: at the beginning
  of the elements found by name (as for `findelements`), or of each element given (a vector).
  With a position, e.g. `tw.beta1[[qd], :exit]`, at that position of each
- `tw.beta1[(2.0, 10.0)]`, `tw.beta1[:]`: at every integration step in an s-range (and the end
  of the beamline if the range contains it), or of the whole beamline (a vector)

With the keywords `delta`, `J1`, `J2` (and `J3` with synchrotron motion) a derivative in δ and in the
amplitudes (the actions), as for the tunes: `tw.phi1[qd, J1=1]` is ∂φ₁/∂J₁, `tw.beta1[qd, delta=1]`
is `tw.dbeta1[qd]`. The phase advances, `slip`, `zadv`, `phispin` and the damping decrements have
derivatives in the amplitudes, if the truncation orders are high enough. (In `cols`: the same
text, `"phi1[J1=1]"`.)

In the table of a part of the beamline (`start`, `stop`), a vector has the locations in the part
only, an element must be placed once in the part, and a beamline index outside it is an error.
The table must have rows at these locations (it has with the default `at`). The column also
iterates over all rows of the table, in order, and broadcasts (`tw.dbeta1 ./ tw.beta1`) as a vector
of them; `collect(tw.beta1)` (or `tw.df.beta1`) is that vector, and `first` and `last` are its
first and last rows.
"""
struct TwissColumn{T,V<:AbstractVector{T}}
  v::V
  tw::Twiss
  name::String
end
Base.length(c::TwissColumn) = length(c.v)
Base.size(c::TwissColumn) = size(c.v)
Base.eltype(::Type{<:TwissColumn{T}}) where {T} = T
Base.iterate(c::TwissColumn, state...) = iterate(c.v, state...)
Base.broadcastable(c::TwissColumn) = c.v
Base.collect(c::TwissColumn) = collect(c.v)
# (comparisons are of all rows, with another column or a vector)
Base.:(==)(a::TwissColumn, b::TwissColumn) = a.v == b.v
Base.:(==)(a::TwissColumn, b::AbstractVector) = a.v == b
Base.:(==)(a::AbstractVector, b::TwissColumn) = a == b.v
Base.isapprox(a::TwissColumn, b::TwissColumn; kw...) = isapprox(a.v, b.v; kw...)
Base.isapprox(a::TwissColumn, b::AbstractVector; kw...) = isapprox(a.v, b; kw...)
Base.isapprox(a::AbstractVector, b::TwissColumn; kw...) = isapprox(a, b.v; kw...)
Base.last(c::TwissColumn) = last(c.v) # (the last row, as first is the first row)
# The beamline indexes of the beginning and the end of the part of the beamline (`start`, `stop`;
# n+1: the end of the beamline), `begin` and `end` of the column
# (with more than one index, e.g. beta1[end, :exit], `end` is lastindex(c, 1))
function _part(tw::Twiss)
  bl = getfield(tw, :bl)
  isnothing(bl) && error("This Twiss table does not know its Beamline")
  return (getfield(tw, :start), something(getfield(tw, :stop), length(bl.line) + 1))
end
Base.firstindex(c::TwissColumn, d...) = _part(c.tw)[1]
Base.lastindex(c::TwissColumn, d...) = _part(c.tw)[2]

function Base.getindex(c::TwissColumn, args...; delta::Integer=0, J1::Integer=0, J2::Integer=0,
                       J3::Integer=0)
  tw = c.tw
  isempty(args) && error("Index the column with a location, e.g. [qd], [5] or [end] " *
                         "(collect(column) is the vector of all rows)")
  locs, one = _column_locations(getfield(tw, :bl), _part(tw), args...)
  rows = [_twiss_row(tw, l) for l in locs]
  vals = delta == J1 == J2 == J3 == 0 ? c.v[rows] :
         _column_derivative(tw, c.name, delta, J1, J2, J3, eltype(c.v) <: TI.AbstractTPS)(rows)
  return one ? only(vals) : vals
end

# A function of the rows: the derivative of the column name in δ and the amplitudes there
function _column_derivative(tw, name, delta, J1, J2, J3, as_taylor_series=false)
  col = _term_col(name, delta, J1, J2, J3)
  hasproperty(getfield(tw, :df), col) && return rows -> getproperty(getfield(tw, :df), col)[rows]
  name, orders... = @something _parse_term(col) _delta_term(col)
  adv = getfield(tw, :advances)
  haskey(adv, name) && !isempty(adv[name]) ||
    error("The Twiss table does not have $col: ask for it with `cols=[\"$col\"]`")
  a = first(adv[name])
  t = a.taylor_series
  _has_orders(t, a.coast, _col_orders(col)...) ||
    error(lazy"The truncation orders are too low to compute $col: ",
          _orders_needed(a.coast, _col_orders(col)..., _order_of_vars(t, a.coast ? 4 : 6)))
  reduced = haskey(adv, "$name/J1") ? _term_reduced(name, orders...) : nothing
  if !isnothing(reduced)
    name, orders = "$name/J$(reduced[2])", reduced[3]
  end
  return rows -> [getindex(adv[name][r]; delta=orders[1], J1=orders[2], J2=orders[3], J3=orders[4],
                           as_taylor_series) for r in rows]
end

# A column of which the table has only derivatives (e.g. with cols=["phi1[J1=1]"]), read as
# tw.phi1[location, J1=1]
struct _TwissDerivatives
  tw::Twiss
  name::String
end
_has_derivatives(tw, name) = haskey(getfield(tw, :advances), name) ||
  any(c -> c != name && (startswith(c, name * "[") || occursin(Regex("^d\\Q$name\\E(?:_[1-9])?\$"), c)),
      names(getfield(tw, :df)))
Base.firstindex(c::_TwissDerivatives, d...) = _part(c.tw)[1]
Base.lastindex(c::_TwissDerivatives, d...) = _part(c.tw)[2]
function Base.getindex(c::_TwissDerivatives, args...; delta::Integer=0, J1::Integer=0, J2::Integer=0,
                       J3::Integer=0)
  isempty(args) && error("Index the column with a location, e.g. [qd, J1=1]")
  delta == J1 == J2 == J3 == 0 &&
    error("The Twiss table does not have $(c.name), only derivatives of it: ask for it with `cols=[\"$(c.name)\"]`")
  locs, one = _column_locations(getfield(c.tw, :bl), _part(c.tw), args...)
  vals = _column_derivative(c.tw, c.name, delta, J1, J2, J3)([_twiss_row(c.tw, l) for l in locs])
  return one ? only(vals) : vals
end
Base.show(io::IO, c::_TwissDerivatives) = print(io, "Derivatives of the Twiss column ", c.name,
                                                " (index with a location and e.g. J1=1)")

# (name, delta, 0, 0, 0) of the column d<name>_n
function _delta_term(col)
  m = match(r"^d(.+?)(?:_([1-9]))?$", col)
  return (String(m.captures[1]), isnothing(m.captures[2]) ? 1 : parse(Int, m.captures[2]), 0, 0, 0)
end

# The row of the table at location (i, k): k integration steps after the beginning of the element
# with beamline index i (-1: the end of the beamline)
function _twiss_row(tw::Twiss, (i, k))
  r = get(getfield(tw, :rows), (i, k), 0)
  r == 0 && error(LazyString("The Twiss table has no row ", i == -1 ? "at the end of the beamline" :
                  k == 0 ? lazy"at the beginning of element $i" : lazy"at step $k of element $i",
                  ": include it with `at`"))
  return r
end

function Base.show(io::IO, c::TwissColumn)
  print(io, "TwissColumn(")
  show(io, c.v)
  print(io, ")")
end
function Base.show(io::IO, m::MIME"text/plain", c::TwissColumn)
  println(io, length(c.v), "-row column of a Twiss table (index it with locations of the ",
          "beamline; collect it for a Vector of all rows):")
  Base.print_array(io, c.v)
end

function Base.show(io::IO, tw::Twiss)
  # Note: copy-pasted
  summ = tw.summ
  df = tw.df
  println(io, "Twiss:")
  str, count = _show_summ(summ)
  println(io, "summ:")
  print(io, str)
  println(io, "\ndf:")
  units = [something(DataFrames.colmetadata(df, col, "unit", nothing), "") for col in names(df)]
  show(io, df; eltypes=true, column_labels = [names(df), units], reserved_display_lines = 2+count+4)
end

struct TwissInternal{T,F,M,P,D,S,R}
  s::Vector{T}
  name::Vector{String}
  kind::Vector{String}
  index::Vector{Int}
  beta_gamma_ref::Vector{Float64}
  t_ref::Vector{T}
  fac::F
  a0::Vector{M} # the translation to the fixed point at every row (the orbit)
  transfer::Vector{M} # the map from the start to every row (only if r columns are asked for)
  phi1::P
  phi2::P
  phi3_or_slip::P
  damp1::D
  damp2::D
  damp3::D
  nuspin::S # the angle of l0 and m0 with respect to the frame of a.q (_frame), modulo 1 (nothing without spin)
  phispin::S # that with respect to l and m (_set_spin_phase!)
  r_and_tunes::R
  delta0::Float64 # δ of the orbit of a coasting beam
end

ndiffs(twi::TwissInternal) = NNF.ndiffs(twi.a0[1])
nparams(twi::TwissInternal) = NNF.nparams(twi.a0[1])
nvars(twi::TwissInternal) = NNF.nvars(twi.a0[1])
nhvars(twi::TwissInternal) = NNF.nhvars(twi.a0[1])
iscoasting(twi::TwissInternal) = NNF.iscoasting(twi.a0[1])
totalord(twi::TwissInternal) = NNF.totalord(twi.a0[1])

struct TwissCache{M,T,F,A,VF,CM}
 map::M
 tps::T
 float::F
 matrix::A
 vf::VF
 persistent_matrix::A
 persistent_map::M
 persistent_cmap::CM
end

function build_cache(::Type{T}, n=10) where {T}
  keys = Vector{Symbol}(undef, 0)
  vals = Vector{T}(undef, 0)
  sizehint!(keys, n)
  sizehint!(vals, n)
  return LittleDict(keys, vals)
end


