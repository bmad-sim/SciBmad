# Evaluation of LatticeExprs and of their derivatives in Knobs.
#
# The knobs are set to value + GTPSA parameter, every TwissExpr used is computed with one twiss
# call (only the columns and rows used), each quantity is reduced to a Taylor series in the knobs
# alone (a parameter-only Descriptor), and the expression trees are evaluated with these. The
# knobs are set in a withvalues of Beamlines: only the task that does it sees them, and the lattice
# is not changed. So any number of evaluations can run at the same time, also with one lattice.
#
# Truncation orders: each quantity has its orders in the variables, in δ and in total (_leaf_orders), and
# the knobs add the orders of the derivatives taken in them. The quantities of a TwissExpr are
# computed in one twiss call or in two, those without a derivative in δ apart, and the knobs of a call all
# together or in chunks, in threads if there are several (_split_leaves, _chunks). Each call has its own TPSA
# (_layout). twiss finds the closed orbit as a function of the knobs in small TPSAs first (_twiss_fixed). With
# many knobs, or high orders, the ring is tracked without them instead, and only the elements that they change once
# more with each (_twiss_variation).
# The knobs are Taylor series only during a tracking (_tracking_with). (The sources that share a TPSA, see below,
# and those with lengths that depend on knobs, are computed with the knobs set, first and alone.) Knobs whose state
# is not in the lattice (_is_shared) cannot be private: see _exclusive.
#
# An open line starts from a map that depends on the knobs, made in each of its TPSAs (_start_map): from given parameters
# (initial), or from the map of another TwissExpr (a_initial), which is computed before it, with the orders that the
# line needs (_needs).
# With derivatives of order 2 and higher in the knobs, the TwissExprs that take maps of others and those whose maps are
# taken share one TPSA: for a quantity that needs phase space order v and derivatives of total order n in
# the knobs, all six variables get order v+n. The maps then have every term that the parameter
# dependent orbit turns into a term of lower order in x (e.g. x^2).

# The leaves of one source (e.g. a TwissExpr), all computed by one _run_group!
struct _Group
  src::Any
  leaves::AbstractVector # (of the leaf type of the source: _leaf_vector)
end

struct _Collection
  groups::Vector{_Group} # in dependency order
  groupof::IdDict{Any,Int}
  getters::Vector{_Getter}
  seen::IdDict{Any,Nothing}
end
_Collection() = _Collection(_Group[], IdDict{Any,Int}(), _Getter[], IdDict{Any,Nothing}())

_collect!(c::_Collection, e) = nothing # numbers, knobs
function _collect!(c::_Collection, e::_Call)
  haskey(c.seen, e) && return
  c.seen[e] = nothing
  for a in e.args
    _collect!(c, a)
  end
end
function _collect!(c::_Collection, e::_Deriv)
  haskey(c.seen, e) && return
  c.seen[e] = nothing
  _collect!(c, e.arg)
end
function _collect!(c::_Collection, e::_Getter)
  haskey(c.seen, e) && return
  c.seen[e] = nothing
  push!(c.getters, e)
  return
end
function _collect!(c::_Collection, e::_Leaf)
  haskey(c.seen, e) && return
  c.seen[e] = nothing
  src = _source(e)
  if !haskey(c.groupof, src)
    # The sources this one takes inputs from (e.g. a_initial of a TwissExpr) come first
    for v in _source_inputs(src)
      v isa LatticeExpr && _collect!(c, v)
    end
    push!(c.groups, _Group(src, _leaf_vector(src)))
    c.groupof[src] = length(c.groups)
  end
  push!(c.groups[c.groupof[src]].leaves, e)
  return
end

# Orders of derivative (deriv) in each knob that an expression takes, and their largest total
function _deriv_orders(e, memo)
  if e isa _Deriv
    haskey(memo, e) && return memo[e]
    orders, total = _deriv_orders(e.arg, memo)
    orders = copy(orders)
    k = findfirst(p -> _sameknob(p.first, e.knob), orders)
    if isnothing(k)
      push!(orders, e.knob => 1)
    else
      orders[k] = orders[k].first => orders[k].second + 1
    end
    return memo[e] = (orders, total + 1)
  elseif e isa _Call
    haskey(memo, e) && return memo[e]
    orders = Pair{Knob,Int}[]
    total = 0
    for a in e.args
      oa, ta = _deriv_orders(a, memo)
      total = max(total, ta)
      for p in oa
        k = findfirst(q -> _sameknob(q.first, p.first), orders)
        if isnothing(k)
          push!(orders, p)
        else
          orders[k] = p.first => max(orders[k].second, p.second)
        end
      end
    end
    return memo[e] = (orders, total)
  elseif e isa _Leaf
    # Derivatives taken in the inputs of its source (e.g. a_initial of a TwissExpr)
    src = _source(e)
    haskey(memo, src) && return memo[src]
    orders = Pair{Knob,Int}[]
    total = 0
    for v in _source_inputs(src)
      v isa LatticeExpr || continue
      oa, ta = _deriv_orders(v, memo)
      total = max(total, ta)
      append!(orders, oa)
    end
    return memo[src] = (orders, total)
  end
  return (Pair{Knob,Int}[], 0)
end

# The derivatives in the knobs that an expression takes, as (knobs, orders) of their monomials: at most
# those, and their divisors, are needed
function _deriv_monos(e, memo)
  if e isa _Deriv
    haskey(memo, e) && return memo[e]
    return memo[e] = [_times_knob(m, e.knob) for m in _deriv_monos(e.arg, memo)]
  elseif e isa _Call
    haskey(memo, e) && return memo[e]
    monos = Vector{Pair{Knob,Int}}[]
    for a in e.args
      append!(monos, _deriv_monos(a, memo))
    end
    return memo[e] = isempty(monos) ? [Pair{Knob,Int}[]] : unique(m -> Set((k.obj, k.prop, k.index) => o for (k, o) in m), monos)
  end
  return [Pair{Knob,Int}[]]
end
function _times_knob(mono, knob)
  k = findfirst(p -> _sameknob(p.first, knob), mono)
  isnothing(k) && return [mono; knob => 1]
  mono = copy(mono)
  mono[k] = mono[k].first => mono[k].second + 1
  return mono
end

mutable struct _EvalState
  seeds::Vector{Knob}
  x0::Vector{Float64}
  pvars::Any # the knobs' variables in the parameter-only Descriptor (nothing: no derivatives)
  vals::IdDict{Any,Any}  # values of leaves and (memoized) nodes as Taylor series in the knobs
  maps::IdDict{Any,Any}  # map-valued leaves (e.g. a), in the Descriptor of dzero, with all knobs
  dzero::Any
  needs::IdDict{Any,Any} # of each TwissExpr (_needs)
end

function _knob_value(k::Knob)
  x = _getknob(k)
  if x isa DefExpr
    error(LazyString(
      lazy"Knob $(k.name) is a deferred expression. Vary what it depends on instead ",
      "(e.g. a variable of the Beamline's context)."))
  elseif x isa AbstractVector
    error(LazyString(
      lazy"Knob $(k.name) is a vector: give one entry (e.g. `@knob obj.property[1]`), or vary ",
      "it in optimize!/value_and_jacobian, where it is one knob per entry."))
  elseif k.obj isa AbstractParams
    # (setting a parameter of the element can replace the group: the knob would then change nothing)
    error(lazy"Knob $(k.name) is on a parameter group of an element: give the element, e.g. `Knob(qf, :Kn1)`")
  elseif !(x isa Union{AbstractFloat,Integer,Rational})
    error(LazyString(
      lazy"Knob $(k.name) holds a $(typeof(x)), not a plain number. If it is left over from ",
      "a parametric calculation, use `scalarize!` first."))
  end
  return Float64(x)
end

_seed_index(st::_EvalState, k::Knob) = findfirst(s -> _sameknob(s, k), st.seeds)

# The knobs of an evaluation, for twiss: their values and the orders of the derivatives in each, the
# highest order of a derivative in several of them (mixed), and in total (n)
mutable struct _Knobs
  knobs::Vector{Knob}
  x0::Vector{Float64}
  orders::Vector{Int}
  mixed::Int
  n::Int
  shared::Vector{Knob} # those that all tasks see (_is_shared)
  threads::Int # the threads for the twiss calls of one TwissExpr (the others share the rest)
  cancel::Threads.Atomic{Bool} # an error in one thread: no other tracking is started
  # Those of a twiss call: whether derivatives in δ and a knob are needed, and the chunks of the knobs (their
  # indexes) computed together
  delta::Bool
  chunks::Vector{Vector{Int}}
end
_Knobs(knobs, x0, orders, mixed, n, threads) =
  _Knobs(knobs, x0, orders, mixed, n, filter(_is_shared, knobs), threads, Threads.Atomic{Bool}(false), true, Vector{Int}[])
_copy_knobs(k::_Knobs, delta) =
  _Knobs(k.knobs, k.x0, k.orders, k.mixed, k.n, k.shared, k.threads, k.cancel, delta, Vector{Int}[])

# Whether the state of a knob is not (only) in the lattice: that of a function knob, whose functions may use
# anything, or of an object of the user. All tasks see it when it is set (withvalues cannot make it private)
_is_shared(k::Knob) =
  isnothing(k.prop) || !(k.obj isa Union{LatElement,Context,Controller,Beamline,Branch,Lattice})

# An evaluation with such knobs runs alone (_exclusive), as others, also without them, may use what they set: it waits
# for those that run, and others for it. It runs in one thread (_serial), and sets all back
struct _Evaluation
  me::Any        # its private values
  alone::Bool
  outside::Tuple # the calls and evaluations that called this code, see _outside
end
const _EVALUATIONS = _Evaluation[] # those that run
const _WAITING = _Evaluation[]     # those that wait, in their order
const _EVALUATIONS_CHANGED = Threads.Condition(ReentrantLock())
_exclusive(f, shared) = withvalues() do
  _running(() -> _set_back(isempty(shared) ? f : () -> _serial(f), shared), Beamlines._private(), !isempty(shared))
end
# f() as an evaluation with the private values me, alone or not. (With waits=false: nothing if it would have to wait)
function _running(f, me, alone; waits=true)
  new = _Evaluation(me, alone, _outside_of())
  try
    lock(_EVALUATIONS_CHANGED) do
      push!(_WAITING, new)
      # An evaluation in the getter of another one does not wait for those that came before and wait, as they may
      # wait for the one around it
      inner = any(e -> _is_around(e, new), _EVALUATIONS)
      before() = Iterators.takewhile(!=(new), _WAITING)
      while any(e -> _blocks(e, new), _EVALUATIONS) || !inner && any(e -> e.alone || alone, before())
        waits || return false
        _in_circle(new) && throw(_CircleError())
        wait(_EVALUATIONS_CHANGED)
      end
      filter!(!=(new), _WAITING)
      push!(_EVALUATIONS, new)
      notify(_EVALUATIONS_CHANGED)
      return true
    end || return nothing
    return f()
  finally
    lock(_EVALUATIONS_CHANGED) do
      filter!(!=(new), _WAITING)
      filter!(!=(new), _EVALUATIONS)
      notify(_EVALUATIONS_CHANGED)
    end
  end
end
_is_around(e::_Evaluation, w::_Evaluation) = _is_within(w.me, e.me) || any(x -> x === e.me, w.outside)
# Whether w has to wait for e, which runs
_blocks(e, w) = (e.alone || w.alone) && !_is_around(e, w)
# Whether an evaluation that w waits for waits itself, through evaluations in its getters, for one around w
function _in_circle(w)
  found = [w]
  for x in found # (which grows)
    for e in _EVALUATIONS
      _blocks(e, x) || continue
      _is_around(e, w) && return true
      append!(found, filter(y -> _is_around(e, y) && !(y in found), _WAITING))
    end
  end
  return false
end
function _set_back(f, shared)
  isempty(shared) && return f()
  # (an entry of a vector may have been set in place, or in a copy that holds Taylor series)
  saved = [(k, _getknob(k), k.index == 0 ? nothing : getproperty(k.obj, k.prop)) for k in shared]
  try
    return f()
  finally
    withvalues() do # (what the functions set in the lattice was private already)
      failed = nothing
      for (k, x, a) in saved
        try
          isnothing(a) || setproperty!(k.obj, k.prop, a)
          _setknob!(k, x)
        catch err # (first all others)
          failed = err
        end
      end
      isnothing(failed) || throw(failed)
    end
  end
end

# Whether a call (its private values p) is around this code: that is in its private values, or was
# called by it to see and change the lattice itself (_outside, also in the tasks that this code starts)
function _is_around(p)
  q = Beamlines._private()
  return !isnothing(q) && _is_within(q, p) || any(x -> x === p, _outside_of())
end
_is_within(q, p) = q === p || (!isnothing(q.parent) && _is_within(q.parent, p))
const _OUTSIDE = Beamlines.ScopedValue{Tuple}(())
# (in the task too: with_logger drops scoped values on Julia 1.10, as for the private values of Beamlines)
_outside_of() = get(task_local_storage(), :scibmad_outside, _OUTSIDE[])::Tuple
function _outside(f, calls...)
  all_calls = (_outside_of()..., calls...)
  return Beamlines.with(() -> task_local_storage(f, :scibmad_outside, all_calls), _OUTSIDE => all_calls)
end

# The values of the knobs, not while another evaluation has set shared ones. (In a withvalues of its own: reading a
# vector there makes a private copy of its object, which must not stay for the call around this)
function _knob_values(knobs)
  values() = Float64[_knob_value(k) for k in knobs]
  return any(_is_shared, knobs) ? _exclusive(values, Knob[]) : withvalues(values)
end
# The knobs set to x in the lattice at the end of the call (its private values). With shared knobs while no evaluation
# runs, which could use what is set (nothing is set if one does and waits=false); other calls that use what the
# others change are errors (_registered)
function _commit!(knobs, x, call; waits=true)
  me = Beamlines.PrivateValues(Beamlines._private())
  set() = _outside(() -> setknobs!(knobs, x), me, call)
  return any(_is_shared, knobs) ? _running(set, me, true; waits) : set()
end
# What setting the knobs changes (the keys of the private copies, see Beamlines): found by setting them to their values,
# only for this task
function _changed_by(knobs)
  shared = filter(_is_shared, knobs)
  f() = begin
    setknobs!(knobs, Float64[_knob_value(k) for k in knobs])
    collect(Any, keys(Beamlines._private().copies))
  end
  return isempty(shared) ? withvalues(f) : _exclusive(f, shared)
end

# f() with the knobs set to x, only for this task and those it starts
function _at(f, knobs, x)
  shared = filter(_is_shared, knobs)
  run() = withvalues(() -> (setknobs!(knobs, x); f()))
  return isempty(shared) ? run() : _exclusive(run, shared)
end
_evaluate_at(exprs, knobs, x, jac; kwargs...) = _at(() -> _evaluate(exprs, knobs, jac; kwargs...), knobs, x)

# The knobs index of all, those of one chunk
struct _KnobChunk
  all::_Knobs
  index::Vector{Int}
end

# The TPSA of twiss for the orders (v, d, s) with the knobs, and their chunks
function _knobs_tpsa!(k::_Knobs, orders, coast)
  chunk, single = k.n == 1 ? _chunks(k, orders, k.delta, coast) : (length(first(_fixed_chunks(k))), false)
  # (one TPSA for all, also for a last chunk with fewer knobs)
  k.chunks = collect.(Iterators.partition(eachindex(k.knobs), chunk))
  return _layout(k, 1:chunk, orders, coast, single)
end
# The TPSA if lengths depend on the knobs: all variables to the highest order. The identity is tracked once,
# with the knobs set in the lattice
function _full_tpsa(k::_Knobs, orders)
  V = k.n + maximum(orders)
  po = max(k.n, maximum(k.orders))
  return Descriptor(6, V; np=length(k.knobs), po, ko=po, to=V, no=[fill(V, 6); k.orders])
end

# The chunks of the knobs in which the fixed point is computed
_fixed_chunks(k::_Knobs) = collect.(Iterators.partition(eachindex(k.knobs), k.n > 1 ? length(k.knobs) :
                                                        cld(length(k.knobs), k.threads)))

function _layout(k::_Knobs, index, (v, d, s), coast, single)
  np = length(index)
  orders = k.orders[index]
  po = max(k.mixed, maximum(orders))
  if !coast
    v = max(v, s)
    return Descriptor(6, v; np, po, ko=max(k.mixed, 1), to=v + k.n, no=[fill(v, 6); orders])
  elseif k.delta && !single # δ is a variable: no cross term of parameters with it
    vo = max(v, d, s)
    return Descriptor(6, vo; np, po, ko=max(k.mixed, 1), to=max(vo, s + k.n), no=[v, v, v, v, 1, d, orders...])
  else # δ is a parameter
    ko = k.delta ? d + k.n : max(k.mixed, 1)
    return Descriptor(5, v; np=1+np, po=max(po, d, ko), ko, to=max(v, s) + k.n, no=[v, v, v, v, 1, d, orders...])
  end
end

# The TPSAs of the fixed point: linear maps with all knobs, and functions of δ and of the knobs index alone to
# order n (δ the first differential, then the knobs)
_linear_tpsa(k::_Knobs, np=length(k.knobs)) =
  np == 0 ? Descriptor(6, 1) : Descriptor(6, 1; np, to=1)
function _parameter_tpsa(k::_Knobs, index, n)
  orders = min.(k.orders[index], n)
  isempty(index) && return Descriptor(1, n)
  po = max(min(k.mixed, n), maximum(orders))
  return Descriptor(1, n; np=length(index), po, ko=min(k.mixed, n), to=n, no=[n; orders])
end

# f() with the knobs index set to their values plus the differentials offset+1, ... of the TPSA, to which numbers
# next to them are converted, only for this task
function _with_knobs(f, k::_Knobs, tpsa, offset=6, index=eachindex(k.knobs))
  run() = withvalues() do
    for (j, i) in enumerate(index)
      _setknob!(k.knobs[i], k.x0[i] + TI.mono(tpsa, offset + j))
    end
    f()
  end
  return GTPSA.withdesc(() -> _set_back(run, k.shared), tpsa)
end
# For _twiss_track: the tracking with these knobs set. (All of it, not only the preparation of the elements: a
# transport map or a time dependent parameter can read what a knob sets)
_tracking_with(::Nothing, args...) = nothing
_tracking_with(k::_Knobs, args...) =
  track -> (k.cancel[] && throw(_Cancelled()); _with_knobs(track, k, args...))
struct _Cancelled <: Exception end
# A factor of the estimated time of _twiss_variation (for tests: Inf never uses it, 0 whenever it is possible)
const _VARIATION = Ref(1.0)

# An error if setting the knob twice to the same value does not give the same lattice: a Controller whose
# functions use the present value of what they set, e.g. (ele; d) -> ele.Kn1 + d. The knobs are set several times
_check_controller(k::Knob) = k.obj isa Controller && withvalues(() -> _check_controller(k, k.obj))
function _check_controller(k::Knob, c::Controller)
  set = _controlled!(Tuple{LatElement,Symbol}[], Controller[], c)
  values() = [getproperty(ele, prop) for (ele, prop) in set]
  x = _knob_value(k)
  x += 1e-3*max(1, abs(x))
  _setknob!(k, x)
  once = values()
  _setknob!(k, x)
  isequal(once, values()) || error(LazyString(
    lazy"Knob $(k.name): its Controller changes the present values of the parameters it controls (e.g. ",
    "`(ele; d) -> ele.Kn1 + d`), so that they depend on how often it was set. Use functions of its variables ",
    "alone, or a `DefExpr` and a variable of the Beamline's context."))
  return
end
# An error if a knob sets a parameter group that is the same object in two elements of the Beamlines of exprs
# (b.BMultipoleParams = a.BMultipoleParams): set in the lattice, a value can be that of both, but one that is private or
# a Taylor series is only that of one. (The groups are those that hold a Taylor series after it is set. A function or a
# Controller may only take numbers: then all groups of the elements that it sets)
function _check_groups(exprs, knobs)
  ks = filter(k -> !(k.obj isa Context), knobs)
  isempty(ks) && return
  tpsa = GTPSA.withdesc(() -> Descriptor(1, 1))
  set = IdDict{Any,Any}() # group => the Dict of the element
  types = Set{Type}()
  find(k, x) = withvalues() do
    series = !_is_shared(k) && try
      _setknob!(k, x + TI.mono(tpsa, 1))
      true
    catch err
      _not_of_lattice(err) && rethrow()
      false
    end
    series || _setknob!(k, x)
    for (dict, copy) in Beamlines._private().copies
      dict isa Dict || continue
      for (T, group) in copy
        haskey(dict, T) && (!series || any(i -> _has_tps(getfield(group, i)), 1:fieldcount(typeof(group)))) || continue
        set[dict[T]] = dict
        push!(types, T)
      end
    end
  end
  GTPSA.withdesc(tpsa) do
    _set_back(() -> foreach(k -> find(k, _knob_value(k)), ks), filter(_is_shared, ks))
  end
  isempty(set) && return
  for bl in unique!(Beamline[bl for src in _sources(exprs) for bl in _source_beamlines(src)]), ele in bl.line
    while true
      dict = getfield(ele, :pdict).dict
      for T in types
        get(set, get(dict, T, nothing), dict) === dict || throw(_KnobError(LazyString(
          lazy"A knob sets a parameter of the `$(nameof(T))` of an element that another one ($(repr(ele.name))) has too (the ",
          lazy"same object): give each its own, e.g. `b.$(nameof(T)) = deepcopy(a.$(nameof(T)))`. One knob can then set both ",
          "with a variable of the Beamline's context or a Controller")))
      end
      haskey(dict, InheritParams) || break
      ele = dict[InheritParams].parent
    end
  end
end
# (element, property) of all that a Controller sets, also through others
function _controlled!(set, seen, c::Controller)
  any(s -> s === c, seen) && return set
  push!(seen, c)
  for (obj, prop) in keys(c.fcns)
    obj isa Controller ? _controlled!(set, seen, obj) : push!(set, (obj, prop))
  end
  return set
end

# The part of the Taylor series t with the phase space monomial varmono, as a Taylor series in the
# parameters alone (in the Descriptor of pzero), or a number if there are no parameters. (index: which
# knobs the parameters of t are)
function _to_p(t::TI.AbstractTPS, varmono, pzero, index=1:TI.ndiffs(t)-6)
  nn = TI.ndiffs(t)
  ords = zeros(UInt8, nn)
  T = TI.numtype(typeof(t))
  v = Ref{T}()
  out = isnothing(pzero) ? zero(T) : (T <: Complex ? complex(pzero) : zero(pzero))
  pmono = isnothing(pzero) ? UInt8[] : zeros(UInt8, TI.ndiffs(pzero))
  idx = TI.cycle!(t, -1, mono=ords, val=v) # -1 to include the constant term
  while idx > -1
    if all(k -> ords[k] == varmono[k], 1:6)
      if isnothing(pzero)
        out = v[]
      else
        pmono[index] .= view(ords, 7:6+length(index))
        TI.setm!(out, v[], pmono)
      end
    end
    idx = TI.cycle!(t, idx, mono=ords, val=v)
  end
  return out
end
function _to_p(x::Number, varmono, pzero, index=nothing)
  all(==(0), varmono) || error("The truncation order is too low for this term")
  return x isa Complex ? ComplexF64(x) : Float64(x)
end
function _to_p(a::AmplitudeDependentValue, mono4, pzero, index=1:TI.ndiffs(a.taylor_series)-6)
  delta, J1, J2, J3 = mono4
  if a.coast && J3 != 0
    error("`J3` is not an amplitude of this value (the beam is coasting), use `delta`")
  elseif !a.coast && delta != 0
    error("`delta` is not an amplitude of this value (the beam is not coasting; turn the RF " *
          "off with `rf_on=false`), or use `J3`")
  end
  varmono = a.coast ? (J1, J1, J2, J2, 0, delta) : (J1, J1, J2, J2, J3, J3)
  # (a derivative: the coefficient times the factorials)
  return factorial(delta)*factorial(J1)*factorial(J2)*factorial(J3) *
         _to_p(a.taylor_series, varmono, pzero, index)
end

# The map m in the TPSA of zer, with its parameter j (after the six variables) as the parameter to[j] there, without the terms in
# those that are 0 and those that the TPSA does not have. If into is given, the terms with a parameter are added to it
function _redescribe(m::DAMap, zer, to, into=nothing)
  ords = zeros(Int, TI.ndiffs(zer))
  function move(t, out)
    TI.foreach_term(t) do mono, c
      params = findall(!=(0), view(mono, 7:length(mono)))
      (any(j -> to[j] == 0, params) || !isnothing(into) && isempty(params)) && return
      ords .= 0
      ords[1:6] .= view(mono, 1:6)
      for j in params
        ords[6+to[j]] = mono[6+j]
      end
      TI.trysetm!(out, c, ords)
    end
    return out
  end
  out(k) = isnothing(into) ? zero(zer) : into.v[k]
  v = [move(m.v[k], out(k)) for k in 1:6] # (the rows of the parameters are the identity)
  q = isnothing(m.q) ? nothing : [move(m.q[k], isnothing(into) ? zero(zer) : into.q[k]) for k in 1:4]
  isnothing(into) || return into
  nv = NNF.nvars(m)
  return DAMap(v0=m.v0, v=v, q=q, s=m.s, nv=nv, np=TI.ndiffs(zer) - nv)
end
# (the parameters of a map given by the user are none of the knobs)
_redescribe(m::DAMap, zer) = _tpsa(first(m.v)) == _tpsa(zer) ? m : _redescribe(m, zer, zeros(Int, TI.ndiffs(first(m.v)) - 6))

# a_initial of an open line as a function of the TPSA and of the knobs index in it
_start_map(st, tw, knobs) = (tpsa, index) -> begin
  zer = zero(TI.mono(tpsa, 1))
  a = get(getfield(tw, :kwargs), :a_initial, nothing)
  if a isa _TwissLeaf
    to = zeros(Int, length(knobs.knobs))
    to[index] .= eachindex(index)
    return _redescribe(st.maps[a], zer, to)
  end
  return _with_knobs(knobs, tpsa, 6, index) do
    isnothing(a) ? _twiss_initial_map(_kwarg_value(getfield(tw, :kwargs)[:initial], st, zer), tpsa) : _kwarg_value(a, st, zer)
  end
end

function _kwarg_value(v, st, dzero)
  if v isa _TwissLeaf && v.col in _MAP_COLS
    return st.maps[v]
  elseif v isa _Getter
    return v.f()
  elseif v isa LatticeExpr
    error("As a keyword argument of a lazy twiss, an expression must be a map of another " *
          "lazy twiss (e.g. `tw.a[end]`) or `lazy(f)`")
  elseif v isa DAMap
    return _redescribe(v, dzero)
  end
  return v
end

# GTPSA ends the Julia process (it does not throw) when a function such as 1/sqrt gets a NaN. A
# periodic twiss throws before that (no closed orbit, or an unstable one-turn map), but an open
# line has no such check: knobs that make it extremely defocusing let the map overflow. So the
# initial orbit and the transfer matrix around it (by differences) are tracked as numbers first
function _check_open_line(bl, a::DAMap, kw)
  v0 = zeros(1, 6)
  if haskey(kw, :v0)
    v0 .= kw[:v0]
  else
    v0[1, 1:length(a.v0)] .= a.v0
    length(a.v0) == 5 && (v0[1, 6] = get(kw, :delta0, 0.0))
  end
  _check_open_line(bl, v0, kw)
end
function _check_open_line(bl, v0::Matrix, kw)
  v = repeat(v0, 13)
  for j in 1:6
    v[1+j, j] += 1e-6
    v[7+j, j] -= 1e-6
  end
  res = track(bl; v0=v, scalar_params=true, rf_on=get(kw, :rf_on, true))
  out = view(res.data.v, :, :, 1, size(res.data.v, 4))
  alive = view(res.data.state, :, 1, size(res.data.state, 3))
  if !all(isfinite, out) || any(!=(BeamTracking.STATE_ALIVE), alive)
    error("The initial orbit of the open line is lost or not finite at its end")
  end
  maximum(abs, view(out, 2:7, :) .- view(out, 8:13, :))/2e-6 < 1e8 ||
    error("The transfer matrix of the open line has elements above 1e8 (extremely defocusing)")
  return
end

# Whether the quantities of a TwissExpr have a TPSA of their own (see the top)
_own_tpsa(tw::TwissExpr, leaves, n) = n <= 1 || !_is_open(tw) && !any(_is_map, leaves)
_own_tpsa(src, leaves, n) = false
_is_open(tw) = any(k -> !isnothing(get(getfield(tw, :kwargs), k, nothing)), (:a_initial, :initial))
_is_map(l) = l.index != 0 && l.col in _MAP_COLS

# For each source the truncation orders that it needs, whether derivatives in δ and a knob, and whether spin: also those of
# the open lines that start from its maps. (groups: in dependency order)
function _needs(groups)
  needs = IdDict{Any,Any}()
  add!(src, orders, delta, spin) = (n = get(needs, src, ((1, 1, 1), false, false));
                                    needs[src] = (max.(n[1], orders), n[2] || delta, n[3] || spin))
  for g in Iterators.reverse(groups)
    g.src isa TwissExpr || continue
    foreach(l -> add!(g.src, _leaf_orders(l), _leaf_delta(l), _leaf_spin(l)), g.leaves)
    foreach(v -> v isa _TwissLeaf && add!(v.tw, needs[g.src]...), _source_inputs(g.src))
  end
  return needs
end

# The leaves of a TwissExpr as computed together: one or two twiss calls, whichever is estimated faster
function _split_leaves(leaves, knobs)
  (isnothing(knobs) || knobs.n > 1 || any(_is_map, leaves)) && return [leaves]
  with = filter(_leaf_delta, leaves)
  (isempty(with) || length(with) == length(leaves)) && return [leaves]
  without = filter(!_leaf_delta, leaves)
  time(ls, delta) = _twiss_time(knobs, reduce((a, b) -> max.(a, b), _leaf_orders.(ls)), delta, true) # (derivatives in δ: a coasting beam)
  return time(leaves, true) <= time(with, true) + time(without, false) ? [leaves] : [with, without]
end

# How the knobs (to first order) are computed, as (chunk, single, time): how many
# together, whether δ (of a coasting beam) is a parameter of the TPSA although derivatives in δ and a knob are needed, and the
# estimated time. That is possible with a single knob only: with more, the products of two knobs would come
# with those of δ and a knob. It is faster for high orders in δ, as δ and the variables then have
# orders of their own (x*px and x*y are not in the TPSA)
function _chunks(k::_Knobs, orders, delta, coast)
  np = length(k.knobs)
  # (trackings at the same time slow each other down, by garbage collection and the memory: about 10% for each
  # more, on the ESR with 2 to 10)
  function time(chunk, single)
    runs = cld(np, chunk)
    return cld(runs, k.threads)*_pass_time(orders, delta, single, chunk, coast)*(1 + 0.1*(min(runs, k.threads) - 1))
  end
  together = argmin(last, [(chunk, false, time(chunk, false)) for chunk in unique(cld.(np, 1:k.threads))])
  coast && delta || return together
  apart = (1, true, time(1, true))
  return last(apart) < last(together) ? apart : together
end

# The estimated times of the derivatives in the knobs with one tracking without them (_twiss_variation), and
# with the faster of that and of the trackings with knobs
# (n: the trackings of the ring with one knob that those of the elements the knobs change amount to)
_variation_time(k::_Knobs, orders, delta, coast, n=0) =
  _VARIATION[]*(_pass_time(coast ? orders .+ (1, 0, 0) : orders .+ 1, true, true, 0, coast) +
                (n > 0 ? n*_pass_time(orders, delta, true, 1, coast)/k.threads : 0))
_twiss_time(k::_Knobs, orders, delta, coast) =
  min(last(_chunks(k, orders, delta, coast)), _variation_time(k, orders, delta, coast))

# The estimated time of a tracking with chunk knobs, relative: an overhead and the number of products of
# coefficients in a product of two Taylor series (fitted to the ESR: 0.9 s for 330 products, 7.6 s for 6030,
# 50 s for 46230). Good enough to choose, not to predict (within a factor of 1.6)
function _pass_time((v, d, s), delta, single, chunk, coast)
  # (with synchrotron motion all six are variables of the highest order: closed form)
  time(products) = 0.75 + 0.00106*products
  coast || return time((1 + 2*chunk)*binomial(12 + max(v, s), 12))
  vo = delta && !single ? max(v, d, s) : v
  to = max(vo, s + 1)
  # (the orders of x, px, y, py, of z, of δ and of a knob)
  function keep(x, z, e, n)
    z <= 1 && e <= d && sum(x) + z + e + n <= to || return false
    return delta && !single ? maximum(x) <= v && sum(x) + z + e <= vo :
                              sum(x) + z <= v && (delta || e == 0 || n == 0)
  end
  monos(n) = [(x, z, e) for e in 0:d, z in 0:1, x in Iterators.product(ntuple(_ -> 0:v, 4)...)
              if keep(x, z, e, n)]
  m0 = monos(0)
  products(ms, n) = count(((a, b),) -> keep(a[1] .+ b[1], a[2] + b[2], a[3] + b[3], n), Iterators.product(m0, ms))
  return time(products(m0, 0) + 2*chunk*products(monos(1), 1))
end

# The twiss calls for all quantities used of a TwissExpr
# (needs: of a source with TPSAs of its own, see _needs)
function _run_group!(st::_EvalState, tw::TwissExpr, leaves, D, dzero, pzero, knobs=nothing, needs=nothing)
  isnothing(needs) && return [_run_twiss!(st, tw, leaves, D, dzero, pzero, nothing, nothing)]
  parts = _split_leaves(leaves, knobs)
  return map(parts) do ls
    orders, delta = length(parts) == 1 ? needs[1:2] : (reduce((a, b) -> max.(a, b), _leaf_orders.(ls)), any(_leaf_delta, ls))
    _run_twiss!(st, tw, ls, nothing, dzero, pzero, isnothing(knobs) ? nothing : _copy_knobs(knobs, delta), orders)
  end
end

# The twiss calls with knobs of all sources (for each a vector of the leaves => _TwissTask of its calls): the
# fixed point of each source once, then the chunks of the knobs, in threads if there are several
function _run_tasks!(st::_EvalState, sources, pzero)
  run_source(calls) = begin
    tasks = last.(calls)
    coast = first(tasks).setup.v0_and_coast[2]
    order = maximum(TI.totalord(t.setup.tpsa) - _order_of_vars(t.setup.tpsa, coast ? 4 : 6) for t in tasks)
    fixed(index) = first(tasks).fixed(any(t -> _every_step(t.setup), tasks), order, index)
    k = first(tasks).knobs
    variations = nothing
    if k.n == 1 && all(t -> !t.setup.in_body_coordinates, tasks) &&
       sum(t -> _twiss_time(k, t.orders, t.knobs.delta, coast), tasks) <
       sum(t -> last(_chunks(k, t.orders, t.knobs.delta, coast)), tasks)
      # (with one tracking without the knobs)
      f = fixed(Int[])
      variations = _map_threads(t -> t.variation(f), cancel, tasks)
    end
    if isnothing(variations) || any(isnothing, variations)
      @debug "Derivatives in $(length(k.knobs)) knobs: trackings with the knobs"
      f = fixed(eachindex(k.knobs))
      jobs = [(t, c, f, nothing) for t in tasks for c in t.knobs.chunks]
    else
      @debug "Derivatives in $(length(k.knobs)) knobs: one tracking without them"
      jobs = [(t, c, v.fixed, v) for (t, v) in zip(tasks, variations) for c in t.knobs.chunks]
    end
    return _map_threads(cancel, jobs) do (t, c, f, variation)
      t.core((; t.setup..., fixed=f, knobs=_KnobChunk(t.knobs, c), variation))
    end
  end
  cancel = last(first(first(sources))).knobs.cancel
  tables = _map_threads(run_source, cancel, sources)
  for (calls, ts) in zip(sources, tables)
    k = 0
    for (leaves, task) in calls
      for (i, index) in enumerate(task.knobs.chunks)
        _store_leaves!(st, task.post(ts[k += 1]), leaves, pzero, index, i == 1)
      end
    end
  end
  return
end
function _run_twiss!(st::_EvalState, tw::TwissExpr, leaves, D, dzero, pzero, knobs, orders)
  bl = getfield(tw, :bl)
  cols = unique!(String[l.col for l in leaves if l.index != 0 && l.col != "s"])
  needmaps = any(_is_map, leaves)
  for l in leaves
    if l.step > 0
      l.step < _nsteps(bl, l.index) || error(LazyString(
        lazy"$(l): the number of integration steps of the ",
        "element changed since the expression was written"))
    end
  end
  # (the rows: exactly the locations of the expressions)
  at = _Locations([(l.index, l.step) for l in leaves if l.index != 0])
  # (invokelatest: the values of the keywords are known only at run time; see twiss below)
  function keywords()
    kw = Dict{Symbol,Any}(k => Base.invokelatest(_kwarg_value, v, st, dzero) for (k, v) in getfield(tw, :kwargs))
    kw[:spin] = last(st.needs[tw])
    kw[:spin] || delete!(kw, :spin_phase)
    initial = get(kw, :initial, nothing)
    if !isnothing(initial)
      # (its values, read and checked here, where the knobs are set: a Context gives those of the moment)
      _initial_v0(initial, get(kw, :delta0, nothing))
      kw[:initial] = Dict(k => scalar(_initial_get(initial, k, 0.0)) for k in _INITIAL_KEYS if !isnothing(_initial_get(initial, k, nothing)))
    end
    return kw
  end
  full = false
  no_energy() = bl.p_over_q_ref isa TI.AbstractTPS &&
    error("Derivatives in the reference energy are not computed: a knob cannot change it")
  if isnothing(knobs)
    no_energy()
    kw = keywords()
  else
    # What depends on the knobs besides the elements' strengths
    kw, full = _with_knobs(knobs, _linear_tpsa(knobs)) do
      no_energy()
      for (j, k) in enumerate(knobs.knobs)
        x = _getknob(k)
        x isa TI.AbstractTPS && TI.geti(x, 6 + j) == 0 &&
          error(lazy"Another knob sets the same parameter as the knob $(k.name)")
      end
      keywords(), eltype(_line_steps(bl)[1]) <: TI.AbstractTPS
    end
    for (k, v) in kw
      _has_tps(v) && error(lazy"The keyword `$k` of the lazy twiss depends on a knob: its derivatives are not computed")
    end
  end
  # (invokelatest: the values of kw are known only at run time; see twiss below)
  get(kw, :a_initial, nothing) isa DAMap &&
    Base.invokelatest(_check_open_line, bl, kw[:a_initial], kw)
  isnothing(get(kw, :initial, nothing)) ||
    Base.invokelatest(_check_open_line, bl, first(_initial_v0(kw[:initial], get(kw, :delta0, nothing))), kw)
  # (invokelatest: the keywords are known only at run time, and inference does not follow it;
  # else twiss inferred for any keywords, invalidated when packages add methods, would be compiled)
  run(tpsa, orders, knobs; start...) =
    Base.invokelatest(twiss, bl; at=at, cols=cols, base_cols=["index", "s"], tpsa,
                      as_taylor_series=(!isnothing(pzero) || needmaps), _orders=orders,
                      _knobs=knobs, kw..., start...)::Union{Twiss,_TwissTask}
  if isnothing(knobs)
    t = run(D, orders, nothing)
  elseif full
    tpsa = _full_tpsa(knobs, orders)
    start = _is_open(tw) ? (; a_initial=_start_map(st, tw, knobs)(tpsa, eachindex(knobs.knobs)), initial=nothing) : (;)
    t = _with_knobs(() -> run(tpsa, nothing, nothing; start...), knobs, tpsa)
  else
    t = run(nothing, orders, knobs; _start=_is_open(tw) ? _start_map(st, tw, knobs) : nothing)
  end
  t isa _TwissTask && return leaves => t # (for _run_tasks!)
  _store_leaves!(st, t, leaves, pzero)
  return nothing
end
_has_tps(x) = x isa TI.AbstractTPS
_has_tps(x::Union{AbstractArray,Tuple,NamedTuple}) = any(_has_tps, x)
# The values of the leaves from the table t, as Taylor series in the knobs of index. If not first, these are
# added to those in the other knobs, which have the values themselves already
function _store_leaves!(st, t, leaves, pzero, index=isnothing(pzero) ? (1:0) : 1:TI.ndiffs(pzero), first=true)
  store!(l, x, mono) = begin
    # (invokelatest: the values of the table are known only at run time; see twiss above)
    y = Base.invokelatest(_to_p, x, mono, pzero, index)
    st.vals[l] = first ? y : st.vals[l] + (y - scalar(y))
  end
  df = t.df
  for l in leaves
    if l.index == 0
      haskey(t.summ.sdict, Symbol(l.col)) || error(LazyString(
        lazy"twiss did not compute `$(l.col)` here ",
        "(e.g. `q3` needs RF)"))
      store!(l, t.summ.sdict[Symbol(l.col)], l.mono)
      continue
    end
    x = df[_twiss_row(t, (l.index, l.step)), l.col]
    if _is_map(l)
      # (without knobs in its own TPSA; else in that with all of them: the terms with the knobs index of each table)
      st.maps[l] = isnothing(pzero) || _tpsa(x.v[1]) == _tpsa(st.dzero) ? x :
                   first ? _redescribe(x, st.dzero, index) : _redescribe(x, st.dzero, index, st.maps[l])
    else
      store!(l, x, (0, 0, 0, 0, 0, 0))
    end
  end
  return
end

_peval(e::Real, st) = e
function _peval(k::Knob, st)
  i = _seed_index(st, k)
  return isnothing(i) || isnothing(st.pvars) ? _knob_value(k) : st.x0[i] + st.pvars[i]
end
_peval(e::Union{_Leaf,_Getter}, st) = haskey(st.vals, e) ? st.vals[e] :
  error(lazy"$(e) is a map: it can only be used as an input of another lazy twiss")
function _peval(e::_Call, st)
  haskey(st.vals, e) && return st.vals[e]
  if e.f === _esum || e.f === _emax || e.f === _emin # (no splatting of long argument lists)
    op = e.f === _esum ? (+) : e.f
    r = _peval(e.args[1], st)
    for k in 2:length(e.args)
      r = op(r, _peval(e.args[k], st))
    end
  else
    r = e.f((_peval(a, st) for a in e.args)...)
  end
  return st.vals[e] = r
end
function _peval(e::_Deriv, st)
  haskey(st.vals, e) && return st.vals[e]
  x = _peval(e.arg, st)
  return st.vals[e] = x isa TI.AbstractTPS ? TI.deriv(x, _seed_index(st, e.knob)) : 0.0
end

_flatten_exprs(e::Union{LatticeExpr,Real}) = Any[e]
_flatten_exprs(e::AbstractArray) = Any[x for x in vec(e)] # (a matrix too, e.g. of derivatives)
_knobs(k::Union{Knob,Pair}) = _knobs((k,))
function _knobs(ks)
  knobs = Knob[]
  for k in Iterators.map(Knob, ks)
    # (a knob on a vector of numbers is one knob per entry)
    x = isnothing(k.prop) || k.index != 0 ? nothing : _getknob(k)
    if x isa AbstractVector
      for i in eachindex(x)
        push!(knobs, Knob(k.obj, k.prop, i, nothing, nothing, string(k.name, "[", i, "]"),
                          k.lower, k.upper, k.step, k.periodic))
      end
    else
      push!(knobs, k)
    end
  end
  for i in eachindex(knobs), j in 1:i-1
    _sameknob(knobs[i], knobs[j]) && error(lazy"Knob $(knobs[i].name) is given twice")
  end
  return knobs
end

# The values of the leaves of the collection c, as Taylor series in the knobs seeds, in an _EvalState
function _evaluate_sources(c, seeds, orders, mixed, n, known, fidelity)
  x0 = Float64[_knob_value(k) for k in seeds]
  foreach(_check_controller, seeds)
  st = _EvalState(seeds, x0, nothing, IdDict{Any,Any}(), IdDict{Any,Any}(), nothing, _needs(c.groups))
  isnothing(known) || merge!(st.vals, known)
  knobs = nothing
  # The TPSA of the parameters alone, and that of the sources that share one
  V = n + maximum(_source_order(g.src, g.leaves) for g in c.groups; init=1)
  st.pvars = n > 0 ? vars(Descriptor(length(orders), n; no=orders)) : nothing
  po = max(n, maximum(orders; init=0))
  D = n > 0 ? Descriptor(6, V; np=length(orders), po, ko=po, to=V, no=[fill(V, 6); orders]) : Descriptor(6, V)
  pzero = n > 0 ? zero(st.pvars[1]) : nothing
  dzero = st.dzero = zero(first(vars(D)))
  own(g) = _own_tpsa(g.src, g.leaves, n)
  if n > 0
    # (a tracking has an overhead that does not depend on the number of knobs: they are only divided if
    # there are fewer TwissExprs than threads)
    knobs = _Knobs(seeds, x0, orders, mixed, n, max(1, _n_threads() ÷ max(1, count(own, c.groups))))
  end
  # First the sources that share the TPSA D and the getters, with the knobs set in it
  shared() = begin
    for g in c.groups
      (own(g) || !isnothing(known) && haskey(known, first(g.leaves))) && continue
      _run_group!(st, _at_level(g.src, fidelity), g.leaves, D, dzero, pzero)
    end
    for g in c.getters
      st.vals[g] = _to_p(g.f(), (0, 0, 0, 0, 0, 0), pzero)
    end
  end
  isnothing(knobs) ? shared() : _with_knobs(shared, knobs, D)
  # Then the others, each with its own TPSAs: those that start from the maps of others after these
  depth = IdDict{Any,Int}()
  for g in c.groups
    depth[g.src] = 1 + maximum(v -> v isa _TwissLeaf ? depth[v.tw] : 0, _source_inputs(g.src); init=0)
  end
  for d in 1:maximum(values(depth); init=0)
    sources = Any[]
    for g in c.groups
      depth[g.src] == d && own(g) && (isnothing(known) || !haskey(known, first(g.leaves))) || continue
      calls = filter(!isnothing, _run_group!(st, _at_level(g.src, fidelity), g.leaves, D, dzero, pzero, knobs, st.needs[g.src]))
      isempty(calls) || push!(sources, calls)
    end
    isempty(sources) || _run_tasks!(st, sources, pzero)
  end
  return st
end

# Values of the expressions and, if jac, their derivatives in the knobs vary. known: values of
# leaves computed already (of whole sources, by a batched run), whose sources are not run.
# (@constprop: with complex_ok=false, inference then knows the values are real)
Base.@constprop :aggressive function _evaluate(exprs::Vector{Any}, vary::Vector{Knob},
                                               jac::Bool; complex_ok::Bool=false, known=nothing, fidelity=nothing)
  for e in exprs
    e isa Union{LatticeExpr,Real} || error(LazyString(
      lazy"Expected expressions (LatticeExpr), got a $(typeof(e)). (A vector of expressions ",
      "compared with `==` to a plain vector of expressions is a Bool: build targets from an ",
      "ExprVector, or with `.==`.)"))
  end
  c = _Collection()
  memo = IdDict{Any,Any}()
  dorders = Pair{Knob,Int}[]
  nd = 0
  for e in exprs
    _collect!(c, e)
    oe, te = _deriv_orders(e, memo)
    nd = max(nd, te)
    for p in oe
      k = findfirst(q -> _sameknob(q.first, p.first), dorders)
      if isnothing(k)
        push!(dorders, p)
      else
        dorders[k] = p.first => max(dorders[k].second, p.second)
      end
    end
  end
  # The knobs that carry derivatives: those varied, then those of deriv
  seeds = jac ? copy(vary) : Knob[]
  orders = fill(1, length(seeds))
  for p in dorders
    k = findfirst(s -> _sameknob(s, p.first), seeds)
    if isnothing(k)
      push!(seeds, p.first)
      push!(orders, p.second)
    else
      orders[k] += p.second
    end
  end
  n = isempty(seeds) ? 0 : (jac && !isempty(vary) ? 1 : 0) + nd
  # (of derivatives in several knobs: those that deriv takes, with each knob varied)
  mixed = 1
  if n > 1
    memo_monos = IdDict{Any,Any}()
    for e in exprs, m in _deriv_monos(e, memo_monos)
      isempty(m) && continue
      varied = jac && any(k -> !_sameknob(k, first(m).first) || length(m) > 1, vary)
      length(m) + varied > 1 && (mixed = max(mixed, sum(last, m) + (jac && !isempty(vary))))
    end
  end
  # (with the values of the expressions, which can be those of shared knobs)
  sources() = GTPSA.withdesc() do
    _check_groups(exprs, isempty(seeds) ? vary : seeds)
    st = _evaluate_sources(c, seeds, orders, mixed, n, known, fidelity)
    Any[_peval(e, st) for e in exprs]
  end
  rs = _registered(false, exprs; several=false) do
    # A function knob or a Controller may set parameters to other values than they have now: first set, so that
    # the trackings with and without the knobs are of the same lattice
    if any(k -> isnothing(k.prop) || k.obj isa Controller, seeds)
      _exclusive(filter(_is_shared, seeds)) do
        for k in seeds
          _setknob!(k, _knob_value(k))
        end
        sources()
      end
    else
      _exclusive(sources, filter(_is_shared, seeds))
    end
  end
  # Complex values (e.g. h terms) are values (complex_ok), but not residuals of a match
  i = findfirst(r -> !(scalar(r) isa Real), rs)
  isnothing(i) || complex_ok || error(LazyString(
    lazy"The expression $(exprs[i]) is complex (e.g. an h term): ",
    "a target or `minimize` needs `abs`, `real` or `imag` of it"))
  T = isnothing(i) || !complex_ok ? Float64 : ComplexF64
  vals = Vector{T}(undef, length(exprs))
  J = jac ? zeros(T, length(exprs), length(vary)) : nothing
  for (i, r) in enumerate(rs)
    vals[i] = scalar(r)
    if jac && r isa TI.AbstractTPS
      # (element by element: the type of the gradient is not inferred, and a broadcast with it
      # would be inferred for any array, invalidated when packages add methods)
      g = TI.gradient(r)
      for k in eachindex(vary)
        J[i, k] = g[k]
      end
    end
  end
  return vals, J
end

# The keywords of a source that a fidelity level (see CMAES) can set
_fidelity_keys(src) = ()

# The source with the keywords of a fidelity level that it takes
_at_level(src, fidelity) = src

# The sources of the expressions exprs
function _sources(exprs)
  c = _Collection()
  for e in exprs
    e isa Union{LatticeExpr,Real} && _collect!(c, e)
  end
  return [g.src for g in c.groups]
end

# An error unless some source of exprs takes each keyword of the fidelity level fid
function _check_fidelity(exprs, fid)
  srcs = _sources(exprs)
  for k in keys(fid)
    k in (:deltas, :n_theta, :theta_lims) && error(LazyString(
      lazy"A fidelity level cannot set `$k`: it ",
      "changes the shape of the dynamic aperture"))
    any(src -> k in _fidelity_keys(src), srcs) ||
      error(lazy"A fidelity level sets `$k`, which no source of the expressions takes")
  end
  return
end

# The values of the expressions for each candidate X[c, :] of the knobs (rows of vals), and
# whether they could be computed (ok[c]). Sources that batch (_run_group_batch) are run once for
# all candidates, the others once per candidate. The knobs are not changed. fidelity:
# keyword arguments that replace those of the sources that take them, during the evaluation
function _evaluate_batch(exprs::Vector{Any}, knobs::Vector{Knob}, X::AbstractMatrix;
                         fidelity=nothing)
  size(X, 2) == length(knobs) || error(lazy"X must have a column for each of the $(length(knobs)) knobs")
  # (Xw, not X reassigned: captured by the closures below, X would be boxed, of type Any)
  Xw = any(k -> k.periodic, knobs) ?
       [_wrap(knobs[j], X[c, j]) for c in axes(X, 1), j in axes(X, 2)] : X
  c = _Collection()
  for e in exprs
    e isa Union{LatticeExpr,Real} ||
      error(lazy"Expected expressions (LatticeExpr), got a $(typeof(e))")
    _collect!(c, e)
  end
  n = size(Xw, 1)
  known = [IdDict{Any,Any}() for _ in 1:n]
  vals = fill(NaN, n, length(exprs))
  ok = fill(true, n)
  isnothing(fidelity) || _check_fidelity(exprs, fidelity)
  _registered(false, exprs) do
    for g in c.groups
      b = _exclusive(() -> _run_group_batch(_at_level(g.src, fidelity), g.leaves, knobs, Xw), Knob[])
      isnothing(b) && continue
      for k in 1:n
        merge!(known[k], b[k])
      end
    end
    for k in 1:n
      v = try
        _at(knobs, view(Xw, k, :)) do
          k == 1 && _check_groups(exprs, knobs)
          _evaluate(exprs, Knob[], false; complex_ok=true, known=known[k], fidelity)[1]
        end
      catch err
        _not_of_lattice(err) && rethrow()
        ok[k] = false
        continue
      end
      eltype(v) <: Real || error("An expression is complex (e.g. an h term): it needs `abs`, " *
                                 "`real` or `imag` of it")
      vals[k, :] .= v
    end
  end
  return vals, ok
end

# The calls that run. One that sets knobs in the lattice at its end cannot overlap with another one that uses what
# it changes, which would find other values in the middle of its calculations
struct _RunningCall
  me::Any                # its private values
  bls::Vector{Beamline}  # of its expressions
  changes::Vector{Any}   # what its knobs change (_changed_by), for an optimization
  writes::Bool           # whether it sets them at its end
  into::Any              # in the lattice (nothing), or in these private values, those around it
  shared::Bool           # whether there are shared knobs
  several::Bool          # whether it has several evaluations
end
const _CALLS = _RunningCall[]
const _CALLS_LOCK = ReentrantLock()
struct _ConflictError <: Exception end
Base.showerror(io::IO, ::_ConflictError) = print(io,
  "Another evaluation or optimization is running that uses the same elements or Context (or may use what a knob sets ",
  "that is a pair of functions or a property of an object of your own), and one of the two is an `optimize!` that ",
  "sets the knobs at its end. Use `optimize!(...; set_knobs=false)` for all that run at the same ",
  "time: the result has the values of the knobs, and `setknobs!(res.problem, res.x)` sets them.")
struct _CircleError <: Exception end
Base.showerror(io::IO, ::_CircleError) = print(io,
  "Two evaluations that run at the same time wait for each other: each of them starts another evaluation (e.g. in a ",
  "getter) with a knob that is a pair of functions or a property of an object of your own, and such an evaluation ",
  "has to run alone. Run them one after the other, or use knobs of elements, Contexts, ... there.")
struct _KnobError <: Exception # (see _check_groups)
  msg::Any
end
Base.showerror(io::IO, err::_KnobError) = print(io, err.msg)
# Whether an error does not mean that the lattice has no solution. (Also one in a task that a getter started)
_not_of_lattice(err) = err isa Union{InterruptException,_ConflictError,_CircleError,_KnobError,_OneThread}
_not_of_lattice(err::TaskFailedException) = _not_of_lattice(err.task.exception)
_not_of_lattice(err::CompositeException) = any(_not_of_lattice, err.exceptions)

_conflict(a, b) = _disturbs(a, b) || _disturbs(b, a)
# Whether what a sets at its end can change the results of b. (Shared knobs: anything may use what they set. An
# evaluation has the old or the new values, as the knobs are set while none runs, but several can have both)
_disturbs(a, b) = a.writes && (a.shared && b.several || (isnothing(a.into) || _is_within(b.me, a.into)) && _uses(b, a.changes))
function _uses(c::_RunningCall, changes)
  set = IdDict{Any,Nothing}(x => nothing for x in changes)
  # (a variable that the Context of a Beamline does not have is that of DEFAULT_CONTEXT)
  haskey(set, DEFAULT_CONTEXT) && !isempty(c.bls) && return true
  return any(x -> haskey(set, x), c.changes) || any(bl -> _uses(bl, set), c.bls)
end
# (all Beamlines of the Branch: they have one Context, and the reference energy can come from one before)
function _uses(bl::Beamline, set)
  haskey(set, bl.context) && return true
  branch = getfield(bl, :branch_index) == -1 ? nothing : getfield(bl, :branch)
  isnothing(branch) || haskey(set, branch) || haskey(set, getfield(branch, :lattice)) || return any(b -> _uses_line(b, set), branch.beamlines)
  return !isnothing(branch) || _uses_line(bl, set)
end
_uses_line(bl, set) = haskey(set, bl) || any(bl.line) do ele
  while true
    haskey(set, getfield(ele, :pdict).dict) && return true
    pdict = Beamlines._pdict(ele)
    haskey(pdict, InheritParams) || return false
    ele = pdict[InheritParams].parent
  end
end

# f(), of a call that sets the knobs at its end (writes) with set(f(), its private values), on the Beamlines of the
# expressions, with several evaluations or one. interrupted(its private values): after an interrupt
function _registered(f, writes, exprs, set=(r, call) -> nothing, interrupted=call -> nothing; knobs=Knob[], several=true)
  bls = unique!(Beamline[bl for src in _sources(exprs) for bl in _source_beamlines(src)])
  changes = isempty(knobs) ? Any[] : _changed_by(knobs)
  into = Beamlines._private()
  call = nothing
  try
    r = withvalues() do
      me = Beamlines._private()
      new = _RunningCall(me, bls, changes, writes, into, any(_is_shared, knobs), several)
      lock(_CALLS_LOCK) do
        # (not with an optimization whose evaluation this is, or one in a getter)
        any(c -> !_is_around(c.me) && _conflict(c, new), _CALLS) && throw(_ConflictError())
        call = me
        push!(_CALLS, new)
      end
      f()
    end
    set(r, call)
    return r
  catch err
    err isa InterruptException && !isnothing(call) && interrupted(call)
    rethrow()
  finally
    isnothing(call) || lock(() -> filter!(c -> c.me !== call, _CALLS), _CALLS_LOCK)
  end
end

# A source that batches: the values of its leaves for each candidate X[c, :] of the knobs, from
# one run; nothing for the others
_run_group_batch(src, leaves, knobs, X) = nothing

"""
    value(expr)
    value(exprs::AbstractArray)

The current value of the expression ([`LatticeExpr`](@ref)) `expr`, or of each expression of an
array (complex for an `h` term). Each [`lz_twiss`](@ref) used is computed with one `twiss`
call, only at the locations and with the columns the expressions use.
"""
value(e::Union{LatticeExpr,Real}) = _evaluate(Any[e], Knob[], false; complex_ok=true)[1][1]
value(e::AbstractArray) =
  reshape(_evaluate(_flatten_exprs(e), Knob[], false; complex_ok=true)[1], size(e))

"""
    SciBmad.value_and_jacobian(exprs, knobs) -> (values, jacobian)
    SciBmad.value_and_jacobian(exprs, knobs, x) -> (values, jacobian)

Not exported, because DifferentiationInterface exports a function of the same name: call it as
`SciBmad.value_and_jacobian`.

The current values of the expressions ([`LatticeExpr`](@ref)s) `exprs` and their exact derivatives
in the `knobs` ([`Knob`](@ref)s, or `obj => :property` pairs): `jacobian[i, j]` is the derivative of
`exprs[i]` (in the order of `vec(exprs)`) in `knobs[j]`. For a single expression, the value and its
gradient are returned. With `x`, they are those at the values `x` of the knobs. The knobs are not changed, so
that several tasks can call this at the same time, also for the same lattice. (A knob that is a pair of functions, or
a `Controller`, is first set to its value: if it does not give the present values of the parameters it sets, the
results are for those that it gives.)

The derivatives are computed by automatic differentiation: the knobs are made parameters of the
truncated power series (GTPSA) of one `twiss` call per [`lz_twiss`](@ref), with the truncation
orders the expressions need.
"""
function value_and_jacobian(e::Union{LatticeExpr,Real}, knobs)
  vals, J = _evaluate(Any[e], _knobs(knobs), true; complex_ok=true)
  return vals[1], J[1, :]
end
function value_and_jacobian(e::AbstractArray, knobs)
  vals, J = _evaluate(_flatten_exprs(e), _knobs(knobs), true; complex_ok=true)
  return reshape(vals, size(e)), J
end
function value_and_jacobian(e, knobs, x)
  ks = _knobs(knobs)
  return _at(() -> value_and_jacobian(e, ks), ks, x)
end

"""
    setknobs!(knobs, x)

Sets the `knobs` to the values `x` (a periodic knob to its value wrapped into its bounds).
"""
function setknobs!(knobs, x)
  ks = _knobs(knobs)
  length(ks) == length(x) || error(lazy"$(length(ks)) knobs but $(length(x)) values")
  for (k, xk) in zip(ks, x)
    _setknob!(k, _wrap(k, xk))
  end
  return knobs
end
