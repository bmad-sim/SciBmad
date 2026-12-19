# Because track! is many kernels, unfortunately all must be separate kernels. Each kernel's body
# is a function of the particle index i (a SIMD.VecRange of particles on the CPU), which the
# KernelAbstractions kernel calls and the CPU loop of _CPUKernel too

# For setting before tracking
@inline function _set_v!(i, v_res, v_cache, v, n_particles)
  @inbounds v_res[i + 0*n_particles] = v[i,1]
  @inbounds v_res[i + 1*n_particles] = v[i,2]
  @inbounds v_res[i + 2*n_particles] = v[i,3]
  @inbounds v_res[i + 3*n_particles] = v[i,4]
  @inbounds v_res[i + 4*n_particles] = v[i,5]
  @inbounds v_res[i + 5*n_particles] = v[i,6]

  @inbounds v_cache[i,1] = v[i,1]
  @inbounds v_cache[i,2] = v[i,2]
  @inbounds v_cache[i,3] = v[i,3]
  @inbounds v_cache[i,4] = v[i,4]
  @inbounds v_cache[i,5] = v[i,5]
  @inbounds v_cache[i,6] = v[i,6]
  return nothing
end

@kernel function set_v!(v_res, v_cache, @Const(v), @Const(n_particles))
  i = @index(Global)
  _set_v!(i, v_res, v_cache, v, n_particles)
end

@inline function _set_v_coast!(i, v_res, v_cache, v_constant, v_coast, n_particles)
  @inbounds v_cache[i,5] = v_constant[i,5]
  @inbounds v_cache[i,6] = v_constant[i,6]

  @inbounds v_cache[i,1] = v_coast[i,1]
  @inbounds v_cache[i,2] = v_coast[i,2]
  @inbounds v_cache[i,3] = v_coast[i,3]
  @inbounds v_cache[i,4] = v_coast[i,4]

  @inbounds v_res[i + 0*n_particles] = v_coast[i,1]
  @inbounds v_res[i + 1*n_particles] = v_coast[i,2]
  @inbounds v_res[i + 2*n_particles] = v_coast[i,3]
  @inbounds v_res[i + 3*n_particles] = v_coast[i,4]
  return nothing
end

@kernel function set_v_coast!(v_res, v_cache, @Const(v_constant), @Const(v_coast),
                              @Const(n_particles))
  i = @index(Global)
  _set_v_coast!(i, v_res, v_cache, v_constant, v_coast, n_particles)
end

@inline function _set_v_coast_final!(i, v0, v_coast)
  @inbounds v0[i,1] = v_coast[i,1]
  @inbounds v0[i,2] = v_coast[i,2]
  @inbounds v0[i,3] = v_coast[i,3]
  @inbounds v0[i,4] = v_coast[i,4]
  return nothing
end

@kernel function set_v_coast_final!(v0, v_coast)
  i = @index(Global)
  _set_v_coast_final!(i, v0, v_coast)
end

@inline function _sub_v!(i, v_res, v, n_particles, ::Val{coast}) where {coast}
  @inbounds v_res[i + 0*n_particles] -= v[i,1]
  @inbounds v_res[i + 1*n_particles] -= v[i,2]
  @inbounds v_res[i + 2*n_particles] -= v[i,3]
  @inbounds v_res[i + 3*n_particles] -= v[i,4]
  if !coast
    @inbounds v_res[i + 4*n_particles] -= v[i,5]
    @inbounds v_res[i + 5*n_particles] -= v[i,6]
  end
  return nothing
end

@kernel function sub_v!(v_res, v, n_particles, ::Val{coast}) where {coast}
  i = @index(Global)
  _sub_v!(i, v_res, v, n_particles, Val{coast}())
end

# On the CPU the kernels' bodies run in a loop over the particles (as BeamTracking's launch!
# does), not as KernelAbstractions kernels, which KernelAbstractions 0.10 compiles with POCL.
# When all arrays are contiguous and hold the same SIMD.jl scalar type, the loop takes 64 bytes
# of particles at a time as SIMD vectors (BeamTracking's lane width), the remainder one by one
struct _CPUKernel{F}
  f!::F
end

(k::_CPUKernel)(args...; ndrange) = _cpu_launch!(k.f!, ndrange, args...)

# (F and Vararg{Any,N}: Julia does not specialize on a function or on varargs that are only
# passed on to another call)
function _cpu_launch!(f!::F, ndrange, args::Vararg{Any,N}) where {F,N}
  T = eltype(first(args))
  if T <: SIMD.ScalarTypes && _simd_arrays(T, args...)
    W = 64 ÷ sizeof(T)
    lane = SIMD.VecRange{W}(0)
    N_SIMD = ndrange - rem(ndrange, W)
    for i in 1:W:N_SIMD
      f!(lane + i, args...)
    end
    for i in N_SIMD+1:ndrange
      f!(i, args...)
    end
  else
    for i in 1:ndrange
      f!(i, args...)
    end
  end
  return nothing
end

# Whether all arrays among args can be read and written as SIMD vectors of T
_simd_arrays(::Type{T}) where {T} = true
_simd_arrays(::Type{T}, a::AbstractArray, args...) where {T} =
  a isa SIMD.FastContiguousArray && eltype(a) === T && _simd_arrays(T, args...)
_simd_arrays(::Type{T}, a, args...) where {T} = _simd_arrays(T, args...)

# The kernels for the arrays' backend: KernelAbstractions kernels with use_KA, else CPU loops
_co_kernels(device, use_KA) = use_KA ?
  (set_v!(device), set_v_coast!(device), set_v_coast_final!(device), sub_v!(device)) :
  (_CPUKernel(_set_v!), _CPUKernel(_set_v_coast!), _CPUKernel(_set_v_coast_final!),
   _CPUKernel(_sub_v!))

# The residuals are called by DI and BatchSolve with contexts whose types inference may not keep:
# their bodies, compiled for the types at run time, are called through invokelatest, which
# inference does not follow (else code inferred for any type, invalidated when packages add
# methods, e.g. for GPU arrays, would be compiled). They return v_res, typed for DI
_co_res!(v_res, args...) = (Base.invokelatest(_co_res_body!, v_res, args...); v_res)
_co_res_coast!(v_res, args...) = (Base.invokelatest(_co_res_coast_body!, v_res, args...); v_res)

function _co_res_body!(
    v_res,
    v,
    bl::Beamline,
    set_kernel!,
    sub_kernel!,
    v_cache,
    rf_on,
    batch_start,
    ref,
  )
  n_particles = size(v, 1)
  @assert length(v_res) == n_particles*6 "Incorrect size for residual vector"
  b0 = _co_bunch(v_cache, ref)
  set_kernel!(v_res, v_cache, v, n_particles; ndrange=n_particles)
  KA.synchronize(KA.get_backend(v))
  track!(b0, bl; scalar_params=true, rf_on, batch_start, notify=false)
  sub_kernel!(v_res, v_cache, n_particles, Val{false}(); ndrange=n_particles)
  KA.synchronize(KA.get_backend(v))
  return v_res
end

function _co_res_coast_body!(
    v_res,
    v_coast,
    bl::Beamline,
    set_kernel!,
    sub_kernel!,
    v_cache,
    v_constant,
    rf_on,
    batch_start,
    ref,
  )
  n_particles = size(v_coast, 1)
  @assert length(v_res) == n_particles*4 "Incorrect size for residual vector"
  @assert n_particles == size(v_cache, 1) "Incorrect size for particle cache array given v_coast input"
  @assert n_particles == size(v_constant, 1) "Incorrect size for particle constant array given v_coast input"
  b0 = _co_bunch(v_cache, ref)
  set_kernel!(v_res, v_cache, v_constant, v_coast, n_particles; ndrange=n_particles)
  KA.synchronize(KA.get_backend(v_cache))
  track!(b0, bl; scalar_params=true, rf_on, batch_start, notify=false)
  sub_kernel!(v_res, v_cache, n_particles, Val{true}(); ndrange=n_particles)
  KA.synchronize(KA.get_backend(v_cache))
  return v_res
end

# The reference of the Bunch the residuals track (as track gives it): with a batched reference
# energy or batched element lengths a BatchParam reference energy and time (one per batch entry),
# else nothing: the Bunch takes the Beamline's reference
function _co_reference(bl)
  p = bl.p_over_q_ref
  p = p isa TimeDependentParam ? p(0) : p
  # (checking the lengths, 0.4 ms on ESR, is half the cost of summing them)
  p isa BatchParam || any(e -> e.L isa BatchParam, bl.line) || return nothing
  b = p isa BatchParam ? p.batch : bl.line[end].s_downstream.batch
  t = similar(b, length(b))
  fill!(t, 0) # (not a broadcast: the type of b is known only at run time, and fill! has so many
              # methods that inference does not infer them for it, unlike materialize!)
  return (p, BatchParam(t))
end
_co_bunch(v, ::Nothing) = Bunch(v)
_co_bunch(v, (p, t)) = Bunch(v; p_over_q_ref=p, t_ref=t)

coast_check(args...) = first(_coast_check(args...))

# Also the residual and its Jacobian at the zero orbit (Newton's first ones from a zero guess)
function _coast_check(bl, v0t=zeros(1,6), autodiff=AutoForwardDiff(), rf_on::Bool=true,
                      batch_start=1, tol=1e-14, ref=_co_reference(bl),
                      use_KA::Bool=!(KA.get_backend(v0t) isa KA.CPU))
  if isnothing(autodiff)
    autodiff=AutoForwardDiff()
  end
  v0 = similar(v0t, 1, 6)
  v0 .= 0
  v = zero(v0)
  v_cache = copy(v0)
  jac = similar(v0, 6, 6)
  set_kernel!, _, _, sub_kernel! = _co_kernels(KA.get_backend(v), use_KA)
  # (invokelatest: the kernels are known only at run time (use_KA), and with those of KA,
  # inference widens the types of the contexts; it does not follow invokelatest)
  Base.invokelatest(DI.value_and_jacobian!, _co_res!, v, jac, autodiff, v0, DI.Constant(bl),
                    DI.Constant(set_kernel!), DI.Constant(sub_kernel!), DI.Cache(v_cache),
                    DI.Constant(rf_on), DI.Constant(batch_start), DI.Constant(ref))
  t = convert(eltype(jac), tol) # (a Float64 constant does not compile on Metal)
  return all(x-> abs(x) < t, view(jac, 6, :)), v, jac
end

# v0 is the array of initial particles
# should be equal to number of batch parameters
# or if coasting, set equal to number of coasting 
# particles WITH delta set accordingly already
"""
    find_closed_orbit(bl::Beamline; v0=zeros(1, 6), kwargs...)

Finds the closed orbit of the beamline `bl` using the initial guess `v0`. Supports batched-
closed orbit finding including `BatchParam`s and/or different δ-dependent closed orbits in 
rings with coasting beam, simply by including more particles in the guess `v0`. 

A named tuple is returned containing the following fields:
- `v0`: The initial matrix `v0`, mutated to contain the result
- `coasting_beam`: `true` if coasting beam, `false` otherwise
- `sol`: Another named tuple containing Newton solver convergence information (see 
    `SciBmad.BatchSolve.newton`), including the Jacobian(s) for the particle(s) at the last 
    iteration.

This function is GPU-parallelizable by specifying `v0` as a `GPUArray` (e.g. `CuArray`), and 
will use CUBLAS's batched linear system solvers for the Newton solve.

## Keyword arguments
- `v0`: Matrix of size `(n_particles, 6)` as the initial guess. If `n_particles > 1`, batched 
    closed orbit finding will be used. **NOTE:** `v0` will be mutated in place with the result!
    Default is `zeros(1, 6)`.
- `reltol`: Relative convergence tolerance of the Newton solver, default is `1e-13`
- `abstol`: Absolute convergence tolerance of the residual norm, default is `1e-13`
- `maxiter`: Maximum iterations for the Newton root finder before failure, default is `100`
- `rf_on::Bool`: If `false`, then any `RFParams` in any `LatElement`s are ignored for the 
    entirety of the tracking. Default is `true`.
- `batch_start::Int`: Specifies the starting index for `BatchParam`s that particles in a 
    bunch will see. E.g., if `batch_start=3`, then particle 1 sees index 3 in all 
    `BatchParam`s, particle 2 sees index 4, etc. Indexing of `BatchParam`s will loop 
    around to the start if the particle index exceeds the length of the `BatchParams`. 
    Default is `1`. WARNING: setting this argument will caused unaligned memory access on 
    the GPU, which may reduce performance. In this case, consider `circshift`-ing all 
    `BatchParam`s instead.
- `autodiff`: Automatic-differentiation backend to use (e.g. `AutoForwardDiff()`, `AutoEnzyme()`, 
    `AutoGTPSA()`, etc.). Default is `AutoForwardDiff`. See `ADTypes.jl` for all supported backends.
- `warn`: If `true`, warnings about the result will be printed. Default is `true`
- `coast_tol`: Tolerance for the first-order delta dependences on each of the phase space variables below 
    which coasting beam is assumed. Default is `1e-14`.
- `coasting_beam`: Bool that can be optionally specified as `true` or `false` to bypass the coasting-
    beam check and save some computation time. (With the check and the default zero guess for one
    particle, its evaluation of the one-turn map is also the first step of the Newton solver.)
- `batch`: Optionally specify if batched-solution is used as `Val{true}()` or `Val{false}()` to improve 
    type-stability of this function.
- `prep`: A `DifferentiationInterface.JacobianPrep` object to use for the automatic-differentation backend.
    Default is `nothing` meaning to construct one automatically using the `autodiff` backend
- `use_KA::Bool`: If `true`, the particle coordinates are copied with `KernelAbstractions`
    kernels; else with loops over the particles (SIMD vectors where the arrays allow it), which
    work only on the CPU. Default is `true` for GPU arrays and `false` on the CPU.

## Examples
```julia
qf = Quadrupole(Kn1=0.36, L=0.5)
d = Drift(L=1.2)
qd = Quadrupole(Kn1=-0.36, L=0.5)
kick = HKicker(Kn0L=1e-5)

fodo = Beamline([qf, d, qd, d, kick], 
        species_ref=Species("electron"), E_ref=18e9) # some Beamline
co_sol = find_closed_orbit(fodo)

# To get delta-dependent closed orbits:
v0 = [0. 0. 0. 0. 0. 0.1e-2; # δ = 0.1e-2
      0. 0. 0. 0. 0. 0.2e-2] # δ = 0.2e-2

co_sol = find_closed_orbit(fodo, v0=v0)

# With BatchParams
kick.Kn0L = BatchParam([1e-5, 2e-5])
v0 = zeros(2, 6)
co_sol = find_closed_orbit(fodo, v0=v0)

# BatchParams + delta-dependent closed orbits:
v0 = [0. 0. 0. 0. 0. 0.1e-2; # δ = 0.1e-2
      0. 0. 0. 0. 0. 0.2e-2] # δ = 0.2e-2
co_sol = find_closed_orbit(fodo, v0=v0)
```
"""
function find_closed_orbit(
    bl::Beamline;

    # Newton kwargs:
    reltol=1e-13,
    abstol=1e-13, 
    maxiter=100, 
    autodiff=nothing,
    prep=nothing,

    # Closed orbit finder kwargs
    rf_on::Bool=true,
    batch_start::Int=1,
    v0=zeros(1,6), 
    coast_tol=1e-14,
    ref=_co_reference(bl), # (internal: computed once)
    coasting_beam=nothing,
    batch::Val{_batch} = Val{size(v0, 1) > 1}(), # You can avoid type instabiltiy by specifying this
    warn=true,
    use_KA::Bool=!(KA.get_backend(v0) isa KA.CPU),
  ) where {_batch}
  n_particles = size(v0, 1)
  device = KA.get_backend(v0)
  set_kernel!, set_coast_kernel!, set_coast_final_kernel!, sub_kernel! = _co_kernels(device, use_KA)
  v0_cache = similar(v0)
  
  if _batch
    batchdim = 1
  else
    batchdim = nothing
  end
  
  # (without autodiff, newton!'s default; prep and batchdim default to nothing there. Not by
  # filtering the nothings: the type of the keywords would then be known only at run time)
  newton_kwargs = isnothing(autodiff) ? (; reltol, abstol, maxiter, prep, batchdim) :
                                        (; reltol, abstol, maxiter, autodiff, prep, batchdim)

  # The coasting-beam check evaluates the residual and its Jacobian at the zero orbit: from a zero
  # guess for one particle, the first ones of the Newton solver (the transverse block for a
  # coasting beam), which then does not evaluate them again
  initial = nothing
  if isnothing(coasting_beam)
    coasting_beam, y0, jac0 = _coast_check(bl, v0, autodiff, rf_on, batch_start, coast_tol, ref,
                                           use_KA)
    if !_batch && all(iszero, v0)
      initial = coasting_beam ? (y0[:, 1:4], jac0[1:4, 1:4]) : (y0, jac0)
    end
  end
  # (a keyword NamedTuple for each case of initial: merged with a Union, its type is not inferred)
  newton_kwargs = isnothing(initial) ? (; initial=nothing, newton_kwargs...) :
                                       (; initial, newton_kwargs...)

  # (invokelatest: inference of newton! with DI and ForwardDiff widens the types of the contexts
  # (with a Cache), and it does not follow invokelatest; else code inferred for any type,
  # invalidated when packages add methods, e.g. for GPU arrays, would be compiled)
  if coasting_beam
    v = similar(v0, (n_particles, 4))
    v_coast = similar(v0, (n_particles, 4))
    v_coast .= view(v0, :, 1:4)
    sol = Base.invokelatest(newton!, _co_res_coast!, v, v_coast, DI.Constant(bl),
                            DI.Constant(set_coast_kernel!), DI.Constant(sub_kernel!),
                            DI.Cache(v0_cache), DI.Constant(v0), DI.Constant(rf_on),
                            DI.Constant(batch_start), DI.Constant(ref); newton_kwargs...)
    set_coast_final_kernel!(v0, v_coast; ndrange=n_particles)
    KA.synchronize(device)
  else
    v = similar(v0)
    sol = Base.invokelatest(newton!, _co_res!, v, v0, DI.Constant(bl), DI.Constant(set_kernel!),
                            DI.Constant(sub_kernel!), DI.Cache(v0_cache), DI.Constant(rf_on),
                            DI.Constant(batch_start), DI.Constant(ref); newton_kwargs...)
  end

  if warn
    bad = findall(!=(RETCODE_SUCCESS), sol.retcode) # (not a broadcast: sol is not inferred)
    if length(bad) > 0
      @warn "Closed orbit finder did not converge for particles $(bad)."
    end
  end

  return (; v0=v0, coasting_beam=coasting_beam, sol=sol)
end