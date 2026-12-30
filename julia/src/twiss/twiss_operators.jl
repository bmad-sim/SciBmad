throwunreachable() = error("Unreachable error hit, please submit a minimal working example")

@inline _index(j, twi, cache, ::Val{as_tps}) where {as_tps} = twi.index[j]
@inline _name(j, twi, cache, ::Val{as_tps})  where {as_tps} = twi.name[j]
@inline _kind(j, twi, cache, ::Val{as_tps})  where {as_tps} = twi.kind[j]
@inline _s(j, twi, cache, ::Val{as_tps})     where {as_tps} = as_tps ? twi.s[j] : scalar(twi.s[j]) # a TPS for parametric lengths

@inline _a(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.fac[j].a, NNF.VARS_CPARAM)
@inline _a(j, twi, cache, ::Val{true}) = twi.fac[j].a
@inline _a0(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.a0[j], NNF.VARS_CPARAM)
@inline _a0(j, twi, cache, ::Val{true}) = twi.a0[j]
@inline _a1(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.fac[j].a1, NNF.VARS_CPARAM)
@inline _a1(j, twi, cache, ::Val{true}) = twi.fac[j].a1
@inline _a2(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.fac[j].a2, NNF.VARS_CPARAM)
@inline _a2(j, twi, cache, ::Val{true}) = twi.fac[j].a2
@inline _as(j, twi, cache, ::Val{false}) = scalar.(twi.fac[j].as.q)
@inline _as(j, twi, cache, ::Val{true}) = twi.fac[j].as

#NOTE: the H's and B's essentially define the structure of the lattice functions (LFs)
# i.e. if cache.matrix has the H matrix, then all downstream LFs can safely 
# assume that there is no parameter dependence.
# if map, then parameter dependence
# The H matrices are the first things that are computed. I assume it is safe 
# for other LFs to derive this information given which cache the H's appear in
function _Hk(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :H1
  elseif k == 2
    sym = :H2
  elseif k == 3
    sym = :H3
  else
    error("Index for de Moivre H matrix must be between 1 and 3")
  end

  if haskey(cache.matrix, sym)
    return cache.matrix[sym]
  elseif haskey(cache.map, sym)
    return as_tps ? cache.map[sym] : NNF.jacobian(cache.map[sym], NNF.HVARS)
  end
  
  mo = totalord(twi)
  nn = ndiffs(twi)
  coast = iscoasting(twi)

  if k == 3 && coast
    error("Unable to compute de Moivre matrix H3: beam is coasting")
  end

  if mo == 1 || (nn == 6 && !coast)
    if !haskey(cache.matrix, :a1_mat)
      a1_mat = NNF.jacobian(twi.fac[j].a1, NNF.HVARS)
      a1i_mat = NNF.matinv(a1_mat)
      cache.matrix[:a1_mat] = a1_mat
      cache.matrix[:a1i_mat] = a1i_mat
    else
      a1_mat = cache.matrix[:a1_mat]
      a1i_mat = cache.matrix[:a1i_mat]
    end
    Hk = view(a1_mat, :, (2*k-1):(2*k)) * view(a1i_mat,(2*k-1):(2*k), :)
    cache.matrix[sym] = Hk
    return Hk
  else
    if !haskey(cache.persistent_map, :tmp1)
      cache.persistent_map[:tmp1] = zero(twi.fac[j].a)
    end
    if !haskey(cache.map, :a1i)
      cache.map[:a1i] = inv(twi.fac[j].a1)
    end
    tmp1 = cache.persistent_map[:tmp1]
    NNF.clear!(tmp1)
    a1 = twi.fac[j].a1
    a1i = cache.map[:a1i]
    if k == 1
      ipsym = :ip1
    elseif k == 2
      ipsym = :ip2
    else
      ipsym = :ip3
    end
    if !haskey(cache.persistent_matrix, ipsym)
      cache.persistent_matrix[ipsym] = NNF.ip_mat(a1, k)
    end
    ipk = cache.persistent_matrix[ipsym]
    NNF.setray!(tmp1.v, v_matrix=ipk)
    Hk = a1∘tmp1∘a1i
    coast && TI.clear!(Hk.v[5]) # (not a matrix element, and not resolved)
    cache.map[sym] = Hk
    return as_tps ? Hk : NNF.jacobian(Hk, NNF.HVARS)
  end
end

@inline _H1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Hk(j, twi, cache, Val{as_tps}(), 1)
@inline _H2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Hk(j, twi, cache, Val{as_tps}(), 2)
@inline _H3(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Hk(j, twi, cache, Val{as_tps}(), 3)

function _Bk(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :B1
  elseif k == 2
    sym = :B2
  elseif k == 3
    sym = :B3
  else
    error("Index for de Moivre B matrix must be between 1 and 3")
  end

  if haskey(cache.matrix, sym)
    return cache.matrix[sym]
  elseif haskey(cache.map, sym)
    return as_tps ? cache.map[sym] : NNF.jacobian(cache.map[sym], NNF.HVARS)
  end
  
  mo = totalord(twi)
  nn = ndiffs(twi)
  coast = iscoasting(twi)
  nhv = nhvars(twi)

  if k == 3 && coast
    error("Unable to compute de Moivre matrix H3: beam is coasting")
  end

  if mo == 1 || (nn == 6 && !coast)
    if !haskey(cache.matrix, :a1_mat)
      a1_mat = NNF.jacobian(twi.fac[j].a1, NNF.HVARS)
      a1i_mat = NNF.matinv(a1_mat)
      cache.matrix[:a1_mat] = a1_mat
      cache.matrix[:a1i_mat] = a1i_mat
    else
      a1_mat = cache.matrix[:a1_mat]
      a1i_mat = cache.matrix[:a1i_mat]
    end
    a1_matk1 = view(a1_mat, :, (2*k-1))
    a1_matk2 = view(a1_mat, :, (2*k))
    a1i_matk1 = view(a1i_mat, (2*k-1), :)
    a1i_matk2 = view(a1i_mat, (2*k), :)
    Bk = a1_matk1*transpose(a1i_matk2) - a1_matk2*transpose(a1i_matk1) # a1 jp_k a1^-1
    cache.matrix[sym] = Bk
    return Bk
  else
    if !haskey(cache.persistent_map, :tmp1)
      cache.persistent_map[:tmp1] = zero(twi.fac[j].a)
    end
    if !haskey(cache.map, :a1i)
      cache.map[:a1i] = inv(twi.fac[j].a1)
    end
    tmp1 = cache.persistent_map[:tmp1]
    NNF.clear!(tmp1)
    a1 = twi.fac[j].a1
    a1i = cache.map[:a1i]
    if k == 1
      jpsym = :jp1
    elseif k == 2
      jpsym = :jp2
    else
      jpsym = :jp3
    end
    if !haskey(cache.persistent_matrix, jpsym)
      cache.persistent_matrix[jpsym] = NNF.jp_mat(a1, k)
    end
    jpk = cache.persistent_matrix[jpsym]
    NNF.setray!(tmp1.v, v_matrix=jpk)
    Bk = a1∘tmp1∘a1i
    coast && TI.clear!(Bk.v[5]) # (not a matrix element, and not resolved)
    cache.map[sym] = Bk
    return as_tps ? Bk : NNF.jacobian(Bk, NNF.HVARS)
  end
end

@inline _B1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Bk(j, twi, cache, Val{as_tps}(), 1)
@inline _B2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Bk(j, twi, cache, Val{as_tps}(), 2)
@inline _B3(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Bk(j, twi, cache, Val{as_tps}(), 3)

function _Ek(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :E1
    osym = :B1
  elseif k == 2
    sym = :E2
    osym = :B2
  elseif k == 3
    sym = :E3
    osym = :B3
  else
    error("Index for de Moivre E matrix must be between 1 and 3")
  end

  if haskey(cache.matrix, sym)
    return cache.matrix[sym]
  elseif haskey(cache.map, sym)
    return as_tps ? cache.map[sym] : NNF.jacobian(cache.map[sym], NNF.HVARS)
  elseif !haskey(cache.map, osym) && !haskey(cache.matrix, osym)
    _Bk(j, twi, cache, Val{as_tps}(), k)
  end

  coast = iscoasting(twi)

  if k == 3 && coast
    error("Unable to compute de Moivre matrix E3: beam is coasting")
  end

  if haskey(cache.matrix, osym)
    Bk = cache.matrix[osym]
    nhv = nhvars(twi)
    Ek = zeros(eltype(Bk), nhv, nhv)
    nd = div(nhv, 2)
    for l in 1:nd
      Ek[:,(2*l-1)] = view(Bk, :, (2*l))
      Ek[:,(2*l)] = -view(Bk, :, (2*l-1))
    end
    return Ek # No need to store in cache, not used anywhere
  elseif haskey(cache.map, osym)
    Bk = cache.map[osym]
    if !haskey(cache.persistent_map, :tmp1)
      cache.persistent_map[:tmp1] = zero(twi.fac[j].a)
    end
    tmp1 = cache.persistent_map[:tmp1]
    NNF.clear!(tmp1)
    if !haskey(cache.persistent_matrix, :nj)
      cache.persistent_matrix[:nj] = -NNF.j_mat(tmp1)
    end
    nj_mat = cache.persistent_matrix[:nj]
    NNF.setray!(tmp1.v, v_matrix=nj_mat)
    Ek = Bk ∘ tmp1
    return as_tps ? Ek : NNF.jacobian(Ek, NNF.HVARS)
  else
    throwunreachable()
  end
end

@inline _E1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Ek(j, twi, cache, Val{as_tps}(), 1)
@inline _E2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Ek(j, twi, cache, Val{as_tps}(), 2)
@inline _E3(j, twi, cache, ::Val{as_tps}) where {as_tps} = _Ek(j, twi, cache, Val{as_tps}(), 3)


function _gammac(j, twi, cache, ::Val{as_tps}) where {as_tps}
  if haskey(cache.float, :gammac)
    return cache.float[:gammac]
  elseif haskey(cache.tps, :gammac)
    return as_tps ? cache.tps[:gammac] : scalar(cache.tps[:gammac])
  elseif !haskey(cache.map, :H1) && !haskey(cache.matrix, :H1)
    _H1(j, twi, cache, Val{as_tps}())
  end

  if haskey(cache.matrix, :H1)
    gammac = sqrt(cache.matrix[:H1][1,1])
    cache.float[:gammac] = gammac
    return gammac
  elseif haskey(cache.map, :H1)
    H1 = cache.map[:H1]
    gammac = TI.cutdiff(sqrt(TI.divdiff(H1.v[1], 1)), 1)
    cache.tps[:gammac] = gammac
    return as_tps ? gammac : scalar(gammac)
  else
    throwunreachable()
  end
end

function _ckl(j, twi, cache, ::Val{as_tps}, kl) where {as_tps}
  if kl == 11
    sym = :c11
  elseif kl == 12
    sym = :c12
  elseif kl == 21
    sym = :c21
  elseif kl == 22
    sym = :c22
  else
    error("Coupling matrix index may only be 11, 12, 21, or 22")
  end

  if haskey(cache.float, sym)
    return cache.float[sym]
  elseif haskey(cache.tps, sym)
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  elseif !haskey(cache.float, :gammac) && !haskey(cache.tps, :gammac)
    _gammac(j, twi, cache, Val{as_tps}())
  end

  if haskey(cache.float, :gammac)
    gammac = cache.float[:gammac]
    H1 = cache.matrix[:H1]
    c11 = -H1[1,3]/gammac
    c12 = -H1[1,4]/gammac
    c21 = -H1[2,3]/gammac
    c22 = -H1[2,4]/gammac
    cache.float[:c11] = c11
    cache.float[:c21] = c21
    cache.float[:c12] = c12
    cache.float[:c22] = c22
    return cache.float[sym]
  elseif haskey(cache.tps, :gammac)
    gammac = cache.tps[:gammac]
    H1 = cache.map[:H1]
    # (gammac lacks the terms whose product with x is not in the TPSA, too)
    ckl(row, col) = TI.cutdiff(TI.cutdiff(-TI.divdiff(H1.v[row], col)/gammac, col), 1)
    c11 = ckl(1, 3)
    c12 = ckl(1, 4)
    c21 = ckl(2, 3)
    c22 = ckl(2, 4)
    cache.tps[:c11] = c11
    cache.tps[:c21] = c21
    cache.tps[:c12] = c12
    cache.tps[:c22] = c22
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  else
    throwunreachable()
  end
end

@inline _c11(j, twi, cache, ::Val{as_tps}) where {as_tps} = _ckl(j, twi, cache, Val{as_tps}(), 11)
@inline _c12(j, twi, cache, ::Val{as_tps}) where {as_tps} = _ckl(j, twi, cache, Val{as_tps}(), 12)
@inline _c21(j, twi, cache, ::Val{as_tps}) where {as_tps} = _ckl(j, twi, cache, Val{as_tps}(), 21)
@inline _c22(j, twi, cache, ::Val{as_tps}) where {as_tps} = _ckl(j, twi, cache, Val{as_tps}(), 22)

# The linear transfer matrix from the start of the table to row j: r_ik = ∂z_i/∂z_k of the
# coordinates at the start, around the orbit, from the map from the start around the fixed point
# at the start (twi.transfer). Like the orbit, a Taylor series in the parameters (and in δ of a
# coasting beam) if there are any, then around the fixed point for those parameters. For δ of a
# coasting beam (at fixed coordinates at the start): r_i6 = η_i - Σ_k r_ik η0_k, with η and η0
# the derivatives in δ of the fixed point at the row and at the start
const _R_SYMS = [Symbol("r", i, k) for i in 1:6, k in 1:6]
function _rik(j, twi, cache, ::Val{as_tps}, i, k) where {as_tps}
  sym = _R_SYMS[i, k]
  if haskey(cache.matrix, :rmat)
    return cache.matrix[:rmat][i, k]
  elseif haskey(cache.tps, sym)
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  end
  m = twi.transfer[j]
  if !iscoasting(twi) && ndiffs(twi) == 6
    R = NNF.jacobian(m, NNF.VARS)
    cache.matrix[:rmat] = R
    return R[i, k]
  end
  nv = nvars(twi)
  for p in 1:6, q in 1:nv
    cache.tps[_R_SYMS[p, q]] = _linear_coefficient(m.v[p], q, nv)
  end
  if nv < 6 # (δ of a coasting beam)
    # (at the start the map is the translation to the fixed point itself, as in transfer: a0 of a
    # coasting beam would also change z with x and px)
    eta0 = [TI.deriv(_linear_coefficient(twi.transfer[1].v[q], 0, nv), 6) for q in 1:nv]
    for p in 1:nv
      r = TI.deriv(_linear_coefficient(m.v[p], 0, nv), 6)
      for q in 1:nv
        r -= cache.tps[_R_SYMS[p, q]]*eta0[q]
      end
      cache.tps[_R_SYMS[p, 6]] = _cut_ri6(r, nv)
    end
    cache.tps[_R_SYMS[6, 6]] = one(m.v[6])
  end
  return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
end

# Without the terms that r_i6 lacks: r_iq is known where the product with the variable q is in the
# TPSA, the derivatives of the fixed point in δ where that with δ is
_cut_ri6(r, nv) = foldl(TI.cutdiff, 1:nv; init=TI.cutdiff(r, 6))

# The one-turn matrix at row j of a periodic table: M(s) = R(s) R(end) R(s)⁻¹ (R: the r columns,
# R(end) the one-turn matrix at the start). With parameters (or δ of a coasting beam) from the maps
# around the fixed point without it (no constant part: their linear parts compose exactly), and for
# δ, m_i6 = η_i - Σ_k m_ik η_k with η the derivative in δ of the fixed point at the row (plus that
# of the slip per turn in z)
const _M_SYMS = [Symbol("m", i, k) for i in 1:6, k in 1:6]
function _mik(j, twi, cache, ::Val{as_tps}, i, k) where {as_tps}
  isnothing(twi.r_and_tunes) && error("The one-turn matrix (m columns) needs a periodic table: ",
                                      "without `a_initial`")
  sym = _M_SYMS[i, k]
  if haskey(cache.matrix, :mmat)
    return cache.matrix[:mmat][i, k]
  elseif haskey(cache.tps, sym)
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  end
  m = twi.transfer[j]
  if !iscoasting(twi) && ndiffs(twi) == 6
    R = NNF.jacobian(m, NNF.VARS)
    M = R*NNF.jacobian(twi.transfer[end], NNF.VARS)*NNF.matinv(R)
    cache.matrix[:mmat] = M
    return M[i, k]
  end
  nv = nvars(twi)
  # (without the constant part: the rows of the variables only, as the δ row of a copy is that of
  # the map itself)
  center(t) = (c = copy(t); for p in 1:nv; c.v[p] -= _linear_coefficient(t.v[p], 0, nv); end; c)
  cj = center(m)
  mt = cj ∘ center(twi.transfer[end]) ∘ inv(cj)
  for p in 1:6, q in 1:nv
    cache.tps[_M_SYMS[p, q]] = _linear_coefficient(mt.v[p], q, nv)
  end
  if nv < 6 # (δ of a coasting beam)
    eta = [TI.deriv(_linear_coefficient(m.v[q], 0, nv), 6) for q in 1:nv]
    # (z of the fixed point is not periodic: after one turn it has slipped by the same amount at
    # every row, the change of z from the start to the end)
    slip = _linear_coefficient(twi.transfer[end].v[nv], 0, nv) -
           _linear_coefficient(twi.transfer[1].v[nv], 0, nv)
    for p in 1:nv
      r = p == nv ? eta[p] + TI.deriv(slip, 6) : eta[p]
      for q in 1:nv
        r -= cache.tps[_M_SYMS[p, q]]*eta[q]
      end
      cache.tps[_M_SYMS[p, 6]] = _cut_ri6(r, nv)
    end
    cache.tps[_M_SYMS[6, 6]] = one(m.v[6])
  end
  return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
end

# The coefficient of the variable k in t, to first order in the variables 1:nv, as a Taylor series
# in the rest (the parameters, and δ of a coasting beam); for k = 0 the part of t without them
function _linear_coefficient(t, k, nv)
  out = zero(t)
  ords = zeros(UInt8, TI.ndiffs(t))
  v = Ref{TI.numtype(typeof(t))}()
  idx = TI.cycle!(t, -1, mono=ords, val=v) # (-1: from the constant term)
  while idx > -1
    nvar = sum(Int, view(ords, 1:nv))
    if k == 0 ? nvar == 0 : (nvar == 1 && ords[k] == 1)
      k == 0 || (ords[k] = 0)
      TI.setm!(out, v[], ords)
    end
    idx = TI.cycle!(t, idx, mono=ords, val=v)
  end
  return out
end

function _Vi(j, twi, cache, ::Val{as_tps}) where {as_tps}
  if haskey(cache.matrix, :Vi)
    return cache.matrix[:Vi]
  elseif haskey(cache.map, :Vi)
    Vi = cache.map[:Vi]
    if as_tps
      return Vi
    else
      Vi_mat = zeros(eltype(Vi.v0), 4, 4) # always 4 x 4
      for m in 1:4
        for l in 1:4
          Vi_mat[l,m] = TI.geti(Vi.v[l], m)
        end
      end
      return Vi_mat
    end
  elseif !haskey(cache.float, :c11) && !haskey(cache.tps, :c11)
    _c11(j, twi, cache, Val{as_tps}()) # all coupling matrix components computed when this is executed
  end

  if haskey(cache.float, :c11)
    c11 = cache.float[:c11]
    c12 = cache.float[:c12]
    c21 = cache.float[:c21]
    c22 = cache.float[:c22]
    gammac = cache.float[:gammac]

    Vi = zeros(typeof(c11), 4, 4)
    for l in 1:4
      Vi[l,l] = gammac
    end
    Vi[1:2,3:4] .= -SA[c11 c12; c21 c22]  # C
    Vi[3:4,1:2] .= SA[c22 -c12; -c21 c11] # Ct
    cache.matrix[:Vi] = Vi
    return Vi
  elseif haskey(cache.tps, :c11)
    c11 = cache.tps[:c11]
    c12 = cache.tps[:c12]
    c21 = cache.tps[:c21]
    c22 = cache.tps[:c22]
    gammac = cache.tps[:gammac]

    Vi_mat = Matrix{typeof(c11)}(undef, 4, 4)
    for l in 1:4
      Vi_mat[l,l] = gammac
    end
    Vi_mat[1:2,3:4] .= -SA[c11 c12; c21 c22]  # C
    Vi_mat[3:4,1:2] .= SA[c22 -c12; -c21 c11] # Ct

    # Set rest of elements to zero
    Vi_mat[1,2] = zero(c11)
    Vi_mat[2,1] = zero(c11)
    Vi_mat[3,4] = zero(c11)
    Vi_mat[4,3] = zero(c11)

    Vi = zero(twi.fac[j].a)
    if iscoasting(twi)
      TI.seti!(Vi.v[6], 1, 6) # identity in delta if coasting 
    end
    for row in 1:4
      for col in 1:4
        TI.add!(Vi.v[row], Vi.v[row], TI.muldiff(Vi_mat[row,col], col))
      end
    end
    cache.map[:Vi] = Vi
    return as_tps ? Vi : Vi_mat
  else
    throwunreachable()
  end
end

function _N(j, twi, cache, ::Val{as_tps}) where {as_tps}
  if haskey(cache.matrix, :N)
    return cache.matrix[:N]
  elseif haskey(cache.map, :N)
    N = cache.map[:N]
    if as_tps
      return N
    else
      N_mat = zeros(eltype(N.v0), 4, 4) # always 4 x 4
      for m in 1:4
        for l in 1:4
          N_mat[l,m] = TI.geti(N.v[l], m)
        end
      end
      return N_mat
    end
  elseif !haskey(cache.matrix, :Vi) && !haskey(cache.map, :Vi)
    _Vi(j, twi, cache, Val{as_tps}()) # forces computation of Vi
  end

  if haskey(cache.matrix, :Vi)
    Vi = cache.matrix[:Vi]
    a1_mat = cache.matrix[:a1_mat]
    N = Vi * view(a1_mat, 1:4, 1:4)
    cache.matrix[:N] = N
    return N
  elseif haskey(cache.map, :Vi)
    N = cache.map[:Vi] ∘ twi.fac[j].a1 
    cache.map[:N] = N
    if as_tps
      return N
    else
      N_mat = zeros(eltype(N.v0), 4, 4) # always 4 x 4
      for m in 1:4
        for l in 1:4
          N_mat[l,m] = TI.geti(N.v[l], m)
        end
      end
      return N_mat
    end
  else
    throwunreachable()
  end
end

function _betak(j, twi::TwissInternal, cache::TwissCache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :beta1
  elseif k == 2
    sym = :beta2
  else
    error("Only 4D Teng-Edwards beta functions are currently supported. Use de Moivre instead")
  end

  if haskey(cache.float, sym) 
    return cache.float[sym]
  elseif haskey(cache.tps, sym)
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  elseif !haskey(cache.matrix, :N) && !haskey(cache.map, :N)
    _N(j, twi, cache, Val{as_tps}()) # Forces computation of N and storage in cache
  end

  # Now N will exist in one of the two:
  if haskey(cache.matrix, :N)
    N = cache.matrix[:N]
    betak = N[2*k-1,2*k-1]^2
    cache.float[sym] = betak
    return betak
  elseif haskey(cache.map, :N)
    N = cache.map[:N]
    betak = TI.cutdiff(TI.divdiff(N.v[2*k-1], 2*k-1)^2, 2*k-1)
    cache.tps[sym] = betak
    return as_tps ? betak : scalar(betak)
  else
    throwunreachable()
  end
end

@inline _beta1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _betak(j, twi, cache, Val{as_tps}(), 1)
@inline _beta2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _betak(j, twi, cache, Val{as_tps}(), 2)

function _alphak(j, twi::TwissInternal, cache::TwissCache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :alpha1
  elseif k == 2
    sym = :alpha2
  else
    error("Only 4D Teng-Edwards alpha functions are currently supported. Use de Moivre instead")
  end

  if haskey(cache.float, sym) 
    return cache.float[sym]
  elseif haskey(cache.tps, sym)
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  elseif !haskey(cache.matrix, :N) && !haskey(cache.map, :N)
    _N(j, twi, cache, Val{as_tps}()) # Forces computation of N and storage in cache
  end

  # Now N will exist in one of the two:
  if haskey(cache.matrix, :N)
    N = cache.matrix[:N]
    alphak = -N[2*k,2*k-1]*N[2*k-1,2*k-1]
    cache.float[sym] = alphak
    return alphak
  elseif haskey(cache.map, :N)
    N = cache.map[:N]
    alphak = -TI.cutdiff(TI.divdiff(N.v[2*k], 2*k-1)*TI.divdiff(N.v[2*k-1], 2*k-1), 2*k-1)
    cache.tps[sym] = alphak
    return as_tps ? alphak : scalar(alphak)
  else
    throwunreachable()
  end
end

@inline _alpha1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _alphak(j, twi, cache, Val{as_tps}(), 1)
@inline _alpha2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _alphak(j, twi, cache, Val{as_tps}(), 2)

# orbit, like the H matrix, also is a "fundamental" quantity where what is stored 
# in the cache defines certain features (delta-dependent/parameter dependent)
function _orbit(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :x
  elseif k == 2
    sym = :px
  elseif k == 3
    sym = :y
  elseif k == 4
    sym = :py
  elseif k == 5
    sym = :z
  elseif k == 6
    sym = :pz
  else
    error("Orbit index must be between 1 and 6")
  end

  if haskey(cache.float, sym)
    return cache.float[sym]
  elseif haskey(cache.tps, sym)
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  end

  o = twi.a0[j].v[k]
  if k == 5 && iscoasting(twi) && TI.is_tps(twi.phi3_or_slip[j]) isa TI.IsTPS
    # (in δ: that of the change of z, the canonised a has another one)
    dz = _linear_coefficient(twi.phi3_or_slip[j], 0, 5)
    o = _without_delta(o) + dz - _without_delta(dz)
    cache.tps[sym] = o
    return as_tps ? o : scalar(o)
  end
  if k == 6 && iscoasting(twi) && twi.delta0 != 0 # (δ is a parameter of the maps, without its value)
    o = o + twi.delta0
  end
  nn = ndiffs(twi)

  # Check what's going on with the orbit - should we store as TPS or float?
  if (iscoasting(twi) && k < 5) || nn > 6 # then cache as tps
    vk = zero(o)
    TI.copy_tps!(vk, o)
    if k < 6 || !iscoasting(twi)
      TI.seti!(vk, 0, k)
    end
    cache.tps[sym] = vk
    return as_tps ? vk : scalar(vk)
  else
    cache.float[sym] = scalar(o)
    return scalar(o)
  end
end

@inline _x( j, twi, cache, ::Val{as_tps}) where {as_tps}  = _orbit(j, twi, cache, Val{as_tps}(), 1)
@inline _px(j, twi, cache, ::Val{as_tps}) where {as_tps}  = _orbit(j, twi, cache, Val{as_tps}(), 2)
@inline _y( j, twi, cache, ::Val{as_tps}) where {as_tps}  = _orbit(j, twi, cache, Val{as_tps}(), 3)
@inline _py(j, twi, cache, ::Val{as_tps}) where {as_tps}  = _orbit(j, twi, cache, Val{as_tps}(), 4)
@inline _z( j, twi, cache, ::Val{as_tps}) where {as_tps}  = _orbit(j, twi, cache, Val{as_tps}(), 5)
@inline _pz(j, twi, cache, ::Val{as_tps}) where {as_tps}  = _orbit(j, twi, cache, Val{as_tps}(), 6)


# Inlined, unlike the other per-mode functions: it reads the field of twi named by k, whose type
# is concrete only where k is a constant (as _dampdec)
@inline function _phi(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :phi1
  elseif k == 2
    sym = :phi2
  elseif k == 3
    sym = :phi3_or_slip
  else
    error("Phase advance index must be between 1 and 3")
  end
  phi = getproperty(twi, sym)[j]

  # Note that if canonise=0, then slip will just be a scalar
  # else, slip will be a TPSA in delta/parameters, and the appropriate monomial (first order term)
  # must be extracted depending on what people want

  # If as_tps = true, then the only option is to return as a full TPS
  # if as_tps = false, then presumably no parameters, so people want 
  # linear slip in delta
  if as_tps
    return phi
  else
    if k == 3 && iscoasting(twi) && TI.is_tps(phi) isa TI.IsTPS
      return TI.geti(phi, 6)
    else
      return scalar(phi)
    end
  end
end

@inline _phi1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _phi(j, twi, cache, Val{as_tps}(), 1)
@inline _phi2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _phi(j, twi, cache, Val{as_tps}(), 2)
@inline function _phi3(j, twi, cache, ::Val{as_tps}) where {as_tps}
  if iscoasting(twi) 
    error("Cannot compute phi3: beam is coasting")
  end
  return _phi(j, twi, cache, Val{as_tps}(), 3)
end

@inline function _dampdec(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if isnothing(twi.damp1)
    return 0
  end
  
  if k == 1
    sym = :damp1
  elseif k == 2
    sym = :damp2
  elseif k == 3
    sym = :damp3
  else
    error("Damping decrement index must be between 1 and 3")
  end
  dampdec = getproperty(twi, sym)[j]

  if as_tps
    return dampdec
  else
    return scalar(dampdec)
  end
end

@inline _dampdec1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _dampdec(j, twi, cache, Val{as_tps}(), 1)
@inline _dampdec2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _dampdec(j, twi, cache, Val{as_tps}(), 2)
@inline _dampdec3(j, twi, cache, ::Val{as_tps}) where {as_tps} = _dampdec(j, twi, cache, Val{as_tps}(), 3)

function _z_slip(j, twi, cache, ::Val{as_tps}) where {as_tps}
  # Need to include parameter/delta dependence in Lorentz beta...
  if !haskey(cache.float, :pz) && !haskey(cache.tps, :pz)
    _pz(j, twi, cache, Val{true}()) # Force (potentially TPSA) calculation of z
  end

  if haskey(cache.tps, :pz)
    pz = cache.tps[:pz]
  elseif haskey(cache.float, :pz)
    pz = cache.float[:pz]
  else
    throwunreachable()
  end

  phi3 = _phi(j, twi, cache, Val{as_tps}(), 3)

  if iscoasting(twi)
    return phi3
  end 

  # Else use the approximation of Etienne
  # B3[5,6]*sin(phi[3]*2*pi)
  if !haskey(cache.matrix, :B3) && !haskey(cache.map, :B3)
    _B3(j, twi, cache, Val{as_tps}())
  end
  if haskey(cache.matrix, :B3) # Then no parameter dependence
    return cache.matrix[:B3][5,6]*sin(2*pi*phi3)
  elseif haskey(cache.map, :B3) # Parameter dependence
    B3 = cache.map[:B3]
    z_slip = TI.cutdiff(TI.divdiff(B3.v[5], 6)*sin(2*pi*_phi(j, twi, cache, Val{true}(), 3)), 6)
    return as_tps ? z_slip : scalar(z_slip)
  else
    throwunreachable()
  end
end

# 1 + pz of the orbit, for the change of z in a turn phi3 (= _phi(j, twi, cache, Val{as_tps}(), 3)).
# For a coasting beam phi3 is either the whole change as a Taylor series in δ, then so is pz (the
# cached pz column is only the value of δ), or the change per δ, then pz is its value on the orbit
# (with parameters, the cached pz column is a Taylor series that also contains δ)
function _slip_rel_p(j, twi, cache, phi3)
  if iscoasting(twi) && TI.is_tps(phi3) isa TI.IsTPS
    return 1 + twi.delta0 + twi.a0[j].v[6]
  end
  if !haskey(cache.float, :pz) && !haskey(cache.tps, :pz)
    _pz(j, twi, cache, Val{true}()) # Force (potentially TPSA) calculation of pz
  end
  if haskey(cache.tps, :pz)
    pz = cache.tps[:pz]
  elseif haskey(cache.float, :pz)
    pz = cache.float[:pz]
  else
    throwunreachable()
  end
  return 1 + (iscoasting(twi) ? scalar(pz) : pz)
end

# The change of z in a turn is from the path length and from the velocity: -L(δ) + L0*β(δ)/β0.
# Returns the velocity part over L0: β(δ)/β0 - 1 if _z_slip is the whole change (coasting, Taylor
# series in δ), else its derivative in δ (_z_slip is then the change per δ), 1/γ0² on the 
# reference orbit
function _velocity_slip(j, twi, cache, ::Val{as_tps}) where {as_tps}
  tilde_m = 1/twi.beta_gamma_ref[j]
  beta_0 = 1/sqrt(1 + tilde_m*tilde_m)
  phi3 = _phi(j, twi, cache, Val{as_tps}(), 3)
  rel_p = _slip_rel_p(j, twi, cache, phi3)
  if iscoasting(twi) && TI.is_tps(phi3) isa TI.IsTPS
    return rel_p/sqrt(rel_p*rel_p + tilde_m*tilde_m)/beta_0 - 1
  else
    return tilde_m*tilde_m/sqrt(rel_p*rel_p + tilde_m*tilde_m)^3/beta_0
  end
end

# The change of z of the orbit itself from the start
_z_orbit(j, twi) = scalar(twi.a0[j].v[5]) - scalar(twi.a0[1].v[5])

# The change of z from the start of a coasting beam (averaged over the phases of the oscillations): of
# the orbit, and as a function of δ and of the amplitudes
function _zadv(j, twi, cache, ::Val{as_tps}) where {as_tps}
  iscoasting(twi) || error("The change of z, `zadv`, is defined without synchrotron motion only: ",
                           "with it, `phi3` is the phase advance")
  z = twi.phi3_or_slip[j]
  # (a number is the derivative in δ)
  return TI.is_tps(z) isa TI.IsTPS && as_tps ? _z_orbit(j, twi) + z : _z_orbit(j, twi)
end

# The derivative of the change of z (or for name = "slip" of the slip) in the amplitude Jₖ, as a
# function of δ and of the amplitudes, from the phase φₖ (see _z_advance): with lower truncation orders
# than the term of Jₖ itself. (_term_reduced: the rest of a derivative (name, delta, J1, J2, J3))
function _dadvance(name, j, twi, cache, k)
  t = 2*pi*TI.deriv(k == 1 ? twi.phi1[j] : twi.phi2[j], 6)
  if name == "slip"
    rel_p = 1 + twi.delta0 + twi.a0[j].v[6]
    tilde_m = 1/twi.beta_gamma_ref[j]
    t = TI.deriv(t*sqrt(rel_p*rel_p + tilde_m*tilde_m)/rel_p, 6)
  end
  return t
end
function _term_reduced(name, delta, J1, J2, J3)
  name in ("slip", "zadv") && J1 + J2 > 0 || return nothing
  quantity = name == "slip" ? :ddphase : :dphase
  return J1 > 0 ? (quantity, 1, (delta, J1 - 1, J2, J3)) : (quantity, 2, (delta, J1, J2 - 1, J3))
end

# The slip: the derivative in δ of the change of z/β, a function of δ (and the amplitudes) as a
# Taylor series. (_phi with k = 3 is the whole change of z: its part that depends on the amplitudes
# but not on δ is not in the slip)
function _slip(j, twi, cache, ::Val{as_tps}) where {as_tps}
  # convert z (bmad) to tau (mad)
  # Need to include parameter/delta dependence in Lorentz beta...
  beta_gamma_ref = twi.beta_gamma_ref[j]
  tilde_m = 1/beta_gamma_ref

  phi3 = _phi(j, twi, cache, Val{as_tps}(), 3)

  rel_p = _slip_rel_p(j, twi, cache, phi3)
  beta = rel_p/sqrt(rel_p*rel_p + tilde_m*tilde_m)

  if iscoasting(twi)
    z0 = _z_orbit(j, twi) # (which phi3 does not have)
    if TI.is_tps(phi3) isa TI.IsTPS
      return _resolved(TI.deriv((z0 + phi3) / beta, 6), true, :slip)
    else # phi3 is the derivative of the change of z
      return phi3 / beta - z0*tilde_m*tilde_m*beta/rel_p^3
    end
  end 

  # Else use the approximation of Etienne
  # B3[5,6]*sin(phi[3]*2*pi)
  if !haskey(cache.matrix, :B3) && !haskey(cache.map, :B3)
    _B3(j, twi, cache, Val{as_tps}())
  end
  if haskey(cache.matrix, :B3) # Then no parameter dependence
    return cache.matrix[:B3][5,6]*sin(2*pi*phi3) / beta
  elseif haskey(cache.map, :B3) # Parameter dependence
    B3 = cache.map[:B3]
    slip = TI.cutdiff(TI.divdiff(B3.v[5], 6)*sin(2*pi*_phi(j, twi, cache, Val{true}(), 3)) / beta, 6)
    return as_tps ? slip : scalar(slip)
  else
    throwunreachable()
  end
end

function _linear_dispersion(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :dx
    osym = :x
  elseif k == 2
    sym = :dpx
    osym = :px
  elseif k == 3
    sym = :dy
    osym = :y
  elseif k == 4
    sym = :dpy
    osym = :py
  else
    error("Linear dispersion index must be between 1 and 4")
  end

  if haskey(cache.matrix, :H3) # Then no parameter dependence + not coasting
    return cache.matrix[:H3][k,6]
  elseif haskey(cache.tps, sym) # Potential parameter dependence and/or coasting
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  end

  if iscoasting(twi)
    if !haskey(cache.tps, osym)
      _orbit(j, twi, cache, Val{as_tps}(), k) # Force calculation of taylor series
    end
    # Get the delta-dependent part:
    dk = TI.deriv(cache.tps[osym], 6)
    cache.tps[sym] = dk
    return as_tps ? dk : scalar(dk)
  end
  
  # Approximation described by Etienne
  if !haskey(cache.matrix, :H3) && !haskey(cache.map, :H3)
    _H3(j, twi, cache, Val{as_tps}())
  end
  if haskey(cache.matrix, :H3) # Then no parameter dependence, don't store in cache
    return cache.matrix[:H3][k,6]
  elseif haskey(cache.map, :H3) # Parameter dependence, store in cache.tps
    H3 = cache.map[:H3]
    dk = TI.divdiff(H3.v[k], 6)
    cache.tps[sym] = dk
    return as_tps ? dk : scalar(dk)
  else
    throwunreachable()
  end
end

@inline _dx( j, twi, cache, ::Val{as_tps}) where {as_tps} = _linear_dispersion(j, twi, cache, Val{as_tps}(), 1)
@inline _dpx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _linear_dispersion(j, twi, cache, Val{as_tps}(), 2)
@inline _dy( j, twi, cache, ::Val{as_tps}) where {as_tps} = _linear_dispersion(j, twi, cache, Val{as_tps}(), 3)
@inline _dpy(j, twi, cache, ::Val{as_tps}) where {as_tps} = _linear_dispersion(j, twi, cache, Val{as_tps}(), 4)

function _zeta(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    sym = :zx
  elseif k == 2
    sym = :zpx
  elseif k == 3
    sym = :zy
  elseif k == 4
    sym = :zpy
  else
    error("zeta (AKA crab dispersion) index must be between 1 and 4")
  end

  if iscoasting(twi)
    error("Unable to compute zeta (AKA crab dispersion) in ring with coasting beam")
  end

  if haskey(cache.matrix, :H3) # no parameter dependence
    return cache.matrix[:H3][k,5]
  elseif haskey(cache.tps, sym)
    return as_tps ? cache.tps[sym] : scalar(cache.tps[sym])
  end

  # Approximation described by Etienne
  if !haskey(cache.matrix, :H3) && !haskey(cache.map, :H3)
    _H3(j, twi, cache, Val{as_tps}())
  end
  if haskey(cache.matrix, :H3) # Then no parameter dependence, don't store in cache
    return cache.matrix[:H3][k,5]
  elseif haskey(cache.map, :H3) # Parameter dependence, store in cache.tps
    H3 = cache.map[:H3]
    zk = TI.divdiff(H3.v[k], 5)
    cache.tps[sym] = zk
    return as_tps ? zk : scalar(zk)
  else
    throwunreachable()
  end
end

@inline _zx( j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 1)
@inline _zpx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 2)
@inline _zy( j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 3)
@inline _zpy(j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 4)

# The invariant frame field l, n, m (the invariant spin field and two directions orthogonal to it,
# all periodic): x̂, ŷ and ẑ rotated by the canonised spin part of a, around the orbit (as a Taylor
# series, for the δ and the parameters of the series): with b = inv(a0) ∘ a, the quaternion b.q as a
# function of the coordinates, b.q ∘ inv(b). (Not from the column as: its terms are around the orbit
# at δ = 0, and shifting them to the one at δ needs terms beyond the truncation.)
const _FRAME_SYMS = ((:lx, :ly, :lz), (:nx, :ny, :nz), (:mx, :my, :mz))
function _frame(j, twi, cache, ::Val{as_tps}, axis, k) where {as_tps}
  if isnothing(twi.fac[j].a.q)
    error("Unable to compute the invariant spin field n and the spin directions l and m: please ",
          "set `spin=true`")
  end

  sym = _FRAME_SYMS[axis][k]
  if !haskey(cache.tps, sym)
    q0, q1, q2, q3 = NNF._as(inv(twi.a0[j]) ∘ twi.fac[j].a).q
    cache.tps[:lx] = 1 - 2*(q2*q2 + q3*q3)
    cache.tps[:ly] = 2*(q1*q2 + q0*q3)
    cache.tps[:lz] = 2*(q1*q3 - q0*q2)
    cache.tps[:nx] = 2*(q1*q2 - q0*q3)
    cache.tps[:ny] = 1 - 2*(q1*q1 + q3*q3)
    cache.tps[:nz] = 2*(q2*q3 + q0*q1)
    cache.tps[:mx] = 2*(q1*q3 + q0*q2)
    cache.tps[:my] = 2*(q2*q3 - q0*q1)
    cache.tps[:mz] = 1 - 2*(q1*q1 + q2*q2)
  end

  as_tps || return scalar(cache.tps[sym])
  # (l and m are canonised for all δ from the total order 2, see _col_orders: not resolved below)
  return axis == 2 || !iscoasting(twi) || TI.totalord(cache.tps[sym]) > 1 ? cache.tps[sym] :
         cache.tps[sym]*0 + scalar(cache.tps[sym])
end

# On the closed orbit (a function of δ and the parameters)
function _n0k(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  n = _frame(j, twi, cache, Val{as_tps}(), 2, k)
  return as_tps ? _linear_coefficient(n, 0, nvars(twi)) : n
end

# l and m: the frame rotated around n, so that l0 and m0 are at the spin phase ψ = phispin from them (they are at
# ν = nuspin from the frame). ν - ψ is a function of δ and the amplitudes, so that the spin tune with respect to l
# and m is still one of these alone
function _lm(j, twi, cache, ::Val{as_tps}, axis, k) where {as_tps}
  l = _frame(j, twi, cache, Val{as_tps}(), 1, k)
  m = _frame(j, twi, cache, Val{as_tps}(), 3, k)
  _check_periodic_spin(twi)
  if as_tps && !haskey(cache.tps, :cturn)
    turn = 2*pi*(twi.nuspin[j] - twi.phispin[j])
    if TI.is_tps(turn) isa TI.IsTPS # (in the phasors: as a function of the coordinates around the orbit)
      b = inv(twi.a0[j]) ∘ twi.fac[j].a
      turn = real(turn ∘ ci_map(b)) ∘ inv(b)
    end
    cache.tps[:cturn] = TI.like(cos(turn), l)
    cache.tps[:sturn] = TI.like(sin(turn), l)
  end
  c, s = as_tps ? (cache.tps[:cturn], cache.tps[:sturn]) :
                  reverse(sincospi(2*(scalar(twi.nuspin[j]) - scalar(twi.phispin[j]))))
  return axis == 1 ? c*l + s*m : c*m - s*l
end
_check_periodic_spin(twi) = isnothing(twi.r_and_tunes) &&
  error("The spin directions l and m and `phispin` need a periodic table (an open line has no spin tune): use l0 and m0")

# l0 and m0 on the closed orbit: the frame at the start of the table, transported by the spin (not
# periodic). The frame at the row, rotated around n0 by ν from the start:
# l0 = cos(2πν) l + sin(2πν) m, m0 = -sin(2πν) l + cos(2πν) m
function _lm0(j, twi, cache, ::Val{as_tps}, axis, k) where {as_tps}
  l = _frame(j, twi, cache, Val{as_tps}(), 1, k)
  m = _frame(j, twi, cache, Val{as_tps}(), 3, k)
  phi = 2*pi*(as_tps ? twi.nuspin[j] : scalar(twi.nuspin[j]))
  if as_tps
    nv = nvars(twi)
    l, m = _linear_coefficient(l, 0, nv), _linear_coefficient(m, 0, nv)
    TI.is_tps(phi) isa TI.IsTPS && (phi = _linear_coefficient(phi, 0, nv))
  end
  return axis == 1 ? cos(phi)*l + sin(phi)*m : cos(phi)*m - sin(phi)*l
end

@inline function _phispin(j, twi, cache, ::Val{as_tps}) where {as_tps}
  isnothing(twi.phispin) && error("Unable to compute the spin phase: please set `spin=true`")
  _check_periodic_spin(twi)
  return as_tps ? twi.phispin[j] : scalar(twi.phispin[j])
end

@inline _n0x(j, twi, cache, ::Val{as_tps}) where {as_tps} = _n0k(j, twi, cache, Val{as_tps}(), 1)
@inline _n0y(j, twi, cache, ::Val{as_tps}) where {as_tps} = _n0k(j, twi, cache, Val{as_tps}(), 2)
@inline _n0z(j, twi, cache, ::Val{as_tps}) where {as_tps} = _n0k(j, twi, cache, Val{as_tps}(), 3)

@inline _lx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 1, 1)
@inline _nx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame(j, twi, cache, Val{as_tps}(), 2, 1)
@inline _mx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 3, 1)
@inline _l0x(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm0(j, twi, cache, Val{as_tps}(), 1, 1)
@inline _m0x(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm0(j, twi, cache, Val{as_tps}(), 3, 1)
@inline _ly(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 1, 2)
@inline _ny(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame(j, twi, cache, Val{as_tps}(), 2, 2)
@inline _my(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 3, 2)
@inline _l0y(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm0(j, twi, cache, Val{as_tps}(), 1, 2)
@inline _m0y(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm0(j, twi, cache, Val{as_tps}(), 3, 2)
@inline _lz(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 1, 3)
@inline _nz(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame(j, twi, cache, Val{as_tps}(), 2, 3)
@inline _mz(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 3, 3)
@inline _l0z(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm0(j, twi, cache, Val{as_tps}(), 1, 3)
@inline _m0z(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm0(j, twi, cache, Val{as_tps}(), 3, 3)

# Without the terms that the Montague functions lack: β and α are known where the product with the
# variable 2k-1 is in the TPSA, their derivatives in δ where that with δ and the variable 2k-1 is
_cut_w(w, k) = TI.divdiff(TI.cutdiff(TI.muldiff(w, 6), 2*k-1), 6)

function _wk(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    bet = _beta1
    al = _alpha1
  elseif k == 2
    bet  = _beta2
    al = _alpha2
  else
    error("Montague function index must be between 1 and 2")
  end
  betak = bet(j, twi, cache, Val{as_tps}())
  dbetak = _chrom_derivative(bet, 1, j, twi, cache, Val{as_tps}())
  alphak = al(j, twi, cache, Val{as_tps}())
  dalphak = _chrom_derivative(al, 1, j, twi, cache, Val{as_tps}())
  wkb = dbetak/betak
  wka = dalphak - alphak*wkb
  wk = sqrt(wka^2 + wkb^2)
  if as_tps
    return _cut_w(wk, k)
  else
    return wk
  end
end

function _wka(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    bet = _beta1
    al = _alpha1
  elseif k == 2
    bet  = _beta2
    al = _alpha2
  else
    error("Montague function index must be between 1 and 2")
  end
  betak = bet(j, twi, cache, Val{as_tps}())
  dbetak = _chrom_derivative(bet, 1, j, twi, cache, Val{as_tps}())
  alphak = al(j, twi, cache, Val{as_tps}())
  dalphak = _chrom_derivative(al, 1, j, twi, cache, Val{as_tps}())
  wka = dalphak - alphak/betak*dbetak
  if as_tps
    return _cut_w(wka, k)
  else
    return wka
  end
end

function _wkb(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  if k == 1
    bet = _beta1
  elseif k == 2
    bet  = _beta2
  else
    error("Montague function index must be between 1 and 2")
  end
  betak = bet(j, twi, cache, Val{as_tps}())
  dbetak = _chrom_derivative(bet, 1, j, twi, cache, Val{as_tps}())
  wkb = dbetak/betak
  if as_tps
    return _cut_w(wkb, k)
  else
    return wkb
  end
end

@inline _w1(j, twi, cache, ::Val{as_tps}) where {as_tps} = _wk(j, twi, cache, Val{as_tps}(), 1)
@inline _w2(j, twi, cache, ::Val{as_tps}) where {as_tps} = _wk(j, twi, cache, Val{as_tps}(), 2)
@inline _w1a(j, twi, cache, ::Val{as_tps}) where {as_tps} = _wka(j, twi, cache, Val{as_tps}(), 1)
@inline _w2a(j, twi, cache, ::Val{as_tps}) where {as_tps} = _wka(j, twi, cache, Val{as_tps}(), 2)
@inline _w1b(j, twi, cache, ::Val{as_tps}) where {as_tps} = _wkb(j, twi, cache, Val{as_tps}(), 1)
@inline _w2b(j, twi, cache, ::Val{as_tps}) where {as_tps} = _wkb(j, twi, cache, Val{as_tps}(), 2)

# The orbital part of a map (h does not depend on the spin)
_orbital(m) = isnothing(m.q) ? m : DAMap(v0=m.v0, v=m.v, nv=NNF.nvars(m), np=NNF.nparams(m), s=m.s)

function _make_ri_lin!(twi, cache)
  nhv = nhvars(twi)
  nv = nvars(twi)
  nn = ndiffs(twi)
  ords = zeros(UInt8, nn)

  if isnothing(twi.r_and_tunes)
    error("Open lattice nonlinear effective Hamiltonian polynomial `h` calculation not implemented yet")
  end
  if !haskey(cache.persistent_cmap, :c)
    cache.persistent_cmap[:c] = c_map(twi.fac[1].a)
  end
  if !haskey(cache.persistent_cmap, :ci)
    cache.persistent_cmap[:ci] = ci_map(twi.fac[1].a)
  end
  c = cache.persistent_cmap[:c]
  ci = cache.persistent_cmap[:ci] 
  rc = twi.r_and_tunes[1]
  r = real(c ∘ rc ∘ ci)
  cache.persistent_map[:r] = r
  r_lin = zero(r)
  isnothing(r_lin.q) || NNF.setquat!(r_lin.q, q=I) # (0 has no inverse)
  tmp = zero(r.v[1])

   # Gets the linear part but retains nonlinear parameter dependence
  v = Ref{TI.numtype(eltype(r.v))}() # monomial value 
  for k in 1:nhv
    TI.clear!(tmp)
    ords .= 0
    idx = TI.cycle!(r.v[k], 0, mono=ords, val=v)
    while idx > -1
      if sum(view(ords, 1:nhv)) == 1
        TI.setm!(tmp, v[], ords)
      end
      idx = TI.cycle!(r.v[k], idx, mono=ords, val=v)
    end
    TI.copy_tps!(r_lin.v[k], tmp)
  end

  # for the coasting part need to do quadratic orbital part:
  if iscoasting(twi)
    TI.clear!(tmp)
    ords .= 0
    nt = nv
    idx = TI.cycle!(r.v[nt], 0, mono=ords, val=v)
    while idx > -1
      if sum(view(ords, 1:nhv)) <= 2
        TI.setm!(tmp, v[], ords)
      end
      idx = TI.cycle!(r.v[nt], idx, mono=ords, val=v)
    end
    TI.seti!(tmp, 1, nt)
    TI.copy_tps!(r_lin.v[nt], tmp)
  end

  ri_lin = inv(r_lin)
  cache.persistent_map[:ri_lin] = ri_lin
  return ri_lin
end

function _make_h!(j, twi, cache)
  # exphc = ri_lin ∘ a1i_lin ∘ a1 ∘ a2 ∘ r ∘ a2i ∘ a1i ∘ a1_lin
  # note performance could definitely be improved here...
  if isnothing(twi.r_and_tunes)
    error("Open lattice nonlinear effective Hamiltonian polynomial `h` calculation not implemented yet")
  end

  # Take log of (in curly Dragt notation): inv(A2) R A2 inv(R_linear)
  a2 = _orbital(twi.fac[j].a2)
  a1 = _orbital(twi.fac[j].a1)

  # R_linear needs to have nonlinear parameter dependence, so do that with r
  if !haskey(cache.persistent_map, :ri_lin)
    _make_ri_lin!(twi, cache)
  end
  if !haskey(cache.persistent_cmap, :c)
    cache.persistent_cmap[:c] = c_map(twi.fac[j].a)
  end
  if !haskey(cache.persistent_cmap, :ci)
    cache.persistent_cmap[:ci] = ci_map(twi.fac[j].a)
  end
  r = _orbital(cache.persistent_map[:r])
  ri_lin = _orbital(cache.persistent_map[:ri_lin])
  c = _orbital(cache.persistent_cmap[:c])
  ci = _orbital(cache.persistent_cmap[:ci])
  a2i = inv(a2)
  if !haskey(cache.map, :a1i)
    cache.map[:a1i] = inv(twi.fac[j].a1)
  end
  a1i = _orbital(cache.map[:a1i])
  if !haskey(cache.persistent_map, :tmp1)
    cache.persistent_map[:tmp1] = zero(twi.fac[j].a)
  end
  a1_lin = _orbital(cache.persistent_map[:tmp1])
  NNF.clear!(a1_lin)
  NNF.setray!(a1_lin.v, v_matrix=I) 
  NNF.setray!(a1_lin.v, v_matrix=NNF.jacobian(a1, NNF.HVARS))
  if ndiffs(twi) > 6
    # With GTPSA parameters the Courant-Snyder map depends on them (not on δ): h as a Taylor
    # series in a parameter is then the series of h computed at changed values of the parameter
    # (with the map fixed at the values of the expansion point it would be another quantity)
    nhv = nhvars(twi)
    ords = zeros(UInt8, ndiffs(twi))
    v = Ref{TI.numtype(eltype(a1.v))}()
    for k in 1:nhv
      TI.clear!(a1_lin.v[k])
      idx = TI.cycle!(a1.v[k], 0, mono=ords, val=v)
      while idx > -1
        if sum(view(ords, 1:nhv)) == 1 && all(==(0), view(ords, nhv+1:6))
          TI.setm!(a1_lin.v[k], v[], ords)
        end
        idx = TI.cycle!(a1.v[k], idx, mono=ords, val=v)
      end
    end
    half = a1 ∘ a2 ∘ r ∘ a2i ∘ a1i ∘ a1_lin
    exphc = ci ∘ ri_lin ∘ inv(a1_lin) ∘ half ∘ c
    cache.vf[:h] = log(exphc)
    return
  end
  
  half = a1 ∘ a2 ∘ r ∘ a2i ∘ a1i ∘ a1_lin
  NNF.clear!(a1_lin)
  NNF.setray!(a1_lin.v, v_matrix=I) 
  NNF.setray!(a1_lin.v, v_matrix=NNF.matinv(NNF.jacobian(a1, NNF.HVARS)))

  exphc = ci ∘ ri_lin ∘ a1_lin ∘ half ∘ c  
  cache.vf[:h] = log(exphc)
end

function _h(j, twi, cache, ::Val{true}, mono)
  nn = ndiffs(twi)
  nhv = nhvars(twi)
  ords = zeros(UInt8, nn)

  if !haskey(cache.vf, :h)
    _make_h!(j, twi, cache)
  end

  hvf = cache.vf[:h]
  hk = zero(first(hvf.v))

  # problem is that to get dh2000 = h200001,
  # includes monomial h.vf[5][[2,0,0,0,0,0]]

  # for TPSA we should do extra iteration assuming that there is a delta dependence IF COASTING
  v = Ref{TI.numtype(eltype(hvf.v))}() # monomial value 
  fac = 1 / sum(mono)
  for k in 1:nhv
    sgn = isodd(k) ? +1 : -1
    if mono[k + sgn] != 0
      mono[k + sgn] -= 1
      s = sgn*im
      idx = TI.cycle!(hvf.v[k], 0, mono=ords, val=v)
      while idx > 0
        if view(ords, 1:length(mono)) == mono
          view(ords, 1:length(mono)) .= 0
          TI.setm!(hk, TI.getm(hk, ords) + s * v[] * fac, ords)
        end
        idx = TI.cycle!(hvf.v[k], idx, mono=ords, val=v)
      end
      mono[k + sgn] += 1
    end
    # Note that for coasting case, the monomial is h[a,b,c,d,0,dord]
    # the one added to it is h.v[5][[a,b,c,d,0,dord-1]]
    # and the time part is always 0 so no v[6]. 
  end

  return hk
end

function _h(j, twi, cache, ::Val{false}, mono)
  if !haskey(cache.vf, :h)
    _make_h!(j, twi, cache)
  end
  
  nhv = nhvars(twi)

  hvf = cache.vf[:h]
  hk = zero(ComplexF64)
  fac = 1 / sum(mono)
  for k in 1:nhv
    sgn = isodd(k) ? +1 : -1
    if mono[k + sgn] != 0
      mono[k + sgn] -= 1
      s = sgn*im
      hk += s * TI.getm(hvf.v[k], mono) * fac
      mono[k + sgn] += 1
    end
  end

  return hk
end