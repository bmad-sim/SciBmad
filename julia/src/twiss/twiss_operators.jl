throwunreachable() = error("Unreachable error hit, please submit a minimal working example")

@inline _index(j, twi, cache, ::Val{as_tps}) where {as_tps} = twi.index[j]
@inline _name(j, twi, cache, ::Val{as_tps})  where {as_tps} = twi.name[j]
@inline _kind(j, twi, cache, ::Val{as_tps})  where {as_tps} = twi.kind[j]
@inline _s(j, twi, cache, ::Val{as_tps})     where {as_tps} = as_tps ? twi.s[j] : TI.scalar(twi.s[j]) # a TPS for parametric lengths

@inline _a(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.fac[j].a, NNF.VARS_CPARAM)
@inline _a(j, twi, cache, ::Val{true}) = twi.fac[j].a
@inline _a0(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.a0[j], NNF.VARS_CPARAM)
@inline _a0(j, twi, cache, ::Val{true}) = twi.a0[j]
@inline _a1(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.fac[j].a1, NNF.VARS_CPARAM)
@inline _a1(j, twi, cache, ::Val{true}) = twi.fac[j].a1
@inline _a2(j, twi, cache, ::Val{false}) = NNF.jacobian(twi.fac[j].a2, NNF.VARS_CPARAM)
@inline _a2(j, twi, cache, ::Val{true}) = twi.fac[j].a2
@inline _as(j, twi, cache, ::Val{false}) = TI.scalar.(twi.fac[j].as.q)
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
    return as_tps ? cache.tps[:gammac] : TI.scalar(cache.tps[:gammac])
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
    return as_tps ? gammac : TI.scalar(gammac)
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
  return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
  return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
    return as_tps ? betak : TI.scalar(betak)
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
    return as_tps ? alphak : TI.scalar(alphak)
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
  end

  if k == 5 && iscoasting(twi)
    as_tps || ndiffs(twi) > 6 || return TI.scalar(twi.a0[j].v[5])
    z = cache.tps[:z] = TI.par(_coasting_z(j, twi), zeros(Int, nvars(twi))) + twi.z_start
    return as_tps ? z : TI.scalar(z)
  end

  o = twi.a0[j].v[k]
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
    return as_tps ? vk : TI.scalar(vk)
  else
    cache.float[sym] = TI.scalar(o)
    return TI.scalar(o)
  end
end

# z of a coasting beam (without that given at the start) as a function of δ, the amplitudes and the parameters. factorise
# takes this dependence out of a, and returns it in the last phase (for canonise = 0 only the part linear in δ, as a
# number). What is left in a is that at the start, which has no meaning in the a of a ring, and what the row has more
function _coasting_z(j, twi)
  orbit(t) = TI.par(t, zeros(Int, nvars(twi)))
  z, z1 = orbit(twi.a0[j].v[5]), orbit(twi.a0[1].v[5])
  slip = twi.phi3_or_slip[j]
  TI.is_tps(slip) isa TI.IsTPS || (slip = slip*TI.mono(_tpsa(z), 6))
  return z - (z1 - TI.scalar(z1)) + slip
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
      return TI.scalar(phi)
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
    return TI.scalar(dampdec)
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
    return as_tps ? z_slip : TI.scalar(z_slip)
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
  return 1 + (iscoasting(twi) ? TI.scalar(pz) : pz)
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

# The slip Δz/β, with Δz the change of z from the start and β the velocity: a function of δ, the amplitudes and the
# parameters, as the phases
function _slip(j, twi, cache, ::Val{as_tps}) where {as_tps}
  if !iscoasting(twi)
    error("Cannot compute slip: with synchrotron motion z oscillates (`dslip` is an approximation of its derivative in δ)")
  end
  dz = _coasting_z(j, twi) - TI.scalar(twi.a0[1].v[5])
  tilde_m = 1/twi.beta_gamma_ref[j]
  rel_p = _slip_rel_p(j, twi, cache, dz)
  beta = rel_p/sqrt(rel_p*rel_p + tilde_m*tilde_m)
  slip = _cut_slip(dz / beta)
  return as_tps ? slip : TI.scalar(slip)
end

# Its derivative in δ
function _dslip(j, twi, cache, ::Val{as_tps}) where {as_tps}
  # convert z (bmad) to tau (mad)
  # Need to include parameter/delta dependence in Lorentz beta...
  beta_gamma_ref = twi.beta_gamma_ref[j]
  tilde_m = 1/beta_gamma_ref

  phi3 = _phi(j, twi, cache, Val{as_tps}(), 3)

  rel_p = _slip_rel_p(j, twi, cache, phi3)
  beta = rel_p/sqrt(rel_p*rel_p + tilde_m*tilde_m)

  if iscoasting(twi)
    if TI.is_tps(phi3) isa TI.IsTPS
      return TI.deriv(_slip(j, twi, cache, Val{true}()), 6)
    else # phi3 is the derivative of Δz, and that of 1/β is -tilde_m^2*beta/rel_p^3
      z0 = TI.scalar(twi.a0[j].v[5]) - TI.scalar(twi.a0[1].v[5])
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
    return as_tps ? slip : TI.scalar(slip)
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
  end

  if iscoasting(twi)
    if !haskey(cache.tps, osym)
      _orbit(j, twi, cache, Val{as_tps}(), k) # Force calculation of taylor series
    end
    # Get the delta-dependent part:
    dk = TI.deriv(cache.tps[osym], 6)
    cache.tps[sym] = dk
    return as_tps ? dk : TI.scalar(dk)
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
    return as_tps ? dk : TI.scalar(dk)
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
    return as_tps ? cache.tps[sym] : TI.scalar(cache.tps[sym])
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
    return as_tps ? zk : TI.scalar(zk)
  else
    throwunreachable()
  end
end

@inline _zx( j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 1)
@inline _zpx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 2)
@inline _zy( j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 3)
@inline _zpy(j, twi, cache, ::Val{as_tps}) where {as_tps} = _zeta(j, twi, cache, Val{as_tps}(), 4)

# The spin part of a at the row, as a function of the coordinates around the closed orbit: the quaternion that turns
# x̂, ŷ, ẑ to l, n, m, but for the spin phase, which is still in it (_canonise). So on the closed orbit it turns them to
# l0, n0, m0, transported by the spin from the start.
function _spin_frame(j, twi, cache)
  isnothing(twi.fac[j].a.q) && error("Unable to compute the spin directions: please set `spin=true`")
  if !haskey(cache.tps, :spin0)
    b = inv(twi.a0[j]) ∘ twi.fac[j].a
    q = one(b).q
    TI.compose!(q, b.q, inv(b).v)
    cache.tps[:spin0], cache.tps[:spin1], cache.tps[:spin2], cache.tps[:spin3] = q.q0, q.q1, q.q2, q.q3
  end
  return cache.tps[:spin0], cache.tps[:spin1], cache.tps[:spin2], cache.tps[:spin3]
end

# The component k of x̂ (axis 1), ŷ (2) or ẑ (3) turned by the quaternion
function _turned_axis((q0, q1, q2, q3), axis, k)
  axis == k && return axis == 1 ? 1 - 2*(q2*q2 + q3*q3) : axis == 2 ? 1 - 2*(q1*q1 + q3*q3) : 1 - 2*(q1*q1 + q2*q2)
  a, b = (q1, q2, q3)[axis], (q1, q2, q3)[k]
  c = (q1, q2, q3)[6-axis-k]
  return mod(k - axis, 3) == 1 ? 2*(a*b + q0*c) : 2*(a*b - q0*c)
end

function _nk(j, twi, cache, ::Val{as_tps}, k) where {as_tps}
  n = _turned_axis(_spin_frame(j, twi, cache), 2, k)
  return as_tps ? n : TI.scalar(n)
end

# l0, n0, m0: on the closed orbit (a function of δ and the parameters)
function _frame0(j, twi, cache, ::Val{as_tps}, axis, k) where {as_tps}
  u = _turned_axis(_spin_frame(j, twi, cache), axis, k)
  return as_tps ? _linear_coefficient(u, 0, nvars(twi)) : TI.scalar(u)
end
_n0k(j, twi, cache, vas_tps, k) = _frame0(j, twi, cache, vas_tps, 2, k)

# l and m: the spin phase ψ turned back. It is a function of the amplitudes (in phasors) at the start, as the phases. With
# damping those at the row are smaller (_r_row)
function _lm(j, twi, cache, ::Val{as_tps}, axis, k) where {as_tps}
  q = _spin_frame(j, twi, cache)
  l, m = _turned_axis(q, 1, k), _turned_axis(q, 3, k)
  if as_tps && !haskey(cache.tps, :cos_spin)
    b = inv(twi.a0[j]) ∘ twi.fac[j].a
    to_start = isnothing(twi.damp1) ? ci_map(b) : inv(_r_row(j, twi)) ∘ ci_map(b)
    psi = 2*pi*(real(_phispin(j, twi, cache, Val{true}()) ∘ to_start) ∘ inv(b))
    cache.tps[:cos_spin], cache.tps[:sin_spin] = cos(psi), sin(psi)
  end
  c, s = as_tps ? (cache.tps[:cos_spin], cache.tps[:sin_spin]) :
                  reverse(sincospi(2*_phispin(j, twi, cache, Val{false}())))
  l, m = as_tps ? (l, m) : (TI.scalar(l), TI.scalar(m))
  return axis == 1 ? c*l - s*m : s*l + c*m
end

# What the canonisation takes out from the start to the row (r of factorise, with synchrotron motion), in phasors: the
# phases and the damping, functions of the amplitudes at the start
function _r_row(j, twi)
  r = one(ci_map(twi.fac[j].a))
  for (k, (phi, damp)) in enumerate(((twi.phi1[j], twi.damp1[j]), (twi.phi2[j], twi.damp2[j]), (twi.phi3_or_slip[j], twi.damp3[j])))
    r.v[2k-1] *= exp(-damp - 2im*pi*phi)
    r.v[2k] *= exp(-damp + 2im*pi*phi)
  end
  return r
end

# The spin phase ψ: that of the keyword on the closed orbit, and the part of the spin tune with the amplitudes in
# proportion to s. (So l and m are periodic in all of phase space)
function _phispin(j, twi, cache, ::Val{as_tps}) where {as_tps}
  isnothing(twi.fac[j].a.q) && error("Unable to compute the spin phase: please set `spin=true`")
  isnothing(twi.r_and_tunes) && error("The spin directions l and m and `phispin` need a periodic table, as an open line ",
                                      "has no spin tune: use l0 and m0")
  tune = twi.r_and_tunes[2][end]
  C, s = twi.s[end] - twi.s[1], twi.s[j] - twi.s[1]
  fraction = TI.scalar(C) == 0 ? zero(C) : s/C # (a line without length: l0 and m0)
  if isnothing(twi.spin_phase)
    psi = tune*fraction
  else
    qspin = _linear_coefficient(tune, 0, nvars(twi))
    l0, n0, m0 = ntuple(axis -> SVector(ntuple(k -> _frame0(j, twi, cache, Val{true}(), axis, k), 3)), 3)
    psi = twi.spin_phase((; s, C, qspin, l0, n0, m0)) + (tune - qspin)*fraction
  end
  return as_tps ? psi : TI.scalar(psi)
end

# l and m are periodic if ψ changes by the spin tune from the start to the end, up to whole turns: every term of it, up
# to rounding errors (relative, as the terms grow with the order)
function _check_spin_phase(twi)
  psi1, psi2 = [_phispin(j, twi, (; tps=Dict{Symbol,Any}()), Val{true}()) for j in (1, length(twi.s))]
  tune = twi.r_and_tunes[2][end]
  d = psi2 - psi1 - tune
  d -= round(TI.scalar(d))
  TI.foreach_term(d) do mono, v
    scale = maximum(t -> abs(TI.getm(t, mono)), (psi1, psi2, tune))
    abs(v) <= 1e-8*max(scale, all(iszero, mono) ? 1 : 0) || error(LazyString("`spin_phase` must change by the spin tune ",
      "from the start to the end of the table, up to a whole number, also as a function of δ and the parameters: else l ",
      "and m are not periodic. The term ", Int.(mono), " (the powers of the differentials) changes by ",
      TI.getm(psi2, mono) - TI.getm(psi1, mono), ", that of the spin tune is ", TI.getm(tune, mono)))
  end
end

@inline _n0x(j, twi, cache, ::Val{as_tps}) where {as_tps} = _n0k(j, twi, cache, Val{as_tps}(), 1)
@inline _n0y(j, twi, cache, ::Val{as_tps}) where {as_tps} = _n0k(j, twi, cache, Val{as_tps}(), 2)
@inline _n0z(j, twi, cache, ::Val{as_tps}) where {as_tps} = _n0k(j, twi, cache, Val{as_tps}(), 3)

@inline _nx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _nk(j, twi, cache, Val{as_tps}(), 1)
@inline _ny(j, twi, cache, ::Val{as_tps}) where {as_tps} = _nk(j, twi, cache, Val{as_tps}(), 2)
@inline _nz(j, twi, cache, ::Val{as_tps}) where {as_tps} = _nk(j, twi, cache, Val{as_tps}(), 3)

@inline _lx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 1, 1)
@inline _ly(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 1, 2)
@inline _lz(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 1, 3)
@inline _mx(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 3, 1)
@inline _my(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 3, 2)
@inline _mz(j, twi, cache, ::Val{as_tps}) where {as_tps} = _lm(j, twi, cache, Val{as_tps}(), 3, 3)
@inline _l0x(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame0(j, twi, cache, Val{as_tps}(), 1, 1)
@inline _l0y(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame0(j, twi, cache, Val{as_tps}(), 1, 2)
@inline _l0z(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame0(j, twi, cache, Val{as_tps}(), 1, 3)
@inline _m0x(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame0(j, twi, cache, Val{as_tps}(), 3, 1)
@inline _m0y(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame0(j, twi, cache, Val{as_tps}(), 3, 2)
@inline _m0z(j, twi, cache, ::Val{as_tps}) where {as_tps} = _frame0(j, twi, cache, Val{as_tps}(), 3, 3)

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
  isnothing(r.q) || NNF.setquat!(r.q, q=I) # (h is orbital: all maps here have the spin part 1)
  cache.persistent_map[:r] = r
  r_lin = one(r)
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
  a2 = twi.fac[j].a2
  a1 = twi.fac[j].a1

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
  r = cache.persistent_map[:r]
  ri_lin = cache.persistent_map[:ri_lin]
  c = cache.persistent_cmap[:c]
  ci = cache.persistent_cmap[:ci] 
  if !isnothing(twi.damp1)
    # The one-turn map of the row, from that of the start. (Without damping both are functions of the same amplitudes and
    # commute)
    rj = real(c ∘ _r_row(j, twi) ∘ ci)
    isnothing(rj.q) || NNF.setquat!(rj.q, q=I)
    r = rj ∘ r ∘ inv(rj)
  end
  a2i = inv(a2)
  if !haskey(cache.map, :a1i)
    cache.map[:a1i] = inv(a1)
  end
  a1i = cache.map[:a1i]
  a1_lin = one(a1)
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
  a1_lin = one(a1)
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