function _twiss_df(colnames, twi, include_start, include_end, ::Val{as_taylor_series}) where {as_taylor_series}
  cols, colunits = _twiss_map(colnames, twi)
  # A TPSA of the user can have some terms, but not all, of an order above v in the variables (e.g. x px without x²).
  # They are wrong, and not returned
  t = first(twi.a0[1].v)
  v = _order_of_vars(_tpsa(t), iscoasting(twi))
  n = iscoasting(twi) ? 4 : 6
  if v < TI.totalord(t) && any(TI.isvalidm(t, [(k == i)*v + (k == j) for k in 1:TI.ndiffs(t)]) for i in 1:n, j in 1:n)
    cols = [(args...) -> _cut_vars(col(args...), v, iscoasting(twi)) for col in cols]
  end
  ncols = length(cols)
  # (assigned once: captured in the comprehension below, a reassigned nrows would be boxed)
  nrows = length(twi.s) - !include_start - !include_end
  row1 = Vector{Any}(undef, ncols)

  map_cache = build_cache(typeof(twi.a0[1]))
  tps_cache = build_cache(typeof(first(twi.a0[1].v)))
  float_cache = build_cache(Float64)
  matrix_cache = build_cache(Matrix{Float64})
  vf_cache = build_cache(complex(typeof(zero(VectorField, twi.a0[1]))))

  persistent_matrix_cache = build_cache(Matrix{Float64})
  persistent_map_cache = build_cache(typeof(twi.a0[1]))
  persistent_cmap_cache = build_cache(complex(typeof(twi.a0[1])))

  cache = TwissCache(map_cache, tps_cache, float_cache, matrix_cache, vf_cache, persistent_matrix_cache, persistent_map_cache, persistent_cmap_cache)
  for i in 1:ncols
    col = cols[i]
    row1[i] = @noinline col(1, twi, cache, Val{as_taylor_series}())
  end
  
  # Now construct DataFrame
  df = DataFrame([Vector{typeof(row1[i])}(undef, nrows) for i in 1:ncols], colnames)::DataFrame

  # Add unit information (invokelatest: DataFrames' metadata functions infer for any table, and
  # inference does not follow it; else code invalidated when packages add methods is compiled)
  for i in 1:ncols
    Base.invokelatest(colmetadata!, df, colnames[i], "unit", colunits[i]; style=:note)
  end
  if include_start
    df[1,:] = row1
    shift = 0
  else
    shift = -1
  end

  # enter type sdf loop
  return _twiss_df_loop(df, cols, twi, cache, shift, Val{as_taylor_series}()), cache
end

# The rows in blocks, column by column: one dynamic call per column and block (per cell it is a
# slow lookup, as the columns are different functions). The caches hold the intermediate results
# of one row, shared by its columns: each row of a block has its own
function _twiss_df_loop(df, cols, twi, cache, shift, ::Val{as_taylor_series}) where {as_taylor_series}
  nrows, ncols = size(df)
  caches = [TwissCache(build_cache(valtype(cache.map)), build_cache(valtype(cache.tps)),
                       build_cache(valtype(cache.float)), build_cache(valtype(cache.matrix)),
                       build_cache(valtype(cache.vf)), cache.persistent_matrix,
                       cache.persistent_map, cache.persistent_cmap) for _ in 1:64]
  for block in Iterators.partition(2:(nrows-shift), length(caches))
    for c in caches
      empty!(c.map)
      empty!(c.tps)
      empty!(c.float)
      empty!(c.matrix)
      empty!(c.vf)
    end
    for col in 1:ncols
      _twiss_df_column!(df[!,col], cols[col], twi, caches, block, shift, Val{as_taylor_series}())
    end
  end
  return df
end

function _twiss_df_column!(v, col::F, twi, caches, block, shift,
                           ::Val{as_taylor_series}) where {F,as_taylor_series}
  for (k, row) in enumerate(block)
    v[row+shift] = @noinline col(row, twi, caches[k], Val{as_taylor_series}())
  end
  return v
end

