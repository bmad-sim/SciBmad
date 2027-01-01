grad(t::TI.AbstractTPS) = TI.gradient(t)[7:end]
grad(t::AmplitudeDependentValue) = grad(t.taylor_series)
jac(t::AbstractArray{<:TI.AbstractTPS}) = TI.jacobian(t)[:,7:end]
jac(t::AbstractVector{<:AmplitudeDependentValue}) = jac(map(x->x.taylor_series, t))
val(t::Number) = TI.scalar(t)
val(t::AbstractArray{<:Number}) = TI.scalar.(t)