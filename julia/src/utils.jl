grad(t::TI.AbstractTPS) = TI.gradient(t)[7:end]
grad(t::AmplitudeDependentValue) = grad(t.taylor_series)
jac(t::AbstractArray{<:TI.AbstractTPS}) = TI.jacobian(t)[:,7:end]
jac(t::Vector{AmplitudeDependentValue}) = jac(map(x->x.taylor_series, t))
val(t::Number) = scalar(t)
val(t::AbstractArray{<:Number}) = scalar.(t)