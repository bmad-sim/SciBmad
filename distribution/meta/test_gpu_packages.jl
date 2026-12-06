# The GPU packages must be addable to the SciBmad distribution: each resolves to a version that
# works with the bundled packages (pkg_bundled.jl), and the one of this platform loads without
# SciBmad being compiled again. Run with the distribution's Julia (its startup.jl loads
# pkg_bundled.jl), with USER_DATA a new directory:
#     bin/julia test_gpu_packages.jl
# or from Python (pyscibmad loads pkg_bundled.jl), sb.julia.seval('include(raw"...")').
# Release.yml runs it on the staged distribution, GPU.yml weekly on the published ones: a new
# release of a GPU package must not break an old distribution.

import Pkg

isdefined(Main, :BundledPackages) ||
    error("pkg_bundled.jl is not loaded: packages added to this Julia are not checked")

const PACKAGES = ["Metal", "CUDA", "AMDGPU", "oneAPI", "OpenCL"]
# The one that loads on this platform (GitHub's runners have no GPU but Apple's)
const LOAD = Sys.isapple() && Sys.ARCH === :aarch64 ? "Metal" :
             Sys.islinux() && Sys.ARCH === :x86_64 ? "CUDA" : nothing

compiled(name) = joinpath(first(DEPOT_PATH), "compiled",
                          "v$(VERSION.major).$(VERSION.minor)", name)
isdir(compiled("SciBmad")) && error("SciBmad is compiled in $(first(DEPOT_PATH)) already: " *
                                    "use a new USER_DATA")

for name in PACKAGES
    Pkg.activate(; temp = true)
    withenv("JULIA_PKG_PRECOMPILE_AUTO" => "0") do
        Pkg.add(name)
    end
    v = only(d.version for d in values(Pkg.dependencies()) if d.name == name)
    @info "$name $v works with the bundled packages"
end

if LOAD !== nothing
    Pkg.activate(; temp = true)
    Pkg.add(LOAD)
    @eval using SciBmad
    gpu = Base.require(Main, Symbol(LOAD))
    # (loaded in this block: its functions are newer than the block, hence invokelatest)
    functional = Base.invokelatest(gpu.functional)
    @info "$LOAD $(pkgversion(gpu)) loads" functional
    if LOAD == "Metal" && functional
        # (what failed with Metal 1.12.1 next to KernelAbstractions 0.9.48)
        @info "Metal.rand" Base.invokelatest(Array, Base.invokelatest(gpu.rand, Float32, 4))
    end
    isdir(compiled("SciBmad")) && error("Loading $LOAD compiled SciBmad again")
end
