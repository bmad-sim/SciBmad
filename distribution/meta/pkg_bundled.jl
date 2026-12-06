# Packages the user adds must work with the bundled ones. Installed next to startup.jl
# (etc/julia), which includes it; pyscibmad includes it too, because Julia started from
# Python (juliacall) does not run startup.jl.
#
# The bundled packages are stdlibs here, and Pkg may upgrade "upgradable" stdlibs from
# the registry: a package added by the user could then replace one (e.g. LLVM.jl for
# Metal), and SciBmad would be compiled again. The list is emptied whenever Pkg is loaded,
# without loading Pkg.
#
# Pkg also ignores the compat of registered packages on stdlibs that are not upgradable
# (Resolve's graph drops an entry the stdlib's version does not satisfy), so Metal 1.12.1,
# which needs KernelAbstractions 0.10, was installed next to the bundled 0.9.48 and failed
# to load. Pkg keeps those entries for the UUIDs in UPGRADABLE_STDLIBS_UUIDS, which it fills
# from the emptied list of names: putting the stdlibs' UUIDs there makes an added package
# use the bundled versions or fail to resolve, while they stay stdlibs. Adding a package
# without a version then finds its newest version that works with the bundled ones.
module BundledPackages

function pin(id::Base.PkgId)
    id.name == "Pkg" || return
    Types = Base.loaded_modules[id].Types
    if isdefined(Types, :FORMER_STDLIBS)
        empty!(Types.FORMER_STDLIBS)
    elseif isdefined(Types, :UPGRADABLE_STDLIBS)
        empty!(Types.UPGRADABLE_STDLIBS)
    else
        @warn "Failed to clear upgradable stdlib list: neither FORMER_STDLIBS nor UPGRADABLE_STDLIBS found in Pkg.Types (Julia $VERSION)"
    end
    if isdefined(Types, :UPGRADABLE_STDLIBS_UUIDS)
        for (uuid, info) in Types.stdlib_infos()
            info.version === nothing || push!(Types.UPGRADABLE_STDLIBS_UUIDS, uuid)
        end
    else
        @warn "Compat on bundled packages is not enforced: UPGRADABLE_STDLIBS_UUIDS not found in Pkg.Types (Julia $VERSION)"
    end
    # Resolver errors then often come from a bundled version: say so, and which ones.
    Resolve = Base.loaded_modules[id].Resolve
    @eval function Base.showerror(io::IO, e::$Resolve.ResolverError)
        print(io, e.msg)
        e.ex === nothing || (print(io, "\n"); showerror(io, e.ex))
        note(io, e.msg, $Types)
    end
end

# The bundled packages in a resolver message: the one it is about (the first named), if that
# is bundled, else all it names (the log names every package of the conflict's chain).
function note(io::IO, msg::AbstractString, Types::Module)
    infos = Types.stdlib_infos()
    function version(name, uuid8)
        for (uuid, info) in infos
            if info.version !== nothing && info.name == name && startswith(string(uuid), uuid8)
                return "$name $(info.version)"
            end
        end
        return nothing
    end
    named = [version(m[1], m[2]) for m in eachmatch(r"(\w+) \[([0-9a-f]{8})\]", msg)]
    bundled = isempty(named) || isnothing(named[1]) ? filter(!isnothing, named) : named[1:1]
    isempty(bundled) && return
    print(io, "\n\nThe packages that come with the SciBmad distribution have fixed versions; ",
          "involved here: ", join(unique(bundled), ", "), ". Adding a package without a ",
          "version installs its newest version that works with them; if that fails too, ",
          "no version does, and a newer SciBmad distribution may have what it needs.")
end

push!(Base.package_callbacks, pin)
foreach(pin, collect(keys(Base.loaded_modules)))

end
