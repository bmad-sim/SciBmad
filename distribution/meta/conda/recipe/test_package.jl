# Run by `rattler-build test` in an installed copy of the package, with the build's own payload
# moved away (Release.yml), so that a path of the build machine kept in the package fails here
# as it would on a user's machine: twiss, and a KernelAbstractions kernel on the CPU, which
# loads PoCL from the installed package (meta/patches/KernelAbstractions)
using SciBmad
fodo = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.0), Quadrupole(Kn1=-0.36, L=0.5),
                 Drift(L=1.0)]; species_ref=Species("electron"), E_ref=1e9)
println("twiss ok: q1 = ", twiss(fodo).q1)

using KernelAbstractions
@kernel function fill_index!(a)
  i = @index(Global)
  a[i] = i
end
a = zeros(4)
fill_index!(CPU())(a; ndrange=4)
KernelAbstractions.synchronize(CPU())
a == 1:4 || error("CPU kernel gave $a")
println("CPU kernel ok")
