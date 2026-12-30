module SciBmad
using PrecompileTools: @setup_workload, @compile_workload
using Reexport

# (No @recompile_invalidations around them: what the workload uses of the code their loading
# invalidates is compiled by the workload anyway, and recompiling all of it made precompiling 8 s
# longer and the image 16 MB larger, without faster first calls; measured on Julia 1.13, Dec 2026)
using BatchSolve: Constant, Cache, ConstantOrCache, AutoBatch, 
  newton, newton!, brent, brent!, RETCODE_SUCCESS, RETCODE_FAILURE, 
  RETCODE_MAXITER, newton, newton!, BatchSolve
using KernelAbstractions: KernelAbstractions as KA
using KernelAbstractions: @index, @kernel, @Const
using NonlinearNormalForm: NonlinearNormalForm as NNF
using TPSAInterface: TPSAInterface as TI, @FastTPSA
using DifferentiationInterface: DifferentiationInterface as DI
using Statistics: Statistics, mean
using Random: Random, AbstractRNG
using SIMD: SIMD
using LinearAlgebra,
      DataFrames,
      OrderedCollections,
      StaticArrays,
      ForwardDiff,
      DelimitedFiles,
      PrettyTables,
      BeamTracking
using BeamTracking: track!
@reexport using ADTypes      
@reexport using Beamlines
@reexport using NonlinearNormalForm
@reexport using GTPSA
@reexport using AtomicAndPhysicalConstants
@reexport using FundamentalFrequencies

const BTBL = Base.get_extension(BeamTracking, :BeamTrackingBeamlinesExt)

export  twiss, 
        find_closed_orbit,
        dynamic_aperture,
        DynamicAperture,
        batch_dynamic_aperture,
        track,
        track_spin,
        track_spin!,
        TrackResult,
        TrackConfig,
        TrackColumn,
        Twiss,
        TwissSummary,
        TwissColumn,
        getterm,
        AmplitudeDependentValue,
        grad,
        val,
        jac,
        phase_trombone!,
        lz_twiss,
        lz_dynamic_aperture,
        lazy_twiss,
        lazy_dynamic_aperture,
        Knob,
        @knob,
        Target,
        OptimizeResult,
        optimize!,
        GN,
        LM,
        CMAES,
        pareto_front,
        undo!,
        value,
        setknobs!,
        lazy,
        mean,
        BeamTracking,
        Bunch,
        ParticleView, 
        Time, 
        TimeDependentParam, 
        BatchParam,
        TrackPoint,
        transforms_out!,
        transforms_in!
        
include("closed_orbit.jl")
include("locations.jl")
include("track.jl")
include("adv.jl")
include("twiss/twiss_types.jl")
include("twiss/twiss_operators.jl")
include("twiss/twiss_df.jl")
include("twiss/twiss.jl")
include("twiss/twiss_map.jl")
include("dynamic_aperture.jl")
include("experimental/Experimental.jl")
include("utils.jl")
include("trombone.jl")
include("match/expressions.jl")
include("match/engine.jl")
include("match/match.jl")
include("match/da_source.jl")
include("match/cmaes.jl")

# Only precompile when not processing code coverage, and not during General registry
# AutoMerge checks (the workload exceeds the memory of the AutoMerge CI runners).
if Base.JLOptions().code_coverage == 0 && get(ENV, "JULIA_REGISTRYCI_AUTOMERGE", "false") != "true"
@setup_workload begin
  
  @compile_workload begin   
    # We want to compile drift-kick-drift, matrix-kick-matrix
    # and solenoid kick for different numbers of multipoles
    # and bend-kick, for each kind of element
    qf = Quadrupole(Kn1=0.36, L=0.25); # Matrix kick, upright, 1 multipole
    qf1 = Quadrupole(Kn1=0.36, Kn20=1e-3, L=0.25) # Matrix kick, upright, 2 multipoles
    sf = Sextupole(Kn2=0.1, L=0.2);   # Drift kick, 1 multipole
    d1 = Drift(L=0.3, Kn3=1e-4, Kn4=1e-5); # Drift kick, 2 multipoles
    d2 = Drift(L=0.3, Ksol=1e-6, tracking_method=SolenoidKick()); # Solenoid kick, 1 multipole
    b1  = SBend(L=6.0/2, angle=pi/132/2); # Bend
    b2  = SBend(L=6.0/2, angle=pi/132/2, e1=1e-5, e2=1e-4); # Bend
    # (MatrixKick tracks an upright quadrupole, also a defocusing one, plane by plane, and one with
    # a skew component, from a skew strength or a tilt, with the coupled solution)
    qd1 = Quadrupole(Kn1=-0.36, tilt1=1e-3, L=0.25); # matrix kick, coupled, 1 multipole
    qd = Quadrupole(Kn1=-0.36, Ks1=1e-4, Ks20=1e-3, L=0.25); # matrix kick, coupled, 2 multipoles
    sd = Sextupole(Kn2=-0.1, Ksol=1e-6, L=0.2, tracking_method=SolenoidKick()); # solenoid-kick, 2 multipoles
    kicker = Sextupole(Kn0=1e-5, L=0.01)
    rf = RFCavity(L=1e-2, voltage=1e6, rf_frequency=1e6, zero_phase=PhaseRef.AboveTransition);
    thin = Multipole(Kn1L=1e-9); # Thin quad
    d3 = Drift(L=0.3);
    p = Patch(dx=1e-9, dy_rot=-1e-9, dz_rot=1e-9)
    marker = Marker(); # nothing
    qt = Quadrupole(Kn1=0.01, L=0.25, tilt=0.1) # misaligned (tilted) element
    q0 = Quadrupole(L=0.25) # element without strength
    fodo_line = [qf, qf1, sf, d1, b1, b2, d2, qd1, qd, sd, d1, b1, b2, d2, rf, thin, marker, d3, kicker, p, qt, q0];
    fodo = Beamline(fodo_line, species_ref=Species("electron"), E_ref=18e9);
    # track
    res = track(fodo, v0=rand(4, 6) .* 1e-5)
    res = track(fodo, v0=rand(4, 6) .* 1e-5, spin=true)
    # track of a given Bunch (as in twiss and dynamic_aperture), locations and a start element
    b = Bunch(rand(4, 6) .* 1e-5; species=fodo.species_ref, p_over_q_ref=fodo.p_over_q_ref)
    res = track(fodo, bunch=b, at=[])
    res = track(fodo, v0=rand(4, 6) .* 1e-5, at=[qf, (1.0, 2.0)], start=qd, n_turns=2)
    redirect_stdout(devnull) do # dynamic_aperture prints its progress
      dynamic_aperture(fodo; n_r=3, n_theta=3, deltas=[0.0], max_sig_x=1, max_sig_y=1, emit_1=1e-9, emit_2=1e-9, n_turns=1)
      # with delta-dependent orbits (coasting rings): the closed orbits track with track! of a Bunch
      dynamic_aperture(fodo; n_r=3, n_theta=3, deltas=[0.0, 1e-3], max_sig_x=1, max_sig_y=1, emit_1=1e-9, emit_2=1e-9, n_turns=1, delta_dependent_orbits=true)
    end
    # Elements with apertures (e.g. most elements of the RCS)
    fodo_ap = Beamline([deepcopy_no_beamline(ele) for ele in fodo_line]; species_ref=Species("electron"), E_ref=18e9)
    for ele in fodo_ap.line
      if ele.L > 0
        ele.x1_limit = -0.1; ele.x2_limit = 0.1; ele.y1_limit = -0.1; ele.y2_limit = 0.1
      end
    end
    res = track(fodo_ap, v0=rand(4, 6) .* 1e-5)
    tw = twiss(fodo_ap)
    # Radiation damping (electron rings)
    fodo_rad = Beamline([deepcopy_no_beamline(ele) for ele in fodo_line]; species_ref=Species("electron"), E_ref=18e9)
    for ele in fodo_rad.line
      ele.rad_damping = true
    end
    res = track(fodo_rad, v0=rand(4, 6) .* 1e-5)
    tw = twiss(fodo_rad)
    # twiss
    # first order and second order
    tw = twiss(fodo)
    # the table as shown at the REPL, into a buffer (compiled for buffers: as in PySciBmad's repr,
    # notebooks and the docs; devnull would compile code for devnull only)
    show(IOContext(IOBuffer(), :limit => true), MIME"text/plain"(), tw)
    tw = twiss(fodo, rf_on=false)
    tw = twiss(fodo, order=2)
    tw = twiss(fodo, order=2, rf_on=false)
    tw = twiss(fodo, chrom=1, rf_on=false)
    tw = twiss(fodo, spin=true)
    tw = twiss(fodo, rf_on=false, spin=true)
    tw = twiss(fodo, order=2, spin=true)
    tw = twiss(fodo, order=2, rf_on=false, spin=true)
    tw = twiss(fodo, chrom=1, rf_on=false, spin=true)

    # Parametric normal form example
    @elements begin
      qf = Quadrupole(Kn1=DefExpr(c -> c.kqf), L=0.5)
      sf = Sextupole(Kn2=DefExpr(c-> c.ksf), L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/132)
      qd = Quadrupole(Kn1=DefExpr(c -> c.kqd), L=0.5)
      sd = Sextupole(Kn2=DefExpr(c -> c.ksd), L=0.2)
    end

    fodo = Beamline([qf, sf, b, d, qd, sd, b, d], 
            species_ref=Species("electron"), pc_ref=18e9)

    fodo.context.kqf = 0.36
    fodo.context.kqd = -0.36
    fodo.context.ksf = 1.2
    fodo.context.ksd = -1.2
    dnf = Descriptor(6, 2; np=2, to=2, no=[1, 1, 1, 1, 1, 1, 1, 1])
    dk = prms(dnf)
    fodo.context.kqf += dk[1]
    fodo.context.kqd += dk[2]
    tw = twiss(fodo, tpsa=dnf)

    grad(tw.q1) # [dq1/dkqf, dq1/dkqd]
    grad(tw.q2) # [dq2/dkqf, dq2/dkqd]
    grad(tw.beta1[1]) # [dbeta1/dkf, dbeta1/dkd]
    grad(tw.beta2[1]) # [dbeta2/dkf, dbeta2/dkd]

    scalarize!(fodo)
    dnf2 = Descriptor(6, 3; np=2, to=3, no=[1, 1, 1, 1, 1, 2, 1, 1])
    dk = prms(dnf2)
    fodo.context.ksf += dk[1]
    fodo.context.ksd += dk[2]

    tw = twiss(fodo, tpsa=dnf2)
    chromx = getterm(tw.q1, delta=1, as_taylor_series=true)
    chromy = getterm(tw.q2, delta=1, as_taylor_series=true)

    scalarize!(fodo)

    dnf3 = Descriptor(6, 3; np=1, to=3, no=[2, 2, 2, 2, 2, 2, 1])
    dk = prms(dnf3)
    fodo.context.ksf += dk[1]

    tw = twiss(fodo, tpsa=dnf3, cols=["dh2000"])
    grad(tw.dh2000[1])

    # Matching: tunes and a beta function with the quadrupoles, chromaticities with the sextupoles
    scalarize!(fodo)
    t0 = twiss(fodo, at=[])
    tw = lz_twiss(fodo)
    optimize!(vary=[@knob(fodo.context.kqf), @knob(fodo.context.kqd)],
              targets=[tw.q1 == t0.q1 + 0.01, tw.q2 == t0.q2 - 0.01, tw.beta1[qd] <= 100])
    r = optimize!(vary=[@knob(fodo.context.ksf), @knob(fodo.context.ksd)],
                  targets=[tw.dq1 == 1, tw.dq2 == 1])
    # (as with many knobs: from one tracking without them)
    _VARIATION[] = 0.0
    value_and_jacobian([tw.dq1, tw.w1a[qd], real(tw.h3000[qd])], [@knob(fodo.context.ksf), @knob(fodo.context.ksd)])
    _VARIATION[] = 1.0
    value(tw.beta1[qd]^2 - 5*mean(tw.alpha1[[b], :]))
    # CMA-ES with a linear target (repaired) and a constraint
    kf = fodo.context.kqf
    kk = @knob(fodo.context.kqf, lower=0.9*kf, upper=1.1*kf)
    optimize!(vary=[kk], targets=[kk <= 1.05*kf, tw.q1 <= t0.q1 + 0.02], minimize=tw.beta1[qd],
              solver=CMAES(rng=Random.Xoshiro(0), lambda=4), maxiter=2)

    # As at the REPL: the lattice, its elements and the results shown (into a buffer, as the
    # table above), properties set and read by name, the beamline indexed, and the macros'
    # expansion code
    io = IOContext(IOBuffer(), :limit => true)
    for x in (twiss(fodo), tw, fodo, fodo.line[1], collect(fodo.line), r, res) # (tw: lz_twiss)
      show(io, MIME"text/plain"(), x)
      precompile(show, (IOContext{Base.TTY}, MIME"text/plain", typeof(x))) # (the REPL's)
    end
    ele = Quadrupole(Kn1=0.36, L=0.5)
    for (k, v) in Pair{Symbol,Any}[:L => 0.25, :Kn1 => 0.3 + dk[1], :Kn1 => 0.3, :n_steps => 2,
                                   :tilt1 => 1e-3]
      setproperty!(ele, k, v)
    end
    fodo[qf]; fodo[[d]]; fodo[1]; fodo[x -> x.kind == "Quadrupole"]; fodo["Quadrupole::*"]
    fodo[r"q.*"]
    precompile(Beamlines._macro_elements, (Expr,))
    precompile(TI.var"@FastTPSA", (LineNumberNode, Module, Expr))
    naff(cis.(2pi*0.3125 .* (0:64)') .* [1.0, 0.5]) # (two signals, 20 periods in 64 turns)
  end
end
end # if Base.JLOptions().code_coverage == 0

end
