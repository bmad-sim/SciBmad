using SciBmad
using SciBmad: value_and_jacobian # (not exported: DifferentiationInterface exports one too)
using GTPSA
using DelimitedFiles
using LinearAlgebra: norm
using Random
using Test

@testset "SciBmad.jl" begin
    # See SciBmad's subpackages for all of the unit tests.
    # Those are where most of the functionalities are, hence
    # where most of the tests are.

    # Here we have regression tests for SciBmad-level functionality.
    # Reference Twiss data was generated with Tao (Bmad) using:
    #   show lat -pipe -beginning * -at beta_a@e24.16 -at beta_b@e24.16 -at alpha_a@e24.16 -at alpha_b@e24.16
    # With -beginning, Tao reports Twiss at the BEGINNING of each element, matching
    # SciBmad's twiss().table convention. The BEGINNING pseudo-element row (index 0)
    # is skipped; Tao rows 1..N correspond to SciBmad's twiss().table[1..N].
    # Note: SciBmad's twiss().table has N+1 entries — entries 1..N for element beginnings
    # plus one "END OF BEAMLINE" entry (ring closure). The reference covers entries 1..N;
    # ring closure is verified separately below.
    #
    # Tao binary: /Users/matthewsignorelli/miniconda3/envs/condamatt/bin/tao
    # Bmad lattice: /Users/matthewsignorelli/Documents/ESR/v6.3.1/08-21-24/yunhai's soln/esr.bmad
    # Pipe format uses semicolon delimiters; @e24.16 gives 24-char 16-decimal scientific notation.
    # Orbit attributes: orbit_x, orbit_px, orbit_y, orbit_py, orbit_z, orbit_pz (NOT orbit.vec.N)
    # Kicker: set element cv01_7 kick = <value>   (VKicker in Bmad ↔ Kicker.Ks0L in SciBmad)

  @testset "Bengtsson h columns of thin multipoles" begin
      # Thin octupole: h2200 = K3L β²/16. Thin sextupole: h3000 = K2L β^(3/2)/(12√2), h2100 = 3 h3000.
    qf = Multipole(Kn1L=0.8); qd = Multipole(Kn1L=-0.7); d = Drift(L=1.0)
    cell(e...) = Beamline([e..., qf, d, qd, d]; species_ref=Species("electron"), pc_ref=1e9)
    h(bl, col, order, tps) = scalar(getproperty(twiss(bl; rf_on=false, order=order, at=[1],
        cols=[col], as_taylor_series=tps), Symbol(col))[1])
    β = twiss(cell(); rf_on=false, at=[1], cols=["beta1"]).beta1[1]
    oct = cell(Multipole(Kn3L=1000.0)); sx = cell(Multipole(Kn2L=10.0))
    for tps in (false, true)
        # The bare cell's exact drifts also contribute to h2200
      @test h(oct, "h2200", 3, tps) - h(cell(), "h2200", 3, tps) ≈ 1000 * β^2 / 16
      @test h(sx, "h3000", 2, tps) ≈ 10 * β^1.5 / (12 * sqrt(2))
      @test h(sx, "h2100", 2, tps) ≈ 10 * β^1.5 / (4 * sqrt(2))
    end
  end

  @testset "ESR (18 GeV EIC-ESR) Twiss vs Tao/Bmad" begin
    ref = readdlm(
        joinpath(@__DIR__, "reference", "esr-twiss-tao.csv"),
        ',', Float64; skipstart=1
    )
    # Columns: beta_a (→beta_1), beta_b (→beta_2), alpha_a (→alpha_1), alpha_b (→alpha_2)

    ring = include(joinpath(@__DIR__, "lattices", "esr.jl"))

    tw = twiss(ring)

    # N+1 entries: N element beginnings + END OF BEAMLINE
    N = size(ref, 1)
    @test length(tw.beta1) == N + 1

    # Beta functions: element-wise relative tolerance (beta ranges 0.59–702 m)
    @test all(isapprox.(tw.beta1[1:N], ref[:,1]; rtol=1e-5, atol=0))
    @test all(isapprox.(tw.beta2[1:N], ref[:,2]; rtol=1e-5, atol=0))

    # Alpha functions: atol covers elements where alpha ≈ 0 at the periodic solution
    @test all(isapprox.(tw.alpha1[1:N], ref[:,3]; rtol=1e-5, atol=1e-8))
    @test all(isapprox.(tw.alpha2[1:N], ref[:,4]; rtol=1e-5, atol=1e-8))

    # Ring closure: END OF BEAMLINE entry equals the start of the ring.
    # Alpha uses atol since it is ≈0 at the periodic solution (pure relative tol is meaningless).
    @test tw.beta1[end]  ≈ tw.beta1[1]
    @test tw.beta2[end]  ≈ tw.beta2[1]
    @test isapprox(tw.alpha1[end], tw.alpha1[1]; atol=1e-8)
    @test isapprox(tw.alpha2[end], tw.alpha2[1]; atol=1e-8)
  end

  @testset "ESR Coupling Matrix vs Tao/Bmad" begin
      # Generated with: show lat -pipe -beginning * -at cmat_11@e24.16 -at cmat_12@e24.16 -at cmat_21@e24.16 -at cmat_22@e24.16
    ref = readdlm(
        joinpath(@__DIR__, "reference", "esr-coupling-tao.csv"),
        ',', Float64; skipstart=1
    )
    # Columns: cmat_11 (→c11), cmat_12 (→c12), cmat_21 (→c21), cmat_22 (→c22)

    ring = include(joinpath(@__DIR__, "lattices", "esr.jl"))
    tw = twiss(ring)

    N = size(ref, 1)

    # atol covers elements where cmat ≈ 0 (ring has very weak coupling overall)
    @test all(isapprox.(tw.c11[1:N], ref[:,1]; rtol=1e-5, atol=1e-8))
    @test all(isapprox.(tw.c12[1:N], ref[:,2]; rtol=1e-5, atol=1e-8))
    @test all(isapprox.(tw.c21[1:N], ref[:,3]; rtol=1e-5, atol=1e-8))
    @test all(isapprox.(tw.c22[1:N], ref[:,4]; rtol=1e-5, atol=1e-8))
  end

  @testset "Scalar chromatic derivatives match as_taylor_series" begin
    qf = Multipole(Kn1L=0.8); qd = Multipole(Kn1L=-0.7); d = Drift(L=1.0)
    bl = Beamline([qf, d, qd, d]; species_ref=Species("electron"), pc_ref=1e9)
    cols = ["dbeta1_2", "dbeta1_3"]
    ts = twiss(bl; rf_on=false, chrom=3, cols=cols)
    tt = twiss(bl; rf_on=false, chrom=3, cols=cols, as_taylor_series=true)
    @test ts.dbeta1_2 ≈ scalar.(tt.dbeta1_2)
    @test ts.dbeta1_3 ≈ scalar.(tt.dbeta1_3)
  end

  @testset "Twiss at every step of sliced elements" begin
      # twiss stores the maps at the tracking callbacks, which are called at every integrator step 
      # of every slice (n_slices*n_steps per element, also for Exact elements with steps). An element 
      # with n_slices = 2 tracks bitwise like two elements of half the length with the fringes at the 
      # outer ends, so the Twiss rows must be equal
    cell(q...) = Beamline([q..., Sextupole(L=0.2, Kn2=2.0, n_steps=2), Drift(L=1.2, tracking_method=Exact(), n_steps=3),
        Quadrupole(L=0.5, Kn1=-0.36), Drift(L=1.2)]; species_ref=Species("electron"), pc_ref=1e9)
    t1 = twiss(cell(Quadrupole(L=0.5, Kn1=0.36, n_slices=2, n_steps=2)))
    t2 = twiss(cell(Quadrupole(L=0.25, Kn1=0.36, n_steps=2, fringe_at=Fringe.EntranceEnd),
        Quadrupole(L=0.25, Kn1=0.36, n_steps=2, fringe_at=Fringe.ExitEnd)))
    @test length(t1.s) == 12
    for c in (:s, :beta1, :beta2, :alpha1, :alpha2, :phi1, :phi2, :dx)
      @test getproperty(t1, c) == getproperty(t2, c)
    end
  end

  @testset "track at locations" begin
    # Reference: each particle tracked alone with track!, with a callback that counts the steps of
    # the turn and saves the particle in lab coordinates at every step (and restores it)
    qf = Quadrupole(L=0.5, Kn1=0.36, n_steps=4)
    qd = Quadrupole(L=0.5, Kn1=-0.36, x_offset=1e-4, y_rot=1e-4, tilt=0.1, n_steps=3,
        x1_limit=-1.5e-3, x2_limit=1.5e-3, y1_limit=-1.5e-3, y2_limit=1.5e-3)
    b = SBend(L=1.0, angle=0.1, n_slices=2, n_steps=2, x_rot=1e-4, y_offset=2e-4)
    rf = RFCavity(L=0.1, voltage=1e5, rf_frequency=4e8, zero_phase=PhaseRef.BelowTransition)
    bl = Beamline([qf, Drift(L=1.0), b, qd, Drift(L=1.0), rf]; species_ref=Species("electron"),
        E_ref=1e9)
    n_turns = 4
    v0 = [2e-4*sin(7.0*i + k) for i in 1:11, k in 1:6] # some particles are lost
    n_steps = sum(e -> e.n_slices*e.n_steps, bl.line)
    # A turn ends at the end of the beamline, the first one begins at the element start (its
    # beginning is step0 steps from the beginning of the beamline, the step of a location)
    function reference(start)
      ref = Dict{Tuple{Int,Int,Int},Any}() # (particle, turn, step) => (v, q, state)
      step0 = sum(e -> e.n_slices*e.n_steps, bl.line[1:start-1]; init=0)
      for p in 1:size(v0, 1)
        cnt = Ref(0); turn = Ref(1)
        cb = (i, coords, pt) -> begin
          cnt[] += 1
          vs = coords.v[i,:]; qs = coords.q[i,:]
          transforms_out!(i, coords, pt)
          ref[(p, turn[], cnt[])] = (coords.v[i,:], coords.q[i,:], coords.state[i])
          coords.v[i,:] .= vs; coords.q[i,:] .= qs
        end
        bun = Bunch(v=v0[p:p,:], q=[1.0 0 0 0], callbacks=(cb,), species=bl.species_ref,
            p_over_q_ref=bl.p_over_q_ref)
        ref[(p, 1, step0)] = (bun.v[1,:], bun.q[1,:], bun.state[1]) # the start in the first turn
        cnt[] = step0
        for ele in bl.line[start:end] # element by element from the start
          BeamTracking.track!(bun, ele; notify=false)
        end
        for t in 2:n_turns
          ref[(p, t, 0)] = (bun.v[1,:], bun.q[1,:], bun.state[1]) # the beginning of the beamline
          cnt[] = 0; turn[] = t
          BeamTracking.track!(bun, bl; notify=false)
        end
      end
      return ref, step0
    end
    # steps of the rows: step of the location, the end of the beamline n_steps. The first slot
    # holds the initial particles at every location the first turn reaches (the others are not
    # reached before the second turn), then every m-th turn
    function matches(r, ref, step0, steps; m=1)
      for p in 1:size(v0, 1), (l, step) in enumerate(steps)
        if step < step0
          all(isnan, r.data.v[p,:,l,1]) && r.data.state[p,l,1] == BeamTracking.STATE_PREBORN ||
            return false
        else
          isequal((r.data.v[p,:,l,1], r.data.q[p,:,l,1], r.data.state[p,l,1]),
                  (v0[p,:], [1.0, 0, 0, 0], BeamTracking.STATE_ALIVE)) || return false
        end
      end
      for p in 1:size(v0, 1), (l, step) in enumerate(steps), t in m:m:n_turns
        j = div(t, m) + 1
        if t == 1 && step < step0 # not reached yet
          all(isnan, r.data.v[p,:,l,j]) && r.data.state[p,l,j] == BeamTracking.STATE_PREBORN ||
            return false
        else
          isequal((r.data.v[p,:,l,j], r.data.q[p,:,l,j], r.data.state[p,l,j]), ref[(p, t, step)]) ||
            return false
        end
      end
      return true
    end
    all_steps = [0:n_steps-1; n_steps]
    key(res, k) = (res.index[k], res.s[k])
    for start in (1, 4)
      ref, step0 = reference(start)
      plain = track(bl; v0, n_turns, spin=true, start)
      @test plain.data.v[:,:,1,1] == v0 && plain.data.v[:,:,1,end] == plain.bunch.v &&
            plain.index == [-1]
      @test matches(plain, ref, step0, [n_steps])
      @test 0 < count(!=(BeamTracking.STATE_ALIVE), plain.bunch.state) < size(v0, 1)
      for kw in ((;), (; use_KA=true, use_explicit_SIMD=false), (; use_explicit_SIMD=false))
        r = track(bl; v0, n_turns, spin=true, at=:, start, kw...)
        @test size(r.data.v, 3) == n_steps + 1 && r.index[end] == -1
        @test matches(r, ref, step0, all_steps)
        # saving does not change the tracking
        @test isequal(r.bunch.v, plain.bunch.v) && isequal(r.bunch.q, plain.bunch.q)
        # Other locations are the same rows of at=:
        for at in ([qf, qd], [2, 5], [(0.2, 2.6)], [qd, (2.4, 2.6), 1], [(3.0, Inf)]), m in (1, 2)
          rs = track(bl; v0, n_turns, spin=true, at, start, save_every_n_turns=m, kw...)
          rows = [findfirst(k -> key(r, k) == key(rs, l), eachindex(r.s)) for l in eachindex(rs.s)]
          @test matches(rs, ref, step0, all_steps[rows]; m)
        end
      end
      # in_body_coordinates: the misaligned elements differ from lab coordinates
      rb = track(bl; v0, n_turns, spin=true, at=:, start, in_body_coordinates=true)
      @test !matches(rb, ref, step0, all_steps)
    end
    @test_throws ErrorException track(bl; v0, n_turns=0)
    # twiss: an s-range starting inside the first element keeps all of its steps in the range
    cell = Beamline([qf, Drift(L=1.0), Quadrupole(L=0.5, Kn1=-0.36), Drift(L=1.0)];
        species_ref=Species("electron"), E_ref=1e9)
    tw = twiss(cell; at=[(0.2, 0.4)], cols=["beta1"])
    tall = twiss(cell; cols=["beta1"])
    # (the one-turn map is composed from the maps between the rows, so it rounds differently)
    @test tw.df.s == [0.25, 0.375]
    @test tw.df.beta1 ≈ tall.df.beta1[3:4] rtol=1e-14
  end

  @testset "track from every start element" begin
    # Every start on a line with markers, a patch, thin and zero-length elements, fringes,
    # slices, an aperture and RF, compared at every location and saved turn with each particle
    # tracked element by element. Locations before the start are first reached in turn 2
    # (NaN/STATE_PREBORN in turns 0 and 1); the others hold the initial particles in turn 0.
    # (Starting the first turn one chain early fails 154 of 267 checks, the initial particles
    # in turn 0 at every location 167.)
    m1, m2, m3 = Marker(), Marker(), Marker()
    qf = Quadrupole(L=0.5, Kn1=0.36, n_steps=4, x_offset=2e-5, fringe_at=Fringe.BothEnds)
    b = SBend(L=1.0, angle=0.1, n_slices=2, n_steps=2, x_rot=1e-4, y_offset=2e-4)
    qd = Quadrupole(L=0.5, Kn1=-0.36, x_offset=1e-4, y_rot=1e-4, tilt=0.1, n_steps=3,
        x1_limit=-1.5e-3, x2_limit=1.5e-3, y1_limit=-1.5e-3, y2_limit=1.5e-3)
    rf = RFCavity(L=0.1, voltage=1e5, rf_frequency=4e8, zero_phase=PhaseRef.BelowTransition)
    bl = Beamline([m1, qf, Multipole(Kn2L=10.0), Patch(dx=1e-5, dy_rot=1e-6), m2, b,
        Drift(L=0.0), qd, Drift(L=1.0), rf, m3]; species_ref=Species("electron"), E_ref=1e9)
    n_turns = 4
    v0 = [2e-4*sin(7.0*i + k) for i in 1:11, k in 1:6] # some particles are lost
    n_steps = sum(e -> e.n_slices*e.n_steps, bl.line)
    function reference(start) # (particle, turn, step) => (v, q, state)
      ref = Dict{Tuple{Int,Int,Int},Any}()
      step0 = sum(e -> e.n_slices*e.n_steps, bl.line[1:start-1]; init=0)
      for p in 1:size(v0, 1)
        cnt = Ref(0); turn = Ref(1)
        cb = (i, coords, pt) -> begin
          cnt[] += 1
          vs = coords.v[i,:]; qs = coords.q[i,:]
          transforms_out!(i, coords, pt)
          ref[(p, turn[], cnt[])] = (coords.v[i,:], coords.q[i,:], coords.state[i])
          coords.v[i,:] .= vs; coords.q[i,:] .= qs
        end
        bun = Bunch(v=v0[p:p,:], q=[1.0 0 0 0], callbacks=(cb,), species=bl.species_ref,
            p_over_q_ref=bl.p_over_q_ref)
        ref[(p, 1, step0)] = (bun.v[1,:], bun.q[1,:], bun.state[1])
        cnt[] = step0
        for ele in bl.line[start:end]
          BeamTracking.track!(bun, ele; notify=false)
        end
        for t in 2:n_turns
          ref[(p, t, 0)] = (bun.v[1,:], bun.q[1,:], bun.state[1])
          cnt[] = 0; turn[] = t
          BeamTracking.track!(bun, bl; notify=false)
        end
      end
      return ref, step0
    end
    preborn(r, p, l, j) = all(isnan, r.data.v[p,:,l,j]) && all(isnan, r.data.q[p,:,l,j]) &&
                          r.data.state[p,l,j] == BeamTracking.STATE_PREBORN
    function matches(r, ref, step0, steps; m=1)
      for p in 1:size(v0, 1), (l, step) in enumerate(steps)
        ok = step < step0 ? preborn(r, p, l, 1) :
             isequal((r.data.v[p,:,l,1], r.data.q[p,:,l,1], r.data.state[p,l,1]),
                     (v0[p,:], [1.0, 0, 0, 0], BeamTracking.STATE_ALIVE))
        ok || return false
      end
      for p in 1:size(v0, 1), (l, step) in enumerate(steps), t in m:m:n_turns
        j = div(t, m) + 1
        ok = t == 1 && step < step0 ? preborn(r, p, l, j) :
             isequal((r.data.v[p,:,l,j], r.data.q[p,:,l,j], r.data.state[p,l,j]),
                     ref[(p, t, step)])
        ok || return false
      end
      return true
    end
    all_steps = [0:n_steps-1; n_steps]
    key(res, k) = (res.index[k], res.s[k])
    for start in eachindex(bl.line)
      ref, step0 = reference(start)
      r = track(bl; v0, n_turns, spin=true, at=:, start)
      @test size(r.data.v, 3) == n_steps + 1 && r.start == start
      @test matches(r, ref, step0, all_steps)
      # a location never returns to STATE_PREBORN
      @test all(Iterators.product(axes(v0, 1), axes(r.data.state, 2))) do (p, l)
        st = r.data.state[p, l, :]
        k = findlast(==(BeamTracking.STATE_PREBORN), st)
        isnothing(k) || all(==(BeamTracking.STATE_PREBORN), st[1:k])
      end
      s0 = bl.line[start].s
      for at in ([bl.line[start]], [m1, m2, m3], [bl.line[max(start - 1, 1)]],
                 [(s0 - 1e-12, s0 + 1e-12)], [(0.0, s0)], [bl.line[start], (s0, Inf)],
                 [1, start, length(bl.line)]), m in (1, 2, 3)
        rs = track(bl; v0, n_turns, spin=true, at, start, save_every_n_turns=m)
        rows = [findfirst(k -> key(r, k) == key(rs, l), eachindex(r.s)) for l in eachindex(rs.s)]
        @test !any(isnothing, rows) && matches(rs, ref, step0, all_steps[rows]; m)
      end
    end
    # A tracked Bunch continues from start as a new Bunch with its coordinates and states
    for start in (1, 5, 8)
      r1 = track(bl; v0, n_turns=2, rf_on=false)
      v1, st1 = copy(r1.bunch.v), copy(r1.bunch.state)
      ra = track(bl; bunch=r1.bunch, n_turns=2, at=:, start, rf_on=false)
      b2 = Bunch(v=v1, species=bl.species_ref, p_over_q_ref=bl.p_over_q_ref)
      b2.state .= st1
      rb = track(bl; bunch=b2, n_turns=2, at=:, start, rf_on=false)
      @test isequal(ra.data.v, rb.data.v) && isequal(ra.data.state, rb.data.state)
    end
  end

  @testset "Tracking results read at locations" begin
      # res.x etc. are read at the locations of twiss (by default the end of the beamline), for a
      # turn (its number) and a particle, from the saved arrays res.data
    qf = Quadrupole(L=0.5, Kn1=0.36, n_steps=2)
    qd = Quadrupole(L=0.5, Kn1=-0.36)
    d = Drift(L=1.0)
    bl = Beamline([qf, d, qd, d]; species_ref=Species("electron"), pc_ref=1e9)
    v0 = [1e-3 0 0 0 0 0; 0 2e-4 1e-3 0 0 1e-4]
    res = track(bl; v0, n_turns=4, save_every_n_turns=2, spin=true, save_reference=true,
                at=[qd, (0.0, 0.6), (3.0, Inf)])
    D = res.data
    loc(i, s) = findfirst(l -> res.index[l] == i && res.s[l] == s, eachindex(res.s))
    lend, lqd, lqf1 = loc(-1, 3.0), loc(3, 1.5), loc(1, 0.25)
    @test res.turns == [0, 2, 4] && size(D.v, 4) == 3
    @test res.x[end] == D.v[:, 1, lend, :]
    @test_throws ErrorException res.x[] # several locations: one must be given
    @test res.pz[end, turn=2] == D.v[:, 6, lend, 2] &&
          res.pz[end, turn=4, particle=2] == D.v[2, 6, lend, 3]
    @test res.y[qd, turn=4] == res.y[3, turn=4] == D.v[:, 3, lqd, 3]
    @test res.x[qf, 1, particle=2] == D.v[2, 1, lqf1, :]
    @test res.px[[d], :exit, turn=2] == D.v[:, 2, [lqd, lend], 2] # d is placed twice
    @test res.y[[qd], turn=4] == D.v[:, 3, [lqd], 3]
    @test_throws ErrorException res.px[d, :exit, turn=2] # (placed twice: one must be chosen)
    @test res.x[qf, :, turn=4, particle=1] == D.v[1, 1, [loc(1, 0.0), lqf1, loc(2, 0.5)], 3]
    @test res.x[(0.0, 0.6), turn=0] == v0[:, 1] .* ones(1, 3)
    @test res.v[qd, particle=1, turn=2] == D.v[1, :, lqd, 2]
    @test res.q[end, turn=4] == D.q[:, :, lend, 3] && res.state[end, turn=4] == D.state[:, lend, 3]
    @test res.t_ref[qd, turn=2] == D.t_ref[lqd, 2] &&
          res.beta_gamma_ref[end] == D.beta_gamma_ref[lend, :]
    @test res.x[end, turn=:, particle=:] == res.x[end]
    @test res.x[end, turn=[4, 0], particle=2:2] == D.v[2:2, 1, lend, [3, 1]]
    @test res.y[qd, turn=0:2:4, particle=1] == D.v[1, 3, lqd, :]
    @test_throws ErrorException res.x[end, turn=3] # not saved
    @test_throws ErrorException res.x[end, turn=0:1:2]
    @test_throws ErrorException res.x[[d], turn=2] # the beginning of d is not saved
    plain = track(bl; v0)
    @test plain.x[turn=1] == plain.bunch.v[:, 1] && plain.x[turn=0] == v0[:, 1]
    @test_throws ErrorException plain.q[]
    @test_throws ErrorException plain.t_ref[]
    one = track(bl; v0, n_turns=2, at=[qd]) # the only saved location need not be given
    @test sprint(show, track(bl; v0, start=qd)) ==
          "TrackResult(2 particles, 1 location, 2 saved turns, start = 3)"
    @test one.x[turn=1] == one.x[qd, turn=1] == one.data.v[:, 1, 1, 2]
    @test_throws ErrorException track(bl; v0, at=[]).x[]
    # Spins: a column read as res.q, from the array of track_spin of the saved quaternions
    s0 = [0.0, 1.0, 0.2] ./ hypot(1, 0.2)
    s, raw = track_spin(res.q, s0), track_spin(D.q, s0)
    @test s[qd, turn=2, particle=2] == raw[2, :, lqd, 2] && s[end, turn=4] == raw[:, :, lend, 3]
    @test s[[qd], turn=0:2:4, particle=1] == raw[1, :, [lqd], :] && s[end, turn=0, particle=1] == s0
    @test track_spin(res.q, [0 1.0 0; 1.0 0 0])[qd, turn=4] ==
          track_spin(D.q, [0 1.0 0; 1.0 0 0])[:, :, lqd, 3]
    @test_throws ErrorException track_spin(s, s0)
    @test_throws ErrorException track_spin(res.x, s0)
    # Another species: the same as a Bunch of it
    mu = Species("muon")
    rmu = track(bl; v0, n_turns=2, species=mu, spin=true, at=[qd])
    bmu = track(bl; bunch=Bunch(v=copy(v0), q=[1.0 0 0 0; 1 0 0 0], species=mu), n_turns=2, at=[qd])
    @test rmu.bunch.species == mu && isequal(rmu.data.v, bmu.data.v) &&
          isequal(rmu.data.q, bmu.data.q) &&
          !isequal(rmu.data.v, track(bl; v0, n_turns=2, at=[qd]).data.v)
  end

  @testset "Open-lattice Twiss (a_initial)" begin
      # Starting from the periodic a reproduces the periodic Twiss (coasting and 6D, with and
      # without spin, orders 1 and 2). An unmatched start (a thin kick in x, y scaled) propagates
      # as Courant-Snyder through thin quadrupoles and drifts, and differs from the periodic Twiss
    ring = Beamline([Quadrupole(Kn1=0.37, L=0.5), Sextupole(Kn2=1.2, L=0.2),
        SBend(L=1.2, angle=pi/132), Drift(L=0.1), Quadrupole(Kn1=-0.37, L=0.5, Ks1=1e-3),
        Sextupole(Kn2=-1.2, L=0.2), SBend(L=1.2, angle=pi/132), Drift(L=0.1),
        RFCavity(L=1e-2, voltage=1e7, rf_frequency=1e9, zero_phase=PhaseRef.AboveTransition)];
        species_ref=Species("electron"), E_ref=18e9)
    for (rf_on, order, spin) in ((false, 1, false), (false, 1, true), (true, 1, false),
                                 (true, 1, true), (false, 2, false), (true, 2, true))
      tw = twiss(ring; rf_on, order, spin)
      a = twiss(ring; rf_on, order, spin, cols=["a"], as_taylor_series=true, at=[1]).a[1]
      to = twiss(ring; rf_on, a_initial=a)
      @test isodd(SciBmad.NonlinearNormalForm.nvars(a)) == !rf_on
      @test isnothing(a.q) == !spin
      for c in names(tw.df) # (the summary values, e.g. the spin tune, are one-turn quantities)
        x = tw.df[!, c]
        x isa AbstractVector{<:Real} || continue
        if occursin(r"^[lm][xyz]$", c) # (periodic: an open line has none)
          @test !hasproperty(to.df, c)
          continue
        end
        @test to.df[!, c] ≈ x atol=1e-11
      end
    end

    qf = Multipole(Kn1L=0.8); qd = Multipole(Kn1L=-0.7); d = Drift(L=1.0)
    bl = Beamline([qf, d, qd, d]; species_ref=Species("electron"), pc_ref=1e9)
    tw = twiss(bl)
    a = twiss(bl; cols=["a"], as_taylor_series=true, at=[1]).a[1]
    K, r = 0.3, 1.5
    M = [1 0 0 0 0; -K 1 0 0 0; 0 0 r 0 0; 0 0 0 1/r 0; 0 0 0 0 1.0]
    m = DAMap(v_matrix=M, tpsa=SciBmad.NonlinearNormalForm.getinit(a), nv=5, np=1)
    to = twiss(bl; a_initial=m ∘ a)
    quad = (k -> [1 0; -k 1.0], k -> [1 0; k 1.0]) # Thin quadrupole in x and y
    for (p, β0, α0, β, α, ϕ, βp) in (
        (1, tw.beta1[1], tw.alpha1[1] + K*tw.beta1[1], to.df.beta1, to.df.alpha1, to.df.phi1,
         tw.df.beta1),
        (2, r^2*tw.beta2[1], tw.alpha2[1], to.df.beta2, to.df.alpha2, to.df.phi2, tw.df.beta2))
      γ0 = (1 + α0^2)/β0
      T = [1 0; 0 1.0]
      for (i, m) in enumerate([quad[p](0.8), [1 1; 0 1.0], quad[p](-0.7), [1 1; 0 1.0]])
        T = m*T
        @test β[i+1] ≈ T[1,1]^2*β0 - 2T[1,1]*T[1,2]*α0 + T[1,2]^2*γ0 atol=1e-13
        @test α[i+1] ≈ -T[1,1]*T[2,1]*β0 + (T[1,1]*T[2,2] + T[1,2]*T[2,1])*α0 -
            T[1,2]*T[2,2]*γ0 atol=1e-13
        @test ϕ[i+1] ≈ atan(T[1,2], T[1,1]*β0 - T[1,2]*α0)/(2pi) atol=1e-14
      end
      @test abs(β[end] - βp[end]) > 1 # Unmatched: not the periodic Twiss
    end
  end

  @testset "Open-line Twiss from initial Twiss parameters (initial)" begin
    # Started with the periodic Twiss parameters of row 1 (a coupled ring with dispersion and a
    # kicked orbit, at δ = 1e-3), the open line reproduces the periodic Twiss (with the coupling
    # of the opposite sign or transposed, β1 is off by 1.6 and 0.12)
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5)
      qd = Quadrupole(Kn1=-0.36, L=0.5)
      sq = Quadrupole(Ks1=0.05, L=0.2)
      d = Drift(L=0.6)
      b = SBend(L=1.0, g_ref=0.05, angle=0.05)
      sx = Sextupole(Kn2=2.0, L=0.2)
      kick = Kicker(Kn0L=2e-4, Ks0L=-1e-4)
    end
    ring = Beamline([qf, d, b, sx, d, sq, qd, d, b, kick, d], E_ref=18e9,
                    species_ref=Species("electron"))
    cols = ["beta1", "alpha1", "beta2", "alpha2", "c11", "c12", "c21", "c22", "gammac", "dx",
            "dpx", "dy", "dpy", "x", "px", "y", "py", "pz", "phi1", "phi2"]
    tp = twiss(ring; cols, delta0=1e-3)
    r1 = tp.df[1, :]
    @test abs(r1.c11) > 0.5 && abs(r1.dy) > 0.1 && abs(r1.x) > 1e-3
    tw = twiss(ring; initial=r1, cols) # (a table row: its other columns are ignored)
    for c in cols
      @test tw.df[!, c] ≈ tp.df[!, c] atol=1e-12
    end
    ini = (beta1=r1.beta1, alpha1=r1.alpha1, beta2=r1.beta2, alpha2=r1.alpha2, c11=r1.c11,
           c12=r1.c12, c21=r1.c21, c22=r1.c22, dx=r1.dx, dpx=r1.dpx, dy=r1.dy, dpy=r1.dpy,
           x=r1.x, px=r1.px, y=r1.y, py=r1.py, pz=r1.pz)
    @test twiss(ring; initial=ini, cols).df == tw.df
    # A Dict with String keys (as from a Python dict), δ from delta0
    dct = Dict{String,Any}(String(k) => v for (k, v) in pairs(ini) if k != :pz)
    @test twiss(ring; initial=dct, delta0=r1.pz, cols).df == tw.df
    # A part of the line (start, stop): the rows of the whole open line
    i4 = findfirst(==(4), tp.df.index)
    tpart = twiss(ring; initial=tp.df[i4, :], cols, start=4, stop=9)
    @test tpart.df.index == tp.df.index[i4:i4+5] # (the last row: the beginning of stop)
    for c in setdiff(cols, ["phi1", "phi2"])
      @test tpart.df[!, c] ≈ tp.df[i4:i4+5, c] atol=1e-12
    end

    # Uncoupled thin quadrupoles and drifts: β and α propagate as Courant-Snyder
    qf = Multipole(Kn1L=0.8); qd = Multipole(Kn1L=-0.7); d = Drift(L=1.0)
    bl = Beamline([qf, d, qd, d]; species_ref=Species("electron"), pc_ref=1e9)
    to = twiss(bl; initial=(beta1=3.0, alpha1=-0.4, beta2=5.0, alpha2=1.2))
    quad = (k -> [1 0; -k 1.0], k -> [1 0; k 1.0]) # Thin quadrupole in x and y
    for (p, β0, α0, β, α, ϕ) in ((1, 3.0, -0.4, to.df.beta1, to.df.alpha1, to.df.phi1),
                                  (2, 5.0, 1.2, to.df.beta2, to.df.alpha2, to.df.phi2))
      γ0 = (1 + α0^2)/β0
      T = [1 0; 0 1.0]
      @test β[1] ≈ β0 && α[1] ≈ α0
      for (i, m) in enumerate([quad[p](0.8), [1 1; 0 1.0], quad[p](-0.7), [1 1; 0 1.0]])
        T = m*T
        @test β[i+1] ≈ T[1,1]^2*β0 - 2T[1,1]*T[1,2]*α0 + T[1,2]^2*γ0 atol=1e-13
        @test α[i+1] ≈ -T[1,1]*T[2,1]*β0 + (T[1,1]*T[2,2] + T[1,2]*T[2,1])*α0 -
            T[1,2]*T[2,2]*γ0 atol=1e-13
        @test ϕ[i+1] ≈ atan(T[1,2], T[1,1]*β0 - T[1,2]*α0)/(2pi) atol=1e-14
      end
    end

    # chrom=1: δ derivatives against central differences in δ (the start orbit moving with the
    # dispersion, the start optics fixed)
    tc = twiss(ring; initial=ini, chrom=1, cols=["beta1", "dbeta1", "dc12", "dx_2"])
    @test tc.df.beta1 ≈ tw.df.beta1 atol=1e-13
    h = 1e-6
    mv(s) = merge(ini, (x=ini.x + s*h*ini.dx, px=ini.px + s*h*ini.dpx, y=ini.y + s*h*ini.dy,
                        py=ini.py + s*h*ini.dpy, pz=ini.pz + s*h))
    tpl = twiss(ring; initial=mv(1), cols=["beta1", "c12", "dx"])
    tmi = twiss(ring; initial=mv(-1), cols=["beta1", "c12", "dx"])
    for (c, cd) in (("beta1", "dbeta1"), ("c12", "dc12"), ("dx", "dx_2"))
      @test tc.df[!, cd] ≈ (tpl.df[!, c] .- tmi.df[!, c])/2h atol=1e-7
    end

    # Values that are Taylor series in GTPSA parameters, against central differences
    D = Descriptor(6, 2; np=2, to=2, no=[1, 1, 1, 1, 1, 1, 1, 1])
    p = prms(Val(D))
    inip = merge(ini, (c12=ini.c12 + p[1], x=ini.x + p[2]))
    tt = twiss(ring; initial=inip, cols=["beta1", "c12", "y"], tpsa=D)
    @test [t[0] for t in tt.df.beta1] ≈ tw.df.beta1 atol=1e-13
    fdmax = Dict{Tuple{Symbol,String},Float64}()
    for (k, name) in enumerate((:c12, :x))
      tpp = twiss(ring; initial=merge(ini, NamedTuple{(name,)}((ini[name] + h,))),
                  cols=["beta1", "c12", "y"])
      tmm = twiss(ring; initial=merge(ini, NamedTuple{(name,)}((ini[name] - h,))),
                  cols=["beta1", "c12", "y"])
      for c in ("beta1", "c12", "y")
        fd = (tpp.df[!, c] .- tmm.df[!, c])/2h
        @test [GTPSA.deriv(t, 6 + k)[0] for t in tt.df[!, c]] ≈ fd atol=5e-8
        fdmax[(name, c)] = maximum(abs, fd)
      end
    end
    # (not trivially 0; the orbit does not depend on the coupling)
    @test fdmax[(:c12, "beta1")] > 0.05 && fdmax[(:x, "beta1")] > 1 && fdmax[(:x, "y")] > 0.005
    @test fdmax[(:c12, "y")] == 0

    # Errors
    @test_throws "beta2" twiss(ring; initial=(beta1=1.0,))
    @test_throws "beta_2" twiss(ring; initial=(beta1=1.0, beta2=1.0, beta_2=3))
    @test_throws "delta" twiss(ring; initial=(beta1=1.0, beta2=1.0, delta=1e-3))
    @test_throws "delta0" twiss(ring; initial=(beta1=1.0, beta2=1.0, pz=1e-3), delta0=1e-3)
    @test_throws "v0" twiss(ring; initial=(beta1=1.0, beta2=1.0), v0=zeros(1, 6))
    @test_throws "a_initial" twiss(ring; initial=(beta1=1.0, beta2=1.0),
                                   a_initial=twiss(ring; cols=["a"], as_taylor_series=true).a[1])
    @test_throws "spin" twiss(ring; initial=(beta1=1.0, beta2=1.0), spin=true)
    @test_throws "determinant" twiss(ring; initial=(beta1=1.0, beta2=1.0, c11=1.0, c22=1.0))
    # (a map without synchrotron motion would lose the energy change of a cavity)
    cav = RFCavity(L=0.5, voltage=5e6, rf_frequency=5e8, zero_phase=PhaseRef.BelowTransition)
    linac = Beamline([Drift(L=1.0), cav, Drift(L=1.0)]; E_ref=5e9, species_ref=Species("electron"))
    @test_throws "RF cavities" twiss(linac; initial=(beta1=1.0, beta2=1.0))
    @test twiss(linac; initial=(beta1=1.0, beta2=1.0), rf_on=false).beta1[end] ≈ 1 + 2.5^2
    # the same for a coasting a_initial; a cavity without voltage is fine
    acoast = twiss(Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.0), Quadrupole(Kn1=-0.36,
                   L=0.5), Drift(L=1.0)]; E_ref=5e9, species_ref=Species("electron"));
                   cols=["a"], as_taylor_series=true, at=[1]).a[1]
    @test_throws "RF cavities" twiss(linac; a_initial=acoast)
    cav0 = RFCavity(L=0.5, voltage=0.0, rf_frequency=5e8, zero_phase=PhaseRef.BelowTransition)
    linac0 = Beamline([Drift(L=1.0), cav0, Drift(L=1.0)]; E_ref=5e9,
                      species_ref=Species("electron"))
    @test twiss(linac0; initial=(beta1=1.0, beta2=1.0)).beta1[end] ≈ 1 + 2.5^2
    @test twiss(linac0; a_initial=acoast).beta1[end] ≈ twiss(linac0; a_initial=acoast,
                                                            rf_on=false).beta1[end]

    # TwissExpr with a Context as initial: its variables are knobs
    ctx = Context(beta1=8.0, alpha1=-0.5, beta2=6.0, alpha2=0.3, c12=0.02, dx=0.3, x=1e-3)
    nt() = (beta1=ctx.beta1, alpha1=ctx.alpha1, beta2=ctx.beta2, alpha2=ctx.alpha2, c12=ctx.c12,
            dx=ctx.dx, x=ctx.x)
    q1 = Quadrupole(Kn1=0.3, L=0.4); q2 = Quadrupole(Kn1=-0.35, L=0.4); dl = Drift(L=1.0)
    line = Beamline([dl, q1, dl, SBend(L=1.0, g_ref=0.04, angle=0.04), Quadrupole(Ks1=0.04, L=0.2),
                     q2, dl, q1, dl], E_ref=5e9, species_ref=Species("electron"))
    te = lz_twiss(line; initial=ctx)
    exprs = [te.beta1[end], te.alpha1[end], te.c12[end], te.y[end]]
    cs = ["beta1", "alpha1", "c12", "y"]
    vals(t) = [t.beta1[end], t.alpha1[end], t.c12[end], t.y[end]]
    @test value(exprs) == vals(twiss(line; initial=nt(), cols=cs))
    knobs = [@knob(ctx.beta1), @knob(ctx.alpha2), @knob(ctx.c12), @knob(ctx.x), @knob(q2.Kn1)]
    val, J = value_and_jacobian(exprs, knobs)
    @test val ≈ vals(twiss(line; initial=nt(), cols=cs)) atol=1e-13
    @test ctx.beta1 === 8.0 && q2.Kn1 === -0.35 # (numbers again)
    for (k, kn) in enumerate(knobs)
      x0 = SciBmad._getknob(kn)
      SciBmad._setknob!(kn, x0 + h); vp = vals(twiss(line; initial=nt(), cols=cs))
      SciBmad._setknob!(kn, x0 - h); vm = vals(twiss(line; initial=nt(), cols=cs))
      SciBmad._setknob!(kn, x0)
      @test J[:, k] ≈ (vp .- vm)/2h atol=2e-8
    end
    res = optimize!(vary=[@knob(ctx.beta1), @knob(ctx.alpha1)],
                    targets=[te.beta1[end] == 12.0, te.alpha1[end] == 0.0])
    t1 = twiss(line; initial=nt(), cols=cs)
    @test t1.beta1[end] ≈ 12.0 atol=1e-8
    @test t1.alpha1[end] ≈ 0.0 atol=1e-8
  end

  @testset "Parametric normal form vs finite differences" begin
      # The examples of docs/src/parametric-nf.md: derivatives of the tunes, of beta1, of the 
      # chromaticities and of dh2000 in magnet strengths (GTPSA parameters, changing Descriptors 
      # with scalarize!) agree with central finite differences of ordinary twiss calls
    @elements begin
      qf = Quadrupole(Kn1=DefExpr(c -> c.kqf), L=0.5)
      sf = Sextupole(Kn2=DefExpr(c -> c.ksf), L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/132)
      qd = Quadrupole(Kn1=DefExpr(c -> c.kqd), L=0.5)
      sd = Sextupole(Kn2=DefExpr(c -> c.ksd), L=0.2)
    end
    fodo = Beamline([qf, sf, b, d, qd, sd, b, d]; species_ref=Species("electron"), pc_ref=18e9)
    k0 = (kqf=0.36, kqd=-0.36, ksf=1.2, ksd=-1.2)
    for k in keys(k0)
      setproperty!(fodo.context, k, k0[k])
    end
    function fd(f, key, h) # central difference in one context value, the others at k0
      setproperty!(fodo.context, key, k0[key] + h)
      fp = f()
      setproperty!(fodo.context, key, k0[key] - h)
      fm = f()
      setproperty!(fodo.context, key, k0[key])
      return (fp .- fm) ./ (2h)
    end

    lin() = (tt = twiss(fodo); (tt.q1, tt.q2, tt.beta1[1]))
    fd_lin = [fd(lin, :kqf, 1e-6), fd(lin, :kqd, 1e-6)]
    chrom() = (tt = twiss(fodo; chrom=1); (tt.q1[delta=1], tt.q2[delta=1]))
    fd_chrom = [fd(chrom, :ksf, 1e-5), fd(chrom, :ksd, 1e-5)]
    fd_dh2000 = fd(() -> twiss(fodo; order=2, cols=["dh2000"]).dh2000[1], :ksf, 1e-5)

    dnf = Descriptor(6, 2; np=2, to=2, no=[1, 1, 1, 1, 1, 1, 1, 1])
    dk = prms(dnf)
    fodo.context.kqf += dk[1]
    fodo.context.kqd += dk[2]
    tw = twiss(fodo; tpsa=dnf)
    for (i, v) in enumerate((tw.q1, tw.q2, tw.beta1[1]))
      @test grad(v) ≈ [fd_lin[1][i], fd_lin[2][i]] rtol=1e-6
    end

    scalarize!(fodo)
    dnf2 = Descriptor(6, 3; np=2, to=3, no=[1, 1, 1, 1, 1, 2, 1, 1])
    dk = prms(dnf2)
    fodo.context.ksf += dk[1]
    fodo.context.ksd += dk[2]
    tw = twiss(fodo; tpsa=dnf2)
    for (i, q) in enumerate((tw.q1, tw.q2))
      chrom_q = getterm(q, delta=1, as_taylor_series=true)
      @test grad(chrom_q) ≈ [fd_chrom[1][i], fd_chrom[2][i]] rtol=1e-6
    end

    scalarize!(fodo)
    dnf3 = Descriptor(6, 3; np=1, to=3, no=[2, 2, 2, 2, 2, 2, 1])
    dk = prms(dnf3)
    fodo.context.ksf += dk[1]
    tw = twiss(fodo; tpsa=dnf3, cols=["dh2000"])
    @test only(grad(tw.dh2000[1])) ≈ fd_dh2000 rtol=1e-6
  end

  @testset "Expressions: value_and_jacobian vs finite differences" begin
      # Values of expressions of twiss quantities equal those of ordinary twiss calls, and their
      # derivatives in knobs (element parameters, a context variable, a length) agree with central
      # differences: 6D and coasting, a kicked closed orbit, chromatic and amplitude-dependent
      # terms, deriv (orbit response and its derivative), lazy functions, a chained open lattice
      # Central differences of value(exprs) in the knobs (a function in a testset shares the
      # testset's variables: its own have names not used below)
    function fdjac(exprs, knobs; h=1e-6)
      fd_x0 = [SciBmad._knob_value(k) for k in knobs]
      fd_J = zeros(length(exprs), length(knobs))
      for fd_j in eachindex(knobs)
        fd_x = copy(fd_x0)
        fd_x[fd_j] += h
        setknobs!(knobs, fd_x)
        fd_vp = vec(value(exprs))
        fd_x[fd_j] -= 2h
        setknobs!(knobs, fd_x)
        fd_J[:, fd_j] = (fd_vp .- vec(value(exprs))) ./ 2h
      end
      setknobs!(knobs, fd_x0)
      return fd_J
    end
      # (the differences have noise of ~1e-7)
    close_to(J, Jfd) = all(abs.(J .- Jfd) .<= 2e-6 .* (abs.(Jfd) .+ 1e-3))
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5)
      sf = Sextupole(Kn2=1.2, L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/132, n_steps=4)
      qd = Quadrupole(Kn1=-0.36, L=0.5)
      sd = Sextupole(Kn2=-1.2, L=0.2)
      hk = HKicker(Kn0L=2e-4)
      rf = RFCavity(L=1e-2, voltage=1e7, rf_frequency=1e9, zero_phase=PhaseRef.AboveTransition)
    end
    ring = Beamline([qf, sf, b, d, qd, sd, b, d, hk, rf]; species_ref=Species("electron"),
                    E_ref=18e9)
    knobs = [@knob(qf.Kn1), Knob(qd, :Kn1), Knob(hk => :Kn0L), @knob(d.L)]
    for rf_on in (true, false)
      tw = lz_twiss(ring; rf_on)
      e = [tw.q1, tw.q2, tw.beta1[qd], tw.beta2[end], tw.x[5],
           tw.dx[[b], :exit]..., mean(tw.beta1[3, :]), maximum(tw.beta2[:]),
           tw.phi1[7] - tw.phi1[2],
           sqrt(sum(abs2(tw.x["q*"]))), tw.s[end], tw.beta1[1]^2 - 5*mean(tw.alpha1[3, :])]
      push!(e, tw.etac, tw.alphac) # (with RF and parameters they lacked the factor sin(2π q3))
      rf_on && push!(e, tw.q3)
      t = twiss(ring; rf_on)
      r3 = [findall(==(3), t.df.index); findfirst(==(4), t.df.index)] # the 4 steps of b, its end
      @test length(r3) == 5
      v = value(e)
      @test v[1:4] ≈ [t.q1, t.q2, t.df.beta1[findfirst(==(5), t.df.index)], t.df.beta2[end]] rtol=1e-12
      @test v[8] ≈ sum(t.df.beta1[r3])/5 rtol=1e-12
      @test v[9] ≈ maximum(t.df.beta2) rtol=1e-12
      @test v[13] ≈ t.df.beta1[1]^2 - 5*sum(t.df.alpha1[r3])/5 rtol=1e-12
      v2, J = value_and_jacobian(e, knobs)
      @test v2 ≈ v rtol=1e-11
      @test close_to(J, fdjac(e, knobs))
      @test !close_to(J .* 1.0001, fdjac(e, knobs)) # (the comparison resolves 1e-4)
        # The lattice is restored
      @test qf.BMultipoleParams isa BMultipoleParams{Float64} && d.L === 0.1
    end
      # A single expression gives its gradient. With the kicked closed orbit, twiss with the
      # variables at order 1 agrees (it did not before the fixed point was refined, see "Chromatic
      # and parametric functions with a parameter dependent closed orbit")
    tw = lz_twiss(ring)
    D1 = Descriptor(6, 2; np=1, to=2, no=[1, 1, 1, 1, 1, 1, 1])
    qf.Kn1 = 0.36 + prms(D1)[1]
    t1 = twiss(ring; tpsa=D1, at=[])
    qf.Kn1 = 0.36
    scalarize!(qf)
    v, g = value_and_jacobian(tw.q1, [@knob(qf.Kn1)])
    gfd = fdjac([tw.q1], [@knob(qf.Kn1)])[1]
    @test g[1] ≈ gfd rtol=1e-7
    @test grad(t1.q1)[1] ≈ gfd rtol=1e-7

      # Chromatic and amplitude-dependent terms (the orders are chosen from the quantities)
    tc = lz_twiss(ring; rf_on=false)
    e = [tc.dq1, tc.dq2, tc.q1[delta=2], tc.dbeta1[qd], tc.dx_2[1], tc.q1[J1=1]]
    ks = [@knob(sf.Kn2), @knob(sd.Kn2), @knob(qf.Kn1)]
    v, J = value_and_jacobian(e, ks)
    t3 = twiss(ring; rf_on=false, order=3, cols=["dbeta1", "dx_2"], at=[1, 5])
    @test v ≈ [t3.q1[delta=1], t3.q2[delta=1], t3.q1[delta=2], t3.df.dbeta1[2], t3.df.dx_2[1],
               t3.q1[J1=1]] rtol=1e-9
    @test close_to(J, fdjac(e, ks; h=1e-5))
    @test v[1] ≈ twiss(ring; rf_on=false, chrom=1, at=[]).q1[delta=1] rtol=1e-9
      # h terms are complex
    th = twiss(ring; rf_on=false, order=2, cols=["h3000", "h2100"], at=[1, 5])
    @test value([abs(tc.h3000[1]), real(tc.h2100[5]), imag(tc.h2100[5]), abs2(tc.h3000[1])]) ≈
          [abs(th.df.h3000[1]), real(th.df.h2100[2]), imag(th.df.h2100[2]), abs2(th.df.h3000[1])] rtol=1e-10
      # Their values and derivatives are complex, but not as targets
    @test value(tc.h3000[1]) ≈ th.df.h3000[1] rtol=1e-10
    v, J = value_and_jacobian(tc.h3000[1], [@knob(sf.Kn2), @knob(qf.Kn1)])
    vr, Jr = value_and_jacobian([real(tc.h3000[1]), imag(tc.h3000[1])],
                                [@knob(sf.Kn2), @knob(qf.Kn1)])
    @test v ≈ vr[1] + im*vr[2] && J ≈ Jr[1, :] .+ im .* Jr[2, :] && abs(imag(v)) > 1e-3
    @test_throws ErrorException optimize!(vary=[@knob(sf.Kn2)], targets=[tc.h3000[1] == 0])
    @test_throws ErrorException optimize!(vary=[@knob(sf.Kn2)], minimize=sum(abs2, [tc.h3000[1]]))
    hprob = SciBmad.OptimizeProblem(vary=[@knob(sf.Kn2)], minimize=[tc.h3000[1]])
    @test_throws ErrorException value(hprob, [sf.Kn2]) # (an error, not Inf)
      # (abs2 of an h term is real: a sum of squares of complex terms is a value, not residuals)
    hprob = SciBmad.OptimizeProblem(vary=[@knob(sf.Kn2)], minimize=abs2(tc.h3000[1]))
    @test value(hprob, [sf.Kn2])[1] ≈ [abs2(th.df.h3000[1])] rtol=1e-10
      # Their derivatives, also in knobs that change the linear optics (the quadrupole) and the
      # closed orbit (the kicker): the Courant-Snyder map of h depends on the parameters
    e = [real(tc.h3000[1]), imag(tc.h2100[5]), abs(tc.h2200[1]), real(tc.dh2000[1])]
    ks = [@knob(sf.Kn2), @knob(qf.Kn1), @knob(d.L)]
    v, J = value_and_jacobian(e, ks)
    Jfd = fdjac(e, ks; h=1e-5)
    @test all(abs.(J .- Jfd) .<= 1e-5 .* (abs.(Jfd) .+ 1e-3))
    @test abs(J[1,2]) > 1 # (the derivative in the quadrupole was wrong, not small)
    v, J = value_and_jacobian(e, [Knob(hk, :Kn0L)])
    @test all(abs.(J .- fdjac(e, [Knob(hk, :Kn0L)]; h=3e-7)) .<= 1e-5 .* abs.(J))
    t6 = lz_twiss(ring)
    e = [real(t6.h300000[1]), imag(t6.h210000[5]), real(t6.h200010[1])]
    v, J = value_and_jacobian(e, ks)
    @test all(abs.(J .- fdjac(e, ks; h=1e-5)) .<= 1e-5 .* (abs.(J) .+ 1e-3))

      # deriv: the orbit response to the kicker, and its derivative in a quadrupole (second order)
    theta = Knob(hk, :Kn0L)
    R = [deriv(tw.x[i], theta) for i in (1, 5)]
    @test value(R) ≈ vec(fdjac([tw.x[1], tw.x[5]], [theta]; h=1e-7)) rtol=1e-6
    v, J = value_and_jacobian(R, [@knob(qf.Kn1), theta])
    @test v ≈ value(R) rtol=1e-11
    @test isapprox(J, fdjac(R, [@knob(qf.Kn1), theta]; h=1e-5); rtol=1e-5)
      # A matrix of expressions (it was an error): the values in its shape, the Jacobian rows in
      # the order of vec
    M = [deriv(tw.x[1], theta) tw.beta1[5]; tw.x[5] deriv(tw.x[5], theta)]
    vm, Jm = value_and_jacobian(M, [@knob(qf.Kn1), theta])
    vv, Jv = value_and_jacobian(vec(M), [@knob(qf.Kn1), theta])
    @test size(value(M)) == (2, 2) && value(M) == reshape(value(vec(M)), 2, 2)
    @test vm == reshape(vv, 2, 2) && Jm == Jv

      # A context variable behind a deferred expression, lazy functions, a knob in an expression
    qf.Kn1 = DefExpr(c -> c.k1)
    ring.context.k1 = 0.36
    kc = @knob ring.context.k1
    e = [tw.beta1[5]*kc, lazy(() -> ring[1].Bn1),
         lazy((x, y) -> atan(x, y), tw.alpha1[5], tw.beta1[5]), abs(tw.alpha1[5]),
         max(tw.beta1[5], tw.beta2[5]), sqrt(tw.beta1[5])/kc^2]
    v, J = value_and_jacobian(e, [kc])
    @test v[2] == ring[1].Bn1
    @test close_to(J, fdjac(e, [kc]))
      # (qf itself is in no Beamline: its expression is evaluated in DEFAULT_CONTEXT, without k1)
    @test_throws ErrorException value_and_jacobian(tw.q1, [@knob(qf.Kn1)])
    @test_throws ErrorException value_and_jacobian(tw.q1, [kc, Knob(ring.context, :k1)]) # twice
    @test ring.context.k1 === 0.36
    qf.Kn1 = 0.36

      # An open line that starts with the periodic functions of a cell, and with a given map
    cell = Beamline([qf, d, b, qd, d, b]; species_ref=Species("electron"), pc_ref=18e9)
    q3 = Quadrupole(Kn1=0.2, L=0.5)
    line = Beamline([q3, d, qd, d]; species_ref=Species("electron"), pc_ref=18e9)
    tcell = lz_twiss(cell)
    tl = lz_twiss(line; a_initial=tcell.a[1])
    e = [tl.beta1[end], tl.alpha1[end], tl.beta2[3], tl.dx[end], tl.phi1[end], tcell.q1]
    ks = [@knob(qf.Kn1), @knob(qd.Kn1), @knob(q3.Kn1)]
    v, J = value_and_jacobian(e, ks)
    a = twiss(cell, cols=["a"], as_taylor_series=true, at=[1]).a[1]
    t = twiss(line, a_initial=a)
    @test v[1:5] ≈ [t.df.beta1[end], t.df.alpha1[end], t.df.beta2[3], t.df.dx[end], t.df.phi1[end]] rtol=1e-11
    @test close_to(J, fdjac(e, ks))
    tf = lz_twiss(line; a_initial=a)
    e = [tf.beta1[end], tf.alpha2[end]]
    v, J = value_and_jacobian(e, [@knob(q3.Kn1), @knob(qd.Kn1)])
    @test v ≈ [t.beta1[end], t.alpha2[end]] rtol=1e-11
    @test close_to(J, fdjac(e, [@knob(q3.Kn1), @knob(qd.Kn1)]))

      # Tunes and phases with their whole turns, whatever rows are used (6 cells)
    qf6 = Quadrupole(Kn1=1.2, L=0.5)
    qd6 = Quadrupole(Kn1=-1.1, L=0.5)
    cells = Beamline(repeat([qf6, d, b, qd6, d, b], 6); species_ref=Species("electron"),
                     pc_ref=18e9)
    t = twiss(cells)
    t6 = lz_twiss(cells)
    e = [t6.q1, t6.q2, t6.phi1[30] - t6.phi1[3]]
    ref = [t.q1, t.q2, t.df.phi1[findfirst(==(30), t.df.index)] -
           t.df.phi1[findfirst(==(3), t.df.index)]]
    @test ref[1] > 1
    @test value(e) ≈ ref rtol=1e-12
    v, J = value_and_jacobian(e, [@knob(qf6.Kn1), @knob(qd6.Kn1)])
    @test v ≈ ref rtol=1e-11
    @test close_to(J, fdjac(e, [@knob(qf6.Kn1), @knob(qd6.Kn1)]))
    res = optimize!(vary=[@knob(qf6.Kn1), @knob(qd6.Kn1)], targets=[t6.q1 == 1.6, t6.q2 == 1.3])
    t = twiss(cells)
    @test res.converged
    @test t.q1 ≈ 1.6 atol=1e-8
    @test t.q2 ≈ 1.3 atol=1e-8
  end

  @testset "Derivatives at equal tunes and at zero quadrupole strength" begin
      # The straight-section cell of the ring design tutorial at kd = -kf has q1 = q2 = 0.25
      # exactly. MatrixKick tracked the defocusing quadrupole rotated by π/2, which coupled the
      # planes by rounding (5e-15 in the one-turn matrix); at equal tunes that mixed the modes and
      # dβ1/dkf was 5e16 instead of -3.4005 (central differences, smooth)
    @elements begin
      qfs = Quadrupole(L=0.5, Kn1=0.35195746274130874)
      qds = Quadrupole(L=0.5, Kn1=-0.35195746274130874)
      ds1 = Drift(L=0.609)
      ds2 = Drift(L=1.241)
      dsb = Drift(L=5.855)
    end
    sscell = Beamline([qfs, ds1, dsb, ds2, qds, ds1, dsb, ds2]; species_ref=Species("electron"),
                      pc_ref=17.846262612447e9)
    tss = twiss(sscell)
    @test abs(tss.q1 - tss.q2) < 1e-15
    _, J = value_and_jacobian([lz_twiss(sscell).beta1[1]], [@knob(qfs.Kn1), @knob(qds.Kn1)])
    b1(kf, kd) = (qfs.Kn1 = kf; qds.Kn1 = kd; β = twiss(sscell; at=[1]).beta1[1];
                  qfs.Kn1 = 0.35195746274130874; qds.Kn1 = -0.35195746274130874; β)
    h = 1e-7
    @test J[1, 1] ≈ (b1(qfs.Kn1 + h, qds.Kn1) - b1(qfs.Kn1 - h, qds.Kn1))/2h rtol=1e-6
    @test J[1, 2] ≈ (b1(qfs.Kn1, qds.Kn1 + h) - b1(qfs.Kn1, qds.Kn1 - h))/2h rtol=1e-6
      # Knobs on quadrupoles of zero strength, normal and skew (aborted Julia in GTPSA, sqrt(0))
    @elements begin
      qz = Quadrupole(Kn1=0.0, L=0.3)
      qzs = Quadrupole(Ks1=0.0, L=0.3)
      qfz = Quadrupole(Kn1=0.36, L=0.5)
      qdz = Quadrupole(Kn1=-0.36, L=0.5)
      dz = Drift(L=1.0)
      bz = SBend(L=1.2, angle=pi/132)
    end
    zcell = Beamline([qfz, dz, qz, bz, dz, qdz, qzs, dz, bz, dz]; species_ref=Species("electron"),
                     pc_ref=18e9)
    tz = lz_twiss(zcell)
    for (ele, prop) in ((qz, :Kn1), (qzs, :Ks1))
      _, J = value_and_jacobian([tz.q1, tz.beta1[1], tz.c12[1]], [Knob(ele, prop)])
      function f(x)
        setproperty!(ele, prop, x)
        t = twiss(zcell; at=[1], cols=["beta1", "c12"])
        setproperty!(ele, prop, 0.0)
        return [t.q1, t.beta1[1], t.c12[1]]
      end
      fd = (f(1e-6) - f(-1e-6))/2e-6
      @test J[:, 1] ≈ fd rtol=1e-6 atol=1e-9
      @test maximum(abs, J[:, 1]) > 0.1 # (each knob changes something)
    end
  end

  @testset "optimize!" begin
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5)
      sf = Sextupole(Kn2=1.2, L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/132)
      qd = Quadrupole(Kn1=-0.36, L=0.5)
      sd = Sextupole(Kn2=-1.2, L=0.2)
    end
    cell = Beamline([qf, sf, b, d, qd, sd, b, d]; species_ref=Species("electron"), pc_ref=18e9)
    tw = lz_twiss(cell)
    kf, kd = @knob(qf.Kn1), @knob(qd.Kn1)
      # Tunes, checked with an ordinary twiss; undo!
    res = optimize!(vary=[kf, kd], targets=[tw.q1 == 0.2, tw.q2 == 0.15])
    @test res.converged && res.status == "all targets met"
    t = twiss(cell; at=[])
    @test t.q1 ≈ 0.2 atol=1e-8
    @test t.q2 ≈ 0.15 atol=1e-8
    @test res.x == [qf.Kn1, qd.Kn1]
    @test res.solver == GN() && res.maxiter == 50
    @test occursin("Converged (all targets met) with Gauss-Newton", sprint(show, res))
    x_tunes = res.x
    undo!(res)
    @test [qf.Kn1, qd.Kn1] == [0.36, -0.36]
      # The same with knobs given as pairs
    res = optimize!(vary=[qf => :Kn1, qd => :Kn1], targets=[tw.q1 == 0.2, tw.q2 == 0.15])
    @test res.converged && res.x == x_tunes
    undo!(res)
      # Chromaticities (coasting), checked with twiss at order 2
    tc = lz_twiss(cell; rf_on=false)
    res = optimize!(vary=[@knob(sf.Kn2), @knob(sd.Kn2)], targets=[tc.dq1 == 1, tc.dq2 == 1])
    t = twiss(cell; order=2, at=[])
    @test res.converged
    @test t.q1[delta=1] ≈ 1 atol=1e-8
    @test t.q2[delta=1] ≈ 1 atol=1e-8
    undo!(res)
      # A bound stops the optimization with the knob on it
    res = optimize!(vary=[Knob(qf, :Kn1; upper=0.5), kd], targets=[tw.q1 == 0.2, tw.q2 == 0.15])
    @test !res.converged && qf.Kn1 == 0.5 && x_tunes[1] > 0.5
    undo!(res)
      # An inequality that holds moves nothing; one that does not is brought to its limit
    res = optimize!(vary=[kf, kd], targets=[tw.beta1[1] <= 20])
    @test res.converged && res.iterations == 0
      # (the weight makes the residual of the beta function comparable with that of the tune)
    for solver in (LM(), GN())
      res = optimize!(vary=[kf, kd]; solver, targets=[tw.q1 == 0.2,
                      Target(maximum(tw.beta1[:]); upper=6, weight=0.02)])
      t = twiss(cell)
      @test res.converged
      @test t.q1 ≈ 0.2 atol=1e-8
      @test maximum(t.beta1) ≈ 6 atol=1e-6
      undo!(res)
    end
      # More knobs than targets, and more targets than knobs (least squares: the gradient of the
      # squared residuals vanishes there, and not at the start)
    res = optimize!(vary=[kf, kd, @knob(d.L)], targets=[tw.q1 == 0.2, tw.q2 == 0.15])
    @test res.converged && d.L != 0.1
    undo!(res)
    res = optimize!(vary=[kf], targets=[tw.q1 == 0.2, tw.q2 == 0.15])
    @test !res.converged && res.status == "no further improvement possible"
    r, J = SciBmad.residuals_and_jacobian(res.problem, res.x)
    r0, J0 = SciBmad.residuals_and_jacobian(res.problem, res.x0)
    @test sqrt(sum(abs2, J'*r)) < 1e-5*sqrt(sum(abs2, J)*sum(abs2, r))
    @test sqrt(sum(abs2, J0'*r0)) > 0.1*sqrt(sum(abs2, J0)*sum(abs2, r0))
    undo!(res)
      # A step into an unstable lattice is rejected and a shorter one taken (the first step for
      # tunes of 0.49 overshoots: more evaluations than improvements), with both solvers
    for solver in (LM(), GN())
      res = optimize!(vary=[kf, kd]; solver, targets=[tw.q1 == 0.49, tw.q2 == 0.49])
      @test res.converged && length(res.history) < res.evaluations
      undo!(res)
    end
      # The Levenberg-Marquardt method of BatchSolve gives the same tunes
    res = optimize!(vary=[kf, kd], targets=[tw.q1 == 0.2, tw.q2 == 0.15], solver=LM())
    @test res.converged
    @test res.x ≈ x_tunes rtol=1e-7
    undo!(res)
      # Solvers are GN() or LM() (the symbols of match! are errors)
    @test_throws ErrorException optimize!(vary=[kf], targets=[tw.q1 == 0.2], solver=:gn)
      # optimize!(res) continues with the solver and maxiter of res, except those given
    res = optimize!(vary=[kf, kd], targets=[tw.q1 == 0.2, tw.q2 == 0.15],
                    solver=LM(reuse_jacobian=false), maxiter=2)
    @test !res.converged && res.solver == LM(reuse_jacobian=false) && res.maxiter == 2
    @test occursin("with Levenberg-Marquardt", sprint(show, res))
    for (kw, ref) in (((;), (solver=LM(reuse_jacobian=false),)),
                      ((solver=GN(reuse_jacobian=false),), (solver=GN(reuse_jacobian=false),)))
      setknobs!(res.problem, res.x)
      a = optimize!(res; kw...)
      setknobs!(res.problem, res.x)
      b = optimize!(res.problem; ref..., maxiter=2)
      @test all(isequal(getfield(a, f), getfield(b, f))
                for f in (:status, :iterations, :evaluations, :jacobians, :x, :values, :history))
      @test a.solver == b.solver && a.maxiter == b.maxiter == 2
    end
    undo!(res)
      # The Jacobian is kept while the steps do as well as it predicts (default): the same tunes
      # with fewer Jacobians, with both solvers. Without, one is computed after every step
    for solver in (GN, LM)
      res = optimize!(vary=[kf, kd]; solver=solver(), targets=[tw.q1 == 0.2, tw.q2 == 0.15])
      undo!(res)
      full = optimize!(vary=[kf, kd]; solver=solver(reuse_jacobian=false),
                       targets=[tw.q1 == 0.2, tw.q2 == 0.15])
      undo!(full)
      @test res.converged && full.converged
      @test res.x ≈ x_tunes rtol=1e-7
      @test full.x ≈ x_tunes rtol=1e-7
      @test full.jacobians == full.iterations + 1
      @test res.jacobians < full.jacobians
      @test res.jacobians < res.iterations
      @test occursin("evaluations ($(res.jacobians) with derivatives)", sprint(show, res))
    end
      # At a least-squares minimum the trials could only find the rounding of the residuals:
      # continuing a converged optimization ends after the Jacobian, without trials
    lsq = SciBmad.OptimizeProblem(vary=[kf, kd], minimize=sum(abs2, [tw.beta1[1] - 8,
                                  tw.beta2[1] - 12, tw.alpha1[1] - 0.5]))
    res = optimize!(lsq)
    @test res.status == "no further improvement possible"
    @test res.values[1] ≈ value(lsq.minimize[1]) rtol=1e-10 # (the objective, not 0)
    @test res.values[1] > 1e-3
    again = optimize!(lsq; solver=GN(reuse_jacobian=false))
    @test again.evaluations == 1 && again.iterations == 0 && again.x == res.x
    undo!(res)
      # Optimizing the same problem again and again while the lattice changes slowly (here the
      # sextupoles turned on in steps in a ring with misaligned quadrupoles): optimize!(prob)
      # starts from the last Jacobian of prob. With targets that are met, no new Jacobian is
      # needed; a minimum (the orbit at the BPMs, more BPMs than correctors) ends with a new one,
      # unless final_jacobian=false (then it is the minimum according to the kept Jacobian)
    rels = LatElement[]
    rbpms = LatElement[]
    roff = 1e-4 .* [0.8, -1.2, 0.3, 1.5, -0.6, 0.9, -1.1, 0.2, 1.3, -0.4]
    for i in 1:10
      b1, b2 = Marker(), Marker()
      append!(rbpms, [b1, b2])
      append!(rels, [Quadrupole(Kn1=DefExpr(c -> c.kf), L=0.5, x_offset=roff[i]),
                     Sextupole(Kn2=DefExpr(c -> 4.0*c.ks), L=0.2),
                     Multipole(Kn0L=DefExpr(c -> c.kicks[i])), Drift(L=0.2), b1,
                     SBend(L=6.5, angle=pi/10), Drift(L=0.2),
                     Quadrupole(Kn1=DefExpr(c -> c.kd), L=0.5),
                     Sextupole(Kn2=DefExpr(c -> -6.0*c.ks), L=0.2), b2, Drift(L=0.2),
                     SBend(L=6.5, angle=pi/10), Drift(L=0.2)])
    end
    rring = Beamline(rels; species_ref=Species("electron"), pc_ref=18e9)
    rring.context.kicks = zeros(10)
    rring.context.kf = 0.36
    rring.context.kd = -0.36
    tr = lz_twiss(rring)
    ks_steps = 0.2:0.2:1.0
    mktunes() = SciBmad.OptimizeProblem(vary=[@knob(rring.context.kf), @knob(rring.context.kd)],
                                        targets=[tr.q1 == 2.31, tr.q2 == 2.27])
    mkorbit() = SciBmad.OptimizeProblem(vary=[@knob(rring.context.kicks)],
                                        minimize=sum(abs2, [tr.x[b] for b in rbpms]))
    function run_steps(mk, same; kw...)
      rring.context.kicks = zeros(10)
      rring.context.kf = 0.36
      rring.context.kd = -0.36
      prob = mk()
      results = [(rring.context.ks = s; optimize!(same ? prob : mk(); kw...)) for s in ks_steps]
      return sum(r.jacobians for r in results), results
    end
    nfresh, fresh = run_steps(mktunes, false)
    nsame, same = run_steps(mktunes, true)
    @test all(r.converged for r in same)
    @test nsame < nfresh/3
    nfresh, fresh = run_steps(mkorbit, false)
    nsame, same = run_steps(mkorbit, true)
    nloose, loose = run_steps(mkorbit, true; solver=GN(final_jacobian=false))
    @test all(r.status == "no further improvement possible" for r in [fresh; same; loose])
    @test all(isapprox(a.history[end], b.history[end]; rtol=1e-8) for (a, b) in zip(fresh, same))
    @test all(isapprox(a.history[end], b.history[end]; rtol=1e-8) for (a, b) in zip(fresh, loose))
      # (the counts at the end of a converged optimization depend on rounding, and so on the
      # hardware: 3 of 13 on arm64 and x86-64 under Rosetta, 6 of 12 on the Windows CI runner;
      # without the cache arm64 needs 6, so the cache itself is checked with the tunes above)
    @test nloose < 2nfresh/3
      # (Levenberg-Marquardt: the same, with BatchSolve's initial Jacobian and final_jac)
    nfresh, fresh = run_steps(mkorbit, false; solver=LM())
    nloose, loose = run_steps(mkorbit, true; solver=LM(final_jacobian=false))
    @test all(isapprox(a.history[end], b.history[end]; rtol=1e-8) for (a, b) in zip(fresh, loose))
    @test nloose <= nfresh # (6 of 11 on arm64, 9 and 10 of 12 on the x86-64 CI runners)
    rring.context.ks = 0.0
      # A sum of squares as the objective; its value is the last entry of values
    res = optimize!(vary=[kf, kd], minimize=sum(abs2, [tw.beta1[1] - 8, tw.beta2[1] - 12]))
    t = twiss(cell; at=[1])
    @test t.beta1[1] ≈ 8 atol=1e-6
    @test t.beta2[1] ≈ 12 atol=1e-6
    @test res.converged && length(res.values) == 1
    @test occursin("sum(abs2, [beta1[qf#1] - 8, beta2[qf#1] - 12])", sprint(show, res))
    undo!(res)
      # c*sum(abs2, e) (also abs2(e), and e/c) has the residuals √c e: the same steps, with the
      # sum of squares c times as large
    e = [tw.beta1[1] - 8, tw.beta2[1] - 12]
    x0 = [qf.Kn1, qd.Kn1]
    scaled = [(4*sum(abs2, e), sum(abs2, e), 2.0), (sum(abs2, e)*4, sum(abs2, e), 2.0),
              (sum(abs2, e)/4, sum(abs2, e), 0.5), (2*(2*sum(abs2, e)), sum(abs2, e), 2.0),
              (3*abs2(e[1]), abs2(e[1]), sqrt(3))]
    for (obj, obj1, w) in scaled
      p = SciBmad.OptimizeProblem(vary=[kf, kd], minimize=obj)
      p1 = SciBmad.OptimizeProblem(vary=[kf, kd], minimize=obj1)
      @test SciBmad.residuals(p, x0) == w .* SciBmad.residuals(p1, x0)
      @test SciBmad.penalty(p, x0) ≈ w^2*SciBmad.penalty(p1, x0) rtol=1e-14
      @test only(value(p, x0)[1]) ≈ w^2*only(value(p1, x0)[1]) rtol=1e-14
    end
    @test optimize!(vary=[kf, kd], minimize=4*sum(abs2, e), maxiter=0).values[1] ≈
          4*value(sum(abs2, e)) rtol=1e-14
    res4 = optimize!(vary=[kf, kd], minimize=4*sum(abs2, e))
    undo!(res4)
    res1 = optimize!(vary=[kf, kd], minimize=sum(abs2, e))
    undo!(res1)
    @test res4.x ≈ res1.x rtol=1e-12
      # GN and LM minimize one sum of squares: several objectives, or one that is not a sum of
      # squares, are errors (before anything is changed)
    for solver in (GN(), LM()), minimize in (e, [sum(abs2, e), abs2(e[1])], tw.beta1[1],
                                              -sum(abs2, e), sum(abs2, e) + 1, sum(abs, e),
                                              0*sum(abs2, e), sum(abs2, e)*Inf)
      @test_throws ErrorException optimize!(vary=[kf, kd]; minimize, solver)
      @test [qf.Kn1, qd.Kn1] == x0
    end
    @test_throws ErrorException SciBmad.penalty(SciBmad.OptimizeProblem(vary=[kf], minimize=e),
                                                [0.36])
    @test_throws ErrorException SciBmad.OptimizeProblem(vary=[kf])
    @test_throws ErrorException SciBmad.OptimizeProblem(vary=[kf], minimize=[1.0])
      # The functions for other optimizers. value: the objectives and g = weight*(distance -
      # tol) per target (met where g <= 0), Inf where the lattice is unstable
    prob = SciBmad.OptimizeProblem(vary=[kf, kd], targets=[tw.q1 == 0.2,
                                   Target(tw.q2; lower=0.15, tol=1e-6, weight=2)])
    @test x0 == prob.x && prob.lower == [-Inf, -Inf] && prob.upper == [Inf, Inf]
    q = value([tw.q1, tw.q2])
    f, g = value(prob, x0)
    @test isempty(f) && g == [abs(q[1] - 0.2) - 1e-8, 2*(0.15 - q[2] - 1e-6)]
    @test all(>(0), g)
    @test all(<=(0), value(prob, x_tunes)[2])
    @test SciBmad.penalty(prob, x0) ≈ sum(abs2, SciBmad.residuals(prob, x0))
    @test SciBmad.residuals(prob, x0) == [q[1] - 0.2, 2*(q[2] - 0.15)]
    @test SciBmad.penalty(prob, [50.0, 50.0]) == Inf # unstable
    @test value(prob, [50.0, 50.0]) == (Float64[], [Inf, Inf])
    @test SciBmad.penalty(prob, x_tunes) < 1e-15
    setknobs!(prob, x0)
    @test [qf.Kn1, qd.Kn1] == x0
      # Several objectives are values of their own
    mprob = SciBmad.OptimizeProblem(vary=[kf, kd], targets=[tw.q1 == 0.2],
                                    minimize=[tw.beta1[1], -tw.beta2[1]])
    f, g = value(mprob, x0)
    @test f ≈ [1, -1] .* value([tw.beta1[1], tw.beta2[1]]) rtol=1e-14
    @test g[1] ≈ value(prob, x0)[2][1] rtol=1e-14
    @test occursin("2 objectives", sprint(show, mprob))
    @test value(mprob, [50.0, 50.0]) == ([Inf, Inf], [Inf])
    setknobs!(prob, x0)
      # Vectors of targets
    @test (tw.beta1["q*"] <= 30) isa Vector{Target}
    @test length(tw.dx[[1, 5]] == [1.0, 2.0]) == 2
      # >= gives the same targets as Target (through Base's a >= b = b <= a: no methods of >=
      # with a number on the right, which invalidated all compiled >=(::Any, ::Int))
    tf(t) = (objectid(t.expr), t.lower, t.upper, t.atol, t.rtol, t.weight, t.name)
    @test tf(tw.q1 >= 0.2) == tf(Target(tw.q1; lower=0.2)) == tf(0.2 <= tw.q1)
    @test tf(0.3 >= tw.q1) == tf(Target(tw.q1; upper=0.3))
    @test tf.(tw.beta1["q*"] >= 3) == tf.(Target.(collect(tw.beta1["q*"]); lower=3)) ==
          tf.(tw.beta1["q*"] .>= 3)
    @test_throws ErrorException optimize!(vary=[kf], targets=[[tw.q1, tw.q2] == [0.2, 0.1]])
    @test_throws ErrorException optimize!(vary=[kf, Knob(qf, :Kn1)], targets=[tw.q1 == 0.2])
      # Tolerances: met within max(atol, rtol*|c|), c the goal or the violated bound; tol is atol
    @test (tw.q1 == 0.2).atol == 1e-8 && (tw.q1 == 0.2).rtol == 0
    @test Target(tw.q1, 0.2; tol=1e-6).atol == 1e-6
    @test_throws ErrorException Target(tw.q1, 0.2; tol=1e-6, atol=1e-6)
    rprob = SciBmad.OptimizeProblem(vary=[kf, kd], targets=[Target(tw.q1, 0.2; rtol=1e-3),
                                    Target(tw.q2; lower=0.15, atol=1e-6, rtol=1e-2, weight=2)])
    @test value(rprob, x0)[2] == [abs(q[1] - 0.2) - 2e-4, 2*(0.15 - q[2] - 1.5e-3)]
    setknobs!(rprob, x0)
      # Met targets do not end the optimization: the result does not depend on the tolerances,
      # and is at round-off
    for solver in (GN(), LM())
      res = optimize!(vary=[kf, kd]; solver, targets=[tw.q1 == 0.2, tw.q2 == 0.15])
      x = res.x
      @test res.converged && res.status == "all targets met"
      @test abs(res.values[1] - 0.2) < 1e-14 && abs(res.values[2] - 0.15) < 1e-14
      undo!(res)
      res = optimize!(vary=[kf, kd]; solver, targets=[Target(tw.q1, 0.2; atol=0, rtol=1e-3),
                                                     Target(tw.q2, 0.15; atol=0, rtol=1e-3)])
      @test res.converged && res.status == "all targets met" && res.x == x
      @test !occursin("NO", sprint(show, res))
      undo!(res)
    end
      # The display names an element given as a keyword argument
    @test sprint(show, lz_twiss(cell; start=qd)) ==
          "TwissExpr of a Beamline with 8 elements (start=qd)"
  end

  @testset "Orbit-only twiss" begin
      # With only orbit columns (and for a coasting beam their δ-derivatives) the rows only need
      # factorise_a0: the columns and the summary are bitwise those of the full path (a column
      # more). A wrong a0 at the rows (that of the start) fails 15 of 18 such comparisons
    flat(x::TPS) = [x[i] for i in 0:GTPSA.numcoefs(x)-1]
    flat(x::SciBmad.AmplitudeDependentValue) = flat(x.taylor_series)
    flat(x::AbstractArray) = map(flat, x)
    flat(x) = x
    function same(bl; cols, kw...)
      to = twiss(bl; cols, kw...)
      tf = twiss(bl; cols=vcat(cols, ["beta1"]), kw...)
      return all(isequal(flat(collect(to.df[!, c])), flat(collect(tf.df[!, c]))) for c in cols) &&
             all(isequal(flat(to.summ.sdict[k]), flat(v)) for (k, v) in tf.summ.sdict)
    end
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5, y_offset=2e-5)
      qd = Quadrupole(Kn1=-0.33, L=0.5, Ks1=1e-3, x_offset=1e-4)
      sf = Sextupole(Kn2=1.2, L=0.2, x_offset=5e-5)
      sd = Sextupole(Kn2=-1.1, L=0.2, tilt=0.1)
      d = Drift(L=0.4)
      b = SBend(L=1.2, angle=pi/132)
      rf = RFCavity(L=1e-2, voltage=3e7, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition)
    end
    ring = Beamline([qf, sf, d, b, d, qd, sd, d, b, d]; species_ref=Species("electron"),
                    pc_ref=3e9)
    ringrf = Beamline([qf, sf, d, b, d, qd, sd, d, b, d, rf]; species_ref=Species("electron"),
                      pc_ref=3e9)
    orb = ["x", "px", "y", "py", "pz"]
    @test same(ring; cols=vcat(orb, ["dx", "dpy", "dx_2"]), chrom=1)
    @test same(ring; cols=orb, order=3, at=[3, 7])
    @test same(ring; cols=vcat(orb, ["dx"]), delta0=1e-4, chrom=1)
    @test same(ringrf; cols=vcat(orb, ["z", "a0"]), order=2)
    a = twiss(ring; cols=["a"], as_taylor_series=true, at=[1]).a[1]
    line = Beamline([qf, d, qd, d, sf, d, qd]; species_ref=Species("electron"), pc_ref=3e9)
    @test same(line; cols=orb, a_initial=a)
    D = Descriptor(6, 2; np=2, po=2, ko=2, to=2, no=[1, 1, 1, 1, 1, 2, 2, 2])
    k = prms(D)
    qf.Kn1 = 0.36 + k[1]
    qd.x_offset = 1e-4 + k[2]
    @test same(ring; cols=vcat(orb, ["dx"]), tpsa=D)
    scalarize!(qf)
    scalarize!(qd)
    D = Descriptor(6, 1; np=2, to=1, no=[1, 1, 1, 1, 1, 1, 1, 1])
    k = prms(D)
    qf.Kn1 = 0.36 + k[1]
    qd.x_offset = 1e-4 + k[2]
    @test same(ringrf; cols=vcat(orb, ["z"]), tpsa=D)
    scalarize!(qf)
    scalarize!(qd)
      # For a coasting beam z and a0 take the full path (the canonisation of factorise changes
      # their dependence on δ)
    @test !SciBmad._orbit_col("z", true) && !SciBmad._orbit_col("a0", true)
    @test SciBmad._orbit_col("z", false) && SciBmad._orbit_col("dx_2", true)
    @test !SciBmad._orbit_col("dx", false) && !SciBmad._orbit_col("beta1", true)
  end

  @testset "Orbit-only twiss with radiation damping and parameters" begin
      # The orbit only needs a0, which the canonization does not change: with radiation damping
      # and parameters twiss computes it, and the summary values. Against the closed orbit and the
      # tunes and damping with radiation (order 1) and the central differences of them in the
      # strength of a corrector (of the tunes: in a quadrupole); also through TwissExpr
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5)
      qd = Quadrupole(Kn1=-0.33, L=0.5)
      kick = Multipole(Kn0L=1e-5)
      d = Drift(L=0.4)
      b = SBend(L=1.2, angle=pi/132)
      rf = RFCavity(L=1e-2, voltage=3e7, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition)
    end
    ring = Beamline([qf, kick, d, b, d, qd, d, b, d, rf]; species_ref=Species("electron"),
                    pc_ref=3e9)
    for ele in ring.line
      ele.rad_damping = true
    end
    tw0 = twiss(ring; cols=["x", "pz"])
    @test maximum(abs, tw0.pz) > 1e-5 # (the energy changes along the ring)
    D = Descriptor(6, 2; np=1, po=2, ko=2, to=2, no=[2, 2, 2, 2, 2, 2, 1]) # (as TwissExpr: one knob)
    k = prms(D)
    kick.Kn0L = 1e-5 + k[1]
    tw = twiss(ring; cols=["x", "pz"], tpsa=D)
    scalarize!(kick)
    dq = Dict(q => getterm(getproperty(tw, q), as_taylor_series=true)[[0, 0, 0, 0, 0, 0, 1]]
              for q in (:q1, :q2, :q3, :damp1))
    for q in (:q1, :q2, :q3, :damp1, :damp2, :damp3)
      @test scalar(getproperty(tw, q).taylor_series) ≈ getproperty(tw0, q) rtol=1e-9 atol=1e-14
    end
    @test scalar.(tw.x) ≈ tw0.x atol=1e-15
    @test scalar.(tw.pz) ≈ tw0.pz atol=1e-15
    h = 1e-7
    kick.Kn0L = 1e-5 + h
    twp = twiss(ring; cols=["x"])
    kick.Kn0L = 1e-5 - h
    twm = twiss(ring; cols=["x"])
    xp, xm = twp.x, twm.x
    kick.Kn0L = 1e-5
    for q in (:q1, :q2, :q3)
      @test dq[q] ≈ (getproperty(twp, q) - getproperty(twm, q))/(2h) atol=1e-7
    end
    dx = [t[[0, 0, 0, 0, 0, 0, 1]] for t in tw.x]
    @test dx ≈ (xp .- xm) ./ (2h) rtol=1e-6
    te = lz_twiss(ring)
    v, J = SciBmad.value_and_jacobian([te.x[qd]], [@knob(kick.Kn0L)])
    @test v[1] ≈ tw0.x[qd] atol=1e-15
    @test J[1, 1] ≈ dx[ring[qd].beamline_index] rtol=1e-10
  end

  @testset "Transfer matrix r11 ... r66 and one-turn matrix m11 ... m66" begin
      # r_ik = ∂z_i/∂z_k from the start of the table, against central differences of tracking (to
      # their error, ~1e-9 in the z row); with parameters and δ around the fixed point for them
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5, y_offset=2e-5)
      qd = Quadrupole(Kn1=-0.33, L=0.5, Ks1=1e-3, x_offset=1e-4)
      sf = Sextupole(Kn2=1.2, L=0.2, x_offset=5e-5)
      d = Drift(L=0.4)
      b = SBend(L=1.2, angle=pi/132)
      rf = RFCavity(L=1e-2, voltage=3e7, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition)
    end
    ring = Beamline([qf, sf, d, b, d, qd, d, b, d]; species_ref=Species("electron"), pc_ref=3e9)
    ringrf = Beamline([qf, sf, d, b, d, qd, d, b, d, rf]; species_ref=Species("electron"),
                      pc_ref=3e9)
    rc = ["r$i$k" for i in 1:6 for k in 1:6]
    orb = ["x", "px", "y", "py", "z", "pz"]
    rmat(tw, p, l) = [getproperty(tw, Symbol("$p$i$k"))[l] for i in 1:6, k in 1:6]
    rmat(tw, l) = rmat(tw, "r", l)
    function fdmat(bl, v, l; start=1, h=1e-6, kw...)
      M = zeros(6, 6)
      for k in 1:6
        vp = copy(v); vp[k] += h
        vm = copy(v); vm[k] -= h
        rp = track(bl; v0=reshape(vp, 1, 6), n_turns=1, at=[l], start, kw...)
        rm = track(bl; v0=reshape(vm, 1, 6), n_turns=1, at=[l], start, kw...)
        M[:, k] = (rp.v[turn=1, particle=1] .- rm.v[turn=1, particle=1]) ./ 2h
      end
      return M
    end
    near(R, F) = all(abs.(R .- F) .<= 1e-8 .+ 1e-6 .* abs.(F))
    for (bl, kw) in ((ring, (rf_on=false,)), (ringrf, (;)))
      tw = twiss(bl; cols=vcat(rc, orb))
      v = [getproperty(tw, Symbol(c))[1] for c in orb]
      @test all(near(rmat(tw, l), fdmat(bl, v, l; kw...)) for l in (4, 6, 8))
    end
    tw = twiss(ring; chrom=1, cols=vcat(rc, orb)) # (mixed orders)
    v = [getproperty(tw, Symbol(c))[1] for c in orb]
    @test near(rmat(tw, 8), fdmat(ring, v, 8; rf_on=false))
    a = twiss(ring; cols=["a"], as_taylor_series=true, at=[1]).a[1]
    line = Beamline([qf, d, qd, d, sf, d, b]; species_ref=Species("electron"), pc_ref=3e9)
    tl = twiss(line; a_initial=a, cols=vcat(rc, orb))
    v = [getproperty(tl, Symbol(c))[1] for c in orb]
    @test near(rmat(tl, 7), fdmat(line, v, 7; rf_on=false))
    J = zeros(6, 6)
    for i in 1:3
      J[2i-1, 2i] = 1
      J[2i, 2i-1] = -1
    end
    R = rmat(twiss(ringrf; cols=rc), 10)
    @test maximum(abs, R'*J*R - J) < 1e-13
      # The derivative in a strength (the orbit moves with it: qd is offset, sf feeds down)
    D = Descriptor(6, 2; np=1, po=2, ko=2, to=2, no=[1, 1, 1, 1, 1, 1, 1])
    k = prms(D)
    qf.Kn1 = 0.36 + k[1]
    dr12 = twiss(ring; tpsa=D, cols=["r12"], at=[6]).r12[6][[0, 0, 0, 0, 0, 0, 1]]
    scalarize!(qf)
    h = 1e-6
    r12(kq) = (qf.Kn1 = kq; twiss(ring; cols=["r12"], at=[6]).r12[6])
    fd = (r12(0.36 + h) - r12(0.36 - h))/2h
    qf.Kn1 = 0.36
    @test dr12 ≈ fd rtol=1e-7
    te = lz_twiss(ring)
    @test value_and_jacobian([te.r12[6]], [@knob(qf.Kn1)])[2][1] ≈ fd rtol=1e-7
      # The dependence on δ of a coasting beam (also with the variables at lower order)
    for kw in ((chrom=1,), (order=2, chrom=1)), c in ("r11", "r12", "r16", "r56")
      s = getproperty(twiss(ring; kw..., cols=[c], at=[6], as_taylor_series=true),
                      Symbol(c))[6][[0, 0, 0, 0, 0, 1]]
      rd(d0) = getproperty(twiss(ring; cols=[c], at=[6], delta0=d0), Symbol(c))[6]
      @test s ≈ (rd(h) - rd(-h))/2h rtol=1e-6 atol=1e-9
    end

      # m11 ... m66: the one-turn matrix at the row, against one turn of tracking from the row
      # around to it (turn 2 at the row with `start` at it); a coasting beam's z slips per turn
    mc = ["m$i$k" for i in 1:6 for k in 1:6]
    function fdturn(bl, v, l; kw...)
      M = zeros(6, 6)
      for k in 1:6
        vp = copy(v); vp[k] += h
        vm = copy(v); vm[k] -= h
        rp = track(bl; v0=reshape(vp, 1, 6), n_turns=2, at=[l], start=l, kw...)
        rm = track(bl; v0=reshape(vm, 1, 6), n_turns=2, at=[l], start=l, kw...)
        M[:, k] = (rp.v[turn=2, particle=1] .- rm.v[turn=2, particle=1]) ./ 2h
      end
      return M
    end
    for (bl, tkw, kw) in ((ring, (;), (rf_on=false,)), (ringrf, (;), (;)),
                          (ring, (chrom=1,), (rf_on=false,)))
      tw = twiss(bl; tkw..., cols=vcat(mc, orb))
      v = [getproperty(tw, Symbol(c))[6] for c in orb]
      @test near(rmat(tw, "m", 6), fdturn(bl, v, 6; kw...))
    end
    rend(tw) = [getproperty(tw, Symbol("r$i$k"))[end] for i in 1:6, k in 1:6]
    tw = twiss(ring; cols=vcat(mc, rc))
    @test maximum(abs, rmat(tw, "m", 1) .- rend(tw)) < 1e-13
    cell = [qf, sf, d, b, d, qd, d, b, d]
    ring2 = Beamline(vcat(cell, cell); species_ref=Species("electron"), pc_ref=3e9)
    tp = twiss(ring2; stop=10, cols=vcat(mc, rc)) # (the first cell, periodic by itself)
    @test maximum(abs, rmat(tp, "m", 1) .- rend(tp)) < 1e-13 && rmat(tp, "m", 1) ≈ rend(tw)
    qf.Kn1 = 0.36 + k[1]
    dm12 = twiss(ring; tpsa=D, cols=["m12"], at=[6]).m12[6][[0, 0, 0, 0, 0, 0, 1]]
    scalarize!(qf)
    m12(kq) = (qf.Kn1 = kq; twiss(ring; cols=["m12"], at=[6]).m12[6])
    fd = (m12(0.36 + h) - m12(0.36 - h))/2h
    qf.Kn1 = 0.36
    @test dm12 ≈ fd rtol=1e-7
    @test value_and_jacobian([te.m12[6]], [@knob(qf.Kn1)])[2][1] ≈ fd rtol=1e-7
    for c in ("m11", "m16", "m52", "m56")
      s = getproperty(twiss(ring; chrom=1, cols=[c], at=[6], as_taylor_series=true),
                      Symbol(c))[6][[0, 0, 0, 0, 0, 1]]
      md(d0) = getproperty(twiss(ring; cols=[c], at=[6], delta0=d0), Symbol(c))[6]
      @test s ≈ (md(h) - md(-h))/2h rtol=1e-6 atol=1e-9
    end
    @test_throws ErrorException twiss(line; a_initial=a, cols=["m11"]) # (needs a periodic table)
  end

  @testset "Knobs on vectors, function knobs, display of many knobs" begin
      # A vector variable of the context is one knob per entry: the same values, derivatives and
      # match as two variables, and the vector itself is the same afterwards
    @elements begin
      qf = Quadrupole(Kn1=DefExpr(c -> c.k[1]), L=0.5)
      qd = Quadrupole(Kn1=DefExpr(c -> c.k[2]), L=0.5)
      d = Drift(L=1.0)
      b = SBend(L=1.2, angle=pi/132)
    end
    vring = Beamline([qf, d, b, qd, d, b]; species_ref=Species("electron"), pc_ref=18e9)
    vring.context.k = [0.36, -0.36]
    @elements begin
      qf2 = Quadrupole(Kn1=DefExpr(c -> c.kf), L=0.5)
      qd2 = Quadrupole(Kn1=DefExpr(c -> c.kd), L=0.5)
    end
    sring = Beamline([qf2, d, b, qd2, d, b]; species_ref=Species("electron"), pc_ref=18e9)
    sring.context.kf = 0.36
    sring.context.kd = -0.36
    tv = lz_twiss(vring)
    ts = lz_twiss(sring)
    k = vring.context.k
    kv = @knob vring.context.k
    @test [x.name for x in SciBmad._knobs([kv])] == ["k[1]", "k[2]"]
    v, J = value_and_jacobian([tv.q1, tv.beta1[4]], [kv])
    vs, Js = value_and_jacobian([ts.q1, ts.beta1[4]], [@knob(sring.context.kf),
                                                        @knob(sring.context.kd)])
    @test v == vs && J == Js
    @test vring.context.k === k && k == [0.36, -0.36]
    @test value_and_jacobian([tv.q1], [@knob(vring.context.k[2])])[2] == J[1:1, 2:2]
    @test value_and_jacobian([tv.q1], [vring.context => :k])[2] == J[1:1, :]
    ka = Any[0.36, -0.36] # (a vector that could hold the Taylor series is not written)
    vring.context.k = ka
    @test value_and_jacobian([tv.q1, tv.beta1[4]], [kv]) == (v, J)
    @test vring.context.k === ka && all(x -> x isa Float64, ka)
    vring.context.k = k
    res = optimize!(vary=[kv], targets=[tv.q1 == 0.07, tv.q2 == 0.06])
    ress = optimize!(vary=[@knob(sring.context.kf), @knob(sring.context.kd)],
                     targets=[ts.q1 == 0.07, ts.q2 == 0.06])
    @test res.converged && res.x == ress.x
    @test vring.context.k === k && k == ress.x
    @test occursin("k[2]", sprint(show, res))
    @test_throws ErrorException value(deriv(tv.q1, kv)) # (one entry, not the vector)

      # The display in the REPL shows as many knobs as fit, print shows all of them
    vring.context.c = zeros(40)
    prob = SciBmad.OptimizeProblem(vary=[@knob(vring.context.c)], targets=[tv.q1 == 0.07])
    r = OptimizeResult(prob, true, "all targets met", 0, 1, 1, 0.0, zeros(40), zeros(40), [0.07],
                       [0.0], GN(), 50)
    full = sprint(print, r)
    short = sprint(show, MIME"text/plain"(), r; context=(:limit=>true, :displaysize=>(20, 80)))
    @test occursin("c[40]", full) && !occursin("more", full)
    @test !occursin("c[40]", short) && occursin("more", short) && count('\n', short) <= 20
    @test sprint(show, MIME"text/plain"(), r) == full # (not limited)

      # A function knob may set element parameters: they are numbers again afterwards
    @elements begin
      qa = Quadrupole(Kn1=0.36, L=0.5)
      qb = Quadrupole(Kn1=0.36, L=0.5)
      qc = Quadrupole(Kn1=-0.36, L=0.5)
    end
    fring = Beamline([qa, d, qc, d, qb, d, qc, d]; species_ref=Species("electron"), pc_ref=18e9)
    fam = Knob(() -> qa.Kn1, v -> (qa.Kn1 = v; qb.Kn1 = v); name="qa and qb")
    v, J = value_and_jacobian([lz_twiss(fring).q1], [fam])
    @test qa.Kn1 isa Float64 && qb.Kn1 isa Float64
    @test twiss(fring).q1 ≈ v[1] rtol=1e-13 # (plain twiss runs: it aborted Julia before)
  end

  @testset "Chromatic and parametric functions with a parameter dependent closed orbit" begin
      # With phase space variables below the maximum order (chrom above order, or GTPSA parameters
      # with the variables at order 1), the one-turn map around the closed orbit lacks the terms
      # (x^2, ...) that the dependence of the fixed point on δ or on a parameter turns into terms of
      # lower order, so the fixed point is refined by tracking it. A coupled cell with sextupoles
      # and dispersion at its start: chrom=n equals order=n, the chromaticities equal differences
      # of the mode tunes of tracked one-turn matrices around the closed orbits at ±δ, and the
      # derivative of a tune in a quadrupole strength with a kicked orbit equals a difference
    qf = Quadrupole(Kn1=0.36, L=0.5)
    hk = HKicker(Kn0L=2e-4)
    bl = Beamline([qf, Sextupole(Kn2=1.2, L=0.2), SBend(L=1.2, angle=pi/132), Drift(L=0.1),
                   Quadrupole(Kn1=-0.36, L=0.5, tilt=0.02), Sextupole(Kn2=-1.2, L=0.2),
                   SBend(L=1.2, angle=pi/132), Drift(L=0.1), hk];
                  species_ref=Species("electron"), pc_ref=18e9)
    cols = ["dbeta1", "dbeta2", "dalpha1", "dc12", "dx_2", "w1", "dx"]
    tc = twiss(bl; chrom=1, cols=cols)
    to = twiss(bl; tpsa=Descriptor(6, 2), cols=cols)
    @test abs(tc.dx[1]) > 1 # dispersion at the start
    for c in cols
      @test tc.df[!, c] ≈ to.df[!, c] rtol=1e-9
    end
    @test [tc.q1[delta=1], tc.q2[delta=1]] ≈ [to.q1[delta=1], to.q2[delta=1]] rtol=1e-10
    t3 = twiss(bl; chrom=2, cols=["dbeta1_2", "dx_3"], at=[1, 5])
    o3 = twiss(bl; tpsa=Descriptor(6, 3), cols=["dbeta1_2", "dx_3"], at=[1, 5])
    @test t3.df.dbeta1_2 ≈ o3.df.dbeta1_2 rtol=1e-9
    @test t3.df.dx_3 ≈ o3.df.dx_3 rtol=1e-9
    @test [t3.q1[delta=2], t3.q2[delta=2]] ≈ [o3.q1[delta=2], o3.q2[delta=2]] rtol=1e-9
      # From the one-turn matrix around the closed orbit, by differences (its variables have names
      # not used below: a function in a testset shares the testset's variables)
    function mode_tunes(delta)
      mt_co = find_closed_orbit(bl; v0=[0. 0. 0. 0. 0. delta]).v0
      mt_M = zeros(4, 4)
      for mt_j in 1:4
        mt_vp = copy(mt_co)
        mt_vp[1,mt_j] += 1e-6
        mt_vm = copy(mt_co)
        mt_vm[1,mt_j] -= 1e-6
        mt_M[:,mt_j] = (track(bl; v0=mt_vp).data.v[1,1:4,1,end] .-
                        track(bl; v0=mt_vm).data.v[1,1:4,1,end]) ./ 2e-6
      end
      return sort(filter(>(0), angle.(SciBmad.LinearAlgebra.eigvals(mt_M)) ./ 2pi))
    end
    @test mode_tunes(0.0) ≈ sort([tc.q1[], tc.q2[]]) rtol=1e-8
    chroms = (mode_tunes(1e-4) .- mode_tunes(-1e-4)) ./ 2e-4
    @test chroms ≈ [tc.q2[delta=1], tc.q1[delta=1]] rtol=1e-5 # (q2 is the lower tune)
    @test abs(chroms[1] - chroms[2]) > 0.01
      # delta0: the functions around the closed orbit at δ (the map is tracked at δ, also with
      # higher orders), against tracking and against the expansion in δ from δ = 0
    co = find_closed_orbit(bl; v0=[0. 0. 0. 0. 0. 1e-4]).v0
    o4 = twiss(bl; tpsa=Descriptor(6, 4), cols=["dx_2", "dx_3"], at=[1])
    for kw in ((;), (order=2,), (chrom=1,))
      td = twiss(bl; delta0=1e-4, cols=["x", "px", "pz", "dx"], at=[1], kw...)
      @test sort([td.q1[], td.q2[]]) ≈ mode_tunes(1e-4) rtol=1e-8
      @test [td.x[1], td.px[1], td.pz[1]] ≈ [co[1], co[2], 1e-4] rtol=1e-11
      @test td.dx[1] ≈ tc.dx[1] + 1e-4*o4.dx_2[1] + 0.5e-8*o4.dx_3[1] rtol=1e-9
    end
    td = twiss(bl; delta0=1e-4, chrom=1, at=[])
    @test td.q1[delta=1] ≈ o4.q1[delta=1] + 1e-4*o4.q1[delta=2] + 0.5e-8*o4.q1[delta=3] rtol=1e-8
    @test abs(mode_tunes(1e-4)[2] - mode_tunes(0.0)[2]) > 1e-6
      # A parameter that moves the closed orbit, with the variables at order 1
    f() = (t = twiss(bl; at=[]); [t.q1, t.q2])
    qf.Kn1 = 0.36 + 1e-6
    fp = f()
    qf.Kn1 = 0.36 - 1e-6
    fm = f()
    D = Descriptor(6, 2; np=1, to=2, no=[1, 1, 1, 1, 1, 1, 1])
    qf.Kn1 = 0.36 + prms(D)[1]
    tp = twiss(bl; tpsa=D, at=[])
    @test [grad(tp.q1)[1], grad(tp.q2)[1]] ≈ (fp .- fm) ./ 2e-6 rtol=1e-7
  end

  @testset "Twiss table indexed with locations" begin
      # A column of the table is indexed with locations exactly as a TwissExpr (an integer is a
      # beamline index) and gives the values of the rows of the table there (found here by hand
      # from its index column); it iterates and broadcasts over all rows. The chromaticities
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5)
      sf = Sextupole(Kn2=1.2, L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/132, n_steps=3)
      qd = Quadrupole(Kn1=-0.36, L=0.5)
    end
    cell = Beamline([qf, sf, b, d, qd, b, d]; species_ref=Species("electron"), pc_ref=18e9)
    tw = twiss(cell)
    te = lz_twiss(cell)
    df = tw.df
    rows_of(i) = findall(==(i), df.index) # the rows of element i, in the order of its steps
    first_row(i) = first(rows_of(i))
    @test collect(tw.beta1) == df.beta1 && maximum(tw.beta1) == maximum(df.beta1)
    @test tw.beta1 == df.beta1 && tw.beta1 ≈ twiss(cell; cols=["beta1"]).beta1
    @test tw.dx ./ tw.beta1 == df.dx ./ df.beta1 && length(tw.beta1) == size(df, 1)
    @test tw.beta1[4] == df.beta1[first_row(4)] != df.beta1[4] # a beamline index, not a row
    @test tw.beta1[qd] == df.beta1[first_row(5)] && tw.beta1[[qd]] == [tw.beta1[qd]]
    @test tw.beta1[qd, :exit] == tw.beta1[5, :exit] == df.beta1[first_row(6)]
    @test tw.beta1[[b]] == df.beta1[[first_row(3), first_row(6)]] # placed twice
    @test tw.beta1[[b], :] == df.beta1[[rows_of(3); first_row(4); rows_of(6); first_row(7)]]
    @test tw.beta1[[b], 2] == df.beta1[[rows_of(3)[3], rows_of(6)[3]]]
    @test tw.beta1[qd, :] == df.beta1[[rows_of(5); first_row(6)]]
      # An element placed several times must be chosen (with its beamline index), also with a
      # position; the message says where it is
    for loc in Any[(b,), (b, :), (b, 2), (b, :exit)]
      @test_throws ErrorException tw.beta1[loc...]
      @test_throws ErrorException te.beta1[loc...]
    end
    @test occursin("placed 2 times in the beamline (beamline indexes 3, 6)",
                   sprint(showerror, try tw.beta1[b] catch e; e end))
    @test tw.beta1[2:3] == tw.beta1[[sf, cell[3]]] == df.beta1[[first_row(2), first_row(3)]]
    @test tw.beta1[(1.0, 1.8)] == df.beta1[findall(x -> 1.0 <= x < 1.8, df.s)]
    @test tw.beta1[:] == df.beta1
    @test tw.beta1[begin] == df.beta1[1] && tw.beta1[end] == df.beta1[end]
    @test tw.beta1[cell[7], :exit] == tw.beta1[end] == tw.beta1[end, :exit]
    @test tw.beta1[begin, :exit] == tw.beta1[sf] && value(te.beta1[begin, :exit]) == tw.beta1[sf]
    @test tw.name["Sextupole::*"] == ["sf"]
    for loc in Any[(3,), (qd,), (qd, :exit), ([b],), ([b], :), ([b], 2), (qd, :), (2:3,),
                   ([sf, cell[3]],), ((1.0, 1.8),), (:,), ("q*",)]
      @test tw.beta1[loc...] == value(te.beta1[loc...])
    end
    @test tw.beta1[begin] == value(te.beta1[begin]) && tw.beta1[end] == value(te.beta1[end])
    @test_throws ErrorException twiss(cell; at=[1]).beta1[qd] # the row is not in the table
    @test_throws ErrorException twiss(cell; at=[3]).beta1[3, 1]
    @test_throws ErrorException tw.dq1 # needs order 2
      # As an index, `end` is the beamline index of the end, n+1, which is like a zero-length
      # element: its entrance and its exit are the same location
    n = length(cell.line)
    @test tw.beta1[end-1] == tw.beta1[n] == df.beta1[first_row(n)] &&
          tw.beta1[n+1] == tw.beta1[end]
    @test tw.beta1[2:end] == df.beta1[[first_row.(2:n); size(df, 1)]]
    @test tw.beta1[end, :entrance] == tw.beta1[end, :exit] == tw.beta1[end, 1] == tw.beta1[end] &&
          tw.beta1[end, :] == [tw.beta1[end]]
    @test value(te.beta1[end-1]) == tw.beta1[end-1] && value(te.beta1[end, :exit]) == tw.beta1[end]
    @test_throws ErrorException tw.beta1[end, 2] # (no steps after the end)
    @test_throws ErrorException tw.beta1[end, :bogus]
    @test_throws ErrorException tw.beta1[n+2]
    @test_throws ErrorException tw.beta1[] # (no location)
    @test_throws ErrorException te.beta1[end, 2]
      # first and last are the first and the last row
    ts = twiss(cell; at=[qd])
    @test first(ts.beta1) == last(ts.beta1) == ts.df.beta1[1] == ts.beta1[qd]
    @test last(tw.beta1) == df.beta1[end] && first(tw.beta1) == df.beta1[1]
      # `at` takes the same locations (names too), but an element is every placement; entries
      # not in the beamline are errors. An element in `at` keeps its row when an s-range has other
      # steps of it (it was lost), and qd begins at s = 2.0 exactly (the s of the steps were
      # summed; it was 1.9999999999999998)
    @test twiss(cell; at=["qd"]).df.index == [5] && twiss(cell; at=["q*", 7]).df.index == [1, 5, 7]
    @test twiss(cell; at=[b]).df.index == twiss(cell; at=[[b]]).df.index == [3, 6]
    @test track(cell; v0=zeros(1, 6), at=[b]).index == [3, 6]
    @test twiss(cell; at=[b, (1.0, 2.0)]).df.index == [3, 3, 3, 4, 6]
    @test_throws ErrorException twiss(cell; at=["nothing*"])
    @test_throws ErrorException twiss(cell; at=[n+2])
    @test_throws ErrorException twiss(cell; at=[Drift(L=1.0)])
    @test_throws ErrorException track(cell; v0=zeros(1, 6), at=["nothing*"])
      # The first row inside the first element has its phase from the beginning of the beamline
      # (it was 0)
    q4 = Quadrupole(Kn1=0.36, L=0.5, n_steps=4)
    cell4 = Beamline([q4, sf, b, d, qd, b, d]; species_ref=Species("electron"), pc_ref=18e9)
    t4, t4r = twiss(cell4), twiss(cell4; at=[(0.2, Inf)])
    @test t4r.df.s[1] == 0.25 && t4r.df.phi1[1] == t4.df.phi1[3] > 0 &&
          t4r.df.phi2[1] == t4.df.phi2[3] > 0
      # s of a location: s at the beginning of its element (Beamlines' ele.s) plus k*L/n, for the
      # table and for indexing alike, so that an s-range from the s of a row starts at that row
      # (with steps of L/3 and L/7, which do not add up exactly: the table summed the steps)
    @elements begin
      q1 = Quadrupole(Kn1=0.3, L=0.1, n_steps=3)
      d1 = Drift(L=0.7, n_steps=7)
      q2 = Quadrupole(Kn1=-0.3, L=0.1, n_steps=3)
      d2 = Drift(L=0.3)
    end
    fodo = Beamline(repeat([q1, d1, q2, d2], 20); species_ref=Species("electron"), pc_ref=18e9)
    tf = twiss(fodo; cols=String[], base_cols=["index", "s"])
    sr = tf.df.s
    @test all(r -> tf.s[(sr[r], Inf)] == sr[sr .>= sr[r]], eachindex(sr))
    @test [tf.s[i] for i in eachindex(fodo.line)] == [ele.s for ele in fodo.line] &&
          tf.s[end] == fodo.line[end].s_downstream
    @test all(r -> twiss(fodo; at=[(0.0, sr[r])], cols=String[]).s[(0.0, sr[r])] == sr[1:r-1],
              (7, 50, 151))
      # Elements made from elements made from qd (copies of copies) are qd too
    sub = Beamline(Beamline(repeat([qf, sf, b, d, qd, b, d], 2); species_ref=Species("electron"),
                            pc_ref=18e9).line[8:14]; species_ref=Species("electron"), pc_ref=18e9)
    tsub = twiss(sub)
    @test tsub.beta1[qd] == tsub.beta1[5] == tw.beta1[qd] && tsub.beta1[[b]] == tw.beta1[[b]]
    @test twiss(sub; at=[qd]).df.index == [5] &&
          track(sub; v0=zeros(1, 6), start=qd, at=[qd]).index == [5]
      # The elements of a vector (or of `at`) are found in one pass over the line: the same as one
      # at a time, also nested, repeated, an element with a copy of it, and copies of copies
    v = Any[qd, [b, sf], cell.line[6], qd, 2]
    @test tw.beta1[v] == [tw.beta1[qd]; tw.beta1[[b]]; tw.beta1[sf]; tw.beta1[6]; tw.beta1[qd];
                          tw.beta1[2]]
    @test value(te.beta1[v]) == tw.beta1[v]
    @test twiss(cell; at=v).df.index == [2, 3, 5, 6]
    @test tsub.beta1[[qd, b]] == [tsub.beta1[qd]; tsub.beta1[[b]]] == tw.beta1[[qd, b]]
    @test twiss(sub; at=[qd, b]).df.index == [3, 5, 6]
    tc = twiss(cell; chrom=1, at=[])
    @test tc.dq1 == tc.q1[delta=1] && tc.dq2 == tc.q2[delta=1]
    @test tc.dq1 ≈ value(te.dq1) rtol=1e-12
  end

  @testset "Truncation orders from the columns, unresolved terms" begin
      # Without order and chrom, twiss takes the orders the columns need (as TwissExpr): the same
      # tables as with them given. A term of a tune that the truncation does not resolve is an
      # error (it was silently zero or inexact); the resolved ones equal those of order 6
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5)
      sf = Sextupole(Kn2=1.2, L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/132)
      qd = Quadrupole(Kn1=-0.36, L=0.5, Ks1=1e-3)
      sd = Sextupole(Kn2=-1.2, L=0.2)
      oc = Multipole(Kn3L=50.0)
    end
    fodo = Beamline([qf, sf, b, d, qd, sd, b, d, oc]; species_ref=Species("electron"), pc_ref=18e9)
    for (cols, kw) in ((["h3000"], (order=2,)), (["dx_2", "dbeta1"], (chrom=1,)),
                       (["h2200", "beta1"], (order=3,)), (["w1", "dbeta1_2"], (chrom=2,)))
      @test twiss(fodo; cols).df == twiss(fodo; cols, kw...).df
    end
    t6 = twiss(fodo; tpsa=Descriptor(6, 6), at=[])
    for (term, ok, bad) in (((delta=1,), (chrom=1,), (order=1,)),
                            ((delta=2,), (chrom=2,), (chrom=1,)),
                            ((J1=1,), (order=3,), (order=2,)),
                            ((delta=1, J1=1), (order=4,), (order=3,)),
                            ((J1=1, J2=1), (order=5,), (order=4, chrom=4)))
      @test getterm(twiss(fodo; at=[], ok...).q1; term...) ≈ getterm(t6.q1; term...) rtol=1e-8
      @test_throws ErrorException getterm(twiss(fodo; at=[], bad...).q1; term...)
    end
    @test_throws ErrorException twiss(fodo; order=2, at=[]).q1[J1=1]
      # The spin tune comes from the constant part of the spin map: its terms need one order less
    t6 = twiss(fodo; tpsa=Descriptor(6, 6), at=[], spin=true)
    for (term, ok, bad) in (((delta=1,), (order=1,), ()), ((delta=2,), (chrom=1,), (order=1,)),
                            ((J1=1,), (order=2,), (order=1, chrom=1)),
                            ((delta=1, J1=1), (order=3,), (order=1, chrom=2)),
                            ((J1=2,), (order=4,), (order=3, chrom=3)))
      @test getterm(twiss(fodo; at=[], spin=true, ok...).qspin; term...) ≈
            getterm(t6.qspin; term...) rtol=1e-8
      bad == () || @test_throws ErrorException getterm(twiss(fodo; at=[], spin=true, bad...).qspin;
                                                       term...)
    end
      # Indexing gives a derivative (the coefficient of getterm times the factorials), in tables
      # and in TwissExpr alike; dq1_n is q1[delta=n]
    t5 = twiss(fodo; tpsa=Descriptor(6, 5), at=[])
    te = lz_twiss(fodo)
    @test t5.q1[delta=2] == 2*getterm(t5.q1; delta=2) && t5.q2[delta=3] == 6*getterm(t5.q2; delta=3)
    @test t5.q1[J1=2] == 2*getterm(t5.q1; J1=2) && t5.q1[J1=1, J2=1] == getterm(t5.q1; J1=1, J2=1)
    @test t5.dq1 == t5.dq1_1 == t5.q1[delta=1] && t5.dq1_2 == t5.q1[delta=2]
    @test t5.dq2_3 == t5.q2[delta=3]
    @test value([te.q1[delta=2], te.dq1_2, te.q1[J1=2], te.dq2_3, te.q1[delta=1, J1=1]]) ≈
          [t5.q1[delta=2], t5.q1[delta=2], t5.q1[J1=2], t5.q2[delta=3],
           t5.q1[delta=1, J1=1]] rtol=1e-8
    @test_throws ErrorException te.dq1[J1=1] # (it was q1[J1=1], without the δ)
      # TwissExpr takes the order a term needs, for the spin tune one less than for the tunes
    tes = lz_twiss(fodo)
    @test_throws "lz_twiss sets `spin` itself" lz_twiss(fodo; spin=true)
    t6s = twiss(fodo; tpsa=Descriptor(6, 6), at=[], spin=true)
    @test last(SciBmad._leaf_orders(tes.qspin[delta=1, J1=1])) == 3 &&
          last(SciBmad._leaf_orders(tes.q1[delta=1, J1=1])) == 4 &&
          last(SciBmad._leaf_orders(tes.qspin[delta=1])) == 1
    @test value([tes.qspin[delta=1], tes.qspin[delta=2], tes.qspin[J1=1],
                 tes.qspin[delta=1, J1=1]]) ≈
          [t6s.qspin[delta=1], t6s.qspin[delta=2], t6s.qspin[J1=1],
           t6s.qspin[delta=1, J1=1]] rtol=1e-8
      # Spin is tracked if a quantity needs it, also one of a line behind, and a table has the
      # columns asked for
    line = Beamline([Quadrupole(Kn1=0.3, L=0.5), Drift(L=0.5)]; species_ref=fodo.species_ref, p_over_q_ref=fodo.p_over_q_ref)
    tl = lz_twiss(line; a_initial=te.a[end])
    tw = twiss(fodo; spin=true)
    @test value([te.qspin, te.n0y[2], te.q1]) ≈ [getterm(tw.qspin), tw.n0y[2], getterm(tw.q1)] rtol=1e-10
    @test value([tl.n0y[end], tl.beta1[end]]) ≈ (o = twiss(line; a_initial=twiss(fodo; spin=true, cols=["a"], as_taylor_series=true).a[end]); [o.n0y[end], o.beta1[end]]) rtol=1e-10
    needs(e) = (c = SciBmad._Collection(); foreach(x -> SciBmad._collect!(c, x), e); SciBmad._needs(c.groups))
    @test last(needs([tl.n0y[end], te.q1])[te]) && !last(needs([tl.beta1[end], te.q1])[te])
    @test names(twiss(fodo; spin=true, cols=["beta1"]).df) == [SciBmad.base_cols; "beta1"] && "n0x" in names(tw.df)
  end

  @testset "Every column at its own truncation orders; slip with δ and amplitudes" begin
      # Each column alone, with the orders twiss chooses for it (_col_orders), and the terms of the
      # summary values at the lowest orders accepted, equal those of a complete order 5 (one lower
      # is an error); a cell with coupling, dispersion in both planes, a kicked orbit and spin
    @elements begin
      qf = Quadrupole(Kn1=0.36, L=0.5)
      sf = Sextupole(Kn2=1.2, L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/24)
      qd = Quadrupole(Kn1=-0.33, L=0.5, tilt1=0.02)
      sd = Sextupole(Kn2=-1.2, L=0.2, tilt2=0.1)
      k = Kicker(Kn0L=2e-5, L=0.1)
    end
    cell = Beamline([qf, sf, b, d, qd, sd, b, d, k]; species_ref=Species("electron"), E_ref=30e6)
    kw = (; rf_on=false, spin=true, at=[1, 4, 7])
    cols = ["beta1", "dbeta1", "dbeta2_2", "alpha1", "dphi1", "dphi2_2", "dc11", "x", "dx", "dpy", "dx_2",
            "dx_3", "ddx", "slip", "dslip", "dslip_2", "r12", "dr11", "r16", "dr16", "dr56", "dm12", "m56",
            "w1", "w2b", "dw1", "n0x", "dn0x", "dn0z_2", "h3000", "h2200", "dh2000", "dh2100"]
    t5 = twiss(cell; kw..., tpsa=Descriptor(6, 5), cols)
    for c in cols
      @test twiss(cell; kw..., cols=[c]).df[!, c] ≈ t5.df[!, c] rtol=1e-9 atol=1e-12
    end
    for (q, term, ok, bad) in ((:q1, (delta=2,), (chrom=2,), (chrom=1,)),
                               (:q2, (J1=1,), (order=3,), (order=2, chrom=2)),
                               (:q1, (delta=1, J2=1), (order=3, chrom=1), (order=3,)),
                               (:etac, (delta=1,), (chrom=1,), (order=1,)),
                               (:etac, (J1=1,), (order=2, chrom=1), (order=2,)),
                               (:alphac, (delta=1, J2=1), (order=2, chrom=2), (order=2, chrom=1)),
                               (:qspin, (delta=2,), (chrom=1,), (order=1,)),
                               (:qspin, (delta=1, J1=1), (order=2, chrom=1), (order=2,)))
      @test getterm(getproperty(twiss(cell; kw..., ok...), q); term...) ≈
            getterm(getproperty(t5, q); term...) rtol=1e-9
      @test_throws ErrorException getterm(getproperty(twiss(cell; kw..., bad...), q); term...)
    end
      # h does not depend on the spin (with spin it divided by zero)
    @test twiss(cell; rf_on=false, at=kw.at, cols=["h3000"]).df.h3000 ≈ t5.df.h3000 rtol=1e-9

      # The slip as a Taylor series is the derivative in δ of the change of z, as the number (it was
      # the whole change of z: dslip was the slip, and the slip of a TwissExpr 0)
    ts = twiss(cell; rf_on=false, tpsa=Descriptor(6, 3), as_taylor_series=true, cols=["slip"], at=kw.at).df.slip
    @test scalar.(ts) ≈ t5.df.slip rtol=1e-12
    @test [t[[0, 0, 0, 0, 0, 1]] for t in ts] ≈ t5.df.dslip rtol=1e-9
    @test value(lz_twiss(cell; rf_on=false).slip[4]) ≈ t5.df.slip[2] rtol=1e-12
    slip(delta0) = twiss(cell; rf_on=false, delta0, cols=["slip"], at=kw.at).df.slip
    @test (slip(1e-5) .- slip(-1e-5))./2e-5 ≈ t5.df.dslip rtol=1e-6

      # Its amplitude dependence: the change of z in a turn Δz and the tunes q are derivatives of one
      # function of J and δ (the map is symplectic), ∂Δz/∂J = 2π ∂q/∂δ, with the slip d(Δz/β)/dδ
    mc2 = 0.51099895069e6
    bg = sqrt((30e6/mc2)^2 - 1)
    beta(x) = (1 + x)*bg/sqrt(1 + ((1 + x)*bg)^2)
    dbi = bg^-2/(sqrt(1 + bg^-2)) # -d(1/β)/dδ
    cT0 = sum(e -> e.L, cell.line)/beta(0)
    for (q, J) in ((t5.q1, (J1=1,)), (t5.q2, (J2=1,)))
      @test -getterm(t5.etac; J...)*cT0 ≈ 2pi*(q[delta=2]/beta(0) - q[delta=1]*dbi) rtol=1e-7
    end
      # and by tracking: the average change of z per turn on tori of given J and δ (a smooth window)
    a = twiss(cell; rf_on=false, tpsa=Descriptor(6, 5), as_taylor_series=true, cols=["a"], at=[1]).df.a[1]
    n = 1500
    w = [exp(-1/(x*(1 - x))) for x in (1:n-1)./n]
    function dtau(J1, delta) # the change of z/β
      X = [sqrt(2*J1), 0, 0, 0, 0, delta]
      v0 = zeros(1, 6)
      for i in 1:4
        SciBmad.TI.foreach_term((m, c) -> v0[1,i] += c*prod(X.^m), a.v[i])
      end
      v0[1,6] = delta
      z = track(cell; v0, rf_on=false, n_turns=n, at=[1]).data.v[1, 5, 1, end-n+1:end]
      return sum(w.*diff(z))/sum(w)/beta(delta)
    end
    J, h = 2e-8, 1e-3
    d1(J1) = (8*(dtau(J1, h) - dtau(J1, -h)) - (dtau(J1, 2h) - dtau(J1, -2h)))/(12h)
    @test -d1(0.0)/cT0 ≈ t5.etac[delta=0] rtol=1e-6
    @test -(4*(d1(J) - d1(0.0)) - (d1(2J) - d1(0.0)))/(2J)/cT0 ≈ t5.etac[J1=1] rtol=1e-4
  end

  @testset "Sign of n0 and the spin frame l, n, m" begin
    cell(sgn=1, dk=0) = [Quadrupole(Kn1=0.36 + dk, L=0.5), Sextupole(Kn2=1.2, L=0.2), SBend(L=1.2, angle=sgn*pi/12),
                         Kicker(Ks0L=1e-4), Drift(L=0.4), Quadrupole(Kn1=-0.33, L=0.5, tilt1=0.02),
                         SBend(L=1.2, angle=sgn*pi/12), Drift(L=0.4)]
      # (a half turn of the spin around x or z, nothing else)
    snake(axis) = Marker(transport_map=(v, q, p=nothing) -> (v, isnothing(q) ? q :
      axis == :x ? (-q[2], q[1], -q[4], q[3]) : (-q[4], -q[3], q[2], q[1])))
    mk(line; E_ref=5e9) = Beamline(line; species_ref=Species("electron"), E_ref)
    tune(tw) = scalar(tw.qspin isa Number ? tw.qspin : getterm(tw.qspin))
    n0cols = ["n0x", "n0y", "n0z"]
      # (in the bends: not in most elements, here drifts between two snakes)
    flat(n) = [Quadrupole(Kn1=0.36, L=0.5), SBend(L=1.2, angle=n*pi/12), Drift(L=0.4), Quadrupole(Kn1=-0.33, L=0.5),
               SBend(L=1.2, angle=n*pi/12), Drift(L=0.4)]
    long = twiss(mk([flat(1); flat(1); snake(:x); [Drift(L=0.1) for _ in 1:60]; snake(:x); flat(1); flat(1)]); rf_on=false, spin=true, cols=["n0y"])
    @test long.n0y[2] ≈ 1 && long.n0y[40] ≈ -1

      # n0 points up in the arcs, whatever the bending direction and the start: in the ESR n0 is
      # longitudinal at the start, with |n0y| ~ 1e-10 of either sign. The spin tune has the sign of
      # the precession, aγ > 0 per turn: aγ = 40.8 here, and dν/dδ ≈ aγ
    ring = include(joinpath(@__DIR__, "lattices", "esr.jl"))
    tw = twiss(ring; rf_on=false, spin=true, chrom=1, cols=n0cols)
    angle = [isnothing(e.BendParams) ? 0.0 : abs(e.g_ref*e.L) for e in ring.line[tw.df.index[1:end-1]]]
    @test abs(tw.df.n0y[1]) < 1e-6 && abs(tw.df.n0z[1]) > 0.999
    @test sum(angle.*tw.df.n0y[1:end-1])/sum(angle) > 0.95
    @test tw.qspin[delta=1] ≈ 40 rtol=1e-2
    for kw in ((rf_on=false, at=[1]), (; at=[1]), (rf_on=false, order=2, at=[length(ring.line)]))
      t = twiss(ring; spin=true, cols=n0cols, kw...)
      @test tune(t) ≈ tune(tw) atol=1e-6
      kw.at == [1] && @test t.df.n0z[1] ≈ tw.df.n0z[1]
    end
    for sgn in (1, -1)
      t = twiss(mk(cell(sgn)); rf_on=false, spin=true, cols=n0cols)
      @test minimum(t.df.n0y) > 0.9 && sign(t.qspin[delta=1]) == sgn
    end
      # Snakes: with one, n0 is horizontal, with two around x and z it points up in one arc and down in
      # the other: spin tune 1/2, the sign from n0 at the start, the same after tiny changes
    for dk in (0, 1e-9, -1e-9)
      t1 = twiss(mk([cell(1, dk); snake(:z); cell()]); rf_on=false, spin=true, cols=n0cols, at=[1, 5])
      t2 = twiss(mk([cell(1, dk); snake(:z); cell(); cell(); snake(:x); cell()]); rf_on=false, spin=true,
                 cols=n0cols, at=[1, 12])
      @test abs(tune(t1)) ≈ 0.5 atol=1e-3
      @test abs(tune(t2)) ≈ 0.5 atol=1e-3
      @test t1.df.n0z[1] > 0.99 && t2.df.n0y[1] > 0.99 && t2.df.n0y[2] < -0.99
    end

      # The spin tune is from 0 to 1, the fraction of aγ, as the spin phase at the end
    aG = 1.15965218e-3/0.51099895e6
    for ag in (1.3, 2.3, 2.7, 3.3) # (12 cells are a turn)
      t = twiss(mk(cell(); E_ref=12*ag/aG); rf_on=false, spin=true, cols=["phispin"])
      @test tune(t) ≈ mod(ag, 1) atol=1e-3
      @test t.phispin[end] ≈ tune(t) atol=1e-12
    end
      # (0, not 1, for a tiny negative number)
    @test SciBmad._mod1(-1e-18) == 0 && SciBmad._mod1(-0.25) == 0.75 && SciBmad._mod1(3.0) == 0
      # Without a spin rotation on the closed orbit every axis is an n0: up
    bend(sgn) = SBend(L=1.0, angle=sgn*0.05)
    quads = [Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.6), Quadrupole(Kn1=-0.36, L=0.5), Drift(L=1.6)]
    for line in (quads, [quads; bend(1); bend(-1); bend(-1); bend(1)]), order in (1, 2)
      @test Matrix(twiss(mk(line); rf_on=false, spin=true, order, cols=n0cols).df[:, n0cols])[1, :] ≈ [0, 1, 0]
    end
      # The weight of a dipole is the field that bends horizontally: as the deflection tracked
    for kw in ((; Kn0L=1e-3), (; Ks0L=1e-3), (; Kn0L=1e-3, tilt0=pi/2), (; Ks0L=1e-3, tilt0=pi/2),
               (; Kn0L=1e-3, Ks0L=2e-3, tilt0=0.5))
      ele = Kicker(; kw...)
      px = track(mk([Drift(L=0.1), ele]); v0=zeros(1, 6), rf_on=false).data.v[1, 2, end, end]
      @test SciBmad._horizontal_angle(ele) ≈ abs(px) atol=1e-12
    end

      # l0, n0, m0 are transported by the spin along the closed orbit; l, n, m are orthonormal and
      # periodic; the spin phase at the end is the spin tune. Also behind a snake, and with RF
    vec3(df, v) = Matrix(df[:, ["$(v)x", "$(v)y", "$(v)z"]])
    qmul(p, q) = (p[1]*q[1] - p[2]*q[2] - p[3]*q[3] - p[4]*q[4], p[1]*q[2] + p[2]*q[1] + p[3]*q[4] - p[4]*q[3],
                  p[1]*q[3] - p[2]*q[4] + p[3]*q[1] + p[4]*q[2], p[1]*q[4] + p[2]*q[3] - p[3]*q[2] + p[4]*q[1])
    rotate(q, s) = collect(qmul(qmul(q, (0.0, s...)), (q[1], -q[2], -q[3], -q[4])))[2:4]
    frame = ["$v$c" for v in ("l", "m", "n", "l0", "m0", "n0") for c in ("x", "y", "z")]
    rf = RFCavity(L=0.2, voltage=1e6, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition)
    for (line, kw) in ((cell(), (; rf_on=false)), ([cell(); snake(:x); cell(); snake(:x); cell()], (; rf_on=false)),
                       ([cell(); rf], (;))), order in (1, 2)
      bl = mk(line)
      tw = twiss(bl; kw..., spin=true, order, cols=[frame; "phispin"; "x"; "px"; "y"; "py"; "pz"])
      df = tw.df
      v0 = [df.x[1] df.px[1] df.y[1] df.py[1] 0.0 df.pz[1]]
      q = track(bl; v0, kw..., spin=true, at=:).data.q[1, :, :, end]
      @test maximum(norm(rotate(q[:, i], vec3(df, v)[1, :]) .- vec3(df, v)[i, :])
                    for v in ("l0", "n0", "m0"), i in axes(df, 1)) < 1e-12
      for i in axes(df, 1)
        F = [vec3(df, "l")[i, :] vec3(df, "n")[i, :] vec3(df, "m")[i, :]]
        @test F'*F ≈ [1 0 0; 0 1 0; 0 0 1] atol=1e-12
        @test sum(F[:, 1].*[F[2,2]*F[3,3] - F[3,2]*F[2,3], F[3,2]*F[1,3] - F[1,2]*F[3,3],
                            F[1,2]*F[2,3] - F[2,2]*F[1,3]]) ≈ 1 atol=1e-12 # (l ⋅ (n × m))
      end
      @test all(v -> vec3(df, v)[1, :] ≈ vec3(df, v)[end, :], ("l", "n", "m"))
      @test abs(rem(df.phispin[end] - tune(tw), 1, RoundNearest)) < 1e-10
    end
    # The default columns with spin; l and m are orthogonal to n (not to n0) and to each other in all of phase space
    lnm = [string(a, k) for a in ("l", "n", "m") for k in "xyz"]
    for (ring, rf_on) in ((mk(cell()), false), (mk([cell(); rf]), true))
      df = twiss(ring; rf_on, spin=true).df
      @test names(df) == [names(twiss(ring; rf_on).df); "n0" .* ["x", "y", "z"]; "dn" .* ["x", "y", "z"]; lnm[[1:3; 7:9]]]
      @test all(v -> vec3(df, v)[1, :] ≈ vec3(df, v)[end, :], ("l", "n0", "m"))
      f = twiss(ring; rf_on, spin=true, order=2, cols=lnm, as_taylor_series=true).df
      dots(g) = [maximum(abs, [sum(f[i, a*k]*g(f[i, b*k]) for k in ("x", "y", "z"))[j] for i in 1:size(f, 1)]) for
                 (a, b) in (("l", "n"), ("m", "n"), ("l", "m")), j in 0:SciBmad.TI.nmonos(f.lx[1])-1]
      @test maximum(dots(identity)) < 1e-9
      @test maximum(dots(SciBmad.TI.scalar)[1:2, :]) > 0.1 # (control: the values on the closed orbit)
    end

      # l and m are l0 and m0 turned back by the spin phase, by default qspin*s/C (Hoffstaetter's book, (2.50)): against
      # spins tracked along the closed orbit. Another phase gives other l and m, and the same n0, l0, m0 and spin tune
    function shortest(p) # (l: x̂ rotated by the shortest rotation of ŷ to n0)
      l = [1, 0, 0] .- p.n0[1]/(1 + p.n0[2]) .* (p.n0 .+ [0, 1, 0])
      return atan(-sum(l .* p.m0), sum(l .* p.l0))/2π
    end
    wave(p) = p.qspin*p.s/p.C + 0.1*sin(2π*p.s/p.C) + 0.2
    for (line, rf_on) in ((cell(), false), ([cell(); snake(:x); cell(); cell(); snake(:z); cell()], false), ([cell(); rf], true))
      ring = mk(line)
      kw = (; rf_on, spin=true, cols=[frame; "phispin"; "x"; "px"; "y"; "py"; "pz"])
      tw = twiss(ring; kw...)
      df = tw.df
      q = track(ring; v0=[df.x[1] df.px[1] df.y[1] df.py[1] 0.0 df.pz[1]], rf_on, spin=true, at=:).data.q[1, :, :, end]
      function off(df, phase; sgn=1) # (l and m of the table against the tracked spins turned back)
        l, m = vec3(tw.df, "l0")[1, :], vec3(tw.df, "m0")[1, :]
        return maximum(axes(df, 1)) do i
          s, c = sincospi(2*sgn*phase[i])
          l0, m0 = rotate(q[:, i], l), rotate(q[:, i], m)
          max(norm(c*l0 - s*m0 - vec3(df, "l")[i, :]), norm(s*l0 + c*m0 - vec3(df, "m")[i, :]))
        end
      end
      uniform = tune(tw)*df.s/df.s[end]
      @test off(df, uniform) < 1e-12 && df.phispin ≈ uniform
      @test off(df, uniform; sgn=-1) > 0.1 # (control)
      for f in (shortest, wave)
        o = twiss(ring; kw..., spin_phase=f).df
        @test all(c -> isequal(o[!, c], df[!, c]), ["$v$c" for v in ("n", "n0", "l0", "m0") for c in "xyz"])
        @test off(o, o.phispin) < 1e-12 && all(v -> vec3(o, v)[1, :] ≈ vec3(o, v)[end, :], ("l", "m")) && !(o.lx ≈ df.lx)
      end
      @test twiss(ring; kw..., spin_phase=wave).df.phispin ≈ uniform .+ 0.1*sin.(2π*df.s/df.s[end]) .+ 0.2
    end
      # Smooth where n0 turns from up to down (snakes in steps of 3°), where the shortest rotation is not defined
    turn(axis) = Marker(transport_map=(v, q, p=nothing) -> (v, isnothing(q) ? q : begin
      s, c = sincospi(1/120)
      axis === :x ? (c*q[1] - s*q[2], c*q[2] + s*q[1], c*q[3] - s*q[4], c*q[4] + s*q[3]) :
                    (c*q[1] - s*q[4], c*q[2] - s*q[3], c*q[3] + s*q[2], c*q[4] + s*q[1])
    end))
    fine() = [Quadrupole(Kn1=0.36, L=0.5), Drift(L=0.6), SBend(L=1.2, angle=pi/24, n_steps=60), Quadrupole(Kn1=-0.33, L=0.5),
              Kicker(Ks0L=1e-4, L=0.1), Drift(L=0.6)]
    ring = mk([fine(); [turn(:x) for _ in 1:60]; fine(); fine(); [turn(:z) for _ in 1:60]; fine()])
    step(df) = (l = vec3(df, "l"); maximum(i -> norm(l[i+1, :] - l[i, :]), 1:size(l, 1)-1))
    df = twiss(ring; rf_on=false, spin=true).df
    @test minimum(df.n0y) < -0.99 && step(df) < 0.15
    @test step(twiss(ring; rf_on=false, spin=true, spin_phase=shortest).df) > 1 # (control)
      # Off the orbit: from a point in the ring once around, a spin turns around n with respect to l and m by the same
      # angle for all phases of the oscillations (a spin tune of the actions alone)
    sextupoles() = [cell(); Sextupole(Kn2=2.0, L=0.2); cell(); Sextupole(Kn2=-3.0, L=0.2); cell()]
    ring = mk(sextupoles())
    for spin_phase in (nothing, shortest)
      j = 9
      f = twiss(ring; rf_on=false, spin=true, spin_phase, order=4, cols=[lnm; "a"; "x"; "px"; "y"; "py"], as_taylor_series=true, at=[j]).df
      at_(t, z) = (r = 0.0; SciBmad.TI.foreach_term((mo, c) -> (all(==(0), mo[5:end]) && (r += c*prod(z .^ mo[1:4]))), t); r)
      F(z) = [at_(f[1, "$v$c"], z) for c in "xyz", v in "lnm"]
      function nu(phase, J)
        w = sqrt(2J) .* [cos(phase[1]), sin(phase[1]), cos(phase[2]), sin(phase[2])]
        a = f.a[1]
        z = [at_(a.v[k], w) - scalar(a.v[k]) for k in 1:4]
        c0 = [scalar(f[1, c]) for c in ("x", "px", "y", "py")]
        turned = mk(circshift(sextupoles(), 1 - j))
        r = track(turned; v0=[(z .+ c0)' 0 0], rf_on=false, spin=true).data
        F1 = F(r.v[1, 1:4, end, end] .- c0)
        l = rotate(r.q[1, :, end, end], F(z)[:, 1])
        return mod(atan(sum(l .* F1[:, 3]), sum(l .* F1[:, 1]))/2π, 1)
      end
      x = [nu(p, 1e-7) for p in ((0.3, 1.0), (1.7, 4.0), (3.9, 2.2), (5.5, 5.9))]
      @test maximum(x) - minimum(x) < 1e-8
      @test abs(x[1] - nu((0.3, 1.0), 1e-9)) > 1e-7 # (it depends on the amplitudes)
    end
      # Derivatives in knobs (also a length), and errors
    line = [cell(); cell()]
    ring = mk(line)
    for spin_phase in (nothing, shortest), k in (:Kn1, :L)
      t = lz_twiss(ring; rf_on=false, spin_phase)
      e = [t.lx[5], t.mz[5], t.phispin[5]]
      x = getproperty(line[1], k)
      D = (value_and_jacobian(e, [Knob(line[1], k)], [x + 1e-5])[1] .- value_and_jacobian(e, [Knob(line[1], k)], [x - 1e-5])[1])./2e-5
      @test value_and_jacobian(e, [Knob(line[1], k)])[2][:, 1] ≈ D rtol=1e-5
    end
    @test_throws "up to a whole number" twiss(ring; rf_on=false, spin=true, spin_phase=p -> 0.3*p.s/p.C)
    @test_throws "up to a whole number" twiss(ring; rf_on=false, spin=true, chrom=1, spin_phase=p -> scalar(p.qspin)*p.s/p.C) # (not for all δ)
    @test_throws "needs `spin=true`" twiss(ring; rf_on=false, spin_phase=shortest)
    a = twiss(ring; rf_on=false, spin=true, cols=["a"], as_taylor_series=true, at=[1]).a[1]
    @test_throws "no `a_initial`" twiss(ring; rf_on=false, a_initial=a, spin_phase=shortest)
    for c in ("lx", "mz", "phispin")
      @test_throws "periodic table" twiss(ring; rf_on=false, a_initial=a, cols=[c])
    end
      # The dependence on δ, each column with its own orders, against a complete order 4 and against
      # differences of the columns at other δ
    bl = mk(cell())
    kw = (; rf_on=false, spin=true, at=[1, 4, 7])
    cols = ["lx", "mz", "nx", "l0x", "m0z", "n0x", "phispin"]
    t4 = twiss(bl; kw..., tpsa=Descriptor(6, 4), cols=["d$c$e" for c in cols for e in ("", "_2")]).df
    for c in names(t4)
      startswith(c, "d") && @test twiss(bl; kw..., cols=[c]).df[!, c] ≈ t4[!, c] rtol=1e-9 atol=1e-11
    end
      # (the products of δ and a parameter, where the TPSA has just these)
    t = lz_twiss(bl; rf_on=false)
    k0 = bl.line[1].Kn1
    for D in (Descriptor(6, 2; np=1, to=2, no=ones(Int, 7)), Descriptor(5, 1; np=2, po=2, ko=2, to=2)),
        c in ("lx", "mz", "l0x", "l0z", "m0z")
      GTPSA.desc_current = D
      bl.line[1].Kn1 = k0 + SciBmad.TI.mono(D, 7)
      x = twiss(bl; kw..., tpsa=D, cols=[c]).df[!, c]
      scalarize!(bl)
      J = value_and_jacobian([getproperty(t, Symbol("d", c))[i] for i in (1, 4, 7)], [@knob(bl.line[1].Kn1)])[2]
      @test [t[[0, 0, 0, 0, 0, 1, 1]] for t in x] ≈ J[:, 1] rtol=1e-9
    end
      # (as Taylor series: without the terms in δ that the orders do not give)
    for c in ("lz", "l0x", "phispin"), chrom in (0, 1)
      x = twiss(bl; kw..., chrom, cols=[c], as_taylor_series=true).df[2, c]
      @test (x isa Float64 ? 0.0 : x[[0, 0, 0, 0, 0, 1]]) ≈ (chrom == 1 ? twiss(bl; kw..., cols=["d$c"]).df[2, "d$c"] : 0) atol=1e-11
    end
    shifted(delta0) = twiss(bl; kw..., delta0, cols).df
    dp, dm = shifted(1e-5), shifted(-1e-5)
    for c in cols
      @test (dp[!, c] .- dm[!, c])./2e-5 ≈ t4[!, "d$c"] rtol=1e-5 atol=1e-6
    end
  end

  @testset "Advances as functions of δ and the amplitudes" begin
    line(kn=0.36, ks=1.2) = [Quadrupole(Kn1=kn, L=0.5), Sextupole(Kn2=ks, L=0.2), SBend(L=1.2, angle=pi/24),
                             Drift(L=0.3), Quadrupole(Kn1=-0.33, L=0.5, tilt1=0.02), Sextupole(Kn2=-1.2, L=0.2),
                             SBend(L=1.2, angle=pi/24), Drift(L=0.3), Multipole(Kn3L=20.0), Kicker(Ks0L=2e-5)]
    mk(l) = Beamline(l; species_ref=Species("electron"), E_ref=5e9)
    bl = mk(line())
    kw = (; rf_on=false, spin=true)
    terms = [("phi1", (; J1=1)), ("phi1", (; J2=1)), ("phi2", (; delta=1, J2=1)), ("slip", (; J1=1)),
             ("slip", (; delta=1, J2=1)), ("slip", (; J1=1, J2=1)), ("zadv", (; J2=1)), ("zadv", (; delta=2)),
             ("phispin", (; J1=1)), ("phispin", (; delta=1, J1=1))]
    str(name, t) = string(name, "[", join(("$k=$v" for (k, v) in pairs(t)), ","), "]")
    t5 = twiss(bl; kw..., tpsa=Descriptor(6, 5))
      # (at locations of a table without the start)
    few = twiss(bl; kw..., tpsa=Descriptor(6, 5), at=[3, 6])
    @test all(i -> few.phi1[i, J1=1] == t5.phi1[i, J1=1] != 0 && few.slip[i, J1=1] == t5.slip[i, J1=1] != 0, (3, 6))
    for (name, t) in terms
        # The column alone, with its own orders, the same read from a table of numbers with high enough
        # orders, and the lazy twiss
      own = getproperty(twiss(bl; kw..., cols=[str(name, t)]), Symbol(name == "zadv" && keys(t) == (:delta,) ?
                        "dzadv_2" : str(name, t)))
      if name != "zadv" # (not in the default columns)
        @test getproperty(t5, Symbol(name == "phispin" ? "phi1" : name))[1] isa Float64
      end
      full = twiss(bl; kw..., tpsa=Descriptor(6, 5), cols=[name])
      @test collect(own) ≈ [getindex(getproperty(full, Symbol(name)), i; t...) for i in [1:10; 11]] rtol=1e-9 atol=1e-10
      @test value(getindex(getproperty(lz_twiss(bl; rf_on=false), Symbol(name)), 6; t...)) ≈ own[6] rtol=1e-9
    end
      # At the end of a ring they are those of the ring
    f5 = twiss(bl; kw..., tpsa=Descriptor(6, 5), cols=["phi1", "phi2", "slip", "zadv", "phispin"])
    cT0 = twiss(bl; kw...).df.s[end]/sqrt(1 - (0.51099895069e6/5e9)^2)
    for t in ((; J1=1), (; J2=1), (; delta=1), (; delta=1, J1=1), (; J1=1, J2=1))
      @test getindex(f5.phi1, 11; t...) ≈ getindex(f5.q1; t...) rtol=1e-10
      @test getindex(f5.phi2, 11; t...) ≈ getindex(f5.q2; t...) rtol=1e-10
      @test getindex(f5.phispin, 11; t...) ≈ getindex(f5.qspin; t...) rtol=1e-9
      @test getindex(f5.slip, 11; t...) ≈ -getindex(f5.etac; t...)*cT0 rtol=1e-7
    end
      # The change of z and the phases are derivatives of one function of J and δ, at every row
    for i in (3, 6, 9)
      @test f5.zadv[i, delta=1, J1=1] ≈ 2pi*f5.phi1[i, delta=2] rtol=1e-9
      @test f5.zadv[i, J1=1, J2=1] ≈ 2pi*f5.phi2[i, delta=1, J1=1] rtol=1e-9
    end
      # They add up along the line: from element 6 on, started with a there
    tw = twiss(bl; kw..., tpsa=Descriptor(6, 5), cols=["a"], as_taylor_series=true)
    rest = twiss(bl; kw..., start=6, a_initial=tw.a[6], cols=["phi1", "phi2", "slip", "zadv"])
    for (name, t) in terms
      name == "phispin" && continue # (the spin phase is chosen, for a periodic table)
      c, r = getproperty(f5, Symbol(name)), getproperty(rest, Symbol(name))
      @test getindex(r, 11; t...) ≈ getindex(c, 11; t...) - getindex(c, 6; t...) rtol=1e-7 atol=1e-7
    end

      # Derivatives in knobs, and optimized
    ele, sx = bl.line[1], bl.line[2]
    exprs(b) = (t = lz_twiss(b; rf_on=false); [t.phi1[6, J1=1], t.slip[end, J1=1], t.phispin[9, J2=1], t.zadv[4, delta=1, J2=1]])
    v, J = value_and_jacobian(exprs(bl), [@knob(ele.Kn1), @knob(sx.Kn2)])
    h = 1e-5
    d1 = (value(exprs(mk(line(0.36 + h)))) .- value(exprs(mk(line(0.36 - h)))))./2h
    d2 = (value(exprs(mk(line(0.36, 1.2 + h)))) .- value(exprs(mk(line(0.36, 1.2 - h)))))./2h
    @test v ≈ value(exprs(bl))
    @test J ≈ [d1 d2] rtol=1e-6
    t = lz_twiss(bl; rf_on=false)
    goal = value(lz_twiss(mk(line(0.36, 1.3)); rf_on=false).slip[end, J1=1])
    r = optimize!(vary=[@knob(sx.Kn2)], targets=[Target(t.slip[end, J1=1]; lower=goal, upper=goal)])
    @test r.converged && sx.Kn2 ≈ 1.3
    @test twiss(bl; rf_on=false, cols=["slip[J1=1]"]).df[end, "slip[J1=1]"] ≈ goal rtol=1e-6

      # With synchrotron motion J3 is an amplitude, δ is not a parameter; damping
    rf = RFCavity(L=0.2, voltage=1e6, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition)
    b6 = mk([line(); rf])
    t6 = twiss(b6; cols=["phi1[J3=1]", "phi3[J1=1]"])
    @test t6.df[end, "phi1[J3=1]"] ≈ t6.df[end, "phi3[J1=1]"] rtol=1e-8 # (∂q1/∂J3 = ∂q3/∂J1)
    @test_throws ErrorException twiss(b6; cols=["phi1[delta=1]"])
    @test_throws ErrorException twiss(b6; order=3).slip[5, J1=1]

      # Errors: not a function of the amplitudes, not in the table, orders too low, wrong text
    t1 = twiss(bl; kw...)
    @test_throws ErrorException t1.phi1[3, J1=1]
    @test_throws ErrorException t1.beta1[3, J1=1]
    @test_throws ErrorException t1.beta1[3, delta=1]
    @test twiss(bl; kw..., cols=["beta1", "dbeta1"]).beta1[3, delta=1] ==
          twiss(bl; kw..., cols=["dbeta1"]).dbeta1[3]
    @test names(twiss(bl; rf_on=false, base_cols=String[], cols=["beta1[delta=2]", "phi1[ J1 = 1,delta=1 ]"]).df) ==
          ["dbeta1_2", "phi1[delta=1, J1=1]"]
    for c in ("phi1[J4=1]", "beta1[J1=1]", "phi1[J3=1]")
      @test_throws ErrorException twiss(bl; kw..., cols=[c])
    end
    @test_throws ErrorException twiss(bl; kw..., tpsa=Descriptor(6, 2), cols=["phi1[J1=1]"])
      # Terms the truncation does not resolve are not in the series (δ J₁ of the slip needs δ² of the phases)
    te = twiss(bl; rf_on=false, order=3, chrom=1).etac
    now = twiss(bl; rf_on=false, tpsa=Descriptor(6, 5), cols=["phi1"]) # (bl was optimized above)
    @test_throws ErrorException te[delta=1, J1=1]
    @test te.taylor_series[[1, 1, 0, 0, 0, 1]] == 0
    @test te[J1=1] ≈ now.etac[J1=1] rtol=1e-9
      # A column of which the table has only derivatives
    tj = twiss(bl; rf_on=false, cols=["phi1[J1=1]", "dbeta1"])
    @test tj.phi1[3, J1=1] ≈ now.phi1[3, J1=1] rtol=1e-9
    @test tj.beta1[3, delta=1] == tj.dbeta1[3]
    @test_throws ErrorException tj.phi1[3]
    @test_throws ErrorException tj.beta2[3, delta=1]
      # With δ a parameter of the TPSA the dependence of the dispersion on another one needs cross terms:
      # without them an error (it was 0)
    k0 = ele.Kn1
    dx(D) = (ele.Kn1 = k0 + prms(D)[2]; x = try twiss(bl; rf_on=false, tpsa=D, cols=["dx"]).df.dx[6] finally scalarize!(bl) end; x)
    v, J = value_and_jacobian([lz_twiss(bl; rf_on=false).dx[6]], [@knob(ele.Kn1)])
    @test dx(Descriptor(5, 1; np=2, po=2, ko=2, to=2))[[0, 0, 0, 0, 0, 0, 1]] ≈ J[1] rtol=1e-8
    @test_throws ErrorException dx(Descriptor(5, 1; np=2, to=2))
      # (and of the chromaticity: x*δ*k; that of the tune is there)
    function dq(D, delta=0)
      GTPSA.desc_current = D
      ele.Kn1 = k0 + SciBmad.TI.mono(D, 7)
      q1 = twiss(bl; rf_on=false, tpsa=D, at=[]).q1
      scalarize!(bl)
      return q1[delta=delta, as_taylor_series=true]
    end
    v, J = value_and_jacobian([lz_twiss(bl; rf_on=false).q1, lz_twiss(bl; rf_on=false).dq1], [@knob(ele.Kn1)])
    D2, D3 = Descriptor(6, 2; np=1, to=2, no=ones(Int, 7)), Descriptor(6, 3; np=1, to=3, no=ones(Int, 7))
    @test dq(D2)[[0, 0, 0, 0, 0, 0, 1]] ≈ J[1] rtol=1e-9
    @test dq(D3, 1)[[0, 0, 0, 0, 0, 0, 1]] ≈ J[2] rtol=1e-9
    @test_throws "parameters" dq(D2, 1)
      # (the default columns are those it has)
    D1, D2 = Descriptor(5, 1; np=2, to=2), Descriptor(5, 1; np=2, po=2, ko=2, to=2)
    @test !hasproperty(twiss(bl; rf_on=false, tpsa=D1).df, :dx) && hasproperty(twiss(bl; rf_on=false, tpsa=D2).df, :dx)
    @test !hasproperty(twiss(bl; rf_on=false, tpsa=D1, spin=true).df, :dnx)
  end

  @testset "Truncation orders and layouts of the derivatives in knobs" begin
      # Each quantity alone, all together and in chunks of the knobs: values and Jacobians equal those
      # with one TPSA of a complete high order for everything (twiss with it, by hand)
    line() = [Quadrupole(Kn1=0.36, L=0.5), Sextupole(Kn2=1.2, L=0.2), SBend(L=1.2, angle=pi/24), Drift(L=0.3),
              Quadrupole(Kn1=-0.33, L=0.5, tilt1=0.02), Sextupole(Kn2=-1.2, L=0.2), SBend(L=1.2, angle=pi/24),
              Drift(L=0.3), Multipole(Kn3L=20.0), Kicker(Kn0L=2e-5, Ks0L=1e-5)]
    mk(l) = Beamline(l; species_ref=Species("electron"), E_ref=5e9)
    rf = RFCavity(L=0.2, voltage=1e6, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition)
    knobs(b) = [@knob(b.line[1].Kn1), @knob(b.line[2].Kn2), @knob(b.line[10].Kn0L)]
    function complete(l, order, cols, sums; kw...) # value and Jacobian of cols at element 6, then of sums
      b = mk(l())
      D = Descriptor(6, order; np=3, to=order)
      for (k, dk) in zip(knobs(b), prms(D))
        setproperty!(k.obj, k.prop, getproperty(k.obj, k.prop) + dk)
      end
      t = twiss(b; tpsa=D, at=[6], cols, kw...)
      series = [t.df[1, c] for c in cols]
      append!(series, getterm(getproperty(t, q); term..., as_taylor_series=true)*
                      prod(factorial, values(term); init=1) for (q, term) in sums)
      return scalar.(series), reduce(vcat, transpose.(grad.(series)))
    end
    for (l, order, cols, sums, kw) in (
        (line, 5, ["beta1", "alpha2", "c12", "phi1", "x", "dx", "dpy_2", "r16", "r52", "slip", "dbeta2", "w1a",
                     "w2", "dphi1_2", "dbeta1_3", "h3000", "dh2000", "h1110", "n0x", "dn0z", "lx", "phispin"],
         ((:q1, (;)), (:q2, (; delta=1)), (:q1, (; delta=2)), (:q1, (; J1=1)), (:etac, (;)), (:etac, (; delta=1)),
          (:qspin, (;)), (:qspin, (; delta=1))), (; rf_on=false)),
        (() -> [line(); rf], 4, ["beta1", "x", "z", "phi3", "zx", "dx", "r56", "h300000", "n0z"],
         ((:q1, (;)), (:q3, (;)), (:etac, (;)), (:q2, (; J3=1))), (;)))
      v0, J0 = complete(l, order, cols, sums; spin=true, kw...)
      b = mk(l())
      t = lz_twiss(b; kw...)
      e = [[getproperty(t, Symbol(c))[6] for c in cols]; [isempty(term) ? getproperty(t, q) :
            getindex(getproperty(t, q); term...) for (q, term) in sums]]
      close(v, J, i) = isapprox(v, v0[i]; rtol=1e-8, atol=1e-9) && isapprox(J, J0[i, :]; rtol=1e-7, atol=1e-7)
      v, J = value_and_jacobian(e, knobs(b)) # (split, with the orders of all)
      @test all(i -> close(v[i], J[i, :], i), eachindex(e))
      for i in eachindex(e) # (with its own orders)
        v, J = value_and_jacobian(e[i], knobs(b))
        @test close(v, J, i)
      end
        # (these were all layouts: the knobs together with δ a variable, and one by one with δ a parameter)
      kn = SciBmad._Knobs(knobs(b), zeros(3), [1, 1, 1], 1, 1, 1)
      @test SciBmad._chunks(kn, SciBmad._col_orders("dbeta2"), true, true)[1:2] == (3, false)
      @test SciBmad._chunks(kn, SciBmad._col_orders("dbeta1_3"), true, true)[1:2] == (1, true)
        # (trackings at the same time are slower than one: with ten threads, ten of them are not taken instead of the one
        # without knobs. In a _serial, as evaluations with function knobs, there is one thread)
      kn = SciBmad._Knobs(repeat(knobs(b), 4)[1:10], zeros(10), ones(Int, 10), 1, 1, 10)
      for c in ("dbeta1", "dbeta2_2", "h3000")
        orders, delta = SciBmad._col_orders(c), startswith(c, "d")
        @test last(SciBmad._chunks(kn, orders, delta, true)) > SciBmad._variation_time(kn, orders, delta, true)
      end
      @test SciBmad._serial(SciBmad._n_threads) == 1 && SciBmad._n_threads() == Threads.nthreads()
      @test all(k -> getproperty(k.obj, k.prop) isa Float64, knobs(b)) # (set back)
    end

      # Second derivatives: in one knob and in two (which need cross terms of the parameters), and of a
      # chromatic quantity, against differences of the first ones
    b = mk(line())
    t = lz_twiss(b; rf_on=false)
    k1, k2, k3 = knobs(b)
    e = [t.beta1[6], t.dq1, t.dx[4], t.q2]
    second = [deriv(deriv(x, k), l) for x in e for (k, l) in ((k1, k1), (k1, k2))]
    function first_at(dk1, dk2)
      c = mk(line())
      c.line[1].Kn1 += dk1
      c.line[2].Kn2 += dk2
      u = lz_twiss(c; rf_on=false)
      return value_and_jacobian([u.beta1[6], u.dq1, u.dx[4], u.q2], [@knob(c.line[1].Kn1)])[2][:, 1]
    end
    h = 1e-5
    d11 = (first_at(h, 0) .- first_at(-h, 0))./2h
    d12 = (first_at(0, h) .- first_at(0, -h))./2h
    k2.obj.Kn2 += h
    d22 = value(deriv(t.dq1, k2))
    k2.obj.Kn2 -= 2h
    d22 = (d22 - value(deriv(t.dq1, k2)))/2h # (not 0 with this orbit)
    k2.obj.Kn2 += h
    @test value(second) ≈ vec(transpose([d11 d12])) rtol=1e-6
    v, J = value_and_jacobian([deriv(t.dq1, k2), deriv(t.beta1[6], k1)], [k1, k2])
    @test J ≈ [d12[2] d22; d11[1] d12[1]] rtol=1e-6
      # (the highest order of cross terms, 1 if there are none; one lower loses the mixed derivatives)
    mixed(es, vary=SciBmad.Knob[]) = begin
      m = 1
      for x in es, mono in SciBmad._deriv_monos(x, IdDict())
        length(mono) > 1 && (m = max(m, sum(last, mono)))
      end
      m
    end
    @test mixed([deriv(deriv(t.q1, k1), k1)]) == 1 && mixed(second) == 2
    for m in (1, 2)
      k = SciBmad._Knobs([k1, k2], [0.36, 1.2], [2, 1], m, 2, Threads.nthreads())
      D = SciBmad._layout(k, 1:2, (1, 1, 1), true, false)
      @test SciBmad.TI.isvalidm(D, [1, 0, 0, 0, 0, 0, 1, 1]) == (m == 2)
      @test SciBmad.TI.isvalidm(D, [1, 0, 0, 0, 0, 0, 2, 0])
    end

      # A length as a knob (one TPSA with uniform orders), and a function knob
    d = b.line[4]
    v, J = value_and_jacobian([t.q1, t.dq1, t.beta1[6]], [@knob(d.L), k1])
    L0 = d.L
    f(L) = (d.L = L; value([t.q1, t.dq1, t.beta1[6]]))
    @test J[:, 1] ≈ (f(L0 + h) .- f(L0 - h))./2h rtol=1e-6
    d.L = L0
    @test J[:, 2] ≈ value_and_jacobian([t.q1, t.dq1, t.beta1[6]], [k1])[2] rtol=1e-9

      # In several threads: the same numbers, from another process
    code = """
      using SciBmad
      include_string(Main, ARGS[1])
      Threads.nthreads() == 3 || error("threads")
      print(join(numbers(), " "))
      """
    problem = """
      qf = Quadrupole(Kn1=DefExpr(c -> c.k1), L=0.5); sf = Sextupole(Kn2=DefExpr(c -> c.k2), L=0.2); b = SBend(L=1.2, angle=pi/24)
      qd = Quadrupole(Kn1=DefExpr(c -> -0.33 + c.k3), L=0.5); sd = Sextupole(Kn2=DefExpr(c -> c.k4), L=0.2); d = Drift(L=0.3)
      tr = Marker()
      ring = Beamline([qf, sf, b, d, qd, sd, b, d, tr]; species_ref=Species("electron"), E_ref=5e9)
      ring.context = Context(k1=0.36, k2=1.2, k3=0.0, k4=-1.2, k5=0.0)
      tr = ring[tr]; phase_trombone!(tr; phi1=0.01, rf_on=false); tr.transport_map_params = Base.setindex(tr.transport_map_params, DefExpr(c -> c.k5), 1)
      function numbers()
        t = lz_twiss(ring; rf_on=false); ts = [lz_twiss(ring; rf_on=false, delta0=d) for d in (-1e-3, 1e-3, 2e-3)]
        e = [t.beta1[4]; t.dphi1_3[6]; t.w1a[3]; real(t.h2200[1]); t.q1[J1=1]; t.dx_2[5]; [u.q1 for u in ts]; [u.q2 for u in ts]]
        v, J = SciBmad.value_and_jacobian(e, [Knob(ring.context, k) for k in (:k1, :k2, :k3, :k4, :k5)])
        return [v; vec(J)]
      end
      """
    out = read(`$(Base.julia_cmd()) -t 3 --project=$(Base.active_project()) -e $code $problem`, String)
    m = Module()
    Core.eval(m, :(using SciBmad))
    include_string(m, problem)
    @test parse.(Float64, split(out)) ≈ Base.invokelatest(Base.invokelatest(getglobal, m, :numbers)) rtol=1e-9
  end

  @testset "Change of z averaged over the phases of the oscillations" begin
      # Particles on a torus of the action J, uniform in the phase: the average of their change of z grows with J
      # by zadv[J=1] over the turn. At the rows within, zadv is that of the canonical coordinates of the
      # normal form, and z differs by the average of the (periodic) z of the map a to them
    bl = Beamline([Quadrupole(Kn1=0.36, L=0.5), Sextupole(Kn2=1.2, L=0.2), SBend(L=1.2, angle=pi/24), Drift(L=0.3),
                   Quadrupole(Kn1=-0.33, L=0.5, tilt1=0.02), Sextupole(Kn2=-1.2, L=0.2), SBend(L=1.2, angle=pi/24),
                   Drift(L=0.3), Multipole(Kn3L=20.0), Kicker(Ks0L=2e-5)]; species_ref=Species("electron"), E_ref=30e6)
    a = twiss(bl; rf_on=false, tpsa=Descriptor(6, 5), cols=["a"], as_taylor_series=true).a
    t = twiss(bl; rf_on=false, cols=["zadv[J1=1]", "zadv[J2=1]", "slip[J1=1]"])
    N = 32
    for k in 1:2
      function average(J)
        v0 = zeros(N, 6)
        for i in 1:N
          X = zeros(6)
          X[2k-1:2k] .= sqrt(2J).*(cos(2pi*i/N), -sin(2pi*i/N))
          for c in 1:5
            SciBmad.TI.foreach_term((m, x) -> v0[i, c] += x*prod(X.^m), a[1].v[c])
          end
        end
        z = track(bl; v0, rf_on=false, at=:).data.v[:, 5, :, end]
        return vec(sum(z .- z[:, 1:1]; dims=1))./N
      end
      J = 1e-8
      z0 = average(0.0)
      tracked = (4 .*(average(J) .- z0) .- (average(2J) .- z0))./2J
      oscillation(x) = x.v[5][[i == 2k-1 ? 2 : 0 for i in 1:6]] + x.v[5][[i == 2k ? 2 : 0 for i in 1:6]]
      adv = [k == 1 ? t.zadv[i, J1=1] : t.zadv[i, J2=1] for i in 1:length(bl.line)+1]
      @test tracked ≈ adv .+ oscillation.(a) .- oscillation(a[1]) rtol=1e-5
      @test tracked[end] ≈ adv[end] rtol=1e-5
      @test maximum(abs, tracked .- adv) > 0.1 # (they differ within the ring)
    end
  end

  @testset "Derivatives in knobs of several sources, z, errors in threads" begin
    line() = [Quadrupole(Kn1=0.36, L=0.5), Sextupole(Kn2=1.2, L=0.2), SBend(L=1.2, angle=pi/24), Drift(L=0.3),
              Quadrupole(Kn1=-0.33, L=0.5, tilt1=0.02), Sextupole(Kn2=-1.2, L=0.2), SBend(L=1.2, angle=pi/24),
              Drift(L=0.3), Multipole(Kn3L=20.0), Kicker(Kn0L=2e-5, Ks0L=1e-5)]
    mk(l; kw...) = Beamline(l; species_ref=Species("electron"), E_ref=5e9, kw...)
      # The Jacobian against central differences of the values, and the values against those
    function check(e, knobs; h=1e-5, rtol=1e-5, atol=1e-6)
      v, J = value_and_jacobian(e, knobs)
      x0 = [SciBmad._knob_value(k) for k in knobs]
      at(j, dx) = (setknobs!(knobs, [x0[i] + (i == j)*dx for i in eachindex(x0)]); value(e))
      D = reduce(hcat, [(at(j, h) .- at(j, -h))./2h for j in eachindex(x0)])
      setknobs!(knobs, x0)
      return isapprox(v, value(e); rtol=1e-9) && all(isapprox.(J, D; rtol, atol))
    end

      # A length as a knob needs a TPSA of its own, set in the lattice, next to sources without one: other
      # orders, another ring with only some of the knobs, in both orders, parts of a ring
    bl = mk(line())
    t, u = lz_twiss(bl; rf_on=false), lz_twiss(bl; rf_on=false, delta0=1e-3)
    ks = [@knob(bl.line[4].L), @knob(bl.line[1].Kn1)]
    @test check([t.q1, real(t.h3000[1]), t.dbeta1_3[6], t.dq1], ks; rtol=1e-4)
    @test check([t.q1, real(u.h3000[1])], ks)
    c = Context(k=0.36, l=0.3)
    l1, l2 = line(), line()
    l1[1].Kn1 = l2[1].Kn1 = DefExpr(x -> x.k)
    l1[4].L = DefExpr(x -> x.l)
    t, u = lz_twiss(mk(l1; context=c); rf_on=false), lz_twiss(mk(l2; context=c); rf_on=false)
    ks = [Knob(c, :k), Knob(c, :l)]
    @test check([t.q1, t.beta1[6], u.q1], ks)
    @test check([u.q1, t.q1, t.beta1[6]], ks)
    bl = mk([line(); line()])
    t, u = lz_twiss(bl; rf_on=false, start=1, stop=11), lz_twiss(bl; rf_on=false, start=11)
    @test check([t.q1, u.s[14], u.q1], [@knob(bl.line[14].L)])

      # Function knobs with values of their own that sum up in an element, and one entry of a vector varied
    bl = mk(line())
    t = lz_twiss(bl; rf_on=false)
    s = Any[0.0, 0.0]
    sum_up() = (bl.line[1].Kn1 = 0.36 + s[1] + s[2]; nothing)
    @test check([t.q1, t.dq1, t.beta1[6]], [Knob(() -> s[j], v -> (s[j] = v; sum_up())) for j in 1:2])
    c = Context(k=[0.36, 1.2])
    l = line()
    l[1].Kn1, l[2].Kn2 = DefExpr(x -> x.k[1]), DefExpr(x -> x.k[2])
    bl = mk(l; context=c)
    t = lz_twiss(bl; rf_on=false)
    @test check([t.q1, t.dq1, t.dbeta1_2[6]], [Knob(c, :k, 2)])
    @test c.k isa Vector{Float64} && c.k == [0.36, 1.2]

      # Keywords and a reference energy that depend on a knob: errors (the derivatives were 0)
    c = Context(d=1e-3, k=0.36)
    l = line()
    l[1].Kn1 = DefExpr(x -> x.k)
    bl = mk(l; context=c)
    t, u = lz_twiss(bl; rf_on=false), lz_twiss(bl; rf_on=false, delta0=lazy(() -> c.d))
    @test_throws "`delta0`" value_and_jacobian([t.q1, u.q1], [Knob(c, :k), Knob(c, :d)])
    @test check([t.q1, u.q1], [Knob(c, :k)])
    bl = mk(line())
    bl.line[1].Bn1 = bl.line[1].Bn1
    @test_throws "reference energy" value_and_jacobian([lz_twiss(bl; rf_on=false).q1], [@knob(bl.E_ref)])
    @test bl.E_ref == 5e9

      # z of a coasting beam starts at the value given and is the same with any columns and orders (it began
      # with the slip of a turn if there was a chromatic one), equal to tracking; its derivatives
    bl = mk(line())
    zs = [twiss(bl; rf_on=false, at=[1, 4, 11], cols, kw...).z for (cols, kw) in
          ((["z"], (;)), (["z", "dbeta1"], (;)), (["z"], (; chrom=2)), (["z", "beta1"], (; order=2)))]
    t = twiss(bl; rf_on=false, cols=["x", "px", "y", "py"], at=[1]).df
    z = track(bl; v0=[t.x[1] t.px[1] t.y[1] t.py[1] 0.0 0.0], rf_on=false, at=[1, 4, 11]).data.v[1, 5, :, end]
    @test all(x -> collect(x[[1, 4, 11]]) ≈ z, zs) && z[1] == 0 && abs(z[3]) > 1e-5
    t = lz_twiss(bl; rf_on=false)
    ks = [@knob(bl.line[1].Kn1), @knob(bl.line[2].Kn2), @knob(bl.line[10].Kn0L)]
    @test check([t.z[1], t.z[4], t.z[11]], ks)
    @test check([t.z[4], t.dbeta1[4]], ks)
    x0 = twiss(bl; rf_on=false, cols=["x", "px", "y", "py"], at=[1]).df
    zt = track(bl; v0=[x0.x[1] x0.px[1] x0.y[1] x0.py[1] 0.013 0.0], rf_on=false, at=:).data.v[1, 5, :, end]
    for kw in ((;), (; order=2), (; chrom=1), (; tpsa=Descriptor(6, 1; np=2, to=1)), (; tpsa=Descriptor(6, 2; np=2, to=2)),
               (; tpsa=Descriptor(5, 1; np=2, po=2, ko=2, to=2)))
      tz = twiss(bl; rf_on=false, v0=[0.0 0 0 0 0.013 0], cols=["z", "beta1"], kw...)
      @test scalar.(tz.df.z) ≈ zt rtol=1e-12
    end
      # (of an open line: also with those of z at its start)
    open_line = mk(line())
    c = Context(beta1=5.0, beta2=4.0, z=0.02, x=1e-3)
    t = lz_twiss(open_line; rf_on=false, initial=c)
    @test check([t.z[1], t.z[4], t.z[11]], [Knob(c, :z), Knob(c, :x)])
    t = lz_twiss(open_line; rf_on=false, a_initial=lz_twiss(bl; rf_on=false).a[end])
    @test check([t.z[1], t.z[4], t.z[11]], [ks; @knob(open_line.line[1].Kn1)])
    @test_throws "reference energy" value_and_jacobian([lz_twiss(open_line; rf_on=false, initial=c).beta1[4]],
                                                       [@knob(open_line.E_ref)])

      # An error in one thread (a ring that is not stable): the others stop, and none of them sets the knobs
      # after they were set back
    code = """
      using SciBmad
      c = Context(k=0.36, k2=1.2)
      line(f) = [Quadrupole(Kn1=DefExpr(x -> f*x.k), L=0.5), Sextupole(Kn2=DefExpr(x -> x.k2), L=0.2), SBend(L=1.2, angle=pi/24),
                 Quadrupole(Kn1=-0.33, L=0.5), Sextupole(Kn2=-1.2, L=0.2), SBend(L=1.2, angle=pi/24)]
      ring(n, f) = Beamline(reduce(vcat, [line(f) for _ in 1:n]); species_ref=Species("electron"), E_ref=5e9, context=c)
      t, u = lz_twiss(ring(60, 1.0); rf_on=false), lz_twiss(ring(1, 12.0); rf_on=false)
      e, knobs = [t.q1, t.dphi1_3[6], t.w1a[3]], [Knob(c, :k), Knob(c, :k2)]
      v, J = SciBmad.value_and_jacobian(e, knobs)
      for _ in 1:3
        err = try SciBmad.value_and_jacobian([u.q1; e], knobs) catch err; sprint(showerror, err) end
        err isa String && occursin("unstable", err) || error("no error, or another one: ", err)
        c.k isa Float64 || error("the knobs are not set back")
        sleep(1)
        c.k isa Float64 && c.k2 isa Float64 || error("the knobs were set afterwards")
      end
      w, K = SciBmad.value_and_jacobian(e, knobs)
      print(Threads.nthreads(), " ", w ≈ v && K ≈ J)
      """
    @test read(`$(Base.julia_cmd()) -t 3 --project=$(Base.active_project()) -e $code`, String) == "3 true"
  end

  @testset "Controllers as knobs, evaluations in getters" begin
    qf, qd, d = Quadrupole(Kn1=0.36, L=0.5), Quadrupole(Kn1=-0.35, L=0.5), Drift(L=1.0)
    bl = Beamline([qf, d, qd, d]; species_ref=Species("electron"), E_ref=5e9)
    t = lz_twiss(bl; rf_on=false)
    e = [t.q1, t.q2]
    J0 = value_and_jacobian(e, [@knob(qf.Kn1), @knob(qd.Kn1)])[2]
      # (also of another Controller, and next to a deferred expression)
    c = Controller((qf, :Kn1) => (ele; x) -> 0.36 + x, (qd, :Kn1) => (ele; x) -> -0.35 - 2*x; vars=(; x=0.0))
    c2 = Controller((c, :x) => (ctrl; y) -> 3*y; vars=(; y=0.0))
    for (k, f) in ((@knob(c.x), 1), (@knob(c2.y), 3))
      v, J = value_and_jacobian(e, [k])
      @test v == value(e) && J ≈ f*J0*[1, -2]
      @test (qf.Kn1, qd.Kn1, c.x, c2.y) === (0.36, -0.35, 0.0, 0.0)
    end
    goal = (c.x = 0.01; value(t.q1))
    c.x = 0.0
    @test optimize!(vary=@knob(c.x), targets=[t.q1 == goal]).converged && c.x ≈ 0.01 && qf.Kn1 ≈ 0.37
      # Those that change the present values: an error, and nothing is changed (the ring was evaluated at other
      # values, and left there)
    qf.Kn1, qd.Kn1 = 0.36, -0.35
    r = Controller((qf, :Kn1) => (ele; x) -> ele.Kn1 + x, (qd, :Kn1) => (ele; x) -> -0.35; vars=(; x=0.0))
    r2 = Controller((r, :x) => (ctrl; y) -> y; vars=(; y=0.0))
    r.x = 0.01
    for k in (@knob(r.x), @knob(r2.y))
      @test_throws "present values" value_and_jacobian(e, [k])
      @test_throws "present values" value(deriv(t.q1, k))
      @test_throws "present values" optimize!(vary=k, targets=[t.q1 == goal])
      @test (qf.Kn1, qd.Kn1, r.x, r2.y) === (0.37, -0.35, 0.01, 0.0)
    end

      # An evaluation in a getter, with several threads (each waited for the other)
    code = """
      using SciBmad
      mk(k) = Beamline([Quadrupole(Kn1=k, L=0.5), Drift(L=1.0), Quadrupole(Kn1=-0.35, L=0.5), Drift(L=1.0)];
                       species_ref=Species("electron"), E_ref=5e9)
      a, b = mk(0.36), mk(0.35)
      t, u, w = lz_twiss(a; rf_on=false), lz_twiss(b; rf_on=false), lz_twiss(b; rf_on=false, delta0=1e-3)
      knobs(bl) = [Knob(bl.line[1], :Kn1), Knob(bl.line[3], :Kn1)]
      inner() = SciBmad.value_and_jacobian([u.q1, w.q1], knobs(b))[1][1]
      task = Threads.@spawn SciBmad.value_and_jacobian([t.q1, lazy(inner)], knobs(a))
      r = timedwait(() -> istaskdone(task), 60.0)
      print(Threads.nthreads(), " ", r, " ", r == :ok && fetch(task)[1] ≈ [value(t.q1), value(u.q1)])
      exit(0) # (also if it waits)
      """
    @test read(`$(Base.julia_cmd()) -t 3 --project=$(Base.active_project()) -e $code`, String) == "3 ok true"
  end

  @testset "Simultaneous evaluations and optimizations of one lattice" begin
      # Every kind of knob: of an element (placed twice, captured by a DefExpr), a variable of the context, an entry
      # of a vector there, a length, a Controller, functions with values of their own, an object of the user. In
      # another process with several threads; the numbers must be those of one call after the other
    code = """
      using SciBmad
      using SciBmad: value_and_jacobian, OptimizeProblem, residuals_and_jacobian
      mutable struct Mine; k::Any; end
      mine, own = Mine(0.0), Any[0.0]
      qf = Quadrupole(Kn1=0.36, L=0.5); d = Drift(L=1.0); qs = Sextupole(Kn2=DefExpr(c -> c.s[2]), L=0.2)
      qd = Quadrupole(Kn1=DefExpr(() -> -qf.Kn1 + mine.k), L=0.5); dc = Drift(L=DefExpr(c -> 0.5 + c.dl))
      b = SBend(L=1.0, angle=pi/24)
      ring = Beamline([qf, d, b, qs, qd, d, b, dc, qf, d, b, qd, d, b]; species_ref=Species("electron"), E_ref=5e9, context=Context(dl=0.0, s=[0.0, 1.0]))
      c = ring.context
      ctl = Controller((ring.line[5], :Ks1) => (ele; x) -> x; vars=(; x=0.0))
      vec = Controller((ring.line[12], :Ks1) => (ele; s) -> s[1], (qs, :Ks2) => (ele; s) -> s[2]; vars=(; s=[0.0, 0.0]))
      state() = (copy(vec.s), ring.line[12].Ks1, qs.Ks2, qf.Kn1, ring.line[9].Kn1, qd.Kn1, d.L, c.dl, copy(c.s), ctl.x, ring.line[5].Ks1, mine.k, own[1], qs.x_offset)
      t, u = lz_twiss(ring; rf_on=false), lz_twiss(ring; rf_on=false, delta0=1e-3)
      e = [t.q1, t.q2, u.q1, t.dbeta1[4], t.beta1[6]]
      kinds = [[@knob(qf.Kn1)], [@knob(c.dl), @knob(qf.Kn1)], [@knob(c.s[2]), @knob(c.dl)], [@knob(d.L)], [@knob(ctl.x), @knob(c.s)], [@knob(vec.s)],
               [Knob(() -> own[1], v -> (own[1] = v; qs.x_offset = v/10))], [@knob(mine.k), @knob(qf.Kn1)]]
      before = state()
      calls = [(k, [SciBmad._knob_value(j) for j in SciBmad._knobs(k)] .+ i*1e-3) for k in kinds for i in 1:4]
      f((k, x)) = value_and_jacobian(e, k, x)
      serial = map(f, calls)
      isequal(state(), before) || error("the lattice was changed: ", state(), before)
      allunique(serial) || error("the calls do not differ")
        # (against the values set in the lattice, and the derivatives of these)
      set(k, x) = (x0 = [SciBmad._knob_value(j) for j in SciBmad._knobs(k)]; setknobs!(k, x); tw = twiss(ring; rf_on=false, at=[]); w = [scalar(tw.q1), scalar(tw.q2), scalar(twiss(ring; rf_on=false, delta0=1e-3, at=[]).q1)]; setknobs!(k, x0); w)
      for ((k, x), (v, J)) in zip(calls, serial)
        w = set(k, x)
        D = reduce(hcat, [(set(k, x .+ 1e-5 .* (eachindex(x) .== j)) .- set(k, x .- 1e-5 .* (eachindex(x) .== j)))./2e-5 for j in eachindex(x)])
        isapprox(v[1:3], w; rtol=1e-11) && isapprox(J[1:3, :], D; rtol=1e-6, atol=1e-8) || error("not those of the lattice with these values: ", [k_.name for k_ in SciBmad._knobs(k)], " ", v[1:3] .- w, " ", J[1:3, :], " ", D)
      end
      isequal(state(), before) || error("the lattice was not set back")
      for _ in 1:3
        tasks = [Threads.@spawn f(x) for x in calls]
        isequal(fetch.(tasks), serial) || error("evaluations differ from the serial ones: ", [i for (i, (a, b)) in enumerate(zip(fetch.(tasks), serial)) if !isequal(a, b)])
      end
      isequal(state(), before) || error("the lattice was changed by simultaneous calls")
        # Optimizations from several starts, with different targets
      two = Knob(() -> own[1], v -> (own[1] = v; dc.L = 0.5 + v); lower=-0.2, upper=0.3)
      solve(g, solver, second=Knob(c, :dl; lower=-0.2, upper=0.3)) = (r = optimize!(; vary=[Knob(qf, :Kn1; lower=0.2, upper=0.5), second],
                                        targets=[t.q1 == g, t.q2 == g - 0.02], solver, maxiter=8, set_knobs=false); (r.x0, r.x, r.values, r.iterations))
      jobs = Any[(g, s) for g in (0.14, 0.15, 0.16) for s in (GN(), LM(), CMAES(rng=SciBmad.Random.Xoshiro(1)))]
      append!(jobs, [(g, s, two) for g in (0.14, 0.16) for s in (GN(), LM())])
      serial = [solve(j...) for j in jobs]
      isequal(fetch.([Threads.@spawn solve(j...) for j in jobs]), serial) || error("optimizations differ from the serial ones")
      isequal(state(), before) || error("the lattice was changed by an optimization")
      print(Threads.nthreads(), " ok")
      """
    @test read(`$(Base.julia_cmd()) -t 4 --project=$(Base.active_project()) -e $code`, String) == "4 ok"

    qf, qd, d = Quadrupole(Kn1=0.36, L=0.5), Quadrupole(Kn1=-0.35, L=0.5), Drift(L=1.0)
    mk() = Beamline([qf, d, qd, d]; species_ref=Species("electron"), E_ref=5e9)
    bl = mk()
    t = lz_twiss(bl; rf_on=false)
    vary = [@knob(qf.Kn1), @knob(qd.Kn1)]
    goal = value([t.q1, t.q2]) .+ 0.01
    prob = SciBmad.OptimizeProblem(; vary, targets=[t.q1 == goal[1], t.q2 == goal[2]])
      # The knobs are set at the end, or not
    for solver in (GN(), LM())
      res = optimize!(prob; solver, set_knobs=false)
      @test res.converged && (qf.Kn1, qd.Kn1) === (0.36, -0.35)
      setknobs!(prob, res.x)
      @test value([t.q1, t.q2]) ≈ goal
      setknobs!(prob, res.x0)
    end
    @test SciBmad.residuals(prob, [0.37, -0.36]) == SciBmad.residuals_and_jacobian(prob, [0.37, -0.36])[1] && SciBmad.penalty(prob, [9.0, 9.0]) == Inf
    @test (qf.Kn1, qd.Kn1) === (0.36, -0.35)
      # An error: the lattice as before
    fails = lazy(() -> (qf.Kn1 = 0.5; error("in the getter")))
    @test_throws "in the getter" optimize!(; vary, targets=[t.q1 == goal[1], fails == 0.4])
    @test (qf.Kn1, qd.Kn1) === (0.36, -0.35) && isempty(SciBmad._CALLS)
      # An optimization that sets the knobs and another call on the same Beamline at the same time: an error in the
      # second one. Not for a Beamline of other elements, one after the other, or an evaluation within the optimization
    started, go = Base.Event(), Base.Event()
    waiting = lazy(() -> (notify(started); wait(go); qd.Kn1))
    task = Threads.@spawn optimize!(; vary, targets=[t.q1 == goal[1], waiting == -0.355], maxiter=2)
    wait(started)
    @test_throws "set_knobs=false" value(t.q1)
    @test_throws "set_knobs=false" optimize!(prob; set_knobs=false)
    other = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.0), Quadrupole(Kn1=-0.35, L=0.5), Drift(L=1.0)]; species_ref=Species("electron"), E_ref=5e9)
    @test value(lz_twiss(other; rf_on=false).q1) isa Float64
    notify(go)
    @test fetch(task).x == [qf.Kn1, qd.Kn1] && value(t.q1) isa Float64 && isempty(SciBmad._CALLS)
      # (also for one with an element in common)
    started, go = Base.Event(), Base.Event()
    task = Threads.@spawn optimize!(; vary, targets=[t.q1 == goal[1], waiting == -0.355], maxiter=1)
    waiting_for(b) = value(lz_twiss(b; rf_on=false).q1)
    wait(started)
    @test_throws "set_knobs=false" waiting_for(Beamline([d, qf, d, Quadrupole(Kn1=-0.35, L=0.5)]; species_ref=Species("electron"), E_ref=5e9))
    notify(go)
    fetch(task)
    @test isempty(SciBmad._CALLS) && isempty(SciBmad._EVALUATIONS)
      # Shared knobs: the end of an optimization waits for the evaluations that run, reading one is not between two values
      # of others, reading the values does not call the setter, and a setter can evaluate something
    x, z = Any[0.0], [3.0]
    own = Knob(() -> x[1], v -> (x[1] = v; z[1] += 1); lower=-0.01, upper=0.01)
    b3 = Beamline([Quadrupole(Kn1=DefExpr(() -> 0.36 + x[1]), L=0.5), d, Quadrupole(Kn1=-0.35, L=0.5), d]; species_ref=Species("electron"), E_ref=5e9)
    t3 = lz_twiss(b3; rf_on=false)
    p3 = SciBmad.OptimizeProblem(vary=own, targets=[t3.q1 == value(t3.q1)])
    @test p3.x == [0.0] && z == [3.0]
    tasks = [Threads.@spawn value_and_jacobian([t3.q1, lazy(() -> (yield(); 0.0))], [own], [y]) for y in (0.004, 0.008) for _ in 1:10]
    read_ = [value(own) for _ in 1:10^5 if !all(istaskdone, tasks) && (yield(); true)]
    foreach(wait, tasks)
    @test !isempty(read_) && all(==(0), read_)
    n = Ref(0.0)
    evaluates = Knob(() -> x[1], v -> (x[1] = v; n[] = value(t.q1)); lower=-0.01, upper=0.01)
    task = Threads.@spawn optimize!(vary=evaluates, minimize=(evaluates - 0.005)^2, solver=CMAES(), maxiter=2)
    @test timedwait(() -> istaskdone(task), 60.0) == :ok && fetch(task).x[1] == x[1]
    @test isempty(SciBmad._CALLS) && isempty(SciBmad._EVALUATIONS)
      # A setter that fails while the values are set back: the others are set back
    y = Any[0.1, 0.2]
    fail = Ref(false)
    k1 = Knob(() -> y[1], v -> (fail[] && v == 0.1 && error("setter"); y[1] = v))
    @test_throws "setter" value_and_jacobian(t.q1, [k1, Knob(() -> y[2], v -> (y[2] = v; fail[] = v != 0.2))], [0.3, 0.4])
    @test y[2] == 0.2 && isempty(SciBmad._EVALUATIONS)
      # A callback sees and changes the lattice itself
    seen = Float64[]
    k0 = qf.Kn1
    res = optimize!(vary=Knob(qf, :Kn1; lower=0.35, upper=0.37), minimize=(t.q1 - 0.05)^2, solver=CMAES(), maxiter=2,
                    callback=r -> (push!(seen, qf.Kn1); qd.x_offset = 1e-3; value(t.q1)))
    @test seen == [k0, k0] && qd.x_offset == 1e-3 && qf.Kn1 == res.x[1]
    qd.x_offset = 0.0
    quiet = Base.CoreLogging.NullLogger()
    @test optimize!(vary=Knob(qf, :Kn1; lower=0.35, upper=0.37), minimize=(t.q1 - 0.05)^2, solver=CMAES(), maxiter=1,
                    callback=r -> Base.CoreLogging.with_logger(() -> value(t.q1), quiet)) isa SciBmad.OptimizeResult

      # No call waits for ever for others: optimizations in getters of simultaneous evaluations; one that ends, and one
      # evaluation with a function knob, while others run all the time; a task in the setter of a function knob
    clean() = isempty(SciBmad._CALLS) && isempty(SciBmad._EVALUATIONS) && isempty(SciBmad._WAITING)
    finished(tasks) = timedwait(() -> all(istaskdone, tasks), 60.0) == :ok
    ring(k=0.36) = Beamline([Quadrupole(Kn1=k, L=0.5), Drift(L=1.0), Quadrupole(Kn1=-0.35, L=0.5), Drift(L=1.0)];
                            species_ref=Species("electron"), E_ref=5e9)
    tune(r) = lz_twiss(r; rf_on=false).q1
    first_k(r) = Knob(r.line[1], :Kn1; lower=0.3, upper=0.42)
    function in_getter()
      r, inner = ring(), ring()
      return value([tune(r), lazy(() -> optimize!(vary=first_k(inner), targets=[tune(inner) == goal[1]]).x[1])])
    end
    tasks = [Threads.@spawn in_getter() for _ in 1:4]
    @test finished(tasks) && allequal(fetch.(tasks)) && clean()
    go_on = Ref(true)
    others = [Threads.@spawn (r = ring(); while go_on[]; value_and_jacobian([tune(r)], [first_k(r)]); yield(); end) for _ in 1:4]
    r1, r2 = ring(), ring(DefExpr(() -> 0.36 + x[1]))
    @test finished([Threads.@spawn(optimize!(vary=first_k(r1), targets=[tune(r1) == goal[1]])),
                    Threads.@spawn(value_and_jacobian([tune(r2)], [own], [0.001]))])
    go_on[] = false
    foreach(wait, others)
    in_setter = Knob(() -> x[1], v -> (x[1] = v; fetch(Threads.@spawn value(tune(r1)))); lower=-0.01, upper=0.01)
    @test finished([Threads.@spawn optimize!(vary=in_setter, targets=[tune(r2) == value(tune(r2)) + 1e-3])]) && clean()

      # What the knobs change decides about a conflict, not the Beamlines of the targets; one in a getter is an error too
    r3, r4 = ring(), ring()
    both = Controller((r3.line[1], :Kn1) => (ele; k) -> k, (r4.line[1], :Kn1) => (ele; k) -> k; vars=(; k=0.36))
    started, go = Base.Event(), Base.Event()
    task = Threads.@spawn optimize!(vary=Knob(r4.line[3], :Kn1; lower=-0.36, upper=-0.34), minimize=abs2(tune(r4) - 0.05),
                                    solver=CMAES(), maxiter=1, callback=_ -> (notify(started); wait(go)))
    wait(started)
    @test_throws "set_knobs=false" optimize!(vary=@knob(both.k), targets=[tune(r3) == goal[1]])
    n_calls = Ref(0)
    @test_throws "set_knobs=false" optimize!(vary=first_k(r3), targets=[tune(r3) == goal[1], lazy(() -> ((n_calls[] += 1) > 1 && value(tune(r4)); 0.0)) == 0.0])
    @test optimize!(vary=first_k(r3), targets=[tune(r3) == goal[1]]).converged # (nothing in common)
    notify(go)
    wait(task)

      # A callback that changes the lattice: the evaluations after it are of the changed one, also with a vector as knob
    c = Context(k=0.36, s=[0.36, 1.0], dl=0.0)
    for (e, k) in ((DefExpr(c -> c.k), @knob(c.k, lower=0.35, upper=0.37)), (DefExpr(c -> c.s[1]), Knob(c, :s, 1; lower=0.35, upper=0.37)))
      r = Beamline([Quadrupole(Kn1=e, L=0.5), Drift(L=DefExpr(c -> 1 + c.dl)), Quadrupole(Kn1=-0.35, L=0.5), Drift(L=1.0)];
                   species_ref=Species("electron"), E_ref=5e9, context=c)
      c.dl = 0.0
      res = optimize!(vary=k, minimize=abs2(tune(r) - 0.155), solver=CMAES(rng=Random.Xoshiro(1)), maxiter=3, callback=_ -> (c.dl = 0.05))
      @test res.values[1] == abs2(value(tune(r)) - 0.155)
    end

      # An interrupt: GN sets the best values so far (not with set_knobs=false), and nothing is left behind
    for set_knobs in (true, false)
      r = ring()
      started, n_calls = Base.Event(), Ref(0)
      blocks = lazy(() -> ((n_calls[] += 1) == 3 && (notify(started); sleep(60)); 0.0))
      task = Threads.@spawn optimize!(vary=Knob(r.line[1], :Kn1; step=1e-3), targets=[tune(r) == goal[1] + 0.02, blocks == 0.0], set_knobs=set_knobs)
      wait(started)
      schedule(task, InterruptException(); error=true)
      @test_throws "InterruptException" fetch(task)
      @test (r.line[1].Kn1 == 0.36) != set_knobs && r.line[1].Kn1 isa Float64 && clean()
    end
      # Conflicts: a variable of DEFAULT_CONTEXT, a function knob, and one in a task that a getter started; not with an
      # optimization that changes only the values of the withvalues it is in
    push!(DEFAULT_CONTEXT; k_conflict=0.36)
    w = Any[0.0]
    function during(f, r; kwargs...) # f() while an optimization of r runs
      started, go = Base.Event(), Base.Event()
      task = Threads.@spawn optimize!(vary=Knob(r.line[3], :Kn1; lower=-0.36, upper=-0.34), minimize=abs2(tune(r) - 0.05),
                                      solver=CMAES(), maxiter=1, callback=_ -> (notify(started); wait(go)); kwargs...)
      wait(started)
      try
        return f()
      finally
        notify(go)
        wait(task)
      end
    end
    for (r, k) in ((ring(DefExpr(c -> c.k_conflict)), @knob(DEFAULT_CONTEXT.k_conflict)),
                   (ring(DefExpr(() -> 0.36 + w[1])), Knob(() -> w[1], v -> (w[1] = v))))
      opt(; kwargs...) = optimize!(vary=k, targets=[tune(r) == goal[1]]; kwargs...)
      during(r; set_knobs=false) do
        @test_throws "set_knobs=false" opt()
        @test w[1] == 0 && DEFAULT_CONTEXT.k_conflict == 0.36
      end
      @test opt().converged && (w[1] != 0 || DEFAULT_CONTEXT.k_conflict != 0.36)
      w[1] = 0.0
      DEFAULT_CONTEXT.k_conflict = 0.36
    end
    pop!(DEFAULT_CONTEXT)
    r5 = ring()
    during(r5) do
      hidden = SciBmad.OptimizeProblem(vary=first_k(r1), targets=[lazy(() -> fetch(Threads.@spawn value(tune(r5)))) == 0.0])
      @test_throws "set_knobs=false" value(hidden, [0.36])
      @test_throws "set_knobs=false" optimize!(hidden; solver=CMAES(), maxiter=1)
    end
    started, go = Base.Event(), Base.Event()
    task = Threads.@spawn withvalues(r5 => (;)) do
      optimize!(vary=first_k(r5), targets=[tune(r5) == goal[1], lazy(() -> (notify(started); wait(go); 0.0)) == 0.0])
      r5.line[1].Kn1
    end
    wait(started)
    @test value(tune(r5)) isa Float64
    notify(go)
    @test fetch(task) != r5.line[1].Kn1 == 0.36 && clean()

      # Two evaluations that each start one with a function knob: all but one are errors, instead of both waiting for ever. A task
      # with another function knob in the setter of one
    both_run, n_run = Base.Event(), Threads.Atomic{Int}(0)
    inner_shared(o) = lazy(() -> (Threads.atomic_add!(n_run, 1) == 1 && notify(both_run); wait(both_run);
                                  value_and_jacobian([tune(ring(DefExpr(() -> 0.36 + o[1])))], [Knob(() -> o[1], v -> (o[1] = v))])[1][1]))
    tasks = [Threads.@spawn value([tune(ring()), inner_shared(Any[0.0])]) for _ in 1:2]
    @test finished(tasks) && count(istaskfailed, tasks) == 1 && clean()
    @test_throws "wait for each other" fetch(tasks[findfirst(istaskfailed, tasks)])
    o1, o2 = Any[0.0], Any[0.0]
    other_knob() = value_and_jacobian([tune(ring(DefExpr(() -> 0.36 + o2[1])))], [Knob(() -> o2[1], v -> (o2[1] = v))], [1e-3])
    nested = Knob(() -> o1[1], v -> (o1[1] = v; fetch(Threads.@spawn other_knob())))
    r6 = ring(DefExpr(() -> 0.36 + o1[1]))
    tasks = [Threads.@spawn value_and_jacobian([tune(r6)], [nested], [1e-3])]
    @test finished(tasks) && fetch(tasks[1]) == value_and_jacobian([tune(r6)], [Knob(() -> o1[1], v -> (o1[1] = v))], [1e-3])
    @test (o1[1], o2[1]) == (0.0, 0.0) && clean()

      # An interrupt while the end of an optimization with a function knob would wait for another evaluation
    started, go, waits = Base.Event(), Base.Event(), Base.Event()
    n_calls = Ref(0)
    task = Threads.@spawn optimize!(vary=Knob(() -> o1[1], v -> (o1[1] = v); step=1e-3),
      targets=[tune(r6) == goal[1] + 0.02, lazy(() -> ((n_calls[] += 1) == 2 && (notify(waits); wait(started)); 0.0)) == 0.0])
    wait(waits)
    other = Threads.@spawn value(lazy(() -> (wait(go); 0.0)))
    timedwait(() -> !isempty(SciBmad._WAITING), 20.0)
    notify(started)
    timedwait(() -> any(e -> !e.alone, SciBmad._EVALUATIONS) && any(e -> e.alone, SciBmad._WAITING), 20.0)
    @test !istaskdone(task) && !istaskdone(other)
    schedule(task, InterruptException(); error=true)
    @test finished([task]) && istaskfailed(task)
    notify(go)
    @test fetch(other) == 0.0 && clean()

      # A knob on a parameter group that was gotten before, and on one that two elements have
    @test_throws "parameter group" value_and_jacobian(t.q1, [Knob(qf.UniversalParams, :L)])
    q1, q2 = Quadrupole(Kn1=0.36, L=0.5), Quadrupole(L=0.5)
    q2.BMultipoleParams = q1.BMultipoleParams
    b2 = Beamline([q1, d, Quadrupole(Kn1=-0.35, L=0.5), d, q2, d, Quadrupole(Kn1=-0.35, L=0.5), d]; species_ref=Species("electron"), E_ref=5e9)
    p2 = SciBmad.OptimizeProblem(vary=Knob(q1, :Kn1; lower=0.3, upper=0.4), targets=[tune(b2) == 0.09])
    for f in (() -> value_and_jacobian(tune(b2), [@knob(q1.Kn1)]), () -> value(p2, [0.361]), () -> value(p2, [0.361;;]),
              () -> value_and_jacobian(tune(b2), [Controller((q2, :Kn1) => (ele; x) -> x; vars=(; x=0.36)) => :x]))
      @test_throws "deepcopy(a.BMultipoleParams)" f()
    end
    @test value_and_jacobian(tune(b2), [@knob(q1.x_offset)])[2] == [0.0]
    @test_throws "deepcopy(a.BMultipoleParams)" value(SciBmad.OptimizeProblem(vary=Knob(() -> q1.Kn1, v -> (q1.Kn1 = v)), minimize=tune(b2)), [0.361])
    q2.BMultipoleParams = deepcopy(q1.BMultipoleParams)
    @test value_and_jacobian(tune(b2), [@knob(q1.Kn1)])[2][1] != 0
      # Knobs that only take numbers have values, no derivatives: a function, a Context of numbers, a Controller
    numbers, typed = [0.36], Context{Float64}(k=0.36)
    k2 = b2.line[1]
    only_numbers = Controller((k2, :Kn1) => (ele; x) -> Float64(x); vars=(; x=0.36))
    b7 = Beamline([Quadrupole(Kn1=DefExpr(c -> c.k), L=0.5), d, Quadrupole(Kn1=-0.35, L=0.5), d]; species_ref=Species("electron"), E_ref=5e9, context=typed)
    b8 = ring(DefExpr(() -> numbers[1]))
    for (k, b) in ((Knob(() -> numbers[1], v -> (numbers[1] = v)), b8), (@knob(typed.k), b7), (@knob(only_numbers.x), b2))
      p = SciBmad.OptimizeProblem(vary=k, minimize=tune(b))
      f = value(p, [0.37])[1]
      @test isfinite(f[1]) && f != value(p, [0.36])[1] && value(p, [0.37; 0.36;;])[1] ≈ [f; value(p, [0.36])[1];;]
    end
  end

  @testset "Lengths that are TPSs, of any Descriptor" begin
    # s and the lengths of a line are TPSs of the Descriptor of the length, not of the current one
    d1 = Descriptor(3, 2)
    x = 0.5 + vars(d1)[1]
    r = Beamline([Drift(L=1.0), Quadrupole(Kn1=0.3, L=x), Drift(L=2.0)]; species_ref=Species("electron"), E_ref=5e9)
    d2 = Descriptor(2, 1)
    s, L = SciBmad._line_steps(r)
    @test GTPSA.desc_current == d2 && all(t -> GTPSA.getdesc(t) == d1, [s; L])
    @test GTPSA.scalar.(s) == [0, 1, 1.5, 3.5] && GTPSA.scalar.(L) == [1, 0.5, 2] && s[4][1] == L[2][1] == 1 && s[2][1] == 0
    r.line[2].L = 0.5 # (numbers as before)
    @test isequal(SciBmad._line_steps(r)[1:2], ([0.0, 1.0, 1.5, 3.5], [1.0, 0.5, 2.0]))
  end

  @testset "Knobs read while an element is tracked" begin
      # (by a transport map, a time dependent parameter; also with the one tracking without the knobs)
    c = Context(k=1e-3)
    map_(v, q, p=nothing) = ((v[1], v[2] + c.k*(1 + v[1]), v[3], v[4], v[5], v[6]), q)
    not_symplectic(v, q, p=nothing) = ((v[1], v[2] + c.k*(1 + v[1] + v[1]*v[2]), v[3], v[4], v[5], v[6]), q)
    for ele in (Marker(transport_map=map_), Marker(transport_map=not_symplectic), Kicker(Kn0L=TimeDependentParam(t -> c.k, false))), rf in (false, true)
      line = [Quadrupole(Kn1=0.36, L=0.5), SBend(L=1.2, angle=pi/24), Drift(L=0.5), ele, Quadrupole(Kn1=-0.35, L=0.5),
              SBend(L=1.2, angle=pi/24), Drift(L=0.5)]
      rf && push!(line, RFCavity(L=0.2, voltage=1e6, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition))
      b = Beamline(line; species_ref=Species("electron"), E_ref=5e9)
      t = lz_twiss(b; rf_on=rf)
      e = [t.x[4], t.q1, t.beta1[6]]
      set(k) = withvalues(() -> (tw = twiss(b; rf_on=rf); [tw.x[4], scalar(tw.q1), tw.beta1[6]]), c; k)
      D = (set(1e-3 + 1e-5) .- set(1e-3 - 1e-5))./2e-5
      for factor in (0.0, Inf)
        SciBmad._VARIATION[] = factor
        J = try
          value_and_jacobian(e, [@knob(c.k), @knob(line[1].Kn1)])[2]
        finally
          SciBmad._VARIATION[] = 1.0
        end
        @test J[:, 1] ≈ D rtol=1e-6
      end
    end
      # The orbit and δ of `initial`: z is that given, whatever the dispersion, and a derivative in δ is an error
    line = Beamline([Quadrupole(Kn1=0.36, L=0.5), SBend(L=1.2, angle=pi/24), Drift(L=0.5)]; species_ref=Species("electron"), E_ref=5e9)
    ini = Context(beta1=5.0, beta2=4.0, x=1e-3, px=1e-4, dx=0.2, dpx=0.05, z=0.02, pz=1e-3)
    t = lz_twiss(line; rf_on=false, initial=ini)
    v, J = value_and_jacobian([t.z[1], t.z[3], t.dx[3]], [Knob(ini, :dx), Knob(ini, :dpx), Knob(ini, :z)])
    @test v[1] == 0.02
    @test J[1:2, :] ≈ [0 0 1; 0 0 1] atol=1e-15
    @test J[3, 1] ≈ (withvalues(() -> value(t.dx[3]), ini; dx=0.21) - v[3])/0.01 rtol=1e-9
    @test_throws "derivatives in it are not computed" value_and_jacobian(t.x[3], [Knob(ini, :pz)])
      # (also in an open line)
    line = Beamline([Quadrupole(Kn1=0.36, L=0.5), Marker(transport_map=map_), Drift(L=0.5)]; species_ref=Species("electron"), E_ref=5e9)
    t = lz_twiss(line; rf_on=false, initial=ini)
    e = [t.x[3], t.beta1[3], t.dbeta2[3]]
    at(k) = withvalues(() -> value(e), c; k)
    @test value_and_jacobian(e, [@knob(c.k), Knob(ini, :beta1)])[2][:, 1] ≈ (at(1e-3 + 1e-5) .- at(1e-3 - 1e-5))./2e-5 rtol=1e-6 atol=1e-9
  end

  @testset "Derivatives in knobs from one tracking without them" begin
      # Against trackings with the knobs (tested above), equal up to rounding errors; and whether it was used
    line() = [Quadrupole(Kn1=0.36, L=0.5), Sextupole(Kn2=1.2, L=0.2), SBend(L=1.2, angle=pi/24, n_steps=3), Drift(L=0.3),
              Quadrupole(Kn1=-0.33, L=0.5, tilt1=0.02), Sextupole(Kn2=-1.2, L=0.2), SBend(L=1.2, angle=pi/24),
              Drift(L=0.3), Multipole(Kn3L=20.0), Kicker(Kn0L=2e-5, Ks0L=1e-5)]
    mk(l; kw...) = Beamline(l; species_ref=Species("electron"), E_ref=5e9, kw...)
    function both(e, knobs, factor=0.0)
      try
        SciBmad._VARIATION[] = Inf
        v, J = value_and_jacobian(e, knobs)
        SciBmad._VARIATION[] = factor
        logger = Test.TestLogger(min_level=Base.CoreLogging.Debug)
        w, K = Base.CoreLogging.with_logger(() -> value_and_jacobian(e, knobs), logger)
        used = any(l -> contains(string(l.message), "one tracking without them"), logger.logs)
        close = all(i -> maximum(abs, J[i, :] .- K[i, :]) < 1e-9*maximum(abs, J[i, :]) + 1e-13, axes(J, 1))
        return isapprox(v, w; rtol=1e-12) && close, used
      finally
        SciBmad._VARIATION[] = 1.0
      end
    end
    bl = mk([line(); line()])
    t = lz_twiss(bl; rf_on=false)
    unused = Context(z=1.0)
      # (one that moves the orbit, in two elements of the same kind, and one that changes nothing)
    knobs = [@knob(bl.line[1].Kn1), @knob(bl.line[2].Kn2), @knob(bl.line[10].Kn0L), @knob(bl.line[12].Kn2),
             @knob(bl.line[3].Kn1), @knob(bl.line[19].Kn3L), Knob(unused, :z)]
    for e in ([t.q1, t.beta1[6], t.x[8], t.z[9], t.c12[5], t.r52[8], t.phi1[13]],
              [t.dq2, t.dbeta1_3[6], t.dx_3[4], t.w1a[5], t.etac, t.alphac, t.slip[5], t.dzadv[7], t.q1[J1=1, delta=1]],
              [real(t.h2200[1]), imag(t.h3000[13]), t.q2[J1=1], t.phi1[8, J2=1], t.slip[4, J1=1], abs(t.dh2100[3])],
              [lz_twiss(bl; rf_on=false, delta0=2e-3).dbeta1[6], lz_twiss(bl; rf_on=false, start=1, stop=11).dq1_2, t.q1])
      @test both(e, knobs) == (true, true)
    end
      # A ring with almost no coupling: its cross-plane matrix elements are not larger than rounding errors by much
      # (the check that the maps are symplectic must accept them)
    weak() = (l = line(); l[5] = Quadrupole(Kn1=-0.33, Ks1=1e-10, L=0.5); l[10] = Kicker(Kn0L=2e-5); l)
    blw = mk(reduce(vcat, [weak() for _ in 1:10]))
    tw = lz_twiss(blw; rf_on=false)
    @test both([tw.dq1_2, tw.dbeta1_2[14], tw.q1], [@knob(blw.line[i].Kn1) for i in (1, 25, 51, 95)]) == (true, true)
      # A function knob, an element placed several times
    qf = Quadrupole(Kn1=0.36, L=0.5)
    bl2 = mk([qf; line()[2:end]; qf; line()[2:end]])
    t2 = lz_twiss(bl2; rf_on=false)
    pair = Knob(() -> bl2.line[5].Kn1, v -> (bl2.line[5].Kn1 = v; bl2.line[16].Kn2 = 1.0 + v))
    @test both([t2.dbeta1_2[4], t2.dq1_2], [@knob(qf.Kn1), pair, @knob(bl2.line[2].Kn2)]) == (true, true)
      # Rows within an element that a knob changes, elements in slices, and maps that are not symplectic
    @test both([t.beta1[3, 1], t.dbeta1[3, 2], t.x[3, 2], t.dbeta1_3[6]], knobs) == (true, true)
    sliced = [line(); line()]
    foreach(i -> sliced[i].n_slices = 2, (3, 4, 13))
    bls = mk(sliced)
    ts = lz_twiss(bls; rf_on=false)
    @test both([ts.beta1[3, 4], ts.dbeta1_3[6], ts.dq1], [@knob(bls.line[3].Kn1), @knob(bls.line[11].Kn1)]) == (true, true)
    l = [line(); line()]
    l[8] = Marker(transport_map=(v, q, p=nothing) -> ((v[1], v[2] - 3*v[1]^2 + v[1]*v[2], v[3], v[4], v[5], v[6]), q))
    l[10] = Drift(L=0.1)
    l[20] = Drift(L=0.1)
    bl3 = mk(l)
    t3 = lz_twiss(bl3; rf_on=false)
    k3 = [@knob(bl3.line[i].Kn1) for i in (1, 5, 11)]
    @test both([t3.dq1_2, t3.dbeta1_3[14]], k3) == (true, true)
    @test both([t3.dq1_2, t3.dbeta1_3[14]], [k3[1:2]; @knob(bl3.line[2].Kn2)]) == (true, true)
      # (also if it is only slightly so, at a higher order in x only, on some of the way)
    push_v(f) = Marker(transport_map=(v, q, p=nothing) -> (f(v), q))
    for (first, second) in ((v -> (v[1], v[2] + 1e-5*v[1]*v[2], v[3:6]...), nothing),
                            (v -> (v[1], v[2]*(1 - 1e-7), v[3], v[4]*(1 - 1e-7), v[5:6]...), nothing),
                            (v -> (1.05*v[1], v[2], 1.05*v[3], v[4:6]...), v -> (v[1]/1.05, v[2], v[3]/1.05, v[4:6]...)))
      l[8] = push_v(first)
      l[14] = isnothing(second) ? Drift(L=0.3) : push_v(second)
      t4 = lz_twiss(mk(deepcopy_no_beamline.(l)); rf_on=false, damping=false)
      k4 = [@knob(getfield(t4, :bl).line[i].Kn1) for i in (1, 5, 11, 15)]
      @test both([t4.dq1_2, t4.dq1_3, t4.dbeta1_3[14]], k4) == (true, true)
    end
      # A function knob that replaces the context, and knobs that set the same parameter
    c = Context(k=0.36, k2=1.2)
    l = [line(); line()]
    l[1].Kn1, l[12].Kn2 = DefExpr(x -> x.k), DefExpr(x -> x.k2)
    bl5 = mk(l; context=c)
    t5 = lz_twiss(bl5; rf_on=false)
    new_context = Knob(() -> bl5.context.k, v -> (bl5.context = Context(k=v, k2=bl5.context.k2)))
    @test first(both([t5.dq1_2, t5.dbeta1_3[14]], [new_context, @knob(bl5.line[2].Kn2), @knob(bl5.line[15].Kn1)]))
    twice = Knob(() -> bl.line[1].Kn1, v -> (bl.line[1].Kn1 = v))
    @test_throws "same parameter" value_and_jacobian([t.q1], [@knob(bl.line[1].Kn1), twice])
      # Not worth it with a single knob
    @test both([t.q1], knobs[1:1], 1.0) == (true, false)
      # In the coordinates of the body, also with knobs that move it: rows within misaligned elements
    moved = [line(); line()]
    moved[3].y_offset, moved[5].x_offset, moved[5].y_rot, moved[13].x_rot, moved[13].n_steps = 5e-4, 1e-3, 1e-3, 1e-3, 2
    blb = mk(moved)
    tb = lz_twiss(blb; rf_on=false, in_body_coordinates=true)
    @test abs(value(tb.y[3, 1] - lz_twiss(blb; rf_on=false).y[3, 1])) > 1e-4
    @test both([tb.beta1[3, 2], tb.y[3, 1], tb.px[13, 1], tb.dbeta1[3, 2], tb.n0x[3, 2], tb.x[4]],
               [@knob(blb.line[1].Kn1), @knob(blb.line[3].y_offset), @knob(blb.line[5].x_offset), @knob(blb.line[13].x_rot)]) == (true, true)
      # Spin: with it, behind a snake whose angle is a knob (n0 is horizontal), and with synchrotron motion (also
      # knobs of the cavity, which move the closed orbit in z)
    spin_cols(t, n) = [t.qspin, t.n0x[3], t.n0y[3], t.n0z[8], t.n0y[n], t.l0x[4], t.m0z[7], t.lx[5], t.mz[n], t.phispin[6]]
    ts = lz_twiss(bl; rf_on=false)
    for e in (spin_cols(ts, 13), [ts.dn0x[4], ts.dn0x_2[4], ts.qspin[delta=1], ts.dq1], [ts.qspin[J1=1, delta=1], ts.nx[4]])
      @test both(e, knobs) == (true, true)
    end
    c = Context(angle=Float64(pi))
    snake = Marker(transport_map=(v, q, p) -> (v, isnothing(q) ? q : begin # (a rotation around x)
      a, b = cos(p[1]/2), sin(p[1]/2)
      (a*q[1] - b*q[2], a*q[2] + b*q[1], a*q[3] - b*q[4], a*q[4] + b*q[3])
    end), transport_map_params=(DefExpr(c -> c.angle),))
    bl6 = mk([line(); snake; line()]; context=c)
    t6 = lz_twiss(bl6; rf_on=false)
    @test abs(value(t6.n0y[1])) < 0.01
    k6 = [@knob(bl6.line[1].Kn1), @knob(bl6.line[10].Kn0L), @knob(bl6.line[10].Ks0L), Knob(c, :angle), @knob(bl6.line[13].Kn2)]
    @test both([spin_cols(t6, 14); t6.dn0y_2[4]], k6) == (true, true)
    cavity() = RFCavity(L=0.2, voltage=1e6, rf_frequency=5e8, zero_phase=PhaseRef.AboveTransition)
    bl7 = mk([line(); line(); cavity()])
    t7, t8 = lz_twiss(bl7), lz_twiss(bl7)
    k7 = [[Knob(bl7.line[i], p) for (i, p) in ((1, :Kn1), (2, :Kn2), (10, :Kn0L), (12, :Kn2), (3, :Kn1), (19, :Kn3L))];
          @knob(bl7.line[21].voltage); @knob(bl7.line[21].phi0)]
    e7 = [t7.q1, t7.q3, t7.beta1[6], t7.x[8], t7.z[9], t7.pz[4], t7.c12[5], t7.phi3[13], t7.zx[4], t7.r52[8]]
    e8 = [spin_cols(t8, 14); t8.q3]
    for e in (e7, [real(t7.h300000[1]), imag(t7.h210000[13])], [real(t7.h220000[1]), t7.q3[J1=1]], e8, [t8.qspin[J3=1], t8.nx[4]])
      @test both(e, k7) == (true, true)
    end
      # Open lines: from given parameters, some of them knobs, and from the map of a ring or of another line, whose knobs
      # change the start (the orders that the last line needs are those of all before it)
    part() = [Quadrupole(Kn1=0.3, L=0.4), Sextupole(Kn2=1.0, L=0.2), SBend(L=1.0, angle=0.04), Quadrupole(Kn1=-0.35, Ks1=0.02, L=0.4), Kicker(Kn0L=1e-5, Ks0L=2e-5), Drift(L=0.5)]
    start = Context(beta1=8.0, alpha1=-0.5, beta2=6.0, alpha2=0.3, c12=0.02, dx=0.3, dpx=0.01, x=1e-3, y=-5e-4, z=1e-3)
    lineA, lineB = mk(part()), mk(part())
    ti = lz_twiss(lineA; rf_on=false, initial=start)
    ta = lz_twiss(lineA; rf_on=false, a_initial=t.a[end])
    tb = lz_twiss(lineB; rf_on=false, a_initial=ta.a[end])
    tsa = lz_twiss(lineA; rf_on=false, a_initial=ts.a[end])
    trf = lz_twiss(lineA; a_initial=t7.a[end])
    kA = [@knob(lineA.line[1].Kn1), @knob(lineA.line[2].Kn2), @knob(lineA.line[5].Kn0L)]
    kr = [@knob(bl.line[1].Kn1), @knob(bl.line[2].Kn2), @knob(bl.line[10].Kn0L)]
    cols(t) = [t.beta1[7], t.alpha2[4], t.x[7], t.z[7], t.phi1[5], t.c12[7], t.r12[7]]
    chromatic(t) = [t.dx[7], t.slip[7], t.dbeta1_2[7], t.w1a[5]]
    k_start = [Knob(start, k) for k in (:beta1, :alpha2, :c12, :dx, :x, :z)]
    line_cases = [([cols(ti); chromatic(ti)], [kA; k_start], [1e-4, 1e-2, 1e-6, 1e-3, 1e-4, 1e-4, 1e-4, 1e-5, 1e-4]), (cols(ti), k_start[1:2], [1e-3, 1e-4]),
                  ([cols(ta); chromatic(ta); t.q1; ta.dphi1[5]], [kA; kr], [1e-4, 1e-2, 1e-6, 1e-4, 1e-2, 1e-6]),
                  ([cols(tb); tb.dbeta1[7]; ta.beta2[4]], [@knob(lineB.line[1].Kn1); kA; kr], [1e-4, 1e-4, 1e-2, 1e-6, 1e-4, 1e-2, 1e-6]),
                  ([tsa.n0x[7], tsa.n0y[7], tsa.l0x[7], tsa.m0z[4], tsa.dn0x[7], tsa.beta1[7]], [kA; kr], [1e-4, 1e-2, 1e-6, 1e-4, 1e-2, 1e-6]),
                  ([trf.beta1[7], trf.x[7], trf.pz[7], trf.z[7], trf.zx[4]], [kA; k7[[1, 2, 3, 7]]], [1e-4, 1e-2, 1e-6, 1e-4, 1e-2, 1e-6, 1e4])]
    for (e, ks, hs) in line_cases
      @test both(e, ks) == (true, true)
      K = value_and_jacobian(e, ks)[2]
      for (j, h) in enumerate(hs)
        x0 = SciBmad._knob_value(ks[j])
        at(x) = (SciBmad.setknobs!(ks[j:j], [x]); value(e))
        d = (8*(at(x0 + h) - at(x0 - h)) - at(x0 + 2h) + at(x0 - 2h))/12h
        SciBmad.setknobs!(ks[j:j], [x0])
        @test all(i -> abs(d[i] - K[i,j]) < 1e-5*maximum(abs, K[i,:]) + 1e-9, eachindex(d))
      end
    end
      # (a map of the user with GTPSA parameters of its own: they are none of the knobs)
    D = Descriptor(6, 2; np=1, to=3)
    own = mk(line()); own.line[1].Kn1 += GTPSA.prms(D)[1]
    given = twiss(own; rf_on=false, tpsa=D, cols=["a"], at=[1]).a[1]
    tg = lz_twiss(lineA; rf_on=false, a_initial=given)
    K = value_and_jacobian([tg.beta1[7], tg.dx[7]], kA)[2]
    @test K ≈ value_and_jacobian([tg.beta1[7], tg.dx[7]], [kA; k_start[1:1]])[2][:, 1:3] && all(iszero, value_and_jacobian([tg.beta1[7]], k_start[1:1])[2])
      # Lengths: s, the circumference and the reference time behind them change too. That time is read by a kicker that
      # depends on it (with synchrotron motion: else there is no closed orbit), the knob by a transport map
    c = Context(k=0.02)
    reader() = Marker(transport_map=(v, q, p=nothing) -> ((v[1], v[2] - c.k*v[1], v[3], v[4] + c.k*v[3], v[5], v[6]), q))
    kicker() = Kicker(Kn0L=TimeDependentParam(t -> 1e-5*(1 + 2e6*t), false), L=0.3)
    bll, blt = mk([line(); reader(); line()]), mk([line(); kicker(); line(); cavity()])
    tl, tt, tp = lz_twiss(bll; rf_on=false), lz_twiss(blt; damping=false), lz_twiss(bll; rf_on=false, start=5, stop=15, initial=start)
    for (e, ks) in (([tl.beta1[6], tl.s[9], tl.s[3, 2], tl.x[8], tl.z[9], tl.phi1[13], tl.alphac, tl.etac, tl.dq1, tl.lx[5], tl.phispin[6]],
                     [@knob(bll.line[4].L), @knob(bll.line[3].L), Knob(c, :k), @knob(bll.line[15].L)]),
                    ([tt.x[15], tt.px[20], tt.q3, tt.etac], [@knob(blt.line[4].L), @knob(blt.line[22].L), @knob(blt.line[1].Kn1)]),
                    ([tp.s[7], tp.beta1[15]], [@knob(bll.line[2].L), @knob(bll.line[8].L)]))
      @test both(e, ks) == (true, true)
      K = value_and_jacobian(e, ks)[2]
      for j in eachindex(ks)
        x0 = SciBmad._knob_value(ks[j])
        at(x) = (SciBmad.setknobs!(ks[j:j], [x]); value(e))
        d = (8*(at(x0 + 1e-4) - at(x0 - 1e-4)) - at(x0 + 2e-4) + at(x0 - 2e-4))/12e-4
        SciBmad.setknobs!(ks[j:j], [x0])
        @test all(i -> abs(d[i] - K[i,j]) < 1e-5*maximum(abs, K[i,:]) + 1e-9, eachindex(d))
      end
    end
      # A reference energy that is a function of time (a ramp much faster than real ones): an element starts with the
      # reference momentum of the one before
    blr = Beamline([line(); line(); cavity()]; species_ref=Species("electron"), E_ref=TimeDependentParam(t -> 5e9 + 3e12*t, false))
    tr = lz_twiss(blr; damping=false)
    kr = [@knob(blr.line[1].Kn1), @knob(blr.line[2].Kn2), @knob(blr.line[10].Kn0L), @knob(blr.line[15].Kn1), @knob(blr.line[21].voltage)]
    er = [tr.q1, tr.q3, tr.beta1[6], tr.x[8], tr.z[9], tr.beta1[3, 2], tr.qspin, tr.n0x[3]]
    @test both(er, kr) == (true, true)
    constant = lz_twiss(bl7; damping=false)
    @test abs(value(tr.beta1[6]) - value(constant.beta1[6])) > 1e-6 # (the ramp shows)
    @test_throws "time dependent reference energy" value_and_jacobian([tr.q1], [@knob(blr.line[4].L)])
      # With radiation, whose maps are not symplectic
    bl9 = mk([line(); line(); cavity()])
    foreach(e -> e.rad_damping = true, bl9.line)
    t9 = lz_twiss(bl9)
    e9 = [t9.q1, t9.q3, t9.beta1[6], t9.z[9], t9.damp1, t9.qspin, t9.n0x[3], t9.l0x[4], t9.phispin[6]]
    k9 = [Knob(bl9.line[i], p) for (i, p) in ((1, :Kn1), (2, :Kn2), (10, :Kn0L), (12, :Kn2), (3, :Kn1), (19, :Kn3L), (21, :voltage), (21, :phi0))]
    @test both(e9, k9) == (true, true)
      # (these and those with synchrotron motion against finite differences of the lattice really set)
    for (e, ks) in (([e7; e8], k7), (e9, k9))
      K = value_and_jacobian(e, ks)[2]
      for (j, h) in enumerate((1e-4, 1e-2, 1e-6, 1e-2, 1e-4, 1e-1, 1e4, 1e-2))
        x0 = SciBmad._knob_value(ks[j])
        at(x) = (SciBmad.setknobs!(ks[j:j], [x]); value(e))
        d = (8*(at(x0 + h) - at(x0 - h)) - at(x0 + 2h) + at(x0 - 2h))/12h
        SciBmad.setknobs!(ks[j:j], [x0])
        @test all(i -> abs(d[i] - K[i,j]) < 1e-5*maximum(abs, K[i,:]) + 1e-12, eachindex(d))
      end
    end
  end

  @testset "Phases and tunes with few rows" begin
      # The phases of a row are known modulo 1 from its normal form; whole turns come from the
      # linear maps at every integration step when the rows are not all steps. A ring of 5 cells
      # with tunes of 0.97 and 0.79: rows half a turn and more apart. The rows of a twiss with few
      # rows equal those of the full table bitwise (6D and coasting, orders, spin, an open line),
      # and so do the tunes and the other summary values (the 6D etac and alphac used B3 of the
      # last row of the table instead of the end); with GTPSA parameters also the derivatives
    qf = Quadrupole(Kn1=1.2, L=0.5)
    d = Drift(L=0.1)
    cellp = [qf, Sextupole(Kn2=1.2, L=0.2), SBend(L=1.2, angle=pi/132, n_steps=4), d,
             Quadrupole(Kn1=-1.1, L=0.5, tilt=0.01), Sextupole(Kn2=-1.2, L=0.2),
             SBend(L=1.2, angle=pi/132, n_steps=4), d, Marker()]
    ring = Beamline([repeat(cellp, 5)..., HKicker(Kn0L=2e-4), RFCavity(L=1e-2, voltage=1e7,
                    rf_frequency=1e9, zero_phase=PhaseRef.AboveTransition)];
                    species_ref=Species("electron"), E_ref=18e9)
    num(x) = x isa AmplitudeDependentValue ? scalar(x.taylor_series) : x
    a = twiss(ring; rf_on=false, cols=["a"], as_taylor_series=true, at=[1]).a[1]
    for kw in ((;), (rf_on=false,), (rf_on=false, order=2), (rf_on=false, chrom=1), (spin=true,),
               (rf_on=false, a_initial=a))
      full = twiss(ring; kw...)
      @test num(full.q1) > 0.9 && num(full.q2) > 0.7
      for at in (Any[], Any[20], Any[3, 40, ring.line[45]], Any[(3.0, 3.5), 30])
        few = twiss(ring; at, kw...)
        @test (num(few.q1), num(few.q2)) == (num(full.q1), num(full.q2))
        @test keys(few.summ.sdict) == keys(full.summ.sdict)
        @test all(num(few.summ.sdict[k]) == num(full.summ.sdict[k]) for k in keys(full.summ.sdict))
        fe, fu = few.df, full.df
        for r in 1:size(fe, 1)
          j = findfirst(k -> fu.index[k] == fe.index[r] && fu.s[k] == fe.s[r], 1:length(fu.s))
          @test (fe.phi1[r], fe.phi2[r], fe.beta1[r]) == (fu.phi1[j], fu.phi2[j], fu.beta1[j])
        end
      end
    end
    D = Descriptor(6, 2; np=2, to=2, no=[2, 2, 2, 2, 2, 2, 1, 1])
    qf.Kn1 = 1.2 + prms(D)[1]
    d.L = 0.1 + prms(D)[2]
    full = twiss(ring; tpsa=D)
    few = twiss(ring; tpsa=D, at=[40])
    qf.Kn1 = 1.2
    d.L = 0.1
    scalarize!(ring)
    coefs(t) = [t[i] for i in 0:GTPSA.numcoefs(t)-1]
    @test coefs(few.phi1[40]) == coefs(full.phi1[40]) && scalar(few.phi1[40]) > 0.5
    @test coefs(few.q1.taylor_series) == coefs(full.q1.taylor_series)
  end

  @testset "Twiss of a part of the beamline (start, stop)" begin
      # Without a_initial: the periodic Twiss of the part by itself (the middle cell of three
      # equals the cell alone). With a_initial: the open line from start (equal to the rows of
      # the open Twiss of the whole line, started with its a at start). s and index are those of
      # the whole beamline, the last row is the beginning of stop
    @elements begin
      qf = Quadrupole(Kn1=1.2, L=0.5)
      sf = Sextupole(Kn2=1.2, L=0.2)
      d = Drift(L=0.1)
      b = SBend(L=1.2, angle=pi/132, n_steps=3)
      qd = Quadrupole(Kn1=-1.1, L=0.5)
      q3 = Quadrupole(Kn1=0.3, L=0.4)
      q4 = Quadrupole(Kn1=-0.25, L=0.4)
    end
    cellp = [qf, sf, b, d, qd, b, d]
    n = length(cellp)
    cell = Beamline(cellp; species_ref=Species("electron"), pc_ref=18e9)
    ring = Beamline([repeat(cellp, 3)..., q3, d, q4, d]; species_ref=Species("electron"),
                    pc_ref=18e9)
    tc = twiss(cell)
    tp = twiss(ring; start=n+1, stop=2n+1)
    @test tp.q1 ≈ tc.q1 rtol=1e-13
    @test tp.q2 ≈ tc.q2 rtol=1e-13
    @test tp.df.beta1 ≈ tc.df.beta1 rtol=1e-12
    @test tp.df.dx ≈ tc.df.dx rtol=1e-11
    @test tp.df.phi2 ≈ tc.df.phi2 rtol=1e-12 atol=1e-13
    @test tp.df.index[1] == n+1 && tp.df.index[end] == 2n+1 && tp.df.name[end] == "qf"
    @test tp.df.s ≈ tc.df.s .+ ring.line[n+1].s
    @test tp.beta1[ring.line[n+5]] == tp.beta1[n+5] == tp.df.beta1[findfirst(==(n+5), tp.df.index)]
      # Locations of several values give those in the part, an element is the one placement in
      # the part (qd and qf are placed three times in the ring; qf at the beginning and at the end
      # of the part), a beamline index outside the part is an error, and s is that of the whole ring
    tr = twiss(Beamline(repeat(cellp, 3); species_ref=Species("electron"), pc_ref=18e9))
    @test tp.beta1[:] == tp.beta1[(0.0, Inf)] == tp.df.beta1
    @test [tp.beta1[qd]] == tp.beta1[[qd]] == tp.beta1["qd"] == [tp.beta1[n+5]] &&
          tp.beta1[[qf]] == [tp.beta1[begin], tp.beta1[end]]
    @test_throws ErrorException tp.beta1[qf]
    @test occursin("placed 2 times in the part of the beamline from element $(n+1) to element " *
                   "$(2n+1)", sprint(showerror, try tp.beta1[qf] catch e; e end))
    @test tp.df.s == tr.df.s[findfirst(==(n+1), tr.df.index):findfirst(==(2n+1), tr.df.index)]
    @test_throws ErrorException tp.beta1[1]
    @test_throws ErrorException tp.beta1[end, :exit] # (the exit of `stop`, outside the part)
    @test twiss(ring; start=n+1, stop=2n+1, at=[qd, 1, "sf", (0.0, 0.6)]).df.index == [n+2, n+5]
    @test twiss(ring; start=n+1, stop=2n+1, at=[qf]).df.index == [n+1, 2n+1]
    tep = lz_twiss(ring; start=n+1, stop=2n+1)
    @test value(tep.beta1[:]) ≈ tp.df.beta1 rtol=1e-13
    @test value(tep.beta1[qd]) ≈ tp.beta1[qd] rtol=1e-13
    @test value(tep.beta1[[qf]]) ≈ tp.beta1[[qf]] rtol=1e-13
    @test tp.beta1[begin] == tp.df.beta1[1] && tp.beta1[end] == tp.df.beta1[end]
    ts = twiss(ring; start=n+2, stop=2n+2) # the cell started one element later: the same tunes
    @test ts.q1 ≈ tc.q1 rtol=1e-12
    @test !isapprox(ts.df.beta1[1], tc.df.beta1[1]; rtol=1e-3)
    @test ts.df.beta1[1] ≈ tc.df.beta1[2] rtol=1e-11
    a0 = twiss(cell; cols=["a"], as_taylor_series=true, at=[1]).a[1]
    full = twiss(ring; a_initial=a0, cols=["a", "beta1", "alpha2", "dx", "phi1"],
                 as_taylor_series=true)
    i1, i2 = 3n+1, 3n+4
    fu = full.df
    j1 = findfirst(==(i1), fu.index)
    j2 = findfirst(==(i2), fu.index)
    to = twiss(ring; a_initial=full.a[i1], start=i1, stop=ring.line[i2])
    @test to.df.index[1] == i1 && to.df.index[end] == i2
    @test to.df.beta1 ≈ scalar.(fu.beta1[j1:j2]) rtol=1e-11
    @test to.df.alpha2 ≈ scalar.(fu.alpha2[j1:j2]) rtol=1e-10
    @test to.df.dx ≈ scalar.(fu.dx[j1:j2]) rtol=1e-10
    @test to.df.phi1 ≈ scalar.(fu.phi1[j1:j2]) .- scalar(fu.phi1[j1]) rtol=1e-10 atol=1e-12
    @test to.beta1[ring.line[i2]] == to.beta1[end]
    @test twiss(ring; a_initial=full.a[i1], start=i1, stop=i2, at=[i1+1, i2, q4]).df.index ==
          [i1+1, i2-1, i2]
    te = twiss(ring; a_initial=full.a[i1], start=i1) # to the end of the beamline
    @test te.df.index[end] == -1
    @test te.beta1[end] ≈ scalar(full.beta1[end]) rtol=1e-11
    @test_throws ErrorException twiss(ring; start=5, stop=3)
    @test_throws ErrorException twiss(ring; start=qf) # placed several times
      # As expressions: [end] and [begin] are those of the part
    tw = lz_twiss(ring; a_initial=full.a[i1], start=i1, stop=i2)
    e = [tw.beta1[end], tw.alpha1[end], tw.beta2[q4], tw.phi1[end] - tw.phi1[begin]]
    v, J = value_and_jacobian(e, [@knob(q3.Kn1), @knob(q4.Kn1)])
    @test v[1:2] ≈ [to.beta1[end], to.alpha1[end]] rtol=1e-12
    fd_part = zeros(4, 2)
    for (k, q) in enumerate((q3, q4))
      q.Kn1 += 1e-6
      vp = value(e)
      q.Kn1 -= 2e-6
      fd_part[:, k] = (vp .- value(e)) ./ 2e-6
      q.Kn1 += 1e-6
    end
    @test all(abs.(J .- fd_part) .<= 1e-6 .* (abs.(fd_part) .+ 1e-3))
  end

  @testset "Phase trombone" begin
      # A phase trombone changes the tunes by phi1 and phi2 (in units of 2π, also when set later
      # through transport_map_params) and leaves the Twiss parameters unchanged
    tr = Marker()
    fodo = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.2), Quadrupole(Kn1=-0.36, L=0.5), Drift(L=1.2), tr];
        species_ref=Species("electron"), pc_ref=18e9)
    t0 = twiss(fodo)
    t = fodo[tr]
    phase_trombone!(t; phi1=0.1, phi2=-0.05)
    @test t.transport_map_params[1:3] == (0.1, -0.05, 0)
    t1 = twiss(fodo)
    @test t1.q1 ≈ t0.q1 + 0.1
    @test t1.q2 ≈ t0.q2 - 0.05
    for c in (:beta1, :beta2, :alpha1, :alpha2, :dx)
      @test all(isapprox.(getproperty(t1, c), getproperty(t0, c); rtol=1e-10, atol=1e-12))
    end
    t.transport_map_params = Base.setindex(t.transport_map_params, 0.2, 1)
    t2 = twiss(fodo)
    @test t2.q1 ≈ t0.q1 + 0.2
    @test t2.q2 ≈ t0.q2 - 0.05
  end

  @testset "Periodic knobs" begin
      # The tune change of a phase trombone is periodic in [-0.5, 0.5). From 0.45, the targets
      # (periodic in the tune) are met at 0.55, i.e. at -0.45: GN and LM reach it across the bound
      # with a periodic knob, and stop at the bound without
    tr = Marker()
    fodo = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.2), Quadrupole(Kn1=-0.36, L=0.5),
                     Drift(L=1.2), tr]; species_ref=Species("electron"), pc_ref=18e9)
    t = fodo[tr]
    phase_trombone!(t; phi1=0.45)
    get1() = t.transport_map_params[1]
    set1(v) = (t.transport_map_params = Base.setindex(t.transport_map_params, v, 1))
    tw = lz_twiss(fodo)
    set1(-0.45)
    qt = value(tw.q1)
    set1(0.45)
    targets = [cos(2pi*tw.q1) == cos(2pi*qt), sin(2pi*tw.q1) == sin(2pi*qt)]
    for solver in (GN(), LM())
      k = Knob(get1, set1; lower=-0.5, upper=0.5, periodic=true)
      res = optimize!(vary=[k]; targets, solver)
      @test res.converged && res.x == [get1()]
      @test res.x[1] ≈ -0.45 atol=1e-8
      undo!(res)
      @test get1() == 0.45
      res = optimize!(vary=[Knob(get1, set1; lower=-0.5, upper=0.5)]; targets, solver)
      @test !res.converged && res.x == [get1()] == [0.5]
      undo!(res)
    end
      # value(prob, x) and value(prob, X) wrap the knob: 0.55 is -0.5 + mod(1.05, 1), which is
      # -0.44999999999999996, and agrees with -0.45 to rounding (the trombone rotates by 2π times
      # the knob)
    k = Knob(get1, set1; lower=-0.5, upper=0.5, periodic=true)
    w = -0.5 + mod(0.55 + 0.5, 1)
    prob = SciBmad.OptimizeProblem(vary=[k]; targets, minimize=[tw.beta1[1]])
    now = get1()
    f, g = value(prob, [0.55])
    @test get1() === now && (f, g) == value(prob, [w]) # (the knobs are not changed)
    setknobs!(prob, [0.55])
    @test get1() === w
    @test f ≈ value(prob, [-0.45])[1] && isapprox(g, value(prob, [-0.45])[2]; atol=1e-14)
    set1(-0.45)
    F, G = value(prob, [0.55; w; 1.55;;])
    @test F[1, :] == F[2, :] && G[1, :] == G[2, :]
    @test F[3, :] ≈ F[2, :] && isapprox(G[3, :], G[2, :]; atol=1e-14)
    @test get1() == -0.45 # (set back)
    setknobs!(prob, [0.1]) # (unchanged inside the bounds: 0.1 + 0.5 - 0.5 is not 0.1)
    @test get1() === 0.1
      # (mod(-1e-17, 1.0) rounds up to the period: the result is the lower bound)
    @test SciBmad._wrap(Knob(get1, set1; lower=0, upper=1, periodic=true), -1e-17) === 0.0
    @test_throws "finite bounds" Knob(get1, set1; upper=0.5, periodic=true)
    @test_throws "finite bounds" @knob(t.L, lower=0, upper=0, periodic=true)
  end

  @testset "Phase trombone without synchrotron motion" begin
      # Built with the RF cavities on, the trombone rotates the 6D normal modes and changes δ: the
      # ring is then not coasting with rf_on=false. Built with rf_on=false it keeps δ, changes the
      # coasting tunes by phi1 and phi2 and leaves the lattice functions and the dispersion
      # unchanged (the trombone is at a place with dispersion)
    tr = Marker()
    cav = RFCavity(L=0.1, voltage=5e6, harmon=15, zero_phase=PhaseRef.AboveTransition)
    ring = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=1.0), SBend(L=2.0, angle=pi/20),
                     Drift(L=1.0), tr, Quadrupole(Kn1=-0.36, L=0.5), Drift(L=1.0),
                     SBend(L=2.0, angle=pi/20), Drift(L=1.0), cav];
                    species_ref=Species("electron"), pc_ref=18e9)
    t0 = twiss(ring; rf_on=false)
    phase_trombone!(ring[tr]; phi1=0.1, phi2=-0.05)
    @test_throws ErrorException twiss(ring; rf_on=false, chrom=1)
    ring[tr].MapParams = nothing
    phase_trombone!(ring[tr]; phi1=0.1, phi2=-0.05, rf_on=false)
    t1 = twiss(ring; rf_on=false)
    @test t1.q1 ≈ t0.q1 + 0.1
    @test t1.q2 ≈ t0.q2 - 0.05
    for c in (:beta1, :beta2, :alpha1, :alpha2, :dx, :dpx)
      @test all(isapprox.(getproperty(t1, c), getproperty(t0, c); rtol=1e-10, atol=1e-12))
    end
    @test twiss(ring; rf_on=false, chrom=1).dq1 isa Real
  end

  @testset "Momentum compaction and slip factor" begin
      # At low energy they differ by 1/γ²: Bmad gives Alpha_p = 2.54269E-02, Eta_p = 2.28225E-02 for
      # this ring (coasting). The δ dependence (to δ³) agrees with the derivatives of a polynomial fit
      # of one-turn tracking on the δ-dependent closed orbits: ΔT/T = -Δz/(βcT) and 
      # ΔL/L = -Δz/L + β/β0 - 1 (the differences are the accuracy of the fit, which changes with its
      # range and degree)
    e = Species("electron")
    ring = Beamline([Quadrupole(Kn1=0.36, L=0.5), SBend(L=1.2, angle=pi/132), Drift(L=0.1),
        Quadrupole(Kn1=-0.36, L=0.5), SBend(L=1.2, angle=pi/132), Drift(L=0.1)]; species_ref=e, pc_ref=10e6)
    t1 = twiss(ring)
    @test t1.alphac ≈ 2.54269e-2 rtol=1e-5
    @test t1.etac ≈ 2.28225e-2 rtol=1e-5
    tilde_m = massof(e)/10e6
    @test t1.alphac - t1.etac ≈ tilde_m^2/(1 + tilde_m^2) rtol=1e-8
    t4 = twiss(ring; chrom=3)
    @test t4.alphac[delta=0] ≈ t1.alphac rtol=1e-12
    @test t4.etac[delta=0] ≈ t1.etac rtol=1e-12
    L = 3.6
    beta(δ) = (1 + δ)/sqrt((1 + δ)^2 + tilde_m^2)
    function dz(δ)
      co = find_closed_orbit(ring; v0=[0.0 0 0 0 0 δ]).v0
      return track(ring; v0=copy(co)).data.v[1,5,1,end] - co[1,5]
    end
    rel_dt(δ) = -dz(δ)/beta(δ)*beta(0.0)/L
    rel_dl(δ) = -dz(δ)/L + beta(δ)/beta(0.0) - 1
    h, deg = 2e-2, 14
    δs = range(-h, h, length=25)
    V = [(δ/h)^k for δ in δs, k in 0:deg]
    for (f, tps) in ((rel_dt, t4.etac), (rel_dl, t4.alphac))
      c = (V \ f.(δs)) ./ h .^ (0:deg) # c[k+1] is the coefficient of δ^k of the fit
      for (k, rtol) in zip(0:3, (1e-9, 1e-7, 1e-5, 1e-3))
        @test getterm(tps, delta=k) ≈ (k + 1)*c[k+2] rtol=rtol # (the coefficient of δ^k)
      end
    end
    # With a parameter (the quadrupole strength): at order 1 the same values, at order 2 also 
    # their derivatives in it, as finite differences (in separate Beamlines: each Descriptor needs 
    # its own lattice)
    ring_k(K) = Beamline([Quadrupole(Kn1=K, L=0.5), SBend(L=1.2, angle=pi/132), Drift(L=0.1),
        Quadrupole(Kn1=-0.36, L=0.5), SBend(L=1.2, angle=pi/132), Drift(L=0.1)]; species_ref=e, pc_ref=10e6)
    D1 = Descriptor(6, 1; np=1, to=1, no=[1, 1, 1, 1, 1, 1, 1])
    tk1 = twiss(ring_k(0.36 + prms(D1)[1]); tpsa=D1)
    @test tk1.etac[] ≈ t1.etac rtol=1e-12
    @test tk1.alphac[] ≈ t1.alphac rtol=1e-12
    D2 = Descriptor(6, 2; np=1, to=2, no=[1, 1, 1, 1, 1, 1, 1])
    tk2 = twiss(ring_k(0.36 + prms(D2)[1]); tpsa=D2)
    hk = 1e-6
    tp, tm = twiss(ring_k(0.36 + hk)), twiss(ring_k(0.36 - hk))
    @test tk2.etac[] ≈ t1.etac rtol=1e-12
    @test tk2.alphac[] ≈ t1.alphac rtol=1e-12
    @test GTPSA.geti(tk2.etac.taylor_series, 7) ≈ (tp.etac - tm.etac)/(2hk) rtol=1e-7
    @test GTPSA.geti(tk2.alphac.taylor_series, 7) ≈ (tp.alphac - tm.alphac)/(2hk) rtol=1e-7
  end

  @testset "Spin normal form with n0 exactly vertical" begin
      # In a flat ring without anything tilting the spin, the closed-orbit spin axis n0 is 
      # exactly -yhat, where the rotation of n0 to yhat in NonlinearNormalForm's normal had a 
      # 0/0 axis (NaN). The result must be the limit of a ring with n0 tilted by a tiny rotation 
      # (the differences scale linearly with the tilt)
    cell() = [Quadrupole(L=0.5, Kn1=0.36), Sextupole(L=0.2, Kn2=3.0), Drift(L=1.2), Quadrupole(L=0.5, Kn1=-0.33),
        Sextupole(L=0.2, Kn2=-3.0), Drift(L=1.0), SBend(L=1.0, angle=0.05)]
    run(bl) = twiss(bl; spin=true, order=2, cols=["nx", "ny", "nz"], as_taylor_series=true, at=[1])
    flat = run(Beamline(cell(); species_ref=Species("electron"), pc_ref=1e9))
    tilted = run(Beamline([cell()..., Patch(dz_rot=1e-10)]; species_ref=Species("electron"), pc_ref=1e9))
    coefs(t) = [t[i] for i in 0:GTPSA.numcoefs(t)-1]
    @test all(isfinite, coefs(flat.qspin.taylor_series))
    @test maximum(abs.(coefs(flat.qspin.taylor_series) .- coefs(tilted.qspin.taylor_series))) < 1e-8
    for c in (:nx, :ny, :nz)
      @test maximum(abs.(coefs(getproperty(flat, c)[1]) .- coefs(getproperty(tilted, c)[1]))) < 1e-5
    end
  end

  @testset "Regressions" begin
    e = Species("electron")
    cell(L=1.2) = Beamline([Quadrupole(L=0.5, Kn1=0.36, n_steps=2), Drift(L=L, n_steps=3), Quadrupole(L=0.5, Kn1=-0.33),
        Drift(L=1.0), SBend(L=1.0, angle=0.05), Multipole(Kn0L=1e-4)]; species_ref=e, pc_ref=1e9, context=Context(Ld=1.2))
    # twiss and track are inferred, although their bodies are behind invokelatest
    @test Base.return_types(twiss, (Beamline,)) == [Twiss]
    @test only(Base.return_types((bl, v) -> track(bl; v0=v), (Beamline, Matrix{Float64}))) <:
          TrackResult
    # Error messages in several parts (LazyStrings) read as before
    qa = Quadrupole(L=0.5, Kn1=0.36); qb = Quadrupole(L=0.5, Kn1=-0.36)
    fodo2 = Beamline([qa, Drift(L=1.0), qb, Drift(L=1.0)]; species_ref=e, pc_ref=18e9)
    @test_throws ErrorException("The Twiss table has no row at the beginning of element 3: " *
                                "include it with `at`") twiss(fodo2; at=[qa]).beta1[qb]
    msg = "Beamline index 99 is not in 1:5 (5: the end)"
    @test_throws ErrorException(msg) twiss(fodo2; at=[99])
    msg = "Expected targets (e.g. `tw.q1 == 0.25`), got a Int64. (Comparing a plain vector of " *
          "expressions with `==` gives a Bool: use `.==`.)"
    @test_throws ErrorException(msg) optimize!(vary=[Knob(qa, :Kn1)], targets=1)
    # A DefExpr element length is evaluated with the Beamline's context, as in tracking
    cols = ["beta1", "alpha1", "phi1", "dx"]
    t1 = twiss(cell(DefExpr(c -> c.Ld)); cols=cols)
    t2 = twiss(cell(); cols=cols)
    @test all(getproperty(t1, c) == getproperty(t2, c) for c in (:s, :beta1, :alpha1, :phi1, :dx))
    # Selecting the last element gives only its entrance row, at the same s as in the full table
    n = length(cell().line)
    t3 = twiss(cell(); at=[n], cols=["beta1"])
    @test t3.df.index == [n] && t3.s[n] == t2.df.s[findfirst(==(n), t2.df.index)]
    # twiss does not mutate the user's initial guess
    g = [1e-3 0 0 0 0 0.0]; g0 = copy(g)
    twiss(cell(); v0=g, at=[])
    @test g == g0
    # track accepts a weight vector
    @test track(cell(); v0=zeros(3, 6), weight=ones(3)) isa TrackResult
    # getterm with all orders 0 keeps the constant term
    @elements begin
      qf = Quadrupole(Kn1=DefExpr(c -> c.kqf), L=0.5); dd = Drift(L=1.2); qd = Quadrupole(Kn1=-0.36, L=0.5)
    end
    p = Beamline([qf, dd, qd, dd]; species_ref=e, pc_ref=1e9)
    dnf = Descriptor(6, 2; np=1, to=2, no=[1, 1, 1, 1, 1, 1, 1])
    p.context.kqf = 0.36 + prms(dnf)[1]
    tw = twiss(p; tpsa=dnf, at=[])
    @test scalar(getterm(tw.q1, as_taylor_series=true)) == scalar(tw.q1.taylor_series)
    # Parametric element length: derivative of the tune and beta functions vs finite differences
    mk(Ld) = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=Ld, n_steps=2), Quadrupole(Kn1=-0.36, L=0.5),
        Drift(L=1.2), SBend(L=1.0, angle=0.05)]; species_ref=e, pc_ref=1e9)
    twp = twiss(mk(1.2 + prms(dnf)[1]); tpsa=dnf, cols=["beta1"])
    h = 1e-5
    tp = twiss(mk(1.2 + h); cols=["beta1"]); tm = twiss(mk(1.2 - h); cols=["beta1"])
    @test grad(twp.q1)[1] ≈ (tp.q1 - tm.q1)/(2h) rtol=1e-9
    @test [grad(b)[1] for b in twp.beta1] ≈ (tp.beta1 .- tm.beta1)./(2h) rtol=1e-8
    @test scalar.(twp.s) == twiss(mk(1.2); cols=["beta1"]).s
    # The de Moivre matrices: B_k = a1 J_k a1^-1, so B_k^2 = -H_k (H_k from a1 and the rows of
    # a1^-1), and E_k = -B_k J. Where they are matrices (order 1, synchrotron motion), B_k used
    # the columns of a1^-1 (in one plane [0 β; -1/β -α-α/β]); where they are maps (order 2), E_k
    # used undefined variables (UndefVarError). Orders 1 and 2 agree
    te = twiss(cell(); order=2, cols=["B1", "B2", "E1", "E2"], at=[1, 3])
    t1e = twiss(cell(); cols=["B1", "B2", "E1", "E2", "H1", "H2"], at=[1, 3])
    Jm(n) = [isodd(i) && k == i + 1 ? 1.0 : iseven(i) && k == i - 1 ? -1.0 : 0.0
             for i in 1:n, k in 1:n]
    for r in (1, 3), k in 1:2
      B, E = getproperty(te, Symbol("B", k))[r], getproperty(te, Symbol("E", k))[r]
      B1, E1 = getproperty(t1e, Symbol("B", k))[r], getproperty(t1e, Symbol("E", k))[r]
      @test E ≈ -B*Jm(size(B, 1)) atol=1e-14
      @test E1 ≈ -B1*Jm(size(B1, 1)) atol=1e-14
      @test B1^2 ≈ -getproperty(t1e, Symbol("H", k))[r] atol=1e-12
      @test B ≈ B1 atol=1e-12
    end
    rf = RFCavity(L=0.1, voltage=1e6, rf_frequency=5*299792458.0/3.6,
                  zero_phase=PhaseRef.AboveTransition)
    ring6 = Beamline([Quadrupole(Kn1=0.36, L=0.5), SBend(L=1.2, angle=pi/132), Drift(L=0.1),
        Quadrupole(Kn1=-0.36, L=0.5, tilt=0.05), SBend(L=1.2, angle=pi/132), rf];
        species_ref=e, pc_ref=1e9)
    t6 = twiss(ring6; cols=["B1", "B2", "B3", "H1", "H2", "H3"], at=[1, 4])
    for r in (1, 4), k in 1:3
      B, H = getproperty(t6, Symbol("B", k))[r], getproperty(t6, Symbol("H", k))[r]
      @test B^2 ≈ -H atol=1e-12
    end
  end

  @testset "ESR Chromatic Functions vs Tao/Bmad" begin
      # Generated with: show lat -pipe -beginning * -at dbeta_dpz_a@e24.16 -at dbeta_dpz_b@e24.16 -at dalpha_dpz_a@e24.16 -at dalpha_dpz_b@e24.16
      # TODO: Tao's dbeta_dpz_a shows a non-physical jump between elements 1 and 2
      # (both at s=0) and a ~3x discrepancy vs SciBmad at most elements.
      # SciBmad gives smooth, continuous values. Run test/investigate_chromatic.jl
      # to compare side-by-side.
    ref = readdlm(
        joinpath(@__DIR__, "reference", "esr-chromatic-tao.csv"),
        ',', Float64; skipstart=1
    )
    # Columns: dbeta_dpz_a (→∂β₁/∂pz), dbeta_dpz_b, dalpha_dpz_a, dalpha_dpz_b

    ring = include(joinpath(@__DIR__, "lattices", "esr.jl"))

    # Descriptor(6,2): 6 phase-space variables, order 2 → enables chromatic derivatives
    tw = twiss(ring; chrom=1, cols=["dbeta1", "dbeta2", "dalpha1", "dalpha2"])

    N = size(ref, 1)
    # Chromatic functions range up to ~5000 m; atol covers near-zero cases
    @test_broken all(isapprox.(tw.dbeta1,  ref[:,1]; rtol=1e-4, atol=1e-5))
    @test_broken all(isapprox.(tw.dbeta2,  ref[:,2]; rtol=1e-4, atol=1e-5))
    @test_broken all(isapprox.(tw.dalpha1, ref[:,3]; rtol=1e-4, atol=1e-5))
    @test_broken all(isapprox.(tw.dalpha2, ref[:,4]; rtol=1e-4, atol=1e-5))
  end

  @testset "ESR Closed Orbit (cv01_7 kicker) vs Tao/Bmad" begin
      # Tao reference: set element cv01_7 kick = 1e-5
      # then: show lat -pipe 1 -at orbit_x@e24.16 -at orbit_px@e24.16 -at orbit_y@e24.16 ...
      # cv01_7 is VKicker in Bmad (Kicker in SciBmad); Ks0L ↔ kick for vertical kick
    ring = include(joinpath(@__DIR__, "lattices", "esr.jl"))
    cv01_7.Ks0L = 1e-5

    co = find_closed_orbit(ring)

    # rtol=1e-3: SciBmad Kicker and Bmad VKicker have slightly different element models.
    # atol=1e-9: x, px are tiny (coupling response to vertical kick); absolute diff ~7e-10.
    @test isapprox(co.v0[1,1], 1.786150922152766e-7;  rtol=1e-3, atol=1e-9)
    @test isapprox(co.v0[1,2], -4.334497550054360e-7; rtol=1e-3, atol=1e-9)
    @test isapprox(co.v0[1,3], 2.677821948409130e-6;  rtol=1e-3, atol=1e-9)
    @test isapprox(co.v0[1,4], 2.649765658093324e-4;  rtol=1e-3, atol=1e-9)
    @test isapprox(co.v0[1,5], 0.0; atol=1e-12)
    @test isapprox(co.v0[1,6], 0.0; atol=1e-12)
  end

  @testset "Closed orbit: the coasting check's evaluation is Newton's first" begin
      # From the zero guess for one particle, find_closed_orbit gives Newton the residual and
      # Jacobian the coasting-beam check computed (the transverse block for a coasting beam):
      # the same result as with coasting_beam given, where Newton evaluates them itself
    @elements begin
      cqf = Quadrupole(Kn1=0.36, L=0.5)
      cd = Drift(L=1.2)
      cqd = Quadrupole(Kn1=-0.36, L=0.5)
      cb = SBend(L=1.0, angle=pi/20)
      ck = HKicker(Kn0L=1e-5)
      ccav = RFCavity(L=0.3, voltage=1e6, harmon=20, zero_phase=PhaseRef.AboveTransition)
    end
    cring = Beamline([repeat([cqf, cd, cb, cd, cqd, cd, cb, cd], 20); ck; ccav];
                     species_ref=Species("electron"), E_ref=1e9)
    for rf_on in (true, false)
      a = find_closed_orbit(cring; rf_on)
      b = find_closed_orbit(cring; rf_on, coasting_beam=a.coasting_beam)
      @test a.coasting_beam == !rf_on
      @test a.v0 == b.v0 && a.sol.jac == b.sol.jac && a.sol.iters == b.sol.iters
      @test maximum(abs, a.v0) > 1e-6 # (the kick makes an orbit)
    end
  end

  @testset "CPU loops instead of KernelAbstractions kernels" begin
    # On the CPU find_closed_orbit and track_spin! copy the coordinates in loops over the
    # particles, SIMD vectors of 64 bytes and a remainder one by one: bitwise equal to the
    # KernelAbstractions kernels (use_KA=true), coasting and 6D, Float64 (8 per vector) and
    # Float32 (16), batches of 19 and 37 particles
    @elements begin
      kqf = Quadrupole(Kn1=0.36, L=0.5)
      kd = Drift(L=1.2)
      kqd = Quadrupole(Kn1=-0.36, L=0.5)
      kb = SBend(L=1.0, angle=pi/20)
      kk = HKicker(Kn0L=1e-5)
      kcav = RFCavity(L=0.3, voltage=1e6, harmon=4, zero_phase=PhaseRef.AboveTransition)
    end
    kring = Beamline([repeat([kqf, kd, kb, kd, kqd, kd, kb, kd], 4); kk; kcav];
                     species_ref=Species("electron"), E_ref=1e9)
    for T in (Float64, Float32), n in (1, 19, 37), rf_on in (true, false)
      v0 = T[k == 6 ? 1e-4*(j - n/2) : 0 for j in 1:n, k in 1:6]
      a = find_closed_orbit(kring; rf_on, v0=copy(v0))
      b = find_closed_orbit(kring; rf_on, v0=copy(v0), use_KA=true)
      @test a.v0 == b.v0 && a.sol.jac == b.sol.jac && a.coasting_beam == !rf_on
      @test maximum(abs, a.v0[:, 1]) > 1e-7 # (the kick makes an orbit)
    end
    res = track(kring; v0=1e-4 .* sin.(reshape(1:114, 19, 6)), n_turns=2, spin=true, at=[kqd])
    q = res.data.q
    for (qT, s0) in ((q, [0.0, 1.0, 0.0]), (q, cos.(reshape(1:57, 19, 3))),
                     (Float32.(q), Float32[0.6, 0.8, 0.0]))
      s = track_spin(qT, s0)
      sk = similar(s)
      SciBmad._rotate_spins!(SciBmad.KA.CPU())(reshape(sk, 19, 3, :), reshape(qT, 19, 4, :), s0;
                                               ndrange=19)
      @test s == sk && !any(isnan, s)
    end
  end

  @testset "Closed orbit with batched lengths and energies" begin
    # Each entry of a batched length or reference energy gives the closed orbit of the lattice with
    # that value (the kick is unnormalized, so its angle depends on the energy), coasting and 6D
    cav = RFCavity(L=1e-2, voltage=1e7, rf_frequency=1e9, zero_phase=PhaseRef.AboveTransition)
    line(Ld, E; rf=false) = Beamline([Quadrupole(Kn1=0.36, L=0.5), Drift(L=Ld),
        Quadrupole(Kn1=-0.36, L=0.5), SBend(L=1.2, angle=pi/132), HKicker(Bn0L=-1e-3),
        (rf ? [cav] : [])...]; species_ref=Species("electron"), E_ref=E)
    for rf in (false, true)
      rb = find_closed_orbit(line(BatchParam([1.2, 1.3]), 18e9; rf); v0=zeros(2, 6))
      eb = find_closed_orbit(line(1.2, BatchParam([18e9, 10e9]); rf); v0=zeros(2, 6))
      @test rb.coasting_beam == eb.coasting_beam == !rf
      for (k, (Ld, E)) in enumerate(((1.2, 18e9), (1.3, 18e9)))
        @test rb.v0[k, :] ≈ find_closed_orbit(line(Ld, E; rf)).v0[1, :] rtol=1e-12 atol=1e-18
      end
      for (k, (Ld, E)) in enumerate(((1.2, 18e9), (1.2, 10e9)))
        @test eb.v0[k, :] ≈ find_closed_orbit(line(Ld, E; rf)).v0[1, :] rtol=1e-12 atol=1e-18
      end
      @test !(eb.v0[1, 1] ≈ eb.v0[2, 1]) # (control: the energies give different orbits)
    end
  end

  @testset "dynamic_aperture" begin
    # Along each angle of the polar grid the boundary is the first particle lost, in units of the
    # beam sizes at the beginning of the beamline (Inf if none is lost): checked against tracking the
    # same grid points with track. The whole circle of angles, Float32 coordinates on the CPU,
    # verbose=false, and BatchParams in the lattice (not supported: an error)
    ring(s) = Beamline([Quadrupole(Kn1=0.36, L=0.5), Sextupole(Kn2=s, L=0.2),
        SBend(L=1.2, angle=pi/132), Drift(L=0.1), Quadrupole(Kn1=-0.36, L=0.5),
        Sextupole(Kn2=-s, L=0.2), SBend(L=1.2, angle=pi/132), Drift(L=0.1)];
        species_ref=Species("electron"), pc_ref=18e9)
    kw = (; n_turns=50, emit_1=1e-9, emit_2=1e-10, n_r=5, max_sig_x=1e3, max_sig_y=1e3,
          verbose=false)
    bl = ring(40.0)
    da = dynamic_aperture(bl; kw..., n_theta=5, deltas=[0.0])
    x, y = da.x, da.y
    @test da isa DynamicAperture
    @test size(x) == size(y) == (5, 1) && any(isinf, x) && any(isfinite, x)
    E = twiss(bl; at=[1], cols=["E1", "E2"], rf_on=false)
    sx = sqrt(E.E1[1][1,1]*1e-9 + E.E2[1][1,1]*1e-10)
    sy = sqrt(E.E1[1][3,3]*1e-9 + E.E2[1][3,3]*1e-10)
    co = find_closed_orbit(bl; rf_on=false).v0
    rs = range(0, 1, length=5)[2:end]
    for (j, θ) in enumerate(range(0, pi, length=5))
      v0 = reduce(vcat, [co .+ [1e3*r*cos(θ)*sx 0 1e3*r*sin(θ)*sy 0 0 0] for r in rs])
      state = track(bl; v0, n_turns=50).state[turn=50]
      k = findfirst(!=(BeamTracking.STATE_ALIVE), state)
      @test isnothing(k) ? (x[j] == y[j] == Inf) :
            (x[j] ≈ 1e3*rs[k]*cos(θ) && y[j] ≈ 1e3*rs[k]*sin(θ))
        # (every particle of the grid, also beyond the first one lost)
      @test da.lost[:, j, 1] == (state .!= BeamTracking.STATE_ALIVE)
      @test da.grid_x[:, j] ≈ 1e3 .* rs .* cos(θ) && da.grid_y[:, j] ≈ 1e3 .* rs .* sin(θ)
    end
    @test da.orbit_lost == [false] && da.deltas == [0.0] && da.thetas ≈ range(0, pi, length=5)
      # (what the plot recipes draw: every particle once, the closed orbit as a survivor, and the
      # boundary through the first particle lost along each angle)
    q = SciBmad._da_plot_points(da, 1)
    @test length(q.alive[1]) + length(q.lost[1]) == length(da.grid_x) + 1
    @test length(q.lost[1]) == count(da.lost) && (0.0, 0.0) in zip(q.alive...)
    @test q.boundary[1] ≈ [isinf(x[j]) ? 1e3*cos(θ) : x[j] for (j, θ) in enumerate(da.thetas)]
    @test da.resolution == 1/(4*5) && da.min_area == da.resolution
    @test dynamic_aperture(bl; kw..., n_theta=5, deltas=[0.0], min_area=0.3).min_area == 0.3
    daf = dynamic_aperture(bl; kw..., n_theta=9, deltas=[0.0], theta_lims=(0, 2pi))
    xf, yf = daf.x, daf.y
    @test xf[1:5] ≈ x && yf[1:5] ≈ y && xf[9] ≈ xf[1]
    da32 = dynamic_aperture(bl; kw..., n_theta=5, deltas=[0.0], coordinates_number_type=Float32)
    @test da32.x ≈ x && da32.y ≈ y && da32.lost == da.lost
      # (Float32 coordinates are tracked with the default t_ref of a Bunch, Float64 after
      # BeamTracking 0.10.5: the kernel chains of the check for BatchParams are built with it too,
      # not with a Float32 one, which cost 126 more MethodInstances in the first Float32 DA)
    t_refs = Set(fieldtype(B, :t_ref) for m in methods(SciBmad.BTBL._track!)
                 for mi in Base.specializations(m) if mi isa Core.MethodInstance
                 for B in Base.unwrap_unionall(mi.specTypes).parameters
                 if B isa DataType && B <: Bunch && isconcretetype(B) &&
                    eltype(fieldtype(fieldtype(B, :coords), :v)) == Float32)
    @test t_refs == Set([typeof(Bunch(zeros(Float32, 1, 6)).t_ref)])
    out = mktemp() do path, io
      redirect_stdout(io) do
        dynamic_aperture(bl; kw..., n_theta=3, deltas=[0.0])
      end
      flush(io)
      read(path, String)
    end
    @test isempty(out)
    @test_throws ErrorException dynamic_aperture(ring(BatchParam([40.0, 0.0])); kw..., n_theta=3,
                                                 deltas=[0.0])
      # r, area and reach of a boundary at the fractions ρ[i] of the grid radius along every
      # angle (r = ρ, area = ρ^2), Inf (r = 1) and 0 (r = 0); reach where the area falls below
      # min_area, interpolated in δ
    θs = range(0, pi, length=4)
    ρ = [0.9, 0.5, 0.2, 0.0]
    g = SciBmad._da_grid(range(0, 1, length=5)[2:end], θs, [0.0, 1e-3, 2e-3, 3e-3], 20, 30, 0.01)
    xs = [20*ρi*cos(θ) for θ in θs, ρi in ρ]
    ys = [30*ρi*sin(θ) for θ in θs, ρi in ρ]
    syn = SciBmad._dynamic_aperture(xs, ys, fill(0x1, 1 + 4*4, 4), g)
    @test syn.r ≈ repeat(ρ', 4) atol=1e-15
    @test syn.area ≈ ρ.^2 atol=1e-15
    @test syn.reach ≈ 2e-3 + 1e-3*(0.04 - 0.01)/0.04
    syn = SciBmad._dynamic_aperture(fill(Inf, 4, 4), fill(Inf, 4, 4), fill(0x1, 1 + 4*4, 4), g)
    @test syn.r == ones(4, 4) && syn.area == ones(4) && syn.reach == 3e-3
    @test occursin("reach", sprint(show, MIME"text/plain"(), syn))
  end

  @testset "batch_dynamic_aperture" begin
    # Versions of a ring (values of context variables) tracked as one bunch, coasting and 6D.
    # Versions with other sextupole strengths have the beam sizes of the ring as called: what
    # dynamic_aperture gives for each, to rounding (the beam sizes from twiss depend on the
    # sextupole strengths in the last bits, in 6D sig_x 1.1736234823131933e-4 for Kn2 = 30 and
    # 1.1736234823131919e-4 for Kn2 = 55). Versions with other optics and closed orbits: the
    # first particle lost along each angle, checked against tracking their grids (with the beam
    # sizes of the ring as called) with track; without a closed orbit, zero columns. Reversing
    # the versions reverses the result; the context is restored
    function ring(rf)
      els = [Quadrupole(Kn1=DefExpr(c -> c.kf), L=0.5), Sextupole(Kn2=DefExpr(c -> c.ks), L=0.2),
             SBend(L=1.2, angle=pi/132), Drift(L=0.1), Quadrupole(Kn1=-0.36, L=0.5),
             Sextupole(Kn2=DefExpr(c -> -c.ks), L=0.2), SBend(L=1.2, angle=pi/132),
             Drift(L=0.1), Multipole(Kn0L=DefExpr(c -> c.kick))]
      rf && push!(els, RFCavity(L=0.1, voltage=2e6, harmon=1, zero_phase=PhaseRef.AboveTransition))
      bl = Beamline(els; species_ref=Species("electron"), pc_ref=18e9)
      bl.context.kf = 0.36
      bl.context.ks = 40.0
      bl.context.kick = 0.0
      return bl
    end
    kw = (; n_turns=50, emit_1=1e-9, emit_2=1e-10, n_r=6, n_theta=5, max_sig_x=1e3,
          max_sig_y=1e3, deltas=[0.0, 2e-3], verbose=false)
    rs = range(0, 1, length=6)[2:end]
    for rf in (false, true)
      bl = ring(rf)
      X = [30.0; 40.0; 55.0;;] # (rows: versions, columns: variables)
      das = batch_dynamic_aperture(bl, [:ks], X; kw...)
      @test das isa Vector{DynamicAperture} && length(das) == 3
      @test all(size(d.x) == size(d.y) == (5, 2) for d in das)
      @test any(d -> any(isinf, d.x) && any(isfinite, d.x), das)
      @test das[1].x != das[3].x
      @test das[1].grid_x === das[3].grid_x # (one grid for all settings)
      for c in 1:3
        ds = withvalues(bl.context; ks=X[c]) do
          dynamic_aperture(bl; kw...)
        end
        @test ds.x ≈ das[c].x && ds.y ≈ das[c].y && ds.lost == das[c].lost
      end
      dr = batch_dynamic_aperture(bl, [:ks], reverse(X; dims=1); kw...)
      @test all(isequal(a.x, b.x) && isequal(a.y, b.y) && a.lost == b.lost
                for (a, b) in zip(dr, reverse(das)))
      @test bl.context.ks == 40.0
      d32 = batch_dynamic_aperture(bl, [:ks], X; kw..., coordinates_number_type=Float32)
      @test all(a.x ≈ b.x && a.y ≈ b.y for (a, b) in zip(d32, das))

      X = [0.36  0.0;
           0.37  2e-5;
           0.35 -1e-5;
           0.36  0.3] # (no closed orbit with a kick of 0.3)
      das = batch_dynamic_aperture(bl, [:kf, :kick], X; kw...)
      @test iszero(das[4].x) && iszero(das[4].y)
      @test all(das[4].orbit_lost) && all(das[4].lost) && das[4].area == zeros(2)
      @test !any(das[1].orbit_lost)
      @test bl.context.kf == 0.36 && bl.context.kick == 0.0
      E = twiss(bl; at=[1], cols=["E1", "E2"], rf_on=rf)
      sx = sqrt(E.E1[1][1,1]*1e-9 + E.E2[1][1,1]*1e-10)
      sy = sqrt(E.E1[1][3,3]*1e-9 + E.E2[1][3,3]*1e-10)
      for c in 1:3
        withvalues(bl.context; kf=X[c, 1], kick=X[c, 2]) do
          v0 = [zeros(2, 5) kw.deltas]
          co = rf ? find_closed_orbit(bl).v0 .+ v0 :
                    find_closed_orbit(bl; v0, coasting_beam=true, rf_on=false).v0
          for i in 1:2, (j, θ) in enumerate(range(0, pi, length=5))
            v = reduce(vcat, [co[i:i, :] .+ [1e3*r*cos(θ)*sx 0 1e3*r*sin(θ)*sy 0 0 0]
                              for r in rs])
            state = track(bl; v0=v, n_turns=50).state[turn=50]
            k = findfirst(!=(BeamTracking.STATE_ALIVE), state)
            @test isnothing(k) ? (das[c].x[j, i] == das[c].y[j, i] == Inf) :
                  (das[c].x[j, i] ≈ 1e3*rs[k]*cos(θ) && das[c].y[j, i] ≈ 1e3*rs[k]*sin(θ))
            @test das[c].lost[:, j, i] == (state .!= BeamTracking.STATE_ALIVE)
          end
        end
      end
    end
    @test_throws "one column for each" batch_dynamic_aperture(ring(false), [:ks, :kf],
                                                                [40.0; 30.0;;]; kw...)
    bl = ring(false)
    bl.context.kf = BatchParam([0.36, 0.37])
    @test_throws "other BatchParams" batch_dynamic_aperture(bl, [:ks], [40.0; 30.0;;]; kw...)
  end

  @testset "lz_dynamic_aperture and batched values" begin
      # The quantities of a lazy dynamic aperture are read by position exactly as the arrays of
      # a DynamicAperture (Julia's indexing of an array of the same shape), and their values are
      # those of dynamic_aperture; mixed with a lazy twiss; no derivatives (an error before any
      # knob is changed)
    function ring()
      els = [Quadrupole(Kn1=DefExpr(c -> c.kf), L=0.5), Sextupole(Kn2=DefExpr(c -> c.ks), L=0.2),
             SBend(L=1.2, angle=pi/132), Drift(L=0.1), Quadrupole(Kn1=-0.36, L=0.5),
             Sextupole(Kn2=DefExpr(c -> -c.ks), L=0.2), SBend(L=1.2, angle=pi/132), Drift(L=0.1)]
      bl = Beamline(els; species_ref=Species("electron"), pc_ref=18e9)
      bl.context.kf = 0.36
      bl.context.ks = 40.0
      return bl
    end
    bl = ring()
    kw = (; n_turns=50, emit_1=1e-9, emit_2=1e-10, n_r=6, n_theta=5, max_sig_x=1e3,
          max_sig_y=1e3, deltas=[0.0, 1e-3, 2e-3])
    d = dynamic_aperture(bl; kw..., verbose=false)
    ld = lz_dynamic_aperture(bl; kw...)
    for (name, idxs) in ((:x, [(1, 1), (5, 3), (2, :), (:, 1), (:, :), (CartesianIndex(2, 2),),
                               (7,), (2:3, [1, 3])]),
                         (:r, [(3, 2), (:, 2), (1:2, 3)]),
                         (:area, [(1,), (:,), (2:3,), ([1, 3],), ([true, false, true],)]))
      for idx in idxs
        @test isequal(value(getproperty(ld, name)[idx...]), getproperty(d, name)[idx...])
      end
    end
    @test value(ld.area[end]) == d.area[end] && value(ld.x[end, end]) == d.x[end, end]
    @test value(ld.x[end]) == d.x[end] && value(ld.r[2, end]) == d.r[2, end]
    @test value(ld.reach) == d.reach
    @test ld.resolution == d.resolution && ld.min_area == d.min_area && ld.deltas == d.deltas
    @test ld.thetas == d.thetas
    @test_throws BoundsError ld.area[4]
    @test_throws "needs `n_turns`" lz_dynamic_aperture(bl; kw[(:emit_1, :emit_2, :n_r, :n_theta,
                                                         :max_sig_x, :max_sig_y, :deltas)]...)
    tw = lz_twiss(bl)
    @test value([ld.area[1] - ld.area[end], tw.q1, maximum(ld.area[:])]) ==
          [d.area[1] - d.area[end], value(tw.q1), maximum(d.area)]
    @test_throws "no derivatives" SciBmad.value_and_jacobian([ld.area[1]], [@knob(bl.context.ks)])
    @test_throws "no derivatives" optimize!(vary=[@knob(bl.context.ks)],
                                            targets=[ld.area[1] >= 0.9])
    @test bl.context.ks == 40.0
      # value(prob, x) and value(prob, X): with knobs that are variables of the ring's context,
      # the dynamic aperture of all candidates comes from one batch_dynamic_aperture (bitwise),
      # and agrees with value(prob, x) of each candidate (the beam sizes from twiss differ in the
      # last bits); the knobs are set back afterwards
    prob = SciBmad.OptimizeProblem(vary=[@knob(bl.context.ks)],
                                   targets=[ld.reach >= 2e-3, tw.q1 <= 0.2],
                                   minimize=[-ld.area[1], -ld.area[end]])
    X = [30.0; 40.0; 55.0;;]
    F, G = value(prob, X)
    @test bl.context.ks == 40.0
    das = batch_dynamic_aperture(bl, [:ks], X; kw..., verbose=false)
    @test F == [-[a.area[1] for a in das] -[a.area[end] for a in das]]
    for c in 1:3
      f, g = value(prob, X[c, :])
      @test f ≈ F[c, :] && g ≈ G[c, :]
    end
    d30 = withvalues(bl.context; ks=30.0) do; dynamic_aperture(bl; kw..., verbose=false) end
    f, g = value(prob, [30.0])
    @test f == [-d30.area[1], -d30.area[end]] && g[1] == 2e-3 - d30.reach - 1e-8
    bl.context.ks = 40.0
      # A candidate without a closed orbit (unstable): Inf in its rows, the others as alone
    prob2 = SciBmad.OptimizeProblem(vary=[@knob(bl.context.kf)], targets=[tw.q1 <= 0.2],
                                    minimize=[-ld.area[1]])
    F2, G2 = value(prob2, [0.36; 5.0; 0.37;;])
    @test all(isinf, F2[2, :]) && all(isinf, G2[2, :]) && all(isfinite, F2[[1, 3], :])
    @test bl.context.kf == 0.36
      # Knobs that are not context variables: one dynamic_aperture per candidate, bitwise as alone
    prob3 = SciBmad.OptimizeProblem(vary=[Knob(bl.line[5], :Kn1)], minimize=[-ld.area[1], tw.q1])
    X3 = [-0.36; -0.37;;]
    F3, _ = value(prob3, X3)
    @test bl.line[5].Kn1 == -0.36
    @test F3 == reduce(vcat, (value(prob3, X3[c, :])[1]' for c in 1:2))
      # The batch gets the wrapped values of a periodic knob (ks is not periodic: this only checks
      # what batch_dynamic_aperture is given)
    prob4 = SciBmad.OptimizeProblem(vary=[@knob(bl.context.ks, lower=0, upper=50, periodic=true)],
                                    minimize=[-ld.area[1]])
    @test value(prob4, [80.0;;]) == value(prob4, [30.0;;]) && bl.context.ks == 40.0
    @test_throws "a column for each" value(prob3, [1.0 2.0])
      # CMAES on it: the archive holds what value(prob, X) gives for its candidates, and the ring
      # is left at the best one
    res = optimize!(vary=[@knob(bl.context.ks, lower=0, upper=60)], targets=[ld.reach >= 2e-3],
                    minimize=-ld.area[end], solver=CMAES(rng=Xoshiro(1), lambda=4), maxiter=3)
    a = res.archive
    @test size(a.x) == (12, 1) && a.generation == repeat(1:3, inner=4)
    F, G = value(res.problem, a.x)
    @test F == a.f && G == a.g && G == max.(2e-3 .- a.t, 0) .- 1e-8
    i = findfirst(==(res.x), collect(eachrow(a.x)))
    @test bl.context.ks == res.x[1] && res.values == [a.t[i, :]; a.f[i, :]]
    f, g = value(res.problem, res.x) # (one dynamic_aperture: beam sizes from twiss)
    @test f ≈ a.f[i, :] && g ≈ a.g[i, :]
    bl.context.ks = 40.0
      # Fidelity levels: value(prob, X; fidelity) computes the dynamic aperture with those keyword
      # arguments (bitwise batch_dynamic_aperture), and keeps the source's own
    kw3 = merge(kw, (max_sig_x=3e3, max_sig_y=3e3)) # (an area that depends on ks)
    ld3 = lz_dynamic_aperture(bl; kw3...)
    prob5 = SciBmad.OptimizeProblem(vary=[@knob(bl.context.ks, lower=0, upper=60)],
                                    targets=[lazy(() -> bl.context.ks) >= 25],
                                    minimize=-ld3.area[end])
    X5 = [30.0; 45.0;;]
    F5, _ = value(prob5, X5; fidelity=(n_turns=10,))
      # (also where each candidate has its own dynamic_aperture)
    prob6 = SciBmad.OptimizeProblem(vary=[Knob(bl.line[5], :Kn1)], minimize=-ld3.area[end])
    F6 = value(prob6, X3; fidelity=(n_turns=3,))[1]
    @test F6 == value(SciBmad.OptimizeProblem(vary=prob6.knobs, minimize=-lz_dynamic_aperture(bl; kw3..., n_turns=3).area[end]), X3)[1]
    @test F6 != value(prob6, X3)[1]
    das = batch_dynamic_aperture(bl, [:ks], X5; kw3..., n_turns=10, verbose=false)
    @test vec(F5) == -[d.area[end] for d in das]
    @test getfield(ld3, :kwargs)[:n_turns] == 50 && !haskey(getfield(ld3, :kwargs), :min_area)
    value(prob5, X5; fidelity=(n_turns=10, min_area=0.2))
    @test !haskey(getfield(ld3, :kwargs), :min_area)
    @test_throws "shape" value(prob5, X5; fidelity=(deltas=[0.0],))
      # (a level may be a Dict with String keys, as Python gives it)
    @test value(prob5, X5; fidelity=Dict("n_turns" => 10))[1] == F5
    @test CMAES(fidelity=[Dict("n_turns" => 10), Dict("n_turns" => 50)]).fidelity ==
          [(n_turns=10,), (n_turns=50,)]
    @test_throws "no source" value(prob5, X5; fidelity=(n_turnz=10,))
    @test_throws "give `ftol`" optimize!(vary=prob5.knobs, minimize=-2*ld3.area[end],
                                         solver=CMAES(fidelity=[(n_turns=10,)]))
      # CMAES moves a run to the next level once its best is flat (the area is in steps of the
      # grid) for 10 + 30n/λ generations and its median candidate is feasible; the archive holds
      # the values at the level of each candidate, also the candidates of the generation of the
      # move computed at the new level; the result and the Pareto front are of the last level;
      # continuing across the move is bitwise an uninterrupted optimization
    s5 = CMAES(rng=Xoshiro(1), lambda=4, fidelity=[(n_turns=10,), (n_turns=50,)])
    res = optimize!(prob5; solver=s5, maxiter=40)
    sw = only(res.state.switches)
    a = res.archive
    @test sw.run == 1 && sw.level == 2 && sw.generation >= 1 + 10 + 30*1/4
    @test all(a.level[a.generation .< sw.generation] .== 1)
    @test all(a.level[a.generation .> sw.generation] .== 2)
    @test count(a.generation .== sw.generation) == 8 && res.runs[1].level == 2
    l1, l2 = findall(==(1), a.level)[1:4], findall(==(2), a.level)[1:4]
    @test value(prob5, a.x[l1, :]; fidelity=(n_turns=10,))[1] == a.f[l1, :]
    @test value(prob5, a.x[l2, :])[1] == a.f[l2, :]
    @test all(i -> a.level[i] == 2, pareto_front(res).index)
    @test bl.context.ks == res.x[1] && res.x[1] >= 25
    r20 = optimize!(prob5; solver=s5, maxiter=20)
    bl.context.ks = 40.0
    r20b = optimize!(r20; maxiter=20)
    @test isequal(r20b.archive, res.archive) && isequal(r20b.runs, res.runs)
    bl.context.ks = 40.0
  end

  @testset "CMAES" begin
      # Function knobs on a vector x and expressions of it (lazy getters)
    rosen(x) = sum(100*(x[i+1] - x[i]^2)^2 + (1 - x[i])^2 for i in 1:length(x)-1)
    x = zeros(4)
    ks = [Knob(() -> x[i], v -> (x[i] = v); lower=-2, upper=2, name="x$i") for i in 1:4]
    f = lazy(() -> rosen(x))
      # The minimum of the Rosenbrock function; the lattice is left at the best candidate
    res = optimize!(vary=ks, minimize=f, solver=CMAES(rng=Xoshiro(1)), maxiter=400)
    @test res.converged && res.iterations == 400 && res.evaluations == size(res.archive.x, 1)
    @test res.x ≈ ones(4) atol=1e-4
    @test x == res.x && res.values == [rosen(x)]
    @test occursin("with CMA-ES", sprint(show, res))
      # Continuing from a result is bitwise an uninterrupted optimization (also with the lattice
      # changed in between)
    x .= 0
    r60 = optimize!(vary=ks, minimize=f, solver=CMAES(rng=Xoshiro(2), repeats=2), maxiter=60)
    x .= 0
    r30 = optimize!(vary=ks, minimize=f, solver=CMAES(rng=Xoshiro(2), repeats=2), maxiter=30)
    x .= 0.3
    r30b = optimize!(r30)
    @test isequal(r30b.archive, r60.archive) && isequal(r30b.runs, r60.runs)
    @test r30b.x == r60.x && r30b.history == r60.history[31:end]
      # A target is a constraint: in three dimensions (where the Rosenbrock function has no other
      # local minimum) the minimum with x1 <= 0.5 is 0.806930693069303 (SciPy's SLSQP, the same
      # from 100 random starts), here with x1 up to the target's tol above 0.5
    x .= 0
    res = optimize!(vary=ks[1:3], targets=[lazy(() -> x[1]) <= 0.5],
                    minimize=lazy(() -> rosen(x[1:3])), solver=CMAES(rng=Xoshiro(3)), maxiter=400)
    @test res.converged && res.values[1] <= 0.5 + 1e-8
    @test res.values[2] ≈ 0.806930693069303 atol=1e-7
      # Two objectives |x - a|² and |x - b|², whose Pareto front is the segment from a to b: with
      # the weights (1, 1/r) the best has f2 = r*f1, at a + 2/3 (b - a) for r = 1/4. The front of
      # the archive is not dominated
    x2 = zeros(2)
    ks2 = [Knob(() -> x2[i], v -> (x2[i] = v); lower=-2, upper=2) for i in 1:2]
    a, b = [1.0, 0.0], [0.0, 1.0]
    f1, f2 = lazy(() -> sum(abs2, x2 .- a)), lazy(() -> sum(abs2, x2 .- b))
    res = optimize!(vary=ks2, minimize=[f1, f2], maxiter=150,
                    solver=CMAES(rng=Xoshiro(4), weights=[[1, 1], [1, 4]], repeats=2))
    @test [r.weights for r in res.runs] == [1, 1, 2, 2]
      # (the weight vectors may also be the rows of a matrix, as Python gives a list of lists)
    @test CMAES(weights=[1 1; 1 4]).weights == CMAES(weights=[[1, 1], [1, 4]]).weights ==
          [[1.0, 1.0], [1.0, 4.0]]
    for r in res.runs
      @test r.values[2] ≈ (r.weights == 1 ? 1 : 1/4)*r.values[1] rtol=1e-8
      @test r.x ≈ (r.weights == 1 ? [1/2, 1/2] : [1/3, 2/3]) atol=1e-4
      @test r.distance < 1e-4
    end
    @test res.x == res.runs[argmin([r.best for r in res.runs[1:2]])].x
    fr = pareto_front(res)
    F = fr.f
    @test !any(all(F[j, :] .<= F[i, :]) && any(F[j, :] .< F[i, :])
               for i in axes(F, 1), j in axes(F, 1))
    @test fr.x == [res.archive.x[i, :] for i in fr.index]
      # A candidate that cannot be computed ranks last and does not end the optimization
    fail = lazy(() -> x2[1] > 1 ? error("no solution") : sum(abs2, x2 .- 1.5))
    res = optimize!(vary=ks2, minimize=fail, solver=CMAES(rng=Xoshiro(5)), maxiter=100)
    @test any(isinf, res.archive.f)
    @test res.x[1] ≈ 1 atol=1e-4
      # (and a target that is NaN is not met)
    res = optimize!(vary=ks2, targets=[lazy(() -> x2[1] > 1 ? NaN : 0.0) <= 0],
                    minimize=lazy(() -> sum(abs2, x2 .- 1.5)), solver=CMAES(rng=Xoshiro(5)),
                    maxiter=100)
    @test res.converged
    @test res.x[1] ≈ 1 atol=1e-4
      # The minimum outside the bounds: the best on the bound, and the mean stays there
    res = optimize!(vary=ks2, minimize=lazy(() -> (x2[1] - 3)^2 + x2[2]^2),
                    solver=CMAES(rng=Xoshiro(6)), maxiter=200)
    @test res.x[1] == 2 && abs(res.x[2]) < 1e-6
    @test abs(res.state.runs[1].m[1] - 1) < 1e-6
      # Targets alone: done when they are met; the archive options; the callback after each
      # generation
    res = optimize!(vary=ks2, targets=[f1 <= 0.01], solver=CMAES(rng=Xoshiro(8), archive=:none))
    @test res.converged && res.status == "all targets met" && res.values[1] <= 0.01 + 1e-8
    @test size(res.archive.x, 1) == 0
    seen = Int[]
    res = optimize!(vary=ks2, targets=[f1 <= 0.5], minimize=f2, maxiter=5,
                    solver=CMAES(rng=Xoshiro(7), archive=:feasible),
                    callback=r -> push!(seen, r.iterations))
    @test seen == 1:5 && all(<=(0), res.archive.g) && size(res.archive.x, 1) > 0
      # The default generator: another start each time, reproducible with Random.seed!
    Random.seed!(1)
    ra = optimize!(vary=ks2, minimize=f1, solver=CMAES(), maxiter=3)
    rb = optimize!(vary=ks2, minimize=f1, solver=CMAES(), maxiter=3)
    Random.seed!(1)
    rc = optimize!(vary=ks2, minimize=f1, solver=CMAES(), maxiter=3)
    @test ra.archive.x != rb.archive.x && ra.archive.x == rc.archive.x
      # Restarts: on the Rastrigin function (many local minima) a run without them ends in a
      # local minimum, with IPOP (a new random mean and twice the candidates each time it has
      # converged or stagnates) it finds the global one
    rastrigin(x) = 10*length(x) + sum(xi^2 - 10*cos(2pi*xi) for xi in x)
    x8 = zeros(8)
    ks8 = [Knob(() -> x8[i], v -> (x8[i] = v); lower=-5.12, upper=5.12) for i in 1:8]
    fr8 = lazy(() -> rastrigin(x8))
    res = optimize!(vary=ks8, minimize=fr8, solver=CMAES(rng=Xoshiro(2), restarts=:none),
                    maxiter=2000)
    @test res.runs[1].best > 1 && res.runs[1].restarts == 0
    res = optimize!(vary=ks8, minimize=fr8, solver=CMAES(rng=Xoshiro(2)), maxiter=2000)
    @test res.runs[1].best < 1e-10 && res.runs[1].restarts > 0
    @test res.runs[1].lambda == 10*2^res.runs[1].restarts
      # (continued across restarts, bitwise)
    s4 = CMAES(rng=Xoshiro(3), repeats=2)
    r400 = optimize!(vary=ks8[1:4], minimize=lazy(() -> rastrigin(x8[1:4])), solver=s4,
                     maxiter=400)
    r200 = optimize!(vary=ks8[1:4], minimize=lazy(() -> rastrigin(x8[1:4])), solver=s4,
                     maxiter=200)
    r200b = optimize!(r200)
    @test all(r -> r.restarts > 0, r400.runs) && any(r -> r.restarts == 0, r200.runs)
    @test isequal(r200b.archive, r400.archive) && isequal(r200b.runs, r400.runs)
      # The state of a result (e.g. saved to a file) continues the same way with the problem
      # built again; a state of another problem or solver is an error
    ks4 = [Knob(() -> x8[i], v -> (x8[i] = v); lower=-5.12, upper=5.12) for i in 1:4]
    r200c = optimize!(vary=ks4, minimize=lazy(() -> rastrigin(x8[1:4])), solver=s4,
                      maxiter=200, state=deepcopy(r200.state))
    @test isequal(r200c.archive, r400.archive) && isequal(r200c.runs, r400.runs)
    @test_throws "another problem" optimize!(vary=ks4[1:3], minimize=lazy(() -> x8[1]),
                                             solver=s4, state=r200.state)
    @test_throws "another problem" optimize!(vary=ks4,
                                             minimize=[lazy(() -> x8[1]), lazy(() -> x8[2])],
                                             solver=s4, state=r200.state)
    @test_throws "only supported" optimize!(vary=ks4, targets=[lazy(() -> x8[1]) == 0],
                                            state=r200.state)
      # The rule: stagnation of the best and the median values over 120 + 30n/λ generations;
      # converged; a degenerate covariance matrix
    r = SciBmad._CMARun(zeros(4), 0.3, 8, (false, 0.0))
    wmin = 120 + 15
    flat = [(false, 1.0) for _ in 1:wmin]
    better = [(false, 1.0 - k*1e-3) for k in 1:wmin]
    feasible_later = [[(true, 0.5) for _ in 1:70]; [(false, 9.0) for _ in 1:wmin-70]]
    @test SciBmad._cma_stop(r, flat, flat, 0.3) == "stagnation"
    @test isnothing(SciBmad._cma_stop(r, flat[1:end-1], flat[1:end-1], 0.3))
    @test isnothing(SciBmad._cma_stop(r, better, flat, 0.3))
    @test isnothing(SciBmad._cma_stop(r, flat, better, 0.3))
    @test isnothing(SciBmad._cma_stop(r, feasible_later, feasible_later, 0.3))
    r.sigma = 1e-14
    @test SciBmad._cma_stop(r, flat[1:3], flat[1:3], 0.3) == "converged"
    r.sigma = 0.3
    r.C[4, 4] = 1e-15
    @test SciBmad._cma_stop(r, flat[1:3], flat[1:3], 0.3) == "degenerate covariance matrix"
      # Linear targets are met by every candidate computed (moved to the closest point where they
      # are): found with exact derivatives (the knobs hold Taylor series then, so the values are in
      # a Vector{Any}); not a nonlinear one, nor one that depends on a periodic knob
    y = Any[0.2, 0.3, 0.0] # (where no target has a zero gradient)
    ky = [Knob(() -> y[1], v -> (y[1] = v); lower=0, upper=1),
          Knob(() -> y[2], v -> (y[2] = v); lower=0, upper=1),
          Knob(() -> y[3], v -> (y[3] = v); lower=-0.5, upper=0.5, periodic=true)]
    fy = lazy(() -> (y[1] - 1)^2 + (y[2] - 1)^2 + sin(pi*y[3])^2)
    prob = SciBmad.OptimizeProblem(vary=ky, targets=[lazy(() -> y[1] + y[2]) <= 1,
                                   lazy(() -> y[1]^2 + y[2]^2) <= 0.8,
                                   lazy(() -> y[1] + y[3]) <= 0.9], minimize=fy)
    lin = SciBmad._cma_linear(prob)
    @test lin.targets == [1] && lin.A == [1.0 1.0 0.0] && lin.s == [0.0] && lin.hi == [1.0]
    res = optimize!(prob; solver=CMAES(rng=Xoshiro(1)), maxiter=200)
    @test all(<=(0), res.archive.g[:, 1]) && any(>(0), res.archive.g[:, 2])
    @test res.x ≈ [0.5, 0.5, 0] atol=1e-4
    res = optimize!(prob; solver=CMAES(rng=Xoshiro(1), repair=false), maxiter=200)
    @test any(>(0), res.archive.g[:, 1])
    @test res.converged # (but not as close: an ordinary constraint)
    @test res.x ≈ [0.5, 0.5, 0] atol=1e-2
      # A sextupole that follows two context variables (as the arc sextupoles of the ESR follow
      # its families): the bound on its strength is linear, its square is not
    sbl = Beamline([Sextupole(Kn2=DefExpr(c -> c.a + 2*c.b), L=0.2), Drift(L=1.0)];
                   species_ref=Species("electron"), pc_ref=1e9)
    sbl.context.a = 1.0
    sbl.context.b = 0.0
    sx = sbl.line[1]
    prob = SciBmad.OptimizeProblem(vary=[@knob(sbl.context.a, lower=-5, upper=5),
                                         @knob(sbl.context.b, lower=-5, upper=5)],
                                   targets=[lazy(() -> sx.Kn2) <= 3, lazy(() -> sx.Kn2)^2 <= 4],
                                   minimize=-lazy(() -> sbl.context.a + sbl.context.b))
    lin = SciBmad._cma_linear(prob)
    @test lin.targets == [1] && lin.A == [10.0 20.0] && lin.s == [-15.0]
    @test sbl.context.a == 1 && sbl.context.b == 0
    res = optimize!(prob; solver=CMAES(rng=Xoshiro(2)), maxiter=150)
    @test all(<=(0), res.archive.g[:, 1])
    @test any(==(res.x), eachrow(res.archive.x)) # (the point computed, moved to the targets)
    @test res.x ≈ [5, -1.5] atol=1e-4 # (where a + 2b = 2)
      # Dykstra's projections: x can repeat while the corrections still change (from (-1, 2) it
      # did after one pass, at a violation of 0.4)
    v = SciBmad._cma_repair([-1.0, 2.0], [false, false], lin)
    @test v ≈ [0, 0.9] atol=1e-14
      # The rule for the next fidelity level: the best flat within the ftol of its objective over
      # W generations, and the median candidate feasible (in the ESR's optimization, a run's best
      # stayed flat for 30 generations while 0 or 1 of its 48 candidates were feasible: moving up
      # then made it infeasible again)
    W = 5
    flatb = [[(false, -0.5)]; [(false, -0.495) for _ in 1:W]]
    @test SciBmad._cma_moveup(flatb, fill((false, 0.0), W + 1), fill(0.01, W + 1), W)
    @test !SciBmad._cma_moveup(flatb, fill((true, 0.01), W + 1), fill(0.01, W + 1), W)
    @test !SciBmad._cma_moveup(flatb[2:end], fill((false, 0.0), W), fill(0.01, W), W)
    impr = [[(false, -0.48)]; [(false, -0.5) for _ in 1:W]]
    @test SciBmad._cma_moveup(impr, fill((false, 0.0), W + 1), fill(0.03, W + 1), W)
    @test !SciBmad._cma_moveup(impr, fill((false, 0.0), W + 1), fill(0.01, W + 1), W)
    @test isnan(SciBmad._rankcor([(false, 1.0), (false, 1.0)], [(false, 1.0), (false, 2.0)]))
    @test SciBmad._rankcor([(false, 1.0), (true, 0.1), (false, 2.0)],
                           [(false, 3.0), (true, 9.0), (false, 5.0)]) ≈ 1
      # The candidates whose values at both levels are compared at a move up: earlier best
      # candidates that meet the targets, each value once, at most 16 spread over their range,
      # none if their values span less than 4 ftol (at the move up the candidates of the
      # generation differ by about the resolution: their ranks are noise. Two cases of the
      # two-cell beamline below, 50 -> 200 turns and 20 -> 50 turns, gave -0.62 and -0.47 from
      # them, 0.94 and 0.96 from this sample; 2 -> 50 and 5 -> 50 turns gave 0.60 and 0.63)
    pts = [([Float64(i)], (i > 30, -i/100)) for i in 1:40]
    smp = SciBmad._cma_switch_sample(pts, 0.01)
    @test length(smp) == 16 && all(p -> !p[2][1], smp) && issorted(smp; by=p -> p[2])
    @test first(smp)[2] == (false, -0.3) && last(smp)[2] == (false, -0.01)
    @test isempty(SciBmad._cma_switch_sample(pts, 0.1)) # (they span 0.29)
    @test isempty(SciBmad._cma_switch_sample(pts[1:2], 0.0))
    @test length(SciBmad._cma_switch_sample([pts[1:5]; pts[1:5]], 0.0)) == 5
      # Errors
    @test_throws "finite bounds" optimize!(vary=[Knob(() -> x2[1], v -> (x2[1] = v))],
                                           minimize=f1, solver=CMAES())
    @test_throws "one entry for each" optimize!(vary=ks2, minimize=f1, solver=CMAES(weights=[1, 2]))
    @test_throws "only supported" optimize!(vary=ks2, minimize=abs2(f1), callback=identity)
  end

  @testset "CMAES on a dynamic aperture" begin
      # Two cells of the ring of optimize-dynamic-aperture.md, each sextupole its own knob. The
      # chromaticities must be at least 0.5 and the area at δ = 2% at least 0.1; the start meets
      # the first but has small areas. Both runs meet all targets; the result is checked with
      # dynamic_aperture and twiss of the lattice left at it. The runs agree in their best value
      # (within 3 grid steps), not in the knobs: the chromaticities depend only on ksd1 + ksd2
      # (and ksf1 + ksf2), and along ksd1 + ksd2 = -13 the area at δ = 2% changes by about as
      # much as the noise of this coarse grid (0.20-0.26, not monotonic), so the runs end at
      # different ksd1 - ksd2. (Checked for 12 seeds. Without the constraints in the ranking,
      # dq1 = -0.61; with the sum of the objectives instead of their maximum, the best values
      # are -0.58 instead of -0.22)
    @elements begin
      qf = Quadrupole(Kn1=1.2, L=0.4)
      d = Drift(L=0.3)
      b = SBend(L=1.5, angle=pi/16)
      qd = Quadrupole(Kn1=-1.2, L=0.4)
      sf1 = Sextupole(Kn2=DefExpr(c -> c.ksf1), L=0.2)
      sd1 = Sextupole(Kn2=DefExpr(c -> c.ksd1), L=0.2)
      sf2 = Sextupole(Kn2=DefExpr(c -> c.ksf2), L=0.2)
      sd2 = Sextupole(Kn2=DefExpr(c -> c.ksd2), L=0.2)
    end
    cells = Beamline([qf, sf1, d, b, d, qd, sd1, d, b, d, qf, sf2, d, b, d, qd, sd2, d, b, d];
                     species_ref=Species("electron"), pc_ref=3e9)
    ctx = cells.context
    ctx.ksf1, ctx.ksd1, ctx.ksf2, ctx.ksd2 = 9.0, -15.0, 0.0, 0.0
    kw = (; n_turns=50, emit_1=1e-6, emit_2=1e-7, n_r=11, n_theta=5, max_sig_x=80,
          max_sig_y=500, deltas=[0.0, 0.01, 0.02], min_area=0.1)
    d0 = dynamic_aperture(cells; kw..., verbose=false)
    tw = lz_twiss(cells)
    da = lz_dynamic_aperture(cells; kw...)
    vary = [@knob(ctx.ksf1, lower=-12, upper=12), @knob(ctx.ksd1, lower=-18, upper=18),
            @knob(ctx.ksf2, lower=-12, upper=12), @knob(ctx.ksd2, lower=-18, upper=18)]
    res = optimize!(; vary, targets=[tw.dq1 >= 0.5, tw.dq2 >= 0.5, da.reach >= 0.02],
                    minimize=[-da.area[1], -da.area[end]],
                    solver=CMAES(rng=Xoshiro(1), repeats=2), maxiter=60)
    @test d0.reach < 0.02
    @test res.converged && all(r -> r.feasible, res.runs)
    @test [ctx.ksf1, ctx.ksd1, ctx.ksf2, ctx.ksd2] == res.x
    d1 = dynamic_aperture(cells; kw..., verbose=false)
    t1 = twiss(cells; chrom=1)
    @test [t1.dq1, t1.dq2, d1.reach, -d1.area[1], -d1.area[end]] ≈ res.values
    @test t1.dq1 >= 0.5 && t1.dq2 >= 0.5 && d1.reach >= 0.02
    @test d1.area[1] > 1.5*d0.area[1] && d1.area[end] > 5*d0.area[end]
    r1, r2 = res.runs
    @test min(r1.best, r2.best) == max(-d1.area[1], -d1.area[end])
    @test abs(r1.best - r2.best) <= 3*da.resolution
      # (the distance of the knobs scaled to [0, 1], RMS, from those of the best run)
    @test sqrt(sum(abs2, (r1.x - r2.x)./[24, 36, 24, 36])/4) ≈ max(r1.distance, r2.distance)
    @test min(r1.distance, r2.distance) == 0
  end
end
