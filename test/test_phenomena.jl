# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Solitons, shoaling, pistons and reference evolution" begin
    @testset "Transmission and trapping ($T)" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        kdv = KdVModel{T}(6o,o,z)
        sgn = SerreGreenNaghdiModel{T}(o,z)
        jump = soliton_dsw_interaction(kdv,o/2,o,z)
        @test jump isa SolitonInteractionResult{T}
        @test jump.transmitted && jump.a_out == 5o/2 && jump.invariant_in == 5o/4
        @test jump.threshold_amplitude == z
        for a in (o,2o)
            trapped = soliton_dsw_interaction(kdv,a,z,o)
            @test !trapped.transmitted && iszero(trapped.a_out)
            @test trapped.threshold_amplitude == 2o
        end
        custom = soliton_dsw_interaction(KdVModel{T}(3o,2o,o),o,o,z)
        @test custom.a_out == 2o && custom.invariant_in == 2o
        @test sgn_soliton_invariant(o,z) == o
        @test sgn_soliton_invariant(o,z;branch=:head_on) == z
        @test sgn_soliton_invariant(o,o;branch=:head_on) == o
        @test sgn_soliton_invariant(o,o/5) ≈ T(1.0989152222844496) atol=max(8eps(T),T(1e-15))
        @test sgn_soliton_invariant(o,o/5;branch=:head_on) ≈ T(0.3125749746431186) atol=max(8eps(T),T(1e-15))

        for interaction in (:overtaking,:head_on), method in (:exact_modulation,:el_fitting)
            q = (h,a) -> sgn_soliton_invariant(h,a;branch=interaction,method=method)
            cross = (a,l,r) -> soliton_dsw_interaction(sgn,a,l,r;interaction=interaction,method=method)
            s = cross(o/5,o,4o/5)
            @test s isa SolitonInteractionResult{T}
            @test s.transmitted && s.a_out > 0 && s.threshold_amplitude == 0
            @test s.invariant_in ≈ q(o,o/5) rtol=32eps(T)
            @test q(4o/5,s.a_out) ≈ s.invariant_in rtol=128eps(T)
            @test cross(s.a_out,4o/5,o).a_out ≈ o/5 atol=256eps(T)
            @test cross(o/5,o,o).a_out == o/5
            up = cross(o/5,o,3o/2)
            if interaction == :overtaking
                @test !up.transmitted
                @test q(o,up.threshold_amplitude) ≈ 3o/2 rtol=128eps(T)
                @test !cross(up.threshold_amplitude,o,3o/2).transmitted
                @test cross(up.threshold_amplitude+o/20,o,3o/2).transmitted
            else
                @test up.transmitted && iszero(up.threshold_amplitude)
                @test up.method == :exact_modulation
                # The logarithmic residue 4/3 gives Q₋(h,8a)/Q₋(h,a) → 4.
                p = sqrt(eps(T))/64
                @test q(o,8p)/q(o,p) ≈ 4o rtol=4sqrt(eps(T))
            end
        end
        @test_throws ArgumentError sgn_soliton_invariant(z,o)
        @test_throws ArgumentError sgn_soliton_invariant(o,-o)
        @test_throws ArgumentError sgn_soliton_invariant(o,o;branch=:unknown)
        @test_throws ArgumentError sgn_soliton_invariant(o,o;method=:unknown)
        @test_throws DomainError sgn_soliton_invariant(o,16o;method=:el_fitting)
        @test_throws ArgumentError soliton_dsw_interaction(kdv,z,o,o)
        @test_throws ArgumentError soliton_dsw_interaction(sgn,o,o,z)
        @test_throws ArgumentError soliton_dsw_interaction(SerreGreenNaghdiModel{T}(o,o/15),o,o,o)
    end

    @testset "Congy et al. equations (5.10), (5.19) and corrected (5.20)" begin
        setprecision(BigFloat,256) do
            h = one(BigFloat)
            p = big"1e-14"
            exact = sgn_soliton_invariant(h,p)
            fit = sgn_soliton_invariant(h,p;method=:el_fitting)
            common = 1+p/2-p^2/48
            @test (exact-common)/p^3 ≈ -61h/1440 atol=big"1e-14"
            @test (fit-common)/p^3 ≈ 37h/864 atol=big"1e-14"
            @test (exact-fit)/p^3 ≈ -23h/270 atol=big"1e-14"
            # Independent direct expression for the unregularized integrand.
            for e in (-1,1), z in (h/3, h, 2h)
                r, w = sqrt(1+z^2), asinh(z)
                g = (3r^3*(z*r-w) - e*r^2*((3z+2z^3)/r-3w))/(2z*(2z*r-w))
                df = DispersiveHydrodynamics._ph_regular_derivative(z,e < 0)
                @test df + (e < 0 ? 4/(3z) : zero(h)) ≈ (r-e)/g rtol=256eps(BigFloat)
            end
        end
    end

    @testset "Variable depth ($T)" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        x = T[z,o/4,o/2,o]
        a = o/10
        flat = shoaling_undular_bore(a, t -> o, x; x0=x[2])
        @test flat isa ShoalingBoreResult{T}
        @test !flat.fission_onset
        @test flat.T_coord ≈ (x .- x[2])./6
        @test flat.leading_shift ≈ a.*(x .- x[2])
        @test flat.leading_amplitude == fill(2a,4)
        @test flat.background_amplitude == fill(a,4)
        slope = shoaling_undular_bore(a,t -> 1-t/2,x)
        @test slope.fission_onset
        for i in eachindex(x)
            d = 1-x[i]/2
            @test slope.beta[i] ≈ d^(9o/4)
            @test slope.T_coord[i] ≈ 4*(d^(-3o/4)-1)/9 atol=256eps(T)
            @test slope.leading_shift[i] ≈ 4a*(d^(-3o/2)-1)/3 atol=256eps(T)
            @test slope.leading_amplitude[i] ≈ 2a/d
            @test slope.background_amplitude[i] ≈ a/d^(o/4)
        end
        @test_throws ArgumentError shoaling_undular_bore(a,t -> t,x)
        @test_throws ArgumentError shoaling_undular_bore(a,t -> abs(t-o/2)-o/4,T[z,o])
        @test_throws ArgumentError shoaling_undular_bore(a,t -> o,reverse(x))
        @test_throws ArgumentError shoaling_undular_bore(a,t -> o,T[])
    end

    @testset "Piston forcing ($T)" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        sgn = SerreGreenNaghdiModel{T}(o,z)
        modified = SerreGreenNaghdiModel{T}(o,o/15)
        nls = DefocusingNLSModel{T}(o/2,o)
        kdv = KdVModel{T}(6o,o,z)
        for model in (sgn,modified,nls,kdv)
            rest = dispersive_piston(model,z)
            @test rest isa DispersivePistonResult{T}
            @test rest.wave_type == :constant && rest.s_minus == rest.s_plus
            fan = dispersive_piston(model,-o/4)
            @test fan.wave_type == :rarefaction && isnothing(fan.fit)
            @test fan.piston_depth < o && fan.s_minus < fan.s_plus
            bore = dispersive_piston(model,o/5)
            @test bore.wave_type == :dsw && bore.fit.admissibility.admissible
            @test bore.s_minus < bore.s_plus
        end
        u = 2*(sqrt(6o/5)-1)
        p = dispersive_piston(sgn,u)
        tol = max(T(2e-11),64eps(T))
        @test p.piston_depth ≈ 6o/5
        @test p.s_minus ≈ T(0.7981393845226418) atol=tol
        @test p.s_plus ≈ T(1.1841598701288834) atol=tol
        @test p.a_leading ≈ T(0.4022345980236541) atol=tol
        @test p.fit.k_harmonic ≈ T(1.0019662321) atol=max(tol,T(1e-10))
        f = dispersive_piston(modified,u)
        @test f.s_minus ≈ T(0.8319762612569) atol=tol
        @test f.s_plus ≈ T(1.1858253411561) atol=tol
        @test f.s_plus ≈ sqrt(1+f.a_leading) atol=tol
        scaled = dispersive_piston(sgn,2u,2o;gravity=2o)
        @test scaled.s_minus ≈ 2p.s_minus
        @test scaled.s_plus ≈ 2p.s_plus
        @test scaled.fit.kappa_solitary ≈ p.fit.kappa_solitary/2
        @test !dispersive_piston(sgn,2*(sqrt(3o/2)-1)).fit.admissibility.admissible
        formal = dispersive_piston(modified,2*(sqrt(2o)-1))
        @test formal.fit.admissibility.first_failure == :peaked_crest
        @test isnan(formal.a_leading)
        unchecked = dispersive_piston(sgn,u,1;config=ElFittingConfig(check_admissibility=false))
        @test unchecked isa DispersivePistonResult{T}
        @test unchecked.fit.admissibility.first_failure == :unchecked
        @test dispersive_piston(sgn,-3o).piston_depth == z
        d = dispersive_piston(nls,o/2)
        @test d.s_minus ≈ 5o/4 && d.s_plus ≈ 7o/3 && d.a_leading ≈ o
        @test !dispersive_piston(nls,2o).fit.admissibility.admissible
        s = dispersive_piston(kdv,o,z)
        @test (s.s_minus,s.s_plus,s.a_leading) == (-6o,4o,2o)
        @test_throws ArgumentError dispersive_piston(sgn,o,z)
        @test_throws ArgumentError dispersive_piston(nls,T(Inf))
    end

    @testset "Apparent edges in a single window" begin
        x = collect(-10.0:0.125:10.0)
        y = [t < -5 ? 1.0 : t < 3 ? 1 + 0.25sin(π*t) : t < 6 ? 2sech(3(t-4))^2 : 0.0 for t in x]
        e = measure_dsw_edges(x,y,1.0,0.0,2.0)
        @test -2.5 < e.s_minus < -2.4
        @test 2.3 < e.s_plus < 2.6
        @test e.k_edge ≈ π
        @test e.a_peak ≈ 2
        r = measure_dsw_edges(x,-reverse(y),0.0,-1.0,2.0)
        @test r.s_plus ≈ -e.s_minus && r.s_minus ≈ -e.s_plus
        @test r.a_peak ≈ e.a_peak
        @test isnan(measure_dsw_edges(x,y,1,1,2).k_edge)
        @test_throws DimensionMismatch measure_dsw_edges(x,y[1:end-1],1,0,1)
        @test_throws ArgumentError measure_dsw_edges(x,y,1,0,-1)
        @test_throws ArgumentError measure_dsw_edges(x,y,1,0,1;threshold=0)
    end

    @testset "Fourier step initial value problems ($T)" for T in (Float32,Float64)
        z, o = zero(T), one(T)
        N = 96
        cfg = PDESimulationConfig(N=N,L=48o,t_end=o/8,dt=o/100,transition_width=o,n_snapshots=4)
        sgn = SerreGreenNaghdiModel{T}(o,z)
        nls = DefocusingNLSModel{T}(o/2,o)
        for model in (KdVModel{T}(6o,o,z), BBMModel{T}(o,o,o), GardnerModel{T}(o,z),
                      ModifiedKdVModel{T}(-o,o), BenjaminOnoModel{T}(2o,o),
                      WhithamModel{T}(2o,o,o/10,o,o), KawaharaModel{T}(o,o,o),
                      nls, sgn, SerreGreenNaghdiModel{T}(o,o/15))
            s = simulate_dispersive_step(model,11o/10,o;config=cfg)
            @test s isa PDESimulationResult{T}
            @test length(s.x) == N && s.step_position == 12o
            @test length(s.times) == length(s.profiles) == 4
            @test s.times[1] == z && s.times[end] == cfg.t_end
            @test all(u -> length(u) == N && all(isfinite,u), s.profiles)
            @test maximum(abs, last(s.profiles)-first(s.profiles)) > 10eps(T)
            @test maximum(abs(sum(y)-sum(s.profiles[1])) for y in s.profiles) < 128N*eps(T)
            if model isa AbstractEulerianDispersiveModel
                @test length(s.secondary) == length(s.times)
                @test maximum(abs, s.secondary[1]) < 128eps(T)
                @test maximum(abs, s.secondary[end]) > 100eps(T)
            else
                @test isempty(s.secondary)
            end
        end
        for model in (sgn,nls)
            r = simulate_dispersive_step(model,(o,o/4),(o,o/4);config=cfg)
            @test maximum(abs, r.profiles[end] .- o) < 128eps(T)
            @test maximum(abs, r.secondary[end] .- o/4) < 128eps(T)
            @test r.measured_a_peak == z
        end
        q = simulate_dispersive_step(sgn,(o,o/8),(o,z);config=cfg)
        @test maximum(abs, q.secondary[1] .- (@. (tanh(q.x+12)-tanh(q.x-12))/16)) < 256eps(T)
        @test_throws ArgumentError simulate_dispersive_step(sgn,z,o;config=cfg)
        @test_throws ArgumentError simulate_dispersive_step(nls,-o,o;config=cfg)
        @test_throws ArgumentError simulate_dispersive_step(KdVModel(),T(NaN),o;config=cfg)
    end

    @testset "PDE edge estimates against independent limiting speeds" begin
        # Each run isolates the downward step in the right half of the box.
        # Finite-time threshold errors scale with fan width. The smoother
        # initial BBM and Kawahara steps suppress short transient wave packets.
        for (model, left, right, N, box, t, dt, width, limits, kh) in (
            (KdVModel(),1.0,0.0,2048,512.,16.,0.005,1.5,(-6.,4.,2.),2.),
            (BBMModel(),0.5,0.0,2048,1500.,240.,0.1,5.0,
                (0.63138255134,1.32635838295,0.97907514885),0.54274412955),
            (KawaharaModel(),0.0,-0.06,3072,3584.,6000.,1.5,16.,
                (-0.11570880525,-0.01974975538,0.122),0.20354458))
            cfg = PDESimulationConfig(N=N,L=box,t_end=t,dt=dt,transition_width=width,n_snapshots=3)
            a = simulate_dispersive_step(model,left,right;config=cfg)
            sm, sp, height = limits
            @test abs(a.measured_s_minus-sm) < 0.05*(sp-sm)
            @test abs(a.measured_s_plus-sp) < 0.05*(sp-sm)
            @test a.measured_a_peak ≈ height rtol=0.05
            window = (N÷2+1):N
            e = measure_dsw_edges(a.x[window],a.profiles[end][window],left,right,t;x0=box/4)
            @test e.k_edge ≈ kh rtol=0.05
            @test abs(sum(a.profiles[end]-a.profiles[1])) < 1e-10
        end
    end
end
