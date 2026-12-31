# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Averaged action and modulation" begin
    @testset "Stokes stability, $T" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        ref = T(big"1.36278275672642006497578755335883587933782907302177076098997459810008926832311780651676138502655")
        critical = finite_depth_bf_threshold(T)
        @test critical isa T
        @test abs(critical-ref) <= 8eps(T)
        @test capillary_gravity_stability(critical,z).near_resonance == :zero_nonlinearity
        @test whitham_gravity_modulation(o).X < 0 < whitham_gravity_modulation(2o).X
        @test !whitham_gravity_modulation(o).unstable
        @test whitham_gravity_modulation(2o).unstable
        @test lighthill_criterion(-2o,o/2) == (product = -o, unstable = true, regime = :unstable)
        @test lighthill_criterion(-2o,-o).regime === :stable
        @test lighthill_criterion(z,-o).regime === :marginal

        for x in T[1//20,1//2,1,2,7,100]
            g, h = 5o/2, 3o
            w = whitham_gravity_modulation(x; gravity = g, depth = h)
            p = capillary_gravity_stability(x,z; gravity = g, depth = h)
            @test p isa GravityCapillaryStabilityPoint{T}
            @test w.omega0 ≈ sqrt(g*x/h*tanh(x))
            @test w.omega0 ≈ p.omega0
            @test w.c_g ≈ p.group_speed
            @test w.c_p ≈ p.phase_speed
            @test w.omega0_pp ≈ p.omega0_pp
            @test isapprox(w.omega2,p.omega2; rtol = 256eps(T))
            @test w.unstable == p.unstable == (x > critical)
            @test p.near_resonance == :none
        end
        # Vary the dimensional wavenumber while taking a deep-water limit.
        deep = whitham_gravity_modulation(10^5*o; gravity = 4o, depth = 25000o)
        @test abs(deep.omega2 - 32o) < o/500
        @test deep.omega0_pp ≈ -o/16
        for n in (2,3,5,8)
            @test wilton_resonance_bond(z; harmonic = n) == z
            tiny = sqrt(eps(T))/10
            @test isapprox(wilton_resonance_bond(tiny; harmonic = n)/tiny^2, o/3; rtol = 32eps(T))
            x = 7o/5
            zn = wilton_resonance_bond(x; harmonic = n)
            @test n*(1+zn)*tanh(x) ≈ (1+n^2*zn)*tanh(n*x)
            p = capillary_gravity_stability(x,zn)
            @test p.near_resonance == (n == 2 ? :wilton_2 : :wilton_higher)
            @test isnan(p.omega2) && !p.unstable
            @test p.bond ≈ zn/x^2
        end
        @test capillary_gravity_stability(o,wilton_resonance_bond(o;harmonic=4);
                                          check_harmonics=3).near_resonance === :none
        d = djordjevic_redekopp_curves(T[1,2])
        @test d isa DjordjevicRedekoppDiagram{T}
        @test d.gravity_threshold == critical
        @test isnan(d.curve1[2])
        reference = (("0.1572875642292773040335324437872596", "NaN"),
                     ("0.2499908352844131536283990238079492","0.3232358327084130651305216573862368"),
                     ("0.2396825653941107580835163929403584","0.4488198415649042303211835485802322"),
                     ("0.2984797821313382164047709204848683","0.8963353874859856391830250266850229"),
                     ("2.264535543539201952748870591882975","3.741021252683137608525125048776880"))
        tags = (:zero_nonlinearity,:zero_dispersion,:wilton_2,:long_short,:zero_nonlinearity)
        for (j,curve) in enumerate((d.curve1,d.curve2,d.curve3,d.curve4,d.curve5)), i in 1:2
            j == 1 && i == 2 && continue
            x = T(i)
            @test isapprox(curve[i],T(parse(BigFloat,reference[j][i])); rtol = max(64eps(T),T(big"1e-31")))
            p = capillary_gravity_stability(x,curve[i])
            @test p.near_resonance === tags[j]
            @test !p.unstable
            j == 4 && @test p.group_speed ≈ o
        end
        for (x, points, expected) in ((o,T[0,0.2,0.245,0.27,1,3],(false,true,false,true,false,true)),
                                       (2o,T[0,0.4,0.6,2,4],(true,false,true,false,true)))
            for (y,unstable) in zip(points,expected)
                p = capillary_gravity_stability(x,y)
                @test p.near_resonance == :none
                @test p.unstable == unstable
            end
        end
        # Independent second derivative at fixed physical tension, not fixed z.
        x, B = 3o/2, o/7
        f(k) = sqrt(k*(1+B*k^2)*tanh(k))
        dx = eps(T)^(o/4)
        curv = (f(x+dx) + f(x-dx) - 2f(x))/dx^2
        p = capillary_gravity_stability(x,B*x^2)
        @test abs(curv-p.omega0_pp) < 32sqrt(eps(T))
        @test p.bond ≈ B
        @test p.product ≈ p.omega0_pp*p.omega2
        d = djordjevic_redekopp_curves(T[1//100,critical,1000])
        @test isnan(d.curve1[2])
        @test d.curve3[1] < d.curve4[1]
        @test d.curve2[3] ≈ 2/sqrt(T(3))-1
        @test d.curve3[3] ≈ o/2
        @test abs(9d.curve5[3]/4 - 35o/4 - 1000o) < o/20
    end

    @testset "Galerkin waves, $T" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        a = o/20
        models = (KdVModel(),BBMModel(),KawaharaModel(),GardnerModel(),ModifiedKdVModel(),
                  DefocusingNLSModel(),SerreGreenNaghdiModel(),FullEulerWaterModel())
        speeds = T[-1,1//2,0,-1,-1,sqrt(5o)/2,sqrt(3o)/2,sqrt(tanh(o))]
        for (model,speed) in zip(models,speeds)
            w = solve_periodic_wave(model,o,a; modes=6)
            @test w isa PeriodicWaveBranch{T}
            @test w.converged && w.residual <= 128eps(T)
            @test w.k == o && w.amplitude == a
            @test length(w.cosine_coeffs) == 6 && w.cosine_coeffs[1] == a
            @test abs(w.omega-speed) < 3a^2
            linear = solve_periodic_wave(model,o,z; modes=4)
            @test linear.converged && linear.omega ≈ speed
            @test all(iszero,linear.cosine_coeffs)
        end
        # A cnoidal wave in KdV normalization, independently sampled at its crest.
        m = o/4
        K, E = elliptic_K(m), elliptic_E(m)
        nome = exp(-T(pi)*elliptic_K(1-m)/K)
        b, scale = o/8, (K/T(pi))^2
        w = solve_periodic_wave(KdVModel(),o,4nome/(1-nome^2); modes=12,mean_level=b)
        @test w.converged
        target = 6b+(8-4m-12E/K)*scale
        atol = max(512eps(T),T(big"1e-19"))
        @test abs(w.omega-target) < atol
        for θ in T[0,1,2]
            sn, cn, dn = jacobi_elliptic(K*θ/T(pi),m)
            exact = b + 2scale*(m*cn^2 - E/K - m + 1)
            value = b + sum(w.cosine_coeffs[n]*cos(n*θ) for n in 1:12)
            @test abs(value-exact) < atol
        end
        # Check the modified depth coefficient and the capillary second harmonic.
        m3 = SerreGreenNaghdiModel(gravity = 3o,beta = o/15)
        sgn = solve_periodic_wave(m3,o,z; mean_level = 2o, modes = 4)
        @test sgn.omega^2 ≈ 6o*(1+4o/15)/(1+4*(o/3+o/15))
        τ = o/10
        mwater = FullEulerWaterModel(gravity=o,depth=o,surface_tension=τ,density=o)
        aw = o/200
        w = solve_periodic_wave(mwater,o,aw; modes = 6)
        s = tanh(o)
        expected = (1+τ)*(3-s^2)/(4s*(s^2-τ*(3-s^2)))
        @test w.converged
        @test abs(w.cosine_coeffs[2]/aw^2-expected) < o/100
        @test abs(w.omega-sqrt((1+τ)*s)) < 5aw^2
        tight = solve_periodic_wave(KdVModel(),o,a; modes=6,tol=eps(T)^2)
        @test tight.converged == (tight.residual <= eps(T)^2)
    end

    @testset "Phase averages and stationary response, $T" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        tol = 16sqrt(eps(T))
        L(ω,k,a,b,γ,β) = (ω^2-k^2)*a^2/4 + b*(γ-β^2/2) + k*ω
        density(θ,ω,k,a,b,γ,β) = (ω^2-k^2)*a^2*sin(θ)^2/2 + b*(γ-β^2/2) + k*ω
        for fn in (L,density)
            v = averaged_lagrangian(fn,2o,o,o;mean_level=2o,gamma=o,beta=o/2,quad_nodes=16)
            @test v isa AveragedLagrangianEval{T}
            @test abs(v.L_bar-L(2o,o,o,2o,o,o/2)) <= 16eps(T)
            for (actual,target) in zip((v.action,v.action_flux,v.mean_momentum,v.mean_flux,
                                        v.L_ww,v.L_wk,v.L_kk,v.L_a),T[2,-3//2,2,1,1//2,1,-1//2,3//2])
                @test abs(actual-target) <= tol
            end
        end
        A(ω,k,a) = a^2*(ω-k^2)/2-a^4/4
        a = o/4
        s = whitham_modulation_system(A,T[1,a];z0=o)
        @test s isa WhithamModulationSystem{T}
        @test s.M ≈ T[1 0; 0 a] atol=tol
        @test s.N ≈ T[2 2a; a^2 2a] atol=tol
        @test abs(s.det_M-a) <= tol
        @test !s.with_mean && s.parameters == T[1,a]
        r = classify_modulation_stability(s)
        @test r.is_hyperbolic
        @test real.(r.characteristic_speeds) ≈ T[2-sqrt(2o)*a,2+sqrt(2o)*a] atol=tol

        # Coupling gives b = γ-a²/2, ω = k²+a²/2+γ, P = b and Q = 9β.
        coupled(ω,k,a,b,γ,β) = A(ω,k,a) - b*a^2/2 + γ*b - b^2/2 - 9β^2/2
        p = T[1,a,1//8,1//8]
        s = whitham_modulation_system(coupled,p;with_mean=true,z0=(o,z))
        @test s.with_mean && s.parameters == p
        @test s.M ≈ T[1 0 0 0; 0 a 0 0; 0 0 1 0; 0 -a 0 1] atol=tol
        @test s.N ≈ T[2 a 0 1; a^2 2a 0 0; 0 0 0 1; 0 0 9 0] atol=tol
        @test abs(s.det_M-a) < tol
        @test whitham_modulation_system(coupled,(o,a);z0=(o,)).N ≈ T[2 2a; a^2 2a] atol=tol
        quadratic(ω,k) = 2ω^2 - 3ω*k + k^2
        s = whitham_modulation_system(quadratic,2o,o)
        @test s.parameters == T[1,2]
        @test s.M ≈ T[1 0; -3 4] atol=tol
        @test s.N ≈ T[0 1; -2 3] atol=tol
        @test real.(classify_modulation_stability(s).characteristic_speeds) ≈ T[1//2,1] atol=tol
        fold = detect_modulation_breakdown((ω,k) -> ω*k+k^3/6,z,z)
        @test fold.breakdown_type === :flux_fold_kdv && fold.is_simple
        @test abs(fold.B_kk+o) <= tol && isnan(fold.coalescence_speed)
        @test abs(fold.det_hess+o) <= tol
        double = detect_modulation_breakdown((ω,k) -> (ω-2k)^2/2+(ω+k)^3/6,z,z)
        @test double.breakdown_type === :coalescence_boussinesq
        @test abs(double.coalescence_speed-2o) <= tol
        @test abs(double.cubic_coeff-27o) <= 50tol
        @test detect_modulation_breakdown((ω,k) -> ω^2+k^4,z,z).breakdown_type === :degenerate_coalescence
        @test detect_modulation_breakdown((ω,k) -> ω^2-k^2,z,z).breakdown_type === :hyperbolic
        @test detect_modulation_breakdown((ω,k) -> ω^2+k^2,z,z).breakdown_type === :elliptic
    end

    @testset "Breakdown under rescaling, $T" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        tol = 16sqrt(eps(T))
        for s in (o,ldexp(o,20),ldexp(o,-20))
            for sign in (-1,1)
                L = (w,k) -> (w^2 + sign*k^2)/(2s)
                r = detect_modulation_breakdown(L,z,z)
                expected = sign < 0 ? :hyperbolic : :elliptic
                @test r.breakdown_type == expected && r.is_simple
                @test r.det_hess*s^2 ≈ T(sign) atol=tol
                @test r.L_ww*s ≈ o atol=tol
                @test classify_modulation_stability(whitham_modulation_system(L,z,z)).regime == expected
            end
            # Each row gives the label, simplicity, c, B_kk and the directional cubic.
            for (L,kind,simple,c,Bkk,cubic) in (
                ((w,k) -> w^2/2+k^3/6, :coalescence_boussinesq,false,0,-1,1),
                ((w,k) -> (w-2k)^2/2+k^3/6, :coalescence_boussinesq,false,2,-1,1),
                ((w,k) -> w^2/2+w*k+k^4, :degenerate_fold,true,-1,0,0),
                ((w,k) -> (w-2k)^2/2+(w+k)^4, :degenerate_coalescence,false,2,0,0),
                ((w,k) -> w^2/2+w*k+k^3/6, :flux_fold_kdv,true,-1,-1,1),
                ((w,k) -> (w-2k)^2/2+(w+k)^3/6, :coalescence_boussinesq,false,2,-1,27))
                r = detect_modulation_breakdown((w,k) -> L(w,k)/s,z,z)
                @test r.breakdown_type == kind && r.is_simple == simple
                @test r.coalescence_speed ≈ T(c) atol=tol
                @test r.B_kk*s ≈ T(Bkk) atol=tol
                @test r.cubic_coeff*s ≈ T(cubic) atol=tol
            end
        end
        flat = detect_modulation_breakdown((w,k) -> k^3,z,z)
        @test flat.breakdown_type == :degenerate_fold && !flat.is_simple
        @test isnan(flat.coalescence_speed) && isnan(flat.cubic_coeff)
        @test flat.B_kk ≈ -6o
    end

    @testset "Characteristic polynomial, $T" for T in (Float32,Float64,Double64,BigFloat)
        o = one(T)
        pencil(N,M = Matrix{T}(I,size(N)...)) =
            classify_modulation_stability(WhithamModulationSystem(M,N,T[],size(N,1)>2,o))
        r = pencil(T[0 1; -6 5])
        @test r isa ModulationStabilityResult{T}
        @test r.characteristic_speeds == Complex{T}[2,3]
        @test r.regime == :hyperbolic && r.is_hyperbolic && !r.is_elliptic
        @test r.discriminant ≈ o && iszero(r.max_growth_rate)
        r = pencil(T[1 -3; 3 1])
        @test r.regime == :elliptic && r.is_elliptic && !r.is_hyperbolic
        @test r.max_growth_rate ≈ 3o && r.discriminant ≈ -36o
        @test pencil(T[0 1; -1 2]).regime === :degenerate
        @test pencil(T[1 0;0 1],T[1 0;0 0]).regime === :singular_pencil
        @test isempty(pencil(zeros(T,2,2),zeros(T,2,2)).characteristic_speeds)
        M = T[1 2 0 0;0 2 2 0;0 0 1 1;0 0 0 1]
        companion = T[0 1 0 0;0 0 1 0;0 0 0 1;-24 50 -35 10]
        r = pencil(M*companion,M)
        @test r.regime === :hyperbolic
        @test r.characteristic_speeds ≈ T[1,2,3,4] atol=256eps(T)
        @test r.discriminant ≈ 144o*2^6 rtol=1024eps(T)
        @test r.max_growth_rate == 0
        mixed = T[0 1 0 0;-4 0 0 0;0 0 1 0;0 0 0 -2]
        r = pencil(mixed)
        @test r.regime === :mixed && !r.is_hyperbolic && !r.is_elliptic
        @test r.max_growth_rate ≈ 2o
        @test r.discriminant < 0
        @test sort(real.(filter(isreal,r.characteristic_speeds))) ≈ T[-2,1]
        r = pencil(T[0 1 0 0;-1 0 0 0;0 0 0 2;0 0 -2 0])
        @test r.regime === :elliptic && r.max_growth_rate ≈ 2o
        @test sort(imag.(r.characteristic_speeds)) ≈ T[-2,-1,1,2]
        @test r.discriminant ≈ T(5184)
        @test pencil(T[0 1 0 0;-1 0 0 0;0 0 0 1;0 0 -1 0]).regime === :degenerate
        r = pencil(T[1 1 0 0;0 1 0 0;0 0 2 2;0 0 0 3])
        @test r.regime === :degenerate && iszero(r.discriminant)
        @test r.characteristic_speeds ≈ T[1,1,2,3]
        @test pencil(companion,zeros(T,4,4)).regime === :singular_pencil
        # A larger pencil with polynomial λ⁵ - λ exercises the trace recurrence.
        large = T[0 1 0 0 0;0 0 1 0 0;0 0 0 1 0;0 0 0 0 1;0 1 0 0 0]
        r = pencil(large)
        @test r.regime === :mixed
        @test r.max_growth_rate ≈ o
        @test sort(real.(r.characteristic_speeds)) ≈ T[-1,0,0,0,1]
    end

    @testset "Scale and reference speed, $T" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        I4 = Matrix{T}(I,4,4)
        # The orthogonal change of basis also exercises the full quartic.
        Q = T[1 1 1 1; 1 -1 1 -1; 1 1 -1 -1; 1 -1 -1 1] ./ 2
        D = diagm(T[1,2,3,4])
        coupled = Q*D*Q'
        function check_speeds(s,start)
            expected = T.(start:start+3)
            M = s*I4
            for V in (diagm(expected),coupled+(T(start)-o)*I)
                sys = WhithamModulationSystem(M,s*V,zeros(T,4),true,det(M))
                r = classify_modulation_stability(sys)
                @test r isa ModulationStabilityResult{T}
                @test r.regime === :hyperbolic && r.is_hyperbolic
                @test iszero(r.max_growth_rate) && all(isreal,r.characteristic_speeds)
                @test r.characteristic_speeds ≈ expected rtol=32eps(T)
            end
        end
        extent = T === Float32 ? 100 : T === BigFloat ? 4096 : 500
        for s in (o,o/10^6,o/10^7,ldexp(o,-20),ldexp(o,15),ldexp(o,-extent),ldexp(o,extent))
            check_speeds(s,1)
        end
        T === Float64 && check_speeds(ldexp(o,-140),1)
        for start in (T === Float32 ? (15,100) : T === Float64 ? (10_000,) : (100_000_000,))
            check_speeds(o,start)
        end
        pencil(N,M=Matrix{T}(I,size(N)...)) =
            classify_modulation_stability(WhithamModulationSystem(M,N,T[],size(N,1)>2,o))
        @test pencil(2I4).regime == :degenerate
        @test pencil(z*I4).regime == :degenerate
        for speeds in (T[1,2,3,4],T[-2,-1,1,2])
            tiny = speeds ./ 10^6
            r = pencil(diagm(tiny))
            @test r.regime == :hyperbolic && iszero(r.max_growth_rate)
            @test r.characteristic_speeds ≈ tiny rtol=32eps(T)
        end
        @test pencil((o/10^6)*I4).regime == :degenerate
        repeated = pencil(diagm(T[1,2,2,3]))
        @test repeated.regime == :degenerate && iszero(repeated.max_growth_rate)
        @test repeated.characteristic_speeds ≈ T[1,2,2,3] rtol=32eps(T)
        # Two adjacent stationary values of this quartic are below roundoff
        # at the mean speed. Counting each as a double root gives five roots.
        exponent = T === Float32 ? 3 : T === Float64 ? 6 : T === Double64 ? 12 : 31
        h = o/T(10)^exponent
        cluster = T[1,1+h,1+2h,2]
        r = pencil(diagm(cluster))
        @test r.regime == :hyperbolic && iszero(r.max_growth_rate)
        @test r.characteristic_speeds ≈ cluster rtol=32eps(T)
        @test pencil(T[2 1; 0 2]).regime == :degenerate
        for δ in (o/1_000,o/100_000)
            R = T[1 -δ; δ 1]
            Z = zeros(T,2,2)
            r = pencil(R)
            @test r.regime == :elliptic
            @test r.max_growth_rate ≈ δ rtol=32eps(T)
            mixed = [R Z; Z T[2 0; 0 3]]
            order = [1,3,2,4]
            # The last polynomial is (λ² + δ²)(λ - 1)(λ - 2) before rounding.
            d = δ^2
            companion = T[0 1 0 0; 0 0 1 0; 0 0 0 1; -2d 3d -(2+d) 3]
            for N in (mixed,mixed[order,order],companion)
                r = pencil(N)
                @test r.regime == :mixed
                @test r.max_growth_rate ≈ δ rtol=32eps(T)
                @test count(isreal,r.characteristic_speeds) == 2
            end
        end
        # A cubic with real roots and a companion with a conjugate pair.
        @test pencil(T[0 1 0; 0 0 1; 6 -11 6]).characteristic_speeds ≈ T[1,2,3]
        @test pencil(T[0 1 0; 0 0 1; 2 -1 2]).regime == :mixed
        singular = diagm(T[1,1,1,0])
        for N in (I4,singular)
            r = pencil(N,singular)
            @test r.regime == :singular_pencil && isempty(r.characteristic_speeds)
            @test occursin("identically",r.notes) == (N == singular)
        end
    end

    @testset "Nonfinite samples, $T" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        I2 = Matrix{T}(I,2,2)
        for bad in T[NaN, Inf, -Inf]
            @test_throws DomainError averaged_lagrangian((θ,w,k,a,b,g,v) -> bad,o,o,o)
            @test_throws DomainError averaged_lagrangian((w,k,a,b,g,v) -> bad,o,o,o)
            @test_throws DomainError whitham_modulation_system((w,k) -> bad*w^2,o,o)
            @test_throws DomainError whitham_modulation_system((w,k,a) -> bad,(o,o))
            @test_throws DomainError whitham_modulation_system((w,k,a,b,g,v) -> bad,
                                                              (o,o,z,z);with_mean=true)
            @test_throws DomainError detect_modulation_breakdown((w,k) -> bad*w^2,o,o)

            # The central value is finite in all these cases.
            density = (θ,w,k,a,b,g,v) -> iszero(θ) ? w : bad
            average = (w,k,a,b,g,v) -> iszero(v) ? w : bad
            @test_throws DomainError averaged_lagrangian(density,o,o,o)
            @test_throws DomainError averaged_lagrangian(average,o,o,o;is_averaged=true)
            @test_throws DomainError whitham_modulation_system((w,k) -> k == o ? w : bad,o,o)
            @test_throws DomainError whitham_modulation_system((w,k,a) -> a == o ? w : bad,(o,o))
            # Only a third-derivative stencil reaches the invalid region.
            boundary = 3eps(T)^(o/8)
            L = (w,k) -> abs(k) > boundary ? bad : w^2-k^2
            @test_throws DomainError detect_modulation_breakdown(L,z,z)
            broken = T[1 0; 0 bad]
            for (M,N) in ((broken,I2),(I2,broken))
                sys = WhithamModulationSystem(M,N,T[],false,o)
                @test_throws DomainError classify_modulation_stability(sys)
            end
        end
    end

    @testset "Input domains" begin
        # Finite samples can still give a nonfinite difference quotient.
        huge = (w,k) -> iszero(w) ? 0.0 : floatmax(Float64)
        @test_throws DomainError whitham_modulation_system(huge,0.0,0.0)
        @test_throws DomainError detect_modulation_breakdown(huge,0.0,0.0)
        @test_throws DomainError averaged_lagrangian((w,k,a,b,g,v) -> huge(w,k),0.0,0.0,0.0)
        @test_throws DomainError whitham_gravity_modulation(0.0)
        @test_throws DomainError capillary_gravity_stability(1.0,-1.0)
        @test_throws DomainError capillary_gravity_stability(1.0,0.0; depth=0)
        @test_throws DomainError wilton_resonance_bond(1.0; harmonic=1)
        @test_throws DomainError wilton_resonance_bond(-1.0)
        @test_throws ArgumentError djordjevic_redekopp_curves(Float64[])
        @test_throws DomainError solve_periodic_wave(KdVModel(),0.0,0.1)
        @test_throws ArgumentError solve_periodic_wave(KdVModel(),1.0,0.1;modes=0)
        @test_throws DomainError solve_periodic_wave(SerreGreenNaghdiModel(),1.0,2.0)
        @test_throws ArgumentError solve_periodic_wave(ConduitModel(),1.0,0.1)
        @test_throws ArgumentError averaged_lagrangian(identity,1.0,1.0,0.1)
        @test_throws ArgumentError averaged_lagrangian(identity,1.0,1.0,0.1;quad_nodes=0)
        @test_throws DimensionMismatch whitham_modulation_system(identity,[1.0])
        @test_throws SingularException whitham_modulation_system((ω,k,a)->a^2,[1.0,1.0])
        @test_throws DomainError detect_modulation_breakdown((ω,k) -> ω*k,1.0,0.0;tol=-1)
    end
end
