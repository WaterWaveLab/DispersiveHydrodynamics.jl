# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "El fitting and edge diagnostics" begin
    for T in (Float32,Float64,Double64,BigFloat)
        @testset "$T" begin
            o,z = one(T),zero(T)
            atol = max(T(5e-10),256eps(T))
            ode_tol = max(T(1e-9),512eps(T))
            sgn = SerreGreenNaghdiModel{T}(o,z)
            # Reference roots from 70-digit polynomial bisection with
            # independent quadrature of the logarithmic depth equation.
            rows = ((1.2,1.1841598701,0.7981393845,0.4022345980,1.0019662321),
                    (1.5,1.4096576180,0.7410430860,0.9871346001,1.4621741592),
                    (2.0,1.6904492204,0.9212453536,1.8576185666,1.9645482097),
                    (1.430172898144403,1.3618201499,0.7368198840,0.8545541206,1.3756940278),
                    (1.10,1.1267699395,0.8453729775,0.2696104966,0.8414080422),
                    (1.20,1.2410612475,0.7648160369,0.5402330200,1.1356336811),
                    (1.28,1.3243413836,0.7394666135,0.7538801003,1.3053922253),
                    (1.30,1.3441186931,0.7374075445,0.8066550611,1.3428325549),
                    (1.40,1.4372752402,0.7472529057,1.0657601160,1.5110233905))
            for (i,row) in enumerate(rows)
                input,sp,sm,amp,k = T.(row)
                f = i<=4 ? sgn_bore_exact_fit(input,o) : favre_undular_bore(input).fit
                @test f isa EulerianDSWFit{T}
                @test f.s_plus ≈ sp atol=atol
                @test f.s_minus ≈ sm atol=atol
                @test f.a_solitary ≈ amp atol=atol
                @test f.k_harmonic ≈ k atol=atol
                @test el_admissibility_check(f.model,f).admissible == !(i in (2,3,4,9))
                @test f.s_plus ≈ solitary_speed(sgn,f.kappa_solitary,f.state_right) rtol=128eps(T)
                @test f.s_minus ≈ group_speed(sgn,f.k_harmonic,f.state_left) atol=128eps(T)
                x = inv(sqrt(1+(f.state_left[1]*f.k_harmonic)^2/3))
                for (a,d) in ((x,f.state_left[1]),(f.s_plus,inv(f.state_left[1])))
                    @test abs(21log((4-a)/3)+4log((1+a)/2)-5log(a)-10log(d)) < 512eps(T)
                end
            end
            @test el_admissibility_check(sgn,sgn_bore_exact_fit(6o/5,o)).admissible
            @test !sgn_bore_exact_fit(3o/2,o).admissibility.monotonicity_ok
            @test sgn_bore_exact_fit(7o/5,o).admissibility.admissible
            f = favre_undular_bore(32o/25;mode=:piston)
            @test f.depth_ratio ≈ T(1.3819207250) atol=atol
            @test f.fit.s_plus ≈ T(1.3272264192) atol=atol
            @test favre_undular_bore(7o/5).breaking_likely
            @test_throws DomainError favre_undular_bore(o/2)
            @test_throws ArgumentError favre_undular_bore(o;mode=:other)
            for beta in (z,o/15)
                f = sgn_bore_exact_fit(6o/5,o;beta)
                @test f.admissibility.admissible
                @test f.s_minus ≈ group_speed(f.model,f.k_harmonic,f.state_left) atol=atol
                @test f.s_plus ≈ solitary_speed(f.model,f.kappa_solitary,f.state_right) atol=atol
                @test f.a_solitary ≈ f.s_plus^2-1 atol=atol
                g = sgn_bore_exact_fit(o,6o/5;beta,family=:left,uR=-f.state_left[2])
                @test g.orientation === :harmonic_right
                @test g.s_minus ≈ -f.s_plus atol=atol
                @test g.s_plus ≈ -f.s_minus atol=atol
            end
            # Integrate the inverse depth equation independently of the
            # signed forward ODE, including both signs of squared wavenumber.
            acc = max(64eps(T),inv(T(10)^21))
            cfg = ElFittingConfig(rtol=acc,atol=acc/10)
            depth = 6o/5
            high = sgn_bore_exact_fit(depth,o;beta=o/15,config=cfg)
            function inverse_depth(x)
                p = sqrt((1+x/15)/(1+2x/5))
                group = p-x/(3p*(1+2x/5)^2)
                return (1-group)/(x*(4-p))
            end
            for X in ((depth*high.k_harmonic)^2,-high.kappa_solitary^2)
                span = DispersiveHydrodynamics._dh_quad_gl8(inverse_depth,z,X;panels=16)
                @test abs(span-sign(X)*log(depth)) < 16acc
            end
            @test sgn_bore_exact_fit(2o,o;beta=o/15).admissibility.first_failure === :peaked_crest
            @test sgn_bore_exact_fit(o,o).wave_type === :constant
            @test sgn_bore_exact_fit(o,2o).wave_type === :rarefaction
            split = dispersive_riemann_split(sgn,(4o,z),(o,z))
            @test split.state_middle == (9o/4,o)
            @test (split.wave1_type,split.wave2_type) == (:rarefaction,:dsw)
            @test split.separated
            shelf = (7o/5,3o/8)
            constant = dispersive_riemann_split(sgn,shelf,shelf)
            @test constant.state_middle == shelf
            @test constant.wave1_type === constant.wave2_type === :constant
            simple = sgn_bore_exact_fit(7o/5,o;uR=o/8)
            single = dispersive_riemann_split(sgn,simple.state_left,simple.state_right)
            @test single.wave1_type === :constant && single.wave2_type === :dsw
            @test single.state_middle == simple.state_left
            @test dispersive_riemann_split(sgn,(o,z),(o,4o)).has_vacuum
            @test_throws ArgumentError el_dsw_fit(sgn,(2o,z),(o,z))
            @test_throws DomainError sgn_bore_exact_fit(z,o)
            @test_throws ArgumentError sgn_bore_exact_fit(o,o;family=:other)
            @test_throws ArgumentError el_admissibility_check(optimal_m3beta_model(T),split.wave2_fit)
            unchecked = sgn_bore_exact_fit(3o/2,o;config=ElFittingConfig(check_admissibility=false))
            @test unchecked.admissibility.first_failure === :unchecked
            @test !el_admissibility_check(unchecked.model,unchecked).admissible

            bbm = BBMModel{T}(z,o,o)
            for ratio in (o/2,o/4,exp(-3o/2)/4,o/25)
                f = bbm_dsw_exact(o,ratio;model=bbm)
                @test f isa ScalarDSWFit{T}
                x,y = f.k_harmonic^2,f.kappa_solitary^2
                @test (1+x)*exp(x/2) ≈ 1/ratio rtol=128eps(T)
                @test (1-y)*exp(-y/2) ≈ ratio rtol=256eps(T)
                @test f.admissibility.admissible == (ratio>=o/4)
                @test f.a_solitary ≈ 3*(f.s_plus-ratio) atol=128eps(T)
                g = bbm_dsw_exact(-ratio,-o;model=bbm)
                @test g.s_minus ≈ -f.s_plus
                @test g.s_plus ≈ -f.s_minus
            end
            @test !bbm_dsw_exact(o,-o;model=bbm).admissibility.admissible
            for d in (2o,8o/3,4o,32o/5,7o)
                f = conduit_dsw_exact(d,o)
                @test f.s_plus ≈ sqrt(1+8d)-1 atol=atol
                @test f.s_minus ≈ 8+3d-3sqrt(d*(d+8)) atol=atol
                @test f.admissibility.admissible == (d<32o/5)
                @test f.a_solitary > 0
            end
            large = inv(sqrt(eps(T)))
            f = conduit_dsw_exact(large,o)
            @test f.admissibility.first_failure === :gradient_catastrophe
            @test isfinite(f.s_minus) && isfinite(f.s_plus)
            @test f.s_plus ≈ sqrt(1+8large)-1 rtol=8sqrt(eps(T))
            if (f.s_plus+1)/2 > log(floatmax(T))
                @test f.a_solitary == T(Inf)
            else
                @test isfinite(f.a_solitary) && f.a_solitary > 0
            end
            f = conduit_dsw_exact(3o/2,o;model=ConduitModel{T}(3o,o))
            @test f.admissibility.admissible
            P = 1+f.a_solitary
            @test 2*(3P^3*log(P)-P^3+1)/(P^3-3P+2) ≈ f.s_plus atol=atol
            for d in (o/10,T(0.1475),T(0.1477))
                f = whitham_dsw_fit(d,z)
                @test f isa ScalarDSWFit{T}
                @test f.admissibility.monotonicity_ok == (d<T(0.14758))
                @test f.kappa_solitary < T(pi)/2
                @test isnan(f.a_solitary)
            end
            f = whitham_dsw_fit(T(0.14758042582954093),z)
            @test f.k_harmonic ≈ T(1.2880860662135195) atol=ode_tol
            @test abs(f.admissibility.harmonic_monotonicity)<ode_tol
            @test !whitham_dsw_fit(o/10,z;model=WhithamModel{T}(2o,o,o/3,o,o)).admissibility.admissible
            kw = KawaharaModel{T}(o,o,o)
            @test !el_dsw_fit(kw,o/4,z).admissibility.monotonicity_ok
            @test !el_dsw_fit(kw,o/2,z).admissibility.admissible
            @test el_dsw_fit(kw,z,-3o/50).s_minus ≈ T(-0.1157088053) atol=atol
            @test el_dsw_fit(GardnerModel{T}(o,z),o/4,z).a_solitary ≈ o/2
            @test !el_dsw_fit(GardnerModel{T}(o,z),o,z).admissibility.admissible
            @test el_dsw_fit(ModifiedKdVModel{T}(o,o),o,o/2).admissibility.admissible
            bo = el_dsw_fit(BenjaminOnoModel{T}(2o,o),o,z)
            @test bo.s_plus == 2o && bo.a_solitary == 4o
            @test isnan(bo.kappa_solitary) && bo.admissibility.admissible
            for d in (2o,4o,6o)
                f = saturable_nls_dsw(d,o;gamma=z)
                @test f.s_minus ≈ sqrt(d) atol=atol
                @test f.a_solitary ≈ 4*(sqrt(d)-1) atol=atol
                @test occursin("Cavitation",f.admissibility.notes) == (d>=4o)
            end
            p = T(3.5175761647025)
            f = saturable_nls_dsw(p)
            @test f.s_minus ≈ f.state_left[2] atol=ode_tol
            @test f.a_solitary ≈ p atol=ode_tol
            @test occursin("Cavitation",saturable_nls_dsw(p+o/100).admissibility.notes)
            @test isfinite(saturable_nls_dsw(T(4.8727)).s_minus)
            @test saturable_nls_dsw(T(4.8729)).admissibility.first_failure === :saturation_breakdown
            nls = DefocusingNLSModel{T}(o/2,o)
            @test !dispersive_riemann_split(nls,(o,6o),(o,z)).separated
            dry = dispersive_riemann_split(nls,(z,z),(o,z))
            @test dry.has_vacuum && dry.wave1_type === :constant && dry.wave2_type === :rarefaction
            @test dry.wave2_speeds == (-2o,o)
            f = el_dsw_fit(nls,(4o,2o),(o,z))
            @test f.orientation === :harmonic_right
            @test (f.s_minus,f.a_solitary) == (2o,4o)
            mc = TwoLayerMCCModel{T}(o/20,o,true)
            v = (sqrt(T(55))-3sqrt(T(3)))/16
            f = el_dsw_fit(mc,(5o/16,v),(o/4,z))
            @test f.s_minus ≈ T(0.3898127858) atol=ode_tol
            @test f.s_plus ≈ T(0.4810800490) atol=ode_tol
            @test f.admissibility.admissible
            eu = FullEulerWaterModel{T}(o,o,z,o)
            f = el_dsw_fit(eu,(121o/100,o/5),(o,z))
            @test f.admissibility.admissible
            @test f.s_plus ≈ solitary_speed(eu,f.kappa_solitary,(o,z)) atol=atol
        end
    end
end

@testset "Large logarithmic conduit crest" begin
    setprecision(BigFloat,256) do
        A = inv(sqrt(eps(BigFloat)))
        # Warm compilation separately from the former unbounded bracket search.
        f = conduit_dsw_exact(A,one(BigFloat))
        @test isinf(f.a_solitary) && !f.admissibility.admissible
        @test minimum((@elapsed conduit_dsw_exact(A,one(BigFloat))) for _ in 1:3) < 0.1
    end
end

@testset "Weak jumps and critical dispersion" begin
    for T in (Float32,Float64,Double64,BigFloat)
        o,z = one(T),zero(T)
        for j in (T(1f-8),eps(T),eps(T)/16)
            tol = max(64eps(T),8j)
            bb = bbm_dsw_exact(j,z)
            @test bb isa ScalarDSWFit{T} && bb.wave_type === :dsw
            @test bb.k_harmonic ≈ sqrt(2j/3) rtol=tol
            @test bb.kappa_solitary ≈ sqrt(2j/3) rtol=tol
            @test bb.a_solitary ≈ 2j rtol=tol
            if bb.s_minus == bb.s_plus
                @test !bb.admissibility.admissible
                @test bb.admissibility.first_failure === :precision_loss
            else
                @test bb.admissibility.admissible
            end
            w = whitham_dsw_fit(j,z)
            @test w isa ScalarDSWFit{T} && w.wave_type === :dsw
            @test w.admissibility.admissible
            @test w.k_harmonic ≈ sqrt(8j) rtol=tol
            @test w.kappa_solitary ≈ sqrt(8j) rtol=tol
            @test w.s_minus ≈ -2j rtol=tol
            @test w.s_plus ≈ 4j/3 rtol=tol
            @test w.s_minus ≈ group_speed(w.model,w.k_harmonic,j) rtol=64eps(T)
            @test w.s_plus ≈ solitary_speed(w.model,w.kappa_solitary,z) rtol=64eps(T)
            for fit in (bbm_dsw_exact,whitham_dsw_fit)
                @test fit(z,j).wave_type === :rarefaction
                @test fit(j,j).wave_type === :constant
            end
            reflected = bbm_dsw_exact(z,j;model=BBMModel{T}(-o,-o,o))
            @test reflected.orientation === :harmonic_right
            @test reflected.k_harmonic ≈ bb.k_harmonic rtol=tol
            @test reflected.a_solitary ≈ bb.a_solitary rtol=tol
            cap = whitham_dsw_fit(z,j;model=WhithamModel{T}(-2o,o,o/2,o,o))
            @test cap.orientation === :harmonic_right
            @test cap.k_harmonic ≈ sqrt(16j) rtol=max(tol,32j)
            @test cap.admissibility.admissible
        end
        for B in (o/3,o/3-32eps(T),o/3+32eps(T),T(1f0/3),T(1.0/3))
            f = whitham_dsw_fit(o/4,z;model=WhithamModel{T}(2o,o,B,o,o))
            @test !f.admissibility.admissible
            @test f.admissibility.first_failure === :critical_bond
        end
    end
    widened = whitham_dsw_fit(.25f0,0f0;model=WhithamModel(bond=1f0/3))
    @test widened.admissibility.first_failure === :critical_bond
end

@testset "Custom characteristic equations" begin
    for T in (Float32,Float64,Double64,BigFloat)
        o,z = one(T),zero(T)
        tol = max(T(2e-9),256eps(T))
        for d in (-o,o)
            f = el_custom_dsw_fit((k,u)->6u*k-d*k^3,(k,u)->6u*k+d*k^3,u->6u,o,z;
                                  sol_amp_fn=(s,u)->(s-6u)/2)
            @test f isa ScalarDSWFit{T}
            @test f.admissibility.admissible
            @test f.k_harmonic ≈ 2o atol=tol
            @test f.kappa_solitary ≈ 2o atol=tol
            @test f.a_solitary ≈ 2d atol=tol
            @test f.s_minus ≈ (d > 0 ? -6o : 2o) atol=tol
            @test f.s_plus ≈ (d > 0 ? 4o : 12o) atol=tol
        end
        f = el_custom_dsw_fit((k,u)->u*k/(1+k^2),(k,u)->u*k/(1-k^2),identity,2o,o)
        g = bbm_dsw_exact(o,z)
        @test f.s_minus ≈ g.s_minus atol=tol
        @test f.s_plus ≈ g.s_plus atol=tol
        @test f.k_harmonic ≈ g.k_harmonic atol=tol
        @test f.kappa_solitary ≈ g.kappa_solitary atol=tol
        @test isnan(f.a_solitary)
        @test_throws DomainError el_custom_dsw_fit((k,u)->u*k,(k,u)->u*k,identity,o,z)
        ω = (k,u) -> 6u*k-k^3
        Ω = (k,u) -> 6u*k+k^3
        V = u -> 6u
        j = eps(T)
        for cfg in (ElFittingConfig(),ElFittingConfig{T}(j^2,j^2,50_000,true))
            tiny = el_custom_dsw_fit(ω,Ω,V,j,z;config=cfg)
            @test tiny isa ScalarDSWFit{T} && tiny.wave_type === :dsw
            @test tiny.admissibility.admissible && isnan(tiny.a_solitary)
            @test tiny.k_harmonic ≈ 2sqrt(j) rtol=64eps(T)
            @test tiny.kappa_solitary ≈ 2sqrt(j) rtol=64eps(T)
            @test tiny.s_minus ≈ -6j rtol=128eps(T)
            @test tiny.s_plus ≈ 4j rtol=128eps(T)
            @test tiny.admissibility.harmonic_monotonicity ≈ -o
            @test tiny.admissibility.solitary_monotonicity ≈ o/3
        end
        for bad in (T(NaN),T(Inf),T(-Inf))
            @test_throws DomainError el_custom_dsw_fit(ω,Ω,V,o,z;sol_amp_fn=(s,u)->bad)
            # A finite value at zero does not guarantee a finite fitted edge.
            at_k = (k,u) -> k isa Real && u isa Real && !iszero(k) ? bad : ω(k,u)
            at_κ = (k,u) -> k isa Real && u isa Real && !iszero(k) ? bad : Ω(k,u)
            @test_throws DomainError el_custom_dsw_fit(at_k,Ω,V,j,z)
            @test_throws DomainError el_custom_dsw_fit(ω,at_κ,V,j,z)
            for edge in (o,z)
                @test_throws DomainError el_custom_dsw_fit((k,u)->u==edge ? bad : ω(k,u),Ω,V,o,z)
                @test_throws DomainError el_custom_dsw_fit(ω,(k,u)->u==edge ? bad : Ω(k,u),V,o,z)
                @test_throws DomainError el_custom_dsw_fit(ω,Ω,u->u==edge ? bad : V(u),o,z)
            end
        end
    end
end
