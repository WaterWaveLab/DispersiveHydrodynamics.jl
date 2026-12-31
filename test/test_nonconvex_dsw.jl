# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Nonconvex dispersion and internal bores" begin
    @testset "Kawahara regimes and dimensional edges ($T)" for T in (Float32, Float64, Double64, BigFloat)
        z, o = zero(T), one(T)
        kw = KawaharaModel{T}(o,o,o)
        cap = KawaharaModel{T}(o,-o,o)
        classify = x -> classify_nonconvex_dsw(kw,x,z)
        @test classify(z).regime == :constant
        @test classify(-o).regime == :rarefaction
        @test classify(o/4-10eps(T)).regime == :rdsw
        @test classify(o/4).regime == :cdsw
        @test classify(57o/100).regime == :cdsw
        @test classify(58o/100).regime == :tdsw
        @test_throws ArgumentError classify(T(NaN))
        @test_throws ArgumentError kawahara_dsw_solve(z,T(Inf))
        @test_throws ArgumentError tdsw_front_solve(-o)
        @test_throws ArgumentError tdsw_front_solve(o;model=cap)

        Δ = 3o/50
        @test kawahara_dsw_solve(Δ,0) isa KawaharaDSWResult{T}
        result = kawahara_dsw_solve(z,-Δ)
        @test result isa KawaharaDSWResult{T}
        r = result.classification
        @test r.dispersion_type == :nonconvex
        @test (r.delta_gnl,r.delta_kz,r.delta_fold,r.delta_tdsw_numeric) ==
              (o/4,27o/80,9o/20,58o/100)
        @test result.tdsw_front === nothing
        @test r.k_zero_dispersion ≈ sqrt(3o/10)
        @test kawahara_dsw_solve(z,-r.delta_kz).k_edge ≈ r.k_zero_dispersion
        @test isnan(kawahara_dsw_solve(z,-o/2).k_edge)
        @test result.s_minus ≈ T(-0.11570880525227294) atol=max(T(1e-15),10eps(T))
        @test result.s_plus ≈ T(-0.019749755381370495) atol=max(T(1e-15),10eps(T))
        @test r.k_resonant ≈ T(1.019190255500342) atol=max(T(1e-15),10eps(T))
        @test r.cg_resonant ≈ T(2.2187487769068523) atol=max(T(2e-15),16eps(T))
        @test r.cg_resonant > result.s_plus
        k, κ = result.k_edge, result.kappa_edge
        @test abs(3k^2/2-5k^4/4-Δ) <= 10eps(T)
        @test abs(3κ^2/2+5κ^4/4-Δ) <= 10eps(T)
        @test abs(-Δ-r.k_resonant^2+r.k_resonant^4-result.s_plus) <= 24eps(T)
        @test result.solitary_height ≈ 2Δ+5Δ^2/9

        scaled = KawaharaModel{T}(2o,4o,2o)
        physical = kawahara_dsw_solve(o,o-4Δ;model=scaled)
        @test physical.s_minus ≈ 2+8result.s_minus
        @test physical.s_plus ≈ 2+8result.s_plus
        @test physical.k_edge ≈ sqrt(2o)*k
        @test physical.classification.cg_resonant ≈ 2+8r.cg_resonant
        flip = KawaharaModel{T}(o,-o,-o)
        reflected = kawahara_dsw_solve(Δ,z;model=flip)
        @test reflected.s_plus ≈ -result.s_minus
        @test reflected.s_minus ≈ -result.s_plus
        @test reflected.classification.cg_resonant ≈ -r.cg_resonant
        @test reflected.solitary_height ≈ -result.solitary_height

        s = kawahara_dsw_solve(z,-Δ;model=cap)
        @test s.classification.regime == :capillary_dsw
        @test s.k_edge == κ && s.kappa_edge == k
        @test isnan(s.classification.k_zero_dispersion) && isnan(s.classification.k_resonant)
        @test s.s_minus ≈ k^4-k^2
        @test s.s_plus ≈ -Δ+3κ^2+5κ^4
        large = kawahara_dsw_solve(z,-o;model=cap)
        @test isfinite(large.s_plus) && isnan(large.kappa_edge) && isnan(large.s_minus)
        fifth = kawahara_dsw_solve(o,z;model=KawaharaModel{T}(o,z,o))
        @test fifth.classification.regime == :dsw
        @test fifth.k_edge^4 ≈ 4o/5
        kdv = kawahara_dsw_solve(o,z;model=KawaharaModel{T}(6o,o,z))
        @test (kdv.s_minus,kdv.s_plus,kdv.k_edge,kdv.solitary_height) == (-6o,4o,2o,2o)
    end

    @testset "Periodic state and exact mean flux ($T)" for T in (Float32,Float64,Double64,BigFloat)
        o = one(T)
        for Δ in (3o/5, o, 3o)
            f = tdsw_front_solve(Δ)
            @test f isa TDSWFrontSolution{T}
            @test f.converged
            @test f.front_speed < -Δ/2
            @test abs(f.front_speed + Δ/2 + f.variance/(2Δ)) <= 100eps(T)
            @test abs(f.zero_energy_residual) <= 100eps(T)*Δ^3
            @test f.leading_group_speed ≈ -Δ-3f.wavenumber^2+5f.wavenumber^4
            @test f.variance >= f.amplitude^2/2
        end
        f = tdsw_front_solve(o)
        @test f.front_speed ≈ T(-0.5201734272145577) atol=max(T(1e-15),10eps(T))
        @test !tdsw_front_solve(o;config=ElFittingConfig(max_steps=1)).converged
        wave = kawahara_dsw_solve(5o,o; model=KawaharaModel{T}(2o,4o,2o))
        @test wave.tdsw_front.converged
        @test wave.tdsw_front.delta == 4o
        @test wave.s_minus ≈ 10+8f.front_speed
        @test wave.s_plus ≈ 10+8f.leading_group_speed
        @test wave.tdsw_front.variance ≈ 16f.variance
        @test wave.k_edge ≈ sqrt(2o)*f.wavenumber
    end

    @testset "Independent trigonometric energy projection" begin
        a, K, Δ = [0.21, -0.01, 0.002], 1.37, 0.83
        r, M, c, v = DispersiveHydrodynamics._kw_system(a,K,Δ)
        θ = (0:31) .* (2π/32)
        deriv = j -> [sum(a[n]*(n*sqrt(K))^j*cos(n*t+j*π/2) for n in eachindex(a)) for t in θ]
        F, F1, F2, F3, F4 = deriv(0) .- Δ, deriv(1), deriv(2), deriv(3), deriv(4)
        energy = @. -c*F^2/2 + F^3/6 + F1^2/2 + F1*F3 - F2^2/2
        ode = @. -c*F + F^2/2 + F2 + F4
        @test abs(sum(ode)) < 1e-13
        @test sum(energy)/32 ≈ r[end] atol=1e-15
        @test r[1:3] ≈ [sum(ode .* cos.(n .* θ))/16 for n in 1:3] atol=1e-14
        @test sum(abs2, F .+ Δ)/32 ≈ v
        for i in 1:4
            p = [a; K]
            step = 1e-6 .* (1:4 .== i)
            residual = x -> first(DispersiveHydrodynamics._kw_system(x[1:3],x[4],Δ))
            @test (residual(p+step)-residual(p-step))/2e-6 ≈ M[:,i] rtol=1e-8
        end
    end

    @testset "Capillary–gravity diagram ($T)" for T in (Float32, Float64, Double64, BigFloat)
        o, z = one(T), zero(T)
        m = capillary_gravity_kawahara(o/3)
        @test m isa KawaharaModel{T}
        @test m.nonlinearity == 3o/2 && iszero(m.third_order)
        @test m.fifth_order ≈ o/90
        dim = capillary_gravity_kawahara(z;depth=2o,gravity=8o)
        @test dim.nonlinearity == 3o
        @test dim.third_order ≈ 16o/6
        @test dim.fifth_order ≈ 64o*19/360
        d = capillary_gravity_dsw_diagram(T[z,3o/10,8o/25,o/3,7o/20],T[z,-o,o/100])
        @test d isa CapillaryGravityDSWMap{T}
        @test size(d.regimes) == (5,3)
        @test all(==(:constant),d.regimes[:,1])
        @test all(==(:rarefaction),d.regimes[:,2])
        @test d.regimes[4:5,3] == [:dsw,:capillary_dsw]
        @test all(isnan,d.euler_kz[[1,4,5]])
        near = capillary_gravity_dsw_diagram(T[o/3-sqrt(eps(T))], [0,1])
        @test near isa CapillaryGravityDSWMap{T}
        @test near.euler_kz[1] > 0
        @test near.euler_kz[1] / near.poly_kz[1] ≈ o rtol=8sqrt(eps(T))
        @test d.euler_kz[2] ≈ T(0.6472373634083548) atol=max(T(2e-14),10eps(T))
        @test d.poly_kz[2] ≈ T(0.550019098216927) atol=max(T(1e-14),10eps(T))
        for i in (2,3)
            B, q = d.bond_grid[i], d.euler_kz[i]
            t = tanh(q)
            a, ap = q+B*q^3, 1+3B*q^2
            F, Fp = a*t, ap*t+a*(1-t^2)
            Fpp = 6B*q*t+2(ap-a*t)*(1-t^2)
            @test abs(2F*Fpp-Fp^2) < 128eps(T)
        end
        @test_throws ArgumentError capillary_gravity_kawahara(-o)
        @test_throws ArgumentError capillary_gravity_dsw_diagram(T[],T[o])
    end

    @testset "Esler–Pearce bores ($T)" for T in (Float32, Float64, Double64, BigFloat)
        o = one(T)
        hl, hr = 5o/16, o/4
        tol = max(T(2e-9), 128eps(T))
        for (τ, kind, expected) in ((o/20,:low_tension,(0.3898127858,0.4810800490,11.55087708,-8.63243326)),
                                     (9o/100,:high_tension,(0.4625010742,0.5300103411,-11.34767135,34.76371913)))
            b = mcc_two_layer_bore(hl,hr;tau=τ)
            @test b isa TwoLayerMCCBoreResult{T}
            @test b.admissible && b.tension_regime == kind
            @test b.tau_critical ≈ o/16
            @test b.v_left ≈ T(0.13875287902431452) atol=max(8eps(T),T(1e-15))
            @test b.v_left*(1-2hl)-2sqrt(hl*(1-hl)*(1-b.v_left^2)) ≈ -sqrt(3o)/2
            for (actual,reference) in zip((b.s_minus,b.s_plus,b.q_left,b.q_right),expected)
                @test actual ≈ T(reference) rtol=tol
            end
            h, v, c = kind == :low_tension ? (hr,b.v_right,b.s_plus) : (hl,b.v_left,b.s_minus)
            a = b.solitary_height
            @test c ≈ v*(1-2h-a) + sqrt((1-v^2)*(h+a)*(1-h-a)) atol=16eps(T)
            if kind == :low_tension
                # Equation (3.27) gives crest level 1/2−sqrt(1/4−c²).
                @test a ≈ T(0.11375761885067) atol=tol
                @test o/2-(hr+a) ≈ T(0.13624238114933) atol=tol
            else
                @test a < 0
            end
        end
        critical = mcc_two_layer_bore(hl,hr;tau=o/16)
        @test critical.tension_regime == :critical_tension && !critical.admissible
        @test !mcc_two_layer_bore(hl,hr;tau=zero(T)).admissible
        @test !mcc_two_layer_bore(hr,hr).admissible
        @test_throws ArgumentError mcc_two_layer_bore(hl,zero(T))
        @test_throws ArgumentError mcc_two_layer_bore(hl,hr;vR=o)
        for ε in (-1,1)
            b = mcc_solibore(hl,hr;direction=ε)
            @test b.admissible && b.v_left == ε*(1-2hr) && b.v_right == ε*(1-2hl)
            @test b.c_b*(hl-hr) ≈ hl*(1-hl)*b.v_left - hr*(1-hr)*b.v_right
            @test !mcc_solibore(hl,hr;tau=b.tau_max).admissible
            @test mcc_solibore(o/2,hr;direction=ε).c_b == ε*o/2
            flat = mcc_solibore(hr,hr;direction=ε)
            @test !flat.admissible && flat.c_b == ε*(1-2hr+2hr^2)
            @test flat.v_left == flat.v_right == ε*(1-2hr)
            @test flat.c_b isa T
        end
        for h in (-o,zero(T),o,2o)
            @test_throws DomainError mcc_solibore(h,hr)
            @test_throws DomainError mcc_solibore(hr,h)
        end
        for bad in (T(NaN),T(Inf),T(-Inf))
            @test_throws ArgumentError mcc_solibore(bad,hr)
            @test_throws ArgumentError mcc_solibore(hl,bad)
            @test_throws ArgumentError mcc_solibore(hl,hr;tau=bad)
            @test_throws ArgumentError mcc_solibore(hl,hr;direction=bad)
        end
        @test_throws ArgumentError mcc_solibore(hl,hr;direction=0)
        @test_throws ArgumentError mcc_solibore(hl,hr;direction=-2o)
        @test_throws ArgumentError mcc_solibore(hl,hr;tau=-eps(T))
    end
end
