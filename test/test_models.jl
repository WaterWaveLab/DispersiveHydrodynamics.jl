# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Dispersive laws and invariant inverses" begin
    for T in (Float32, Float64, Double64, BigFloat)
        @testset "$T" begin
            o, z = one(T), zero(T)
            k = o/2
            tol = 256eps(T)
            kdv = KdVModel{T}(6o,o,z)
            g = GardnerModel{T}(o,z)
            mk = ModifiedKdVModel{T}(-o,o)
            bbm = BBMModel{T}(o,o,o)
            bo = BenjaminOnoModel{T}(2o,o)
            kw = KawaharaModel{T}(o,o,o)
            w = WhithamModel{T}(2o,o,3o/10,o,o)
            cd = ConduitModel{T}(2o,o)
            sg = SerreGreenNaghdiModel{T}(o,z)
            mg = optimal_m3beta_model(T)
            nl = DefocusingNLSModel{T}(o/2,o)
            sat = SaturableNLSModel{T}(o/5)
            mc = TwoLayerMCCModel{T}(o/20,o,true)
            eu = FullEulerWaterModel{T}(o,o,3o/10,o)
            for m in (kdv,g,mk,bbm,bo,kw,w,cd,sg,mg,nl,sat,mc,eu)
                state = m isa AbstractScalarDispersiveModel ? o : m === mc ? (o/4,o/8) : (o,o/8)
                @test bond_number(m) isa T
                @test zero_dispersion_wavenumber(m,state) isa T
                @test phase_speed(m,z,state) == hyperbolic_speed(m,state)
                @test group_speed(m,z,state) == hyperbolic_speed(m,state)
                @test linear_frequency(m,k,state) isa T
                @test dispersion_curvature(m,k,state) isa T
                @test linear_frequency(m,-k,state) ≈ -linear_frequency(m,k,state)
                @test group_speed(m,k,state) ≈ group_speed(m,-k,state)
                @test dispersion_curvature(m,-k,state) ≈ -dispersion_curvature(m,k,state)
                @test_throws ArgumentError group_speed(m,T(Inf),state)
                @test_throws ArgumentError group_speed(m,k,state;family=:invalid)
                if m !== bo
                    @test conjugate_frequency(m,z,state) == z
                    @test solitary_speed(m,z,state) == hyperbolic_speed(m,state)
                    @test conjugate_frequency(m,k,state) ≈ k*solitary_speed(m,k,state)
                end
                if m isa AbstractEulerianDispersiveModel
                    l,r = riemann_invariants(m,state)
                    h,v = state_from_invariants(m,l,r)
                    @test h ≈ state[1] atol=tol
                    @test v ≈ state[2] atol=tol
                    @test phase_speed(m,z,state;family=:left) < phase_speed(m,z,state)
                end
                # Independent five-point differentiation checks each analytical law.
                step = eps(T)^(o/5)
                for (f,df) in ((linear_frequency,group_speed),(group_speed,dispersion_curvature))
                    deriv = (f(m,k-2step,state)-8f(m,k-step,state)+8f(m,k+step,state)-
                             f(m,k+2step,state))/(12step)
                    @test df(m,k,state) ≈ deriv atol=200step^4
                end
                roots = resonant_wavenumber(m,phase_speed(m,k,state),state)
                @test roots isa Vector{T}
                @test any(r -> abs(r-k) < 16tol,roots)
                @test all(r -> isapprox(phase_speed(m,r,state),phase_speed(m,k,state);atol=8tol),roots)
            end
            @test mg.beta == o/15
            @test bond_number(eu) == bond_number(w) == 3o/10
            @test !is_convex_flux(g,z,o)
            @test !is_convex_flux(mk,-o,o)
            @test is_convex_flux(mk,o,2o)
            @test is_convex_flux(sg,(o,z),(2o,z))
            @test !is_convex_flux(nl,(o,z),(z,z))
            @test !is_convex_flux(mc,(o/4,z),(o/4,3o/4))
            @test is_convex_flux(mc,(o/4,z),(o/4,3o/4);family=:left)
            @test !is_convex_dispersion(bbm,o)
            @test is_convex_dispersion(kdv,o)
            @test zero_dispersion_wavenumber(kw) ≈ sqrt(3o/10)
            @test zero_dispersion_wavenumber(cd,4o) ≈ sqrt(3o/4)
            @test isnan(zero_dispersion_wavenumber(sg))
            for m in (eu,w,mg)
                kz = zero_dispersion_wavenumber(m)
                state = m === w ? z : (o,z)
                @test abs(dispersion_curvature(m,kz,state)) < 4tol
                m === mg || @test abs(kz-T(0.64723736)) < max(T(1e-8),tol)
            end
            @test length(resonant_wavenumber(kw,-o/8)) == 2
            @test only(resonant_wavenumber(kw,-o/4)) ≈ sqrt(o/2)
            @test isempty(resonant_wavenumber(kw,-o))
            @test solitary_amplitude(sg,sqrt(2o),(o,z)) ≈ o
            @test solitary_amplitude(nl,k,(o,z)) ≈ 3o/4
            @test solitary_amplitude(bo,3o,o) ≈ 2o
            @test solitary_amplitude(cd,8log(2o)-3,o) ≈ o atol=tol
            @test solitary_amplitude(cd,2o,o) == z
            @test solitary_amplitude(cd,2o+4eps(T),o) ≈ 6eps(T) rtol=tol
            @test_throws DomainError solitary_amplitude(cd,o,o)
            for u in (o/8,o,3o,log(floatmax(T))*3/4)
                # A finite crest can have a square outside the floating range.
                v = (2u-1+exp(-2u))/expm1(-u)^2
                a = solitary_amplitude(cd,2v,2o)
                @test a isa T && isfinite(a)
                @test log1p(a/2) ≈ u rtol=tol
            end
            @test solitary_amplitude(cd,3log(floatmax(T)),o) == T(Inf)
            f = sqrt(10o*(10log(12o/11)-5o/6))
            @test solitary_amplitude(sat,f,(o,z)) ≈ k atol=8tol
            @test state_from_invariants(mc,riemann_invariants(mc,(o/2,3o/4))...;
                                        shear_branch=true)[2] ≈ 3o/4
            @test_throws DomainError solitary_amplitude(mg,2o,(o,z))
            @test_throws DomainError conjugate_frequency(bbm,o,z)
            @test_throws DomainError conjugate_frequency(cd,o,o)
            @test_throws DomainError conjugate_frequency(w,T(pi)/2,z)
            @test_throws DomainError conjugate_frequency(bo,k,o)
            @test_throws DomainError conjugate_frequency(sg,2o,(o,z))
            @test_throws DomainError linear_frequency(sg,o,(z,z))
            @test_throws DomainError linear_frequency(nl,o,(-o,z))
            @test_throws DomainError linear_frequency(cd,o,z)
            @test_throws ArgumentError linear_frequency(kdv,o,T(NaN))
        end
    end
end
