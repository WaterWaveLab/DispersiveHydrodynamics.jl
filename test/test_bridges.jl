# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

import DispersiveWaterWaves
import VariationalWaves
import WaveTimeSteppers
import WaterWaveBase

@testset "Optional hydrodynamics interfaces" begin
    @testset "Conservative model conversion, $T" for T in (Float32,Float64,Double64,BigFloat)
        D = DispersiveWaterWaves
        h, g, rho = T(2), T(3), T(4)
        B = one(T)/20
        sigma = B*rho*g*h^2
        box = WaterWaveBase.PeriodicBoxDomain(T(24),65;depth=h,gravity=g,density=rho)
        c = sqrt(g*h)
        alpha = 3c/(2h)
        k = T(2)/3
        for (constructor,kind) in ((D.KortewegDeVries,KdVModel),(D.BenjaminBonaMahony,BBMModel),
                                    (D.Whitham,WhithamModel),(D.Kawahara,KawaharaModel))
            prob = constructor(box;surface_tension=sigma)
            m = from_dispersive_problem(prob)
            @test m isa kind{T}
            @test m.nonlinearity ≈ alpha
            if m isa KdVModel
                @test m.linear_speed ≈ c
                omega = m.linear_speed*k-m.dispersion*k^3
            elseif m isa BBMModel
                @test m.linear_speed ≈ c
                omega = m.linear_speed*k/(1+m.dispersion*k^2)
            elseif m isa WhithamModel
                @test iszero(m.frame_speed) && m.bond ≈ B
                omega = sqrt(m.gravity*k*(1+m.bond*(k*m.depth)^2)*tanh(k*m.depth))
            else
                @test m.fifth_order ≈ c*h^4*(T(19)/360-B/12-B^2/8)
                omega = c*k - m.third_order*k^3 + m.fifth_order*k^5
            end
            @test isapprox(omega,D.frequency(prob,k);rtol=64eps(T))
        end
        p = D.SerreGreenNaghdi(box; β=2//15)
        s = from_dispersive_problem(p)
        @test s isa SerreGreenNaghdiModel{T}
        @test s.beta ≈ one(T)/15 && s.gravity == g
        @test (one(T)/3+s.beta) ≈ p.γ
        @test D.frequency(p,k)^2 ≈ g*h*k^2*(1+s.beta*(k*h)^2)/(1+p.γ*(k*h)^2)
        @test iszero(from_dispersive_problem(D.SerreGreenNaghdi(box)).beta)
        @test_throws ArgumentError from_dispersive_problem(D.KortewegDeVries(box;nonlinearity=:full))
        @test_throws ArgumentError from_dispersive_problem(D.SerreGreenNaghdi(box;surface_tension=sigma))
        @test_throws ArgumentError from_dispersive_problem(D.WhithamGreenNaghdi(box))
        @test_throws ArgumentError from_dispersive_problem(D.RegularisedSaintVenant(box))
        @test_throws ArgumentError from_dispersive_problem(D.Whitham(box;damping=1))
    end

    @testset "Symbolic trial densities, $T" for T in (Float32,Float64,Double64,BigFloat)
        V = VariationalWaves
        o = one(T)
        ω, k, a = o, 2o, o/2
        tol = 8sqrt(eps(T))
        # Values include the normalization of the real two-field NLS density.
        for (sys,value,action) in ((V.kdv_lagrangian(),9o/32,o/32),
                                    (V.bbm_lagrangian(),3o/32,5o/32),
                                    (V.kawahara_lagrangian(),41o/32,o/32),
                                    (V.nls_lagrangian(),-23o/64,o/8))
            f = from_variational_system(sys)
            @test f.metadata.name == sys.name && f.metadata.fields == sys.fields
            v = f(ω,k,a;quad_nodes=16)
            @test v isa AveragedLagrangianEval{T}
            @test abs(v.L_bar-value) <= 64eps(T)
            @test abs(v.action-action) < tol
        end
        f = from_variational_system(V.kawahara_lagrangian();params=Dict(:α=>2o,:β=>-o))
        @test f.metadata.params[:α] == 2o
        @test f(ω,k,a;quad_nodes=16).L_bar ≈ o/32+o/2-o
        f = from_variational_system(V.sgn_lagrangian();params=Dict(:g=>2o,:d=>3o))
        v = f(ω,k,zero(T);mean_level=o/2,gamma=o,beta=o/4,quad_nodes=16)
        @test v isa AveragedLagrangianEval{T}
        @test v.L_bar ≈ 7o/2*(1-o/32)-o/4
        @test abs(v.mean_momentum-7o/2) < tol
        @test abs(v.mean_flux-7o/8) < tol
        @test_throws DomainError f(ω,k,4o)
    end

    @testset "Fourier time stepping, $T" for T in (Float32,Float64,Double64,BigFloat)
        o, z = one(T), zero(T)
        x = T[2T(pi)*j/16 for j in 0:15]
        data = cos.(x)
        before = copy(data)
        dt = cbrt(eps(T))/16
        # Evaluate the first derivative at a cosine independently in physical
        # space. In BBM the generated second harmonic has its own mass factor.
        for (model,w,q,r) in ((KdVModel(),-o,3o,z),
                               (GardnerModel(),-o,3o,-2o),
                               (ModifiedKdVModel(),-o,z,2o),
                               (BBMModel(),o/2,o/10,z),
                               (BenjaminOnoModel(),-o,o,z),
                               (KawaharaModel(),z,o/2,z),
                               (WhithamModel(),sqrt(tanh(o))-1,o,z))
            out = evolve_with_timestepper(model,data,x,(z,dt);step=dt)
            @test out.u isa Vector{T} && data == before
            @test out.times == T[0,dt]
            @test out.evolution.accepted == 1 && out.evolution.time == dt
            derivative = @. w*sin(x) + q*sin(2x) + 3r*cos(x)^2*sin(x)
            reverse = evolve_with_timestepper(model,data,x,(z,-dt);step=dt)
            central = (out.u .- reverse.u)./(2dt)
            @test maximum(abs,central .- derivative) < 32eps(T)/dt
            @test abs(sum(out.u)-sum(data)) <= 1024eps(T)
        end
        # For Gardner the first time derivative at π vanishes while
        # u_tt(π,0) = 12*13 + 67 = 223. Check it at a step suited to
        # a second difference, separately from the centered first derivative.
        h = sqrt(sqrt(eps(T)))/16
        left = evolve_with_timestepper(GardnerModel(),data,x,(z,-h);step=h)
        right = evolve_with_timestepper(GardnerModel(),data,x,(z,h);step=h)
        acc = ((right.u[9]-data[9])+(left.u[9]-data[9]))/h^2
        @test abs(acc-223o) < 32eps(T)/h^2
        # An exact nonconstant plane wave tests both signs, the nonlinear
        # phase and the generic non-power-of-two Fourier transforms.
        dt = o/1000
        xodd = T[2T(pi)*j/9 for j in 0:8]
        field = cis.(xodd)./2
        nls = DefocusingNLSModel(dispersion=2o,nonlinearity=3o)
        out = evolve_with_timestepper(nls,field,xodd,(z,2dt);step=dt)
        @test out.u isa Vector{Complex{T}}
        @test out.times == T[0,2dt]
        @test out.evolution.accepted == 2
        @test maximum(abs,out.u-field.*cis(-(2o+3o/4)*2dt)) < max(2048eps(T),o/10^13)
        flat = evolve_with_timestepper(KdVModel(),ones(T,16),x,(z,dt);
                                       method=WaveTimeSteppers.LawsonRK4(),step=dt)
        @test flat.u ≈ ones(T,16)
    end

    @testset "Unsupported and malformed inputs" begin
        V = VariationalWaves
        @test_throws ArgumentError from_dispersive_problem(nothing)
        @test_throws ArgumentError from_variational_system(nothing)
        @test_throws ArgumentError from_variational_system(V.sv_lagrangian())
        @test_throws ArgumentError from_variational_system(V.sgn_lagrangian(moving_bed=true))
        @test_throws ArgumentError from_variational_system(V.kdv_lagrangian();params=Dict(:α=>1))
        @test_throws DomainError from_variational_system(V.bbm_lagrangian())(1.0,0.0,1.0)
        u, x, times = ones(8),collect(0:7),(0.0,0.01)
        @test_throws ArgumentError evolve_with_timestepper(nothing,u,x,times)
        @test_throws ArgumentError evolve_with_timestepper(ConduitModel(),u,x,times)
        @test_throws DimensionMismatch evolve_with_timestepper(KdVModel(),u,x[2:end],times)
        @test_throws ArgumentError evolve_with_timestepper(KdVModel(),u,x.^2,times)
        @test_throws ArgumentError evolve_with_timestepper(KdVModel(),u,x,times;step=0)
        @test_throws ArgumentError evolve_with_timestepper(KdVModel(),im.*u,x,times)
    end
end
