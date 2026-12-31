# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using LinearAlgebra
using DoubleFloats
using DispersiveHydrodynamics

@testset "DispersiveHydrodynamics.jl" begin
    @testset "Method ambiguities" begin
        @test isempty(Test.detect_ambiguities(DispersiveHydrodynamics))
    end

    @testset "Special math kernels" begin
        for T in (Float32, Float64, Double64, BigFloat)
            m = T(0.5)
            K = elliptic_K(m)
            E = elliptic_E(m)
            tol = 64 * eps(T)
            @test abs(2 * E * K - K^2 - T(pi) / 2) <= tol
            @test abs(elliptic_Pi(zero(T), m) - K) <= tol
            @test abs(elliptic_Pi(m, m) - E / (one(T) - m)) <= tol
            sn, cn, dn = jacobi_elliptic(T(1.23), m)
            @test abs(sn^2 + cn^2 - one(T)) <= tol
            @test abs(dn^2 + m * sn^2 - one(T)) <= tol
            snK, cnK, dnK = jacobi_elliptic(K, m)
            @test abs(snK - one(T)) <= tol
            @test abs(cnK) <= tol
            @test abs(dnK - sqrt(one(T) - m)) <= tol
        end
        @test_throws DomainError elliptic_K(1.0)
        @test_throws DomainError elliptic_K(-0.1)
        @test_throws DomainError elliptic_E(1.1)
        @test_throws DomainError elliptic_Pi(1.0, 0.5)
    end

    include("test_models.jl")
    include("test_integrable_dsw.jl")
    include("test_el_fitting.jl")
    include("test_nonconvex_dsw.jl")
    include("test_averaged_lagrangian.jl")
    include("test_phenomena.jl")
    include("test_bridges.jl")
end
