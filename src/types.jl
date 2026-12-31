# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Core abstract hierarchy, concrete dispersive hydrodynamic models, configuration
# structs, and named result types for generic-precision computations.

"""
    AbstractDispersiveModel

Abstract supertype for one-dimensional nonlinear dispersive hydrodynamic models
supporting linear and conjugate dispersion relations, dispersive shock wave
fitting, Whitham modulation theory, and averaged Lagrangian analysis
([Whitham (1974)](@cite:Whitham1974); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> KdVModel() isa AbstractDispersiveModel
true
```
"""
abstract type AbstractDispersiveModel end

"""
    AbstractScalarDispersiveModel <: AbstractDispersiveModel

Abstract supertype for unidirectional scalar dispersive conservation laws of
the form `u_t + f(u)_x + 𝒟[u] = 0` ([El (2005)](@cite:El2005)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> KdVModel() isa AbstractScalarDispersiveModel
true
```
"""
abstract type AbstractScalarDispersiveModel <: AbstractDispersiveModel end

"""
    AbstractEulerianDispersiveModel <: AbstractDispersiveModel

Abstract supertype for bidirectional two-component dispersive Eulerian systems
whose dispersionless limit possesses two real characteristic families and exact
Riemann invariants ([Hoefer (2014)](@cite:Hoefer2014); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> SerreGreenNaghdiModel() isa AbstractEulerianDispersiveModel
true
```
"""
abstract type AbstractEulerianDispersiveModel <: AbstractDispersiveModel end

"""
    AbstractRiemannSolution

Abstract supertype for exact or modulation-theoretic dispersive Riemann problem
solutions ([Gurevich and Pitaevskii (1974)](@cite:Gurevich1974);
[El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> kdv_riemann_solve(1.0, 0.0) isa AbstractRiemannSolution
true
```
"""
abstract type AbstractRiemannSolution end

"""
    AbstractDSWFit

Abstract supertype for dispersive shock wave edge-fitting results obtained via
the El modulation fitting method ([El (2005)](@cite:El2005)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> el_dsw_fit(KdVModel(), 1.0, 0.0) isa AbstractDSWFit
true
```
"""
abstract type AbstractDSWFit end

"""
    AbstractModulationSystem

Abstract supertype for quasilinear Whitham modulation systems derived from an
averaged Lagrangian or conservation-law averaging ([Whitham (1965)](@cite:Whitham1965);
[Whitham (1974)](@cite:Whitham1974)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> WhithamModulationSystem <: AbstractModulationSystem
true
```
"""
abstract type AbstractModulationSystem end

"""
    AbstractWavePhenomenon

Abstract supertype for derived dispersive hydrodynamic interaction, shoaling,
piston, and numerical evolution results ([El et al. (2012)](@cite:El2012);
[Congy et al. (2025)](@cite:Congy2025)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> FavreBoreResult <: AbstractWavePhenomenon
true
```
"""
abstract type AbstractWavePhenomenon end

# ---------------------------------------------------------------------------
# Concrete scalar dispersive models
# ---------------------------------------------------------------------------

"""
    KdVModel{T<:AbstractFloat}(; nonlinearity = 6.0, dispersion = 1.0, linear_speed = 0.0)

Korteweg–de Vries equation `u_t + (c + α u) u_x + d u_xxx = 0` with default
integrable normalization `u_t + 6 u u_x + u_xxx = 0` ([Korteweg and de Vries (1895)](@cite:Korteweg1895);
[Gurevich and Pitaevskii (1974)](@cite:Gurevich1974)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = KdVModel(); (m.nonlinearity, m.dispersion, m.linear_speed)
(6.0, 1.0, 0.0)
```
"""
struct KdVModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    nonlinearity::T
    dispersion::T
    linear_speed::T
    function KdVModel{T}(nonlinearity::T, dispersion::T, linear_speed::T) where {T <: AbstractFloat}
        all(isfinite, (nonlinearity, dispersion, linear_speed)) ||
            throw(ArgumentError("KdVModel parameters must be finite"))
        nonlinearity != zero(T) || throw(ArgumentError("KdVModel requires nonzero nonlinearity"))
        dispersion != zero(T) || throw(ArgumentError("KdVModel requires nonzero dispersion"))
        return new{T}(nonlinearity, dispersion, linear_speed)
    end
end
function KdVModel{T}(; nonlinearity::Real = T(6), dispersion::Real = one(T), linear_speed::Real = zero(T)) where {T <: AbstractFloat}
    return KdVModel{T}(T(nonlinearity), T(dispersion), T(linear_speed))
end
function KdVModel(; nonlinearity::Real = 6.0, dispersion::Real = 1.0, linear_speed::Real = 0.0)
    T = _dh_promote_float(nonlinearity, dispersion, linear_speed)
    return KdVModel{T}(T(nonlinearity), T(dispersion), T(linear_speed))
end

"""
    GardnerModel{T<:AbstractFloat}(; alpha = 1.0, linear_speed = 0.0)

Extended Korteweg–de Vries (Gardner) equation
`u_t + (c + 6 u − 6 α u²) u_x + u_xxx = 0`, which has defocusing non-convex flux
for `α > 0`, focusing non-convex flux for `α < 0`, and reduces to standard KdV
at `α = 0` ([Kamchatnov et al. (2012)](@cite:Kamchatnov2012);
[El et al. (2017)](@cite:El2017)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> g = GardnerModel(alpha = 1.0); g.alpha
1.0
```
"""
struct GardnerModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    alpha::T
    linear_speed::T
    function GardnerModel{T}(alpha::T, linear_speed::T) where {T <: AbstractFloat}
        all(isfinite, (alpha, linear_speed)) ||
            throw(ArgumentError("GardnerModel parameters must be finite"))
        return new{T}(alpha, linear_speed)
    end
end
function GardnerModel{T}(; alpha::Real = one(T), linear_speed::Real = zero(T)) where {T <: AbstractFloat}
    return GardnerModel{T}(T(alpha), T(linear_speed))
end
function GardnerModel(; alpha::Real = 1.0, linear_speed::Real = 0.0)
    T = _dh_promote_float(alpha, linear_speed)
    return GardnerModel{T}(T(alpha), T(linear_speed))
end

"""
    ModifiedKdVModel{T<:AbstractFloat}(; sign = 1.0, dispersion = 1.0)

Modified Korteweg–de Vries equation `u_t + 6 ε u² u_x + d u_xxx = 0` with cubic
flux coefficient `ε = ±1` (`ε = +1` focusing, `ε = −1` defocusing) and third-order
dispersion `d ≠ 0` ([Kamchatnov et al. (2012)](@cite:Kamchatnov2012);
[El et al. (2017)](@cite:El2017)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = ModifiedKdVModel(sign = 1.0); (m.sign, m.dispersion)
(1.0, 1.0)
```
"""
struct ModifiedKdVModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    sign::T
    dispersion::T
    function ModifiedKdVModel{T}(sign::T, dispersion::T) where {T <: AbstractFloat}
        all(isfinite, (sign, dispersion)) ||
            throw(ArgumentError("ModifiedKdVModel parameters must be finite"))
        sign != zero(T) || throw(ArgumentError("ModifiedKdVModel requires nonzero sign coefficient"))
        dispersion != zero(T) || throw(ArgumentError("ModifiedKdVModel requires nonzero dispersion"))
        return new{T}(sign, dispersion)
    end
end
function ModifiedKdVModel{T}(; sign::Real = one(T), dispersion::Real = one(T)) where {T <: AbstractFloat}
    return ModifiedKdVModel{T}(T(sign), T(dispersion))
end
function ModifiedKdVModel(; sign::Real = 1.0, dispersion::Real = 1.0)
    T = _dh_promote_float(sign, dispersion)
    return ModifiedKdVModel{T}(T(sign), T(dispersion))
end

"""
    BBMModel{T<:AbstractFloat}(; linear_speed = 1.0, nonlinearity = 1.0, dispersion = 1.0)

Regularized long-wave (Benjamin–Bona–Mahony) equation
`u_t + c u_x + α u u_x − d u_xxt = 0` with positive regularized dispersion `d > 0`
([Peregrine (1966)](@cite:Peregrine1966); [Benjamin et al. (1972)](@cite:Benjamin1972a);
[Congy et al. (2021)](@cite:Congy2021)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = BBMModel(); (m.linear_speed, m.nonlinearity, m.dispersion)
(1.0, 1.0, 1.0)
```
"""
struct BBMModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    linear_speed::T
    nonlinearity::T
    dispersion::T
    function BBMModel{T}(linear_speed::T, nonlinearity::T, dispersion::T) where {T <: AbstractFloat}
        all(isfinite, (linear_speed, nonlinearity, dispersion)) ||
            throw(ArgumentError("BBMModel parameters must be finite"))
        nonlinearity != zero(T) || throw(ArgumentError("BBMModel requires nonzero nonlinearity"))
        dispersion > zero(T) || throw(ArgumentError("BBMModel requires strictly positive dispersion"))
        return new{T}(linear_speed, nonlinearity, dispersion)
    end
end
function BBMModel{T}(; linear_speed::Real = one(T), nonlinearity::Real = one(T), dispersion::Real = one(T)) where {T <: AbstractFloat}
    return BBMModel{T}(T(linear_speed), T(nonlinearity), T(dispersion))
end
function BBMModel(; linear_speed::Real = 1.0, nonlinearity::Real = 1.0, dispersion::Real = 1.0)
    T = _dh_promote_float(linear_speed, nonlinearity, dispersion)
    return BBMModel{T}(T(linear_speed), T(nonlinearity), T(dispersion))
end

"""
    BenjaminOnoModel{T<:AbstractFloat}(; nonlinearity = 2.0, dispersion = 1.0)

Nonlocal Benjamin–Ono equation `u_t + α u u_x + d ℋ[u_xx] = 0` with Hilbert
transform `ℋ`, linear dispersion `ω = α u k − d k |k|`, and exact algebraic
solitary waves ([Ono (1975)](@cite:Ono1975); [Marchant and Smyth (2012)](@cite:Marchant2012)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = BenjaminOnoModel(); (m.nonlinearity, m.dispersion)
(2.0, 1.0)
```
"""
struct BenjaminOnoModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    nonlinearity::T
    dispersion::T
    function BenjaminOnoModel{T}(nonlinearity::T, dispersion::T) where {T <: AbstractFloat}
        all(isfinite, (nonlinearity, dispersion)) ||
            throw(ArgumentError("BenjaminOnoModel parameters must be finite"))
        nonlinearity != zero(T) || throw(ArgumentError("BenjaminOnoModel requires nonzero nonlinearity"))
        dispersion != zero(T) || throw(ArgumentError("BenjaminOnoModel requires nonzero dispersion"))
        return new{T}(nonlinearity, dispersion)
    end
end
function BenjaminOnoModel{T}(; nonlinearity::Real = T(2), dispersion::Real = one(T)) where {T <: AbstractFloat}
    return BenjaminOnoModel{T}(T(nonlinearity), T(dispersion))
end
function BenjaminOnoModel(; nonlinearity::Real = 2.0, dispersion::Real = 1.0)
    T = _dh_promote_float(nonlinearity, dispersion)
    return BenjaminOnoModel{T}(T(nonlinearity), T(dispersion))
end

"""
    KawaharaModel{T<:AbstractFloat}(; nonlinearity = 1.0, third_order = 1.0, fifth_order = 1.0)

Fifth-order Korteweg–de Vries (Kawahara) equation
`u_t + A u u_x + b u_xxx + d u_xxxxx = 0`, capturing non-convex dispersion near
the critical capillary–gravity Bond number `Bo = 1/3`
([Kawahara (1972)](@cite:Kawahara1972); [Iguchi (2007)](@cite:Iguchi2007);
[Sprenger and Hoefer (2017)](@cite:Sprenger2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = KawaharaModel(third_order = 1.0, fifth_order = 1.0); m.fifth_order
1.0
```
"""
struct KawaharaModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    nonlinearity::T
    third_order::T
    fifth_order::T
    function KawaharaModel{T}(nonlinearity::T, third_order::T, fifth_order::T) where {T <: AbstractFloat}
        all(isfinite, (nonlinearity, third_order, fifth_order)) ||
            throw(ArgumentError("KawaharaModel parameters must be finite"))
        nonlinearity != zero(T) || throw(ArgumentError("KawaharaModel requires nonzero nonlinearity"))
        (third_order != zero(T) || fifth_order != zero(T)) ||
            throw(ArgumentError("KawaharaModel requires at least one nonzero dispersion coefficient"))
        return new{T}(nonlinearity, third_order, fifth_order)
    end
end
function KawaharaModel{T}(; nonlinearity::Real = one(T), third_order::Real = one(T), fifth_order::Real = one(T)) where {T <: AbstractFloat}
    return KawaharaModel{T}(T(nonlinearity), T(third_order), T(fifth_order))
end
function KawaharaModel(; nonlinearity::Real = 1.0, third_order::Real = 1.0, fifth_order::Real = 1.0)
    T = _dh_promote_float(nonlinearity, third_order, fifth_order)
    return KawaharaModel{T}(T(nonlinearity), T(third_order), T(fifth_order))
end

"""
    WhithamModel{T<:AbstractFloat}(; nonlinearity = 2.0, frame_speed = 1.0, bond = 0.0, gravity = 1.0, depth = 1.0)

Full-dispersion scalar Whitham water-wave equation with linear dispersion
`ω(k, u) = (λ u − v₀) k + k √(g h (1 + Bo (k h)²) tanh(k h) / (k h))`
([Whitham (1974)](@cite:Whitham1974); [Trillo et al. (2016)](@cite:Trillo2016);
[An et al. (2018)](@cite:An2018a); [Carter and Rozman (2019)](@cite:Carter2019);
[Ehrnström et al. (2023)](@cite:Ehrnstrom2023)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = WhithamModel(); (m.nonlinearity, m.frame_speed, m.bond)
(2.0, 1.0, 0.0)
```
"""
struct WhithamModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    nonlinearity::T
    frame_speed::T
    bond::T
    gravity::T
    depth::T
    function WhithamModel{T}(nonlinearity::T, frame_speed::T, bond::T, gravity::T, depth::T) where {T <: AbstractFloat}
        all(isfinite, (nonlinearity, frame_speed, bond, gravity, depth)) ||
            throw(ArgumentError("WhithamModel parameters must be finite"))
        nonlinearity != zero(T) || throw(ArgumentError("WhithamModel requires nonzero nonlinearity"))
        bond >= zero(T) || throw(ArgumentError("WhithamModel requires nonnegative Bond number"))
        gravity > zero(T) || throw(ArgumentError("WhithamModel requires positive gravity"))
        depth > zero(T) || throw(ArgumentError("WhithamModel requires positive depth"))
        return new{T}(nonlinearity, frame_speed, bond, gravity, depth)
    end
end
function WhithamModel{T}(; nonlinearity::Real = T(2), frame_speed::Real = one(T), bond::Real = zero(T), gravity::Real = one(T), depth::Real = one(T)) where {T <: AbstractFloat}
    return WhithamModel{T}(T(nonlinearity), T(frame_speed), T(bond), T(gravity), T(depth))
end
function WhithamModel(; nonlinearity::Real = 2.0, frame_speed::Real = 1.0,
                      bond::Real = 0.0, gravity::Real = 1.0, depth::Real = 1.0)
    T = _dh_promote_float(nonlinearity, frame_speed, bond, gravity, depth)
    return WhithamModel{T}(T(nonlinearity), T(frame_speed), T(bond), T(gravity), T(depth))
end

"""
    ConduitModel{T<:AbstractFloat}(; n = 2.0, m = 1.0)

Viscous fluid conduit equation `A_t + (A^n)_x − (A^n (A^(-m) A_t)_x)_x = 0` with
standard Poiseuille–viscous parameters `n = 2, m = 1`
([Lowman and Hoefer (2013)](@cite:Lowman2013); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> c = ConduitModel(); (c.n, c.m)
(2.0, 1.0)
```
"""
struct ConduitModel{T <: AbstractFloat} <: AbstractScalarDispersiveModel
    n::T
    m::T
    function ConduitModel{T}(n::T, m::T) where {T <: AbstractFloat}
        all(isfinite, (n, m)) || throw(ArgumentError("ConduitModel parameters must be finite"))
        n > one(T) || throw(ArgumentError("ConduitModel requires n > 1"))
        m > zero(T) || throw(ArgumentError("ConduitModel requires m > 0"))
        return new{T}(n, m)
    end
end
function ConduitModel{T}(; n::Real = T(2), m::Real = one(T)) where {T <: AbstractFloat}
    return ConduitModel{T}(T(n), T(m))
end
function ConduitModel(; n::Real = 2.0, m::Real = 1.0)
    T = _dh_promote_float(n, m)
    return ConduitModel{T}(T(n), T(m))
end

# ---------------------------------------------------------------------------
# Concrete bidirectional Eulerian dispersive models
# ---------------------------------------------------------------------------

"""
    SerreGreenNaghdiModel{T<:AbstractFloat}(; gravity = 1.0, beta = 0.0)

Fully nonlinear, weakly dispersive Serre–Green–Naghdi shallow-water system
(`beta = 0`) and its dispersion-improved modified `M3β` family with
`γ = 1/3 + beta` (`beta = 1/15`, corresponding to `β_DWW = 2/15` in
`DispersiveWaterWaves.jl`, matches the fourth-order Euler gravity dispersion)
([Serre (1953)](@cite:Serre1953a); [Green and Naghdi (1976)](@cite:Green1976);
[El et al. (2006)](@cite:El2006); [Clamond and Dutykh (2012)](@cite:Clamond2009);
[Clamond et al. (2017)](@cite:Clamond2015c)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> sgn = SerreGreenNaghdiModel(); (sgn.gravity, sgn.beta)
(1.0, 0.0)
```
"""
struct SerreGreenNaghdiModel{T <: AbstractFloat} <: AbstractEulerianDispersiveModel
    gravity::T
    beta::T
    function SerreGreenNaghdiModel{T}(gravity::T, beta::T) where {T <: AbstractFloat}
        all(isfinite, (gravity, beta)) ||
            throw(ArgumentError("SerreGreenNaghdiModel parameters must be finite"))
        gravity > zero(T) || throw(ArgumentError("SerreGreenNaghdiModel requires positive gravity"))
        beta >= zero(T) || throw(ArgumentError("SerreGreenNaghdiModel requires beta ⩾ 0"))
        return new{T}(gravity, beta)
    end
end
function SerreGreenNaghdiModel{T}(; gravity::Real = one(T), beta::Real = zero(T)) where {T <: AbstractFloat}
    return SerreGreenNaghdiModel{T}(T(gravity), T(beta))
end
function SerreGreenNaghdiModel(; gravity::Real = 1.0, beta::Real = 0.0)
    T = _dh_promote_float(gravity, beta)
    return SerreGreenNaghdiModel{T}(T(gravity), T(beta))
end

"""
    DefocusingNLSModel{T<:AbstractFloat}(; dispersion = 0.5, nonlinearity = 1.0)

Integrable one-dimensional defocusing cubic nonlinear Schrödinger equation
`i ψ_t + p ψ_xx − q |ψ|² ψ = 0` (`p > 0, q > 0`, default `p = 1/2, q = 1`),
written in Madelung hydrodynamic variables `(ρ, u) = (|ψ|², ∂_x arg ψ)`
([El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = DefocusingNLSModel(); (m.dispersion, m.nonlinearity)
(0.5, 1.0)
```
"""
struct DefocusingNLSModel{T <: AbstractFloat} <: AbstractEulerianDispersiveModel
    dispersion::T
    nonlinearity::T
    function DefocusingNLSModel{T}(dispersion::T, nonlinearity::T) where {T <: AbstractFloat}
        all(isfinite, (dispersion, nonlinearity)) ||
            throw(ArgumentError("DefocusingNLSModel parameters must be finite"))
        dispersion > zero(T) || throw(ArgumentError("DefocusingNLSModel requires positive dispersion"))
        nonlinearity > zero(T) || throw(ArgumentError("DefocusingNLSModel requires positive defocusing nonlinearity"))
        return new{T}(dispersion, nonlinearity)
    end
end
function DefocusingNLSModel{T}(; dispersion::Real = one(T) / 2, nonlinearity::Real = one(T)) where {T <: AbstractFloat}
    return DefocusingNLSModel{T}(T(dispersion), T(nonlinearity))
end
function DefocusingNLSModel(; dispersion::Real = 0.5, nonlinearity::Real = 1.0)
    T = _dh_promote_float(dispersion, nonlinearity)
    return DefocusingNLSModel{T}(T(dispersion), T(nonlinearity))
end

"""
    SaturableNLSModel{T<:AbstractFloat}(; gamma = 0.2)

Non-integrable defocusing photorefractive nonlinear Schrödinger equation with
saturable nonlinearity `f(ρ) = ρ / (1 + γ ρ)` (`γ ⩾ 0`), reducing to cubic
defocusing NLS at `γ = 0` ([El et al. (2007)](@cite:El2007)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = SaturableNLSModel(gamma = 0.2); m.gamma
0.2
```
"""
struct SaturableNLSModel{T <: AbstractFloat} <: AbstractEulerianDispersiveModel
    gamma::T
    function SaturableNLSModel{T}(gamma::T) where {T <: AbstractFloat}
        isfinite(gamma) || throw(ArgumentError("SaturableNLSModel parameter gamma must be finite"))
        gamma >= zero(T) || throw(ArgumentError("SaturableNLSModel requires gamma ⩾ 0"))
        return new{T}(gamma)
    end
end
function SaturableNLSModel{T}(; gamma::Real = T(1) / 5) where {T <: AbstractFloat}
    return SaturableNLSModel{T}(T(gamma))
end
function SaturableNLSModel(; gamma::Real = 0.2)
    T = _dh_promote_float(gamma)
    return SaturableNLSModel{T}(T(gamma))
end

"""
    TwoLayerMCCModel{T<:AbstractFloat}(; tau = 0.05, rho_ratio = 1.0, boussinesq = true)

Rigid-lid two-layer Miyata–Choi–Camassa internal-wave system with dimensionless
interfacial tension `τ = γ / (ρ₀ g′ D²)` and layer density ratio `r = ρ₁ / ρ₂`
([Choi and Camassa (1999)](@cite:Choi1999a); [Esler and Pearce (2011)](@cite:Esler2011)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = TwoLayerMCCModel(tau = 0.05); (m.tau, m.boussinesq)
(0.05, true)
```
"""
struct TwoLayerMCCModel{T <: AbstractFloat} <: AbstractEulerianDispersiveModel
    tau::T
    rho_ratio::T
    boussinesq::Bool
    function TwoLayerMCCModel{T}(tau::T, rho_ratio::T, boussinesq::Bool) where {T <: AbstractFloat}
        all(isfinite, (tau, rho_ratio)) ||
            throw(ArgumentError("TwoLayerMCCModel parameters must be finite"))
        tau >= zero(T) || throw(ArgumentError("TwoLayerMCCModel requires tau ⩾ 0"))
        (zero(T) < rho_ratio <= one(T)) ||
            throw(ArgumentError("TwoLayerMCCModel requires 0 < rho_ratio ⩽ 1"))
        return new{T}(tau, rho_ratio, boussinesq)
    end
end
function TwoLayerMCCModel{T}(; tau::Real = T(1) / 20, rho_ratio::Real = one(T), boussinesq::Bool = true) where {T <: AbstractFloat}
    return TwoLayerMCCModel{T}(T(tau), T(rho_ratio), boussinesq)
end
function TwoLayerMCCModel(; tau::Real = 0.05, rho_ratio::Real = 1.0, boussinesq::Bool = true)
    T = _dh_promote_float(tau, rho_ratio)
    return TwoLayerMCCModel{T}(T(tau), T(rho_ratio), boussinesq)
end

"""
    FullEulerWaterModel{T<:AbstractFloat}(; gravity = 1.0, depth = 1.0, surface_tension = 0.0, density = 1.0)

Full irrotational free-surface Euler capillary–gravity water-wave dispersion
model `ω² = (g k + (σ/ρ) k³) tanh(k h)` over a flat impermeable bed
([Luke (1967)](@cite:Luke1967); [Whitham (1967)](@cite:Whitham1967);
[Djordjević and Redekopp (1977)](@cite:Djordjevic1977)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> m = FullEulerWaterModel(gravity = 9.81, depth = 1.0); m.gravity
9.81
```
"""
struct FullEulerWaterModel{T <: AbstractFloat} <: AbstractEulerianDispersiveModel
    gravity::T
    depth::T
    surface_tension::T
    density::T
    function FullEulerWaterModel{T}(gravity::T, depth::T, surface_tension::T, density::T) where {T <: AbstractFloat}
        all(isfinite, (gravity, depth, surface_tension, density)) ||
            throw(ArgumentError("FullEulerWaterModel parameters must be finite"))
        gravity > zero(T) || throw(ArgumentError("FullEulerWaterModel requires positive gravity"))
        depth > zero(T) || throw(ArgumentError("FullEulerWaterModel requires positive depth"))
        surface_tension >= zero(T) || throw(ArgumentError("FullEulerWaterModel requires nonnegative surface_tension"))
        density > zero(T) || throw(ArgumentError("FullEulerWaterModel requires positive density"))
        return new{T}(gravity, depth, surface_tension, density)
    end
end
function FullEulerWaterModel{T}(; gravity::Real = one(T), depth::Real = one(T), surface_tension::Real = zero(T), density::Real = one(T)) where {T <: AbstractFloat}
    return FullEulerWaterModel{T}(T(gravity), T(depth), T(surface_tension), T(density))
end
function FullEulerWaterModel(; gravity::Real = 1.0, depth::Real = 1.0,
                             surface_tension::Real = 0.0, density::Real = 1.0)
    T = _dh_promote_float(gravity, depth, surface_tension, density)
    return FullEulerWaterModel{T}(T(gravity), T(depth), T(surface_tension), T(density))
end

# ---------------------------------------------------------------------------
# Configuration and result structs
# ---------------------------------------------------------------------------

"""
    ElFittingConfig{T<:AbstractFloat}(; rtol = 1e-12, atol = 1e-14, max_steps = 50_000, check_admissibility = true)

Numerical tolerances and diagnostic options for El's dispersive shock wave
edge-fitting ODEs ([El (2005)](@cite:El2005); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> cfg = ElFittingConfig(); (cfg.max_steps, cfg.check_admissibility)
(50000, true)
```
"""
struct ElFittingConfig{T <: AbstractFloat}
    rtol::T
    atol::T
    max_steps::Int
    check_admissibility::Bool
    function ElFittingConfig{T}(rtol::T, atol::T, max_steps::Int, check_admissibility::Bool) where {T <: AbstractFloat}
        (isfinite(rtol) && rtol > zero(T)) || throw(ArgumentError("rtol must be finite and positive"))
        (isfinite(atol) && atol > zero(T)) || throw(ArgumentError("atol must be finite and positive"))
        max_steps > 0 || throw(ArgumentError("max_steps must be positive"))
        return new{T}(rtol, atol, max_steps, check_admissibility)
    end
end
function ElFittingConfig{T}(; rtol::Real = max(T(1e-12), 64 * eps(T)), atol::Real = max(T(1e-14), 64 * eps(T)), max_steps::Int = 50_000, check_admissibility::Bool = true) where {T <: AbstractFloat}
    return ElFittingConfig{T}(T(rtol), T(atol), max_steps, check_admissibility)
end
function ElFittingConfig(; rtol::Real = 1e-12, atol::Real = 1e-14,
                         max_steps::Int = 50_000, check_admissibility::Bool = true)
    T = _dh_promote_float(rtol, atol)
    return ElFittingConfig{T}(T(rtol), T(atol), max_steps, check_admissibility)
end

"""
    AdmissibilityReport{T<:AbstractFloat}

Three-condition admissibility report for a fitted dispersive shock wave:
spectral/ordering regularity, flux/dispersion convexity and genuine nonlinearity,
and monotonicity (absence of gradient catastrophe) along the fitting locus
([Hoefer (2014)](@cite:Hoefer2014); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> el_dsw_fit(KdVModel(), 1.0, 0.0).admissibility isa AdmissibilityReport
true
```
"""
struct AdmissibilityReport{T <: AbstractFloat}
    admissible::Bool
    ordering_ok::Bool
    convexity_ok::Bool
    monotonicity_ok::Bool
    harmonic_monotonicity::T
    solitary_monotonicity::T
    first_failure::Symbol
    notes::String
end

"""
    ScalarDSWFit{T<:AbstractFloat} <: AbstractDSWFit

Result of El's dispersive shock wave edge fitting for a scalar dispersive model
across a jump from `u_left` to `u_right`, recording the wave regime, harmonic
and solitary edge speeds, trailing wavenumber `k_harmonic`, solitary decay rate
`kappa_solitary`, leading amplitude, and admissibility report
([El (2005)](@cite:El2005); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> el_dsw_fit(KdVModel(), 1.0, 0.0) isa ScalarDSWFit
true
```
"""
struct ScalarDSWFit{T <: AbstractFloat} <: AbstractDSWFit
    model::AbstractScalarDispersiveModel
    u_left::T
    u_right::T
    wave_type::Symbol
    orientation::Symbol
    s_minus::T
    s_plus::T
    k_harmonic::T
    kappa_solitary::T
    a_solitary::T
    admissibility::AdmissibilityReport{T}
end

"""
    EulerianDSWFit{T<:AbstractFloat} <: AbstractDSWFit

Result of El's dispersive shock wave fitting for a simple-wave family (`:left`
or `:right`) in a bidirectional Eulerian dispersive system connecting two-component
states `state_left` and `state_right` ([El et al. (2006)](@cite:El2006);
[Hoefer (2014)](@cite:Hoefer2014); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> sgn_bore_exact_fit(1.2, 1.0) isa EulerianDSWFit
true
```
"""
struct EulerianDSWFit{T <: AbstractFloat} <: AbstractDSWFit
    model::AbstractEulerianDispersiveModel
    family::Symbol
    state_left::Tuple{T, T}
    state_right::Tuple{T, T}
    wave_type::Symbol
    orientation::Symbol
    s_minus::T
    s_plus::T
    k_harmonic::T
    kappa_solitary::T
    a_solitary::T
    admissibility::AdmissibilityReport{T}
end

"""
    DispersiveRiemannResult{T<:AbstractFloat} <: AbstractRiemannSolution

Two-wave splitting of a bidirectional dispersive Riemann problem into a
1-wave (left-going) and 2-wave (right-going) separated by a constant shelf or
vacuum region ([Hoefer (2014)](@cite:Hoefer2014); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> dispersive_riemann_split(SerreGreenNaghdiModel(), (1.2, 0.0), (1.0, 0.0)) isa DispersiveRiemannResult
true
```
"""
struct DispersiveRiemannResult{T <: AbstractFloat} <: AbstractRiemannSolution
    model::AbstractEulerianDispersiveModel
    state_left::Tuple{T, T}
    state_right::Tuple{T, T}
    state_middle::Tuple{T, T}
    wave1_type::Symbol
    wave2_type::Symbol
    wave1_fit::Union{Nothing, EulerianDSWFit{T}}
    wave2_fit::Union{Nothing, EulerianDSWFit{T}}
    wave1_speeds::Tuple{T, T}
    wave2_speeds::Tuple{T, T}
    has_vacuum::Bool
    separated::Bool
end

"""
    FavreBoreResult{T<:AbstractFloat} <: AbstractWavePhenomenon

Undular bore prediction for a hydraulic jump at Froude number `Fr`, linking the
Bélanger depth conversion and simple-wave piston depth ratio to the Serre–Green–Naghdi
or modified `M3β` edge fit ([El et al. (2006)](@cite:El2006);
[Gavrilyuk et al. (2016)](@cite:Gavrilyuk2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> favre_undular_bore(1.2) isa FavreBoreResult
true
```
"""
struct FavreBoreResult{T <: AbstractFloat} <: AbstractWavePhenomenon
    froude::T
    mode::Symbol
    depth_ratio::T
    velocity_jump::T
    fit::EulerianDSWFit{T}
    breaking_likely::Bool
end

# ---------------------------------------------------------------------------
# Integrable Whitham modulation structs
# ---------------------------------------------------------------------------

"""
    KdVWhithamState{T<:AbstractFloat}

Local KdV Whitham modulation state parameterized by ordered Riemann invariants
`r1 ⩽ r2 ⩽ r3`, elliptic parameter `m`, wavenumber `k`, phase velocity `V`,
and characteristic velocities `(V1, V2, V3)` ([Gurevich and Pitaevskii (1974)](@cite:Gurevich1974);
[El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> kdv_whitham_speeds(0.0, 0.5, 1.0) isa KdVWhithamState
true
```
"""
struct KdVWhithamState{T <: AbstractFloat}
    r1::T
    r2::T
    r3::T
    m::T
    k::T
    V::T
    V1::T
    V2::T
    V3::T
end

"""
    KdVRiemannSolution{T<:AbstractFloat} <: AbstractRiemannSolution

Exact Gurevich–Pitaevskii dispersive Riemann solution for the Korteweg–de Vries
equation across a step from `u_left` to `u_right`
([Gurevich and Pitaevskii (1974)](@cite:Gurevich1974); [El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> kdv_riemann_solve(1.0, 0.0) isa KdVRiemannSolution
true
```
"""
struct KdVRiemannSolution{T <: AbstractFloat} <: AbstractRiemannSolution
    model::KdVModel{T}
    u_left::T
    u_right::T
    wave_type::Symbol
    s_minus::T
    s_plus::T
    k_minus::T
    a_plus::T
end

"""
    NLSWhithamState{T<:AbstractFloat}

Local defocusing NLS Whitham modulation state with ordered Riemann invariants
`r1 ⩽ r2 ⩽ r3 ⩽ r4`, elliptic parameter `m`, wavelength `L`, phase velocity `V`,
characteristic speeds `(V1, V2, V3, V4)`, and minimum trough density `rho_min`
([El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> nls_whitham_speeds(-1.0, -0.5, 0.5, 1.0) isa NLSWhithamState
true
```
"""
struct NLSWhithamState{T <: AbstractFloat}
    r1::T
    r2::T
    r3::T
    r4::T
    m::T
    L::T
    V::T
    V1::T
    V2::T
    V3::T
    V4::T
    rho_min::T
end

"""
    NLSRiemannSolution{T<:AbstractFloat} <: AbstractRiemannSolution

Complete six-regime Whitham modulation solution for the defocusing cubic NLS
Riemann problem, including intermediate shelf or periodic states and exact
cavitation (vacuum-point) diagnostics ([El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> nls_riemann_solve(1.0, 0.0, 0.5, 0.0) isa NLSRiemannSolution
true
```
"""
struct NLSRiemannSolution{T <: AbstractFloat} <: AbstractRiemannSolution
    model::DefocusingNLSModel{T}
    rho_left::T
    u_left::T
    rho_right::T
    u_right::T
    invariants_left::Tuple{T, T}
    invariants_right::Tuple{T, T}
    regime::Symbol
    rho_middle::T
    u_middle::T
    wave1_speeds::Tuple{T, T}
    wave2_speeds::Tuple{T, T}
    has_vacuum::Bool
    vacuum_xi::T
    cavitation_in_dsw::Bool
end

"""
    GardnerSector{T<:AbstractFloat}

Classification of a step `(u_left, u_right)` in the Gardner or modified KdV
equation across the non-convex flux inflection `C = 1 / (2 α)`
([Kamchatnov et al. (2012)](@cite:Kamchatnov2012); [El et al. (2017)](@cite:El2017)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> gardner_classify_step(0.0, 1.0) isa GardnerSector
true
```
"""
struct GardnerSector{T <: AbstractFloat}
    regime::Symbol
    branch::Symbol
    inflection::T
    crossing::Bool
    conjugate_left::T
    conjugate_right::T
    segments::Vector{Symbol}
end

"""
    GardnerRiemannSolution{T<:AbstractFloat} <: AbstractRiemannSolution

Exact leading-order Whitham modulation solution for the Gardner or modified KdV
step problem, covering cnoidal bores, rarefactions, kinks, trigonometric bores,
and double bores ([Kamchatnov et al. (2012)](@cite:Kamchatnov2012);
[El et al. (2017)](@cite:El2017)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> gardner_riemann_solve(0.0, 1.0) isa GardnerRiemannSolution
true
```
"""
struct GardnerRiemannSolution{T <: AbstractFloat} <: AbstractRiemannSolution
    model::AbstractScalarDispersiveModel
    u_left::T
    u_right::T
    sector::GardnerSector{T}
    edge_speeds::Vector{T}
    kink_speed::T
    amplitude::T
    join_state::T
end

"""
    BenjaminOnoDSWSolution{T<:AbstractFloat} <: AbstractRiemannSolution

Exact algebraic dispersive shock wave or rarefaction solution for the nonlocal
Benjamin–Ono equation ([Ono (1975)](@cite:Ono1975);
[Marchant and Smyth (2012)](@cite:Marchant2012)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> benjamin_ono_dsw(1.0, 0.0) isa BenjaminOnoDSWSolution
true
```
"""
struct BenjaminOnoDSWSolution{T <: AbstractFloat} <: AbstractRiemannSolution
    model::BenjaminOnoModel{T}
    u_left::T
    u_right::T
    wave_type::Symbol
    s_minus::T
    s_plus::T
    k_minus::T
    a_plus::T
end

# ---------------------------------------------------------------------------
# Non-convex dispersion & two-layer MCC structs
# ---------------------------------------------------------------------------

"""
    NonconvexDispersionRegime{T<:AbstractFloat}

Regime classification of a dispersive shock wave under non-convex fifth-order
Kawahara dispersion, recording the normalized jump `Delta`, exact inflection
wavenumber `k_z`, resonant Cherenkov wavenumber `k_r`, and diagnostic thresholds
`Δ_gnl = 1/4`, `Δ_kz = 27/80`, and `Δ_fold = 9/20`
([Sprenger and Hoefer (2017)](@cite:Sprenger2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> classify_nonconvex_dsw(KawaharaModel(), 0.0, -0.06) isa NonconvexDispersionRegime
true
```
"""
struct NonconvexDispersionRegime{T <: AbstractFloat}
    regime::Symbol
    dispersion_type::Symbol
    delta_normalized::T
    k_zero_dispersion::T
    k_resonant::T
    cg_resonant::T
    delta_gnl::T
    delta_kz::T
    delta_fold::T
    delta_tdsw_numeric::T
end

"""
    TDSWFrontSolution{T<:AbstractFloat} <: AbstractWavePhenomenon

Travelling dispersive shock wave (TDSW) rear-front solution of the Kawahara
equation satisfying the exact mean-flux identity `c = −Δ/2 − Var(F)/(2 Δ)`
and leading small-wave group velocity `c_g(k)` ([Sprenger and Hoefer (2017)](@cite:Sprenger2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> tdsw_front_solve(1.0) isa TDSWFrontSolution
true
```
"""
struct TDSWFrontSolution{T <: AbstractFloat} <: AbstractWavePhenomenon
    delta::T
    front_speed::T
    wavenumber::T
    amplitude::T
    variance::T
    leading_group_speed::T
    zero_energy_residual::T
    converged::Bool
end

"""
    KawaharaDSWResult{T<:AbstractFloat} <: AbstractDSWFit

Comprehensive non-convex Kawahara dispersive shock wave solution uniting the
simple-wave rationalized `(Q, P)` edge fit, Cherenkov radiation diagnostics,
regime classification, and optional TDSW front solution
([Sprenger and Hoefer (2017)](@cite:Sprenger2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> kawahara_dsw_solve(0.0, -0.06) isa KawaharaDSWResult
true
```
"""
struct KawaharaDSWResult{T <: AbstractFloat} <: AbstractDSWFit
    model::KawaharaModel{T}
    u_left::T
    u_right::T
    classification::NonconvexDispersionRegime{T}
    s_minus::T
    s_plus::T
    k_edge::T
    kappa_edge::T
    solitary_height::T
    tdsw_front::Union{Nothing, TDSWFrontSolution{T}}
end

"""
    CapillaryGravityDSWMap{T<:AbstractFloat}

Two-parameter classification grid across Bond number `Bo` and wave jump `Δ`,
mapping classical gravity DSWs, radiating DSWs, crossover DSWs, travelling DSWs,
and capillary DSWs across `Bo = 1/3` ([Iguchi (2007)](@cite:Iguchi2007);
[Sprenger and Hoefer (2017)](@cite:Sprenger2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> capillary_gravity_dsw_diagram([0.2, 0.4], [0.1]) isa CapillaryGravityDSWMap
true
```
"""
struct CapillaryGravityDSWMap{T <: AbstractFloat}
    bond_grid::Vector{T}
    jump_grid::Vector{T}
    regimes::Matrix{Symbol}
    euler_kz::Vector{T}
    poly_kz::Vector{T}
end

"""
    TwoLayerMCCBoreResult{T<:AbstractFloat} <: AbstractDSWFit

Internal undular bore edge fit for the rigid-lid two-layer Miyata–Choi–Camassa
system at interfacial tension `τ`, distinguishing low-tension gravity-type bores,
high-tension capillary-type bores, critical tension singularities, and solibores
([Choi and Camassa (1999)](@cite:Choi1999a); [Esler and Pearce (2011)](@cite:Esler2011)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> mcc_two_layer_bore(5/16, 1/4; tau = 0.05) isa TwoLayerMCCBoreResult
true
```
"""
struct TwoLayerMCCBoreResult{T <: AbstractFloat} <: AbstractDSWFit
    model::TwoLayerMCCModel{T}
    h_left::T
    v_left::T
    h_right::T
    v_right::T
    tension_regime::Symbol
    s_minus::T
    s_plus::T
    q_left::T
    q_right::T
    solitary_height::T
    tau_critical::T
    admissible::Bool
    notes::String
end

# ---------------------------------------------------------------------------
# Averaged Lagrangian & modulation stability structs
# ---------------------------------------------------------------------------

"""
    PeriodicWaveBranch{T<:AbstractFloat}

Fourier–Galerkin stationary periodic wave profile `u(θ)` of wavenumber `k`,
angular frequency `ω`, amplitude `a`, and mean level `b`, computed in generic
precision ([Luke (1966)](@cite:Luke1966); [Whitham (1974)](@cite:Whitham1974)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> solve_periodic_wave(KdVModel(), 1.0, 0.05) isa PeriodicWaveBranch
true
```
"""
struct PeriodicWaveBranch{T <: AbstractFloat}
    model::AbstractDispersiveModel
    k::T
    omega::T
    amplitude::T
    mean_level::T
    cosine_coeffs::Vector{T}
    residual::T
    converged::Bool
end

"""
    AveragedLagrangianEval{T<:AbstractFloat}

Evaluation of Whitham's phase-averaged Lagrangian `L̄(ω, k, a, b, γ, β)` together
with wave action density `A = ∂L̄/∂ω`, wave action flux `B = −∂L̄/∂k`,
mean-flow momenta `(P, Q)`, and second-derivative Hessian entries
([Whitham (1967a)](@cite:Whitham1967a); [Hayes (1973)](@cite:Hayes1973)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> averaged_lagrangian((w, k, a, b, g, bt) -> (w^2 - k^2 - 1.0) * a^2 / 4, 1.0, 0.5, 0.1; is_averaged = true) isa AveragedLagrangianEval
true
```
"""
struct AveragedLagrangianEval{T <: AbstractFloat}
    L_bar::T
    omega::T
    k::T
    amplitude::T
    action::T
    action_flux::T
    mean_momentum::T
    mean_flux::T
    L_ww::T
    L_wk::T
    L_kk::T
    L_a::T
end

"""
    WhithamModulationSystem{T<:AbstractFloat} <: AbstractModulationSystem

Quasilinear first-order Whitham modulation system `M p_t + N p_x = 0` obtained
by eliminating stationary profile variables from the averaged Lagrangian
([Whitham (1967a)](@cite:Whitham1967a); [Benzoni-Gavage et al. (2021)](@cite:Benzoni-Gavage2021)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> whitham_modulation_system((w, k) -> w^2 - k^2, 1.0, 0.5) isa WhithamModulationSystem
true
```
"""
struct WhithamModulationSystem{T <: AbstractFloat} <: AbstractModulationSystem
    M::Matrix{T}
    N::Matrix{T}
    parameters::Vector{T}
    with_mean::Bool
    det_M::T
end

"""
    ModulationStabilityResult{T<:AbstractFloat}

Hyperbolicity versus ellipticity classification of a Whitham modulation pencil
`det(N − λ M) = 0`, computed with generic-precision analytic or characteristic-polynomial
root isolation ([Lighthill (1965)](@cite:Lighthill1965); [Whitham (1974)](@cite:Whitham1974);
[Benzoni-Gavage et al. (2021)](@cite:Benzoni-Gavage2021)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> classify_modulation_stability(whitham_modulation_system((w, k) -> w^2 - k^2, 1.0, 0.5)) isa ModulationStabilityResult
true
```
"""
struct ModulationStabilityResult{T <: AbstractFloat}
    regime::Symbol
    characteristic_speeds::Vector{Complex{T}}
    max_growth_rate::T
    discriminant::T
    is_hyperbolic::Bool
    is_elliptic::Bool
    notes::String
end

"""
    GravityCapillaryStabilityPoint{T<:AbstractFloat}

Finite-depth capillary–gravity longitudinal modulational stability evaluation at
dimensionless depth `kh` and capillary parameter `z = τ k² / g = Bo (kh)²`,
using the corrected Djordjević–Redekopp coefficients and Wilton-ripple exclusion
([Whitham (1967)](@cite:Whitham1967); [Djordjević and Redekopp (1977)](@cite:Djordjevic1977);
[Hsiao and Maspero (2025)](@cite:Hsiao2025)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> capillary_gravity_stability(1.0, 0.1) isa GravityCapillaryStabilityPoint
true
```
"""
struct GravityCapillaryStabilityPoint{T <: AbstractFloat}
    kh::T
    z::T
    bond::T
    omega0::T
    phase_speed::T
    group_speed::T
    omega0_pp::T
    F::T
    G::T
    nu::T
    omega2::T
    product::T
    unstable::Bool
    near_resonance::Symbol
    wilton_z2::T
end

"""
    DjordjevicRedekoppDiagram{T<:AbstractFloat}

All five exact stability-boundary curves in the finite-depth capillary–gravity
`(kh, z)` plane: zero-nonlinearity curves 1 and 5 (`F − G = 0`), zero group
dispersion curve 2 (`H = 0`), second-harmonic Wilton resonance curve 3
(`z = s² / (3 − s²)`), and long–short resonance curve 4 (`c_g² = g h`)
([Djordjević and Redekopp (1977)](@cite:Djordjevic1977); [Hsiao and Maspero (2025)](@cite:Hsiao2025)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> djordjevic_redekopp_curves([1.0, 2.0]) isa DjordjevicRedekoppDiagram
true
```
"""
struct DjordjevicRedekoppDiagram{T <: AbstractFloat}
    kh_grid::Vector{T}
    curve1::Vector{T}
    curve2::Vector{T}
    curve3::Vector{T}
    curve4::Vector{T}
    curve5::Vector{T}
    gravity_threshold::T
end

"""
    ModulationBreakdownResult{T<:AbstractFloat}

Diagnostic for higher-order modulation breakdown at a flux fold (`B_k = −L_kk = 0`,
yielding KdV modulation) or characteristic coalescence (`det Hess L = 0`, yielding
two-way Boussinesq modulation) ([Bridges (2015)](@cite:Bridges2015);
[Bridges and Ratliff (2021)](@cite:Bridges2021)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> detect_modulation_breakdown((w, k) -> w^2 - k^2, 1.0, 0.5) isa ModulationBreakdownResult
true
```
"""
struct ModulationBreakdownResult{T <: AbstractFloat}
    breakdown_type::Symbol
    B_k::T
    B_kk::T
    det_hess::T
    L_ww::T
    L_wk::T
    coalescence_speed::T
    cubic_coeff::T
    is_simple::Bool
end

# ---------------------------------------------------------------------------
# Phenomena & PDE reference solver structs
# ---------------------------------------------------------------------------

"""
    SolitonInteractionResult{T<:AbstractFloat} <: AbstractWavePhenomenon

Outcome of a solitary wave traversing a dispersive shock wave or rarefaction
mean flow, reporting transmission versus trapping, transmitted amplitude, phase
or invariant values, and the method used ([El and Hoefer (2016)](@cite:El2016);
[Congy et al. (2025)](@cite:Congy2025)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> soliton_dsw_interaction(KdVModel(), 1.0, 0.0, 0.2) isa SolitonInteractionResult
true
```
"""
struct SolitonInteractionResult{T <: AbstractFloat} <: AbstractWavePhenomenon
    model::AbstractDispersiveModel
    interaction::Symbol
    method::Symbol
    transmitted::Bool
    a_in::T
    a_out::T
    u_in::T
    u_out::T
    invariant_in::T
    threshold_amplitude::T
    notes::String
end

"""
    ShoalingBoreResult{T<:AbstractFloat} <: AbstractWavePhenomenon

Adiabatic shoaling evolution of a weakly nonlinear undular bore over variable
depth `d(x)` using the El–Grimshaw–Tiong variable-coefficient KdV transformation
([El et al. (2012)](@cite:El2012)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> shoaling_undular_bore(0.1, x -> 1.0 - 0.01 * x, [0.0, 10.0, 20.0]) isa ShoalingBoreResult
true
```
"""
struct ShoalingBoreResult{T <: AbstractFloat} <: AbstractWavePhenomenon
    x::Vector{T}
    depth::Vector{T}
    T_coord::Vector{T}
    beta::Vector{T}
    leading_amplitude::Vector{T}
    background_amplitude::Vector{T}
    leading_shift::Vector{T}
    fission_onset::Bool
end

"""
    DispersivePistonResult{T<:AbstractFloat} <: AbstractWavePhenomenon

Unidirectional dispersive piston response generating an undular bore (compressive
piston) or dispersive rarefaction (receding piston) ([El et al. (2006)](@cite:El2006);
[El and Hoefer (2016)](@cite:El2016); [Gavrilyuk et al. (2016)](@cite:Gavrilyuk2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> dispersive_piston(SerreGreenNaghdiModel(), 0.2) isa DispersivePistonResult
true
```
"""
struct DispersivePistonResult{T <: AbstractFloat} <: AbstractWavePhenomenon
    model::AbstractDispersiveModel
    piston_velocity::T
    ambient_depth::T
    piston_depth::T
    wave_type::Symbol
    fit::Union{Nothing, AbstractDSWFit}
    s_minus::T
    s_plus::T
    a_leading::T
end

"""
    PDESimulationConfig{T<:AbstractFloat}(; N = 512, L = 120.0, t_end = 10.0, dt = 0.005, transition_width = 1.5, n_snapshots = 5, dealias = true)

Configuration for the built-in generic-precision Fourier pseudospectral
integrator used to benchmark modulation predictions directly against dispersive
PDE step evolutions ([El and Hoefer (2016)](@cite:El2016)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> cfg = PDESimulationConfig(N = 64, L = 40.0, t_end = 0.5, dt = 0.01); cfg.N
64
```
"""
struct PDESimulationConfig{T <: AbstractFloat}
    N::Int
    L::T
    t_end::T
    dt::T
    transition_width::T
    n_snapshots::Int
    dealias::Bool
    function PDESimulationConfig{T}(N::Int, L::T, t_end::T, dt::T,
                                    transition_width::T, n_snapshots::Int,
                                    dealias::Bool) where {T <: AbstractFloat}
        (N >= 16 && iseven(N)) || throw(ArgumentError("PDESimulationConfig requires an even grid size N ⩾ 16"))
        all(isfinite, (L, t_end, dt, transition_width)) ||
            throw(ArgumentError("PDESimulationConfig parameters must be finite"))
        L > zero(T) || throw(ArgumentError("Domain length L must be positive"))
        t_end >= zero(T) || throw(ArgumentError("Final time t_end must be nonnegative"))
        dt > zero(T) || throw(ArgumentError("Time step dt must be positive"))
        transition_width > zero(T) || throw(ArgumentError("transition_width must be positive"))
        n_snapshots >= 2 || throw(ArgumentError("n_snapshots must be at least 2"))
        return new{T}(N, L, t_end, dt, transition_width, n_snapshots, dealias)
    end
end
function PDESimulationConfig{T}(; N::Int = 512, L::Real = T(120), t_end::Real = T(10), dt::Real = T(5) / 1000, transition_width::Real = T(3) / 2, n_snapshots::Int = 5, dealias::Bool = true) where {T <: AbstractFloat}
    return PDESimulationConfig{T}(N, T(L), T(t_end), T(dt), T(transition_width), n_snapshots, dealias)
end
function PDESimulationConfig(; N::Int = 512, L::Real = 120.0, t_end::Real = 10.0,
                             dt::Real = 0.005, transition_width::Real = 1.5,
                             n_snapshots::Int = 5, dealias::Bool = true)
    T = _dh_promote_float(L, t_end, dt, transition_width)
    return PDESimulationConfig{T}(N, T(L), T(t_end), T(dt), T(transition_width), n_snapshots, dealias)
end

"""
    PDESimulationResult{T<:AbstractFloat} <: AbstractWavePhenomenon

Output of a pseudospectral dispersive step simulation, storing spatial grid `x`,
snapshot times `times`, primary field snapshots `profiles` (surface elevation `u`
or total depth `h` or squared modulus of `ψ`), secondary field snapshots `secondary`
(velocity `u` or phase velocity when applicable), and measured edge kinematics.

```jldoctest
julia> using DispersiveHydrodynamics

julia> simulate_dispersive_step(BBMModel(), 1.0, 0.0; config = PDESimulationConfig(N = 64, L = 40.0, t_end = 0.2, dt = 0.01, n_snapshots = 2)) isa PDESimulationResult
true
```
"""
struct PDESimulationResult{T <: AbstractFloat} <: AbstractWavePhenomenon
    model::AbstractDispersiveModel
    x::Vector{T}
    times::Vector{T}
    profiles::Vector{Vector{T}}
    secondary::Vector{Vector{T}}
    measured_s_minus::T
    measured_s_plus::T
    measured_a_peak::T
    step_position::T
end
