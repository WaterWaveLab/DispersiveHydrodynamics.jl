# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Use the precision of the model and the floating data. In particular an
# integer zero for a background current must not widen a Float32 problem.
_wave_type(m::AbstractDispersiveModel, xs...) =
    promote_type(typeof(getfield(m, 1)), map(typeof, xs)...)
function _wave_float(xs...)
    T = promote_type(map(typeof, xs)...)
    return T <: AbstractFloat ? T : _dh_promote_float(xs...)
end
function _wave_sign(family)
    family === :right && return 1
    family === :left && return -1
    throw(ArgumentError("family must be :right or :left"))
end
function _wave_check(xs...)
    all(isfinite, xs) || throw(ArgumentError("wave data must be finite"))
    return nothing
end
function _wave_state(m::AbstractScalarDispersiveModel, u::Real, ::Type{T}) where T
    v = T(u)
    _wave_check(v)
    m isa ConduitModel && v <= 0 && throw(DomainError(u, "area must be positive"))
    return v
end
function _wave_state(m::AbstractEulerianDispersiveModel, state::Tuple{Real,Real}, ::Type{T}) where T
    h, u = T.(state)
    _wave_check(h, u)
    if m isa Union{DefocusingNLSModel,SaturableNLSModel}
        h >= 0 || throw(DomainError(h, "density must be nonnegative"))
    elseif m isa TwoLayerMCCModel
        0 < h < 1 && abs(u) < 1 || throw(DomainError(state, "require 0 < h < 1 and |v| < 1"))
    else
        h > 0 || throw(DomainError(h, "water depth must be positive"))
    end
    return (h, u)
end
_wave_state(m, u, T) = throw(ArgumentError("expected a scalar or a pair appropriate to the model"))
_wave_data(m, u::Real, xs...) = _wave_state(m, u, _wave_type(m, u, xs...))
_wave_data(m, u::Tuple, xs...) = _wave_state(m, u, _wave_type(m, u..., xs...))
_wave_data(m, u, xs...) = throw(ArgumentError("invalid wave state"))
_reference_state(m::AbstractScalarDispersiveModel) = zero(_wave_type(m))
_reference_state(m::ConduitModel) = one(m.n)
_reference_state(m::AbstractEulerianDispersiveModel) = (one(_wave_type(m)), zero(_wave_type(m)))
_reference_state(m::FullEulerWaterModel) = (m.depth, zero(m.depth))
_reference_state(m::TwoLayerMCCModel) = (one(m.tau)/4, zero(m.tau))
_wave_default(m, u) = isnothing(u) ? _reference_state(m) : u

"""
    optimal_m3beta_model(T=Float64; gravity=one(T))

Match the Euler gravity dispersion through fourth order in depth times wavenumber.
The parameter is `b = 1/15 = β_DWW / 2` in the notation of
[Clamond et al. (2017)](@cite:Clamond2015c).

```jldoctest
julia> using DispersiveHydrodynamics

julia> optimal_m3beta_model(Float32).beta == 1f0 / 15
true
```
"""
optimal_m3beta_model(::Type{T}=Float64; gravity=one(T)) where {T<:AbstractFloat} =
    SerreGreenNaghdiModel{T}(T(gravity), one(T)/15)

"""
    bond_number(model)

Return the ratio of tension to hydrostatic restoring force at the reference
depth. This is the inverse Bond number convention of
[Carter and Rozman (2019)](@cite:Carter2019). Models without tension return zero.

```jldoctest
julia> using DispersiveHydrodynamics

julia> bond_number(WhithamModel(bond=0.25))
0.25
```
"""
bond_number(m::AbstractDispersiveModel) = zero(_wave_type(m))
bond_number(m::WhithamModel) = m.bond
bond_number(m::TwoLayerMCCModel) = m.tau
bond_number(m::FullEulerWaterModel) = m.surface_tension / (m.density*m.gravity*m.depth^2)

const _CubicFlux = Union{GardnerModel,ModifiedKdVModel}
const _Schrodinger = Union{DefocusingNLSModel,SaturableNLSModel}
const _WaterDepth = Union{FullEulerWaterModel,SerreGreenNaghdiModel}
const _SurfaceLaw = Union{FullEulerWaterModel,WhithamModel}
_wave_V(m::Union{KdVModel,BBMModel}, u) = m.linear_speed + m.nonlinearity*u
_wave_V(m::Union{KawaharaModel,BenjaminOnoModel}, u) = m.nonlinearity*u
_wave_V(m::GardnerModel, u) = m.linear_speed + 6u*(1-m.alpha*u)
_wave_V(m::ModifiedKdVModel, u) = 6m.sign*u^2
_wave_V(m::ConduitModel, u) = m.n*u^(m.n-1)
_wave_V(m::WhithamModel, u) = m.nonlinearity*u + (sqrt(m.gravity*m.depth) - m.frame_speed)
_wave_V(m::_WaterDepth, state, σ) = state[2] + σ*sqrt(m.gravity*state[1])
_wave_V(m::DefocusingNLSModel, state, σ) =
    2m.dispersion*state[2] + σ*sqrt(2m.dispersion*m.nonlinearity*state[1])
_wave_V(m::SaturableNLSModel, state, σ) = state[2] + σ*sqrt(state[1])/(1+m.gamma*state[1])
_wave_V(m::TwoLayerMCCModel, state, σ) = first(_mcc_phase_law(m, zero(state[1]), state, σ))
_wave_V(m::AbstractScalarDispersiveModel, u, σ) = _wave_V(m, u)

"""
    hyperbolic_speed(model, state; family=:right)

Return the long-wave characteristic speed [Hoefer (2014)](@cite:Hoefer2014).
Use a scalar background or a pair of depth and velocity, density and phase
gradient, or lower-layer depth fraction and shear. Select `:left` or `:right`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> hyperbolic_speed(SerreGreenNaghdiModel(), (4, 1); family=:left)
-1.0
```
"""
hyperbolic_speed(m::AbstractDispersiveModel, state; family=:right) =
    _wave_V(m, _wave_data(m, state), _wave_sign(family))

_wave_J(m::_WaterDepth, h) = 2sqrt(m.gravity*h)
_wave_J(m::DefocusingNLSModel, h) = 2sqrt(m.nonlinearity*h/(2m.dispersion))
_wave_J(m::SaturableNLSModel, h) = iszero(m.gamma) ? 2sqrt(h) :
    2atan(sqrt(m.gamma*h))/sqrt(typeof(h)(m.gamma))
_wave_invJ(m::_WaterDepth, j) = (j/2)^2/m.gravity
_wave_invJ(m::DefocusingNLSModel, j) = (j/2)^2*(2m.dispersion/m.nonlinearity)
function _wave_invJ(m::SaturableNLSModel, j)
    iszero(m.gamma) && return (j/2)^2
    a = j*sqrt(typeof(j)(m.gamma))/2
    a < typeof(j)(pi)/2 || throw(DomainError(j, "invariant exceeds the saturable range"))
    return tan(a)^2/m.gamma
end
function _mcc_boussinesq(m)
    m.boussinesq || isone(m.rho_ratio) ||
        throw(ArgumentError("the two-layer Riemann invariants require Boussinesq inertia"))
end

"""
    riemann_invariants(model, state)

Compute the ordered full invariants `(R_minus, R_plus)` of the dispersionless
system [El and Hoefer (2016)](@cite:El2016), [Esler and Pearce (2011)](@cite:Esler2011).
For cubic NLS these are `u ± 2√(qρ/(2p))` with phase gradient u. The NLS
Riemann solver uses half these values in normalized coordinates.

```jldoctest
julia> using DispersiveHydrodynamics

julia> riemann_invariants(DefocusingNLSModel(), (4, 1))
(-3.0, 5.0)
```
"""
function riemann_invariants(m::AbstractEulerianDispersiveModel, state)
    h, u = _wave_data(m, state)
    if m isa TwoLayerMCCModel
        _mcc_boussinesq(m)
        j = 2sqrt(h*(1-h)*(1-u^2))
        u *= 1-2h
    else
        j = _wave_J(m, h)
    end
    return (u-j, u+j)
end

"""
    state_from_invariants(model, R_minus, R_plus; shear_branch=false, reflected=false)

Invert the full invariants. The two-layer map of
[Esler and Pearce (2011)](@cite:Esler2011) loses the choice of dominant
variable and the joint sign of shear and depth contrast. Use `shear_branch`
when `|v| > |1−2h|`. The dominant variable is positive unless `reflected`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> state_from_invariants(SerreGreenNaghdiModel(), -2, 2)
(1.0, 0.0)
```
"""
function state_from_invariants(m::AbstractEulerianDispersiveModel, lo::Real, hi::Real;
                               shear_branch=false, reflected=false)
    T = _wave_type(m, lo, hi)
    l, r = T(lo), T(hi)
    _wave_check(l,r)
    l <= r || throw(DomainError((lo, hi), "expected ordered invariants"))
    if m isa TwoLayerMCCModel
        _mcc_boussinesq(m)
        max(abs(l),abs(r)) <= 1+8eps(T) || throw(DomainError((l,r), "expected |R±| ⩽ 1"))
        a = sqrt(max(zero(T), (1+l)*(1+r)))
        b = sqrt(max(zero(T), (1-l)*(1-r)))
        major = (reflected ? -1 : 1)*(a+b)/2
        minor = iszero(major) ? zero(T) : (l+r)/(2major)
        z, v = shear_branch ? (minor,major) : (major,minor)
        return ((1-z)/2,v)
    end
    return (_wave_invJ(m,(r-l)/2), (l+r)/2)
end

# The signed argument is k² for linear waves and −κ² for their exponential
# continuation. Store c, c_q and c_qq, so ω_kk = 2k(3c_q + 2q c_qq).
function _mcc_coeff(m, (h,v))
    # Depth-weighted pressure balance in the zero-volume-flux frame.
    r = m.boussinesq ? one(h) : m.rho_ratio
    l = 1-h
    u1, u2 = -h*v, l*v
    A, B = h*r, l
    a, b = A*l^2/3, B*h^2/3
    return (A+B, A*u1+B*u2, A*u1^2+B*u2^2-h*l,
            a+b, a*u1+b*u2, a*u1^2+b*u2^2-h*l*m.tau)
end
function _mcc_phase_law(m, q, state, σ)
    A,B,C,a,b,c = _mcc_coeff(m,state)
    D, P, Q = A+q*a, B+q*b, C+q*c
    disc = P^2-D*Q
    D > 0 && disc > 0 || throw(DomainError(q, "singular or nonreal two-layer branch"))
    root = σ*sqrt(disc)
    v = (P+root)/D
    vq = -(a*v^2-2b*v+c)/(2root)
    return (v,vq,-vq*(2*(a*v-b)+D*vq)/root)
end

function _sgn_shape(beta, X)
    γ = beta + one(X)/3
    n, d = 1+beta*X, 1+γ*X
    d > 0 || throw(DomainError(X, "the solitary tail reaches the Serre pole"))
    f = sqrt(n/d)
    df = -inv(6f*d^2)
    ddf = -df*(df/f+2γ/d)
    return (f, df, ddf)
end

# Evaluate tanh(x)/x at signed z=x². A power series from t' = 1−t²
# avoids subtracting nearly equal terms in the group and curvature limits.
function _water_shape(z::T, B) where T
    x = sqrt(abs(z))
    z < 0 && x >= T(pi)/2 && throw(DomainError(z, "reached the first tangent pole"))
    b = 1+B*z
    b > 0 || throw(DomainError(z, "capillary branch has reached its zero"))
    if abs(z) <= one(T)/32
        coeff = T[1, -one(T)/3, T(2)/15]
        for n in 3:512
            term = zero(T)
            for i in 1:n
                term -= coeff[i]*coeff[n+1-i]
            end
            term /= 2n+1
            push!(coeff,term)
            abs(n^2*term*z^(n-2)) <= eps(T) && break
        end
        t = dt = ddt = zero(T)
        for a in Iterators.reverse(coeff)
            ddt, dt, t = 2dt+z*ddt, t+z*dt, a+z*t
        end
    else
        t = (z > 0 ? tanh(x) : tan(x))/x
        dt = ((1-t)/z-t^2)/2
        ddt = -((3+2z*t)*dt+t^2)/(2z)
    end
    f = sqrt(b*t)
    df = (B*t+b*dt)/(2f)
    ddf = (2B*dt+b*ddt-2df^2)/(2f)
    return (f,df,ddf,t)
end
_water_bond(m::WhithamModel, h) = m.bond
_water_bond(m::FullEulerWaterModel, h) = m.surface_tension/(m.density*m.gravity*h^2)
# The identity 1-t = z(2t′+t²) removes the cancellation in (f-1)/z.
function _water_secant(z,B,f,df,t)
    dt = (2f*df-B*t)/(1+B*z)
    return (B*t-(2dt+t^2))/(1+f),dt
end
function _water_law(m, q, state, σ)
    h, u = m isa WhithamModel ? (m.depth, m.nonlinearity*state-m.frame_speed) : state
    s = m isa WhithamModel ? 1 : σ
    z, B = q*h^2, _water_bond(m,h)
    f,df,ddf,t = _water_shape(z,B)
    c = s*sqrt(m.gravity*h)
    # Near the long-wave speed, direct subtraction in a moving frame
    # would lose at least half the significant digits of the correction.
    phase = if m isa WhithamModel && abs(f-1) <= sqrt(eps(typeof(z)))
        _wave_V(m,state)+c*z*first(_water_secant(z,B,f,df,t))
    else
        u+c*f
    end
    return (phase, c*h^2*df, c*h^4*ddf)
end

_third(m::GardnerModel) = one(m.alpha)
_third(m::Union{KdVModel,ModifiedKdVModel}) = m.dispersion
_third(m::KawaharaModel) = m.third_order
function _phase_law(m::Union{KdVModel,_CubicFlux,KawaharaModel},q,u,σ)
    b = _third(m)
    d = m isa KawaharaModel ? m.fifth_order : zero(q)
    return (_wave_V(m,u)+q*(d*q-b), 2d*q-b, 2d)
end
_pole_factor(m::BBMModel,u) = m.dispersion
_pole_factor(m::ConduitModel,u) = u^(m.n-m.m)
function _phase_law(m::Union{BBMModel,ConduitModel},q,u,σ)
    d = _pole_factor(m,u)
    f = 1+d*q
    f > 0 || throw(DomainError(q,"the conjugate dispersion has reached a pole"))
    c = _wave_V(m,u)/f
    return (c,-c*d/f,2c*(d/f)^2)
end
_phase_law(m::TwoLayerMCCModel,q,u,σ) = _mcc_phase_law(m,q,u,σ)
_phase_law(m::_SurfaceLaw,q,u,σ) = _water_law(m,q,u,σ)
function _phase_law(m::SerreGreenNaghdiModel,q,(h,u),σ)
    f,df,ddf = _sgn_shape(m.beta,q*h^2)
    c = σ*sqrt(m.gravity*h)
    return (u+c*f, c*h^2*df, c*h^4*ddf)
end
_nls_p(m::DefocusingNLSModel) = m.dispersion
_nls_p(m::SaturableNLSModel) = one(m.gamma)/2
_nls_c2(m::DefocusingNLSModel,h) = 2m.dispersion*m.nonlinearity*h
_nls_c2(m::SaturableNLSModel,h) = h/(1+m.gamma*h)^2
function _phase_law(m::_Schrodinger,q,(h,u),σ)
    p = _nls_p(m)
    z = _nls_c2(m,h)+p^2*q
    z >= 0 || throw(DomainError(q,"a real dark solitary tail is required"))
    c = σ*sqrt(z)
    iszero(c) && return (2p*u,zero(z),zero(z))
    return (2p*u+c,p^2/(2c),-p^4/(4c^3))
end

function _spectrum(m,k,state,family,conjugate=false)
    σ = _wave_sign(family)
    _wave_check(k)
    u = _wave_data(m,state,k)
    w = typeof(first(u))(k)
    if m isa BenjaminOnoModel
        conjugate && throw(DomainError(k,"Benjamin–Ono waves have algebraic tails"))
        v = _wave_V(m,u)
        return (v-m.dispersion*abs(w), v-2m.dispersion*abs(w), -2m.dispersion*sign(w))
    end
    if iszero(w)
        v = _wave_V(m,u,σ)
        return (v,v,zero(v))
    end
    q = conjugate ? -w^2 : w^2
    c, d, dd = _phase_law(m,q,u,σ)
    return (c,c+2q*d,2w*(3d+2q*dd))
end


"""
    linear_frequency(model, k, state; family=:right)

Return the signed real frequency for the phase `kx−ωt`. The state is a scalar
or a pair as in `hyperbolic_speed`. The water wave symbols follow
[Trillo et al. (2016)](@cite:Trillo2016) and [Carter and Rozman (2019)](@cite:Carter2019).

```jldoctest
julia> using DispersiveHydrodynamics

julia> linear_frequency(KdVModel(), 2, 1)
4.0
```
"""
linear_frequency(m::AbstractDispersiveModel, k::Real, state; family=:right) =
    k*phase_speed(m,k,state; family)

"""
    phase_speed(model, k, state; family=:right)

Compute the phase speed with its continuous long-wave limit
[Whitham (1974)](@cite:Whitham1974).

```jldoctest
julia> using DispersiveHydrodynamics

julia> phase_speed(KdVModel(), 0, 1)
6.0
```
"""
phase_speed(m::AbstractDispersiveModel,k::Real,state; family=:right) =
    _spectrum(m,k,state,family)[1]

"""
    group_speed(model, k, state; family=:right)

Evaluate the analytical derivative of frequency at fixed background, the
harmonic edge velocity in [El (2005)](@cite:El2005).

```jldoctest
julia> using DispersiveHydrodynamics

julia> group_speed(KdVModel(), 2, 1)
-6.0
```
"""
group_speed(m::AbstractDispersiveModel,k::Real,state; family=:right) =
    _spectrum(m,k,state,family)[2]

"""
    dispersion_curvature(model, k, state; family=:right)

Evaluate the second wavenumber derivative [Hoefer (2014)](@cite:Hoefer2014).
At a cusp in group speed the value at zero denotes the symmetric limit.

```jldoctest
julia> using DispersiveHydrodynamics

julia> dispersion_curvature(KdVModel(), 2, 1)
-12.0
```
"""
dispersion_curvature(m::AbstractDispersiveModel,k::Real,state; family=:right) =
    _spectrum(m,k,state,family)[3]

"""
    conjugate_frequency(model, kappa, state; family=:right)

Compute the real continuation `−iω(iκ)` of [El (2005)](@cite:El2005).
A pole, a nonreal branch or an algebraic Benjamin–Ono tail raises `DomainError`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> conjugate_frequency(KdVModel(), 2, 0)
8.0
```
"""
conjugate_frequency(m::AbstractDispersiveModel,kappa::Real,state; family=:right) =
    kappa*solitary_speed(m,kappa,state; family)

"""
    solitary_speed(model, kappa, state; family=:right)

Return the conjugate phase speed including the zero-decay limit. The input
is the exponential decay rate [El and Hoefer (2016)](@cite:El2016).

```jldoctest
julia> using DispersiveHydrodynamics

julia> solitary_speed(KdVModel(), 2, 0)
4.0
```
"""
solitary_speed(m::AbstractDispersiveModel,kappa::Real,state; family=:right) =
    _spectrum(m,kappa,state,family,true)[1]

# For the standard conduit let u = log(P) and t = 1-exp(-u). The speed
# g = (2u-1+exp(-2u))/t² starts at 2. Evaluate g-2 and its derivative
# directly so even an excess of a few ulps can be inverted accurately.
function _conduit_crest(u::T) where T
    iszero(u) && return zero(T), T(2)/3
    t = -expm1(-u)
    if t < one(T)/4
        # Expanding u = -log(1-t) leaves a series with positive terms.
        power = t
        excess = zero(T)
        for j in 1:precision(T)
            term = 2power/(j+2)
            excess += term
            term <= eps(T)*excess && break
            power *= t
        end
    else
        excess = 2*(u-t)/t^2 - 1
    end
    return excess, 2*(1-(1-t)*excess/t)
end

function _conduit_logcrest(v::T) where T
    # Since g(u) > 2u-1, the large-crest asymptote brackets the root.
    target = v-2
    lo, hi = zero(T), (v+1)/2
    hi > log(floatmax(T)) && return T(Inf)
    u = min(hi, 3target/2)
    for _ in 1:8
        excess, slope = _conduit_crest(u)
        residual = excess-target
        abs(residual) <= 4eps(T)*target && return u
        if residual > 0
            hi = u
        else
            lo = u
        end
        next = u-residual/slope
        lo < next < hi || break
        u = next
    end
    return _dh_brent(x -> first(_conduit_crest(x))-target,lo,hi;max_iter=92)
end

# General powers use the same logarithmic coordinate. For a small crest
# integrate the two binomial series after removing their common double zero.
function _conduit_general_crest(m,u::T) where T
    iszero(u) && return T(m.n)
    n, p = T(m.n), T(m.n)+T(m.m)
    if u < log1p(one(T)/8)
        x = expm1(u)
        # The integrands are [(1+x)^n−1](1+x)^(-p) and x(1+x)^(-p).
        f, g, b = one(T),one(T),one(T)
        num = den = zero(T)
        for j in 1:2048
            f *= (n-p-j+1)/j
            g *= (1-p-j)/j
            term = (f-g)*b/(j+1)
            num += term
            j > 1 && abs(term) < eps(T)*abs(num) && break
            b *= x
        end
        b = one(T)
        for j in 0:2048
            den += b/(j+2)
            abs(b) <= eps(T) && break
            b *= x*(-p-j)/(j+1)
        end
        return num/den
    end
    primitive(t) = iszero(t) ? u : expm1(t*u)/t
    return (primitive(1-T(m.m))-primitive(1-p))/(primitive(2-p)-primitive(1-p))
end
function _sat_relative_sq(h,a,g)
    x = g*a/(1+g*h)
    # The bracket is (−log(1−x)−x)/x² even at vanishing saturation.
    if x < one(h)/8
        b = one(h)/2
        t = x
        for n in 3:2048
            b += t/n
            abs(t) <= eps(typeof(h)) && break
            t *= x
        end
    else
        b = (-log1p(-x)-x)/x^2
    end
    return 2*(h-a)*b/(1+g*h)^2
end
function _sol_amp(m::ConduitModel,s,h,σ)
    T = typeof(h)
    v = s/h^(m.n-1)
    v >= m.n || throw(DomainError(s,"the crest must outrun long waves"))
    v == m.n && return zero(T)
    if m.n == 2 && m.m == 1
        u = _conduit_logcrest(v)
    else
        limit = log(floatmax(T))
        hi = one(T)
        residual(x) = _conduit_general_crest(m,x)-v
        while residual(hi) < 0
            hi >= limit && return T(Inf)
            hi = min(2hi,limit)
        end
        u = _dh_brent(residual,zero(T),hi;max_iter=100)
    end
    isfinite(u) || return T(Inf)
    excess = expm1(u)
    h > 1 && excess > floatmax(T)/h && return T(Inf)
    return h*excess
end
_sol_amp(m::Union{KdVModel,BBMModel},s,u,σ) = 3*(s-_wave_V(m,u))/m.nonlinearity
_sol_amp(m::BenjaminOnoModel,s,u,σ) = 4*(s-_wave_V(m,u))/m.nonlinearity
function _sol_amp(m::_CubicFlux,s,u,σ)
    α = m isa GardnerModel ? m.alpha : -m.sign
    j = m isa GardnerModel ? 1-2α*u : -2α*u
    δ = s-_wave_V(m,u)
    iszero(δ) && return zero(u)
    δ/_third(m) > 0 || throw(DomainError(s,"no exponential tail on this branch"))
    rad = j^2-α*δ
    rad >= 0 || throw(DomainError(s,"no real solitary crest"))
    return δ/(j+copysign(sqrt(rad),j))
end
function _sol_amp(m::SerreGreenNaghdiModel,s,(h,u),σ)
    F = (s-u)^2/(m.gravity*h)
    F >= 1-16eps(typeof(h)) || throw(DomainError(s,"an elevation must be supercritical"))
    m.beta*F^2 < one(h)/3+m.beta || throw(DomainError(s,"the smooth crest has reached its limit"))
    return h*max(zero(h),F-1)
end
function _sol_amp(m::_Schrodinger,s,(h,u),σ)
    v2 = (s-2*_nls_p(m)*u)^2
    c2 = _nls_c2(m,h)
    v2 <= c2*(1+16eps(typeof(h))) || throw(DomainError(s,"dark solitons are subsonic"))
    v2 >= c2 && return zero(h)
    iszero(v2) && return h
    m isa DefocusingNLSModel && return h*(1-v2/c2)
    return _dh_brent(a -> _sat_relative_sq(h,a,m.gamma)-v2,zero(h),h)
end
function _sol_amp(m::TwoLayerMCCModel,s,(h,v),σ)
    _mcc_boussinesq(m)
    C = s-v*(1-2h)
    H = h*(1-h)
    b = 2C*v-(1-v^2)*(1-2h)
    c = C^2-H*(1-v^2)
    D = b^2-4c
    D >= -32eps(typeof(h)) || throw(DomainError(s,"no real internal solitary wave"))
    roots = ((-b+sqrt(max(zero(h),D)))/2,(-b-sqrt(max(zero(h),D)))/2)
    valid = filter(a -> 0 < h+a < 1 && σ*(C+v*a) >= 0, roots)
    isempty(valid) && throw(DomainError(s,"the solitary crest leaves the layer"))
    return argmin(abs,valid)
end
function _sol_amp(m::Union{KawaharaModel,_SurfaceLaw},s,u,σ)
    if m isa KawaharaModel && iszero(m.fifth_order)
        return 3*(s-_wave_V(m,u))/m.nonlinearity
    end
    throw(DomainError(s,"a nonlinear profile is needed to infer this amplitude from speed"))
end

"""
    solitary_amplitude(model, speed, state; family=:right)

Return signed displacement, or positive density deficit for a dark soliton.
The crest laws follow [Lowman and Hoefer (2013)](@cite:Lowman2013),
[El et al. (2007)](@cite:El2007) and [Clamond et al. (2017)](@cite:Clamond2015c).
The Benjamin–Ono width depends on dispersion, while its height is four times
the excess speed divided by nonlinearity [Marchant and Smyth (2012)](@cite:Marchant2012).
A profile-dependent height or a nonsmooth Serre crest raises `DomainError`.
The conduit law uses the logarithm of the crest ratio. A ratio beyond
the representable range gives a positive infinite excess.

```jldoctest
julia> using DispersiveHydrodynamics

julia> solitary_amplitude(KdVModel(), 4, 0)
2.0
```
"""
function solitary_amplitude(m::AbstractDispersiveModel,s::Real,state; family=:right)
    _wave_check(s)
    u = _wave_data(m,state,s)
    return _sol_amp(m,typeof(first(u))(s),u,_wave_sign(family))
end

function _surface_inflection(B::T) where T
    0 < B < one(T)/3 || return T(NaN)
    function f(x)
        _,d,dd,_ = _water_shape(x^2,B)
        return 3d+2x^2*dd
    end
    return _dh_brent(f,zero(T),max(T(4),2/sqrt(B)))
end
function _mcc_zero(m,state,σ)
    T = typeof(state[1])
    # Locate the first regular root on the connected real branch.
    f(q) = begin
        _,d,dd = _mcc_phase_law(m,q,state,σ)
        3d+2q*dd
    end
    a = zero(T)
    fa = f(a)
    iszero(fa) && return T(NaN)
    for j in -6:50
        b = T(2)^j
        fb = try
            f(b)
        catch e
            e isa DomainError || rethrow()
            break
        end
        signbit(fa) != signbit(fb) && return sqrt(_dh_brent(f,a,b))
        a, fa = b, fb
    end
    return T(NaN)
end

"""
    zero_dispersion_wavenumber(model, state=nothing; family=:right)

Find a positive inflection or return typed `NaN`. For the capillary law solve
`2FF″−F′²=0` after removing the zero at the origin
[Sprenger and Hoefer (2017)](@cite:Sprenger2016).

```jldoctest
julia> using DispersiveHydrodynamics

julia> zero_dispersion_wavenumber(BBMModel()) ≈ sqrt(3)
true
```
"""
function zero_dispersion_wavenumber(m::AbstractDispersiveModel,state=nothing; family=:right)
    σ = _wave_sign(family)
    u = _wave_data(m,_wave_default(m,state))
    T = typeof(first(u))
    if m isa KawaharaModel
        b, d = T(m.third_order), T(m.fifth_order)
        b*d > 0 && return sqrt(3b/(10d))
    elseif m isa Union{ConduitModel,BBMModel}
        return sqrt(T(3)/_pole_factor(m,u))
    elseif m isa SerreGreenNaghdiModel && m.beta > 0
        b = T(m.beta)
        g = b+one(T)/3
        return sqrt((1+sqrt(1+3g/b))/g)/u[1]
    elseif m isa _SurfaceLaw
        h = m isa WhithamModel ? T(m.depth) : u[1]
        return _surface_inflection(T(_water_bond(m,h)))/h
    elseif m isa TwoLayerMCCModel
        return _mcc_zero(m,u,σ)
    end
    return T(NaN)
end

"""
    is_convex_dispersion(model, state; k_min=0, k_max=2, family=:right)

Test fixed nonzero curvature on a positive band, excluding the origin
[El and Hoefer (2016)](@cite:El2016). Both signs of curvature are allowed.

```jldoctest
julia> using DispersiveHydrodynamics

julia> is_convex_dispersion(BBMModel(), 0)
false
```
"""
function is_convex_dispersion(m::AbstractDispersiveModel,state; k_min=0,k_max=2,family=:right)
    _wave_check(k_min,k_max)
    0 <= k_min < k_max || throw(DomainError((k_min,k_max),"require 0 ⩽ k_min < k_max"))
    kz = zero_dispersion_wavenumber(m,state; family)
    k_min <= kz <= k_max && return false
    d = try
        dispersion_curvature(m,k_max,state; family)
    catch err
        m isa TwoLayerMCCModel && err isa DomainError || rethrow()
        return false
    end
    return isfinite(d) && !iszero(d)
end

"""
    is_convex_flux(model, u_left, u_right)
    is_convex_flux(model, state_left, state_right; family=:right)

Test for genuine nonlinearity throughout the closed interval between states.
The Gardner and modified KdV inflections follow
[Kamchatnov et al. (2012)](@cite:Kamchatnov2012). For a two-layer simple
wave, the characteristic field loses genuine nonlinearity at
`1−2h = σv` in the variables of [Esler and Pearce (2011)](@cite:Esler2011).
A zero-density end state loses strict hyperbolicity.

```jldoctest
julia> using DispersiveHydrodynamics

julia> is_convex_flux(GardnerModel(), 0, 1)
false
```
"""
function is_convex_flux(m::AbstractScalarDispersiveModel,l::Real,r::Real)
    a,b = _wave_data(m,l,r),_wave_data(m,r,l)
    m isa GardnerModel && return (1-2m.alpha*a)*(1-2m.alpha*b)>0
    m isa ModifiedKdVModel && return a*b>0
    return true
end
function is_convex_flux(m::AbstractEulerianDispersiveModel,l::Tuple,r::Tuple;family=:right)
    σ = _wave_sign(family)
    a,u = _wave_data(m,l,r...)
    b,v = _wave_data(m,r,l...)
    if m isa TwoLayerMCCModel
        _mcc_boussinesq(m)
        return (1-2a-σ*u)*(1-2b-σ*v)>0
    end
    return a>0 && b>0
end


function _water_resonances(m,s::T,u,σ) where T
    h,offset = m isa WhithamModel ? (T(m.depth),m.nonlinearity*u-m.frame_speed) : u
    B = T(_water_bond(m,h))
    y = (m isa WhithamModel ? 1 : σ)*(s-offset)/sqrt(m.gravity*h)
    roots = T[]
    y > 0 || return roots
    f(x) = first(_water_shape(x^2,B))-y
    if iszero(B)
        y < 1 && push!(roots,_dh_brent(f,zero(T),2/y^2)/h)
        return roots
    end
    hi = max(T(4),2/sqrt(B),2y^2/B)
    xmin = B < one(T)/3 ? _dh_brent(x -> _water_shape(x^2,B)[2], zero(T),hi) : zero(T)
    gap = f(xmin)
    gap > 0 && return roots
    if xmin > 0 && y < 1
        push!(roots,_dh_brent(f,zero(T),xmin)/h)
    end
    gap < 0 && push!(roots,_dh_brent(f,xmin,hi)/h)
    return roots
end

"""
    resonant_wavenumber(model, speed, state=nothing; family=:right)

Find all isolated positive wavenumbers whose phase speed matches the specified
speed. A resonance alone does not determine the direction of radiation
[Sprenger and Hoefer (2017)](@cite:Sprenger2016). The default is zero current
at reference depth, unit density or area, or a resting quarter layer.

```jldoctest
julia> using DispersiveHydrodynamics

julia> only(resonant_wavenumber(KawaharaModel(), 0))
1.0
```
"""
function resonant_wavenumber(m::AbstractDispersiveModel,speed::Real,state=nothing; family=:right)
    _wave_check(speed)
    σ = _wave_sign(family)
    u = _wave_data(m,_wave_default(m,state),speed)
    T = typeof(first(u))
    s = T(speed)
    v = _wave_V(m,u,σ)
    m isa _SurfaceLaw && return _water_resonances(m,s,u,σ)
    roots = T[]
    function insert_q(q)
        q > 0 && isfinite(q) && push!(roots,sqrt(q))
    end
    if m isa KawaharaModel && !iszero(m.fifth_order)
        b,d = T(m.third_order),T(m.fifth_order)
        disc = b^2 + 4d*(s-v)
        if disc >= 0
            a = (b+copysign(sqrt(disc),b))/2
            insert_q(a/d)
            !iszero(a) && !iszero(disc) && insert_q((v-s)/a)
        end
    elseif m isa Union{KdVModel,_CubicFlux,KawaharaModel}
        insert_q((v-s)/_third(m))
    elseif m isa BenjaminOnoModel
        k = (v-s)/m.dispersion
        k > 0 && push!(roots,k)
    elseif m isa Union{ConduitModel,BBMModel}
        !iszero(s) && insert_q((v-s)/(s*_pole_factor(m,u)))
    elseif m isa SerreGreenNaghdiModel
        h,U = u
        z = (s-U)^2/(m.gravity*h)
        den = (m.beta+one(T)/3)*z-m.beta
        σ*(s-U)>0 && den>0 && insert_q((1-z)/(h^2*den))
    elseif m isa _Schrodinger
        p = _nls_p(m)
        y = σ*(s-2p*u[2])
        y > 0 && insert_q((y^2-_nls_c2(m,u[1]))/p^2)
    elseif m isa TwoLayerMCCModel
        A,B,C,a,b,c = _mcc_coeff(m,u)
        d = a*s^2-2b*s+c
        if !iszero(d)
            q = -(A*s^2-2B*s+C)/d
            σ*((A+q*a)*s-B-q*b) > 0 && insert_q(q)
        end
    end
    return unique!(sort!(roots))
end
