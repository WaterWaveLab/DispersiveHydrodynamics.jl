# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Numerical coefficients and defaults follow the precision of the arguments.
_al_type(xs...) = _dh_promote_float(first(promote(xs...)))

"""
    lighthill_criterion(omega0_pp, omega2)

Test the longitudinal sideband criterion of [Lighthill (1965)](@cite:Lighthill1965).
Use the second wavenumber derivative at fixed physical parameters and the
frequency shift per squared cosine amplitude, including the induced mean.
A zero product needs a higher order test.

```jldoctest
julia> using DispersiveHydrodynamics

julia> lighthill_criterion(-2.0, 0.5)
(product = -1.0, unstable = true, regime = :unstable)
```
"""
function lighthill_criterion(omega0_pp::Real, omega2::Real)
    product = omega0_pp * omega2
    isfinite(product) || throw(DomainError(product, "The Lighthill product must be finite"))
    return (; product, unstable = product < 0,
            regime = product < 0 ? :unstable : product > 0 ? :stable : :marginal)
end

function _al_gravity_polynomial(x)
    s = tanh(x)
    v = 1 - s^2
    D = 4s*x - (s + x*v)^2
    return x * (9s^4 - 10s^2 + 9) * D - 8s^3 * (D + (s + 2x*v)^2)
end

"""
    finite_depth_bf_threshold(::Type{T} = Float64)

Return the positive critical `kh` for infinitesimal gravity waves. The
mean-flow correction in equations (57) and (58) of [Whitham (1967)](@cite:Whitham1967)
changes sign relative to the fixed-mean Stokes shift. The zero of their sum
separates shallow stable waves from deep waves with the instability of
[Benjamin and Feir (1967)](@cite:Benjamin1967a).

```jldoctest
julia> using DispersiveHydrodynamics

julia> round(finite_depth_bf_threshold(); digits = 10)
1.3627827567
```
"""
function finite_depth_bf_threshold(::Type{T} = Float64) where {T <: AbstractFloat}
    return _dh_brent(_al_gravity_polynomial, T(13)/10, T(14)/10; rtol = eps(T))
end

# Compute 1 - tanh(x)/x and xv/s - 1 without subtracting nearby numbers.
# The two series sum cosh(x) - sinh(x)/x and sinh(2x)/(2x) - 1.
function _al_depth(x::T) where {T}
    s = tanh(x)
    v = 1 - s^2
    S = s/x
    if x < one(T)/2
        a, b = x^2/6, 2x^2/3
        u, w = 2a, b
        j = 1
        while b > eps(T)*w
            j += 1
            a *= x^2 / (2j*(2j+1))
            b *= 4x^2 / (2j*(2j+1))
            u += 2j*a
            w += b
        end
        loss, t = u/cosh(x), -w/(1+w)
    else
        loss, t = 1-S, x*v/s-1
    end
    # With y = z/(1+z), the group velocity is c_p (r + y).
    r = 1 + t/2
    delta0 = loss - S*t*(1 + t/4)
    curvature = t^2 + 4x*s*(1+t)
    return (; s, v, S, loss, t, r, delta0, curvature)
end

function _al_water_args(x, g, h)
    all(v -> isfinite(v) && v > 0, (x, g, h)) ||
        throw(DomainError((x, g, h), "Require positive finite kh, gravity and depth"))
end

"""
    whitham_gravity_modulation(kh; gravity = 1, depth = 1)

Evaluate the finite-depth gravity-wave coefficients of [Whitham (1967)](@cite:Whitham1967).
The argument `kh` is dimensionless and positive. The fixed-mean coefficient
`D0` becomes `X` after the packet induces a mean level and current. The
frequency correction for surface amplitude `a` is `omega2 * a²`. Its deep-water
limit is `√g k^(5/2) / 2`, as follows by expanding the squared frequency in
[Whitham (1974)](@cite:Whitham1974), equation (16.101).

Near the critical value `kh ≈ 1.3627827567`, cancellation between the
two contributions makes the sign of `omega2` (ω₂) unreliable. Use
`capillary_gravity_stability(kh, zero(kh)).near_resonance` to detect
the guarded `:zero_nonlinearity` region.

```jldoctest
julia> using DispersiveHydrodynamics

julia> (whitham_gravity_modulation(1.0).unstable, whitham_gravity_modulation(2.0).unstable)
(false, true)
```
"""
function whitham_gravity_modulation(kh::Real; gravity::Real = 1, depth::Real = 1)
    T = _al_type(kh, gravity, depth)
    x, g, h = T(kh), T(gravity), T(depth)
    _al_water_args(x, g, h)
    d = _al_depth(x)
    k, s = x/h, d.s
    c_p = sqrt(g*h*d.S)
    omega0, c_g = k*c_p, c_p*d.r
    D0 = (9s^4 - 10s^2 + 9)/(8s^3)
    X = D0 - (1 + (2d.r - one(T)/2)^2*d.S/d.delta0)/x
    omega0_pp = -c_p*d.curvature/(4k)
    omega2 = g*k^2*X/(2c_p)
    return (; X, D0, omega0, c_p, c_g, omega0_pp, omega2, unstable = X > 0)
end

"""
    wilton_resonance_bond(kh; harmonic = 2)

Solve `n ω(k) = ω(n k)` for the carrier parameter `z = σ k²/(ρ g)` at
integer `n ⩾ 2`. The depth Bond number is `z/(kh)²` and tends to one third
as `kh` decreases to zero. The second harmonic gives curve three of
[Djordjević and Redekopp (1977)](@cite:Djordjevic1977). The higher resonances
are given by [Hsiao and Maspero (2025)](@cite:Hsiao2025), equation (1.4).

```jldoctest
julia> using DispersiveHydrodynamics

julia> round(wilton_resonance_bond(1.0); digits = 6)
0.239683
```
"""
function wilton_resonance_bond(kh::Real; harmonic::Integer = 2)
    T = _dh_promote_float(kh)
    x, n = T(kh), T(harmonic)
    isfinite(x) && x >= 0 || throw(DomainError(x, "Require finite kh ⩾ 0"))
    harmonic >= 2 || throw(DomainError(harmonic, "Require harmonic ⩾ 2"))
    iszero(x) && return zero(T)
    s = tanh(x)
    harmonic == 2 && return s^2/(3-s^2)
    if n*x < one(T)/2
        d, dn = _al_depth(x), _al_depth(n*x)
        return (dn.loss - d.loss)/(n^2*dn.S - d.S)
    end
    sn = tanh(n*x)
    return (n*s - sn)/(n*(n*sn-s))
end

# Dimensionless delta is (gh - C²)/(gh). The scaled H is H/(s² q²).
function _al_coefficients(d, z)
    q = 1 + z
    y = z/q
    s2 = d.s^2
    R = s2 - z*(3-s2)
    H = (12 + 4d.t - 4y)*y - d.curvature
    delta = d.delta0 - z*d.S*(d.r^2 + 2d.r + y)
    RF = d.v*(9-s2) + z*(3-s2)*(7-s2) + s2*(8-3y)*R
    deltaG = 8*(d.S + d.S*(d.r+y)*d.v*q + d.v^2*q/4)
    return (; R, H, delta, RF, deltaG)
end

"""
    capillary_gravity_stability(kh, z; gravity = 1, depth = 1, check_harmonics = 8)

Classify infinitesimal longitudinal sidebands for `kh > 0` and
`z = σ k²/(ρ g) ⩾ 0`. The returned `bond` is `z/(kh)²`. The potential
coefficient `nu` of [Djordjević and Redekopp (1977)](@cite:Djordjevic1977)
uses `2/(1+z)` in (2.12) and `gh/(4 C²)` in (2.17) for group speed `C`.
The conversion to elevation amplitude gives `omega2 = (g(1+z)/(2ω))² nu`,
consistent with [Hsiao and Maspero (2025)](@cite:Hsiao2025).

Read `near_resonance` before interpreting `unstable`. A harmonic or long-wave
resonance invalidates the scalar test and gives `NaN` for the shift. A zero
of dispersion or nonlinearity needs a higher order test. The harmonic search
runs through the supplied upper bound, always checking the second harmonic.

```jldoctest
julia> using DispersiveHydrodynamics

julia> capillary_gravity_stability(1.0, wilton_resonance_bond(1.0)).near_resonance
:wilton_2
```
"""
function capillary_gravity_stability(kh::Real, z::Real; gravity::Real = 1, depth::Real = 1,
                                     check_harmonics::Integer = 8)
    T = _al_type(kh, z, gravity, depth)
    x, z, g, h = T(kh), T(z), T(gravity), T(depth)
    _al_water_args(x, g, h)
    isfinite(z) && z >= 0 || throw(DomainError(z, "Require finite z ⩾ 0"))
    check_harmonics >= 0 || throw(DomainError(check_harmonics, "Negative harmonic limit"))
    d = _al_depth(x)
    a = _al_coefficients(d, z)
    q, k = 1+z, x/h
    c = sqrt(g*h*d.S*q)
    C, omega = c*(d.r+z/q), c*k
    pp = c*a.H/(4k)
    z2 = wilton_resonance_bond(x)
    tol = 32eps(T)
    near(u, v) = abs(u-v) <= tol*max(abs(u),abs(v))
    wilton = near(z, z2)
    long = abs(a.delta) <= tol*d.delta0
    F = wilton ? T(NaN) : a.RF/a.R
    G = long ? T(NaN) : a.deltaG/a.delta
    flag = wilton ? :wilton_2 : long ? :long_short : :none
    if flag === :none && z > 0
        for n in 3:check_harmonics
            n*z > 1 + tol && break
            if near(z, wilton_resonance_bond(x; harmonic = n))
                flag = :wilton_higher
                break
            end
        end
    end
    nu = flag === :none ? k^4*(F-G)/(4omega) : T(NaN)
    omega2 = (g*q/(2omega))^2*nu
    if flag === :none
        if abs(a.H) <= tol*d.curvature
            flag = :zero_dispersion
        else
            # At small depths the nonlinearity zero approaches the Wilton
            # pole. Assess the residual of the cleared equation, accounting
            # for the cancellation in both R and the long-wave denominator.
            scale = abs(a.RF)*(d.delta0 + abs(a.delta)) +
                    abs(a.deltaG)*(d.s^2 + abs(a.R))
            if abs(a.RF*a.delta - a.deltaG*a.R) <= tol*scale
                flag = :zero_nonlinearity
            end
        end
    end
    product = pp*omega2
    return GravityCapillaryStabilityPoint{T}(x, z, z/x^2, omega, c, C, pp, F, G, nu,
        omega2, product, flag === :none && product < 0, flag, z2)
end

# Evaluate the cleared quartic q² R delta (F - G) in factored form. Never
# evaluate the quotient across a pole or interpret a sign jump as a zero.
function _al_boundaries(x::T, critical) where {T}
    _al_water_args(x, one(T), one(T))
    d = _al_depth(x)
    u = 3 + d.t
    y = d.curvature/(2*(u + sqrt(u^2 - d.curvature)))
    z2 = y/(1-y)
    z3 = wilton_resonance_bond(x)
    b = d.S*d.r*(d.r + 2) - d.delta0
    c = d.S*(d.r + 1)^2
    disc = sqrt(b^2 + 4c*d.delta0)
    z4 = b > 0 ? 2d.delta0/(b + disc) : (disc-b)/(2c)
    function numerator(z)
        a = _al_coefficients(d, z)
        return (1+z)^2*(a.RF*a.delta - a.deltaG*a.R)
    end
    # Small depths can collapse two separate boundaries to one floating value.
    z1 = T(NaN)
    if x < critical
        z1 = numerator(zero(T)) >= 0 ? zero(T) :
             numerator(z3) <= 0 ? z3 : _dh_brent(numerator, zero(T), z3; rtol = eps(T))
    end
    high = 2*(one(T)+z4)
    while numerator(high) > 0
        high *= 2
        isfinite(high) || throw(OverflowError("Could not bracket the upper stability curve"))
    end
    z5 = _dh_brent(numerator, max(z4, one(T)/2), high; rtol = eps(T))
    return z1, z2, z3, z4, z5
end

"""
    djordjevic_redekopp_curves(kh_grid)

Return the five boundaries of [Djordjević and Redekopp (1977)](@cite:Djordjevic1977)
in the carrier variable `z`, in the order of the positive depth samples.
Curves one and five solve the pole-cleared nonlinear equation with the
mean-flow correction of [Hsiao and Maspero (2025)](@cite:Hsiao2025).
Curve one is `NaN` at and above the gravity threshold. Curves two, three
and four mark zero group dispersion, second-harmonic resonance and equality
of group and shallow-water speeds. The deep asymptote of curve five is
`kh = 9z/4 − 35/4 + O(1/z)`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> d = djordjevic_redekopp_curves([1.0, 2.0]);

julia> round.(d.curve5; digits = 6)
2-element Vector{Float64}:
 2.264536
 3.741021
```
"""
function djordjevic_redekopp_curves(kh_grid)
    grid = collect(kh_grid)
    grid isa AbstractVector{<:Real} && !isempty(grid) ||
        throw(ArgumentError("Supply a nonempty vector of positive depths"))
    T = _dh_promote_float(grid)
    xs = T.(grid)
    critical = finite_depth_bf_threshold(T)
    curves = ntuple(_ -> similar(xs), 5)
    for i in eachindex(xs)
        z = _al_boundaries(xs[i], critical)
        for j in 1:5
            curves[j][i] = z[j]
        end
    end
    return DjordjevicRedekoppDiagram{T}(xs, curves..., critical)
end

# For a scalar conservation law write the flux as c u + q u² + r u³.
# The same symbols supply the Fourier-space time integration extension.
_al_flux(m::KdVModel, T) = (T(m.linear_speed), T(m.nonlinearity)/2, zero(T))
_al_flux(m::BBMModel, T) = (T(m.linear_speed), T(m.nonlinearity)/2, zero(T))
_al_flux(m::GardnerModel, T) = (T(m.linear_speed), T(3), -2T(m.alpha))
_al_flux(m::ModifiedKdVModel, T) = (zero(T), zero(T), 2T(m.sign))
_al_flux(m::Union{KawaharaModel,BenjaminOnoModel}, T) = (zero(T), T(m.nonlinearity)/2, zero(T))
_al_flux(m::WhithamModel, T) = (-T(m.frame_speed), T(m.nonlinearity)/2, zero(T))

_al_symbol(m::Union{KdVModel,ModifiedKdVModel}, k::T) where {T} = -T(m.dispersion)*k^2
_al_symbol(::GardnerModel, k) = -k^2
_al_symbol(::BBMModel, k) = zero(k)
_al_symbol(m::KawaharaModel, k::T) where {T} = k^2*(T(m.fifth_order)*k^2-T(m.third_order))
_al_symbol(m::BenjaminOnoModel, k::T) where {T} = -T(m.dispersion)*abs(k)
function _al_symbol(m::WhithamModel, k::T) where {T}
    x = T(m.depth)*k
    return sqrt(T(m.gravity)*T(m.depth)*(1+T(m.bond)*x^2)*(iszero(x) ? one(T) : tanh(x)/x))
end
_al_mass(::AbstractScalarDispersiveModel, k) = one(k)
_al_mass(m::BBMModel, k::T) where {T} = 1 + T(m.dispersion)*k^2

# A fixed cosine coefficient removes the amplitude freedom. Divide through by
# that coefficient analytically so the system also has a regular linear limit.
function _al_basis(k::T, modes) where {T}
    n = 4modes + 1
    C, S = Matrix{T}(undef,n,modes), Matrix{T}(undef,n,modes)
    for j in 1:modes, i in 1:n
        S[i,j], C[i,j] = sincos(2T(pi)*mod((i-1)*j,n)/n)
    end
    return (; C, S, K = T[j*k for j in 1:modes], weight = T(2)/n)
end

function _al_project(mat, vals, w)
    return w .* (transpose(mat)*vals)
end

function _al_modes(u, m)
    v = u[1:m]
    v[1] = one(eltype(v))
    return v
end

function _al_profile(m::AbstractScalarDispersiveModel, k::T, a, b, grid) where {T}
    c, q, r = _al_flux(m,T)
    linear = T[c + 2q*b + 3r*b^2 + _al_symbol(m,j) for j in grid.K]
    mass = T[_al_mass(m,j) for j in grid.K]
    function residual(u)
        v = _al_modes(u, length(linear))
        Y = grid.C*v
        nonlinear = @. a*Y^2*(q + 3r*b + r*a*Y)
        return (linear .- u[1].*mass).*v .+ _al_project(grid.C, nonlinear, grid.weight)
    end
    u = zeros(T, length(linear))
    u[1] = linear[1]/mass[1]
    return u, residual
end

function _al_fields(grid, v)
    return grid.C*v, -(grid.S*(grid.K.*v)), -(grid.C*(grid.K.^2 .* v))
end

# The co-moving mass flux is -c b. The integration constant in Bernoulli's
# equation drops out under projection on the nonconstant cosine modes.
function _al_profile(m::Union{SerreGreenNaghdiModel,DefocusingNLSModel}, k::T, a, b, grid) where {T}
    b > 0 || throw(DomainError(b, "Mean depth or density must be positive"))
    u = zeros(T, length(grid.K))
    if m isa SerreGreenNaghdiModel
        g, beta = T(m.gravity), T(m.beta)
        gamma = one(T)/3 + beta
        u[1] = sqrt(g*b*(1 + beta*(k*b)^2)/(1 + gamma*(k*b)^2))
    else
        p, q = T(m.dispersion), T(m.nonlinearity)
        u[1] = sqrt(2p*q*b + (p*k)^2)
    end
    function residual(z)
        Y, Yx, Yxx = _al_fields(grid, _al_modes(z, length(grid.K)))
        H = b .+ a.*Y
        if m isa SerreGreenNaghdiModel
            # Equation (44) of Clamond, Dutykh and Mitsotakis, with beta = β/2.
            Fr2 = z[1]^2/(g*b)
            R = @. (1/b - Fr2*(H+b)/(2H^2))*Y +
                gamma*Fr2*(b/H)^2*(H*Yxx - a*Yx^2/2) - beta*(H/b)*(H*Yxx + a*Yx^2)
        else
            # Eliminate the phase gradient c(1-b/H)/(2p) from the phase equation.
            R = @. (q - z[1]^2*(H+b)/(4p*H^2))*Y - p*(Yxx/2 - a*Yx^2/(4H))/H
        end
        return _al_project(grid.C, R, grid.weight)
    end
    return u, residual
end

function _al_profile(m::FullEulerWaterModel, k::T, a, b, grid) where {T}
    g, d, tau = T(m.gravity), T(m.depth)+b, T(m.surface_tension)/T(m.density)
    d > 0 || throw(DomainError(d, "The mean fluid depth must be positive"))
    M = length(grid.K)
    u = zeros(T, 2M)
    u[1] = sqrt((g + tau*k^2)*tanh(k*d)/k)
    u[M+1] = u[1]/tanh(k*d)
    # Store the horizontal velocity amplitudes at the mean surface. The
    # two exponentials implement the bottom condition without cosh overflow.
    bottom = exp.((-2d).*grid.K)
    function residual(z)
        Y, Yx, Yxx = _al_fields(grid, _al_modes(z,M))
        U, V = zero(Y), zero(Y)
        for j in 1:M
            factor = z[M+j]/(1+bottom[j])
            for i in eachindex(Y)
                up = exp(grid.K[j]*a*Y[i])
                down = bottom[j]/up
                U[i] += factor*(up+down)*grid.C[i,j]
                V[i] += factor*(up-down)*grid.S[i,j]
            end
        end
        kinematic = @. (a*U-z[1])*Yx - V
        bernoulli = @. -z[1]*U + a*(U^2+V^2)/2 + g*Y - tau*Yxx/((1+(a*Yx)^2)*sqrt(1+(a*Yx)^2))
        return vcat(_al_project(grid.C, bernoulli, grid.weight),
                    _al_project(grid.S, kinematic, grid.weight))
    end
    return u, residual
end

# A purely imaginary perturbation extracts the Jacobian of these analytic
# residuals without subtracting two nearly equal real projections.
function _al_jacobian(f, u::Vector{T}) where {T}
    J = Matrix{T}(undef,length(u),length(u))
    z = complex.(u)
    for j in eachindex(u)
        h = eps(T)*max(one(T),abs(u[j]))
        z[j] = complex(u[j], h)
        J[:,j] = imag.(f(z)) ./ h
        z[j] = complex(u[j])
    end
    return J
end

"""
    solve_periodic_wave(model, k, amplitude; modes = 16, mean_level, tol = nothing)

Solve the travelling-wave equations by damped Newton iteration in the
phase `θ = kx − ωt` with `k > 0`. Reconstruct the profile as `mean_level`
plus the sum of `cosine_coeffs[n] cos(nθ)` for `1 ⩽ n ⩽ modes`.
The signed first coefficient equals `amplitude`. The residual measures the
largest projected equation after division by amplitude. Refine the mode
count separately to check truncation error.

For the equations of [Korteweg and de Vries (1895)](@cite:Korteweg1895),
[Benjamin et al. (1972)](@cite:Benjamin1972a), [Kawahara (1972)](@cite:Kawahara1972)
and [Kamchatnov et al. (2012)](@cite:Kamchatnov2012), the field is the scalar
variable with default mean zero. For [Clamond et al. (2017)](@cite:Clamond2015c)
and the defocusing Schrödinger equation of [El and Hoefer (2016)](@cite:El2016)
it is total depth or density, with default mean one and zero mean mass flux.
For the free surface of [Luke (1967)](@cite:Luke1967) it is elevation with
default mean zero and no imposed current. The potential and elevation modes
satisfy the kinematic and capillary Bernoulli conditions simultaneously.
Check `converged` before use, especially near harmonic resonance.

```jldoctest
julia> using DispersiveHydrodynamics

julia> w = solve_periodic_wave(KdVModel(), 1.0, 0.05; modes = 8);

julia> (w.converged, w.cosine_coeffs[1], w.omega < 0)
(true, 0.05, true)
```
"""
function solve_periodic_wave(model::AbstractDispersiveModel, k::Real, amplitude::Real;
                             modes::Integer = 16,
                             mean_level::Real = model isa Union{SerreGreenNaghdiModel,DefocusingNLSModel} ? 1 : 0,
                             tol = nothing)
    model isa Union{KdVModel,BBMModel,GardnerModel,ModifiedKdVModel,KawaharaModel,
                    SerreGreenNaghdiModel,DefocusingNLSModel,FullEulerWaterModel} ||
        throw(ArgumentError("No periodic profile equations for $(typeof(model))"))
    T = _al_type(k,amplitude,mean_level)
    k, a, b = T(k), T(amplitude), T(mean_level)
    modes >= 1 || throw(ArgumentError("Require at least one cosine mode"))
    all(isfinite,(k,a,b)) && k > 0 || throw(DomainError((k,a,b), "Require finite data and k > 0"))
    grid = _al_basis(k,modes)
    u, f = _al_profile(model,k,a,b,grid)
    atol = isnothing(tol) ? 64eps(T)*max(one(T),abs(u[1])) : T(tol)
    isfinite(atol) && atol > 0 || throw(DomainError(atol, "Require a positive finite tolerance"))
    d = model isa FullEulerWaterModel ? T(model.depth)+b :
        model isa Union{SerreGreenNaghdiModel,DefocusingNLSModel} ? b : T(Inf)
    function physical(z)
        !isfinite(d) && return true
        return minimum(d .+ a.*(grid.C*_al_modes(z,modes))) > 0
    end
    physical(u) || throw(DomainError(amplitude,"Initial profile reaches zero depth or density"))
    R = f(u)
    err = maximum(abs,R)
    for _ in 1:30
        err <= atol && break
        step = try
            _dh_linear_solve(_al_jacobian(f,u), R)
        catch ex
            ex isa SingularException || rethrow()
            break
        end
        accepted = false
        for _ in 1:16
            candidate = u .- step
            if physical(candidate)
                trial = f(candidate)
                normtrial = maximum(abs,trial)
                if normtrial < err
                    u, R, err = candidate, trial, normtrial
                    accepted = true
                    break
                end
            end
            step ./= 2
        end
        accepted || break
    end
    return PeriodicWaveBranch{T}(model, k, k*u[1], a, b, a.*_al_modes(u,modes), err, err <= atol)
end

function _al_finite(x)
    isfinite(x) || throw(DomainError(x, "The Lagrangian and its derivatives must be finite"))
    return x
end

# Extrapolate centered differences at h, 2h and 3h through order six.
# Balance h^6 against eps/h^order, scaling each coordinate separately.
_al_step(x::T, order) where {T} = max(one(T),abs(x))*eps(T)^(one(T)/(6+order))
_al_extrapolate(f,h) = _al_finite((15f(h) - 6f(2h) + f(3h))/10)
function _al_first(f, x, i)
    g(t) = f(Base.setindex(x, x[i]+t, i))
    return _al_extrapolate(h -> (g(h)-g(-h))/(2h), _al_step(x[i],1))
end

function _al_second(f, x, i, j)
    hi, hj = _al_step(x[i],2), _al_step(x[j],2)
    if i == j
        y = f(x)
        g(t) = f(Base.setindex(x, x[i]+t, i)) - y
        return _al_extrapolate(h -> (g(h)+g(-h))/h^2, hi)
    end
    function cross(h)
        p, q = h*hi, h*hj
        xp = Base.setindex(x,x[i]+p,i)
        xm = Base.setindex(x,x[i]-p,i)
        diff(v) = f(Base.setindex(v,x[j]+q,j)) - f(Base.setindex(v,x[j]-q,j))
        return (diff(xp) - diff(xm))/(4p*q)
    end
    return _al_extrapolate(cross, one(hi))
end

function _al_third(f, omega, k, c)
    h = _al_step(k,3)
    !iszero(c) && (h = min(h, _al_step(omega,3)/abs(c)))
    diff(t) = f(omega+c*t,k+t) - f(omega-c*t,k-t)
    return _al_extrapolate(t -> (diff(2t)-2diff(t))/(2t^3), h)
end

"""
    averaged_lagrangian(L, omega, k, a; mean_level = 0, gamma = 0, beta = 0,
                         quad_nodes = 64, is_averaged = false)

Evaluate the mean action density and derivatives in the phase convention
`θ = kx − ωt` of [Whitham (1967)](@cite:Whitham1967a) and
[Hayes (1973)](@cite:Hayes1973). Supply either a density
`L(θ, ω, k, a, b, γ, β)` or its six-argument phase average without `θ`.
If both signatures exist, set `is_averaged = true` to use the second.
The potential gradient is `β` and its time derivative is `−γ`.

The periodic trapezoidal rule samples one period without duplicating its
endpoint. Refine `quad_nodes` to resolve higher harmonics. Sixth-order
centered differences give `action = L_ω`, `action_flux = −L_k`,
`mean_momentum = L_γ` and `mean_flux = −L_β` at fixed profile parameters.
Every quadrature and difference sample must be finite, or the call raises
a `DomainError`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> L(θ, ω, k, a, b, γ, β) = a^2 * (ω^2-k^2) * sin(θ)^2 / 2;

julia> v = averaged_lagrangian(L, 2.0, 1.0, 1.0);

julia> isapprox(v.action, 1.0) && isapprox(v.action_flux, 0.5)
true
```
"""
function averaged_lagrangian(L, omega::Real, k::Real, a::Real; mean_level::Real = 0,
                             gamma::Real = 0, beta::Real = 0, quad_nodes::Integer = 64,
                             is_averaged::Bool = false)
    T = _al_type(omega,k,a,mean_level,gamma,beta)
    x = T.((omega,k,a,mean_level,gamma,beta))
    all(isfinite,x) || throw(DomainError(x,"Require finite wave parameters"))
    quad_nodes > 0 || throw(ArgumentError("Require a positive quadrature size"))
    integrate = !is_averaged && applicable(L,zero(T),x...)
    integrate || applicable(L,x...) ||
        throw(ArgumentError("Expected a seven-argument density or six-argument phase average"))
    phase = 2T(pi)/quad_nodes
    function f(v)
        integrate || return _al_finite(T(L(v...)))
        total, correction = zero(T), zero(T)
        for j in 0:(quad_nodes-1)
            y = _al_finite(T(L(phase*j,v...))) - correction
            next = total + y
            correction = (next-total) - y
            total = next
        end
        return _al_finite(total/quad_nodes)
    end
    return AveragedLagrangianEval{T}(f(x), x[1], x[2], x[3], _al_first(f,x,1),
        -_al_first(f,x,2), _al_first(f,x,5), -_al_first(f,x,6),
        _al_second(f,x,1,1), _al_second(f,x,1,2), _al_second(f,x,2,2), _al_first(f,x,3))
end

# Indices in the unreduced argument list are (ω,k,a,b,γ,β). Form all partial
# derivatives at fixed arguments before applying the implicit function theorem.
function _al_stationary(f, x, rows, cols)
    T = eltype(x)
    F(v) = T[_al_first(f,v,i) for i in rows]
    J(v) = T[_al_second(f,v,i,j) for i in rows, j in cols]
    R = F(x)
    tol = 8eps(T)/_al_step(one(T),1)
    for _ in 1:40
        err = maximum(abs,R)
        err <= tol*max(one(T),abs(f(x))) && return x, J(x)
        dz = _al_finite.(_dh_linear_solve(J(x), R))
        accepted = false
        for _ in 1:14
            trial = x
            for (index,j) in enumerate(cols)
                trial = Base.setindex(trial,x[j]-dz[index],j)
            end
            residual = F(trial)
            if maximum(abs,residual) < err
                x, R = trial, residual
                accepted = true
                break
            end
            dz ./= 2
        end
        accepted || break
    end
    throw(ArgumentError("Stationarity did not converge. Supply z0 near a regular branch."))
end

"""
    whitham_modulation_system(L, p; with_mean = false, z0 = nothing)
    whitham_modulation_system(L_reduced, omega, k)

Construct `M p_t + N p_x = 0` as in [Whitham (1967)](@cite:Whitham1967a).
Supply `L(ω,k,a)` or `L(ω,k,a,b,γ,β)` for `p = [k,a]` and use `z0` to
select a root of `L_a = 0`. With `p = [k,a,β,γ]` and `with_mean = true`
use the six-argument form and an initial pair `z0 = (ω,b)` for the equations
`L_a = L_b = 0`. The default initial frequency is `k` for nonzero `k`,
otherwise one. The default mean is zero.

Differentiate the densities `(k,L_ω,β,L_γ)` and fluxes `(ω,−L_k,γ,−L_β)`
along the stationary branch using a linear solve for each parameter.
The first two rows suffice without a mean. A singular stationary Jacobian
requires new coordinates, for example action near zero amplitude.
The two-scalar call uses a fully reduced density in `(ω,k)`
and returns a pencil in coordinates `[k,ω]`.
Nonfinite samples or derivatives raise a `DomainError`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = whitham_modulation_system((ω,k) -> (ω^2-4k^2)/2, 0.0, 0.0);

julia> s.N[2,1] ≈ 4 && s.M[2,2] ≈ 1
true
```
"""
function whitham_modulation_system(L, p::Union{AbstractVector,Tuple}; with_mean::Bool = false,
                                   z0 = nothing)
    n = with_mean ? 4 : 2
    length(p) == n || throw(DimensionMismatch("Expected $n parameters"))
    T = _al_type(p...)
    k, a = T(p[1]), T(p[2])
    beta, gamma = with_mean ? (T(p[3]),T(p[4])) : (zero(T),zero(T))
    if isnothing(z0)
        omega, b = iszero(k) ? one(T) : k, zero(T)
    elseif z0 isa Real && !with_mean
        omega, b = T(z0), zero(T)
    else
        length(z0) == n÷2 || throw(DimensionMismatch("Expected $(n÷2) stationary coordinates"))
        omega, b = T(first(z0)), with_mean ? T(last(z0)) : zero(T)
    end
    x = (omega,k,a,b,gamma,beta)
    all(isfinite,x) || throw(DomainError(x,"Require finite starting data"))
    full = applicable(L,x...)
    full || (!with_mean && applicable(L,omega,k,a)) ||
        throw(ArgumentError("Expected L(ω,k,a,b,γ,β) or L(ω,k,a) without a mean"))
    f(v) = _al_finite(T(full ? L(v...) : L(v[1],v[2],v[3])))
    rows, cols = with_mean ? ((3,4),(1,4)) : ((3,),(1,))
    indices = with_mean ? (2,3,6,5) : (2,3)
    x, J = _al_stationary(f,x,rows,cols)
    M, N = zeros(T,n,n), zeros(T,n,n)
    M[1,1] = one(T)
    if with_mean
        M[3,3] = N[3,4] = one(T)
    end
    for (l,j) in enumerate(indices)
        dz = _al_finite.(_dh_linear_solve(J, T[-_al_second(f,x,i,j) for i in rows]))
        function total(i)
            d = _al_second(f,x,i,j)
            for (r,s) in enumerate(cols)
                d += _al_second(f,x,i,s)*dz[r]
            end
            return _al_finite(d)
        end
        N[1,l] = dz[1]
        M[2,l], N[2,l] = total(1), -total(2)
        if with_mean
            M[4,l], N[4,l] = total(5), -total(6)
        end
    end
    return WhithamModulationSystem{T}(M,N,T[p...],with_mean,_al_pencil(M,N)[end])
end

function _al_hessian(L, omega, k)
    T = _al_type(omega,k)
    x = (T(omega),T(k))
    all(isfinite,x) || throw(DomainError(x,"Require finite frequency and wavenumber"))
    f(v) = _al_finite(T(L(v...)))
    return _al_second(f,x,1,1), _al_second(f,x,1,2), _al_second(f,x,2,2)
end

function whitham_modulation_system(L, omega::Real, k::Real)
    ww, wk, kk = _al_hessian(L,omega,k)
    T = typeof(ww)
    M = T[1 0; wk ww]
    N = T[0 1; -kk -wk]
    return WhithamModulationSystem{T}(M,N,T[k,omega],false,ww)
end

"""
    detect_modulation_breakdown(L_reduced, omega, k; tol = nothing)

Test a reduced phase average at fixed frequency and wavenumber. A stationary
characteristic satisfies `B_k = −L_kk = 0`. It is simple when `L_ωk ≠ 0`,
and a quadratic fold also needs `B_kk ≠ 0` [Bridges (2015)](@cite:Bridges2015).
A double characteristic instead satisfies `det Hess L = 0` with speed
`c = −L_ωk/L_ωω`. The field `cubic_coeff` is `(∂k+c∂ω)³L`
[Bridges and Ratliff (2021)](@cite:Bridges2021). The speed and directional
derivative are undefined when the time coefficient vanishes. A double
speed, including zero, takes precedence over a simple stationary speed.
When the required nonlinear coefficient vanishes, the result is
`:degenerate_coalescence` or `:degenerate_fold`, respectively.
The labels identify candidate reductions. The dispersive coefficient
requires the underlying wave equations.

Use nondimensional coordinates. The optional `tol` is relative. Divide
the Hessian by its largest absolute entry before testing entries and its
determinant. Test the cubic terms against the scales of the second and
third derivatives. The returned derivatives retain their original units.
Nonfinite samples or derivatives raise a `DomainError`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> detect_modulation_breakdown((ω,k) -> ω*k+k^3/6, 0.0, 0.0).breakdown_type
:flux_fold_kdv
```
"""
function detect_modulation_breakdown(L, omega::Real, k::Real; tol = nothing)
    ww, wk, kk = _al_hessian(L,omega,k)
    T = typeof(ww)
    rtol = isnothing(tol) ? max(one(T)/10^7, 64eps(T)^(T(2)/3)) : T(tol)
    isfinite(rtol) && rtol >= 0 || throw(DomainError(rtol,"Invalid breakdown tolerance"))
    S = max(abs(ww),abs(wk),abs(kk))
    hww, hwk, hkk = iszero(S) ? (ww,wk,kk) : (ww/S,wk/S,kk/S)
    det_h = hww*hkk - hwk^2
    c = abs(hww) > rtol ? -wk/ww : T(NaN)

    # Polarize the cubic using the two axes and the directions (±1,1).
    # Evaluate the moving coefficient along (c,1) to avoid cancellation
    # between the separately differenced partial derivatives.
    w, q = T(omega), T(k)
    f(u,v) = _al_finite(T(L(u,v)))
    kkk = _al_third(f,w,q,zero(T))
    www = _al_third((u,v) -> f(v,u),q,w,zero(T))
    plus = _al_third(f,w,q,one(T))
    minus = _al_third(f,w,q,-one(T))
    wwk = _al_finite(((plus+minus)/2 - kkk)/3)
    wkk = _al_finite(((plus-minus)/2 - www)/3)
    cubic = isfinite(c) ? _al_third(f,w,q,c) : T(NaN)

    simple = true
    kind = if abs(det_h) <= rtol && abs(hww) > rtol
        simple = false
        a = abs(c)
        scale = max(S*(1+a)^3, abs(www)*a^3 + 3abs(wwk)*a^2 + 3abs(wkk)*a + abs(kkk))
        abs(cubic) > rtol*scale ? :coalescence_boussinesq : :degenerate_coalescence
    elseif abs(hkk) <= rtol
        simple = abs(hwk) > rtol
        scale = max(S,abs(www),abs(wwk),abs(wkk),abs(kkk))
        simple && abs(kkk) > rtol*scale ? :flux_fold_kdv : :degenerate_fold
    else
        det_h < -rtol ? :hyperbolic : :elliptic
    end
    return ModulationBreakdownResult{T}(kind,-kk,-kkk,det_h*S*S,ww,wk,c,cubic,simple)
end

# For larger systems use the trace recursion on the polynomial matrix
# A = N - λ M itself. Each B[j] stores the coefficient of λ^(j-1).
# This avoids an exponential table of minors and never forms an inverse.
function _al_trace_pencil(M::Matrix{T}, N) where {T}
    n = size(M,1)
    B = [Matrix{T}(I,n,n)]
    coeff = zeros(T,n+1)
    for i in 1:n
        AB = [zeros(T,n,n) for _ in 1:(i+1)]
        for j in 1:i
            AB[j] .+= N*B[j]
            AB[j+1] .-= M*B[j]
        end
        for j in 1:(i+1)
            coeff[j] = -tr(AB[j])/i
            for r in 1:n
                AB[j][r,r] += coeff[j]
            end
        end
        B = AB
    end
    return isodd(n) ? -coeff : coeff
end

# Expand det(N - λ M) in ascending powers by allocating one column per row.
# A subset stores the signed minors for all permutations of its columns.
function _al_pencil(M::Matrix{T}, N::Matrix{T}) where {T}
    n = size(M,1)
    size(M) == size(N) == (n,n) || throw(DimensionMismatch("Expected matching square matrices"))
    n >= 1 || throw(ArgumentError("The modulation pencil cannot be empty"))
    all(isfinite,M) && all(isfinite,N) || throw(DomainError((M,N),"Nonfinite pencil entry"))
    n > 4 && return _al_trace_pencil(M,N)
    minor = zeros(T,n+1,1<<n)
    minor[1,1] = one(T)
    for mask in 1:((1<<n)-1)
        i = count_ones(mask)
        for j in 1:n
            bit = 1 << (j-1)
            iszero(mask & bit) && continue
            s = isodd(count_ones(mask >> j)) ? -one(T) : one(T)
            prev = (mask ⊻ bit)+1
            for r in 1:i
                term = s*minor[r,prev]
                minor[r,mask+1] += N[i,j]*term
                minor[r+1,mask+1] -= M[i,j]*term
            end
        end
    end
    return minor[:,end]
end

# Compute det(τ I - C) in ascending powers after centering and scaling.
# The trace recurrence only multiplies numerical matrices.
function _al_characteristic(C::Matrix{T}) where {T}
    n = size(C,1)
    n == 2 && return T[C[1,1]*C[2,2]-C[1,2]*C[2,1], -tr(C), 1]
    p = zeros(T,n+1)
    p[end] = one(T)
    B = copy(C)
    for i in 1:n
        a = -tr(B)/i
        p[end-i] = a
        i == n && break
        for j in 1:n
            B[j,j] += a
        end
        B = C*B
    end
    return p
end

function _al_quadratic(c::Vector{T}) where {T}
    d, b, a = c
    D = b^2 - 4a*d
    if abs(D) <= 8eps(T)*(b^2 + abs(4a*d))
        return fill(complex(-b/(2a)),2), zero(T)
    elseif D < 0
        z = complex(-b/(2a),sqrt(-D)/(2abs(a)))
        return Complex{T}[conj(z),z], D
    end
    q = -(b + copysign(sqrt(D),b))/2
    return Complex{T}[q/a,d/q], D
end

function _al_root_radius(c::Vector{T}) where {T}
    n = length(c)-1
    # Twice the largest rescaled coefficient bounds every root.
    return 2maximum(abs(c[j]/c[end])^(one(T)/(n+1-j)) for j in 1:n)
end

# The derivative partitions the real axis into intervals of monotonicity.
# A critical point which is also a root inherits one additional multiplicity.
function _al_real_roots(c::Vector{T}) where {T}
    n = length(c)-1
    n == 1 && return T[-c[1]/c[2]]
    if n == 2
        roots, disc = _al_quadratic(c)
        return disc < 0 ? T[] : sort!(real.(roots))
    end
    dc = T[i*c[i+1] for i in 1:n]
    critical = _al_real_roots(dc)
    radius = _al_root_radius(c)
    iszero(radius) && return zeros(T,n)
    roots = T[]
    f(x) = evalpoly(x,c)
    absolute = abs.(c)
    left, atroot = -radius, false
    j = 1
    while j <= length(critical)+1
        last = j > length(critical)
        right = last ? radius : critical[j]
        start = j
        j += 1
        while j <= length(critical) && critical[j] == right
            j += 1
        end
        nearzero = !last && abs(f(right)) <= 4n*eps(T)*evalpoly(abs(right),absolute)
        if nearzero
            append!(roots,fill(right,j-start+1))
        elseif !atroot && signbit(f(left)) != signbit(f(right))
            push!(roots,_dh_brent(f,left,right; rtol = eps(T), max_iter = 1024))
        end
        left, atroot = right, nearzero
    end
    return roots
end

# Newton polishing is accepted only if the residual decreases.
function _al_polish(z,c,dc)
    for _ in 1:12
        v, d = evalpoly(z,c), evalpoly(z,dc)
        (iszero(v) || iszero(d)) && break
        y = z - v/d
        isfinite(y) && abs(evalpoly(y,c)) < abs(v) || break
        z = y
    end
    return z
end

# Aberth corrections on a rotated circle avoid conjugate starting points.
# A collision or a stalled iteration falls back to real-root isolation.
function _al_aberth(c::Vector{T}) where {T}
    n = length(c)-1
    dc = T[i*c[i+1] for i in 1:n]
    radius = one(T) + maximum(abs,c)
    roots = Complex{T}[radius*cis(2T(pi)*(j+one(T)/7)/n) for j in 1:n]
    for _ in 1:512
        done = true
        for i in eachindex(roots)
            z = roots[i]
            v = evalpoly(z,c)
            iszero(v) && continue
            interaction = zero(z)
            for j in eachindex(roots)
                j == i && continue
                z == roots[j] && return nothing
                interaction += inv(z-roots[j])
            end
            d = evalpoly(z,dc) - v*interaction
            iszero(d) && return nothing
            step = v/d
            isfinite(step) || return nothing
            roots[i] = z - step
            done &= abs(step) <= 8eps(T)*max(abs(z),one(T))
        end
        done && break
    end
    absolute = abs.(c)
    for i in eachindex(roots)
        z = _al_polish(roots[i],c,dc)
        # Small imaginary part alone is insufficient evidence for a real root.
        if abs(imag(z)) <= sqrt(eps(T))*max(one(T),abs(z))
            x = real(z)
            if abs(evalpoly(x,dc)) > 64eps(T) &&
               abs(evalpoly(x,c)) <= 64eps(T)*evalpoly(abs(x),absolute)
                z = complex(_al_polish(x,c,dc))
            end
        end
        abs(evalpoly(z,c)) <= 128n*eps(T)*evalpoly(abs(z),absolute) || return nothing
        roots[i] = z
    end
    return roots
end

function _al_roots(c::Vector{T},D=nothing,f=one(T)) where {T}
    n = length(c)-1
    n == 0 && return Complex{T}[]
    n == 1 && return Complex{T}[-c[1]/c[2]]
    n == 2 && return first(_al_quadratic(c))
    iszero(c[1]) && return vcat(zero(Complex{T}),_al_roots(c[2:end]))
    if n == 4
        # A double conjugate pair is a square of a real quadratic.
        b = c[4]/2
        d = (c[3]-b^2)/2
        if abs(c[1]-d^2) <= 16eps(T)*abs(c[1]) &&
           abs(c[2]-2b*d) <= 16eps(T)*abs(c[2])
            pair = first(_al_quadratic(T[d,b,1]))
            return vcat(pair,pair)
        end
    end
    # Repeated real roots are stationary. Isolate them before iterating to
    # prevent the simultaneous updates from splitting a multiple speed.
    reals = _al_real_roots(c)
    if length(reals) > n || isodd(n-length(reals))
        # Two consecutive extrema of a tight cluster can both look like
        # double roots. Re-expand at the cluster instead of deflating more
        # roots than the degree permits.
        if !isnothing(D) && !isempty(reals)
            x = f*reals[cld(length(reals),2)]
            q = _al_pencil(Matrix{T}(I,n,n),D-x*I)
            return (x .+ _al_roots(isodd(n) ? -q : q)) ./ f
        end
        roots = _al_aberth(c)
        isnothing(roots) && error("Cannot separate the characteristic roots. Increase precision.")
        return roots
    end
    if allunique(reals)
        roots = _al_aberth(c)
        if !isnothing(roots) && allunique(roots) && count(isreal,roots) == length(reals)
            return roots
        end
    end
    # Deflate the independently bracketed real roots. The remainder has
    # even degree and no real roots, including when there are none to strip.
    rem = copy(c)
    for x in reals
        for j in (length(rem)-1):-1:2
            rem[j] += x*rem[j+1]
        end
        popfirst!(rem)
    end
    rest = length(rem) <= 3 ? _al_roots(rem) : _al_aberth(rem)
    isnothing(rest) && error("Characteristic roots did not converge. Increase precision.")
    return vcat(complex.(reals),rest)
end

# A weak pair x ± iδ contributes δ² to the polynomial at x. This term
# can disappear on expanding about the mean. Re-evaluate an isolated
# pair at its own midpoint using the matrix, then polish on the full
# local polynomial. Compare the constant with the scale of determinant
# products to avoid splitting a true multiple root on roundoff alone.
function _al_refine_pairs!(speeds,A::Matrix{T},σ,b) where {T}
    n = length(speeds)
    for i in 1:n, j in 1:i-1
        u, v = speeds[i], speeds[j]
        abs(u-conj(v)) <= 16sqrt(eps(T))*σ || continue
        x = (real(u)+real(v))/2
        all(k -> k == i || k == j || 2abs(u-v) < abs(speeds[k]-x),1:n) || continue
        D = ldexp.(A-x*I,-b)
        p = _al_pencil(Matrix{T}(I,n,n),D)
        iszero(p[3]) && continue
        pair, disc = _al_quadratic(p[1:3])
        if iszero(disc) && abs(pair[1]) <= 16eps(T)
            speeds[i] = speeds[j] = complex(x + ldexp(real(pair[1]),b))
            continue
        end
        bound = min(prod(maximum(abs,D;dims=1)),prod(maximum(abs,D;dims=2)))
        abs(p[1]) > 64eps(T)*bound && p[2]^2 <= abs(p[1]*p[3]) || continue
        dp = T[k*p[k+1] for k in 1:n]
        roots = map(z -> _al_polish(z,p,dp),pair)
        all(z -> abs(evalpoly(z,p)) <= 64eps(T)*evalpoly(abs(z),abs.(p)),roots) || continue
        for (k,z) in zip((i,j),roots)
            speeds[k] = complex(x + ldexp(real(z),b),ldexp(imag(z),b))
        end
    end
    return speeds
end

function _al_speeds(A::Matrix{T}) where {T}
    n = size(A,1)
    μ = tr(A)/n
    B = A - μ*I
    σ = maximum(abs,B)
    σ <= 16eps(T)*abs(μ) && return fill(complex(μ),n)
    # Write C = B/σ = D/f with σ = f 2^b. The binary scaling is exact.
    # Apply the remaining factor to each homogeneous coefficient after the
    # trace recurrence, preserving cancellations in the matrix products.
    f, b = frexp(σ)
    D = ldexp.(B,-b)
    c = _al_characteristic(D)
    if n == 2
        # Account for cancellation inside the determinant at a Jordan block.
        p, q = D[1,1]*D[2,2], D[1,2]*D[2,1]
        if abs(c[2]^2-4c[1]) <= 8eps(T)*(c[2]^2 + 4(abs(p)+abs(q)))
            return fill(complex(μ - σ*c[2]/(2f)),2)
        end
    end
    for i in 1:n
        c[end-i] /= f^i
    end
    speeds = μ .+ σ .* _al_roots(c,D,f)
    3 <= n <= 4 && _al_refine_pairs!(speeds,A,σ,b)
    return speeds
end

# The leading coefficient of det(N - λM) has magnitude |det(M)|.
# Accumulate the square root of |disc| with a separate binary exponent
# so an extreme common scale cannot corrupt the classification.
function _al_discriminant(speeds::Vector{Complex{T}},pivots,scale) where {T}
    n = length(speeds)
    a, e = one(T), 0
    for pivot in pivots
        u, i = frexp(abs(pivot))
        v, j = frexp(scale)
        a, k = frexp(a*u*v)
        e += i+j+k
    end
    a, e = a^(n-1), e*(n-1)
    for i in 1:n, j in 1:i-1
        gap = abs(speeds[i]-speeds[j])
        iszero(gap) && return zero(T)
        u, m = frexp(gap)
        a, k = frexp(a*u)
        e += m+k
    end
    value = ldexp(a^2,2e)
    return isodd(count(!isreal,speeds)÷2) ? -value : value
end

"""
    classify_modulation_stability(sys::WhithamModulationSystem)

Find the speeds of `M p_t + N p_x = 0` from `det(N − λM)` in the input
precision. Distinct real speeds give strict hyperbolicity. Repeated
speeds are degenerate. A nonreal pair gives growth at rate
`abs(Im λ)` per unit sideband wavenumber. A mixed system retains at least
one real speed [Benzoni-Gavage et al. (2021)](@cite:Benzoni-Gavage2021).
The reported discriminant is that of the original determinant polynomial.
Its magnitude can underflow or overflow without affecting the classification.

The solver removes the common scale of the two matrices and centers the
speeds on the mean before forming a monic polynomial. It uses an analytic
quadratic, real-root isolation by stationary points and simultaneous
complex Newton iteration with a residual check.
When the largest entry of the centered speed matrix has magnitude at
most `16eps(T) * abs(μ)`, the speeds are treated as coincident at their
mean `μ`. A zero mean therefore requires zero spread for this test.
A loss of degree gives `:singular_pencil` with no finite-speed classification.
Near coincident speeds repeat the calculation at higher precision.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = whitham_modulation_system((ω,k) -> (ω^2+k^2)/2, 0.0, 0.0);

julia> classify_modulation_stability(s).regime
:elliptic
```
"""
function classify_modulation_stability(sys::WhithamModulationSystem{T}) where {T}
    M, N = sys.M, sys.N
    n = size(M,1)
    size(M) == size(N) == (n,n) || throw(DimensionMismatch("Expected matching square matrices"))
    n >= 1 || throw(ArgumentError("The modulation pencil cannot be empty"))
    scale = max(maximum(abs,M),maximum(abs,N))
    isfinite(scale) || throw(DomainError(scale,"Nonfinite pencil entry"))
    if iszero(scale)
        return ModulationStabilityResult{T}(:singular_pencil,Complex{T}[],T(NaN),T(NaN),
            false,false,"The determinant vanishes identically.")
    end
    Ms, Ns = M ./ scale, N ./ scale
    F = lu(Ms; check = false)
    pivots, rows = diag(F.U), F.p
    if any(i -> abs(pivots[i]) <= n*eps(T)*maximum(abs,view(Ms,rows[i],:)), 1:n)
        reason = all(iszero,_al_pencil(Ms,Ns)) ? "The determinant vanishes identically." :
                 "The time matrix loses rank. Check for constraints or infinite speeds."
        return ModulationStabilityResult{T}(:singular_pencil,Complex{T}[],T(NaN),T(NaN),
                                            false,false,reason)
    end
    # Refine each solve against the input matrices scaled by an exact
    # binary factor. A rounded common divisor can otherwise perturb a
    # small entry of A that determines the separation of nearby speeds.
    f, b = frexp(scale)
    M0, N0 = ldexp.(M,-b), ldexp.(N,-b)
    A = similar(Ms)
    for j in 1:n
        x = _dh_linear_solve(Ms,view(Ns,:,j))
        residual = N0[:,j]
        for k in n:-1:1, i in 1:n
            residual[i] = muladd(-M0[i,k],x[k],residual[i])
        end
        A[:,j] = x + _dh_linear_solve(Ms,residual ./ f)
    end
    speeds = _al_speeds(A)
    sort!(speeds; by = z -> (real(z),imag(z)))
    disc = _al_discriminant(speeds,pivots,scale)
    real_speeds = filter(isreal,speeds)
    kind, note = if length(unique(speeds)) < length(speeds)
        :degenerate, "A repeated characteristic needs an eigenspace test."
    elseif isempty(real_speeds)
        :elliptic, "All characteristic speeds have nonzero imaginary parts."
    elseif length(real_speeds) == length(speeds)
        :hyperbolic, "The characteristic speeds are real and distinct."
    else
        :mixed, "Real speeds coexist with a growing sideband."
    end
    growth = maximum(z -> abs(imag(z)),speeds)
    return ModulationStabilityResult{T}(kind,speeds,growth,disc,kind === :hyperbolic,
                                         kind === :elliptic,note)
end
