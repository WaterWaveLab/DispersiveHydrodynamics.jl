# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# An integer rest state should preserve the precision of the physical data.
_bore_typeof(x::Real) = typeof(x)
_bore_typeof(x::AbstractArray) = eltype(x)
function _bore_float(xs...)
    T = promote_type(map(_bore_typeof,xs)...)
    return T <: AbstractFloat ? T : _dh_promote_float(xs...)
end

function _kw_unit_model(xs...)
    T = _bore_float(xs...)
    return KawaharaModel{T}(one(T), one(T), one(T))
end

# Reflection v(x,t) = -u(-x,t) changes the signs of both dispersive
# coefficients. In the reflected frame the constant side is the right state.
function _kw_parameters(model::KawaharaModel, uL, uR)
    T = _bore_float(model.nonlinearity, uL, uR)
    L, R = T(uL), T(uR)
    all(isfinite, (L, R)) || throw(ArgumentError("Both Kawahara states must be finite"))
    A, b, d = T(model.nonlinearity), T(model.third_order), T(model.fifth_order)
    U = d < 0 ? R : L
    J = A * (L - R)
    Δ = iszero(b) ? (iszero(J) ? zero(T) : copysign(T(Inf), J)) : J * abs(d) / b^2
    return (; L, R, A, b, d, U, J, Δ)
end

function _kw_roots(Δ::T) where {T}
    Q = Δ <= T(9)/20 ? 4Δ / (3 + sqrt(max(zero(T), 9 - 20Δ))) : T(NaN)
    P = 4Δ / (3 + sqrt(9 + 20Δ))
    return Q, P
end

"""
    classify_nonconvex_dsw(model::KawaharaModel, uL, uR)

Classify a step by the sign of the dispersion curvature and the jump
`Δ = A abs(d) (uL−uR)/b²`. The labels follow [Sprenger and Hoefer (2017)](@cite:Sprenger2016).
The crossover label starts at loss of genuine nonlinearity (`Δ = 1/4`).
The fitted edge meets zero curvature at `27/80` and folds at `9/20`.
The travelling label for `Δ ⩾ 0.58` uses a numerical continuation threshold.
It gives no existence guarantee. Resonance data extrapolate the weak core
fit on the radiating side even past crossover. Unavailable wavenumbers are
`NaN`. A pure fifth derivative has no jump normalization.

```jldoctest
julia> using DispersiveHydrodynamics

julia> classify_nonconvex_dsw(KawaharaModel(), 0.3, 0.0).regime
:cdsw
```
"""
function classify_nonconvex_dsw(model::KawaharaModel, uL::Real, uR::Real)
    (; A, b, d, U, J, Δ) = _kw_parameters(model, uL, uR)
    T = typeof(J)
    gnl, kz_jump, fold, onset = T(1)/4, T(27)/80, T(9)/20, T(58)/100
    nonconvex = !iszero(d) && !iszero(b) && signbit(b) == signbit(d)
    dispersion = nonconvex ? :nonconvex : :convex
    kz = nonconvex ? sqrt(3b / (10d)) : T(NaN)
    kr = cg = T(NaN)
    regime = if iszero(J)
        :constant
    elseif J < 0
        :rarefaction
    elseif iszero(d) || iszero(b)
        :dsw
    elseif !nonconvex
        :capillary_dsw
    else
        _, P = _kw_roots(Δ)
        # z² − z = s_core + Δ = P + P². The outgoing root is z = 1+P.
        z = one(T) + P
        kr = sqrt(abs(b / d) * z)
        cg = A * U + (b^2 / d) * (-Δ - 3z + 5z^2)
        Δ < gnl ? :rdsw : Δ < onset ? :cdsw : :tdsw
    end
    return NonconvexDispersionRegime{T}(regime, dispersion, Δ, kz, kr, cg,
                                        gnl, kz_jump, fold, onset)
end

# Write F = -Δ + Σ a_j cos(jθ), K = k². Eliminate speed by the mean
# equation before linearizing. B is the cosine spectrum of (F+Δ)².
# Orthogonality gives the exact averaged energy of this finite polynomial.
function _kw_system(a::Vector{T}, K::T, Δ::T) where {T}
    n = length(a)
    v = dot(a, a) / 2
    c = -Δ/2 - v/(2Δ)
    r = zeros(T, n+1)
    M = zeros(T, n+1, n+1)
    energy = Δ^3/12 + v^2/(4Δ)
    for i in 1:n
        B = zero(T)
        for j in 1:n
            l = abs(i-j)
            p = (l == 0 ? zero(T) : a[l]) + (i+j > n ? zero(T) : a[i+j])
            B += p * a[j] / 2
            M[i,j] = p/2 + a[i]*a[j]/(2Δ)
        end
        m = i^2 * K
        λ = m*(m-1) - c - Δ
        r[i] = λ*a[i] + B/2
        M[i,i] += λ
        M[i,end] = i^2 * (2m-1) * a[i]
        energy += a[i]*B/12 + a[i]^2*m*(1-3m)/4
        M[end,i] = v*a[i]/(2Δ) + B/4 + a[i]*m*(1-3m)/2
        M[end,end] += a[i]^2*i^2*(1-6m)/4
    end
    r[end] = energy
    return r, M, c, v
end

function _kw_periodic(Δ::T, config) where {T}
    # Fixed-frequency Stokes expansion with the prescribed mean restored.
    K = (1 + sqrt(1 + 2Δ))/2
    a2 = Δ^3/(3K*(3K-1))
    m = -Δ
    b2 = -inv(2m - 16K + 64K^2)
    c2 = (3m - 16K + 64K^2)/(4m*(m - 8K + 32K^2))
    b0 = 2c2 - inv(2m)
    K = (1 + sqrt(1 + 2*(Δ + a2*b0)))/2
    a = zeros(T, 8)
    a[1], a[2] = sqrt(a2), a2*b2
    # Increase the spectral order until the last mode is below roundoff.
    # Test the equations even when the Newton correction is tiny.
    tol = 4eps(T)
    for _ in 1:min(config.max_steps, 60)
        r, M, c, v = _kw_system(a, K, Δ)
        if maximum(abs, r) <= tol * max(Δ, Δ^2) && abs(r[end]) <= tol * Δ^3
            if abs(a[end]) <= eps(T)*abs(a[1])
                return (; c, K, amplitude = abs(a[1]), v, energy = r[end], converged = true)
            end
            length(a) >= 256 && break
            append!(a, zeros(T, length(a)))
            continue
        end
        δ = _dh_linear_solve(M, r)
        a .-= view(δ, eachindex(a))
        K -= δ[end]
        isfinite(K) && K > 0 || error("The periodic Kawahara branch lost its real wavenumber")
    end
    r, _, c, v = _kw_system(a, K, Δ)
    return (; c, K, amplitude = abs(a[1]), v, energy = r[end], converged = false)
end

function _kw_front(Δ::T, A::T, b::T, d::T, U::T, config) where {T}
    wave = _kw_periodic(Δ, config)
    speed = b^2/d
    field = abs(speed)/A
    group = -Δ - 3wave.K + 5wave.K^2
    return TDSWFrontSolution{T}(field*Δ, A*U + speed*wave.c, sqrt(abs(b/d)*wave.K),
        abs(field)*wave.amplitude, field^2*wave.v, A*U + speed*group,
        abs(speed)*field^2*wave.energy, wave.converged)
end

"""
    tdsw_front_solve(Delta; model=KawaharaModel(), config=ElFittingConfig())

Compute the periodic state behind the leading wave packet of a travelling
shock using cosine Galerkin projection and Newton iteration. The argument is
the physical left-minus-right jump with zero constant state. For `d < 0`
the constant state lies on the right. The amplitude is the first cosine
coefficient in magnitude. The energy residual is a signed period average.

Averaging the integrated equation in [Sprenger and Hoefer (2017)](@cite:Sprenger2016)
gives `c = −Δ/2 − Var(F)/(2Δ)` in normalized units, correcting the sign in
their equation (34). Convergence tests the periodic orbit and energy balance
only. A connection to the equilibrium requires a separate existence argument.

```jldoctest
julia> using DispersiveHydrodynamics

julia> f = tdsw_front_solve(1.0); f.converged && f.front_speed < -0.5
true
```
"""
function tdsw_front_solve(Delta::Real; model::KawaharaModel = _kw_unit_model(Delta),
                          config::ElFittingConfig = ElFittingConfig())
    (; A, b, d, Δ) = _kw_parameters(model, Delta, zero(Delta))
    (b*d > 0 && isfinite(Δ) && Δ > 0) ||
        throw(ArgumentError("A travelling front needs b/d > 0 and a positive normalized jump"))
    return _kw_front(Δ, A, b, d, zero(A), config)
end

"""
    kawahara_dsw_solve(uL, uR; model=KawaharaModel(), config=ElFittingConfig())

Fit the harmonic and solitary edges using equations (40)–(53) of
[Sprenger and Hoefer (2017)](@cite:Sprenger2016). Speeds and inverse lengths
are in the input frame. The signed solitary height is a second-order expansion.
A missing real edge is marked `NaN`. At crossover the weak-wave results are
formal. For a travelling shock the speeds are those of the periodic front
and leading group, and `k_edge` is the carrier wavenumber.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = kawahara_dsw_solve(0.0, -0.06); round(s.s_minus, digits=6)
-0.115709
```
"""
function kawahara_dsw_solve(uL::Real, uR::Real; model::KawaharaModel = _kw_unit_model(uL,uR),
                            config::ElFittingConfig = ElFittingConfig())
    (; L, R, A, b, d, U, J, Δ) = _kw_parameters(model, uL, uR)
    T = typeof(J)
    m = KawaharaModel{T}(A, b, d)
    cls = classify_nonconvex_dsw(m, L, R)
    front = nothing
    sm, sp, k, κ, height = A*L, A*R, zero(T), zero(T), zero(T)
    if J > 0
        if iszero(d)
            k = κ = sqrt(2J/(3abs(b)))
            sm, sp = b > 0 ? (A*L-2J, A*R+2J/3) : (A*L-2J/3, A*R+2J)
            height = 2sign(b)*(L-R)
        elseif iszero(b)
            k = sqrt(sqrt(4J/(5abs(d))))
            κ = height = T(NaN)
            sm, sp = d > 0 ? (T(NaN), A*R+4J) : (A*L-4J, T(NaN))
        else
            Q, P = _kw_roots(Δ)
            scale = b^2/d
            if cls.regime == :tdsw
                front = _kw_front(Δ, A, b, d, U, config)
                sm, sp = front.front_speed, front.leading_group_speed
                k, κ, height = front.wavenumber, T(NaN), T(NaN)
            elseif cls.dispersion_type == :nonconvex
                sm, sp = A*U + scale*Q*(5Q-3), A*U + scale*(-Δ+P+P^2)
                k, κ = sqrt(abs(b/d)*Q), sqrt(abs(b/d)*P)
                height = scale/A * (2Δ + 5Δ^2/9)
            else
                sm, sp = A*U + scale*(Q^2-Q), A*U + scale*(-Δ+3P+5P^2)
                k, κ = sqrt(abs(b/d)*P), sqrt(abs(b/d)*Q)
                height = isfinite(Q) ? scale/A * (-2Δ + 5Δ^2/9) : T(NaN)
            end
            if d < 0
                sm, sp = sp, sm
            end
        end
    end
    return KawaharaDSWResult{T}(m, L, R, cls, sm, sp, k, κ, height, front)
end

"""
    capillary_gravity_kawahara(Bo; depth=1, gravity=1)

Expand the capillary–gravity frequency to fifth order about zero wavenumber
as in [Iguchi (2007)](@cite:Iguchi2007) and [Sprenger and Hoefer (2017)](@cite:Sprenger2016).
Use surface elevation in length units and the frame moving with `c = √(gh)`.
The coefficients are `3c/(2h)`, `ch²(1−3Bo)/6` and
`ch⁴(19−30Bo−45Bo²)/360`. The near-critical scaling retains both dispersive
terms. Extrapolation far from `Bo = 1/3` can change the apparent curvature.

```jldoctest
julia> using DispersiveHydrodynamics

julia> capillary_gravity_kawahara(1/3).third_order
0.0
```
"""
function capillary_gravity_kawahara(Bo::Real; depth::Real = one(float(Bo)),
                                    gravity::Real = one(float(Bo)))
    T = _bore_float(Bo, depth, gravity)
    B, h, g = T(Bo), T(depth), T(gravity)
    (all(isfinite, (B, h, g)) && B >= 0 && h > 0 && g > 0) ||
        throw(ArgumentError("Require finite Bo ⩾ 0 and positive finite depth and gravity"))
    c = sqrt(g*h)
    return KawaharaModel{T}(3c/(2h), c*h^2*(1-3B)/6, c*h^4*(19-30B-45B^2)/360)
end

# Positive rescalings of 2 F F″ − F′² for F = q(1+Bq²)tanh(q).
# Near criticality remove the terms that cancel through order q².
function _kw_euler_curvature(B::T, q::T) where {T}
    y = B*q^2
    if q < one(T)/2
        iszero(q) && return 3B-1
        x2 = 4q^2
        term = x2/2
        a, g = term/3, zero(T)  # sinh(2q)/(2q)−1, cosh(2q)−1−2q²
        for i in 4:2:500
            term *= x2 / (i*(i-1))
            a += term/(i+1)
            g += term
            term <= eps(T)*g && break
        end
        return 3B - 1 - 2y - y^2 +
            (8y^2 + (20y+12y^2)*a + (3y^2+6y-1)*a^2 - 2g*(1+y)^2)/x2
    end
    t = tanh(q)
    w = q*(1-t^2)/t
    return (3y^2+6y-1)/(1+y)^2 + 2*(1+3y)*w/(1+y) + w^2 - 2q*w*(1+t^2)/t
end

function _kw_euler_kz(B::T) where {T}
    0 < B < one(T)/3 || return T(NaN)
    hi = one(T)
    while _kw_euler_curvature(B, hi) < 0
        hi *= 2
    end
    return _dh_brent(q -> _kw_euler_curvature(B, q), zero(T), hi)
end

"""
    capillary_gravity_dsw_diagram(Bo_grid, jump_grid)

Compare the Euler and fifth-order inflection wavenumbers at unit depth
and gravity. Rows index Bond number and columns index physical jump.
The Euler root solves `2FF″−F′² = 0` for the squared frequency in
[Sprenger and Hoefer (2017)](@cite:Sprenger2016), equation (16).
The regime labels refer to the polynomial model. A missing positive root
is recorded as `NaN`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> d = capillary_gravity_dsw_diagram([0.3], [0.01]); round(d.euler_kz[1], digits=6)
0.647237
```
"""
function capillary_gravity_dsw_diagram(Bo_grid, jump_grid)
    bonds, jumps = collect(Bo_grid), collect(jump_grid)
    (isempty(bonds) || isempty(jumps)) && throw(ArgumentError("Both grids must be nonempty"))
    T = _bore_float(bonds, jumps)
    B, J = T[b for b in bonds], T[j for j in jumps]
    regimes = Matrix{Symbol}(undef, length(B), length(J))
    euler, poly = similar(B), similar(B)
    for i in eachindex(B)
        m = capillary_gravity_kawahara(B[i])
        euler[i] = _kw_euler_kz(B[i])
        for j in eachindex(J)
            r = classify_nonconvex_dsw(m, J[j], zero(T))
            regimes[i,j] = r.regime
            poly[i] = r.k_zero_dispersion
        end
    end
    return CapillaryGravityDSWMap{T}(B, J, regimes, euler, poly)
end

# Fixed L selects the right family. The sign of v²−(1−2h)² must be
# carried separately since the two invariant sheets share the same L,R.
function _mcc_depth_product(L, R, sheet)
    root = sqrt((1-L^2)*(1-R^2))
    H = (1-L*R + sheet*root)/8
    HR = (-L - sheet*R*(1-L^2)/root)/8
    return H, HR
end

function _mcc_edge_data(L::T, R, q, sheet, τ) where {T}
    H, HR = _mcc_depth_product(L, R, sheet)
    V = (3R + L)/4
    D = 1 + H*q/3
    S = τ + (R-L)^2/48
    C = (3L+R)*(L+3R)/16 - H*q*(S - H/3)
    disc = (L+R)^2 - 4D*C
    (D > 0 || L+R < 0) && disc > 0 || throw(DomainError(q, "The right MCC dispersion branch is singular"))
    Fc = sqrt(disc)
    c = L+R < 0 ? 2C/(L+R-Fc) : (L+R + Fc)/(2D)
    Fq = H*((c^2+H)/3 - S)
    FR = -c + (5L+3R)/8 + q*(HR*((c^2+2H)/3 - S) - H*(R-L)/24)
    # Divide F(V,q)−F(c,q) by V−c analytically to avoid subtracting near equals.
    ratio = H*((V^2+H)/3 - S)/(D*(V+c) - L - R)
    slope = iszero(q) ? 3*(R-L)/(2H*(2H+R*(R+L)-6τ)) : -2FR/(ratio*Fc + 2Fq)
    return slope, c, c - 2q*Fq/Fc
end

function _mcc_height(h::T, v, speed) where {T}
    # Squaring (3.27) produces two roots. Continue the small-amplitude one
    # and check the original right-going square root before accepting it.
    s = 1 - 2h
    c = speed - v*s
    b = 2c*v - (1-v^2)*s
    p = c^2 - (1-v^2)*h*(1-h)
    disc = b^2 - 4p
    disc >= 0 || return T(NaN)
    a = -2p/(b + copysign(sqrt(disc), b))
    return 0 < h+a < 1 && c+v*a > 0 ? a : T(NaN)
end

"""
    mcc_two_layer_bore(hL, hR; vR=0, tau=0.05, config=ElFittingConfig())

Fit a right-going simple bore of the Boussinesq rigid-lid equations of
[Choi and Camassa (1999)](@cite:Choi1999a) and
[Esler and Pearce (2011)](@cite:Esler2011). Depths are lower-layer fractions,
velocity is lower minus upper in reduced-gravity units, and `tau` is inverse
interfacial Bond number. Hold the left invariant fixed. The edge variable
`q` equals `k²` on the harmonic side and `−κ²` on the solitary side.
The signed height is positive for elevation. The returned critical tension
is evaluated on the right state. Singular paths give `admissible = false`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> b = mcc_two_layer_bore(5/16, 1/4); (b.tension_regime, round(b.s_plus, digits=6))
(:low_tension, 0.48108)
```
"""
function mcc_two_layer_bore(hL::Real, hR::Real; vR::Real = zero(float(hR)),
                            tau::Real = one(float(hR))/20,
                            config::ElFittingConfig = ElFittingConfig())
    T = _bore_float(hL, hR, vR, tau)
    hl, hr, vr, τ = T(hL), T(hR), T(vR), T(tau)
    (0 < hl < 1 && 0 < hr < 1 && abs(vr) < 1) ||
        throw(ArgumentError("MCC requires layer fractions in (0,1) and shear magnitude below one"))
    model = TwoLayerMCCModel{T}(τ, one(T), true)
    H1, H2 = hl*(1-hl), hr*(1-hr)
    sl, sr = 1-2hl, 1-2hr
    L = vr*sr - 2sqrt(H2*(1-vr^2))
    Rr = 2vr*sr - L
    # L = −cos(asin(v)+asin(1−2h)). Keep the incident angular branch.
    vl = L*sl + copysign(2sqrt(max(zero(T), H1*(1-L^2))), vr+sr)
    abs(vl) < 1 && vl*sl >= L || throw(ArgumentError("No physical left state on the incident branch"))
    Rl = 2vl*sl - L
    tc = H2/3 + Rr*(Rr+L)/6
    tc_left = H1/3 + Rl*(Rl+L)/6
    margin = 32eps(T)
    critical = min(tc,tc_left)-margin <= τ <= max(tc,tc_left)+margin
    regime = critical ? :critical_tension : τ < tc ? :low_tension : :high_tension
    nan = T(NaN)
    failed(note) = TwoLayerMCCBoreResult{T}(model, hl, vl, hr, vr, regime,
                                             nan, nan, nan, nan, nan, tc, false, note)
    critical && return failed("The path reaches critical tension")
    Rl > Rr || return failed("The right-going family requires compression")
    sheet = sign(vr^2-sr^2)
    (abs(L) < 1 && abs(Rl) < 1 && abs(Rr) < 1 && sheet*(vl^2-sl^2) > 0) ||
        return failed("The path reaches an invariant degeneracy")
    τ > max(vl^2*H1, vr^2*H2)/3 || return failed("Short-wave shear instability")
    low = regime == :low_tension
    data(R,q) = _mcc_edge_data(L, R, q, sheet, τ)
    function slope(R,q)
        H, _ = _mcc_depth_product(L, R, sheet)
        local_tc = H/3 + R*(R+L)/6
        v2 = 1 - (R-L)^2/(16H)
        τ > v2*H/3 || throw(DomainError(R, "Short-wave shear instability"))
        (low ? local_tc - τ : τ - local_tc) > margin ||
            throw(DomainError(R, "The path reaches critical tension"))
        return first(data(R,q))
    end
    function edge(start, stop)
        q = _dh_ode_dopri5(slope, zero(T), start, stop;
                            rtol = max(8eps(T), T(config.rtol)),
                            atol = max(8eps(T), T(config.atol)), max_steps = config.max_steps)
        _, c, group = data(stop,q)
        return q, q > 0 ? group : c
    end
    try
        ql, sm = edge(Rr,Rl)
        qr, sp = edge(Rl,Rr)
        height = low ? _mcc_height(hr, vr, sp) : _mcc_height(hl, vl, sm)
        ordered = (3L+Rl)/4 < sm < (L+3Rl)/4 && sp > (L+3Rr)/4 && sm < sp
        real_edges = low ? ql > 0 > qr : ql < 0 < qr
        valid = ordered && real_edges && isfinite(height)
        note = valid ? "Regular simple bore" : "Check edge ordering, signs or solitary height"
        return TwoLayerMCCBoreResult{T}(model, hl, vl, hr, vr, regime, sm, sp,
                                        ql, qr, height, tc, valid, note)
    catch err
        (err isa DomainError || err isa ErrorException) || rethrow()
        return failed(sprint(showerror, err))
    end
end

"""
    mcc_solibore(hL, hR; direction=1, tau=0)

Return the conjugate shears, speed and sufficient low-tension bound for a
rigid-lid solibore from [Esler and Pearce (2011)](@cite:Esler2011), equations
(3.14) and (3.32)–(3.34). Both layer fractions must lie strictly between
zero and one. Use `direction=1` or `direction=-1` with nonnegative tension.
Equal depths give the limiting speed but no transition, so `admissible` is false.

```jldoctest
julia> using DispersiveHydrodynamics

julia> mcc_solibore(0.5, 0.25).c_b
0.5
```
"""
function mcc_solibore(hL::Real, hR::Real; direction::Real = 1, tau::Real = zero(float(hR)))
    T = _bore_float(hL, hR, tau)
    hl, hr, τ = T(hL), T(hR), T(tau)
    all(isfinite, (hl,hr,τ,direction)) && τ >= 0 && direction in (-1,1) ||
        throw(ArgumentError("Require finite depths, nonnegative finite tension and direction ±1"))
    0 < hl < 1 && 0 < hr < 1 ||
        throw(DomainError((hl,hr), "MCC layer fractions must lie strictly between zero and one"))
    ε = T(direction)
    c_b = ε*(1 - hl - hr + 2hl*hr)
    tau_max = c_b^2/3
    return (; c_b, v_left = ε*(1-2hr), v_right = ε*(1-2hl),
             admissible = hl != hr && τ < tau_max, tau_max)
end
