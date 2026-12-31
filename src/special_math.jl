# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Generic-precision elliptic integrals, Jacobi elliptic functions, FFTs,
# adaptive ODE solvers, and safeguarded root finding for Float32, Float64,
# Double64, and BigFloat without external numerical dependencies.

_dh_real_type(::Type{T}) where {T <: AbstractFloat} = T
_dh_real_type(::Type{Complex{T}}) where {T <: AbstractFloat} = T
_dh_real_type(::Type{<:Integer}) = Float64
_dh_real_type(::Type{<:Rational}) = Float64
_dh_real_type(::Type{Irrational{S}}) where {S} = Float64
_dh_real_type(x::Number) = _dh_real_type(typeof(x))
_dh_real_type(A::AbstractArray) = _dh_real_type(eltype(A))

_dh_promote_real(xs...) = promote_type(Float32, map(_dh_real_type, xs)...)
function _dh_promote_float(xs...)
    T = promote_type(map(_dh_real_type, xs)...)
    return T <: AbstractFloat ? T : Float64
end

"""
    elliptic_K(m)

Complete elliptic integral of the first kind `K(m) = ∫₀^(π/2) (1 − m sin² θ)^(-1/2) dθ`
for parameter `0 ⩽ m < 1`, computed in generic precision (`Float32`, `Float64`, `Double64`,
`BigFloat`) via the Gauss arithmetic–geometric mean ([Whitham (1974)](@cite:Whitham1974)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> isapprox(elliptic_K(0.0), pi / 2; atol = 1e-15)
true
```
"""
function elliptic_K(m::Real)
    T = _dh_promote_float(m)
    mv = T(m)
    (isfinite(mv) && zero(T) <= mv < one(T)) ||
        throw(DomainError(m, "elliptic_K requires finite parameter 0 ⩽ m < 1"))
    a = one(T)
    b = sqrt(one(T) - mv)
    tol = 4 * eps(T)
    for _ in 1:200
        a_next = (a + b) / 2
        b_next = sqrt(a * b)
        if abs(a_next - b_next) <= tol * a_next
            a = a_next
            break
        end
        a, b = a_next, b_next
    end
    return T(pi) / (2 * a)
end

"""
    elliptic_E(m)

Complete elliptic integral of the second kind `E(m) = ∫₀^(π/2) √(1 − m sin² θ) dθ`
for parameter `0 ⩽ m ⩽ 1`, computed in generic precision via the Gauss AGM Legendre
series ([Whitham (1974)](@cite:Whitham1974)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> isapprox(elliptic_E(1.0), 1.0; atol = 1e-15)
true
```
"""
function elliptic_E(m::Real)
    T = _dh_promote_float(m)
    mv = T(m)
    (isfinite(mv) && zero(T) <= mv <= one(T)) ||
        throw(DomainError(m, "elliptic_E requires finite parameter 0 ⩽ m ⩽ 1"))
    mv == one(T) && return one(T)
    mv == zero(T) && return T(pi) / 2
    a = one(T)
    b = sqrt(one(T) - mv)
    c2_sum = mv / 2
    pow2 = one(T)
    tol = 4 * eps(T)
    for _ in 1:200
        c = (a - b) / 2
        a_next = (a + b) / 2
        b_next = sqrt(a * b)
        c2_sum += pow2 * (c * c)
        pow2 *= 2
        a, b = a_next, b_next
        if abs(a - b) <= tol * a
            break
        end
    end
    K = T(pi) / (2 * a)
    return K * (one(T) - c2_sum)
end

"""
    elliptic_Pi(n, m)

Complete elliptic integral of the third kind
`Π(n, m) = ∫₀^(π/2) [(1 − n sin² θ) √(1 − m sin² θ)]⁻¹ dθ`
for `n < 1` and `0 ⩽ m < 1`, computed in generic precision via the Gauss–Bartky
arithmetic–geometric mean transformation ([Whitham (1974)](@cite:Whitham1974)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> isapprox(elliptic_Pi(0.0, 0.5), elliptic_K(0.5); rtol = 1e-14)
true
```
"""
function elliptic_Pi(n::Real, m::Real)
    T = _dh_promote_float(n, m)
    nv, mv = T(n), T(m)
    (isfinite(nv) && nv < one(T)) ||
        throw(DomainError(n, "elliptic_Pi requires finite characteristic n < 1"))
    (isfinite(mv) && zero(T) <= mv < one(T)) ||
        throw(DomainError(m, "elliptic_Pi requires finite parameter 0 ⩽ m < 1"))
    nv == zero(T) && return elliptic_K(mv)
    # Gauss-Bartky / Bulirsch cel(kc, p, a, b) = ∫_0^(π/2) (a cos^2 φ + b sin^2 φ) / ((cos^2 φ + p sin^2 φ) √(cos^2 φ + kc^2 sin^2 φ)) dφ
    # For Π(n, m): kc = √(1 - m), p = 1 - n > 0, a = 1, b = 1.
    kc = sqrt(one(T) - mv)
    p = sqrt(one(T) - nv)
    a = one(T)
    b = one(T) / p
    e = kc
    m0 = one(T)
    tol = 4 * eps(T)
    for _ in 1:200
        f = a
        a = a + b / p
        g = e / p
        b = 2 * (b + f * g)
        p = g + p
        g = m0
        m0 = kc + m0
        if abs(g - kc) <= tol * g
            break
        end
        kc = 2 * sqrt(e)
        e = kc * m0
    end
    return T(pi) / 2 * (a * m0 + b) / (m0 * (m0 + p))
end

"""
    jacobi_elliptic(u, m)

Evaluate the Jacobi elliptic functions `(sn, cn, dn)` at real argument `u` and parameter
`0 ⩽ m ⩽ 1` in generic precision (`Float32`, `Float64`, `Double64`, `BigFloat`) using
the descending Landen / AGM recurrence ([Whitham (1974)](@cite:Whitham1974)).

```jldoctest
julia> using DispersiveHydrodynamics

julia> s, c, d = jacobi_elliptic(0.7, 0.5);

julia> isapprox(s^2 + c^2, 1.0; atol = 1e-15) && isapprox(d^2 + 0.5 * s^2, 1.0; atol = 1e-15)
true
```
"""
function jacobi_elliptic(u::Real, m::Real)
    T = _dh_promote_float(u, m)
    uv, mv = T(u), T(m)
    (isfinite(uv) && isfinite(mv) && zero(T) <= mv <= one(T)) ||
        throw(DomainError((u, m), "jacobi_elliptic requires finite u and 0 ⩽ m ⩽ 1"))
    if mv == zero(T)
        return (sin(uv), cos(uv), one(T))
    elseif mv == one(T)
        s = tanh(uv)
        c = sech(uv)
        return (s, c, c)
    end
    a_seq = T[one(T)]
    c_seq = T[sqrt(mv)]
    a = one(T)
    b = sqrt(one(T) - mv)
    tol = 4 * eps(T)
    while abs(a - b) > tol * a && length(a_seq) < 200
        a_next = (a + b) / 2
        b_next = sqrt(a * b)
        c_next = (a - b) / 2
        push!(a_seq, a_next)
        push!(c_seq, c_next)
        a, b = a_next, b_next
    end
    N = length(a_seq) - 1
    φ = (T(2)^N) * a_seq[end] * uv
    for k in N:-1:1
        val = clamp((c_seq[k + 1] / a_seq[k + 1]) * sin(φ), -one(T), one(T))
        φ = (φ + asin(val)) / 2
    end
    sn = sin(φ)
    cn = cos(φ)
    dn = sqrt(max(zero(T), one(T) - mv * sn * sn))
    return (sn, cn, dn)
end

# --- Generic-precision FFT (FFTW for Float32/Float64, Cooley-Tukey/Bluestein for Double64/BigFloat) ---

function _dh_fft(x::AbstractVector{Complex{T}}) where {T <: Union{Float32, Float64}}
    return FFTW.fft(Vector{Complex{T}}(x))
end
function _dh_ifft(x::AbstractVector{Complex{T}}) where {T <: Union{Float32, Float64}}
    return FFTW.ifft(Vector{Complex{T}}(x))
end

function _dh_fft_pow2(x::Vector{Complex{T}}, inverse::Bool) where {T <: AbstractFloat}
    n = length(x)
    y = copy(x)
    j = 1
    for i in 1:n
        if i < j
            y[i], y[j] = y[j], y[i]
        end
        bit = n >> 1
        while bit > 0 && j > bit
            j -= bit
            bit >>= 1
        end
        j += bit
    end
    sgn = inverse ? one(T) : -one(T)
    len = 2
    while len <= n
        half = len >> 1
        θ = sgn * 2 * T(pi) / T(len)
        wlen = complex(cos(θ), sin(θ))
        for i in 1:len:n
            w = complex(one(T), zero(T))
            for k in 0:(half - 1)
                u = y[i + k]
                v = y[i + k + half] * w
                y[i + k] = u + v
                y[i + k + half] = u - v
                w *= wlen
            end
        end
        len <<= 1
    end
    if inverse
        y ./= T(n)
    end
    return y
end

function _dh_fft_generic(x::AbstractVector{Complex{T}}, inverse::Bool) where {T <: AbstractFloat}
    n = length(x)
    n <= 1 && return Complex{T}[x...]
    if (n & (n - 1)) == 0
        return _dh_fft_pow2(Complex{T}[x...], inverse)
    end
    # Bluestein chirp-z transform for arbitrary length n
    m = 1
    while m < 2 * n - 1
        m <<= 1
    end
    sgn = inverse ? one(T) : -one(T)
    chirp = Vector{Complex{T}}(undef, n)
    for k in 0:(n - 1)
        θ = sgn * T(pi) * T(k * k) / T(n)
        chirp[k + 1] = complex(cos(θ), sin(θ))
    end
    a = zeros(Complex{T}, m)
    b = zeros(Complex{T}, m)
    for k in 0:(n - 1)
        a[k + 1] = x[k + 1] * chirp[k + 1]
    end
    b[1] = conj(chirp[1])
    for k in 1:(n - 1)
        c = conj(chirp[k + 1])
        b[k + 1] = c
        b[m - k + 1] = c
    end
    fa = _dh_fft_pow2(a, false)
    fb = _dh_fft_pow2(b, false)
    conv = _dh_fft_pow2(fa .* fb, true)
    out = Vector{Complex{T}}(undef, n)
    scale = inverse ? inv(T(n)) : one(T)
    for k in 0:(n - 1)
        out[k + 1] = conv[k + 1] * chirp[k + 1] * scale
    end
    return out
end

_dh_fft(x::AbstractVector{Complex{T}}) where {T <: AbstractFloat} = _dh_fft_generic(x, false)
_dh_ifft(x::AbstractVector{Complex{T}}) where {T <: AbstractFloat} = _dh_fft_generic(x, true)
_dh_fft(x::AbstractVector{T}) where {T <: AbstractFloat} = _dh_fft(Complex{T}.(x))

# --- Generic-precision safeguarded root finders & adaptive Dormand-Prince ODE integrator ---

function _dh_brent(f, a::T, b::T; rtol::T = 8 * eps(T), atol::T = zero(T), max_iter::Int = 200) where {T <: AbstractFloat}
    fa = T(f(a))
    fb = T(f(b))
    (isfinite(fa) && isfinite(fb)) || throw(ArgumentError("Bracket endpoints produced non-finite values"))
    fa == zero(T) && return a
    fb == zero(T) && return b
    signbit(fa) == signbit(fb) && throw(ArgumentError("Function values at bracket [$a, $b] must have opposite signs (got $fa, $fb)"))
    c, fc = a, fa
    d = b - a
    e = d
    for _ in 1:max_iter
        if (fb > zero(T) && fc > zero(T)) || (fb < zero(T) && fc < zero(T))
            c, fc = a, fa
            d = b - a
            e = d
        end
        if abs(fc) < abs(fb)
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        end
        tol1 = 2 * eps(T) * abs(b) + max(atol, rtol * abs(b)) / 2
        xm = (c - b) / 2
        if abs(xm) <= tol1 || fb == zero(T)
            return b
        end
        if abs(e) >= tol1 && abs(fa) > abs(fb)
            s = fb / fa
            if a == c
                p = 2 * xm * s
                q = one(T) - s
            else
                q = fa / fc
                r = fb / fc
                p = s * (2 * xm * q * (q - r) - (b - a) * (r - one(T)))
                q = (q - one(T)) * (r - one(T)) * (s - one(T))
            end
            if p > zero(T)
                q = -q
            end
            p = abs(p)
            if 2 * p < min(3 * xm * q - abs(tol1 * q), abs(e * q))
                e = d
                d = p / q
            else
                d = xm
                e = d
            end
        else
            d = xm
            e = d
        end
        a, fa = b, fb
        b += abs(d) > tol1 ? d : (xm >= zero(T) ? tol1 : -tol1)
        fb = T(f(b))
    end
    return b
end

# Generic-precision Gaussian elimination with partial pivoting (works on Float32..BigFloat)
function _dh_linear_solve(A::AbstractMatrix{T}, b::AbstractVector{T}) where {T <: Number}
    n = size(A, 1)
    size(A, 2) == n && length(b) == n || throw(DimensionMismatch("Square matrix and matching vector required"))
    M = Matrix{T}(A)
    rhs = Vector{T}(b)
    for k in 1:n
        piv = k
        maxv = abs(M[k, k])
        for i in (k + 1):n
            v = abs(M[i, k])
            if v > maxv
                maxv = v
                piv = i
            end
        end
        maxv == zero(real(T)) && throw(SingularException(k))
        if piv != k
            for j in k:n
                M[k, j], M[piv, j] = M[piv, j], M[k, j]
            end
            rhs[k], rhs[piv] = rhs[piv], rhs[k]
        end
        akk = M[k, k]
        for i in (k + 1):n
            fac = M[i, k] / akk
            M[i, k] = zero(T)
            for j in (k + 1):n
                M[i, j] -= fac * M[k, j]
            end
            rhs[i] -= fac * rhs[k]
        end
    end
    x = Vector{T}(undef, n)
    for i in n:-1:1
        s = rhs[i]
        for j in (i + 1):n
            s -= M[i, j] * x[j]
        end
        x[i] = s / M[i, i]
    end
    return x
end

# Generic-precision modified midpoint step for Gragg-Bulirsch-Stoer extrapolation
function _dh_gbs_midpoint(f, y0, x0::T, H::T, n::Int) where {T <: AbstractFloat}
    h = H / T(n)
    z0 = y0
    z1 = z0 + h * f(x0, z0)
    x = x0 + h
    for _ in 2:n
        z2 = z0 + (2 * h) * f(x, z1)
        z0 = z1
        z1 = z2
        x += h
    end
    return (z1 + z0 + h * f(x0 + H, z1)) / 2
end

_dh_errnorm(e::T, y1::T, y2::T, atol::T, rtol::T) where {T <: AbstractFloat} =
    abs(e) / (atol + rtol * max(abs(y1), abs(y2)))

function _dh_errnorm(e::AbstractVector{T}, y1::AbstractVector{T}, y2::AbstractVector{T},
                     atol::T, rtol::T) where {T <: AbstractFloat}
    n = length(e)
    n == 0 && return zero(T)
    acc = zero(T)
    for i in 1:n
        sc = atol + rtol * max(abs(y1[i]), abs(y2[i]))
        d = abs(e[i]) / sc
        acc += d * d
    end
    return sqrt(acc / T(n))
end

_dh_isfinite_state(y::AbstractFloat) = isfinite(y)
_dh_isfinite_state(y::AbstractVector{<:AbstractFloat}) = all(isfinite, y)

# Generic-precision adaptive Gragg-Bulirsch-Stoer ODE solver (scalar or vector)
# Ideal for Double64 and BigFloat where high-order polynomial extrapolation reaches
# 30-75+ digits in very few steps with purely rational step sequences.
function _dh_ode_gbs(f, y0::Y, x0::T, x1::T;
                     rtol::T = max(T(1e-12), 64 * eps(T)),
                     atol::T = max(T(1e-14), 64 * eps(T)),
                     max_steps::Int = 50_000,
                     save_path::Bool = false) where {T <: AbstractFloat, Y}
    x0 == x1 && return save_path ? (y0, T[x0], Y[y0]) : y0
    dir = x1 > x0 ? one(T) : -one(T)
    span = abs(x1 - x0)
    H = dir * min(span, max(span / 8, 64 * eps(T)))
    kmax = T === Float32 ? 6 : (T === Float64 ? 8 : 12)
    nseq = Int[2 * k for k in 1:kmax]
    x = x0
    y = y0
    xs = save_path ? T[x] : T[]
    ys = save_path ? Y[y] : Y[]
    hmin = 16 * eps(T) * max(one(T), abs(x0), abs(x1))
    reached = false

    for _ in 1:max_steps
        rem = x1 - x
        if abs(rem) <= 8 * eps(T) * max(one(T), abs(x1))
            reached = true
            break
        end
        if dir * (x + H - x1) > zero(T)
            H = rem
        end
        # Neville extrapolation tableau in h^2 = (H/n_k)^2
        tab = Vector{Y}(undef, kmax)
        accepted = false
        y_best = y
        k_used = kmax
        for k in 1:kmax
            yk = _dh_gbs_midpoint(f, y, x, H, nseq[k])
            if !_dh_isfinite_state(yk)
                break
            end
            tab[k] = yk
            for j in (k - 1):-1:1
                fac = (T(nseq[k]) / T(nseq[j]))^2 - one(T)
                tab[j] = tab[j + 1] + (tab[j + 1] - tab[j]) / fac
            end
            if k >= 2
                err = _dh_errnorm(tab[1] - tab[2], y, tab[1], atol, rtol)
                if isfinite(err) && err <= one(T)
                    y_best = tab[1]
                    k_used = k
                    accepted = true
                    break
                end
            end
        end
        if accepted
            x += H
            y = y_best
            if save_path
                push!(xs, x)
                push!(ys, y)
            end
            if k_used <= 4
                H *= T(1.5)
            elseif k_used >= kmax - 1
                H *= T(0.8)
            end
        else
            H *= T(0.5)
            abs(H) < hmin && throw(ErrorException("Adaptive ODE step underflow near x = $x (possible singularity or admissibility breakdown)"))
        end
    end
    reached || abs(x1 - x) <= 16 * eps(T) * max(one(T), abs(x1)) ||
        throw(ErrorException("Adaptive ODE solver exceeded max_steps = $max_steps before reaching x1 = $x1 (stopped at x = $x)"))
    return save_path ? (y, xs, ys) : y
end

# Generic-precision adaptive Dormand-Prince 5(4) ODE integrator for scalar or vector y(x).
# Automatically delegates to Gragg-Bulirsch-Stoer when tighter than 1e-13 tolerance is requested.
function _dh_ode_dopri5(f, y0::Y, x0::T, x1::T;
                        rtol::T = max(T(1e-12), 64 * eps(T)),
                        atol::T = max(T(1e-14), 64 * eps(T)),
                        max_steps::Int = 50_000,
                        save_path::Bool = false) where {T <: AbstractFloat, Y}
    if rtol < T(1e-13) || atol < T(1e-15)
        return _dh_ode_gbs(f, y0, x0, x1; rtol = rtol, atol = atol, max_steps = max_steps, save_path = save_path)
    end
    x0 == x1 && return save_path ? (y0, T[x0], Y[y0]) : y0
    dir = x1 > x0 ? one(T) : -one(T)
    span = abs(x1 - x0)
    h = dir * min(span / 16, max(span / 1000, sqrt(eps(T))))
    # Exact rational Dormand-Prince coefficients converted to T
    a21 = T(1) / 5
    a31, a32 = T(3) / 40, T(9) / 40
    a41, a42, a43 = T(44) / 45, -T(56) / 15, T(32) / 9
    a51, a52, a53, a54 = T(19372) / 6561, -T(25360) / 2187, T(64448) / 6561, -T(212) / 729
    a61, a62, a63, a64, a65 = T(9017) / 3168, -T(355) / 33, T(46732) / 5247, T(49) / 176, -T(5103) / 18656
    b1, b3, b4, b5, b6 = T(35) / 384, T(500) / 1113, T(125) / 192, -T(2187) / 6784, T(11) / 84
    e1 = b1 - T(5179) / 57600
    e3 = b3 - T(7571) / 16695
    e4 = b4 - T(393) / 640
    e5 = b5 + T(92097) / 339200
    e6 = b6 - T(187) / 2100
    e7 = -T(1) / 40

    x = x0
    y = y0
    k1 = f(x, y)
    xs = save_path ? T[x] : T[]
    ys = save_path ? Y[y] : Y[]
    hmin = 16 * eps(T) * max(one(T), abs(x0), abs(x1))
    reached = false

    for _ in 1:max_steps
        rem = x1 - x
        if abs(rem) <= 4 * eps(T) * max(one(T), abs(x1))
            reached = true
            break
        end
        if dir * (x + h - x1) > zero(T)
            h = rem
        end
        k2 = f(x + h * a21, y + h * (a21 * k1))
        k3 = f(x + h * (T(3) / 10), y + h * (a31 * k1 + a32 * k2))
        k4 = f(x + h * (T(4) / 5), y + h * (a41 * k1 + a42 * k2 + a43 * k3))
        k5 = f(x + h * (T(8) / 9), y + h * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4))
        k6 = f(x + h, y + h * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5))
        y_new = y + h * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6)
        k7 = f(x + h, y_new)
        err_vec = h * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7)
        ratio = (_dh_isfinite_state(err_vec) && _dh_isfinite_state(y_new)) ?
            _dh_errnorm(err_vec, y, y_new, atol, rtol) : T(Inf)
        if ratio <= one(T)
            x += h
            y = y_new
            k1 = k7
            if save_path
                push!(xs, x)
                push!(ys, y)
            end
            fac = ratio == zero(T) ? T(5) : clamp(T(0.9) * ratio^(-T(0.2)), T(0.2), T(5))
            h *= fac
        else
            fac = isfinite(ratio) ? clamp(T(0.9) * ratio^(-T(0.25)), T(0.1), T(0.5)) : T(0.25)
            h *= fac
            abs(h) < hmin && throw(ErrorException("Adaptive ODE step underflow near x = $x (possible singularity or admissibility breakdown)"))
        end
    end
    reached || abs(x1 - x) <= 16 * eps(T) * max(one(T), abs(x1)) ||
        throw(ErrorException("Adaptive ODE solver exceeded max_steps = $max_steps before reaching x1 = $x1 (stopped at x = $x)"))
    return save_path ? (y, xs, ys) : y
end

# Fixed-step classical 4th-order Runge-Kutta for deterministic vector or scalar evolution
function _dh_rk4_step(rhs, u, t::T, dt::T) where {T <: AbstractFloat}
    k1 = rhs(u, t)
    k2 = rhs(u .+ (dt / 2) .* k1, t + dt / 2)
    k3 = rhs(u .+ (dt / 2) .* k2, t + dt / 2)
    k4 = rhs(u .+ dt .* k3, t + dt)
    return u .+ (dt / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
end

# Generic-precision n-point Gauss-Legendre nodes and weights via Newton iteration on P_n(x)
function _dh_gauss_legendre(::Type{T}, n::Int = 8) where {T <: AbstractFloat}
    nodes = Vector{T}(undef, n)
    weights = Vector{T}(undef, n)
    m = div(n + 1, 2)
    tol = 4 * eps(T)
    for i in 1:m
        x = cos(T(pi) * (T(i) - T(1) / 4) / (T(n) + T(1) / 2))
        dp = one(T)
        for _ in 1:100
            p0 = one(T)
            p1 = x
            for k in 2:n
                p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / T(k)
                p0, p1 = p1, p2
            end
            dp = T(n) * (x * p1 - p0) / (x * x - one(T))
            dx = p1 / dp
            x -= dx
            abs(dx) <= tol * max(one(T), abs(x)) && break
        end
        w = T(2) / ((one(T) - x * x) * dp * dp)
        nodes[i] = -x
        nodes[n + 1 - i] = x
        weights[i] = w
        weights[n + 1 - i] = w
    end
    return nodes, weights
end

function _dh_quad_gl8(f, a::T, b::T; panels::Int = 8) where {T <: AbstractFloat}
    a == b && return zero(T)
    nodes, weights = _dh_gauss_legendre(T, 8)
    h = (b - a) / T(panels)
    acc = zero(T)
    for j in 0:(panels - 1)
        x0 = a + j * h
        mid = x0 + h / 2
        half = h / 2
        s = zero(T)
        for i in 1:8
            s += weights[i] * T(f(mid + half * nodes[i]))
        end
        acc += half * s
    end
    return acc
end
