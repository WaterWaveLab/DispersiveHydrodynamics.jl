# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Logarithm of El, Grimshaw and Smyth's D(1+x), with cancellation removed
# for weak waves. The physical branch has −1 < x < 3.
_ph_logD(x::T) where {T} = (21log1p(-x/3) + 4log1p(x/2) - 5log1p(x))/10

function _ph_branch(branch, method)
    branch in (:overtaking, :head_on) ||
        throw(ArgumentError("Choose :overtaking or :head_on"))
    method in (:exact_modulation, :el_fitting) ||
        throw(ArgumentError("Choose :exact_modulation or :el_fitting"))
    # Congy et al., p. 12, restrict fitting to the overtaking configuration.
    return branch == :head_on ? :exact_modulation : method
end

# A = (z*r − asinh(z))/z³ = 2∫₀¹ t²/sqrt(1+z²t²) dt.
# Compute B = (A−2/3)/z² directly to regularize the head-on integrand.
function _ph_sgn_aux(z::T, r::T) where {T}
    y = z^2
    if z >= one(T)/2
        A = (z*r - asinh(z))/(z*y)
        return A, (A - T(2)/3)/y
    end
    term = -one(T)/5
    B = term
    for n in 1:1000
        term *= -y * ((2n+1)*(2n+3)) / ((2n+2)*(2n+5))
        B += term
        abs(term) <= eps(T)*abs(B) && break
    end
    return T(2)/3 + y*B, B
end

function _ph_regular_derivative(z::T, head::Bool) where {T}
    y = z^2
    if y^3 <= eps(T)/64
        return head ? z*(T(19)/45 - y*(T(3781)/6300 - y*T(138223)/189000)) :
                      z*(1 - 7y/12 + 7y^2/120)
    end
    r = sqrt(1+y)
    A, B = _ph_sgn_aux(z,r)
    if head
        # Equations (5.7)–(5.9) give g₋ = 3z/2 + O(z³). This is
        # f₋′−4/(3z), with the logarithmic primitive restored below.
        num = 6 + 2/(r+1) - 4*(r+1) - (r+1)*(12+6y)*B
        return z*num/(3*(3r^2*(r+1)*A - r))
    end
    return 2z*(r+y*A)/((r+1)*r + 3r^2*y*A)
end

# Reuse the quadrature rule during invariant inversion. A higher order
# rule keeps subinterval counts modest at extended precision.
function _ph_quadrature(::Type{T}) where {T}
    if T === Float32 || T === Float64
        return (f,a,b) -> _dh_quad_gl8(f,a,b; panels = T === Float32 ? 2 : 8)
    end
    nodes, weights = _dh_gauss_legendre(T, 8 + ceil(Int, -log2(eps(T))/3))
    return function (f,a,b)
        mid, half = (a+b)/2, (b-a)/2
        acc = zero(T)
        for i in eachindex(nodes)
            acc += weights[i]*f(mid + half*nodes[i])
        end
        return half*acc
    end
end

function _ph_sgn_function(::Type{T}, branch, method) where {T}
    if method == :el_fitting
        return function (z)
            z^2 < 15 || throw(DomainError(z, "El fitting requires a/h < 15"))
            return -_ph_logD(z^2/(sqrt(1+z^2)+1))
        end
    end
    head = branch == :head_on
    quad = _ph_quadrature(T)
    derivative = z -> _ph_regular_derivative(z,head)
    return function (z)
        head && iszero(z) && return -T(Inf)
        val = head ? 4log(z)/3 : zero(T)
        a = head ? one(T) : zero(T)
        # Geometric panels resolve both z near zero and the large-z tail.
        while z > 2 && 2a < z
            b = max(one(T), 2a)
            val += quad(derivative,a,b)
            a = b
        end
        return a == z ? val : val + quad(derivative,a,z)
    end
end

"""
    sgn_soliton_invariant(h, a; branch=:overtaking, method=:exact_modulation)

Compute the solitary-limit invariant `h exp(f(√(a/h)))` of
[Congy et al. (2025)](@cite:Congy2025), equations (5.7)–(5.9).
Depth and elevation amplitude have the same units. The normalizations
are `f₊(0) = 0` and `f₋(1) = 0`. The head-on branch always uses exact
modulation since fitting applies only to overtaking. For overtaking,
`method=:el_fitting` evaluates `h/D(√(1+a/h))` on `0 ⩽ a/h < 15`
using [El et al. (2006)](@cite:El2006). Its cubic coefficient in `a/h`
is positive, `37/864`, correcting equation (5.20) of the first reference.

```jldoctest
julia> using DispersiveHydrodynamics

julia> sgn_soliton_invariant(2.0, 2.0; branch=:head_on)
2.0
```
"""
function sgn_soliton_invariant(h::Real, a::Real; branch::Symbol = :overtaking,
                               method::Symbol = :exact_modulation)
    T = _bore_float(h,a)
    (isfinite(h) && h > 0 && isfinite(a) && a >= 0) ||
        throw(ArgumentError("Require finite h > 0 and a ⩾ 0"))
    effective = _ph_branch(branch, method)
    f = _ph_sgn_function(T, branch, effective)
    z = sqrt(T(a)/T(h))
    isfinite(z) || throw(ArgumentError("Amplitude-to-depth ratio overflowed"))
    return T(h)*exp(f(z))
end

function _ph_inverse_sgn(f, target::T, head, method) where {T}
    !head && target <= 0 && return zero(T)
    lo, hi = zero(T), one(T)
    if head
        lo = one(T)
        while f(lo) > target
            lo /= 2
        end
    end
    if method == :el_fitting
        hi = sqrt(T(15))*(1 - 8eps(T))
        f(hi) >= target || throw(DomainError(target, "Required amplitude is too close to the fitting pole"))
    else
        while f(hi) < target
            hi *= 2
            isfinite(hi^2) || throw(DomainError(target, "Amplitude exceeds the available range"))
        end
    end
    return _dh_brent(z -> f(z)-target, lo, hi)
end

"""
    soliton_dsw_interaction(model, a_in, u_in, u_out; interaction=:overtaking,
                            method=:exact_modulation)

Match a solitary wave across a simple mean flow under hydrodynamic
reciprocity, assuming the pulse actually meets the fan. The KdV amplitude
coordinate is `α/6` times the crest excess, so the invariant is `u+3a/α`
([El and Hoefer (2016)](@cite:El2016)). The normalized KdV equation uses
the physical excess directly.

For classical Serre–Green–Naghdi waves the mean inputs are positive depths.
Use `:overtaking` or `:head_on` with the conventions of `sgn_soliton_invariant`
([Congy et al. (2025)](@cite:Congy2025)). Positive head-on pulses always
transmit. The result records the method used. A trapped pulse has zero
outgoing amplitude.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = soliton_dsw_interaction(KdVModel(), 0.5, 1.0, 0.0); s.a_out
2.5
```
"""
function soliton_dsw_interaction(model::Union{KdVModel,SerreGreenNaghdiModel},
                                 a_in::Real, u_in::Real, u_out::Real;
                                 interaction::Symbol = :overtaking,
                                 method::Symbol = :exact_modulation)
    effective = _ph_branch(interaction,method)
    param = model isa KdVModel ? model.nonlinearity : model.gravity
    T = _bore_float(param, a_in, u_in, u_out)
    a, l, r = T(a_in), T(u_in), T(u_out)
    all(isfinite,(a,l,r)) && a > 0 ||
        throw(ArgumentError("Require finite states and positive incident amplitude"))
    if model isa KdVModel
        α = T(model.nonlinearity)
        inv_in = l + 3a/α
        threshold = max(zero(T), α*(r-l)/3)
        out = max(zero(T), a + α*(l-r)/3)
        note = "KdV invariant in normalized amplitude coordinates"
    else
        model.beta == 0 || throw(ArgumentError("The invariant requires the classical SGN model"))
        l > 0 && r > 0 || throw(ArgumentError("The two depths must be positive"))
        head = interaction == :head_on
        f = _ph_sgn_function(T, interaction, effective)
        z = sqrt(a/l)
        isfinite(z) || throw(ArgumentError("Amplitude-to-depth ratio overflowed"))
        val = f(z)
        inv_in = l*exp(val)
        target = log(r/l)
        threshold = head || target <= 0 ? zero(T) :
                    l*_ph_inverse_sgn(f, target, false, effective)^2
        out = if l == r
            a
        elseif !head && (a <= threshold || val <= target)
            zero(T)
        else
            r*_ph_inverse_sgn(f, val-target, head, effective)^2
        end
        note = head ? "Exact head-on invariant. El fitting applies only to overtaking." :
                      "Simple mean and hydrodynamic reciprocity assumed"
    end
    return SolitonInteractionResult{T}(model, interaction, effective, out > 0,
                                       a, out, l, r, inv_in, threshold, note)
end

"""
    shoaling_undular_bore(A0, depth_fn, x_grid; x0=first(x_grid))

Follow a weakly nonlinear undular bore over slowly varying nondimensional
depth initially normalized to one. Integrate the transformed time and
leading displacement of [El et al. (2012)](@cite:El2012), equations
(2.11)–(2.13) and (4.4), from `x0`. The peak scales as `2A0/d` and
the background as `A0/d^(1/4)`. The fission flag detects decreasing depth
on the sampled grid. It does not locate individual emerging solitary waves.

```jldoctest
julia> using DispersiveHydrodynamics

julia> b = shoaling_undular_bore(0.1, x -> 1 - x/2, [0.0, 1.0]); b.leading_amplitude
2-element Vector{Float64}:
 0.2
 0.4
```
"""
function shoaling_undular_bore(A0::Real, depth_fn, x_grid; x0 = nothing)
    grid = collect(x_grid)
    isempty(grid) && throw(ArgumentError("The shoaling grid cannot be empty"))
    x0 === nothing && (x0 = first(grid))
    T = _bore_float(A0, grid, x0)
    x = T[xi for xi in grid]
    all(isfinite,x) && all(>(zero(T)),diff(x)) && isfinite(x0) &&
        isfinite(A0) && A0 >= 0 || throw(ArgumentError("Require a finite increasing grid and A0 ⩾ 0"))
    function depth(s)
        value = T(depth_fn(s))
        isfinite(value) && value > 0 || throw(ArgumentError("Depth must be positive and finite"))
        return value
    end
    d = T[depth(s) for s in x]
    depth(T(x0))
    β, peak, bg, time, shift = (similar(d) for _ in 1:5)
    quad = _ph_quadrature(T)
    t = σ = zero(T)
    start = T(x0)
    for i in eachindex(x)
        t += quad(s -> inv(sqrt(sqrt(depth(s)))^7), start, x[i])/6
        σ += quad(s -> inv(sqrt(depth(s))^5), start, x[i])/6
        root = sqrt(sqrt(d[i]))
        β[i], peak[i], bg[i] = d[i]^2*root, 2T(A0)/d[i], T(A0)/root
        time[i], shift[i] = t, 6T(A0)*σ
        start = x[i]
    end
    return ShoalingBoreResult{T}(x,d,time,β,peak,bg,shift,any(<(zero(T)),diff(d)))
end

# Signed X denotes (hk)² or −(hκ)². Rationalizing 1−G cancels X from
# dX/dlog(h), including at the two initial values X=0.
function _ph_sgn_dispersion(X::T, β) where {T}
    γ = one(T)/3 + β
    D = 1 + γ*X
    D > 0 || throw(DomainError(X, "SGN conjugate branch reached a pole"))
    f = sqrt((1+β*X)/D)
    df = -inv(6f*D^2)
    G = f + 2X*df
    dG = df*(3 - X*(2df/f + 4γ/D))
    rate = 3*(4-f)*D/(inv(1+f) + inv(f*D))
    return (; f, df, G, dG, rate)
end

function _ph_piston_sgn(model, h::T, hp, u, c, config) where {T}
    β = T(model.beta)
    ratio = 2log1p(u/(2c))
    if iszero(β)
        δh = _dh_brent(x -> _ph_logD(x)-ratio, -one(T)+eps(T), zero(T))
        δs = _dh_brent(x -> _ph_logD(x)+ratio, zero(T), T(3)-4eps(T))
        Xh = -3δh*(2+δh)/(1+δh)^2
        Xs = -3δs*(2+δs)/(1+δs)^2
    else
        rhs = (_, X) -> _ph_sgn_dispersion(X, β).rate
        integrate = t -> _dh_ode_dopri5(rhs, zero(T), zero(T), t;
            rtol = max(8eps(T), T(config.rtol)), atol = max(8eps(T), T(config.atol)),
            max_steps = config.max_steps)
        Xh, Xs = integrate(ratio), integrate(-ratio)
    end
    H, S = _ph_sgn_dispersion(Xh,β), _ph_sgn_dispersion(Xs,β)
    cp = c + u/2
    sm, sp = u + cp*H.G, c*S.f
    amplitude = -h*Xs/(3*(1+(β+one(T)/3)*Xs))
    kh, κs = sqrt(Xh)/hp, sqrt(-Xs)/h
    # Differentiate the edge speeds along their respective fitting curves.
    mh = (2 + H.G + 2H.dG*H.rate)/3
    ms = (2 + S.f + 2S.df*S.rate)/3
    γ = one(T)/3 + β
    ordered = u-cp < sm < u+cp && sp > c && sm < sp
    smooth = γ > β*S.f^4
    convex = 3 + 2β*Xh - β*γ*Xh^2 > 0
    monotone = mh < 0 && ms > 0
    failure = !smooth ? :peaked_crest : !convex ? :zero_dispersion :
              !monotone ? :linear_degeneracy : !ordered ? :ordering : :none
    note = !smooth ? "The limiting peaked crest precludes a smooth solitary wave" :
           failure == :none ? "Regular SGN simple wave" : "Formal continuation beyond a simple-wave limit"
    report = _ph_report(config, ordered && smooth, convex, monotone, mh, ms, failure, note)
    return EulerianDSWFit{T}(model, :right, (hp,u), (h,zero(T)), :dsw, :harmonic_left,
                             sm, sp, kh, κs, smooth ? amplitude : T(NaN), report)
end

function _ph_report(config, ordered, convex, monotone, mh::T, ms, failure, note) where {T}
    if !config.check_admissibility && failure == :none
        return AdmissibilityReport{T}(false,false,false,false,T(NaN),T(NaN),
                                       :unchecked,"Admissibility checks disabled")
    end
    return AdmissibilityReport{T}(failure == :none, ordered, convex, monotone,
                                   mh, ms, failure, note)
end

function _ph_piston_nls(model, h::T, hp, u, c, config) where {T}
    p = T(model.dispersion)
    cp = c + u/2
    sm, sp = cp, (8cp*(cp-c)+c^2)/(2cp-c)
    kh = 2sqrt(cp*(cp-c))/p
    amp = 4h*(cp-c)/c
    # The inverse width of the dark soliton is half its exponential decay rate.
    κ = sqrt(max(zero(T), cp^2 - (sm-u)^2))/p
    regular = u < 2c
    mh = -c*(4cp-c)/(3*(2cp-c)^2)
    report = _ph_report(config, regular, true, true, mh, one(T)/3,
        regular ? :none : :cavitation, regular ? "Dark soliton at the left edge" :
        "The simple shelf reaches cavitation. A fast piston needs a periodic region.")
    return EulerianDSWFit{T}(model, :right, (hp,u/(2p)), (h,zero(T)), :dsw,
                             :harmonic_right, sm, sp, kh, κ, amp, report)
end

function _ph_piston_kdv(model, h::T, u, config) where {T}
    α, d = T(model.nonlinearity), T(model.dispersion)
    hp = h + u
    v = T(model.linear_speed) + α*h
    jump = α*u
    if jump <= 0
        kind = iszero(jump) ? :constant : :rarefaction
        return DispersivePistonResult{T}(model,u,h,hp,kind,nothing,v+jump,v,zero(T))
    end
    sm, sp = d > 0 ? (v-jump,v+2jump/3) : (v+jump/3,v+2jump)
    k = sqrt(2jump/(3abs(d)))
    a = 2sign(d)*u
    report = _ph_report(config,true,true,true,-one(T),one(T)/3,:none,
                        "Classical KdV simple wave")
    fit = ScalarDSWFit{T}(model,hp,h,:dsw,d > 0 ? :harmonic_left : :harmonic_right,
                           sm,sp,k,k,a,report)
    return DispersivePistonResult{T}(model,u,h,hp,:dsw,fit,sm,sp,a)
end

"""
    dispersive_piston(model, u_piston, h0=1; gravity=model.gravity, config=ElFittingConfig())

Predict the right-going response to wall motion in still water. The SGN
shelf follows the simple-wave relation `h_p/h0 = (1+u_piston/(2c))²`
with `c = √(g h0)`. This distinguishes a prescribed piston speed from a
hydraulic jump depth ([Gavrilyuk et al. (2016)](@cite:Gavrilyuk2016)).
Classical SGN uses [El et al. (2006)](@cite:El2006), equation (49).
The modified model integrates the signed dispersion equation of the
simple wave using [Clamond et al. (2017)](@cite:Clamond2015c).

For defocusing NLS use ambient density `h0`, physical wall velocity and
sound speed `√(2pq h0)`. The amplitude is the positive dark-soliton depth.
The shelf approximation ends at cavitation. For scalar KdV the piston
prescribes a field increment above the ambient state `h0`, and the amplitude
is the signed solitary excess ([El and Hoefer (2016)](@cite:El2016)).
A receding wall gives a rarefaction with no shock fit.

```jldoctest
julia> using DispersiveHydrodynamics

julia> p = dispersive_piston(SerreGreenNaghdiModel(), 0.25); (p.wave_type, p.piston_depth)
(:dsw, 1.265625)
```
"""
function dispersive_piston(model::Union{SerreGreenNaghdiModel, KdVModel, DefocusingNLSModel},
                           u_piston::Real, h0::Real = 1;
                           gravity::Real = model isa SerreGreenNaghdiModel ? model.gravity : 1,
                           config::ElFittingConfig = ElFittingConfig())
    param = model isa SerreGreenNaghdiModel ? model.beta : model.nonlinearity
    T = _bore_float(u_piston, h0, gravity, param)
    u, h, g = T(u_piston), T(h0), T(gravity)
    all(isfinite,(u,h,g)) || throw(ArgumentError("Piston parameters must be finite"))
    model isa KdVModel && return _ph_piston_kdv(model,h,u,config)
    h > 0 && g > 0 || throw(ArgumentError("Require positive ambient depth and gravity"))
    if model isa SerreGreenNaghdiModel
        m = SerreGreenNaghdiModel{T}(g,T(model.beta))
        c = sqrt(g*h)
    else
        m = model
        c = sqrt(2T(m.dispersion)*T(m.nonlinearity)*h)
    end
    hp = h*max(zero(T),1 + u/(2c))^2
    if u <= 0
        kind = iszero(u) ? :constant : :rarefaction
        return DispersivePistonResult{T}(m,u,h,hp,kind,nothing,max(-2c,c+3u/2),c,zero(T))
    end
    fit = m isa SerreGreenNaghdiModel ? _ph_piston_sgn(m,h,hp,u,c,config) :
                                        _ph_piston_nls(m,h,hp,u,c,config)
    return DispersivePistonResult{T}(m,u,h,hp,:dsw,fit,fit.s_minus,fit.s_plus,fit.a_solitary)
end

# Use the first threshold crossing from each exterior plateau. This works
# even when both edges have moved to the same side of the initial jump.
function _ph_crossing(x, u, i, outside, level, cutoff)
    checkbounds(Bool,x,outside) || return x[i]
    lo = abs(u[outside]-level)
    hi = abs(u[i]-level)
    return x[outside] + (x[i]-x[outside])*(cutoff-lo)/(hi-lo)
end

function _ph_crest(x, u, i)
    if i == firstindex(u) || i == lastindex(u)
        return x[i], u[i]
    end
    l, r = x[i]-x[i-1], x[i+1]-x[i]
    a, b = (u[i]-u[i-1])/l, (u[i+1]-u[i])/r
    curvature = (b-a)/(l+r)
    iszero(curvature) && return x[i], u[i]
    offset = clamp(-(a+l*curvature)/(2curvature), -l, r)
    return x[i]+offset, u[i]-curvature*offset^2
end

"""
    measure_dsw_edges(x, u, uL, uR, t; x0=0, threshold=0.05)

Estimate the apparent speeds of a single step from a snapshot at time `t`.
Scan inward from each plateau for departures exceeding `threshold abs(uL−uR)`.
The peak is the magnitude of the largest solitary excursion above or below
its adjacent plateau. Estimate the harmonic wavenumber from nearby crest
spacings. Unresolved speeds or wavelengths return `NaN`. These finite-time
threshold estimates depend on the window and differ from the limiting
Whitham edges of [El and Hoefer (2016)](@cite:El2016).

```jldoctest
julia> using DispersiveHydrodynamics

julia> x = collect(-2.0:2.0); u = [1.0, 1.0, 2.0, 1.0, 0.0];

julia> measure_dsw_edges(x, u, 1.0, 0.0, 1.0).a_peak
2.0
```
"""
function measure_dsw_edges(x::AbstractVector, u::AbstractVector, uL::Real, uR::Real, t::Real;
                           x0::Real = 0, threshold::Real = 1//20)
    length(x) == length(u) || throw(DimensionMismatch("Grid and profile lengths differ"))
    T = _bore_float(x,u,uL,uR,t,x0,threshold)
    xx, yy = T.(collect(x)), T.(collect(u))
    (length(xx) >= 3 && all(isfinite,xx) && all(isfinite,yy) && all(>(zero(T)),diff(xx)) &&
        all(isfinite,(uL,uR,t,x0,threshold)) && 0 < threshold < 1 && t >= 0) ||
        throw(ArgumentError("Require finite data on an increasing grid, t ⩾ 0 and 0 < threshold < 1"))
    L, R = T(uL), T(uR)
    nan = T(NaN)
    absent = (s_minus=nan, s_plus=nan, a_peak=zero(T), k_edge=nan)
    L == R && return absent
    cutoff = T(threshold)*abs(L-R)
    i = findfirst(y -> abs(y-L) > cutoff, yy)
    j = findlast(y -> abs(y-R) > cutoff, yy)
    (isnothing(i) || isnothing(j) || i > j) && return absent
    xl = _ph_crossing(xx, yy, i, i-1, L, cutoff)
    xr = _ph_crossing(xx, yy, j, j+1, R, cutoff)
    _, top = _ph_crest(xx, yy, argmax(yy))
    _, bottom = _ph_crest(xx, yy, argmin(yy))
    up, down = top - min(L,R), max(L,R) - bottom
    from_left = (up >= down) == (L > R)
    # The small oscillations occur on the opposite side to the solitary crest.
    indices = from_left ? (max(i,2):min(j,length(xx)-1)) :
                          (min(j,length(xx)-1):-1:max(i,2))
    peaks = T[]
    for n in indices
        if yy[n-1] < yy[n] >= yy[n+1] && abs(yy[n] - (from_left ? L : R)) > cutoff/2
            push!(peaks, first(_ph_crest(xx,yy,n)))
            length(peaks) == 3 && break
        end
    end
    k = length(peaks) < 2 ? nan : 2T(pi)*(length(peaks)-1)/abs(last(peaks)-first(peaks))
    return (s_minus = iszero(t) ? nan : (xl-T(x0))/T(t),
            s_plus = iszero(t) ? nan : (xr-T(x0))/T(t),
            a_peak = max(up,down), k_edge = k)
end

const _PhScalar = Union{KdVModel,GardnerModel,ModifiedKdVModel,BBMModel,
                        BenjaminOnoModel,KawaharaModel,WhithamModel}

# Frequency convention exp(i(kx−ωt)). The linear propagator is exp(−iωt).
_ph_frequency(m::KdVModel,k) = m.linear_speed*k - m.dispersion*k^3
_ph_frequency(m::GardnerModel,k) = m.linear_speed*k - k^3
_ph_frequency(m::ModifiedKdVModel,k) = -m.dispersion*k^3
_ph_frequency(m::KawaharaModel,k) = -m.third_order*k^3 + m.fifth_order*k^5
_ph_frequency(m::BenjaminOnoModel,k) = -m.dispersion*k*abs(k)
_ph_frequency(m::BBMModel,k) = m.linear_speed*k/(1+m.dispersion*k^2)
function _ph_frequency(m::WhithamModel,k)
    iszero(k) && return zero(k)
    q = m.depth*k
    return k*(sqrt(m.gravity*m.depth*(1+m.bond*q^2)*tanh(q)/q) - m.frame_speed)
end

_ph_flux(m::_PhScalar, u) = m.nonlinearity*u^2/2
_ph_flux(m::GardnerModel, u) = (3-2m.alpha*u)*u^2
_ph_flux(m::ModifiedKdVModel, u) = 2m.sign*u^3
_ph_inverse(y) = real.(_dh_ifft(y))

function _ph_scalar_flow(m, field, k, mask, dt)
    ω = _ph_frequency.(Ref(m), k)
    half = cis.((-dt/2).*ω)
    full = half.^2
    derivative = complex.(zero(eltype(k)), -k .* mask)
    if m isa BBMModel
        derivative ./= 1 .+ m.dispersion .* k.^2
    end
    function nonlinear(y)
        flux = _ph_flux.(Ref(m), _ph_inverse(y))
        return derivative .* _dh_fft(flux)
    end
    # Lawson RK4 in the interaction representation. Each intermediate
    # stage propagates only through its own remaining linear time interval.
    function advance(y)
        f1 = nonlinear(y)
        f2 = nonlinear(@. half*(y + (dt/2)*f1))
        f3 = nonlinear(@. half*y + (dt/2)*f2)
        f4 = nonlinear(@. full*y + dt*half*f3)
        return @. full*y + (dt/6)*(full*f1 + 2half*(f2+f3) + f4)
    end
    return _dh_fft(field).*mask, advance, y -> (_ph_inverse(y), nothing)
end

function _ph_nls_flow(m, density, phase_gradient, k, dt)
    T = eltype(k)
    # Separate a constant phase gradient to allow nonintegral phase winding
    # on the periodic box. The periodic remainder evolves in the shifted band.
    carrier = sum(phase_gradient)/length(k)
    phase_hat = _dh_fft(phase_gradient)
    for i in eachindex(k)
        phase_hat[i] = iszero(k[i]) ? zero(Complex{T}) : phase_hat[i]/complex(zero(T), k[i])
    end
    ψ = sqrt.(density) .* cis.(_ph_inverse(phase_hat))
    frequencies = k .+ carrier
    frequencies[length(k)÷2+1] = carrier - length(k)*k[2]/2
    linear = cis.((-dt*m.dispersion) .* frequencies.^2)
    half = -dt*m.nonlinearity/2
    function advance(y)
        a = y .* cis.(half .* abs2.(y))
        b = _dh_ifft(linear .* _dh_fft(a))
        return b .* cis.(half .* abs2.(b))
    end
    function observe(y)
        ρ = abs2.(y)
        dy = _dh_ifft(complex.(zero(T),k) .* _dh_fft(y))
        v = T[iszero(ρ[i]) ? T(NaN) : carrier + imag(conj(y[i])*dy[i])/ρ[i] for i in eachindex(y)]
        return ρ, v
    end
    return ψ, advance, observe
end

# Multiplying the elliptic momentum equation by h gives a symmetric
# positive operator. Precondition by the inverse at the mean depth.
function _ph_sgn_velocity(h, q, γ, k, dx)
    T = eltype(k)
    minimum(h) > 0 || throw(DomainError(minimum(h), "SGN lost positive depth"))
    hb = sum(h)/length(h)
    factor = inv.(hb .+ (γ*hb^3).*k.^2)
    precondition = x -> _ph_inverse(factor .* _dh_fft(x))
    h3 = h.^3
    apply = u -> h.*u .- γ.*dx(h3.*dx(u))
    rhs = h.*q
    u = precondition(rhs)
    r = rhs - apply(u)
    tol = 32eps(T)*norm(rhs)
    norm(r) <= tol && return u
    z = precondition(r)
    p = copy(z)
    rz = dot(r,z)
    for _ in 1:max(32,length(h))
        Ap = apply(p)
        α = rz/dot(p,Ap)
        @. u += α*p
        @. r -= α*Ap
        norm(r) <= tol && return u
        z = precondition(r)
        next = dot(r,z)
        @. p = z + (next/rz)*p
        rz = next
    end
    error("SGN elliptic velocity iteration did not converge")
end

function _ph_sgn_flow(m, depth, velocity, k, mask, dt)
    T = eltype(k)
    β, g = T(m.beta), T(m.gravity)
    γ = one(T)/3 + β
    ik = complex.(zero(T), k)
    dx = v -> _ph_inverse(ik .* _dh_fft(v))
    div = v -> _ph_inverse((ik .* mask) .* _dh_fft(v))
    q = velocity .- γ .* dx(depth.^3 .* dx(velocity)) ./ depth
    function observe(y)
        h = y[:,1]
        return h, _ph_sgn_velocity(h,view(y,:,2),γ,k,dx)
    end
    function rhs(y, _)
        h, u = observe(y)
        ux, momentum = dx(u), view(y,:,2)
        flux = @. u*momentum + g*h - u^2/2 - (3γ/2)*h^2*ux^2
        if !iszero(β)
            hx = dx(h)
            hxx = dx(hx)
            @. flux -= β*g*(h^2*hxx + h*hx^2)
        end
        return hcat(-div(h.*u), -div(flux))
    end
    advance = y -> _dh_rk4_step(rhs,y,zero(T),dt)
    return hcat(depth,q), advance, observe
end

function _ph_run_flow(flow, times, nsteps)
    y, advance, observe = flow
    T = eltype(times)
    primary = Vector{T}[]
    secondary = Vector{T}[]
    for j in eachindex(times)
        if j > 1
            for _ in 1:nsteps
                y = advance(y)
            end
        end
        h, u = observe(y)
        all(isfinite,h) || error("Nonfinite simulation profile. Reduce dt or resolve the step.")
        push!(primary, h)
        isnothing(u) || push!(secondary,u)
    end
    return primary, secondary
end

_ph_state(v::Real) = (v,zero(v))
_ph_state(v::Tuple{Real,Real}) = v

"""
    simulate_dispersive_step(model, uL, uR; config=PDESimulationConfig())

Evolve a smooth doubled step on a periodic Fourier grid, saving the primary
field at equally spaced times. The jump of interest starts at `L/4`.
Measurements use the right half-box. Choose a box large enough to avoid
contamination by the return step and resolve the transition and short waves.

Scalar waves use integrating-factor RK4 with the full Fourier dispersion
and conservative fluxes ([El and Hoefer (2016)](@cite:El2016),
[Kamchatnov et al. (2012)](@cite:Kamchatnov2012),
[Congy et al. (2021)](@cite:Congy2021), [Marchant and Smyth (2012)](@cite:Marchant2012),
[Sprenger and Hoefer (2017)](@cite:Sprenger2016) and [An et al. (2018)](@cite:An2018a)).
The scalar cutoff removes aliasing of the quadratic or cubic flux.
The linear propagator treats dispersion exactly. The time step still
needs to resolve nonlinear transport.

For defocusing NLS use a density or `(density, phase_gradient)`. Symmetric
splitting evolves the complex field. For SGN use a depth or `(depth, velocity)`.
Explicit RK4 evolves depth and tangential momentum with a preconditioned
elliptic velocity solve at every stage ([Clamond et al. (2017)](@cite:Clamond2015c)).
Scalar input gives zero initial secondary field in either system.
The SGN cutoff filters fluxes. NLS preserves its unitary split flows.

```jldoctest
julia> using DispersiveHydrodynamics

julia> cfg = PDESimulationConfig(N=64, t_end=0.01, n_snapshots=2);

julia> run = simulate_dispersive_step(KdVModel(), 1.0, 0.0; config=cfg);

julia> (length(run.profiles), length(run.x), run.step_position)
(2, 64, 30.0)
```
"""
function simulate_dispersive_step(model::Union{_PhScalar,DefocusingNLSModel,SerreGreenNaghdiModel},
                                  uL, uR; config::PDESimulationConfig = PDESimulationConfig())
    if model isa _PhScalar && !(uL isa Real && uR isa Real)
        throw(ArgumentError("Scalar models require real states"))
    end
    left, right = _ph_state(uL), _ph_state(uR)
    param = getfield(model,1)
    T = _bore_float(param, left..., right..., config.L)
    L, R, vl, vr = T(left[1]), T(right[1]), T(left[2]), T(right[2])
    all(isfinite,(L,R,vl,vr)) || throw(ArgumentError("The initial states must be finite"))
    if model isa SerreGreenNaghdiModel
        min(L,R) > 0 || throw(ArgumentError("SGN depths must be positive"))
    elseif model isa DefocusingNLSModel
        min(L,R) >= 0 || throw(ArgumentError("NLS densities must be nonnegative"))
    end
    N, ns = config.N, config.n_snapshots
    box, width, final_time = T(config.L), T(config.transition_width), T(config.t_end)
    steps = ceil(Int, (final_time/(ns-1))/T(config.dt))
    dt = iszero(steps) ? zero(T) : final_time/((ns-1)*steps)
    times = T[final_time*(T(i)/(ns-1)) for i in 0:(ns-1)]
    x0 = box/4
    x = T[box*((i-N÷2)/T(N)) for i in 0:(N-1)]
    shape = @. (tanh((x+x0)/width) - tanh((x-x0)/width))/2
    field = @. R + (L-R)*shape
    modes = Int[i < N÷2 ? i : i-N for i in 0:(N-1)]
    k = (2T(pi)/box) .* modes
    k[N÷2+1] = zero(T)  # odd differentiation on the real Nyquist mode
    order = model isa Union{GardnerModel,ModifiedKdVModel} ? 3 : 2
    cutoff = config.dealias ? (N-1)÷(order+1) : N÷2
    mask = abs.(modes) .<= cutoff
    if model isa _PhScalar
        flow = _ph_scalar_flow(model,field,k,mask,dt)
    else
        velocity = @. vr + (vl-vr)*shape
        flow = model isa DefocusingNLSModel ? _ph_nls_flow(model,field,velocity,k,dt) :
                                             _ph_sgn_flow(model,field,velocity,k,mask,dt)
    end
    profiles, secondary = _ph_run_flow(flow,times,steps)
    window = (N÷2 + 1):N
    edges = measure_dsw_edges(view(x,window), view(last(profiles),window), L,R,final_time; x0=x0)
    return PDESimulationResult{T}(model, x, times, profiles, secondary,
                                  edges.s_minus, edges.s_plus, edges.a_peak, x0)
end
