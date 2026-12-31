# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The self-similar solutions below use elliptic parameter m, the square of
# the modulus. The phase offset is free at leading modulation order.
function _fan_coordinates(x,t)
    _wave_check(x,t)
    t >= 0 || throw(DomainError(t,"time must be nonnegative"))
    iszero(t) && return x < 0 ? -oftype(x,Inf) : oftype(x,Inf)
    return x/t
end

# A = (K−E)/(m K) stays regular as m tends to zero. Use the AGM
# Legendre sum divided by m before subtraction for small parameters.
function _modulation_elliptics(m::T) where T
    K = elliptic_K(m)
    E = elliptic_E(m)
    A = if m <= one(T)/8
        a, b = one(T),sqrt(1-m)
        ratio = one(T)/2
        scale = one(T)
        while a != b
            c = (a-b)/2
            term = scale*c^2/m
            ratio += term
            term <= eps(T) && break
            a,b = (a+b)/2,sqrt(a*b)
            scale *= 2
        end
        ratio
    else
        (K-E)/(m*K)
    end
    return K, E/K, A
end

"""
    kdv_whitham_speeds(r1, r2, r3)

Compute all three characteristic velocities for ordered invariants in the
`6u u_x` normalization [Gurevich and Pitaevskii (1974)](@cite:Gurevich1974).
Coincident roots use the harmonic and solitary limits.

```jldoctest
julia> using DispersiveHydrodynamics

julia> w = kdv_whitham_speeds(0, 0, 1); (w.V1, w.V2, w.V3)
(-6.0, -6.0, 6.0)
```
"""
function kdv_whitham_speeds(r1::Real,r2::Real,r3::Real)
    T = _wave_float(r1,r2,r3)
    a,b,c = T.((r1,r2,r3))
    _wave_check(a,b,c)
    a <= b <= c || throw(DomainError((a,b,c),"require r1 ⩽ r2 ⩽ r3"))
    V = 2*(a+b+c)
    d = c-a
    if a == b
        return KdVWhithamState(a,b,c,zero(T),2sqrt(d),V,V-8d,V-8d,6c)
    elseif b == c
        return KdVWhithamState(a,b,c,one(T),zero(T),V,6a,V,V)
    end
    m = (b-a)/d
    if m >= 1
        return KdVWhithamState(a,b,c,one(T),zero(T),V,6a,V,V)
    end
    K,μ,A = _modulation_elliptics(m)
    return KdVWhithamState(a,b,c,m,T(pi)*sqrt(d)/K,V,
                           V-4d/A,V-4*(c-b)/(1-A),V+4*(c-b)/μ)
end

"""
    kdv_cnoidal_profile(r1, r2, r3, x, t; phase0=0)

Evaluate the periodic KdV travelling wave with frozen invariants.
The offset is in units of the Jacobi argument
[El and Hoefer (2016)](@cite:El2016).

```jldoctest
julia> using DispersiveHydrodynamics

julia> kdv_cnoidal_profile(0, 1, 1, 0, 0)
2.0
```
"""
function kdv_cnoidal_profile(r1::Real,r2::Real,r3::Real,x::Real,t::Real; phase0=0)
    T = _wave_float(r1,r2,r3,x,t,phase0)
    w = kdv_whitham_speeds(T(r1),T(r2),T(r3))
    d = w.r3-w.r1
    θ = sqrt(d)*(T(x)-w.V*T(t))+T(phase0)
    dn = jacobi_elliptic(θ,w.m)[3]
    return w.r1+w.r2-w.r3+2d*dn^2
end

_default_kdv(T) = KdVModel{T}(T(6),one(T),zero(T))
_default_bo(T) = BenjaminOnoModel{T}(T(2),one(T))
_default_gardner(T) = GardnerModel{T}(one(T),zero(T))
_default_nls(T) = DefocusingNLSModel{T}(one(T)/2,one(T))

"""
    kdv_riemann_solve(uL, uR; model=KdVModel())

Solve a step by the modulation construction of
[Gurevich and Pitaevskii (1974)](@cite:Gurevich1974).
Edges are ordered in space. The fields `k_minus` and `a_plus` retain the
harmonic wavenumber and signed solitary displacement under reflection.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = kdv_riemann_solve(1, 0); (s.s_minus, s.s_plus, s.k_minus, s.a_plus)
(-6.0, 4.0, 2.0, 2.0)
```
"""
function kdv_riemann_solve(uL::Real,uR::Real; model::KdVModel=_default_kdv(_wave_float(uL,uR)))
    T = _wave_type(model,uL,uR)
    l,r = T(uL),T(uR)
    _wave_check(l,r)
    α,d,c = T(model.nonlinearity),T(model.dispersion),T(model.linear_speed)
    m = KdVModel{T}(α,d,c)
    jump = α*(l-r)
    if jump <= 0
        return KdVRiemannSolution(m,l,r,iszero(jump) ? :constant : :rarefaction,
                                  c+α*l,c+α*r,zero(T),zero(T))
    end
    h,s = d > 0 ? (l,r) : (r,l)
    sh = c+α*(2s-h)
    ss = c+α*(s+2h)/3
    return KdVRiemannSolution(m,l,r,:dsw,min(sh,ss),max(sh,ss),
                              sqrt(2jump/(3abs(d))),2*(h-s))
end

function _kdv_middle(a::T,c,ξ) where T
    ξ <= 12a-6c && return kdv_whitham_speeds(a,a,c)
    ξ >= 2a+4c && return kdv_whitham_speeds(a,c,c)
    f(b) = kdv_whitham_speeds(a,b,c).V2-ξ
    b = _dh_brent(f,a,c;atol=eps(T)*(c-a),max_iter=512)
    return kdv_whitham_speeds(a,b,c)
end

"""
    kdv_riemann_evaluate(sol, x, t; phase0=0)

Invert the middle characteristic at `x/t` and evaluate the local wave, its
period mean and its envelope [El and Hoefer (2016)](@cite:El2016).
The returned invariants use the normalized, reflected frame if dispersion
is negative. The leading modulation does not determine the absolute phase.

```jldoctest
julia> using DispersiveHydrodynamics

julia> kdv_riemann_evaluate(kdv_riemann_solve(0, 1), 3, 1).u
0.5
```
"""
function kdv_riemann_evaluate(sol::KdVRiemannSolution{T},x::Real,t::Real;phase0=0) where T
    ξ = _fan_coordinates(T(x),T(t))
    _wave_check(phase0)
    m = sol.model
    α,c,d = m.nonlinearity,m.linear_speed,m.dispersion
    dir = sign(d)
    scale = dir*α/6
    if sol.wave_type !== :dsw || ξ < sol.s_minus || ξ > sol.s_plus
        region = sol.wave_type === :constant ? :constant :
                 ξ <= sol.s_minus ? :left : ξ >= sol.s_plus ? :right : :rarefaction
        u = region === :rarefaction ? (ξ-c)/α : region === :right ? sol.u_right : sol.u_left
        r = scale*u
        return (u=u,mean_u=u,envelope_min=u,envelope_max=u,m=zero(T),k=zero(T),
                r1=r,r2=r,r3=r,region=region)
    end
    lo,hi = minmax(scale*sol.u_left,scale*sol.u_right)
    w = _kdv_middle(lo,hi,dir*(ξ-c))
    center = lo+w.r2-hi
    μ = w.m == 1 ? zero(T) : elliptic_E(w.m)/elliptic_K(w.m)
    phase = sqrt((hi-lo)/abs(d))*(dir*(T(x)-c*T(t))-w.V*T(t))+T(phase0)
    dn = jacobi_elliptic(phase,w.m)[3]
    u = (center+2*(hi-lo)*dn^2)/scale
    mean_u = (center+2*(hi-lo)*μ)/scale
    a,b = minmax((lo+hi-w.r2)/scale,(w.r2+hi-lo)/scale)
    return (u=u,mean_u=mean_u,envelope_min=a,envelope_max=b,m=w.m,k=w.k/sqrt(abs(d)),
            r1=lo,r2=w.r2,r3=hi,region=:dsw)
end


"""
    nls_whitham_speeds(r1, r2, r3, r4)

Return wavelength, trough density and the four defocusing NLS characteristics
from the wavelength derivatives of [El and Hoefer (2016)](@cite:El2016).
The parameter is the elliptic parameter, and the velocity normalization
uses dispersion one half and unit nonlinearity.

```jldoctest
julia> using DispersiveHydrodynamics

julia> w = nls_whitham_speeds(-1, 0, 0, 1); (w.m, w.V2, w.V3, w.rho_min)
(1.0, 0.0, 0.0, 0.0)
```
"""
function nls_whitham_speeds(r1::Real,r2::Real,r3::Real,r4::Real)
    T = _wave_float(r1,r2,r3,r4)
    a,b,c,d = T.((r1,r2,r3,r4))
    _wave_check(a,b,c,d)
    a <= b <= c <= d || throw(DomainError((a,b,c,d),"require r1 ⩽ r2 ⩽ r3 ⩽ r4"))
    x,y,z = b-a,c-b,d-c
    p,q,D = c-a,d-b,d-a
    V = (a+b+c+d)/2
    trough = ((z-x)/2)^2
    m = iszero(y) ? one(T) : (x/p)*(z/q)
    if m >= 1
        return NLSWhithamState(a,b,c,d,one(T),T(Inf),V,V-x,V,V,V+z,trough)
    end
    # Factoring x and z from the wavelength derivatives removes the
    # indeterminacies at either of the two harmonic limits.
    K,_,A = _modulation_elliptics(m)
    v1 = V-D*p/(p+z*A)
    v2 = V-y*q/(y+z*(1-A))
    v3 = V+y*p/(y+x*(1-A))
    v4 = V+D*q/(q+x*A)
    return NLSWhithamState(a,b,c,d,m,2K/sqrt(p*q),V,v1,v2,v3,v4,trough)
end


_nls_normalized(m) = m.nonlinearity/(2m.dispersion)
_nls_edges1(a,b,c,d) = (nls_whitham_speeds(c,c,a,b).V2,
                        nls_whitham_speeds(c,min(a,d),a,b).V2)
_nls_edges2(a,b,c,d) = (nls_whitham_speeds(c,d,max(a,d),b).V3,
                        nls_whitham_speeds(c,d,b,b).V3)

"""
    nls_riemann_classify(rhoL, uL, rhoR, uR; model=DefocusingNLSModel())

Classify the ordering of the two pairs of half-invariants.
The four shelf patterns, dry gap and periodic middle follow
[El and Hoefer (2016)](@cite:El2016). A black soliton is a vacuum point
even when the intermediate density stays positive.

```jldoctest
julia> using DispersiveHydrodynamics

julia> nls_riemann_classify(4, 0, 1, 0).regime
:rw_dsw
```
"""
function nls_riemann_classify(rhoL::Real,uL::Real,rhoR::Real,uR::Real;
                              model=_default_nls(_wave_float(rhoL,uL,rhoR,uR)))
    s = nls_riemann_solve(rhoL,uL,rhoR,uR;model)
    return (regime=s.regime,invariants_left=s.invariants_left,
            invariants_right=s.invariants_right,has_vacuum=s.has_vacuum,
            cavitation_in_dsw=s.cavitation_in_dsw)
end

"""
    nls_riemann_solve(rhoL, uL, rhoR, uR; model=DefocusingNLSModel())

Solve a defocusing step in density and phase gradient using the half-invariants
of [El and Hoefer (2016)](@cite:El2016). Speeds include the physical factor
`2p`. A periodic middle has no constant shelf and returns `NaN` for its
two shelf fields. For a dry interval `vacuum_xi` locates its centre.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = nls_riemann_solve(9, 0, 1, 0); (s.rho_middle, s.u_middle, s.cavitation_in_dsw)
(4.0, 2.0, true)
```
"""
function nls_riemann_solve(rhoL::Real,uL::Real,rhoR::Real,uR::Real;
                           model::DefocusingNLSModel=_default_nls(_wave_float(rhoL,uL,rhoR,uR)))
    T = _wave_type(model,rhoL,uL,rhoR,uR)
    m = DefocusingNLSModel{T}(T(model.dispersion),T(model.nonlinearity))
    l,u = _wave_state(m,(rhoL,uL),T)
    r,v = _wave_state(m,(rhoR,uR),T)
    factor = 2m.dispersion
    g = _nls_normalized(m)
    p,q = sqrt(g*l),sqrt(g*r)
    a,b,c,d = u/2-p,u/2+p,v/2-q,v/2+q
    # An initial vacuum carries no phase information. Extend the invariant
    # of the wet rarefaction continuously to its dry edge.
    iszero(l) && !iszero(r) && (a = b = c)
    iszero(r) && !iszero(l) && (c = d = b)
    dry = b <= c || iszero(l) || iszero(r)
    periodic = a > d && !dry
    mid_h = dry ? zero(T) : periodic ? T(NaN) : ((b-c)/2)^2/g
    mid_u = periodic ? T(NaN) : b+c
    vacuum = dry ? factor*(b+c) : T(NaN)
    cavitation = false
    if (l == r && u == v) || iszero(l+r)
        regime = :constant
        mid_h,mid_u = l,u
        e1,e2 = (u-p,u-p),(v+q,v+q)
    elseif dry
        regime = :dry_vacuum
        e1,e2 = (2b-3p,2b),(2c,2c+3q)
    else
        regime = periodic ? :periodic :
                 a == c ? (b > d ? :dsw2 : :rw2) :
                 b == d ? (a > c ? :dsw1 : :rw1) :
                 a > c ? (b > d ? :dsw_dsw : :dsw_rw) :
                         (b > d ? :rw_dsw : :rw_rw)
        e1 = a > c ? _nls_edges1(a,b,c,d) : (u-p,(3c+b)/2)
        e2 = b > d ? _nls_edges2(a,b,c,d) : ((c+3b)/2,v+q)
        # The minimum density vanishes when the outer spectral gaps agree.
        r2, r3 = b-a+c, b-d+c
        if a > c && c <= r2 <= min(a,d)
            vacuum = factor*nls_whitham_speeds(c,r2,a,b).V2
            cavitation = true
        elseif b > d && max(a,d) <= r3 <= b
            vacuum = factor*nls_whitham_speeds(c,d,r3,b).V3
            cavitation = true
        end
    end
    return NLSRiemannSolution(m,l,u,r,v,(a,b),(c,d),regime,mid_h,mid_u,
                              factor .* e1,factor .* e2,dry || cavitation,vacuum,cavitation)
end

function _nls_periodic(w,x,t,g)
    a,b,c,d = w.r1,w.r2,w.r3,w.r4
    θ = sqrt((d-b)*(c-a))*(x-w.V*t)
    sn = first(jacobi_elliptic(θ,w.m))
    amp = (d-c)*(b-a)
    density = w.rho_min + amp*sn^2
    # Fix the sign of the mass flux by matching u=c+d when b=a.
    flux = (c+d-a-b)*(b+d-a-c)*(a+d-b-c)/8
    u = iszero(density) ? oftype(density,NaN) : w.V+flux/density
    return density/g,u,w.rho_min/g,(w.rho_min+amp)/g,w.m
end

"""
    nls_riemann_evaluate(sol, x, t)

Evaluate the density and phase gradient at leading modulation order
[El and Hoefer (2016)](@cite:El2016). The local periodic phase has zero
offset. The vacuum flag identifies a zero lower envelope, independent of
phase. At zero density the phase gradient is undefined.

```jldoctest
julia> using DispersiveHydrodynamics

julia> nls_riemann_evaluate(nls_riemann_solve(4, 0, 1, 0), 0, 1).rho
2.25
```
"""
function nls_riemann_evaluate(sol::NLSRiemannSolution{T},x::Real,t::Real) where T
    ξ = _fan_coordinates(T(x),T(t))
    g = _nls_normalized(sol.model)
    scale = 2sol.model.dispersion
    η = ξ/scale
    a,b = sol.invariants_left
    c,d = sol.invariants_right
    l1,r1 = sol.wave1_speeds
    l2,r2 = sol.wave2_speeds
    flat(h,u,r) = (rho=h,u=iszero(h) ? T(NaN) : u,rho_min=h,rho_max=h,
                   m=zero(T),region=r,vacuum=iszero(h))
    sol.regime === :constant && return flat(sol.rho_left,sol.u_left,:constant)
    ξ < l1 && return flat(sol.rho_left,sol.u_left,:left)
    ξ > r2 && return flat(sol.rho_right,sol.u_right,:right)
    if sol.regime === :dry_vacuum && r1 <= ξ <= l2
        return flat(zero(T),T(NaN),:vacuum)
    elseif ξ <= r1 && l1 < r1
        if a <= c
            y = (2η-b)/3
            return flat(((b-y)/2)^2/g,y+b,:rw1)
        end
        region = :dsw1
        f1(y) = nls_whitham_speeds(c,y,a,b).V2-η
        y = ξ == l1 ? c : ξ == r1 ? min(a,d) :
            _dh_brent(f1,c,min(a,d);atol=eps(T)*(b-c),max_iter=512)
        w = nls_whitham_speeds(c,y,a,b)
    elseif ξ >= l2 && l2 < r2
        if b <= d
            y = (2η-c)/3
            return flat(((y-c)/2)^2/g,y+c,:rw2)
        end
        region = :dsw2
        f2(y) = nls_whitham_speeds(c,d,y,b).V3-η
        y = ξ == l2 ? max(a,d) : ξ == r2 ? b :
            _dh_brent(f2,max(a,d),b;atol=eps(T)*(b-c),max_iter=512)
        w = nls_whitham_speeds(c,d,y,b)
    elseif sol.regime === :periodic
        region = :periodic
        w = nls_whitham_speeds(c,d,a,b)
    else
        return flat(sol.rho_middle,sol.u_middle,:shelf)
    end
    rho,u,rho_min,rho_max,m = _nls_periodic(w,T(x),scale*T(t),g)
    vacuum = rho_min <= (64eps(T))^2*rho_max || ξ == sol.vacuum_xi
    return (;rho,u,rho_min,rho_max,m,region,vacuum)
end


# Normalize the sign of dispersion by reflection, keeping amplitudes in the
# original physical units. The map w is the common KdV spectral coordinate.
function _gardner_data(m::_CubicFlux,uL,uR)
    T = _wave_type(m,uL,uR)
    _wave_check(uL,uR)
    dir = T(sign(_third(m)))
    L,R = dir > 0 ? (T(uL),T(uR)) : (T(uR),T(uL))
    if m isa GardnerModel
        α,c = T(m.alpha),T(m.linear_speed)
        C = iszero(α) ? T(Inf) : inv(2α)
        W = C/2
        l,r = L*(1-α*L),R*(1-α*R)
    else
        α = -dir*m.sign
        c = C = W = zero(T)
        l,r = -α*L^2,-α*R^2
    end
    return (;L,R,l,r,α,c,C,W,dir,scale=sqrt(abs(T(_third(m)))))
end

"""
    gardner_classify_step(uL, uR; model=GardnerModel())

Select the cnoidal, rarefaction, kink or contact segments in spatial order
from the flux branches of [Kamchatnov et al. (2012)](@cite:Kamchatnov2012)
and [El et al. (2017)](@cite:El2017). A focusing compression across the
inflection joins a partial trigonometric wave directly to a cnoidal wave.

```jldoctest
julia> using DispersiveHydrodynamics

julia> gardner_classify_step(0, 1).regime
:kink
```
"""
function gardner_classify_step(uL::Real,uR::Real;
                               model::_CubicFlux=_default_gardner(_wave_float(uL,uR)))
    (;L,R,l,r,α,C,dir) = _gardner_data(model,uL,uR)
    branch = iszero(α) ? :kdv : α > 0 ? :defocusing : :focusing
    crossing = min(L,R) < C < max(L,R)
    regime,segments = if L == R
        :constant,[:constant]
    elseif !crossing
        l > r ? (:cnoidal,[:cnoidal]) : (:rarefaction,[:rarefaction])
    elseif L+R == 2C || l == r
        α > 0 ? (:kink,[:kink]) : (:contact,[:contact])
    elseif α > 0
        l > r ? (:cnoidal_kink,[:cnoidal,:kink]) : (:rarefaction_kink,[:rarefaction,:kink])
    elseif l > r
        :double_bore,[:trigonometric,:cnoidal]
    else
        :contact_rarefaction,[:contact,:rarefaction]
    end
    dir < 0 && reverse!(segments)
    return GardnerSector(regime,branch,C,crossing,2C-uL,2C-uR,segments)
end

"""
    gardner_riemann_solve(uL, uR; model=GardnerModel())

Construct the sector and ordered physical edge speeds for Gardner or
modified KdV steps [Kamchatnov et al. (2012)](@cite:Kamchatnov2012),
[El et al. (2017)](@cite:El2017). Kink speed is the flux jump divided
by the state jump. A join without a constant plateau has no shelf value.

```jldoctest
julia> using DispersiveHydrodynamics

julia> gardner_riemann_solve(0, 1).kink_speed
1.0
```
"""
function gardner_riemann_solve(uL::Real,uR::Real;
                              model::_CubicFlux=_default_gardner(_wave_float(uL,uR)))
    (;L,R,l,r,α,c,C,W,dir) = _gardner_data(model,uL,uR)
    T = typeof(L)
    sector = gardner_classify_step(uL,uR;model)
    kind = sector.regime
    kink = join = T(NaN)
    amp = zero(T)
    if kind === :constant
        edges = T[6l]
    elseif kind === :kink
        kink = 4W+2l
        edges = T[kink]
        amp = R-L
    elseif kind === :contact || kind === :contact_rarefaction
        edges = T[12W-6l,6l]
        amp = 4*(L-C)
        if kind === :contact_rarefaction
            join = 2C-L
            push!(edges,6r)
        end
    elseif kind === :double_bore
        edges = T[12W-6l,12r-6l,2r+4l]
        amp = 2*(L-R)
    else
        edges = l > r ? T[12r-6l,2r+4l] : T[6l,6r]
        if sector.crossing
            join = 2C-R
            kink = 4W+2r
            push!(edges,kink)
        end
        l > r && (amp = 2*(L-(sector.crossing ? join : R)))
    end
    edges .= c .+ dir .* edges
    dir < 0 && reverse!(edges)
    return GardnerRiemannSolution(model,T(uL),T(uR),sector,edges,c+dir*kink,amp,join)
end

# The ordered roots of the travelling-wave quartic determine the band.
# Reflect a descending middle-band pulse before taking its solitary limit,
# so the fractional-linear expression stays regular at the crest.
function _gardner_band(g,w,Z,trig)
    (;L,R,α,C,W) = g
    q(r) = sqrt(max(zero(L),(W-r)/α))
    x,y,z = q(w.r1),q(w.r2),q(w.r3)
    side = sign(L == C ? R-C : L-C)
    p = α > 0 ? one(L) : trig ? side : R == C ? -side : sign(C-R)
    roots = sort!([C+p*(x+y+z), C+p*(x-y-z), C+p*(-x+y-z), C+p*(-x-y+z)])
    a,b,c,d = roots
    if α > 0
        u = b == c ? b : b+(c-b)*(1-Z)/(1-(c-b)*Z/(d-b))
        return side > 0 ? (2C-u,2C-c,2C-b) : (u,b,c)
    elseif side > 0
        u = c == d ? c : c+(d-c)*(1-Z)/(1+(d-c)*Z/(c-a))
        return u,c,d
    else
        u = a == b ? b : b-(b-a)*(1-Z)/(1+(b-a)*Z/(d-b))
        return u,a,b
    end
end

"""
    gardner_riemann_evaluate(sol, x, t)

Evaluate a local elliptic or trigonometric band, a kink or a smooth fan
[Kamchatnov et al. (2012)](@cite:Kamchatnov2012). The elliptic phase is
chosen to give a crest or trough at zero argument. The trigonometric band
can have finite width even at zero elliptic parameter.

```jldoctest
julia> using DispersiveHydrodynamics

julia> gardner_riemann_evaluate(gardner_riemann_solve(0, 1), 1, 1).u
0.5
```
"""
function gardner_riemann_evaluate(sol::GardnerRiemannSolution{T},x::Real,t::Real) where T
    g = _gardner_data(sol.model,sol.u_left,sol.u_right)
    (;L,R,l,r,α,c,C,W,dir,scale) = g
    X = dir*(T(x)-c*T(t))
    ξ = _fan_coordinates(X,T(t))
    flat(u,kind) = (u=u,envelope_min=u,envelope_max=u,m=zero(T),segment=kind)
    kind = sol.sector.regime
    kind === :constant && return flat(L,:constant)
    iszero(t) && return T(x)<0 ? flat(sol.u_left,:left) : flat(sol.u_right,:right)
    if iszero(α)
        m = KdVModel{T}(T(6),one(T),c)
        v = kdv_riemann_evaluate(kdv_riemann_solve(L,R;model=m),x,t)
        return (u=v.u,envelope_min=v.envelope_min,envelope_max=v.envelope_max,
                m=v.m,segment=v.region === :dsw ? :cnoidal : v.region)
    end
    # A focused contact ends in a triple root. Its limiting pulse is
    # algebraic, unlike the finite-width kink of the defocusing equation.
    contact = kind in (:contact,:double_bore,:contact_rarefaction)
    if kind === :kink || (sol.sector.crossing && α>0 && ξ>=(l>r ? 2r+4l : 6r))
        A = kind === :kink ? L : sol.join_state
        θ = sqrt(α)*abs(R-A)*(T(x)-sol.kink_speed*T(t))/(2scale)
        u = C+(R-A)*tanh(dir*θ)/2
        return flat(u,:kink)
    end
    start = contact ? 12W-6l : l>r ? 12r-6l : 6l
    stop = l>r ? 2r+4l : 6r
    ξ < start && return flat(L,dir>0 ? :left : :right)
    ξ > stop && return flat(R,dir>0 ? :right : :left)
    trig = contact && ξ <= (kind === :double_bore ? 12r-6l : 6l)
    if trig
        y = clamp((ξ+6l)/12,W,l)
        if y == l
            B = 2C-L
            A = 2*(L-B)
            u = B+A/(1+abs(α)*A^2*((X-6l*T(t))/scale)^2/4)
            return (u=u,envelope_min=min(B,B+A),envelope_max=max(B,B+A),
                    m=zero(T),segment=:contact)
        end
        w = kdv_whitham_speeds(y,y,l)
    elseif l < r
        side = kind === :rarefaction_kink ? sign(L-C) : sign(R==C ? L-C : R-C)
        u = C+side*sqrt(max(zero(T),(W-ξ/6)/α))
        return flat(u,:rarefaction)
    else
        w = _kdv_middle(r,l,ξ)
    end
    θ = sqrt(l-w.r1)*(X-w.V*T(t))/scale
    Z = first(jacobi_elliptic(θ,w.m))^2
    u,lo,hi = _gardner_band(g,w,Z,trig)
    seg = trig ? (kind === :double_bore ? :trigonometric : :contact) : :cnoidal
    return (u=u,envelope_min=lo,envelope_max=hi,m=w.m,segment=seg)
end


"""
    benjamin_ono_dsw(uL, uR; model=BenjaminOnoModel())

Compute the Benjamin–Ono step edges using the algebraic solitary wave of
[Marchant and Smyth (2012)](@cite:Marchant2012). Dispersion sets the
length scale. For positive dispersion the solitary speed is `α uL`, since the
height `4(uL−uR)` contributes `α(uL−uR)` to the speed on the right.
Negative dispersion swaps the harmonic and solitary edges.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = benjamin_ono_dsw(1, 0); (s.s_minus,s.s_plus,s.k_minus,s.a_plus)
(0.0, 2.0, 1.0, 4.0)
```
"""
function benjamin_ono_dsw(uL::Real,uR::Real;model::BenjaminOnoModel=_default_bo(_wave_float(uL,uR)))
    T = _wave_type(model,uL,uR)
    l,r = T(uL),T(uR)
    _wave_check(l,r)
    α,d = T(model.nonlinearity),T(model.dispersion)
    m = BenjaminOnoModel{T}(α,d)
    jump = α*(l-r)
    if jump <= 0
        return BenjaminOnoDSWSolution(m,l,r,iszero(jump) ? :constant : :rarefaction,
                                      α*l,α*r,zero(T),zero(T))
    end
    sm,sp = α*r,α*l
    return BenjaminOnoDSWSolution(m,l,r,:dsw,sm,sp,jump/(2abs(d)),4sign(d)*(l-r))
end

"""
    benjamin_ono_evaluate(sol, x, t; phase0=0)

Reconstruct the local periodic Benjamin–Ono wave with angular phase offset
and the algebraic solitary limit [Ono (1975)](@cite:Ono1975),
[Marchant and Smyth (2012)](@cite:Marchant2012).

```jldoctest
julia> using DispersiveHydrodynamics

julia> benjamin_ono_evaluate(benjamin_ono_dsw(1, 0), 2, 1).u
4.0
```
"""
function benjamin_ono_evaluate(sol::BenjaminOnoDSWSolution{T},x::Real,t::Real;phase0=0) where T
    ξ = _fan_coordinates(T(x),T(t))
    _wave_check(phase0)
    α,d = sol.model.nonlinearity,sol.model.dispersion
    flat(u,r) = (u=u,envelope_min=u,envelope_max=u,k=zero(T),region=r)
    sol.wave_type === :constant && return flat(sol.u_left,:constant)
    ξ < sol.s_minus && return flat(sol.u_left,:left)
    ξ > sol.s_plus && return flat(sol.u_right,:right)
    sol.wave_type === :rarefaction && return flat(ξ/α,:rarefaction)
    H,S = d > 0 ? (sol.u_left,sol.u_right) : (sol.u_right,sol.u_left)
    k = clamp((α*H-ξ)/(2d),zero(T),sol.k_minus)
    # Rationalizing the Poisson kernel keeps it finite near the leading peak.
    a = 2sol.k_minus-k
    b = sqrt(max(zero(T),(a-k)*(a+k)))
    θ = k*(T(x)-(α*H-d*k)*T(t))+T(phase0)
    u = if iszero(k)
        iszero(sin(θ/2)) ? S+sol.a_plus : S
    else
        S+(2d/α)/(inv(a+b)+2b*(sin(θ/2)/k)^2)
    end
    lo,hi = minmax(S+(2d/α)*(a-b),S+(2d/α)*(a+b))
    return (u=u,envelope_min=lo,envelope_max=hi,k=k,region=:dsw)
end
