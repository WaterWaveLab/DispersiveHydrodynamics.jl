# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The orientation records which state carries the small-amplitude edge.
# The two speed fields are always in spatial order, including reflected fits.
_el_orientation(left) = left ? :harmonic_left : :harmonic_right
_el_lr(left,h,s) = left ? (h,s) : (s,h)
function _el_integrate(f,y0,a::T,b::T,cfg) where T
    _dh_ode_dopri5(f,y0,a,b;rtol=max(T(cfg.rtol),8eps(T)),
                   atol=max(T(cfg.atol),8eps(T)),max_steps=cfg.max_steps)
end

# Slopes measure how each speed changes with the adjacent nondispersive
# characteristic, with the opposite state fixed along the simple wave.
function _el_report(T,ordered,convex,monotone,dh,ds;
                    failure=:none,notes="",check=true)
    if !check
        return AdmissibilityReport{T}(false,false,false,false,T(NaN),T(NaN),
                                       :unchecked,"Admissibility checks disabled")
    end
    first_failure = failure !== :none ? failure :
        !ordered ? :ordering : !convex ? :convexity : !monotone ? :monotonicity : :none
    msg = if first_failure === :none
        notes
    else
        why = !ordered ? "Check real branches and edge ordering." :
              !convex ? "Flux or dispersion loses strict curvature." :
              "An edge speed loses monotonicity."
        isempty(notes) ? why : string(why," ",notes)
    end
    return AdmissibilityReport{T}(first_failure === :none,ordered,convex,monotone,
                                   T(dh),T(ds),first_failure,msg)
end

function _el_scalar(m,l::T,r::T,hleft,kh,ks,sh,ss,amp,dh,ds,cfg;
                    convex=true,regular=true,monotone=true,failure=:none,notes="") where T
    sm,sp = _el_lr(hleft,sh,ss)
    ordered = regular && all(isfinite,(sm,sp,kh)) && kh>0 &&
              (m isa BenjaminOnoModel || isfinite(ks) && ks>0) &&
              sm < _wave_V(m,l) && sp > _wave_V(m,r) && sm < sp
    ok = monotone && (m isa BenjaminOnoModel || dh < 0 && ds > 0)
    report = _el_report(T,ordered,convex,ok,dh,ds;failure,notes,check=cfg.check_admissibility)
    return ScalarDSWFit{T}(m,l,r,:dsw,_el_orientation(hleft),sm,sp,kh,ks,amp,report)
end

function _el_euler(m,family,l,r,hleft,kh,ks,sh,ss,amp,dh,ds,cfg;
                   convex=true,regular=true,monotone=true,failure=:none,notes="")
    T = typeof(l[1])
    σ = _wave_sign(family)
    sm,sp = _el_lr(hleft,sh,ss)
    ordered = regular && all(isfinite,(sm,sp,kh,ks)) && kh>0 && ks>0 &&
        sm < _wave_V(m,l,σ) && sp > _wave_V(m,r,σ) && sm < sp &&
        (σ>0 ? _wave_V(m,l,-1) < sm : sp < _wave_V(m,r,1))
    ok = monotone && dh < 0 && ds > 0
    report = _el_report(T,ordered,convex,ok,dh,ds;failure,notes,check=cfg.check_admissibility)
    return EulerianDSWFit{T}(m,family,l,r,:dsw,_el_orientation(hleft),sm,sp,kh,ks,amp,report)
end

function _el_invalid(m,l,r,hleft,failure,notes;family=:right,kh=nothing,sh=nothing)
    T = typeof(first(l))
    nan = T(NaN)
    k,s = something(kh,nan),something(sh,nan)
    sm,sp = _el_lr(hleft,s,nan)
    report = _el_report(T,false,false,false,nan,nan;failure,notes)
    if m isa AbstractScalarDispersiveModel
        return ScalarDSWFit{T}(m,l,r,:dsw,_el_orientation(hleft),sm,sp,k,nan,nan,report)
    end
    return EulerianDSWFit{T}(m,family,l,r,:dsw,_el_orientation(hleft),sm,sp,k,nan,nan,report)
end
function _el_smooth(m,l,r,vl,vr;family=:right)
    T = typeof(vl)
    mode = l==r ? :constant : :rarefaction
    z = zero(T)
    report = _el_report(T,true,true,true,z,z;notes="No oscillatory edge")
    m isa AbstractScalarDispersiveModel &&
        return ScalarDSWFit{T}(m,l,r,mode,:none,vl,vr,z,z,z,report)
    return EulerianDSWFit{T}(m,family,l,r,mode,:none,vl,vr,z,z,z,report)
end

"""
    el_admissibility_check(model, fit)

Return the real-branch and ordering, convexity and edge monotonicity tests
of [Hoefer (2014)](@cite:Hoefer2014) and [El and Hoefer (2016)](@cite:El2016).
An admissible fit passes necessary tests at its edges. This cannot establish
hyperbolicity throughout the oscillations. The two slopes are normalized by
the adjacent dispersionless characteristic speed.

```jldoctest
julia> using DispersiveHydrodynamics

julia> f = sgn_bore_exact_fit(1.5, 1); el_admissibility_check(f.model,f).monotonicity_ok
false
```
"""
function el_admissibility_check(m::AbstractDispersiveModel,fit::Union{ScalarDSWFit,EulerianDSWFit})
    # Two independently constructed BigFloat parameters may have equal values
    # while referring to different storage.
    same = typeof(m) === typeof(fit.model) &&
           all(i -> getfield(m,i) == getfield(fit.model,i), 1:fieldcount(typeof(m)))
    same || throw(ArgumentError("supply the model used to compute the fit"))
    fit.admissibility.first_failure === :unchecked || return fit.admissibility
    if fit isa EulerianDSWFit
        return el_dsw_fit(m,fit.state_left,fit.state_right;family=fit.family).admissibility
    end
    return el_dsw_fit(m,fit.u_left,fit.u_right).admissibility
end

_default_bbm(T) = BBMModel{T}(one(T),one(T),one(T))
_default_conduit(T) = ConduitModel{T}(T(2),one(T))
_default_whitham(T) = WhithamModel{T}(T(2),one(T),zero(T),one(T),one(T))

"""
    bbm_dsw_exact(uL, uR; model=BBMModel())

Solve both logarithmic fitting integrals of [Congy et al. (2021)](@cite:Congy2021)
without subtracting nearly equal Lambert function values. A critical change
of curvature occurs at `d k² = 3`. A jump through zero transport speed
cannot be crossed by this single simple-wave fit. A compressive jump can
have a resolvable wavenumber even when the speeds round together. In that
case `:precision_loss` indicates that ordering requires higher precision.

```jldoctest
julia> using DispersiveHydrodynamics

julia> bbm_dsw_exact(1, 0).admissibility.admissible
true
```
"""
bbm_dsw_exact(uL::Real,uR::Real;model::BBMModel=_default_bbm(_wave_float(uL,uR))) =
    el_dsw_fit(model,uL,uR)

function _el_compression(m::BBMModel,l::T,r::T,cfg) where T
    vl,vr = _wave_V(m,l),_wave_V(m,r)
    hleft = vl > 0
    if iszero(vl) || iszero(vr) || signbit(vl) != signbit(vr)
        return _el_invalid(m,l,r,hleft,:zero_transport,
                           "The step crosses vanishing BBM transport speed.")
    end
    vh,vs = _el_lr(hleft,vl,vr)
    # The background can absorb the entire jump in both transport speeds.
    ΔU = m.nonlinearity*(l-r)
    ratio = ΔU/abs(vs)
    logratio = isfinite(ratio) ? log1p(ratio) : log(abs(vh))-log(abs(vs))
    z = _dh_brent(x -> log1p(x)+x/2-logratio,zero(T),2logratio)
    # Solve in the logarithm of the distance to the pole for very large ratios.
    if logratio < one(T)
        y = _dh_brent(x -> log1p(-x)-x/2+logratio,zero(T),-expm1(-logratio))
        gap = 1-y
    else
        a = _dh_brent(x -> x-expm1(-x)/2-logratio,zero(T),logratio)
        gap,y = exp(-a),-expm1(-a)
    end
    sh = z < sqrt(eps(T)) ? vh-vh*z*(3+z)/(1+z)^2 : vh*(1-z)/(1+z)^2
    ss = vs/gap
    dh,ds = -(3+z^2)/((1+z)^2*(3+z)),inv(3-y)
    ok = z < 3-32eps(T)
    unresolved = sh == ss || sh == vh || ss == vs
    return _el_scalar(m,l,r,hleft,sqrt(z/m.dispersion),sqrt(y/m.dispersion),sh,ss,
        3vs*y/(gap*m.nonlinearity),dh,ds,cfg;convex=ok,monotone=ok,
        failure=!ok ? :gradient_catastrophe : unresolved ? :precision_loss : :none,
        notes=!ok ? "The harmonic wavenumber reaches zero dispersion at d k² = 3." :
              unresolved ? "The edge speeds are indistinguishable at this precision." : "")
end

"""
    conduit_dsw_exact(AL, AR; model=ConduitModel())

Fit a viscous conduit jump by the closed form for `n=2, m=1` or the
reduced signed equation of [Lowman and Hoefer (2013)](@cite:Lowman2013).
The amplitude is the area increase above the right background. A formal
crest ratio outside the floating range gives `Inf` while retaining the
edge speeds and admissibility diagnostics.

```jldoctest
julia> using DispersiveHydrodynamics

julia> conduit_dsw_exact(2, 1).s_plus ≈ sqrt(17)-1
true
```
"""
conduit_dsw_exact(AL::Real,AR::Real;model::ConduitModel=_default_conduit(_wave_float(AL,AR))) =
    el_dsw_fit(model,AL,AR)

function _el_compression(m::ConduitModel,l::T,r::T,cfg) where T
    n,p = T(m.n),T(m.m)
    δ = (l-r)/r
    d = 1+δ
    # X = ± A^(n−m) k². The independent variable is log area.
    rhs(_,x) = (1+x)*((n-p)*x+2*(n-1))/(3+x)
    if n == 2 && p == 1
        x = 4δ/(sqrt(d*(d+8))+4-d)
        y = -4δ/(sqrt(1+8d)+4d-1)
    else
        span = log1p(δ)
        x = _el_integrate(rhs,zero(T),zero(T),span,cfg)
        y = _el_integrate(rhs,zero(T),zero(T),-span,cfg)
    end
    x>0 && -1<y<0 || return _el_invalid(m,l,r,true,:pole,"Unphysical conduit branch.")
    kh,ks = sqrt(x/l^(n-p)),sqrt(-y/r^(n-p))
    sh,ss = _wave_V(m,l)*(1-x)/(1+x)^2,_wave_V(m,r)/(1+y)
    dh = (1-x)/(1+x)^2 + (x-3)*rhs(l,x)/((1+x)^3*(n-1))
    ds = inv(1+y)-rhs(r,y)/((1+y)^2*(n-1))
    ok = x < 3-32eps(T)
    return _el_scalar(m,l,r,true,kh,ks,sh,ss,solitary_amplitude(m,ss,r),dh,ds,cfg;
        convex=ok,monotone=ok,failure=ok ? :none : :gradient_catastrophe,
        notes=ok ? "" : "The conduit harmonic edge reaches zero dispersion.")
end


function _el_compression(m::Union{KdVModel,_CubicFlux},l::T,r::T,cfg) where T
    d = T(_third(m))
    left = d>0
    h,s = _el_lr(left,l,r)
    k = sqrt(2*(_wave_V(m,h)-_wave_V(m,s))/(3d))
    return _el_scalar(m,l,r,left,k,k,group_speed(m,k,h),solitary_speed(m,k,s),
                      2*(h-s),-one(T),one(T)/3,cfg)
end
function _el_compression(m::BenjaminOnoModel,l::T,r::T,cfg) where T
    sol = benjamin_ono_dsw(l,r;model=m)
    left = m.dispersion>0
    sh,ss = _el_lr(left,sol.s_minus,sol.s_plus)
    # Both speeds depend only on the opposite state. There is no analytic
    # exponential-tail test for this exact algebraic reduction.
    return _el_scalar(m,l,r,left,sol.k_minus,T(NaN),sh,ss,sol.a_plus,zero(T),zero(T),cfg;
        notes="Exact algebraic edges. No exponential decay rate.")
end
function _el_compression(m::KawaharaModel,l::T,r::T,cfg) where T
    b,d = T(m.third_order),T(m.fifth_order)
    left = b > 0
    jump = m.nonlinearity*(l-r)
    D = 20sign(b)*d*jump
    if iszero(b) || 9b^2 < abs(D)
        return _el_invalid(m,l,r,left,:fold,"The real small-wavenumber branch has ended.")
    end
    x = 4jump/(3abs(b)+sqrt(9b^2-D))
    y = 4jump/(3abs(b)+sqrt(9b^2+D))
    h,s = _el_lr(left,l,r)
    kh,ks = sqrt(x),sqrt(y)
    sh,ss = group_speed(m,kh,h),solitary_speed(m,ks,s)
    dh = 1+2*(-3b+10d*x)/(3b-5d*x)
    ds = 1-2*(b+2d*y)/(3b+5d*y)
    # Sprenger and Hoefer, small-jump expansion through second order.
    amp = (2sign(b)*jump+5d*jump^2/(9b^2))/m.nonlinearity
    convex = 10d*x/b < 3-32eps(T)
    regular = 5abs(d)*max(x,y) < 3abs(b)
    notes = iszero(d) ? "" : "The solitary height is a second-order estimate. Radiation is possible."
    return _el_scalar(m,l,r,left,kh,ks,sh,ss,amp,dh,ds,cfg;convex,regular,
                      monotone=convex && dh < -32eps(T),notes)
end

# For f(z) = sqrt((1+Bz)tanh(sqrt(z))/sqrt(z)), compute
# J = (1−f−2z f')/z without dividing a cancellation error by z.
function _el_surface_data(z,B)
    f,df,ddf,t = _water_shape(z,B)
    slope,dt = _water_secant(z,B,f,df,t)
    J = -slope-2df
    return (;f,df,G=f+2z*df,Gz=3df+2z*ddf,J,t,dt)
end

"""
    whitham_dsw_fit(uL, uR; model=WhithamModel(), config=ElFittingConfig())

Integrate the water-wave fitting equations of [An et al. (2018)](@cite:An2018a)
in the signed square of the dimensionless wavenumber. The first tangent
pole bounds the real tail. An independent nonlinear profile is needed for
the solitary height, so this field is `NaN`. The diagnostic `:critical_bond`
marks a vanishing or numerically unresolved cubic dispersion coefficient.
Use `WhithamModel{T}` to specify coefficient precision. A rounded third
promoted from single or double precision is treated as critical.

```jldoctest
julia> using DispersiveHydrodynamics

julia> whitham_dsw_fit(0.1, 0).orientation
:harmonic_left
```
"""
whitham_dsw_fit(uL::Real,uR::Real;model::WhithamModel=_default_whitham(_wave_float(uL,uR)),
                config=ElFittingConfig()) = el_dsw_fit(model,uL,uR;config)

function _el_compression(m::WhithamModel,l::T,r::T,cfg) where T
    B = T(m.bond)
    left = B < one(T)/3
    h,s = _el_lr(left,l,r)
    C = sqrt(T(m.gravity)*m.depth)
    δ = m.nonlinearity*(h-s)/C
    J0 = (1-3B)/2
    # The initial scale in the integration variable shrinks as J0².
    # A rounded third may have been widened by other model parameters.
    if abs(B-one(T)/3) <= 64eps(T) || B == T(1f0/3) || B == T(1.0/3) ||
       J0^2 <= 4eps(T)*min(one(T),abs(δ))
        return _el_invalid(m,l,r,left,:critical_bond,
            "The long-wave cubic dispersion vanishes or is unresolved at this precision.")
    end
    function slope(_,z)
        J = _el_surface_data(z,B).J
        (left ? J>0 : J<0) || throw(DomainError(z,"The group velocity crossed the long-wave speed."))
        return 2/J
    end
    # For f = 1 + a z + b z² + … the signed integral is
    # 2δ = J0 z - 5b z²/2 + … . Invert before rounding a weak jump away.
    z0 = 2δ/J0
    if z0*(1+B)^2 <= sqrt(eps(T))*abs(J0)
        a = (B-one(T)/3)/2
        b = (T(2)/15-B/3-a^2)/2
        correction = 5b*z0^2/(2J0)
        x,y = z0+correction,-z0+correction
    elseif abs(δ) < sqrt(eps(T))
        # Close to criticality a small jump need not give a small wave.
        edge(d) = _el_integrate((t,z) -> d*slope(t,z),zero(T),zero(T),one(T),cfg)
        x,y = edge(δ),edge(-δ)
    else
        x = _el_integrate(slope,zero(T),zero(T),δ,cfg)
        y = _el_integrate(slope,zero(T),zero(T),-δ,cfg)
    end
    H,S = _el_surface_data(x,B),_el_surface_data(y,B)
    kh,ks = sqrt(x)/m.depth,sqrt(-y)/m.depth
    sh,ss = group_speed(m,kh,h),solitary_speed(m,ks,s)
    dh,ds = 1+2H.Gz/H.J,1+2S.df/S.J
    convex = is_convex_dispersion(m,h;k_max=kh)
    return _el_scalar(m,l,r,left,kh,ks,sh,ss,T(NaN),dh,ds,cfg;convex,
        monotone=convex,notes="A nonlinear solitary profile is needed for the height.")
end

"""
    el_dsw_fit(model, uL, uR; config=ElFittingConfig())
    el_dsw_fit(model, stateL, stateR; family=:right, config=ElFittingConfig())

Fit the two edges of a compressive simple wave or return the speeds of a
rarefaction or constant state [El (2005)](@cite:El2005). The orientation
identifies the spatial harmonic edge. For Eulerian states fix the opposite
invariant, or use `dispersive_riemann_split` for a general step. Check the
admissibility report before interpreting a formal continuation. A missing
profile or exponential tail is reported as `NaN`. The Kawahara height uses
the weak-jump approximation of [Sprenger and Hoefer (2017)](@cite:Sprenger2016).

```jldoctest
julia> using DispersiveHydrodynamics

julia> f = el_dsw_fit(KdVModel(), 1, 0); (f.s_minus,f.s_plus)
(-6.0, 4.0)
```
"""
function el_dsw_fit(m::AbstractScalarDispersiveModel,uL::Real,uR::Real;
                    config::ElFittingConfig=ElFittingConfig())
    l,r = _wave_data(m,uL,uR),_wave_data(m,uR,uL)
    if l != r && !is_convex_flux(m,l,r)
        return _el_invalid(m,l,r,_third(m)>0,:flux_inflection,
                           "Use gardner_riemann_solve across an inflection.")
    end
    # Classify an affine transport law before adding its constant offset.
    compressive = m isa Union{BBMModel,WhithamModel} ?
        sign(m.nonlinearity)*(l-r) > 0 : _wave_V(m,l) > _wave_V(m,r)
    compressive || return _el_smooth(m,l,r,_wave_V(m,l),_wave_V(m,r))
    try
        return _el_compression(m,l,r,config)
    catch e
        m isa WhithamModel && e isa DomainError || rethrow()
        return _el_invalid(m,l,r,m.bond < one(l)/3,:singular_branch,sprint(showerror,e))
    end
end


# El, Grimshaw and Smyth (49), expressed in the offset from the weak wave
# to retain relative accuracy in both wavenumbers as the jump vanishes.
_el_sgn_logD(x) = (21log1p(-x/3)+4log1p(x/2)-5log1p(x))/10
function _el_sgn_x(δ::T) where T
    a,b = δ>0 ? (eps(T)-1,zero(T)) : (zero(T),3-8eps(T))
    x = _dh_brent(y -> _el_sgn_logD(y)-δ,a,b;max_iter=512)
    return -3x*(2+x)/(1+x)^2
end
function _el_sgn_data(b,z)
    f,df,ddf = _sgn_shape(b,z)
    J = inv(3*(1+(b+one(z)/3)*z)*(1+f))-2df
    slope = (4-f)/J
    G = f+2z*df
    return (;f,G,slope,dh=(2+G+2*(3df+2z*ddf)*slope)/3,
            ds=(2+f+2df*slope)/3)
end
function _el_compression(m::SerreGreenNaghdiModel,l,r,family,cfg)
    σ = _wave_sign(family)
    left = σ>0
    (h,u),(s,v) = _el_lr(left,l,r)
    T = typeof(h)
    b = T(m.beta)
    δ = log1p((h-s)/s)
    if iszero(b)
        x,y = _el_sgn_x(δ),_el_sgn_x(-δ)
    else
        f(_,z) = _el_sgn_data(b,z).slope
        x = _el_integrate(f,zero(T),zero(T),δ,cfg)
        y = _el_integrate(f,zero(T),zero(T),-δ,cfg)
    end
    H,S = _el_sgn_data(b,x),_el_sgn_data(b,y)
    kh,ks = sqrt(x)/h,sqrt(-y)/s
    sh = u+σ*sqrt(m.gravity*h)*H.G
    ss = v+σ*sqrt(m.gravity*s)*S.f
    γ = b+one(T)/3
    smooth = γ > b*S.f^4
    amp = smooth ? -s*y/(3*(1+γ*y)) : T(NaN)
    convex = b == 0 || 3+2b*x-b*γ*x^2 > 0
    mono = convex && H.dh < -32eps(T)
    failure = !smooth ? :peaked_crest : !convex ? :zero_dispersion :
              !mono ? :linear_degeneracy : :none
    notes = !smooth ? "The elevation reaches the limiting peaked crest." :
            !mono ? "Formal continuation past the harmonic speed minimum." : ""
    return _el_euler(m,family,l,r,left,kh,ks,sh,ss,amp,H.dh,S.ds,cfg;
                     regular=smooth,convex,monotone=mono,failure,notes)
end

"""
    sgn_bore_exact_fit(hL, hR; uR=0, gravity=1, beta=0, family=:right, config=ElFittingConfig())

Fit a flat-bed simple wave with prescribed depths in spatial order. The
velocity on the left follows from the opposite invariant. Classical Serre
uses the exact fitting integral of [El et al. (2006)](@cite:El2006).
The modified model integrates the signed squared wavenumber for the law of
[Clamond et al. (2017)](@cite:Clamond2015c). A classical depth ratio above
about 1.43 gives a formal continuation [Hoefer (2014)](@cite:Hoefer2014).

```jldoctest
julia> using DispersiveHydrodynamics

julia> f = sgn_bore_exact_fit(1.2, 1); round(f.s_plus;digits=7)
1.1841599
```
"""
function sgn_bore_exact_fit(hL::Real,hR::Real;uR::Real=0,gravity::Real=1,beta::Real=0,
                            family=:right,config::ElFittingConfig=ElFittingConfig())
    T = _wave_float(hL,hR,uR,gravity,beta)
    m = SerreGreenNaghdiModel{T}(T(gravity),T(beta))
    a,b,v = T(hL),T(hR),T(uR)
    a>0 && b>0 || throw(DomainError((a,b),"depths must be positive"))
    u = v+2*_wave_sign(family)*sqrt(m.gravity)*(a-b)/(sqrt(a)+sqrt(b))
    return el_dsw_fit(m,(a,u),(b,v);family,config)
end

"""
    favre_undular_bore(Fr; h0=1, gravity=1, mode=:belanger, beta=0, config=ElFittingConfig())

Convert a front-relative Froude number using [Gavrilyuk et al. (2016)](@cite:Gavrilyuk2016).
The hydraulic depth in `:belanger` and the simple-wave wall depth in `:piston`
differ. The fit is in the upstream rest frame. The breaking flag marks the
lower end of the reported empirical transition.

```jldoctest
julia> using DispersiveHydrodynamics

julia> round(favre_undular_bore(1.28).depth_ratio;digits=6)
1.377978
```
"""
function favre_undular_bore(Fr::Real;h0::Real=1,gravity::Real=1,mode=:belanger,
                            beta::Real=0,config::ElFittingConfig=ElFittingConfig())
    T = _wave_float(Fr,h0,gravity,beta)
    f,h,g = T.((Fr,h0,gravity))
    _wave_check(f,h,g)
    f>=1 && h>0 && g>0 || throw(DomainError((f,h,g),"require Fr ⩾ 1 and positive depth and gravity"))
    mode in (:belanger,:piston) || throw(ArgumentError("choose :belanger or :piston"))
    d = (sqrt(1+8f^2)-1)/2
    u = f*(d-1)/d
    ratio = mode === :belanger ? d : (1+u/2)^2
    fit = sgn_bore_exact_fit(h*ratio,h;gravity=g,beta=T(beta),config)
    return FavreBoreResult(f,mode,ratio,sqrt(g*h)*u,fit,f>=T(13)/10)
end

function _el_full_data(m,h,z)
    B = _water_bond(m,h)
    w = _el_surface_data(z,B)
    (;f,df,G,Gz,J,t,dt) = w
    fB = z*t/(2f)
    GB = fB+z*((t+z*dt)/f-z*t*df/f^2)
    slope = (4-f-4B*fB)/J
    return (;slope,dh=(2+G-4B*GB+2Gz*slope)/3,
            ds=(2+f-4B*fB+2df*slope)/3)
end
function _el_compression(m::FullEulerWaterModel,l,r,family,cfg)
    σ = _wave_sign(family)
    T = typeof(l[1])
    b1,b2 = _water_bond(m,l[1]),_water_bond(m,r[1])
    left = σ*(one(T)/3-b1)>0
    if (1-3b1)*(1-3b2)<=0
        return _el_invalid(m,l,r,left,:critical_bond,"The signed branch crosses critical Bond number.";family)
    end
    h,s = _el_lr(left,l,r)
    function edge(a,b)
        span = log1p((b-a)/a)
        f(x,z) = _el_full_data(m,a*exp(x),z).slope
        return _el_integrate(f,zero(T),zero(T),span,cfg)
    end
    x,y = edge(s[1],h[1]),edge(h[1],s[1])
    kh,ks = sqrt(x)/h[1],sqrt(-y)/s[1]
    sh,ss = group_speed(m,kh,h;family),solitary_speed(m,ks,s;family)
    dh,ds = _el_full_data(m,h[1],x).dh,_el_full_data(m,s[1],y).ds
    convex = is_convex_dispersion(m,h;k_max=kh,family)
    return _el_euler(m,family,l,r,left,kh,ks,sh,ss,T(NaN),dh,ds,cfg;convex,
        monotone=convex,notes="Full Euler dispersion with a simple shallow-water mean. Height requires a profile.")
end


# Dark waves require the signed root beyond the first black soliton.
# Integrating the inverse equation avoids a singular forward integration
# when the signed root reaches −1/2.
function _el_saturation_slope(b,a)
    return -(1+a)*(1+3b+2a*(1-b))/(2*(1+b)*(1+2a))
end
function _el_saturation_edges(γ,low::T,high,cfg) where T
    δ = log1p((high-low)/low)
    if iszero(γ)
        return 2sqrt(high/low)-1,2sqrt(low/high)-1
    end
    slope(x,a) = _el_saturation_slope(γ*low*exp(x),a)
    α = _el_integrate(slope,one(T),δ,zero(T),cfg)
    function inverse(a,x)
        b = γ*low*exp(x)
        return -2*(1+b)*(1+2a)/((1+a)*(1+3b+2a*(1-b)))
    end
    residual(a) = _el_integrate(inverse,zero(T),one(T),a,cfg)-δ
    if high <= 2low
        β = _el_integrate(slope,one(T),zero(T),δ,cfg)
    else
        half = one(T)/2
        residual(-half) <= max(32eps(T),T(cfg.atol)) && return α,T(NaN)
        β = _dh_brent(residual,-half,one(T);atol=8eps(T),max_iter=512)
    end
    return α,β
end
function _el_compression(m::_Schrodinger,l,r,family,cfg)
    σ = _wave_sign(family)
    left = σ<0
    h,s = _el_lr(left,l,r)
    T = typeof(h[1])
    p = _nls_p(m)
    γ = m isa SaturableNLSModel ? T(m.gamma) : zero(T)
    α,β = _el_saturation_edges(γ,h[1],s[1],cfg)
    ch,cs = sqrt(_nls_c2(m,h[1])),sqrt(_nls_c2(m,s[1]))
    kh = ch*sqrt((α-1)*(α+1))/p
    sh = 2p*h[2]+σ*ch*(2α-inv(α))
    isfinite(β) || return _el_invalid(m,l,r,left,:saturation_breakdown,
        "The signed solitary parameter reaches −1/2 at the saturation fold.";family,kh,sh)
    ks = cs*sqrt((1-β)*(1+β))/p
    ss = 2p*s[2]+σ*cs*β
    amp = iszero(γ) ? s[1]*(1-β^2) : solitary_amplitude(m,ss,s;family)
    bh,bs = γ*h[1],γ*s[1]
    ah,as = (1-bh)/(2*(1+bh)),(1-bs)/(2*(1+bs))
    dh = (1+ah*(2α-inv(α))+(2+inv(α^2))*_el_saturation_slope(bh,α))/(1+ah)
    ds = iszero(γ) ? one(T)/3 : (1+as*β+_el_saturation_slope(bs,β))/(1+as)
    notes = β <= max(32eps(T),T(cfg.atol)) ?
        "Cavitation. The signed branch has reached or passed a black soliton." : ""
    return _el_euler(m,family,l,r,left,kh,ks,sh,ss,amp,dh,ds,cfg;notes)
end

"""
    saturable_nls_dsw(rho0, rhoR=1; gamma=0.2, config=ElFittingConfig())

Fit the right-going simple step from shelf density `rho0` to the resting
background `rhoR` [El et al. (2007)](@cite:El2007). The notes flag the
first black soliton. A saturation fold is a separate failure of the signed
fitting equation. Use `dispersive_riemann_split` for two resting states.

```jldoctest
julia> using DispersiveHydrodynamics

julia> f = saturable_nls_dsw(4, 1; gamma=0); (f.s_minus,f.a_solitary)
(2.0, 4.0)
```
"""
function saturable_nls_dsw(rho0::Real,rhoR::Real=1;
                           gamma::Real=one(_wave_float(rho0,rhoR))/5,
                           config::ElFittingConfig=ElFittingConfig())
    T = _wave_float(rho0,rhoR,gamma)
    m = SaturableNLSModel{T}(T(gamma))
    l,r = T(rho0),T(rhoR)
    l>0 && r>0 || throw(DomainError((l,r),"a simple dark wave needs positive end densities"))
    return el_dsw_fit(m,(l,_wave_J(m,l)-_wave_J(m,r)),(r,zero(T));config)
end

# The slow internal family is the reflection of the fast family with
# opposite shear. Compute edge sensitivities along the invariant sheet.
function _el_mcc_derivative(L,R,q,sheet,τ,harmonic)
    H,HR = _mcc_depth_product(L,R,sheet)
    slope,c,_ = _mcc_edge_data(L,R,q,sheet,τ)
    D = 1+H*q/3
    Fc = 2D*c-L-R
    Fq = H*((c^2+H)/3-τ-(R-L)^2/48)
    dc = slope*((3R+L)/4-c)/(2q)
    harmonic || return 4dc/3
    dFc = 2D*dc+2c*(HR*q+H*slope)/3-1
    dFq = HR*Fq/H+H*((2c*dc+HR)/3-(R-L)/24)
    return 4*(dc-2slope*Fq/Fc-2q*(dFq-Fq*dFc/Fc)/Fc)/3
end
function _el_compression(m::TwoLayerMCCModel,l,r,family,cfg)
    σ = _wave_sign(family)
    a,b = _el_lr(σ>0,l,r)
    T = typeof(a[1])
    result = mcc_two_layer_bore(a[1],b[1];vR=σ*b[2],tau=T(m.tau),config=cfg)
    low = result.tension_regime === :low_tension
    left = low == (σ>0)
    if !result.admissible || abs(result.v_left-σ*a[2])>128eps(T)
        return _el_invalid(m,l,r,left,:internal_branch,result.notes;family)
    end
    L,Rl = riemann_invariants(m,(a[1],σ*a[2]))
    _,Rr = riemann_invariants(m,(b[1],σ*b[2]))
    sheet = sign(b[2]^2-(1-2b[1])^2)
    qh,qs = _el_lr(low,result.q_left,result.q_right)
    sh,ss = _el_lr(low,σ*result.s_minus,σ*result.s_plus)
    Rh,Rs = _el_lr(low,Rl,Rr)
    dh = _el_mcc_derivative(L,Rh,qh,sheet,T(m.tau),true)
    ds = _el_mcc_derivative(L,Rs,qs,sheet,T(m.tau),false)
    convex = is_convex_dispersion(m,left ? l : r;k_max=sqrt(qh),family)
    return _el_euler(m,family,l,r,left,sqrt(qh),sqrt(-qs),sh,ss,result.solitary_height,
                     dh,ds,cfg;convex,monotone=convex)
end

function el_dsw_fit(m::AbstractEulerianDispersiveModel,stateL::Tuple{Real,Real},
                    stateR::Tuple{Real,Real};family=:right,config::ElFittingConfig=ElFittingConfig())
    σ = _wave_sign(family)
    T = _wave_type(m,stateL...,stateR...)
    l,r = _wave_state(m,stateL,T),_wave_state(m,stateR,T)
    i = σ>0 ? 1 : 2
    il,ir = riemann_invariants(m,l),riemann_invariants(m,r)
    scale = max(one(T),abs.(il)...,abs.(ir)...)
    abs(il[i]-ir[i]) <= 128eps(T)*scale ||
        throw(ArgumentError("opposite invariant changes across the step, use dispersive_riemann_split"))
    vl,vr = _wave_V(m,l,σ),_wave_V(m,r,σ)
    vl <= vr && return _el_smooth(m,l,r,vl,vr;family)
    if m isa _Schrodinger && min(l[1],r[1])==0
        return _el_invalid(m,l,r,σ<0,:vacuum,"A dark fan needs positive end densities.";family)
    end
    try
        return _el_compression(m,l,r,family,config)
    catch e
        e isa DomainError || rethrow()
        return _el_invalid(m,l,r,σ>0,:singular_branch,sprint(showerror,e);family)
    end
end

"""
    dispersive_riemann_split(model, stateL, stateR; config=ElFittingConfig())

Match opposite invariants to obtain the two-wave solution of
[El and Hoefer (2016)](@cite:El2016). Eulerian states are given in spatial
order. A vacuum separates two expansions. If the fans overlap, the candidate
shelf is invalid and `separated` is false. For the exact periodic NLS
middle use `nls_riemann_solve`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> s = dispersive_riemann_split(SerreGreenNaghdiModel(), (4,0), (1,0)); s.state_middle
(2.25, 1.0)
```
"""
function dispersive_riemann_split(m::AbstractEulerianDispersiveModel,stateL::Tuple{Real,Real},
                                  stateR::Tuple{Real,Real};config::ElFittingConfig=ElFittingConfig())
    T = _wave_type(m,stateL...,stateR...)
    l,r = _wave_state(m,stateL,T),_wave_state(m,stateR,T)
    il,ir = riemann_invariants(m,l),riemann_invariants(m,r)
    hi,lo = il[2],ir[1]
    if !(m isa TwoLayerMCCModel) && (hi<=lo || iszero(l[1]) || iszero(r[1]))
        iszero(l[1]) && (hi = lo)
        iszero(r[1]) && (lo = hi)
        scale = m isa DefocusingNLSModel ? 2m.dispersion : one(T)
        e1 = (iszero(l[1]) ? scale*hi : _wave_V(m,l,-1),scale*hi)
        e2 = (scale*lo,iszero(r[1]) ? scale*lo : _wave_V(m,r,1))
        wave1 = iszero(l[1]) ? :constant : :rarefaction
        wave2 = iszero(r[1]) ? :constant : :rarefaction
        return DispersiveRiemannResult{T}(m,l,r,(zero(T),(hi+lo)/2),wave1,wave2,
                                         nothing,nothing,e1,e2,true,true)
    end
    # Preserve exact one-wave data when inversion would create a spurious
    # second fan from roundoff in the complementary invariant.
    tol = 8eps(T)*max(one(T),abs.(il)...,abs.(ir)...)
    if l == r || (abs(il[1]-lo) <= tol && !(m isa TwoLayerMCCModel))
        mid = l
    elseif abs(ir[2]-hi) <= tol && !(m isa TwoLayerMCCModel)
        mid = r
    elseif m isa TwoLayerMCCModel
        shear = abs(r[2])>abs(1-2r[1])
        refl = (shear ? r[2] : 1-2r[1]) < 0
        mid = state_from_invariants(m,lo,hi;shear_branch=shear,reflected=refl)
    else
        mid = state_from_invariants(m,lo,hi)
    end
    a = el_dsw_fit(m,l,mid;family=:left,config)
    b = el_dsw_fit(m,mid,r;family=:right,config)
    first_fit = a.wave_type === :dsw ? a : nothing
    second_fit = b.wave_type === :dsw ? b : nothing
    return DispersiveRiemannResult{T}(m,l,r,mid,a.wave_type,b.wave_type,first_fit,second_fit,
        (a.s_minus,a.s_plus),(b.s_minus,b.s_plus),false,a.s_plus <= b.s_minus)
end


# A cubic Taylor polynomial supplies the removable small-k limit as well as
# exact first, second and mixed derivatives of user-supplied scalar laws.
# Keeping this local type outside the Number hierarchy avoids promotion of
# user types or ambiguities with their numeric constructors.
struct _ElTaylor{T}
    a::T
    b::T
    c::T
    d::T
end
_el_var(x) = _ElTaylor(x,one(x),zero(x),zero(x))
_el_const(x,T) = _ElTaylor(T(x),zero(T),zero(T),zero(T))
_el_coeff(x::Real,T) = _el_coeff(_el_const(x,T),T)
function _el_coeff(x::_ElTaylor,T)
    all(isfinite,(x.a,x.b,x.c,x.d)) ||
        throw(DomainError(x,"A custom law returned a non-finite Taylor coefficient"))
    return x
end
Base.zero(x::_ElTaylor{T}) where T = _el_const(0,T)
Base.one(x::_ElTaylor{T}) where T = _el_const(1,T)
Base.:+(x::_ElTaylor,y::_ElTaylor) = _ElTaylor(x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d)
Base.:-(x::_ElTaylor) = _ElTaylor(-x.a,-x.b,-x.c,-x.d)
Base.:-(x::_ElTaylor,y::_ElTaylor) = x+(-y)
Base.:*(x::_ElTaylor,y::_ElTaylor) =
    _ElTaylor(x.a*y.a,x.a*y.b+x.b*y.a,x.a*y.c+x.b*y.b+x.c*y.a,
              x.a*y.d+x.b*y.c+x.c*y.b+x.d*y.a)
function Base.:/(x::_ElTaylor,y::_ElTaylor)
    a = x.a/y.a
    b = (x.b-a*y.b)/y.a
    c = (x.c-a*y.c-b*y.b)/y.a
    return _ElTaylor(a,b,c,(x.d-a*y.d-b*y.c-c*y.b)/y.a)
end
for op in (:+,:-,:*,:/)
    @eval begin
        Base.$op(x::_ElTaylor{T},y::Real) where T = Base.$op(x,_el_const(y,T))
        Base.$op(x::Real,y::_ElTaylor{T}) where T = Base.$op(_el_const(x,T),y)
    end
end
Base.inv(x::_ElTaylor) = one(x)/x
function Base.:^(x::_ElTaylor,n::Integer)
    n < 0 && return inv(x^(-n))
    iszero(n) && return one(x)
    n == 1 && return x
    square = x^div(n,2)
    return iseven(n) ? square*square : x*square*square
end
function _el_compose(x,y,d1,d2,d3)
    return _ElTaylor(y,x.b*d1,x.c*d1+x.b^2*d2/2,
                     x.d*d1+x.b*x.c*d2+x.b^3*d3/6)
end
function Base.sqrt(x::_ElTaylor)
    y = sqrt(x.a)
    return _el_compose(x,y,inv(2y),-inv(4y^3),3/(8y^5))
end
function Base.exp(x::_ElTaylor)
    y = exp(x.a)
    return _el_compose(x,y,y,y,y)
end
Base.log(x::_ElTaylor) = _el_compose(x,log(x.a),inv(x.a),-inv(x.a^2),2/x.a^3)
Base.:^(x::_ElTaylor,n::Real) = exp(n*log(x))
Base.sin(x::_ElTaylor) = _el_compose(x,sin(x.a),cos(x.a),-sin(x.a),-cos(x.a))
Base.cos(x::_ElTaylor) = _el_compose(x,cos(x.a),-sin(x.a),-cos(x.a),sin(x.a))
Base.tan(x::_ElTaylor) = sin(x)/cos(x)
Base.sinh(x::_ElTaylor) = (exp(x)-exp(-x))/2
Base.cosh(x::_ElTaylor) = (exp(x)+exp(-x))/2
Base.tanh(x::_ElTaylor) = sinh(x)/cosh(x)

struct _CustomScalarModel{T,F1,F2,F3} <: AbstractScalarDispersiveModel
    omega::F1
    conjugate::F2
    speed::F3
end
_wave_type(::_CustomScalarModel{T},xs...) where T = promote_type(T,map(typeof,xs)...)
function _wave_V(m::_CustomScalarModel,u)
    v = typeof(u)(m.speed(u))
    isfinite(v) || throw(DomainError(v,"User-supplied hyp_speed_fn returned a non-finite speed"))
    return v
end
function _el_check_frequency(f,k::T,u) where T
    value = T(f(k,u))
    isfinite(value) || throw(DomainError(value,"User-supplied frequency returned a non-finite value"))
end
function _spectrum(m::_CustomScalarModel,k,state,family,conjugate=false)
    _wave_sign(family)
    _wave_check(k)
    u = _wave_data(m,state,k)
    f = conjugate ? m.conjugate : m.omega
    x = typeof(u)(k)
    if iszero(x)
        v = _wave_V(m,u)
        return (v,v,zero(u))
    end
    p = _el_coeff(f(_el_var(x),u),typeof(u))
    return p.a/x,p.b,2p.c
end

function _el_custom_edge(f,V,start::T,stop,cfg,harmonic) where T
    function coefficients(u)
        w = _el_coeff(f(_el_var(zero(T)),u),T)
        v = _el_coeff(V(_el_var(u)),T)
        abs(w.a)+abs(w.b-v.a)+abs(w.c) <= 64eps(T)*max(one(T),abs(v.a)) ||
            throw(ArgumentError("frequency must be odd through second order with slope V at k=0"))
        iszero(w.d) && throw(DomainError(u,"a nonzero cubic dispersion coefficient is required"))
        return v.b,w.d
    end
    vp,B = coefficients(start)
    regular = Ref(true)
    function slope(u,x)
        if x <= sqrt(eps(T))
            a,b = coefficients(u)
            regular[] &= a*vp>0 && b*B>0
            return -2a/(3b)
        end
        k = sqrt(x)
        p = _el_coeff(f(_el_var(k),u),T)
        r = _el_coeff(f(k,_el_var(u)),T)
        regular[] &= p.c*B>0 && _el_coeff(V(_el_var(u)),T).b*vp > 0
        return 2k*r.b/(V(u)-p.b)
    end
    # Integrate q/(stop-start) on the unit interval. The first Taylor step
    # and the stopping criterion then scale with the actual state jump.
    span = stop-start
    scaled(t,y) = slope(start+t*span,span*y)
    q = span*_el_integrate(scaled,zero(T),zero(T),one(T),cfg)
    q>0 || throw(DomainError(q,"the fitted squared wavenumber must be positive"))
    k = sqrt(q)
    _el_check_frequency(f,k,stop)
    p = _el_coeff(f(_el_var(k),stop),T)
    r = _el_coeff(f(k,_el_var(stop)),T)
    vp_end,B_end = coefficients(stop)
    regular[] &= vp_end*vp > 0 && B_end*B > 0
    if q <= sqrt(eps(T))
        # The cubic limit gives the two normalized speed slopes without
        # dividing by the unresolved difference V - ∂ω/∂k.
        return harmonic ? (k,p.b,-one(T),regular[]) : (k,p.a/k,one(T)/3,regular[])
    end
    dk = r.b/(V(stop)-p.b)
    if harmonic
        mixed = _el_coeff(f(_el_var(k),_el_var(stop)),T).c-p.c-r.c
        return k,p.b,(mixed+2p.c*dk)/vp_end,regular[]
    end
    s = p.a/k
    return k,s,(r.b+(p.b-s)*dk)/(k*vp_end),regular[]
end

function _el_compression(m::_CustomScalarModel,l::T,r::T,cfg;sol_amp_fn=nothing) where T
    B = _el_coeff(m.omega(_el_var(zero(T)),l),T).d
    left = B<0
    h,s = _el_lr(left,l,r)
    kh,sh,dh,h_ok = _el_custom_edge(m.omega,m.speed,s,h,cfg,true)
    ks,ss,ds,s_ok = _el_custom_edge(m.conjugate,m.speed,h,s,cfg,false)
    a = T(NaN)
    if !isnothing(sol_amp_fn)
        a = T(sol_amp_fn(ss,s))
        isfinite(a) || throw(DomainError(a,"User-supplied sol_amp_fn returned non-finite amplitude"))
    end
    return _el_scalar(m,l,r,left,kh,ks,sh,ss,a,dh,ds,cfg;
                      convex=h_ok && s_ok,monotone=h_ok && s_ok)
end

"""
    el_custom_dsw_fit(omega_fn, omega_conj_fn, hyp_speed_fn, uL, uR; sol_amp_fn=nothing, config=ElFittingConfig())

Integrate the two characteristic equations of [El (2005)](@cite:El2005).
Supply smooth functions of `(wavenumber, state)` and a speed function of
state, written generically for scalar arithmetic. A local Taylor expansion
evaluates the derivatives and the cubic startup with no finite differencing.
An optional `sol_amp_fn(speed, state)` provides a signed amplitude. Omitting
it leaves the amplitude at `NaN`. Non-finite callback values at the edges
raise `DomainError`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> f = el_custom_dsw_fit((k,u)->6u*k-k^3, (k,u)->6u*k+k^3, u->6u, 1, 0); f.s_plus ≈ 4
true
```
"""
function el_custom_dsw_fit(omega_fn,omega_conj_fn,hyp_speed_fn,uL::Real,uR::Real;
                           sol_amp_fn=nothing,config::ElFittingConfig=ElFittingConfig())
    T = _wave_float(uL,uR)
    m = _CustomScalarModel{T,typeof(omega_fn),typeof(omega_conj_fn),typeof(hyp_speed_fn)}(
        omega_fn,omega_conj_fn,hyp_speed_fn)
    l,r = T(uL),T(uR)
    _wave_check(l,r)
    vl,vr = _wave_V(m,l),_wave_V(m,r)
    for u in (l,r)
        _el_check_frequency(omega_fn,zero(T),u)
        _el_check_frequency(omega_conj_fn,zero(T),u)
    end
    vl <= vr && return _el_smooth(m,l,r,vl,vr)
    return _el_compression(m,l,r,config;sol_amp_fn)
end

