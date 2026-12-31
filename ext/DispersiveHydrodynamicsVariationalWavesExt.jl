# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module DispersiveHydrodynamicsVariationalWavesExt

import DispersiveHydrodynamics as DH
import VariationalWaves as VW

struct PhaseAverage{F,M}
    evaluator::F
    metadata::M
end

(f::PhaseAverage)(omega,k,a; kwargs...) = f.evaluator(omega,k,a; kwargs...)

# Use the symbolic jet keys, including mixed derivatives, to evaluate the
# supplied density. Construct a fresh environment for each phase sample.
function _potential(L, params, theta, omega, k::T, a, b, gamma, beta) where {T}
    s, c = sincos(theta)
    env = Dict{Any,T}(VW.jet(:φ,:x=>1) => b + beta + a*c,
                      VW.jet(:φ,:t=>1) => -gamma - omega/k*a*c,
                      VW.jet(:φ,:x=>2) => -a*k*s,
                      VW.jet(:φ,:x=>1,:t=>1) => omega*a*s,
                      VW.jet(:φ,:x=>3) => -a*k^2*c,
                      :α => T(get(params,:α,1)), :β => T(get(params,:β,1)))
    return VW.eval_expr(L,env)
end

function _schrodinger(L, params, theta, omega, k::T, a, b, gamma, beta) where {T}
    s, c = sincos(theta)
    u, v = b + a*c, a*s
    env = Dict{Any,T}(:u => u, :v => v,
                      VW.jet(:u,:t=>1) => (omega+gamma)*v,
                      VW.jet(:v,:t=>1) => -omega*a*c-gamma*u,
                      VW.jet(:u,:x=>1) => -(k+beta)*v,
                      VW.jet(:v,:x=>1) => k*a*c+beta*u)
    return VW.eval_expr(L,env)
end

function _serre(L, params, theta, omega, k::T, a, b, gamma, beta) where {T}
    d, g = T(get(params,:d,1)), T(get(params,:g,1))
    s, c = sincos(theta)
    h = d + b + a*c
    hx, ht = -k*a*s, omega*a*s
    speed = omega/k
    u = (beta*(d+b) + speed*a*c)/h
    ux = (speed-u)*hx/h
    env = Dict{Any,T}(:h => h, :u => u, :φ => zero(T), :d => d, :g => g,
                      VW.jet(:h,:x=>1) => hx, VW.jet(:h,:t=>1) => ht,
                      VW.jet(:u,:x=>1) => ux)
    # Integrate the affine part of the mass multiplier by parts first.
    return VW.eval_expr(L,env) + h*(gamma-beta*u)
end

function DH.from_variational_system(sys::VW.VariationalSystem; params = Dict())
    name = sys.name
    if name === :kdv || name === :bbm || name === :kawahara
        reference = name === :kdv ? VW.kdv_lagrangian() :
                    name === :bbm ? VW.bbm_lagrangian() : VW.kawahara_lagrangian()
        evaluate = _potential
        allowed = name === :kawahara ? (:α,:β) : ()
    elseif name === :nls
        reference, evaluate, allowed = VW.nls_lagrangian(), _schrodinger, ()
    elseif name === :sgn
        reference, evaluate, allowed = VW.sgn_lagrangian(), _serre, (:g,:d)
    else
        throw(ArgumentError("No harmonic trial profile for variational system $name"))
    end
    sys.fields == reference.fields && sys.lagrangian == reference.lagrangian ||
        throw(ArgumentError("Expected the standard $name density and fields"))
    all(key -> key in allowed, keys(params)) ||
        throw(ArgumentError("Valid parameters for $name are $allowed"))
    all(v -> v isa Real && isfinite(v),values(params)) ||
        throw(ArgumentError("Require finite real parameters"))
    name === :sgn && any(v -> v <= 0,values(params)) &&
        throw(ArgumentError("Depth and gravity must be positive"))
    coefficients = Dict(key => get(params,key,1) for key in allowed)
    density(args...) = evaluate(sys.lagrangian,coefficients,args...)
    function evaluator(omega,k,a; mean_level = 0, gamma = 0, beta = 0, quad_nodes = 64)
        iszero(k) && name !== :nls && throw(DomainError(k,"Require a nonzero wavenumber"))
        if name === :sgn && coefficients[:d]+mean_level <= abs(a)
            throw(DomainError(a,"The trial profile reaches zero depth"))
        end
        return DH.averaged_lagrangian(density,omega,k,a; mean_level,gamma,beta,quad_nodes)
    end
    metadata = (; name, fields = copy(sys.fields), params = copy(coefficients))
    return PhaseAverage(evaluator,metadata)
end

end
