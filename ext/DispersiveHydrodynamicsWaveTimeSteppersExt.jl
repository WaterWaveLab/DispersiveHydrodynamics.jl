# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module DispersiveHydrodynamicsWaveTimeSteppersExt

import DispersiveHydrodynamics as DH
import WaveTimeSteppers as WTS

const Scalar = Union{DH.KdVModel,DH.GardnerModel,DH.ModifiedKdVModel,DH.BBMModel,
                     DH.BenjaminOnoModel,DH.KawaharaModel,DH.WhithamModel}

function _operators(model::Scalar, k::Vector{T}) where {T}
    c, q, r = DH._al_flux(model,T)
    multiplier = Complex{T}[complex(zero(T),-x/DH._al_mass(model,x)) for x in k]
    # The unpaired Nyquist cosine has no resolved odd derivative.
    iseven(length(k)) && (multiplier[length(k)÷2+1] = zero(Complex{T}))
    rates = multiplier .* (c .+ DH._al_symbol.(Ref(model),k))
    flux(y) = real(y)^2 * (q + r*real(y))
    return rates, multiplier, flux
end

function _operators(model::DH.DefocusingNLSModel, k::Vector{T}) where {T}
    p, q = T(model.dispersion), T(model.nonlinearity)
    rates = Complex{T}[complex(zero(T),-p*x^2) for x in k]
    return rates, fill(complex(zero(T),-q),length(k)), y -> abs2(y)*y
end

function _padded_rhs(modes, multiplier::Vector{Complex{T}}, flux, scalar) where {T}
    n = length(modes)
    # More than four times the largest retained index resolves cubic products
    # in the retained band. Normalize the two transforms for the change of grid.
    m = nextpow(2,2n+1)
    ix = Int[mod(j,m)+1 for j in modes]
    scale = T(m)/n
    function rhs!(du,u,t)
        padded = zeros(Complex{T},m)
        for j in eachindex(ix)
            padded[ix[j]] = scale*u[j]
        end
        if scalar && iseven(n)
            ny = n÷2+1
            padded[ix[ny]] /= 2
            padded[ny] = padded[ix[ny]]
        end
        values = DH._dh_ifft(padded)
        nonlinear = DH._dh_fft(flux.(values))
        for j in eachindex(ix)
            du[j] = multiplier[j]*nonlinear[ix[j]]/scale
        end
        return nothing
    end
    return rhs!
end

function DH.evolve_with_timestepper(model::DH.AbstractDispersiveModel,
                                    u0::AbstractVector{<:Number}, x::AbstractVector{<:Real},
                                    tspan::Tuple{Real,Real};
                                    method = WTS.LawsonRK4(), step::Real = 1//200)
    model isa Union{Scalar,DH.DefocusingNLSModel} ||
        throw(ArgumentError("No semilinear Fourier representation for $(typeof(model))"))
    n = length(x)
    n == length(u0) || throw(DimensionMismatch("Field and grid must have equal lengths"))
    n >= 3 || throw(ArgumentError("Use at least three distinct periodic grid points"))
    all(isfinite,x) && all(isfinite,u0) && all(isfinite,tspan) ||
        throw(ArgumentError("Grid, field and times must be finite"))
    scalar = model isa Scalar
    scalar && !all(isreal,u0) && throw(ArgumentError("Scalar equations require real initial data"))
    T = DH._dh_promote_float(u0)
    dx = (T(last(x))-T(first(x)))/(n-1)
    isfinite(dx) && dx > 0 || throw(ArgumentError("Use an increasing periodic grid"))
    tol = 16eps(T)*max(abs(T(first(x))),abs(T(last(x))),dx)
    for (j,v) in enumerate(x)
        abs(T(v) - (T(first(x))+(j-1)*dx)) <= tol ||
            throw(ArgumentError("Use a uniformly spaced periodic grid"))
    end
    dt = T(step)
    dt > 0 && isfinite(dt) || throw(ArgumentError("Use a positive finite step"))
    modes = Int[j <= (n-1)÷2 ? j : j-n for j in 0:n-1]
    k = (2T(pi)/(n*dx)) .* modes
    rates, multiplier, flux = _operators(model,k)
    rhs! = _padded_rhs(modes,multiplier,flux,scalar)
    problem = WTS.SemilinearProblem(rhs!,WTS.DiagonalLinear(rates))
    state = DH._dh_fft(Complex{T}.(u0))
    span = T.(tspan)
    evolution = WTS.evolve!(state,problem,span; method,step = dt)
    field = DH._dh_ifft(state)
    u = scalar ? real.(field) : field
    return (; u, evolution, times = T[span[1],evolution.time])
end

end
