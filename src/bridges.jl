# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    from_dispersive_problem(prob)

Convert a conservative, unforced, one-dimensional `DispersiveWaterWaves`
problem to its dispersion and flux model. The quadratic equations of
[Korteweg and de Vries (1895)](@cite:Korteweg1895), [Benjamin et al. (1972)](@cite:Benjamin1972a)
and [Whitham (1967)](@cite:Whitham1967a) retain the laboratory frame.
The model of [Kawahara (1972)](@cite:Kawahara1972) uses the frame moving
at `√(gh)`, as in [Sprenger and Hoefer (2017)](@cite:Sprenger2016).
Add `k√(gh)` to its frequency for comparison in the laboratory.

For [Clamond et al. (2017)](@cite:Clamond2015c), the model parameter is
half the source value `β`. Supply total depth separately as part of the
state. The target Serre model has no separate surface tension. Unsupported
equations or extra physical terms raise `ArgumentError`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> using WaterWaveBase: PeriodicBoxDomain

julia> import DispersiveWaterWaves

julia> box = PeriodicBoxDomain(24.0, 65; depth = 1.0, gravity = 1.0);

julia> from_dispersive_problem(DispersiveWaterWaves.SerreGreenNaghdi(box; β = 2//15)).beta ≈ 1/15
true
```
"""
function from_dispersive_problem(prob)
    throw(ArgumentError("Load DispersiveWaterWaves and pass a supported AbstractDispersiveProblem"))
end

"""
    from_variational_system(sys; params = Dict())

Build a callable phase average from a standard `VariationalWaves` system.
Call the result as `f(ω,k,a; mean_level=0, gamma=0, beta=0, quad_nodes=64)`
and inspect `f.metadata` for the fields and parameters. The symbolic density
is evaluated on a single harmonic before the averaging and differentiation
of [Whitham (1967)](@cite:Whitham1967a). This is a trial profile.

For KdV, BBM and Kawahara, use `φ_x = b + β + a cos θ` and
`φ_t = −γ − (ω/k)a cos θ`. The Kawahara parameters `:α` and `:β`
multiply the third and negative fifth derivatives ([Kawahara (1972)](@cite:Kawahara1972)).
The focusing NLS of [Bridges (1997)](@cite:Bridges1997) uses `b + a exp(iθ)`
with an overall phase of gradient `β` and frequency `γ`.
The flat-bed Serre action of [Clamond and Dutykh (2012)](@cite:Clamond2009)
uses depth `d + b + a cos θ` and a velocity satisfying mass conservation.
The parameters `:d` and `:g` set rest depth and gravity. All symbolic
parameters default to one.

```jldoctest
julia> using DispersiveHydrodynamics, VariationalWaves

julia> f = from_variational_system(kdv_lagrangian());

julia> (f.metadata.name, f(1.0, 2.0, 1.0).action ≈ 1/8)
(:kdv, true)
```
"""
function from_variational_system(sys; params = Dict())
    throw(ArgumentError("Load VariationalWaves and pass a supported VariationalSystem"))
end

"""
    evolve_with_timestepper(model, u0, x, tspan; method = LawsonRK4(), step = 0.005)

Advance a periodic scalar field or a complex defocusing Schrödinger field
with `WaveTimeSteppers`. Supply a uniformly spaced increasing grid without
a repeated endpoint. The data are copied. The result contains the final
physical field `u`, the Fourier-space `evolution` record and the endpoint
`times` in field precision.

The diagonal rates are `−iω(k)`. The nonlinear terms are evaluated on a
padded grid to prevent aliasing. Supported scalar models are KdV, Gardner,
modified KdV, BBM, Benjamin–Ono, Kawahara and Whitham
([Kamchatnov et al. (2012)](@cite:Kamchatnov2012),
[Marchant and Smyth (2012)](@cite:Marchant2012),
[Sprenger and Hoefer (2017)](@cite:Sprenger2016),
[Whitham (1974)](@cite:Whitham1974)). The NLS input is the wave function
in the convention of [El and Hoefer (2016)](@cite:El2016).

```jldoctest
julia> using DispersiveHydrodynamics, WaveTimeSteppers

julia> out = evolve_with_timestepper(KdVModel(), ones(8), collect(0:7), (0.0, 0.01));

julia> out.u ≈ ones(8) && out.times[end] == 0.01
true
```
"""
function evolve_with_timestepper(model, u0, x, tspan; kwargs...)
    throw(ArgumentError("Load WaveTimeSteppers and pass a supported dispersive model, vectors and a time pair"))
end
