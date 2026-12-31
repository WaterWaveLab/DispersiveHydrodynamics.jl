<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Integrable dispersive Riemann problems

A step gives two constant states and no length scale. In a self-similar modulation solution the ray `ξ = x/t` selects a constant region, a rarefaction or a slowly changing periodic wave. The local mean and envelope have a definite prediction even when the initial phase of a crest is unknown.

[The envelope widens across the KdV fan. For the defocusing nonlinear Schrödinger step from `(ρ,u) = (9,4)` to `(1,0)` the lower envelope touches zero inside the fan. The phase becomes undefined at zero density.](@drawing:kdv_nls_integrable)

Download the [modulation samples](@data:kdv_nls_integrable). The derivation in [models-integrable](@manual:models-integrable) separates the exact solution of the modulation equations from a finite-time solution of the original wave equation.

## State and solution

Solve the step once, then evaluate the returned solution at as many points as needed. The local states carry ordered invariants and characteristic speeds. The solution records which wave occupies each interval of rays.

```@docs
KdVWhithamState
KdVRiemannSolution
NLSWhithamState
NLSRiemannSolution
GardnerSector
GardnerRiemannSolution
BenjaminOnoDSWSolution
```

## Korteweg–de Vries waves

For `u_t + 6u u_x + u_xxx = 0` and `Δ = u_L − u_R > 0`, the construction of [Gurevich and Pitaevskii (1974)](@cite:Gurevich1974) keeps `r₁ = u_R` and `r₃ = u_L` fixed. Solve `V₂ = ξ` for `r₂`. The elliptic parameter `m = (r₂ − r₁)/Δ` increases from zero to one across the train.

The two limits give `s⁻ = 6u_R − 6Δ` and `s⁺ = 6u_R + 4Δ`. The left wavenumber is `2√Δ` and the right crest stands `2Δ` above `u_R`. Reversing the jump produces a rarefaction. See [sec-kdv-gp](@manual:sec-kdv-gp) for the limiting speeds and the local cnoidal profile.

At time five the two edges of the unit step are at `−30` and `20`. Sample halfway between them at `x = −5`. Changing `phase0` shifts the sampled oscillation `u` while leaving the period mean and the two envelopes unchanged.

```jldoctest
using DispersiveHydrodynamics

fan = kdv_riemann_solve(1.0, 0.0)
mid = kdv_riemann_evaluate(fan, -5.0, 5.0)
shifted = kdv_riemann_evaluate(fan, -5.0, 5.0; phase0=1.0)
@assert mid.region == :dsw && mid.u != shifted.u
@assert mid.mean_u == shifted.mean_u
@assert mid.envelope_min == shifted.envelope_min
@assert mid.envelope_max == shifted.envelope_max
println((mean_u=round(mid.mean_u; digits=6),
         envelope_min=round(mid.envelope_min; digits=6),
         envelope_max=round(mid.envelope_max; digits=6)))

# output
(mean_u = 0.948184, envelope_min = 0.460807, envelope_max = 1.539193)
```

```@docs
kdv_whitham_speeds
kdv_riemann_solve
kdv_riemann_evaluate
kdv_cnoidal_profile
```

## Defocusing nonlinear Schrödinger waves

The six strict orderings in [El and Hoefer (2016)](@cite:El2016) follow by merging two ordered pairs. The solver uses half the values returned by `riemann_invariants`. With the default coefficients the pair is `u/2 ± √ρ`. Here `u` is the phase gradient. A periodic middle region has no constant shelf, so its two shelf fields are `NaN`.

A dry interval and a single black soliton both have zero minimum density. Check the regime and the lower envelope. For a right-going simple compression with default coefficients, take `ρ_L > ρ_R > 0` and `u_L − u_R = 2(√ρ_L − √ρ_R)`. The solitary trough first reaches zero at `ρ_L/ρ_R = 4`. Beyond this ratio the vacuum point moves inside the train. If both sides start at rest a shelf intervenes, and the initial density ratio at onset is nine. See [sec-nls-riemann](@manual:sec-nls-riemann).

```@docs
nls_whitham_speeds
nls_riemann_classify
nls_riemann_solve
nls_riemann_evaluate
```

## Gardner and modified KdV waves

For the Gardner flux the inflection lies at `u = 1/(2α)` when `α ≠ 0`. For modified KdV it lies at zero. Classify both states before assigning a single wave. A kink can share the solution with a rarefaction or an oscillatory train. The sectors follow [Kamchatnov et al. (2012)](@cite:Kamchatnov2012) and [El et al. (2017)](@cite:El2017).

```@docs
gardner_classify_step
gardner_riemann_solve
gardner_riemann_evaluate
```

## Benjamin–Ono waves

The algebraic solitary wave of [Ono (1975)](@cite:Ono1975) requires a separate edge calculation. With the default positive coefficients, the decreasing step gives a leading speed `2u_L` and a crest height `4(u_L − u_R)` above the right state, as in [Marchant and Smyth (2012)](@cite:Marchant2012). See [sec-gardner-bo](@manual:sec-gardner-bo) and compare with the [finite-time measurements](phenomena-bridges.md).

```@docs
benjamin_ono_dsw
benjamin_ono_evaluate
```
