---
name: dispersive-hydrodynamics
description: Predict and check dispersive shocks, undular bores, solitary-wave transmission and periodic wave stability in Julia with DispersiveHydrodynamics.jl. Use for edge fitting, nonconvex dispersion, modulation and comparisons with direct evolution.
---
<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Checking a dispersive wave prediction

Start with a quantity that can be checked independently. A step has edge speeds, a periodic packet has slow characteristic speeds and a solitary pulse has an excess above its local background. Use the [installation instructions](../../README.md), [model catalogue](../models.json), [reference list](../refs.bib) and [mathematical manual](../manual/manual.typ) in a Julia 1.10 or later checkout.

## Select a physical state

For a step pass left then right. Use scalar values for KdV, total depth and velocity for shallow water, density and phase gradient for nonlinear Schrödinger waves, and lower depth fraction and lower minus upper velocity for internal bores. Keep metres, seconds, kilograms and the same reference frame throughout a dimensional calculation. The recipes use nondimensional states.

Use `θ_x = k, θ_t = −ω`. The speeds `s⁻, s⁺` are ordered by position. The harmonic edge moves at group speed and can lie on either side. For the M3β model of Clamond et al. (2017), use `b = β_DWW / 2`. The optimum `b = 1/15` corresponds to `β_DWW = 2/15`. The depth Bond number is `Bo = σ/(ρgh²)`. Use `z = Bo (kh)²` when calling the stability routines.

## Compare an exact answer with a fit

The KdV unit step of Gurevich and Pitaevskii (1974) checks the normalization. For a right-going water bore use `u − 2√h` constant with unit gravity. Change the dispersion without changing the states.

```julia
using DispersiveHydrodynamics

known = kdv_riemann_solve(1.0, 0.0)
@assert (known.s_minus, known.s_plus, known.a_plus) == (-6, 4, 2)
h = 1.2
m = optimal_m3beta_model()
@assert m.beta ≈ 1/15
f = el_dsw_fit(m, (h, 2*(sqrt(h)-1)), (1.0, 0.0))
r = f.admissibility
@assert r isa AdmissibilityReport && r.admissible
@assert r.ordering_ok && r.convexity_ok && r.monotonicity_ok
@assert f.s_minus < f.s_plus && f.orientation == :harmonic_left
@assert m.beta * f.s_plus^4 < 1/3 + m.beta
println((edges=(f.s_minus, f.s_plus), reason=r.first_failure, notes=r.notes))
```

Use [edge fitting](../src/el-dsw-fitting.md) for a simple wave and `dispersive_riemann_split` for independent currents. For the method of El (2005), keep the `AdmissibilityReport` including `first_failure` and `notes`. A failed test makes the speeds formal. Repeat an `:unchecked` calculation with checks enabled. Preserve `NaN` for an absent quantity. Check state domains and parameter signs after `DomainError` or `ArgumentError`.

## Convert a modified water-wave model

With WaterWaveBase and DispersiveWaterWaves in the active project, import the domain explicitly and keep the water-wave solver qualified. The following conversion checks the coefficient and the frequency. It leaves the speed names available for the next experiment.

```julia
using DispersiveHydrodynamics
using WaterWaveBase: PeriodicBoxDomain
import DispersiveWaterWaves

box = PeriodicBoxDomain(24.0, 65; depth=1.0, gravity=1.0)
problem = DispersiveWaterWaves.SerreGreenNaghdi(box; β=2//15)
model = from_dispersive_problem(problem)
@assert model.beta ≈ 1/15
k = 1.0
@assert linear_frequency(model, k, (1.0, 0.0)) ≈ DispersiveWaterWaves.frequency(problem, k)
```

## Check a radiating or travelling regime

Test phase matching and the direction of energy propagation separately, as in Sprenger and Hoefer (2017). For a travelling regime, check convergence, mean flux and energy. The periodic state leaves the existence of a connecting orbit open.

```julia
using DispersiveHydrodynamics

small = kawahara_dsw_solve(0.0, -0.06)
kr = small.classification.k_resonant
@assert small.classification.regime == :rdsw
@assert phase_speed(small.model, kr, -0.06) ≈ small.s_plus
@assert group_speed(small.model, kr, -0.06) > small.s_plus
front = tdsw_front_solve(1.0)
@assert front.converged && abs(front.zero_energy_residual) < 1e-13
@assert front.front_speed ≈ -(1 + front.variance)/2
```

## Check the slow response of a carrier

For an averaged density keep `(ω,k,a,b,γ,β)` independent during variation. Solve the stationary equations before differentiating the modulation system. Check residuals and mode refinement on a periodic branch. Use the induced mean for the finite-depth gravity criterion of Whitham (1967) in the Journal of Fluid Mechanics. At the transition check `capillary_gravity_stability(kh, zero(kh)).near_resonance` before reading a sign.

For gravity-capillary waves first exclude the Wilton ripples and long-wave resonance of Djordjević and Redekopp (1977). The default search tests through harmonic eight. For positive `z` the possible harmonics satisfy `n z < 1`, so choose a sufficient limit when claiming exclusion. The next example includes a resonance beyond the default range.

```julia
using DispersiveHydrodynamics

x = 1.0
z = wilton_resonance_bond(x; harmonic=9)
limit = max(2, ceil(Int, 1/z))
point = capillary_gravity_stability(x, z; check_harmonics=limit)
@assert point.near_resonance == :wilton_higher && isnan(point.omega2)
deep = capillary_gravity_stability(2.0, 0.0)
@assert deep.near_resonance == :none && deep.unstable
```

Require `near_resonance == :none` before drawing a stability conclusion from `unstable`. A harmonic or long-wave resonance invalidates the scalar test. Zero dispersion or nonlinearity needs a higher-order calculation. The [stability guide](../src/averaged-lagrangian.md) distinguishes a flux fold from coalescing characteristics.

## Repeat at a second precision

With DoubleFloats available, construct `Double64` and `BigFloat` inputs from integers or strings in the intended precision. Construct models and settings in the same type as the states, for example `KdVModel{Double64}()` and `ElFittingConfig{Double64}()`. The threshold routine returns the requested type. A 256-bit comparison resolves 75 decimal places of the gravity root. This is a numerical check of this root alone.

```julia
using DispersiveHydrodynamics
using DoubleFloats: Double64

setprecision(BigFloat, 256) do
    d = finite_depth_bf_threshold(Double64)
    b = finite_depth_bf_threshold(BigFloat)
    @assert d isa Double64 && b isa BigFloat
    @assert abs(BigFloat(d) - b) < parse(BigFloat, "1e-29")
    water = sgn_bore_exact_fit(BigFloat(6)/5, one(BigFloat))
    @assert water.s_plus isa BigFloat && water.admissibility.admissible
end
```

## Deliver the observation and its limits

For solitary-wave transmission pass incident and outgoing backgrounds in the order of travel. For a periodic simulation keep a uniform grid without a repeated endpoint and measure away from the return step. Vary the grid, time step, observation time and detection threshold separately. Report whether the value comes from an analytic identity, a fit, a periodic solve or a time-dependent measurement.

Keep the model, units, frame, precision, flags, residuals and reference calculation with the numerical answer. See the [executable scripts](../examples), [comparison data](../numbers.json), [validation record](../../VALIDATION.md) and [conventions](../../AGENTS.md) for reproducible examples.
