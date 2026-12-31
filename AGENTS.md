<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Using DispersiveHydrodynamics.jl

Decide which observation needs explaining. A pair of mean states can determine two edges. A periodic carrier needs a stability calculation. A measured profile needs a frame, a sampling window and a time origin. Use the [setup](README.md), [model records](docs/models.json), [notation](docs/notation.json) and [bibliography](docs/refs.bib) to fix the conventions before comparing numbers.

## Establish the frame and units

Give states from spatial left to right for a step. Use a scalar value, a total depth and velocity pair, or a density and phase gradient pair as appropriate. For a two-layer bore use the lower depth fraction and lower minus upper velocity. For `soliton_dsw_interaction` the states instead follow the pulse in order of encounter. Measure height above the local background.

Use `θ_x = k, θ_t = −ω`. The phase speed is `ω/k` and the group speed is `∂ω/∂k` at fixed background. Speeds `s⁻, s⁺` are ordered from left to right. Inspect `orientation` to identify the harmonic edge. In physical units use metres, seconds and a consistent mass unit for gravity, density and surface tension. The examples below use scaled variables.

Use `b = β_DWW / 2` in the M3β equations of Clamond et al. (2017). The optimized value is `b = 1/15` and is stored as `model.beta`. The modified crest test uses `F = (s − u)²/(gh)` and requires `b F² < 1/3 + b`. The value `√6` at the limit applies to this squared Froude number. For a converted Kawahara model add `k√(gh)` to the moving-frame frequency for comparison with laboratory measurements.

## Test a step before using its speeds

For KdV in the normalization of Gurevich and Pitaevskii (1974) used here, the unit step has speeds `−6` and `4`. The fitting method of El (2005) must recover them. For a shallow-water step the routine of El et al. (2006) fixes the missing current by the opposite invariant.

```julia
using DispersiveHydrodynamics

gp = kdv_riemann_solve(1.0, 0.0)
fit = el_dsw_fit(KdVModel(), 1.0, 0.0)
@assert (gp.s_minus, gp.s_plus) == (fit.s_minus, fit.s_plus) == (-6, 4)
@assert fit.orientation == :harmonic_left
good = sgn_bore_exact_fit(1.2, 1.0)
report = good.admissibility
@assert report isa AdmissibilityReport && report.admissible
@assert report.ordering_ok && report.convexity_ok && report.monotonicity_ok
@assert report.first_failure == :none
bad = sgn_bore_exact_fit(1.5, 1.0)
@assert !bad.admissibility.admissible && !bad.admissibility.monotonicity_ok
println((reason=bad.admissibility.first_failure, notes=bad.admissibility.notes))
```

For a failed `AdmissibilityReport` keep the trial states, `first_failure` and `notes`. Treat the numbers as formal continuations. If checks were disabled, `:unchecked` requires a checked run. Use `el_admissibility_check(fit.model, fit)` for a standard fit with default checks. An arbitrary pair of depth and velocity states can require `dispersive_riemann_split`. A missing height, decay rate or intermediate shelf may be `NaN`. Preserve that information. A `DomainError` calls for checking the physical domain or selected branch.

## Exclude resonances before classifying a carrier

Set `x = kh`, `Bo = σ/(ρgh²)` and `z = Bo x²`. The second positional argument of `capillary_gravity_stability` is `z`. The gravity criterion of Whitham (1967) in the Journal of Fluid Mechanics includes the induced mean. Near the critical depth use `capillary_gravity_stability(x, zero(x))` to detect cancellation. The five boundaries of Djordjević and Redekopp (1977) require separate checks for harmonic and long-wave resonance.

```julia
using DispersiveHydrodynamics

x = 1.0
plain = capillary_gravity_stability(x, 0.0)
@assert plain.near_resonance == :none && !plain.unstable
z2 = wilton_resonance_bond(x)
pole = capillary_gravity_stability(x, z2)
@assert pole.near_resonance == :wilton_2 && isnan(pole.omega2)
z9 = wilton_resonance_bond(x; harmonic=9)
higher = capillary_gravity_stability(x, z9; check_harmonics=12)
@assert higher.near_resonance == :wilton_higher
```

Read `near_resonance` first. The flags `:wilton_2`, `:wilton_higher` and `:long_short` exclude the single-carrier test. At `:zero_dispersion` or `:zero_nonlinearity` the leading sign test is degenerate. Only interpret `unstable` on the regular branch. The default check ends at harmonic eight. For positive `z` cover every candidate integer `n ⩾ 2` with `n z < 1` for full Wilton-ripple exclusion. State the cutoff actually used.

## Preserve the requested precision

The core arithmetic supports `Float32`, `Float64`, `Double64` from DoubleFloats and `BigFloat`. Match model coefficients, states, grid and tolerances in one type. Use typed keyword constructors such as `WhithamModel{Float32}(bond = 1f0/3)` and `ElFittingConfig{Float32}()` to keep defaults in that type. Construct decimals with `parse(BigFloat, "1.2")` inside the precision block or use exact integer ratios. Converting a rounded binary number to a wider type retains its original rounding error. The following check needs DoubleFloats in the active environment, as in the package test project.

```julia
using DispersiveHydrodynamics
using DoubleFloats: Double64

setprecision(BigFloat, 256) do
    for T in (Float32, Float64, Double64, BigFloat)
        h = T(6) / 5
        f = sgn_bore_exact_fit(h, one(T))
        kc = finite_depth_bf_threshold(T)
        @assert f.s_plus isa T && f.admissibility.admissible
        @assert kc isa T && T(13)/10 < kc < T(14)/10
    end
end
```

The precision guarantee concerns types on these paths. The gravity root agrees to 75 decimal places in the 256-bit comparison recorded in [validation](VALIDATION.md). For a new problem check residuals, precision sensitivity and discretization separately. The KdV and Benjamin–Ono measurements illustrate how finite-time error can dominate rounding.

## Use the same session for the conversion and dispersion tests

Import only the domain name from WaterWaveBase. Keep the solver package qualified so that `phase_speed` and `group_speed` still refer to DispersiveHydrodynamics. The active project must include WaterWaveBase and DispersiveWaterWaves.

```julia
using DispersiveHydrodynamics
using WaterWaveBase: PeriodicBoxDomain
import DispersiveWaterWaves

box = PeriodicBoxDomain(24.0, 65; depth=1.0, gravity=1.0)
problem = DispersiveWaterWaves.SerreGreenNaghdi(box; β=2//15)
model = from_dispersive_problem(problem)
@assert model.beta ≈ 1/15
k = 1.0
state = (1.0, 0.0)
@assert k * phase_speed(model, k, state) ≈ DispersiveWaterWaves.frequency(problem, k)
@assert 0 < group_speed(model, k, state) < phase_speed(model, k, state)
```

## Reproduce and report

Use [the task guide](docs/agent/SKILL.md) for further examples and [the mathematical manual](docs/manual/manual.typ) for assumptions. Import `DispersiveWaterWaves`, `VariationalWaves` or `WaveTimeSteppers` only for the corresponding interface. For periodic evolution omit the duplicate endpoint. Record the package version, model, frame, numeric type, input units, branch, tolerances, diagnostics and the measured or predicted quantity.

From a checkout with the test dependencies resolved, run `julia --startup-file=no --check-bounds=yes --project=test test/runtests.jl`. Keep [shared examples](docs/examples) executable together. Regenerate shared numbers with `make measure` when measurements change and run `make tutorials`, `make docs` and `make check` with the documented build tools. Give credit from the [reference list](docs/refs.bib) when reporting a model or result.
