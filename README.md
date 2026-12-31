<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# DispersiveHydrodynamics.jl

A sudden change of water depth can send small ripples one way and a large crest the other. DispersiveHydrodynamics.jl predicts the two speeds, checks whether a single expanding wave train can connect the states and compares that prediction with a numerical evolution. It also tests the stability of periodic waves and the transmission of solitary pulses.

Read the [online guide](https://waterwavelab.org/docs/DispersiveHydrodynamics/) for runnable examples and the [mathematical manual](https://waterwavelab.org/docs/DispersiveHydrodynamics/manual.pdf) for derivations, proofs and numerical comparisons.

## Install in Julia

Use Julia 1.10 or later. For a registered release add General and WaterWaveRegistry once, skipping registries already installed. These commands create a shared environment for the examples.

```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("dispersive-hydrodynamics"; shared=true)
Pkg.add("DispersiveHydrodynamics")
```

For a local checkout with the registries already configured, run `Pkg.develop(path=".")` from the package directory in place of the final installation command.

## Predict the width of a wave train

For the equation `u_t + 6u u_x + u_xxx = 0` of Korteweg and de Vries (1895) in scaled variables, take a step from one to zero. The modulation solution of Gurevich and Pitaevskii (1974) gives a left edge moving at `−6` and a right edge moving at `4`. After five time units they are fifty length units apart.

```julia
using DispersiveHydrodynamics

bore = kdv_riemann_solve(1.0, 0.0)
@assert (bore.s_minus, bore.s_plus, bore.k_minus, bore.a_plus) == (-6, 4, 2, 2)
width = 5 * (bore.s_plus - bore.s_minus)
@assert width == 50

water = sgn_bore_exact_fit(1.2, 1.0)
@assert water.admissibility.admissible
@assert water.a_solitary ≈ water.s_plus^2 - 1
@assert round(water.s_plus; digits=5) == 1.18416

critical = finite_depth_bf_threshold()
@assert round(critical; digits=10) == 1.3627827567
println((width=width, leading_speed=water.s_plus, critical_kh=critical))
```

The second calculation uses the shallow-water fit of El et al. (2006). The shallow depth and long-wave speed are one. The deeper shelf has the current needed for a single right-going bore. If both pools start at rest, use `dispersive_riemann_split` to find the intermediate state. The last calculation uses the finite-depth criterion of Whitham (1967) in the Journal of Fluid Mechanics. The result is wavenumber times critical depth.

## Choose a calculation

The thirteen concrete model types cover fourteen physical models. The type `SerreGreenNaghdiModel` represents both classical SGN and modified M3β. The [model catalogue](https://waterwavelab.org/docs/DispersiveHydrodynamics/models.html) and [dispersion relations](https://waterwavelab.org/docs/DispersiveHydrodynamics/models-dispersion.html) give the variables, units and domains. Use typed constructors such as `KdVModel{Float32}()` and `ElFittingConfig{Float32}()` to keep defaults in the chosen precision. For complete self-similar modulation solutions use the [integrable solvers](https://waterwavelab.org/docs/DispersiveHydrodynamics/integrable-whitham.html) for KdV, defocusing nonlinear Schrödinger, Gardner, modified KdV and Benjamin–Ono waves.

For other steps use [the fitting method of El (2005)](https://waterwavelab.org/docs/DispersiveHydrodynamics/el-dsw-fitting.html) for Benjamin–Bona–Mahony, conduit, full-dispersion Whitham, classical or modified Serre–Green–Naghdi and saturable Schrödinger waves. Check `fit.admissibility` before reporting either speed. The [nonconvex examples](https://waterwavelab.org/docs/DispersiveHydrodynamics/nonconvex-dsw.html) cover Kawahara radiation, travelling fronts and two-layer Miyata–Choi–Camassa bores.

For a periodic carrier, [average the action](https://waterwavelab.org/docs/DispersiveHydrodynamics/averaged-lagrangian.html) and test the modulation speeds. The full Euler gravity-capillary calculation distinguishes resonance from instability. The [phenomena guide](https://waterwavelab.org/docs/DispersiveHydrodynamics/phenomena-bridges.html) covers solitary waves, shoaling, pistons and direct Fourier evolution.

## Try a failure and a recovery

Begin with the [edge tutorial](https://waterwavelab.org/docs/DispersiveHydrodynamics/tutorial-el-fitting.html). A large jump gives finite speeds that fail an admissibility test. Continue with [water bores](https://waterwavelab.org/docs/DispersiveHydrodynamics/tutorial-sgn-m3beta-bores.html), [radiating fronts](https://waterwavelab.org/docs/DispersiveHydrodynamics/tutorial-nonconvex-capillary.html), [induced mean flow](https://waterwavelab.org/docs/DispersiveHydrodynamics/tutorial-averaged-lagrangian.html) and [solitary-wave transmission](https://waterwavelab.org/docs/DispersiveHydrodynamics/tutorial-soliton-dsw-tunneling.html). Every illustrated example has [numerical data](docs/data) and an [executable source](docs/examples).

The [usage conventions](AGENTS.md), [plain-text guide](llms.txt) and [task guide](docs/agent/SKILL.md) describe inputs, precision and failure flags. Optional interfaces activate when the corresponding package is loaded. Use `DispersiveWaterWaves` for model conversion, `VariationalWaves` for trial actions and `WaveTimeSteppers` for periodic evolution.

## Reproduce the checks

From a checkout, run `make test` to prepare the test environment and run the Julia suite. Run `make tutorials` for the five worked decisions. The [validation record](VALIDATION.md) explains the checks, the finite-time errors and how to rebuild the shared measurements and documentation.

## Citation and licence

Please cite Dr. Denys Dutykh’s software using [CITATION.cff](CITATION.cff) and credit the authors of the methods used in your calculation. The [bibliography](docs/refs.bib) gives the source records. The library is available under [AGPL-3.0-only](LICENSE) with an optional [commercial licence](COMMERCIAL.md). See also [voluntary research support](SUPPORT.md).
