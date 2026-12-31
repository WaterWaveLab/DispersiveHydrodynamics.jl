<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# DispersiveHydrodynamics.jl

A step in water level can spread into a train of waves. The smallest ripples and the largest crest travel at different speeds. Where will each arrive, and when can a single wave train explain both observations?

For a unit step in the Korteweg–de Vries equation, the two edges travel in opposite directions. The solution of [Gurevich and Pitaevskii (1974)](@cite:Gurevich1974) gives a test that can be done by hand. Start there, then change the dispersion or the jump and check whether the same reasoning still works. See [overview](@manual:overview).

[A simulated KdV step at times four, ten and sixteen spreads between the predicted harmonic and solitary edges. The first ripples travel left as the largest crest moves right.](@drawing:hero_dsw_overview)

Download the [numerical data for the overview](@data:hero_dsw_overview). The edges describe a dispersive shock wave, abbreviated DSW. An edge calculation gives speeds without resolving every crest.

## Install the package

Use Julia 1.10 or later. For a registered release add the registries once, omitting any already present. Then activate a shared environment for the examples.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("dispersive-hydrodynamics"; shared=true)
Pkg.add("DispersiveHydrodynamics")
```

For a local checkout, use `Pkg.develop(path=".")` from the package directory in place of the final command.

## Predict a width before running Julia

The scaled equation of [Korteweg and de Vries (1895)](@cite:Korteweg1895) is `u_t + 6u u_x + u_xxx = 0`. For the step from one to zero, the left edge travels at [kdvUnitSMinus](@number:kdvUnitSMinus) and the right edge at [kdvUnitSPlus](@number:kdvUnitSPlus). Their separation grows by ten length units per unit time. The left wavenumber is [kdvUnitWavenumber](@number:kdvUnitWavenumber) and the solitary crest rises [kdvUnitAmplitude](@number:kdvUnitAmplitude) above the right state.

[first](@example:first)

The second calculation uses the shallow-water bore of [El et al. (2006)](@cite:El2006). For depth ratio `1.2`, the leading speed is [sgnDelta12SPlus](@number:sgnDelta12SPlus) in units of the long-wave speed on the shallow side. The last calculation asks a different question. Small periodic gravity waves become unstable to long longitudinal disturbances above `kh` equal to [bfGravityThreshold](@number:bfGravityThreshold), as shown by [Whitham (1967)](@cite:Whitham1967) in the Journal of Fluid Mechanics. See [quickstart](@manual:quickstart) for all three comparisons.

## Choose the calculation

Use [method-selection](@manual:method-selection) to match the available data to a prediction. The [catalogue](models.md) records each model's assumptions.

For a specified background, find the [dispersion relation](models-dispersion.md). For two uniform states, try the [integrable solutions](integrable-whitham.md) or [fit the edges](el-dsw-fitting.md). If the flux or dispersion changes curvature, examine [radiation and internal bores](nonconvex-dsw.md). For a periodic carrier use [averaged action and stability](averaged-lagrangian.md). To compare predictions with profiles, follow the [evolution and interface guide](phenomena-bridges.md).

[models](@models)

## Work through a decision

Start by [testing a fitted speed](tutorial-el-fitting.md) against a known solution. Then [increase the depth ratio](tutorial-sgn-m3beta-bores.md) until an edge loses monotonicity. The next example asks [when a front radiates](tutorial-nonconvex-capillary.md).

Use [a periodic carrier](tutorial-averaged-lagrangian.md) to separate a change of stability from resonance. Finish by [following a solitary wave](tutorial-soliton-dsw-tunneling.md) through a changing background. Run the five blocks of each page in order. See [tutorials](@manual:tutorials) for the sequence in the manual.

## Read the variables

The examples use scaled quantities unless units are given. Keep one system of units for depth, gravity, tension and density. The phase convention is `θ_x = k` and `θ_t = −ω`. The superscripts on speeds indicate left and right positions. The wave type at either edge can change.

Use the same precision for model parameters, states and grids. The scalar threshold accepts `Float32`, `Float64`, `Double64` from DoubleFloats or `BigFloat` as its argument. For higher precision construct the input in that type before division, for example `BigFloat(6)/5`. The [precision comparison](averaged-lagrangian.md) separates arithmetic error from the finite-time discrepancy in the [simulation results](phenomena-bridges.md).

[dh](@notation)

## Julia help

```@docs
DispersiveHydrodynamics.DispersiveHydrodynamics
```
