<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Solitary waves, shoaling and direct evolution

How much of a pulse survives a change of background? Measure its height above the local mean on each side. A transmitted pulse can grow while the total elevation of its crest changes by a different amount. The same distinction matters when comparing an isolated pulse with the leading wave of a bore. See [phenomena-bridges](@manual:phenomena-bridges).

[A KdV pulse must exceed height two to cross a unit rise. In panel (b) the local depth falls from `1.0` to `0.5` and the leading wave grows faster than the background. The lower panel shows the larger edge-speed error as a percentage of each predicted fan width.](@drawing:soliton_shoaling_pde)

Download the [transmission, depth and edge data](@data:soliton_shoaling_pde). The first two calculations use modulation theory. The last compares measured edges with predictions from the initial states.

## Results and sampling

The interaction result records a threshold and an invariant. The shoaling result follows the local depth. The piston calculation returns a shelf and edges. For direct evolution retain the spatial grid, saved times and position of the original jump alongside the profiles.

```@docs
SolitonInteractionResult
ShoalingBoreResult
DispersivePistonResult
PDESimulationConfig
PDESimulationResult
```

## Can the pulse cross?

For the normalized KdV equation, conservation of `q = u + a/2` gives `a_out = a_in + 2(u_in − u_out)` on the transmitted branch, following [El and Hoefer (2016)](@cite:El2016). The backgrounds follow the pulse in order of encounter. Check that it meets the wave. When the predicted excess reaches zero the transmitted solitary wave disappears. Try the [reciprocity test](tutorial-soliton-dsw-tunneling.md).

For the shallow-water invariant of [Congy et al. (2025)](@cite:Congy2025), specify the depth and distinguish overtaking from head-on interaction. With `p = a/h` the two overtaking predictions for `Q/h` agree through `p²`. The coefficient of `p³` in the exact modulation value minus the fitting value is `−23/270`, numerically [congyCubicDiff](@number:congyCubicDiff). See [sec-soliton-interaction](@manual:sec-soliton-interaction) and [sec-literature-corrections](@manual:sec-literature-corrections).

```@docs
soliton_dsw_interaction
sgn_soliton_invariant
```

## Slow depth variation and a moving wall

For a small jump `A₀` and slowly varying relative depth `d`, the adiabatic law of [El et al. (2012)](@cite:El2012) gives a leading elevation `2A₀/d`. At half depth the elevation is [shoalingPeakRatio](@number:shoalingPeakRatio) times the initial jump. The background scales as `d^(−1/4)`. Stop using this law when the jump is no longer small compared with the local depth.

A moving wall fixes a velocity. Compare the resulting shelf with the two [Favre depth conversions](el-dsw-fitting.md) of [Gavrilyuk et al. (2016)](@cite:Gavrilyuk2016).

```@docs
shoaling_undular_bore
dispersive_piston
```

## Measuring an edge at finite time

A periodic box holds a smoothed step and a return step. The step of interest starts at `x₀ = L/4`. Scan inward from each plateau in the right half of the box for the first departure exceeding five per cent of the jump. The measured speeds divide the displacements from `x₀` by elapsed time. Vary the threshold, resolution and observation time, and check that the two trains remain separated.

To reproduce each row, pass the five values below as `(N, L, t_end, dt, transition_width)` to the corresponding keywords of `PDESimulationConfig`. The values are the grid size, box length, final time, time step and smoothing width in the normalization of each equation. Keep dealiasing enabled and save 17 snapshots for KdV and three for each other model.

| Model | Left to right | Run parameters |
| --- | --- | --- |
| KdV | `1 → 0` | `(2048, 512, 16, 0.005, 1.5)` |
| BBM | `0.5 → 0` | `(2048, 1500, 240, 0.1, 5)` |
| Kawahara | `0 → −0.06` | `(3072, 3584, 6000, 1.5, 16)` |
| Benjamin–Ono | `1 → 0` | `(8192, 900, 90, 0.008, 6)` |

[pdeTheoryCheck](@table:pdeTheoryCheck)

For the unit KdV step the larger absolute edge-speed discrepancy divided by the theoretical width in speeds `s⁺ − s⁻ = 10` is [kdvPdeRelErr](@number:kdvPdeRelErr). This dimensionless ratio is multiplied by one hundred in the figure. The Kawahara height in the theory column uses a small-jump expansion.

In the Benjamin–Ono run at `t = 90` the algebraic tails of [Ono (1975)](@cite:Ono1975) keep the signal above a fixed threshold farther from the core. The measured discrepancy is about 23 per cent of the theoretical fan width, compared with less than five per cent for each of the KdV, BBM and weak Kawahara runs. The latter fits use exponential solitary tails, with weak radiation in the Kawahara case. These measurements test a particular observation procedure. They give no convergence rate. See [sec-shoaling-pde](@manual:sec-shoaling-pde).

```@docs
simulate_dispersive_step
measure_dsw_edges
```

## Exchanging data with other packages

Load the corresponding Julia package to activate each extension. The conversion from `DispersiveWaterWaves` uses `b = β_DWW / 2` for the modified Serre model of [Clamond et al. (2017)](@cite:Clamond2015c). For the Kawahara model add `k√(gh)` to the moving-frame frequency to compare with laboratory data.

Import `DispersiveWaterWaves` by its module name so that `phase_speed` and `group_speed` still select the functions in `DispersiveHydrodynamics`. On still water of unit depth, check the converted frequency against the source problem and compare the speeds of a packet and a crest.

```jldoctest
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
println(group_speed(model, k, state) < phase_speed(model, k, state))

# output
true
```

The `VariationalWaves` interface returns a callable phase average with metadata. Its single harmonic is a trial profile for actions such as that of [Clamond and Dutykh (2012)](@cite:Clamond2009). The `WaveTimeSteppers` interface takes a uniform periodic grid without a duplicate endpoint. Pass the complex wave function for defocusing Schrödinger evolution. The returned `u` is the final physical field.

```@docs
from_dispersive_problem
from_variational_system
evolve_with_timestepper
```
