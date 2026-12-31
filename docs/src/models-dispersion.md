<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Models and dispersion

A long wave and a short ripple on the same background can travel at quite different speeds. Start with a uniform state, choose one propagation family and track the frequency as the wavenumber changes. The long-wave limit checks the units and the chosen frame before any edge calculation.

The construction in [models-integrable](@manual:models-integrable) uses the phase convention `θ_x = k` and `θ_t = −ω`. A crest moves at `ω/k` and a small packet at `∂ω/∂k`. To find the first ripples in a dispersive shock, follow the packet.

[In panel (a) a smaller BBM transport ratio `U_R/U_L` means a stronger jump. Shading marks formal continuations of the BBM, conduit and Whitham edge speeds after a fit fails. The open circle in the saturable medium marks a black soliton before the branch ends.](@drawing:el_fitting_models)

Use the [sampled fits](@data:el_fitting_models) with [sec-bbm-conduit-whitham](@manual:sec-bbm-conduit-whitham). Each horizontal axis uses the physical parameter of its own model.

## Choose a state

The thirteen concrete model types cover fourteen physical models. The type `SerreGreenNaghdiModel` describes both classical SGN with `beta = 0` and modified M3β with nonzero `beta`.

A scalar model takes one field value. An Eulerian model takes a pair such as depth and velocity. Keep the state separate from the model parameters so that both sides of a step use the same physical law. A Riemann solution describes the intervening regions, while a fit may supply only the edges.

Every model and both configuration types accept typed keyword construction. Specify the precision on the constructor to keep omitted coefficients and tolerances in the same type. Supply states and wavenumbers in that type too. Without an explicit type, the constructor promotes all supplied and default coefficients together. For example, `KdVModel(nonlinearity=6f0)` retains `Float64` defaults. At the critical Bond number use single precision throughout to avoid widening an already rounded third.

```jldoctest
using DispersiveHydrodynamics

kdv = KdVModel{Float32}()
water = WhithamModel{Float32}(bond = 1f0/3)
fit = ElFittingConfig{Float32}()
grid = PDESimulationConfig{Float32}(dt = 0.005f0)
@assert phase_speed(kdv, 1f0, 1f0) isa Float32
println((typeof(water.bond), typeof(fit.rtol), typeof(grid.dt)))

# output
(Float32, Float32, Float32)
```

```@docs
AbstractDispersiveModel
AbstractScalarDispersiveModel
AbstractEulerianDispersiveModel
AbstractRiemannSolution
AbstractDSWFit
AbstractModulationSystem
AbstractWavePhenomenon
```

## Scalar waves

The shallow-water equation of [Korteweg and de Vries (1895)](@cite:Korteweg1895) provides a useful scale. The Gardner and modified equations change the flux, as in [Kamchatnov et al. (2012)](@cite:Kamchatnov2012). The regularization of [Benjamin et al. (1972)](@cite:Benjamin1972a) and the fifth derivative of [Kawahara (1972)](@cite:Kawahara1972) instead change short-wave propagation.

The nonlocal model of [Ono (1975)](@cite:Ono1975) has algebraic solitary tails. The model of [Whitham (1974)](@cite:Whitham1974) retains a surface-wave dispersion relation. In the conduit model of [Lowman and Hoefer (2013)](@cite:Lowman2013), the scalar is a positive cross-sectional area.

```@docs
KdVModel
GardnerModel
ModifiedKdVModel
BBMModel
BenjaminOnoModel
KawaharaModel
WhithamModel
ConduitModel
```

## Two propagation families

The shallow-water model of [Green and Naghdi (1976)](@cite:Green1976) and its modification by [Clamond et al. (2017)](@cite:Clamond2015c) share the dispersionless characteristics. The modified coefficient here is `b = β_DWW / 2`. The optimized choice is `b = 1/15`.

For nonlinear Schrödinger waves supply density and phase gradient. For the two layers of [Choi and Camassa (1999)](@cite:Choi1999a) use the lower-layer depth and the velocity difference with the lower layer first. The surface-wave calculations use still depth, gravity, density and surface tension in consistent units.

```@docs
SerreGreenNaghdiModel
DefocusingNLSModel
SaturableNLSModel
TwoLayerMCCModel
FullEulerWaterModel
optimal_m3beta_model
```

## Elliptic parameter

The periodic waves in [the integrable solutions](integrable-whitham.md) use the parameter `m`, the square of the elliptic modulus. The limits `m → 0` and `m → 1` describe a small harmonic wave and an isolated pulse. The wavelength diverges in the second limit.

```@docs
elliptic_K
elliptic_E
elliptic_Pi
jacobi_elliptic
```

## Frequency and solitary speed

The depth Bond number is `Bo = σ/(ρgh²)`. The stability calculation also uses `z = Bo (kh)²`. For nonzero tension these agree only at `kh = 1`.

For an exponentially decaying tail, analytic continuation gives `ω̃(κ) = −iω(iκ)`. Its phase speed gives a candidate solitary speed. This construction of [El (2005)](@cite:El2005) requires a real branch without an intervening singularity. Use the dedicated Benjamin–Ono solution for algebraic tails. See [sec-el-odes](@manual:sec-el-odes).

```@docs
bond_number
linear_frequency
phase_speed
group_speed
dispersion_curvature
conjugate_frequency
solitary_speed
solitary_amplitude
```

## Characteristics and loss of convexity

The long-wave speeds determine which states can be joined by a simple wave. Hold the opposite Riemann invariant fixed along that path. On the path, test both the curvature of the flux and the curvature of the frequency over the wavenumbers encountered. A root of `ω(k) = s k` can carry energy away from a front of speed `s` only if the relative group speed points outwards. See [nonconvex-dsw](@manual:nonconvex-dsw).

```@docs
hyperbolic_speed
riemann_invariants
state_from_invariants
is_convex_dispersion
is_convex_flux
zero_dispersion_wavenumber
resonant_wavenumber
```
