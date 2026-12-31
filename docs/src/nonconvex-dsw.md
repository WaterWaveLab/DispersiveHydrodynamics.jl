<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Radiation, travelling fronts and internal bores

A short ripple can travel in phase with a much longer wave. When the group velocity carries that ripple away, a front loses energy to radiation. A different mechanism arises when the nonlinear flux changes curvature. There a single jump can split into waves of different polarities. See [nonconvex-dsw](@manual:nonconvex-dsw).

## Read the regime first

The classification of [Sprenger and Hoefer (2017)](@cite:Sprenger2016) distinguishes a radiating dispersive shock, a crossover regime and a travelling dispersive shock. The returned regime guides the next calculation. A computed periodic end state alone cannot establish a connection to a uniform upstream state.

```@docs
NonconvexDispersionRegime
TDSWFrontSolution
KawaharaDSWResult
CapillaryGravityDSWMap
TwoLayerMCCBoreResult
```

## A fifth derivative and a radiating front

For the scaled equation of [Kawahara (1972)](@cite:Kawahara1972), the frequency `ω = U k − k³ + k⁵` has an inflection at `k² = 3/10`. For the step `0 → −0.06`, the resonant wavenumber is [kawaharaRdswKr](@number:kawaharaRdswKr). At this root the phase speed equals the speed of the leading edge, while the larger group speed carries ripples ahead of it.

[The shaded crossover begins at a jump of one quarter, before the dotted harmonic branch reaches its minimum. The travelling front forms a separate branch. In water waves, the Euler and fifth-order inflection wavenumbers approach each other near the critical Bond number.](@drawing:nonconvex_kawahara_capillary)

Use the [dispersion and front samples](@data:nonconvex_kawahara_capillary) with the [radiation tutorial](tutorial-nonconvex-capillary.md). For the normalized step `0 → −Δ`, genuine nonlinearity fails at `Δ = 1/4`. Along this family the formal harmonic edge reaches its speed minimum of `−0.45` at `Δ = 27/80`, where the dispersion curvature vanishes. The fitting branch folds at `9/20`. The travelling label from `0.58` onwards uses a numerical continuation estimate.

In the normalized positive-third-order equation with left state zero, take a periodic end state `F` of mean `−Δ`. Averaging the travelling equation gives `c = −Δ/2 − Var(F)/(2Δ)`. A nonconstant state therefore travels faster to the left than the hydraulic jump. At `Δ = 1` the variance is [kawaharaTdswVariance](@number:kawaharaTdswVariance), the speed is [kawaharaTdswSpeed](@number:kawaharaTdswSpeed) and the zero-energy residual has magnitude [kawaharaTdswEnergyRes](@number:kawaharaTdswEnergyRes). See [sec-kawahara-tdsw](@manual:sec-kawahara-tdsw) for the sign of the variance term.

```@docs
classify_nonconvex_dsw
kawahara_dsw_solve
tdsw_front_solve
```

## Near critical surface tension

In units of depth and long-wave speed, move with the linear long wave. The third-derivative coefficient `(1 − 3Bo)/6` vanishes at `Bo = 1/3`, leaving the fifth derivative at leading dispersive order. For frequency `Uk − b k³ + d k⁵` a positive inflection wavenumber `√(3b/(10d))` exists only for `b/d > 0`. Just above critical tension, `b < 0` and `d > 0`. A weak compression then has a trailing depression and a leading harmonic edge. Compare with the full water-wave dispersion relation before using the reduction away from criticality. The long-wave setting follows [Iguchi (2007)](@cite:Iguchi2007).

```@docs
capillary_gravity_kawahara
capillary_gravity_dsw_diagram
```

## A bore between two layers

The rigid-lid system of [Choi and Camassa (1999)](@cite:Choi1999a) uses a different tension scale. In the Boussinesq examples of [Esler and Pearce (2011)](@cite:Esler2011), depth is the lower-layer fraction, shear is lower velocity minus upper velocity and `τ` is the inverse interfacial Bond number. Set `h_L = 5/16`, `h_R = 1/4` and `v_R = 0`. The left shear follows from the invariant.

[The dotted line joins the trigonometric and cnoidal parts of a Gardner double bore. In the two-layer example the faster edge is solitary at low tension and harmonic at high tension.](@drawing:gardner_mcc_nonconvex_flux)

For the Gardner solution of [Kamchatnov et al. (2012)](@cite:Kamchatnov2012) the two trains share a boundary. Compare the [Gardner and two-layer data](@data:gardner_mcc_nonconvex_flux) with [sec-gardner-bo](@manual:sec-gardner-bo) and [sec-mcc-bores](@manual:sec-mcc-bores). At `τ = 0.05` the two speeds are [mccLowSMinus](@number:mccLowSMinus) and [mccLowSPlus](@number:mccLowSPlus). The crest rises [mccLowAmp](@number:mccLowAmp) above the right state. Its remaining distance to mid-depth is `1/2 − (h_R + a)`, about `0.13624`.

At `τ = 0.09` the speeds are [mccHighSMinus](@number:mccHighSMinus) and [mccHighSPlus](@number:mccHighSPlus). The solitary edge is now on the left and the signed displacement is negative. The right-state critical value is `1/16`. A solibore connects conjugate uniform states and requires its own matching conditions.

```@docs
mcc_two_layer_bore
mcc_solibore
```
