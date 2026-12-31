<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Fitting the edges of a dispersive shock

A dispersive shock has two simple limits. Its smallest ripples travel at a group speed. Its last isolated pulse moves at a solitary speed. The method of [El (2005)](@cite:El2005) uses these limits to predict the width of the train without solving the periodic wave problem in between.

For a scalar mean `u` with long-wave speed `V`, conservation of waves gives `dk/du = ω_u/(V − ω_k)`. Start with `k = 0` at the solitary edge and integrate towards the harmonic edge. For an exponential tail, start instead at the harmonic edge with `κ = 0` and use the conjugate frequency to find the solitary speed. See [el-fitting](@manual:el-fitting) and [sec-el-odes](@manual:sec-el-odes).

## Decide whether the fit applies

Read `wave_type` and `orientation` before using the speeds. The subscripts in `s_minus` and `s_plus` denote spatial order. Check the report for regular ordered edges, convexity and monotone variation along the fitting path, following [Hoefer (2014)](@cite:Hoefer2014). Retain `first_failure` and `notes` when a test fails. A formal continuation can still return finite numbers. A report marked `:unchecked` requires a fresh check. A solitary speed determines a height only with an independent speed–height relation. For a custom KdV fit in the unit normalization supply `sol_amp_fn = (c,u) -> (c - 6u)/2`. The result without that callback leaves the height as `NaN`.

```@docs
ElFittingConfig
AdmissibilityReport
ScalarDSWFit
EulerianDSWFit
DispersiveRiemannResult
FavreBoreResult
```

## A scalar jump or two families

Use the scalar call for two field values. For one Eulerian family the states must share the opposite invariant. For example, a jump between two pools at rest generally generates two waves. Compute the intermediate state with `dispersive_riemann_split` before interpreting the speed of either wave. The [first tutorial](tutorial-el-fitting.md) tests the construction against an exact modulation solution.

```@docs
el_dsw_fit
el_admissibility_check
el_custom_dsw_fit
dispersive_riemann_split
```

## Shallow water and the Favre experiment

For a right-going Serre–Green–Naghdi bore, set `g = h_R = 1` and `u_R = 0`. A depth ratio `Δ = h_L/h_R` fixes `u_L = 2(√Δ − 1)`. The integral of [El et al. (2006)](@cite:El2006) uses the function

```text
D(t) = ((4 − t)/3)^(21/10) ((1 + t)/2)^(2/5) / √t
D(x) = Δ,     0 < x < 1
D(y) = 1/Δ,   1 < y < 4
s⁻ = 2(√Δ − 1) + √Δ x³,    s⁺ = y,    a⁺ = y² − 1.
```

For a ratio of `1.2` the trailing speed is [sgnDelta12SMinus](@number:sgnDelta12SMinus), the leading speed is [sgnDelta12SPlus](@number:sgnDelta12SPlus) and the elevation is [sgnDelta12Amp](@number:sgnDelta12Amp). The trailing speed turns at [sgnDeltaCrit](@number:sgnDeltaCrit). This is a limit of the simple-wave construction. Wave breaking needs independent physical evidence.

[Open circles mark the last admissible samples for classical and modified Serre bores. The lower panels show how the wall estimate of the shelf exceeds the hydraulic estimate as the front Froude number increases.](@drawing:sgn_m3beta_favre)

The [bore data](@data:sgn_m3beta_favre) include both conversions. For the modification of [Clamond et al. (2017)](@cite:Clamond2015c), let `F = (s − u)²/(gh)` denote the squared Froude number of the crest. Smoothness requires `b F² < 1/3 + b` even when the linear tail remains on the real branch. At `b = 1/15` the limiting value of `F` is [m3betaPeakFroude](@number:m3betaPeakFroude).

The final two rows use the hydraulic depth ratio from the front-relative Froude number, following [Gavrilyuk et al. (2016)](@cite:Gavrilyuk2016). The alternative piston calculation imposes the wall velocity. See [sec-sgn-m3beta](@manual:sec-sgn-m3beta) and [the bore tutorial](tutorial-sgn-m3beta-bores.md).

[sgnBenchmarks](@table:sgnBenchmarks)

```@docs
sgn_bore_exact_fit
favre_undular_bore
```

## Four ways a prediction can change

For the default Benjamin–Bona–Mahony equation set `U = 1 + u`. For `U_L > U_R > 0` the harmonic edge satisfies `(1 + k²) exp(k²/2) = U_L/U_R`. At `k² = 3` the ratio `U_R/U_L` reaches [bbmCatastropheRatio](@number:bbmCatastropheRatio), as in [Congy et al. (2021)](@cite:Congy2021). The analogous conduit calculation of [Lowman and Hoefer (2013)](@cite:Lowman2013) reaches zero curvature at an area ratio of [conduitZeroCurvature](@number:conduitZeroCurvature).

In the saturable medium of [El et al. (2007)](@cite:El2007), take `γ = 0.2` and unit resting right density. The black soliton at shelf density [satNlsBlackeningD](@number:satNlsBlackeningD) precedes the fold of the signed fitting equation at [satNlsBreakdownD](@number:satNlsBreakdownD). Continue the signed speed through zero to distinguish the two.

For the full dispersion studied by [An et al. (2018)](@cite:An2018a), the default Whitham model with right state zero has a harmonic speed extremum at jump [whithamExtremumJump](@number:whithamExtremumJump). The solitary height requires an independent profile calculation. See [sec-bbm-conduit-whitham](@manual:sec-bbm-conduit-whitham) for these tests.

```@docs
bbm_dsw_exact
conduit_dsw_exact
saturable_nls_dsw
whitham_dsw_fit
```
