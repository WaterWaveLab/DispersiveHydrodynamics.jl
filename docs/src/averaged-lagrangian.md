<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Averaged action and stability

A water-wave packet drives a slow mean flow. Holding the mean fixed while changing the wave amplitude can reverse the predicted stability of the packet. Start with a periodic wave, find the mean response and then test whether small changes of the wave travel at real speeds. See [averaged-lagrangian](@manual:averaged-lagrangian).

## Read the result at the right scale

A periodic branch records the profile of one wave. The averaged density describes one period. The modulation system describes slow changes of its parameters. A gravity-capillary stability point concerns infinitesimal longitudinal sidebands of a small wave. Finite-amplitude spectral stability requires further analysis.

```@docs
PeriodicWaveBranch
AveragedLagrangianEval
WhithamModulationSystem
ModulationStabilityResult
GravityCapillaryStabilityPoint
DjordjevicRedekoppDiagram
ModulationBreakdownResult
```

## From a travelling wave to action

The first cosine coefficient fixes the signed amplitude. Check `converged` and refine the number of modes. A small projected residual at one truncation leaves the higher harmonics untested. For the surface problem of [Luke (1967)](@cite:Luke1967), the mean refers to elevation. For shallow-water and defocusing Schrödinger waves it refers to total depth and density respectively.

For a modified Serre wave, check the linear limit before increasing the amplitude. In the notation of [Clamond et al. (2017)](@cite:Clamond2015c), page 251 after equation (54), the squared phase speed agrees with the water-wave expansion only through `(kh)²` when `β ≠ 2/15`. Matching through `(kh)⁴` requires `β = 2/15`, or `model.beta = 1/15` here. See [sec-sgn-m3beta](@manual:sec-sgn-m3beta) for the separate crest-angle calculation on page 252.

Use `θ = kx − ωt`. With the variational convention of [Whitham (1967)](@cite:Whitham1967a) in Proceedings of the Royal Society A and [Hayes (1973)](@cite:Hayes1973), the action is `L_ω` and its flux is `−L_k` for the phase average `L`. Keep frequency, wavenumber, amplitude and mean independent during variation. Imposing the dispersion relation inside the density too early can erase the action.

```@docs
solve_periodic_wave
averaged_lagrangian
```

## Which characteristics carry a disturbance?

For a stationary branch without a mean, supply `[k,a]` and solve `L_a = 0` for the frequency. With a mean, supply `[k,a,β,γ]` and solve `L_a = L_b = 0` for `(ω,b)`. A fully reduced density already depends only on `(ω,k)`. That call uses coordinates `[k,ω]` in the returned system.

The speeds of `M p_t + N p_x = 0` solve `det(N − c M) = 0`. A nonreal pair signals loss of hyperbolicity. Distinguish a repeated real root from separated speeds, and check the stationary coordinates when a Jacobian is singular. See [sec-whitham-pencil](@manual:sec-whitham-pencil).

Multiplying both matrices by the same nonzero factor leaves the speeds fixed. Replacing `N` by `N + v M` shifts each speed by `v` and preserves the growth rate for real `v`. The routine `classify_modulation_stability` centres and rescales the spectral problem to preserve this classification. A shift that already erased a speed difference in the input precision cannot be undone. Repeat close cases at higher precision.

```@docs
whitham_modulation_system
classify_modulation_stability
```

## Gravity waves at finite depth

The instability found in deep water by [Benjamin and Feir (1967)](@cite:Benjamin1967a) disappears below a critical relative depth for small gravity waves. The sign criterion of [Lighthill (1965)](@cite:Lighthill1965) predicts instability if `ω₀″ω₂ < 0`. Here `ω₂` includes the mean induced by the packet. The finite-depth criterion of [Whitham (1967)](@cite:Whitham1967) in the Journal of Fluid Mechanics changes sign at `kh =` [bfGravityThreshold](@number:bfGravityThreshold). The [stability tutorial](tutorial-averaged-lagrangian.md) shows the wrong prediction obtained by fixing the mean at `kh = 1`.

Close to the critical depth, `whitham_gravity_modulation` subtracts two nearly equal contributions. Rounding can decide the sign of the difference at `k h_c`. Use `capillary_gravity_stability(kh, zero(kh))` there. The flag `:zero_nonlinearity` means the leading sign test cannot decide stability at the available precision.

```jldoctest
using DispersiveHydrodynamics

kh = finite_depth_bf_threshold()
println(capillary_gravity_stability(kh, zero(kh)).near_resonance)

# output
zero_nonlinearity
```

The absolute difference between the 256-bit `BigFloat` root and the midpoint of a finer rational bisection bracket evaluated with 512-bit arithmetic is [bfThresholdBigErr](@number:bfThresholdBigErr). The proof of uniqueness is in [sec-gravity-threshold](@manual:sec-gravity-threshold). The table compares that numerical root test, the shallow-water fitting integral and the periodic front energy. Each column measures a different error.

[precisionLadder](@table:precisionLadder)

```@docs
lighthill_criterion
finite_depth_bf_threshold
whitham_gravity_modulation
```

## Capillary waves and Wilton ripples

Use `x = kh` and `z = σ k²/(ρg) = Bo x²`. In the diagram of [Djordjević and Redekopp (1977)](@cite:Djordjevic1977), curves one and five mark zeros of the nonlinear shift. Curve two marks zero dispersion. Curve three gives second-harmonic resonance and curve four equates the group and shallow-water speeds.

[The lower nonlinear boundary ends at the gravity threshold. The second-harmonic and long-wave resonances separate branches on which the scalar stability test can be applied.](@drawing:djordjevic_redekopp_diagram)

At `kh = 1` the second harmonic resonates at `z =` [drX1WiltonZ](@number:drX1WiltonZ), while curve five crosses at [drX1Curve5Z](@number:drX1Curve5Z). The [boundary samples](@data:djordjevic_redekopp_diagram) give curve one only where it exists. The shift per squared potential amplitude, `ν`, has units `s/m⁴`. To obtain the shift per squared surface elevation use `ω₂ = J²ν` with `J = g(1 + z)/(2ω₀)`.

[djordjevicBoundaries](@table:djordjevicBoundaries)

Check `near_resonance` before reading `unstable`. A harmonic sharing the carrier speed or a resonant long wave invalidates the scalar test. The default search ends at harmonic eight. For positive `z`, extend through all integers `n ⩾ 2` with `nz < 1` when complete exclusion is needed. Near a zero of either factor the leading sign test can be inconclusive. See [sec-djordjevic-redekopp](@manual:sec-djordjevic-redekopp) for the coefficient corrections and the resonance comparison with [Hsiao and Maspero (2025)](@cite:Hsiao2025).

```@docs
capillary_gravity_stability
djordjevic_redekopp_curves
wilton_resonance_bond
```

## A fold or two coalescing speeds?

For the reduced action flux `B = −L_k`, a simple stationary characteristic has `B_k = 0` and `L_ωk ≠ 0`. A quadratic fold also requires `B_kk ≠ 0`. Coalescence instead requires a vanishing Hessian determinant. The reductions of [Bridges (2015)](@cite:Bridges2015) and [Bridges and Ratliff (2021)](@cite:Bridges2021) suggest KdV and Boussinesq dynamics respectively. Their dispersive coefficients require the underlying equations. See [sec-modulation-breakdown](@manual:sec-modulation-breakdown).

In dimensionless coordinates, `detect_modulation_breakdown` divides a nonzero Hessian by its largest absolute entry before testing its determinant. This keeps the classification invariant under multiplication of the reduced density by a nonzero constant. The reported derivatives retain their original scale.

Check a double speed first, including `c = 0`. With `L_ωω ≠ 0` its speed is `c = −L_ωk/L_ωω`. The coefficient `κ = (∂k + c∂ω)³L` is returned as `cubic_coeff`. A vanishing `κ` within tolerance gives `:degenerate_coalescence`. Otherwise `:coalescence_boussinesq` identifies a candidate for the two-way reduction. A simple stationary speed with `B_kk = 0` gives `:degenerate_fold`.

```@docs
detect_modulation_breakdown
```
