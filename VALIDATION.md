<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# What the wave predictions have been checked against

A predicted edge, a resolved crest and a stability threshold answer different questions. The unit KdV step gives an exact benchmark for the edge calculation. Direct evolution gives a finite-time measurement. For a water-wave packet a change of sign locates a stability threshold, while uniqueness requires a separate argument.

The [mathematical manual](https://waterwavelab.org/docs/DispersiveHydrodynamics/manual.pdf) gives the derivations and corrections to the published formulas. The [bibliography](docs/refs.bib), [test suite](test/runtests.jl), [measurement code](docs/measure.jl) and [numerical tables](docs/numbers.json) identify the source and precision of each comparison.

## Reproduce the calculations

Use Julia 1.10 or later. With the registries in [the installation guide](README.md) available, run `make test` from the package directory to resolve the test project, including DoubleFloats and the three optional packages. To repeat the tests with array bounds checks and run the five decision examples, use the following commands.

```sh
julia --startup-file=no --check-bounds=yes --project=test test/runtests.jl
make tutorials
```

The suite includes a method ambiguity check. Run with one Julia thread for comparison with the measurements. Numerical tolerances in the test files are specific to the quantity and arithmetic.

The command `make measure` regenerates the tables, CSV files and illustrations from [the measurements](docs/measure.jl) and [the tutorial samples](docs/measure_tutorials.jl). It uses the Python plotting environment described by the imports in [the drawing code](docs/plots/draw.py). With WaterWaveDocs available alongside the checkout or selected by `TOOL`, use `make docs` and `make check` to build and compare the online pages and the manual.

## Exact modulation and dispersion

The thirteen concrete model types cover fourteen physical models because `SerreGreenNaghdiModel` represents both classical SGN and modified M3β. The [model tests](test/test_models.jl) compare phase speed, group velocity, curvature, long-wave limits, invariants and inverse state maps. The elliptic functions use the parameter `m`. At `m = 1/2` the Legendre relation reduces to `2EK − K² = π/2`. The tests also check the two Jacobi identities and the third integral at zero characteristic and at characteristic `m`.

In [the integrable cases](test/test_integrable_dsw.jl), the unit Korteweg–de Vries step of Gurevich and Pitaevskii (1974) gives `(s⁻,s⁺,k⁻,a⁺) = (−6,4,2,2)`. Reinsert the recovered middle invariant into `V₂ = x/t` at the two limiting rays and three interior rays. The local mean and profile must lie between the two envelopes. At `x = −5` and `t = 5` the mean is `0.948184` between `0.460807` and `1.539193` to six decimal places. Changing `phase0` from zero to one changes the sample alone. The reversed jump is a rarefaction.

For defocusing nonlinear Schrödinger waves the six strict orderings of El and Hoefer (2016) are tested together with coincident invariants, a periodic middle, dry vacuum and cavitation. With the default coefficients, the simple step `(ρ,u) = (9,4) → (1,0)` reaches zero lower density inside the fan. A local phase choice may move an individual trough.

The Gardner and modified KdV checks use the sectors of Kamchatnov et al. (2012) and El et al. (2017), including kinks, compound waves and joined periodic bands. For the algebraic wave of Ono (1975) and Marchant and Smyth (2012), the default unit step gives `s⁻ = 0`, `s⁺ = 2` and `a⁺ = 4`. Its exponential decay rate is undefined.

## Edge fitting and its limits

The [fitting tests](test/test_el_fitting.jl) compare the method of El (2005) with integrable answers and with separate closed forms. They check both propagation directions, the harmonic group and conjugate phase speeds, the opposite invariant and the three conditions in `AdmissibilityReport`. A finite result after a failed check describes a formal branch.

For Serre–Green–Naghdi waves set `g = h_R = 1` and `u_R = 0`. With `D(t) = ((4 − t)/3)^(21/10) ((1 + t)/2)^(2/5) / √t`, the two roots satisfy `D(x) = Δ` and `D(y) = 1/Δ` as in El et al. (2006). At `Δ = 1.2` the speeds are `0.7981393845` and `1.1841598701`, with height `0.4022345980`. Substitution of the leading speed in the second equation checks the fit independently of the output height.

The harmonic speed minimum at `Δ ≈ 1.4301728981444` is the degeneracy discussed by Hoefer (2014). The modified equations of Clamond et al. (2017) require `b F² < 1/3 + b` with `F = (s − u)²/(gh)` and `b = β_DWW / 2`. The optimal coefficient `1/15` gives the limiting squared Froude number `√6`. The published condition on page 251 after equation (54) reads `β ≠ 2/15` for agreement only through the quadratic term in `kh`. At `β = 2/15` the squared phase speed agrees through fourth order. The Favre comparison of Gavrilyuk et al. (2016) at `Fr = 1.28` gives a hydraulic ratio of `1.377978` and a wall-driven ratio of `1.381921`. These are separate experimental inputs.

For the default BBM law of Benjamin et al. (1972), use `U = 1 + u`. The relation of Congy et al. (2021) gives `U_R/U_L = exp(−3/2)/4` at `k² = 3`. For the conduit of Lowman and Hoefer (2013), backflow starts at area ratio `8/3` and loss of curvature occurs at `32/5`. For the Whitham model of An et al. (2018), the default coefficients give a harmonic speed minimum near jump `0.1475804258`. For the saturable medium of El et al. (2007) at `γ = 0.2` and unit right density, the black soliton at `3.51757616` precedes the fold at `4.87279030`.

## Radiation and the periodic end state

The [nonconvex tests](test/test_nonconvex_dsw.jl) use the normalized frequency `ω = Uk − k³ + k⁵` of Kawahara (1972). The curvature reverses at `k² = 3/10`. For `0 → −0.06`, the root `k_r ≈ 1.01919026` satisfies both phase matching on the right and outward group velocity. For the scaled jump `Δ`, loss of genuine nonlinearity, zero curvature at the fitted edge and the fold occur at `1/4`, `27/80` and `9/20` respectively. Along the family `0 → −Δ` the fitted harmonic speed is `−0.4` at the first value and has its minimum `−0.45` at the second. The travelling classification near `0.58` comes from numerical continuation by Sprenger and Hoefer (2017).

The periodic state of a travelling dispersive shock has mean `−Δ`. The zero upstream state fixes the integration constant. Period averaging removes the derivative terms and leaves `cΔ + (Δ² + Var(F))/2 = 0`. This exact identity fixes the sign of the speed correction. The tests check the variance relation and the zero-energy condition separately at jumps `0.6`, `1` and `3`.

For the unit jump the computed variance is `0.0403468544291` and the speed is `−0.520173427215`. The absolute energy residual is about `1.22 × 10⁻¹⁷` in Float64. The calculation determines a periodic end state. Existence of a front connecting it to the upstream equilibrium remains a separate question.

## Two-layer reference bores

Figures 5 and 8 of [Esler and Pearce (2011)](https://doi.org/10.1017/S0022112010004593) give the low- and high-tension cases in the Boussinesq limit of the Miyata–Choi–Camassa system. Set `h_L = 5/16`, `h_R = 1/4` and `v_R = 0`. The fixed invariant `−√3/2` determines `v_L ≈ 0.1387528790243`. The interfacial tension parameter is the inverse Bond number. The right-state critical value is `1/16`.

| Interfacial tension | Left speed | Right speed | Solitary edge | Signed height |
| --- | ---: | ---: | --- | ---: |
| Low, 0.05 | 0.3898127858 | 0.4810800490 | Right | 0.1137576189 |
| High, 0.09 | 0.4625010742 | 0.5300103411 | Left | −0.1145915396 |

The table gives computed values for the stated inputs. The tests also check the signed squared wavenumbers on both sides and substitute the displacement into the unsquared solitary speed relation. In the low-tension case equation (3.27) gives `(h_R + a)(1 − h_R − a) = (s⁺)²`. The distance `0.1362423811` is measured from the crest to mid-depth. The rise above the right state is `0.1137576189`. The solibore checks test both directions and the tension bound for conjugate states.

## Averaged action and the gravity threshold

The [averaged-action tests](test/test_averaged_lagrangian.jl) compare projected periodic profiles, differentiated trial densities and characteristic polynomials with analytic limits. For `θ = kx − ωt` the convention of Whitham (1967) in Proceedings of the Royal Society A and Hayes (1973) gives action `L_ω` and flux `−L_k`. A reduced density `(ω² − 4k²)/2` gives speeds `−2` and `2`. Tests of the larger system include mean response, singular stationarity, complex speeds, the flux fold of Bridges (2015) and characteristic coalescence of Bridges and Ratliff (2021).

The classification of `det(N − c M) = 0` is invariant under a common nonzero rescaling of `M` and `N`. Replacing `N` by `N + v M` adds the real frame speed `v` to each root and leaves the growth rate unchanged. The function `classify_modulation_stability` removes the common scale and centres the spectrum before computing roots. For instance, the four real speeds `100, 101, 102, 103` must remain distinct in `Float32`. A singular time matrix requires a separate check for constraints.

For `detect_modulation_breakdown` the Hessian is divided by its largest absolute entry when nonzero. The relative tests preserve the classification of `(ω² − k²)/2` as hyperbolic and `(ω² + k²)/2` as elliptic under factors `2²⁰` and `2⁻²⁰`. At the origin, `(ω − 2k)²/2 + k³/6` has a double speed of two and `κ = (∂k + 2∂ω)³L = 1`. Replacing the cubic by `(ω + k)⁴` preserves the double speed but gives `κ = 0`. The classification changes from `:coalescence_boussinesq` to `:degenerate_coalescence`. These derivative tests alone cannot determine the dispersive coefficient.

The finite-depth extension of the deep-water instability of Benjamin and Feir (1967) includes the mean induced by a packet. The sign test of Lighthill (1965) then predicts stability at `kh = 1` and instability at `kh = 2`. The positive transition for the criterion of Whitham (1967) in the Journal of Fluid Mechanics, rounded to 75 decimal places, is

```text
kh = 1.362782756726420064975787553358835879337829073021770760989974598100089268323
```

The scalar solver uses the cleared equation. Close to the root, `whitham_gravity_modulation` subtracts nearly equal contributions to the nonlinear shift. Check `capillary_gravity_stability(kh, zero(kh))` for `:zero_nonlinearity` before trusting the sign. A second calculation bisects the sign of the induced-mean coefficient on `[1,2]` for 320 steps with rational endpoints and 512-bit function evaluations. The absolute difference between the 256-bit BigFloat root and the midpoint of that finer bracket is about `1.119 × 10⁻⁷⁷`. The endpoint signs in this comparison use finite arithmetic. The manual treats uniqueness separately.

| Arithmetic | Gravity root difference | Serre integral residual | Front energy residual |
| --- | ---: | ---: | ---: |
| Float32 | 3.998 × 10⁻⁸ | 6.865 × 10⁻⁸ | 7.462 × 10⁻⁹ |
| Float64 | 6.530 × 10⁻¹⁷ | 5.388 × 10⁻¹⁷ | 1.220 × 10⁻¹⁷ |
| Double64 | 3.117 × 10⁻³² | 4.640 × 10⁻³³ | 1.504 × 10⁻³³ |
| BigFloat, 256 bits | 1.119 × 10⁻⁷⁷ | 8.724 × 10⁻⁷⁸ | 3.667 × 10⁻⁸⁰ |

The Serre integral test uses the actual rounded input depth and reevaluates `D(y)` at 512 bits. The energy column measures the discrete periodic solve. The figures quantify these three tests alone. They cannot bound Fourier truncation, phase, time-stepping or modelling errors.

## Gravity-capillary boundaries

Use `x = kh` and `z = σ k²/(ρg)`. The gravity limit at zero surface tension checks the induced mean. For the five boundaries of Djordjević and Redekopp (1977), the tests compare roots at `x = 1` and `x = 2`. At unity the second-harmonic resonance is `z = tanh²(1)/(3 − tanh²(1)) ≈ 0.2396825654` and the upper nonlinear zero is `2.2645355435`. The lower nonlinear zero disappears at the gravity threshold.

The Wilton-ripple test matches the fundamental phase speed against the specified harmonics. The default search through harmonic eight has finite scope. The tests also deliberately exclude a fourth harmonic by stopping at three. A resonance flag takes precedence over the Boolean instability result. Vanishing dispersion or nonlinearity requires higher order.

## Solitary waves, shoaling and pistons

The [interaction tests](test/test_phenomena.jl) use `q = u + a/2` for normalized KdV. An incident height of `0.5` on a unit background becomes `2.5` after transmission to zero. Reversing with that larger pulse restores `0.5`. On a rise by one, pulses of height at most two are trapped.

For the overtaking Serre invariant of [Congy et al. (2025)](https://doi.org/10.1017/jnw.2025.10008), write `p = a/h` and divide the invariant by depth. Both approaches start with `1 + p/2 − p²/48`. The cubic coefficient is `−61/1440` for exact modulation and `37/864` for edge fitting. The difference is `−23/270`. The test subtracts the common part at `p = 10⁻¹⁴` with 256-bit arithmetic. The shared measurement repeats the difference at `p = 10⁻¹⁸`. The head-on branch uses the exact modulation invariant.

For the slowly varying bed of El et al. (2012), the calculation compares `2A₀/d` at the leading edge with `A₀ d^(−1/4)` in the background. At relative depth one half the leading height is four times the incident jump. This approximation assumes a weak jump and a slow depth change. The piston test recovers the shelf from the imposed wall velocity.

## Direct evolution and a finite-time diagnostic

The scalar runs use smoothed periodic double steps. The right-hand step starts at `L/4`. A scan from each plateau locates the first departure exceeding five per cent of the jump. The speed discrepancy below is the larger absolute error in the two speeds divided by `s⁺ − s⁻` from theory. For KdV this denominator is ten. The ratios are dimensionless.

| Model and step | Grid points | Box length | End time | Time step | Width | Speed discrepancy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| KdV, 1 → 0 | 2048 | 512 | 16 | 0.005 | 1.5 | 0.01582 |
| BBM, 0.5 → 0 | 2048 | 1500 | 240 | 0.1 | 5 | 0.03302 |
| Kawahara, 0 → −0.06 | 3072 | 3584 | 6000 | 1.5 | 16 | 0.03174 |
| Benjamin–Ono, 1 → 0 | 8192 | 900 | 90 | 0.008 | 6 | 0.22823 |

The [shared table](docs/numbers.json) records the two measured speeds and crest heights. For KdV, BBM and the weak Kawahara step the suite also checks the edge wavenumber, height and conservation of the discrete sum. These three speed discrepancies are below `0.05`. The Kawahara height comes from a small-jump expansion.

The algebraic Benjamin–Ono tails decay slowly. At `t = 90` the threshold gives speeds `−0.37844` and `1.54354` against limiting values zero and two. The observed peak is `3.45872` against four. The measurement script uses a separate bound of `0.25` on the speed discrepancy for this run. The comparison measures finite-time and detection effects along with discretization. A convergence study would also vary spatial resolution, time step, box size, transition width and threshold independently.

## Corrections that affect a calculation

The [manual source](docs/manual/manual.typ) gives the intermediate algebra. The section on reading the source formulas in [the final reference chapter](docs/manual/phenomena_bridges.typ) lists the equation numbers and derivations. The checks below show how a changed sign, missing factor or different convention affects the result.

| Source and location | Independent check |
| --- | --- |
| El and Hoefer (2016), preprint version two, equation (2.113) | Differentiating density times phase gradient gives the momentum law. The phase gradient alone has a different flux. |
| Kamchatnov et al. (2012), equations (39) and (40), and El et al. (2017), before equation (A.13) | The small oscillation must be centred at the midpoint of its two oscillating roots. The upper band therefore uses `(u₃ + u₄)/2`. |
| El et al. (2006), equations (12) and (14) to (16) | The solitary limit of the periodic argument contains two factors of the lower root in the denominator under the radical. Both means use the same period normalization. |
| Clamond et al. (2017), page 252 below equation (60) | Cancelling the crest zero gives the absolute slope `(1 − 1/F)/√(3b)`. The interior angles are about `74.16°` at `2b = 2/15` and `77.52°` at `2b = 2(12/π² − 1)/3`. |
| Congy et al. (2021), equation (117) | For a small relative transport drop `δ = 1 − U_R/U_L`, restore the left transport scale. The leading BBM excess starts at `2U_L δ`. |
| Lowman and Hoefer (2013), equations (4.10) and (4.25) | Differentiating the dispersion at fixed wavenumber recovers the reduced equations. The conduit conjugate square tends to zero as the area ratio tends to one. |
| El et al. (2007), preprint version one, equations (38) and (41) | Impose a double root of the travelling first integral at shelf density `D`. The background term has denominator `(1 + γD)²`. |
| An et al. (2018), equations (2.3) to (2.5) | In a unit-speed moving frame subtract `k` from the laboratory frequency. The gravity symbol requires its own solitary profile. |
| [Sprenger and Hoefer (2017)](https://doi.org/10.1137/16M1082196), equation (34), page 39 | The periodic mean balance gives the negative term `−a²/(4Δ)` for first cosine amplitude `a`. |
| Choi and Camassa (1999), after equation (3.54) | With layer one above layer two, the weak polarity change occurs at `h₁/h₂ = √(ρ₁/ρ₂)`. The reciprocal describes a different pole. |
| Esler and Pearce (2011), equation (2.13) | The last shear-flux bracket contains the shear times the second spatial derivative of depth. Independent linearization checks the wavenumber dependence. |
| Whitham (1974), equation (14.22), page 490 | The deep-water elevation shift is `√g k^(5/2)/2`. Testing away from unit wavenumber detects the missing factor of `k`. |
| Djordjević and Redekopp (1977), equations (2.12) and (2.17) | The mass flux requires `2/(1 + z)`. Eliminating the mean gives `gh/(4C²)` in the last term of the mean bracket for group speed `C`. The gravity limit checks the result. |
| Djordjević and Redekopp (1977), equation (3.2) | The upper nonlinear boundary has deep asymptote `kh = 9z/4 − 35/4 + O(1/z)` after restoring `z` from `1 + z`. |
| Hsiao and Maspero (2025), version two near equation (2.11) | At `kh = log(3)/2` and `z = 19/249` the squared phase speeds of harmonics two and three are both `130/249` while the fundamental gives `134/249`. The fourth squared speed is `5530/10209`, above the fundamental, and both factors in `(1/n + n z) tanh(n kh)` increase for `n ⩾ 4`. This isolates the fundamental while allowing a collision of higher harmonics. |
| Bridges (2015), equations (46) and (47) | A linear term in the complex wave equation shifts the frequency by one. Align the frequency before testing the stationary branch. |
| El et al. (2012), equations (3.8b) and (4.22) | The rarefaction speed fixes `U = X/(6T)`. For `B₀ = 2U₀ β^(1/3)` and constant `U₀`, the derivative is `B₀′/B₀ = β′/(3β)`. |
| Congy et al. (2025), equations (5.16) and (5.20) | Differentiate equation (5.13) to recover the numerator without the extra final unity. Expanding equation (5.19) gives the positive fitted cubic coefficient above. |

## Package interfaces

The [extension tests](test/test_bridges.jl) use four arithmetic types. They compare laboratory and moving-frame dispersion, the half coefficient for the modified Serre model, trial actions and the final physical field from periodic time stepping. The trial actions follow the variational conventions of Whitham (1967) in Proceedings of the Royal Society A, Bridges (1997) and Clamond and Dutykh (2012). Converting a trial density does not solve the nonlinear periodic-wave equations. The optional interfaces reject unsupported systems and malformed inputs.
