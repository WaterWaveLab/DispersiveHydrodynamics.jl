<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Does the front radiate?

A ripple can travel at the speed of a front while its energy escapes ahead. Test these two statements separately. Then increase the jump until the simple edge calculation fails and compare the available travelling-wave prediction with a conservation law.

## Locate the change in curvature

For the scaled equation of [Kawahara (1972)](@cite:Kawahara1972), the frequency curvature is `−6k + 20k³`. Discard the zero at the origin and compare the positive root with the model calculation.

[tut_nonconvex_capillary-1](@example:tut_nonconvex_capillary-1)

## Check which way energy leaves

Take a small downward jump. In the radiating regime of [Sprenger and Hoefer (2017)](@cite:Sprenger2016), the phase speed on the right background must equal the leading speed. The group speed must be greater for radiation to travel ahead. Testing both quantities rejects an incoming wave with a matching phase.

[tut_nonconvex_capillary-2](@example:tut_nonconvex_capillary-2)

## Find where the single train fails

Increase the jump to `0.30`. This exceeds `1/4`, the first degeneracy, even though the formal harmonic branch has yet to reach zero curvature at `27/80`. Compare the regime label with the failed monotonicity test.

[tut_nonconvex_capillary-3](@example:tut_nonconvex_capillary-3)

## Use the mean to check a travelling front

Choose a separate jump of one. For the periodic end state the exact mean balance gives `c = −(1 + Var(F))/2`. A nonzero variance forces the speed below `−1/2`. Check that identity and the zero-energy residual separately. Convergence here establishes a numerical periodic state. A connecting orbit would require another calculation. See [sec-kawahara-tdsw](@manual:sec-kawahara-tdsw).

[tut_nonconvex_capillary-4](@example:tut_nonconvex_capillary-4)

## Return to surface waves

The long-wave approximation of [Iguchi (2007)](@cite:Iguchi2007) motivates a comparison near `Bo = 1/3`. Keep the jump small and compare the positive curvature zeros of full Euler and fifth-order dispersion on the low-tension side. The relative discrepancy should shrink between the two samples.

[tut_nonconvex_capillary-5](@example:tut_nonconvex_capillary-5)

[The Bond number sweeps through one third. Follow the nonzero crossing of the Euler and Kawahara curvature curves as it approaches the origin. The horizontal coordinate is wavenumber.](@animation:tut_nonconvex_capillary_anim)

The [sampled curvatures](@data:tut_nonconvex_capillary_anim) compare the two dispersion laws at fixed parameters in each frame. Agreement near the origin gives no guarantee at short wavelengths. See [nonconvex-dsw](@manual:nonconvex-dsw) and continue with [the stability of a periodic carrier](tutorial-averaged-lagrangian.md).
