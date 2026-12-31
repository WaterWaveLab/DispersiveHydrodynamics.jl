<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Does the mean flow change stability?

At a depth of one inverse wavenumber a small periodic gravity wave gives opposite stability predictions depending on how the mean is treated. Check the action convention on a simple density first. Then determine which coefficient belongs in the water-wave test.

## Predict the action before averaging

Use `θ = kx − ωt` and a trial density proportional to `sin²θ`. Its phase average replaces this factor by one half. The derivative with respect to frequency is `a²ω/2`, following the variational argument of [Whitham (1967)](@cite:Whitham1967a) in Proceedings of the Royal Society A. Even when the density vanishes on the dispersion relation, its derivative need not vanish.

[tut_averaged_lagrangian-1](@example:tut_averaged_lagrangian-1)

## Recover the two characteristic speeds

Compare the computed action and flux with the derivatives by hand. Then use the reduced quadratic density with speeds `−2` and `2`. This separate check fixes the sign of the flux and the order of the two variables. See [sec-whitham-pencil](@manual:sec-whitham-pencil).

[tut_averaged_lagrangian-2](@example:tut_averaged_lagrangian-2)

## Try holding the mean fixed

Take a pure gravity wave with `kh = 1`. Substitute the fixed-mean Stokes shift into the sign test of [Lighthill (1965)](@cite:Lighthill1965). The resulting prediction disagrees with the packet calculation. The discrepancy persists even with an exactly known fixed-mean coefficient.

[tut_averaged_lagrangian-3](@example:tut_averaged_lagrangian-3)

## Let the packet induce a mean

Use the shift that includes the mean level and current induced by the packet, as in the gravity-wave calculation of [Whitham (1967)](@cite:Whitham1967) in the Journal of Fluid Mechanics. The corrected product predicts stability at `kh = 1` and instability at `kh = 2`. Locate the change between these values. See [sec-gravity-threshold](@manual:sec-gravity-threshold) for uniqueness.

[tut_averaged_lagrangian-4](@example:tut_averaged_lagrangian-4)

[The parameter kh increases from 0.8 to two. Compare the fixed-mean gravity coefficient with the coefficient including the induced mean. Only the latter changes sign at the finite-depth threshold.](@animation:tut_averaged_lagrangian_anim)

Use the [coefficient samples](@data:tut_averaged_lagrangian_anim) to find the two adjacent depth values that bracket the change of sign. Each frame uses a different relative depth.

## Stop at a Wilton resonance

First set the carrier tension parameter `z = σ k²/(ρg)` to zero and recover the gravity shift. Then choose the second-harmonic resonance of [Djordjević and Redekopp (1977)](@cite:Djordjevic1977). The fundamental and its second harmonic now travel together. The single-carrier coefficient is undefined.

[tut_averaged_lagrangian-5](@example:tut_averaged_lagrangian-5)

Read `near_resonance` before interpreting a stability flag. The [stability reference](averaged-lagrangian.md) explains the higher harmonics and [sec-djordjevic-redekopp](@manual:sec-djordjevic-redekopp) derives the five boundaries. Next, [follow an isolated pulse](tutorial-soliton-dsw-tunneling.md) as the background changes.
