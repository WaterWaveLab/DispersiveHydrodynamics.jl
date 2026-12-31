<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# When can two speeds describe a wave train?

Suppose two gauges see small ripples first and a large crest later. Can an edge calculation predict both arrivals? Test the method on a known step, make it fail on a second equation, then check a milder step against direct evolution. Run the blocks in order.

## Predict the harmonic speed by hand

For the Korteweg–de Vries step from one to zero the harmonic edge lies on the unit background. The frequency is `ω = 6k − k³` there. The solution of [Gurevich and Pitaevskii (1974)](@cite:Gurevich1974) gives `k = 2`. Differentiate the frequency before substituting the wavenumber. The negative result puts the first ripples to the left of the initial step.

[tut_el_fitting-1](@example:tut_el_fitting-1)

## Check the opposite edge independently

The fitting method of [El (2005)](@cite:El2005) integrates from the opposite edge in each limit. Compare it with the full modulation solution. Agreement on both sides checks the normalization, the orientation and the distinction between group and solitary speed. See [sec-el-odes](@manual:sec-el-odes).

[tut_el_fitting-2](@example:tut_el_fitting-2)

## Choose a jump that breaks the prediction

Change to the regularized equation of [Benjamin et al. (1972)](@cite:Benjamin1972a). In this scaling the long-wave transport speed is `U = 1 + u`. A drop from zero to `−0.96` leaves both speeds positive, yet the ratio `U_R/U_L = 0.04` is below [bbmCatastropheRatio](@number:bbmCatastropheRatio). The fitted harmonic wavenumber crosses the inflection at `k² = 3`.

[tut_el_fitting-3](@example:tut_el_fitting-3)

The report records the failure. Quoting the two formal speeds would hide the change in wave structure.

## Recover a regular branch

Use the step from one half to zero. Following [Congy et al. (2021)](@cite:Congy2021), recover the ratio from the fitted wavenumber and verify it against the input. This check uses the transport speeds, so division by the zero right field never enters.

[tut_el_fitting-4](@example:tut_el_fitting-4)

## Compare with a resolved profile

Advance the smoothed step and measure both edges from the plateaux. Scale the larger absolute speed error by the predicted separation in speed. The test allows five per cent of that interval. See [sec-bbm-conduit-whitham](@manual:sec-bbm-conduit-whitham) for the critical ratio and [sec-shoaling-pde](@manual:sec-shoaling-pde) for the measurement procedure.

[tut_el_fitting-5](@example:tut_el_fitting-5)

[The BBM profile evolves from the smoothed step to time 240. The predicted edges travel at constant speeds. Compare the first visible ripples and the leading crest with those moving positions.](@animation:tut_el_fitting_anim)

The [time samples and predicted positions](@data:tut_el_fitting_anim) use distance from the initial step. The early mismatch shows why an arrival time measured very close to the step is a poor estimate of an asymptotic speed. Next, [use two depth measurements](tutorial-sgn-m3beta-bores.md) to choose a current.
