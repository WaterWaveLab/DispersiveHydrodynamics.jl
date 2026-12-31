<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Can a solitary wave cross the step twice?

A solitary wave grows as the mean falls. Sending a pulse of the original height back up the same step can leave it trapped. Decide which amplitude to use on the return journey, then test a strongly nonlinear shallow-water invariant.

## Predict the outgoing excess

For the normalized Korteweg–de Vries equation the solitary invariant is `q = u + a/2`, with `a` measured above the local mean. Following [El and Hoefer (2016)](@cite:El2016), start with a pulse of height one half on a unit background. Its invariant fixes the height on a zero background.

[tut_soliton_dsw_tunneling-1](@example:tut_soliton_dsw_tunneling-1)

## Cross a falling mean

Pass the two backgrounds in order of encounter. Check both the transmission flag and the value of the invariant. The outgoing amplitude is `2.5`. This calculation assumes that the pulse reaches the changing mean.

[tut_soliton_dsw_tunneling-2](@example:tut_soliton_dsw_tunneling-2)

## Reverse only the background

For a rise from zero to one, the transmitted branch requires `a_in > 2`. Try the original small pulse. The returned zero amplitude records the absence of an outgoing solitary wave. At the threshold the formal excess vanishes.

[tut_soliton_dsw_tunneling-3](@example:tut_soliton_dsw_tunneling-3)

[The incoming KdV amplitude increases through the trapping threshold for a unit rise in mean. Incoming and outgoing excess profiles are centred separately. A transmitted profile appears only above amplitude two.](@animation:tut_soliton_dsw_tunneling_anim)

The [profile samples](@data:tut_soliton_dsw_tunneling_anim) compare different incident amplitudes. The horizontal distance is relative to each crest. The frames contain no information about collision time or phase shift.

## Reverse the complete state

Send back the larger pulse obtained on the downward step. This time the invariant permits transmission. Recovering the original amplitude checks reciprocity on the transmitted branch. See [sec-soliton-interaction](@manual:sec-soliton-interaction).

[tut_soliton_dsw_tunneling-4](@example:tut_soliton_dsw_tunneling-4)

## Check a nonlinear water-wave invariant

Replace the two means by positive depths and use the overtaking branch of [Congy et al. (2025)](@cite:Congy2025). For an incident height of `0.2` on unit depth, compare the invariant before and after transmission to depth `0.8`. The reference value checks the normalization independently of the inverse solve.

[tut_soliton_dsw_tunneling-5](@example:tut_soliton_dsw_tunneling-5)

The [phenomena guide](phenomena-bridges.md) explains the cubic difference between fitting and exact modulation. Use [sec-shoaling-pde](@manual:sec-shoaling-pde) when the depth varies gradually in space or a comparison with direct evolution is needed.
