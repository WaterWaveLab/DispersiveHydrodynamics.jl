// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak: true)
= Five experiments with waves <tutorials>
#set par(leading: 0.46em, spacing: 0.78em)

Each experiment starts in a fresh Julia session with
`DispersiveHydrodynamics` available. Run the five blocks in order.
Predict what the next assertion should say before reading the answer.
The first sequence of pictures follows physical time. The remaining
four vary one parameter at a time. The numerical columns in `docs/data/`
share the names of the corresponding illustrations.

== How far can a group velocity predict a bore?

*Predict the small-wave speed.* The unit KdV step fixes $k^-=2$
by @sec-kdv-gp. Differentiate $omega=6k-k^3$ on the left plateau.
The result should be negative even though the plateau transports
long waves to the right.

#example("tut_el_fitting-1")

*Compare two routes.* The fitting construction of @El2005 uses only
the limiting waves. The solution of @Gurevich1974 also describes the
interior. Both must select the same harmonic wavenumber and the same
solitary edge for these data.

#example("tut_el_fitting-2")

*Drive a fit past its limit.* In the BBM normalization of
@sec-bbm-conduit-whitham, $U=1+u$. The next step has right-to-left
transport ratio $0.04$. Compare it with #number("bbmCatastropheRatio").
The squared wavenumber should exceed three even though the real root
still exists.

#example("tut_el_fitting-3")

#pagebreak(weak: true)
*Return to the regular branch.* Use a left field of one half and a
right field of zero. The ratio is now $2/3$. Check the logarithmic
integral of @Congy2021 by substituting the computed wavenumber into
its exponential form.

#example("tut_el_fitting-4")

#drawing("tut_el_fitting_anim", placement: none, width: 98%, caption: [A smoothed BBM step evolves in time. Compare the first small ripples and the leading elevation with the predicted harmonic and solitary rays as the fan opens.]) <fig-tut_el_fitting_anim>

*Measure both edges.* At time $240$ compare the crossings in
@fig-tut_el_fitting_anim with the predicted rays. The more distant crossing determines
the error as a fraction of the full predicted separation. The BBM row
in @sec-shoaling-pde uses the same interval and smoothing width.

#example("tut_el_fitting-5")

#pagebreak(weak: true)
== Is the measured jump compatible with the water model?

*Predict the current.* In gravity units a right-going SGN bore into
rest at unit depth holds $u-2sqrt(h)=-2$. Compute the current needed
for the specified left depth. Starting that side at rest would change
the Riemann problem.

#example("tut_sgn_m3beta_bores-1")

*Recover a height from speed.* The solitary relation of @El2006
gives $a^+=(s^+)^2-1$ in these units. Check the depth, the current
and the height against the first row of @sec-sgn-m3beta.

#example("tut_sgn_m3beta_bores-2")

*Cross the minimum.* Increase the ratio to $1.5$. The formal roots
of @eq-serre-D persist. The derivative in @prop-serre-turn has changed
sign, so the fitted bore should fail the monotonicity test of
@Hoefer2014.

#example("tut_sgn_m3beta_bores-3")

*Change the dispersion at fixed states.* Return to $1.2$ and use
the coefficient matching gravity through fourth order in squared
phase speed. The smooth-crest test of @Clamond2015c uses the square
of $F$, itself a squared speed ratio. In @fig-tut_sgn_m3beta_bores_anim
compare the last admissible segment for each model.

#example("tut_sgn_m3beta_bores-4")

#drawing("tut_sgn_m3beta_bores_anim", placement: none, width: 98%, caption: [Each segment spans the fitted edge speeds at a chosen depth ratio. As the ratio increases the modified bore fails the admissibility test before the classical one. A formal segment shows the continuation of the equations.]) <fig-tut_sgn_m3beta_bores_anim>

*Interpret a hydraulic measurement.* A front Froude number fixes both
a hydraulic depth and a velocity jump. Use the latter as a wall speed
and check which of the two depth ratios it reproduces. The distinction
in @Gavrilyuk2016 matters even below breaking.

#example("tut_sgn_m3beta_bores-5")

#pagebreak(weak: true)
== Does a resonant ripple travel ahead of the crest?

*Find the inflection.* The normalized Kawahara law in
@sec-kawahara-tdsw gives curvature $-6k+20k^3$.
Discard the root at the origin and predict the first positive one.

#example("tut_nonconvex_capillary-1")

*Test direction as well as speed.* For the weak step of
@Sprenger2016, evaluate phase and group speeds on the right plateau
$-0.06$. A ripple locked to the core can carry energy ahead only if
the group velocity exceeds the core speed.

#example("tut_nonconvex_capillary-2")

*Enter the crossover.* The jump $0.30$ is above $1/4$ and below
$27/80$. Expect the monotonicity test to fail while the predicted
harmonic wavenumber is still below the inflection.

#example("tut_nonconvex_capillary-3")

*Use the periodic tail.* At unit jump replace the extrapolated weak
core with a periodic end satisfying the mean and energy equations.
By @thm-tdsw-flux any positive variance shifts the speed below
$-1/2$. The small residual checks the periodic end alone.

#example("tut_nonconvex_capillary-4")

#drawing("tut_nonconvex_capillary_anim", placement: none, width: 98%, caption: [Compare the curvature of the Euler frequency with its fifth-order expansion at successive Bond numbers. The positive zero approaches the origin from below critical tension. At one third the cubic term vanishes.]) <fig-tut_nonconvex_capillary_anim>

*Return to water waves.* Track the two zeros in @fig-tut_nonconvex_capillary_anim.
The scaling of @Iguchi2007 explains why
the polynomial inflection should approach the Euler inflection as
the Bond number increases from $0.30$ to $0.33$. Compare the relative
wavenumber errors at the two tensions.

#example("tut_nonconvex_capillary-5")

#pagebreak(weak: true)
== Can the induced current reverse a stability verdict?

*Average a known density.* The mean of $sin^2 theta$ is one half.
The amplitude and frequency in the following calculation therefore
give action $a^2 omega/2=1$. The sign convention for flux is the one
in @sec-whitham-pencil.

#example("tut_averaged_lagrangian-1")

*Recover the characteristics.* The reduced quadratic density has
$L_(omega omega)=1$, $L_(omega k)=0$ and $L_(k k)=-4$.
The determinant must have roots $-2,2$. Compare them with the
computed pair before considering a physical carrier.

#example("tut_averaged_lagrangian-2")

*Hold the mean fixed.* At $k h=1$ the fixed-mean coefficient is
positive while $omega_0''<0$. The criterion of @Lighthill1965 then
predicts instability. Compare this prediction with the gravity result
that allows mass transport.

#example("tut_averaged_lagrangian-3")

#drawing("tut_averaged_lagrangian_anim", placement: none, width: 98%, caption: [The fixed-mean coefficient stays positive. Only the coefficient including the induced current and surface displacement changes sign as relative depth passes the gravity threshold.]) <fig-tut_averaged_lagrangian_anim>

*Restore the mean.* Use @eq-induced-mean to explain the separation
of the curves in @fig-tut_averaged_lagrangian_anim. The prediction at unit relative depth reverses. Increasing
the depth to two crosses the unique threshold of @thm-gravity-root.

#example("tut_averaged_lagrangian-4")

*Approach a resonance.* Check that the capillary formula at zero
tension recovers the gravity result. At the second harmonic of
@sec-djordjevic-redekopp the stationary second-mode equation loses
its coefficient. The shift is undefined there.

#example("tut_averaged_lagrangian-5")

#pagebreak(weak: true)
== Which solitary waves cross a rise?

*Predict the transmitted height.* A KdV pulse of height one half
starts on a unit background. Across a drop to zero its invariant
$u+a/2$ remains $1.25$. Predict the outgoing excess before calling
the interaction function.

#example("tut_soliton_dsw_tunneling-1")

*Test a downward crossing.* Assume the pulse approaches from behind
and meets the mean wave. Compare the returned invariant and outgoing
height with the two quantities just found.

#example("tut_soliton_dsw_tunneling-2")

*Reverse only the mean.* Send the same small pulse up a unit rise.
The algebra would require a negative outgoing height. Interpret a
zero return with a false transmission flag as trapping. In
@fig-tut_soliton_dsw_tunneling_anim find the first profile with a
positive outgoing excess.

#example("tut_soliton_dsw_tunneling-3")

#drawing("tut_soliton_dsw_tunneling_anim", placement: none, width: 98%, caption: [Each pair shows crest-centred KdV excesses on the two sides of a unit rise for a different incident amplitude. The outgoing pulse appears only above height two. The horizontal axis measures distance from each crest.]) <fig-tut_soliton_dsw_tunneling_anim>

*Reverse the complete encounter.* Use the large outgoing pulse of
the downward crossing as the next incident pulse. The invariant predicts
recovery of the initial half-unit height under reciprocity.

#example("tut_soliton_dsw_tunneling-4")

*Check a strongly nonlinear pulse.* Replace the KdV mean by water
depth and use the invariant of @Congy2025. The pulse falls from unit
depth to $0.8$. Compare the two evaluations of @eq-sgn-invariant
and the independently specified incident value. The difference from
the fitting approximation is quantified by @prop-sgn-difference.

#example("tut_soliton_dsw_tunneling-5")
