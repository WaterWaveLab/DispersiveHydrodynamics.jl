<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Which depth produces the observed bore?

A high shelf feeding shallower water can sustain a single right-going bore if its current is compatible with the depths. Find that current, locate the first loss of monotonicity and decide how a wall experiment should set the shelf.

## Recover the missing current

Choose the shallow depth and its long-wave speed as units. The right pool is at rest. For a right-going simple wave the invariant `u − 2√h` stays at `−2`. A shelf depth of `1.2` therefore requires a positive current. The construction follows [El et al. (2006)](@cite:El2006).

[tut_sgn_m3beta_bores-1](@example:tut_sgn_m3beta_bores-1)

## Check a second observable

Use the classical Serre–Green–Naghdi fitting integral. Check the returned current against the invariant and the leading height against `a⁺ = (s⁺)² − 1`. The second relation uses the resting water ahead of the crest. See [sec-sgn-m3beta](@manual:sec-sgn-m3beta).

[tut_sgn_m3beta_bores-2](@example:tut_sgn_m3beta_bores-2)

## Follow the smaller ripples

Increase the depth ratio to `1.5`. The leading crest still has a finite speed, but the trailing speed has passed its minimum at [sgnDeltaCrit](@number:sgnDeltaCrit). The monotonicity test of [Hoefer (2014)](@cite:Hoefer2014) identifies the obstruction.

[tut_sgn_m3beta_bores-3](@example:tut_sgn_m3beta_bores-3)

[The depth ratio sweeps from one to 1.6. Compare the harmonic and solitary speeds of classical SGN and modified M3β at the same ratio. Each frame represents a separate step. Dotted segments mark formal fits.](@animation:tut_sgn_m3beta_bores_anim)

The [depth sweep](@data:tut_sgn_m3beta_bores_anim) includes an admissibility flag for each model. The horizontal parameter changes the experiment from frame to frame.

## Change dispersion at fixed depths

Return to the smaller jump. The model of [Clamond et al. (2017)](@cite:Clamond2015c) retains the current relation and changes the dispersive law. The optimized coefficient is `b = 1/15`. Here `F = (s⁺)²` already denotes the squared Froude number. Check `b F² < 1/3 + b` separately from edge ordering.

[tut_sgn_m3beta_bores-4](@example:tut_sgn_m3beta_bores-4)

## Match the experimental control

For the Favre comparison of [Gavrilyuk et al. (2016)](@cite:Gavrilyuk2016), distinguish a hydraulic depth ratio from the depth induced by the equivalent piston velocity. At front-relative Froude number `1.28` the piston gives a slightly deeper shelf. Call the piston solver independently with the velocity jump and compare both depth and speed.

[tut_sgn_m3beta_bores-5](@example:tut_sgn_m3beta_bores-5)

Use the [bore table](el-dsw-fitting.md) for hydraulic data. For an imposed wall velocity keep the piston result. Neither a fitted minimum nor a limiting crest fixes the empirical onset of breaking. The [next example](tutorial-nonconvex-capillary.md) changes the sign of the dispersive curvature.
