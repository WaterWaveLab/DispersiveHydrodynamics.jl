# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DispersiveHydrodynamics

# The right simple wave of El et al. (2006) keeps u − 2√h fixed.
sgn_depth = 1.2
sgn_current = 2 * (sqrt(sgn_depth) - 1)
@assert sgn_current - 2sqrt(sgn_depth) ≈ -2
println("The shelf current is ", round(sgn_current, digits=6))
##
sgn_fit = sgn_bore_exact_fit(sgn_depth, 1.0)
@assert sgn_fit.admissibility.admissible
@assert sgn_fit.state_left[2] ≈ sgn_current
@assert sgn_fit.a_solitary ≈ sgn_fit.s_plus^2 - 1
println("The leading height is ", round(sgn_fit.a_solitary, digits=6))
##
# Hoefer (2014) identifies the minimum of the harmonic speed.
sgn_large = sgn_bore_exact_fit(1.5, 1.0)
@assert !sgn_large.admissibility.monotonicity_ok
println("The larger step fails through ", sgn_large.admissibility.first_failure)
##
# Return to a smaller step before changing the dispersion law.
sgn_mod = optimal_m3beta_model()
sgn_pair = (sgn_depth, sgn_current)
sgn_smooth = el_dsw_fit(sgn_mod, sgn_pair, (1.0, 0.0))
@assert sgn_smooth.admissibility.admissible
# Clamond et al. (2017) give the smooth-crest condition.
sgn_F = sgn_smooth.s_plus^2
@assert sgn_mod.beta * sgn_F^2 < 1/3 + sgn_mod.beta
println("The modified leading speed is ", round(sgn_smooth.s_plus, digits=6))
##
# Gavrilyuk et al. (2016) distinguish a wall speed from a jump depth.
sgn_wall = favre_undular_bore(1.28; mode=:piston)
sgn_jump = favre_undular_bore(1.28; mode=:belanger)
sgn_check = dispersive_piston(SerreGreenNaghdiModel(), sgn_wall.velocity_jump)
@assert sgn_check.piston_depth ≈ sgn_wall.depth_ratio
@assert sgn_check.s_plus ≈ sgn_wall.fit.s_plus
@assert sgn_wall.depth_ratio > sgn_jump.depth_ratio
println("The wall and jump depth ratios are ",
        round(sgn_wall.depth_ratio, digits=6), " and ",
        round(sgn_jump.depth_ratio, digits=6))
