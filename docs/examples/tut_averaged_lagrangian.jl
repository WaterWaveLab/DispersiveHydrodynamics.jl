# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DispersiveHydrodynamics

# Whitham (1967) averages over a full turn. For this trial density
# the mean of sin² is one half, so the action is a²ω/2.
al_density = (θ, ω, k, a, b, γ, β) -> a^2 * (ω^2 - 4k^2) * sin(θ)^2/2
al_omega = 2.0
al_action = al_omega/2
@assert al_action == 1
println("The predicted action is ", al_action)
##
al_avg = averaged_lagrangian(al_density, al_omega, 1.0, 1.0)
@assert al_avg.action ≈ al_action && al_avg.action_flux ≈ 2
al_reduced = (ω, k) -> (ω^2 - 4k^2)/2
al_sys = whitham_modulation_system(al_reduced, 0.0, 0.0)
al_test = classify_modulation_stability(al_sys)
@assert al_test.is_hyperbolic && al_test.characteristic_speeds ≈ [-2, 2]
println("The reduced equation has two real speeds, −2 and 2.")
##
# Try the fixed-mean Stokes shift for gravity waves at kh = 1.
al_g = whitham_gravity_modulation(1.0)
al_fixed = al_g.D0/(2 * al_g.c_p)
al_naive = lighthill_criterion(al_g.omega0_pp, al_fixed)
@assert al_naive.unstable && !al_g.unstable
println("Holding the mean fixed predicts instability at kh = 1.")
##
# Include the mean flow induced by the packet before applying
# the longitudinal stability test of Lighthill (1965).
al_corrected = lighthill_criterion(al_g.omega0_pp, al_g.omega2)
@assert al_corrected.regime == :stable
al_kh = finite_depth_bf_threshold()
@assert 1.36 < al_kh < 1.37 && whitham_gravity_modulation(2.0).unstable
println("The induced mean moves the onset to kh = ",
        round(al_kh, digits=10))
##
# Check the gravity limit and exclude the second harmonic resonance
# of Djordjević and Redekopp (1977).
al_limit = capillary_gravity_stability(1.0, 0.0)
al_pole = wilton_resonance_bond(1.0)
al_resonance = capillary_gravity_stability(1.0, al_pole)
@assert al_limit.omega2 ≈ al_g.omega2
@assert al_resonance.near_resonance == :wilton_2
@assert isnan(al_resonance.omega2)
println("The single-carrier test stops at z = ", round(al_pole, digits=6))
