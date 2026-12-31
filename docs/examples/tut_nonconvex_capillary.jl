# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DispersiveHydrodynamics

# For the normalized Kawahara equation the curvature is −6k + 20k³.
nc_model = KawaharaModel()
nc_zero = sqrt(3/10)
@assert zero_dispersion_wavenumber(nc_model) ≈ nc_zero
println("The curvature changes sign at k = ", round(nc_zero, digits=6))
##
# The small jump radiates ahead of the core (Sprenger and Hoefer, 2017).
nc_weak = kawahara_dsw_solve(0.0, -0.06)
nc_k = nc_weak.classification.k_resonant
@assert nc_weak.classification.regime == :rdsw
@assert phase_speed(nc_model, nc_k, -0.06) ≈ nc_weak.s_plus
@assert group_speed(nc_model, nc_k, -0.06) > nc_weak.s_plus
println("The resonant wavenumber is ", round(nc_k, digits=6))
##
nc_cross = kawahara_dsw_solve(0.0, -0.30)
nc_fit = el_dsw_fit(nc_model, 0.0, -0.30)
@assert !nc_fit.admissibility.monotonicity_ok
@assert nc_cross.classification.regime == :cdsw
println("The simple fit fails in the crossover regime.")
##
# Test a separate travelling regime. The periodic state alone
# cannot establish a connection to the constant state.
nc_front = tdsw_front_solve(1.0)
@assert nc_front.converged && nc_front.front_speed < -0.5
@assert nc_front.front_speed ≈ -(1 + nc_front.variance)/2
@assert abs(nc_front.zero_energy_residual) < 1e-13
println("The variance shifts the speed to ",
        round(nc_front.front_speed, digits=6))
##
# Check the long-wave expansion against Euler dispersion near Bo = 1/3.
nc_map = capillary_gravity_dsw_diagram([0.30, 0.33], [0.001])
nc_errors = abs.(nc_map.poly_kz ./ nc_map.euler_kz .- 1)
@assert nc_errors[2] < nc_errors[1]
println("The relative inflection error at Bo = 0.33 is ",
        round(nc_errors[2], digits=5))
