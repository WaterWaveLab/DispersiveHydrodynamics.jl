# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DispersiveHydrodynamics

# El (2005) starts at the opposite edge. For the KdV unit step
# the harmonic wavenumber is two, so the group speed is 6 − 3k².
ef_k = 2.0
ef_speed = 6 - 3 * ef_k^2
@assert ef_speed == -6
println("The predicted harmonic speed is ", ef_speed)
##
ef_fit = el_dsw_fit(KdVModel(), 1.0, 0.0)
ef_gp = kdv_riemann_solve(1.0, 0.0)
@assert ef_fit.admissibility.admissible && ef_fit.s_minus == ef_speed
@assert (ef_fit.s_plus, ef_fit.k_harmonic) == (ef_gp.s_plus, ef_k)
println("The fitted solitary edge travels at ", ef_fit.s_plus)
##
# For BBM use transport U = 1 + u, as in Congy et al. (2021).
ef_bad = bbm_dsw_exact(0.0, -0.96)
@assert ef_bad.k_harmonic^2 > 3 && !ef_bad.admissibility.admissible
println("The stronger BBM step reaches ", ef_bad.admissibility.first_failure)
##
ef_ratio = exp(-1.5)/4
ef_bbm = bbm_dsw_exact(0.5, 0.0)
@assert 1/1.5 > ef_ratio && ef_bbm.admissibility.admissible
@assert (1 + ef_bbm.k_harmonic^2)*exp(ef_bbm.k_harmonic^2/2) ≈ 1.5
println("The smaller step gives k = ", round(ef_bbm.k_harmonic, digits=6))
##
# Check both speeds of the smaller step in a finite-time simulation.
ef_grid = PDESimulationConfig(N=2048, L=1500.0, t_end=240.0, dt=0.1,
                              transition_width=5.0, n_snapshots=3)
ef_run = simulate_dispersive_step(BBMModel(), 0.5, 0.0; config=ef_grid)
ef_gap = max(abs(ef_run.measured_s_minus - ef_bbm.s_minus),
             abs(ef_run.measured_s_plus - ef_bbm.s_plus))
ef_fraction = ef_gap/(ef_bbm.s_plus - ef_bbm.s_minus)
@assert ef_fraction < 0.05
println("The larger error spans ", round(100 * ef_fraction, digits=2),
        "% of the theoretical fan width.")
