# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DispersiveHydrodynamics

# Begin with the unit bore of Gurevich and Pitaevskii (1974).
q_kdv = kdv_riemann_solve(1.0, 0.0)
@assert (q_kdv.s_minus, q_kdv.s_plus, q_kdv.a_plus) == (-6, 4, 2)
println("The KdV edges travel at ", q_kdv.s_minus, " and ", q_kdv.s_plus)

# Compare El et al. (2006) and Whitham (1967) in their own units.
q_bore = sgn_bore_exact_fit(1.2, 1.0)
q_kh = finite_depth_bf_threshold()
@assert q_bore.admissibility.admissible && 1.36 < q_kh < 1.37
println("The Serre leading speed is ", round(q_bore.s_plus, digits=5))
println("The gravity instability starts at kh = ", round(q_kh, digits=10))
