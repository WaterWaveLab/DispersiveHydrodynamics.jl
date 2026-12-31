# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DispersiveHydrodynamics

# For KdV the invariant is u + a/2 (El and Hoefer, 2016).
st_model = KdVModel()
st_in = 0.5
st_q = 1 + st_in/2
@assert 2 * st_q == 2.5
println("The predicted excess on the zero background is ", 2 * st_q)
##
st_down = soliton_dsw_interaction(st_model, st_in, 1.0, 0.0)
@assert st_down.transmitted && st_down.a_out == 2 * st_q
@assert st_down.invariant_in == st_q
println("The transmitted soliton has amplitude ", st_down.a_out)
##
# Reverse the change in the mean but first keep the small input.
st_small = soliton_dsw_interaction(st_model, st_in, 0.0, 1.0)
@assert !st_small.transmitted && iszero(st_small.a_out)
@assert st_small.threshold_amplitude == 2
println("The rising mean traps pulses up to amplitude ",
        st_small.threshold_amplitude)
##
# Reciprocity uses the outgoing amplitude of the downward step.
st_up = soliton_dsw_interaction(st_model, st_down.a_out, 0.0, 1.0)
@assert st_up.transmitted && st_up.a_out == st_in
println("Reversing with the larger pulse recovers ", st_up.a_out)
##
# Check the strongly nonlinear invariant of Congy et al. (2025)
# on a decrease in depth. The two depths use the same units.
st_serre = soliton_dsw_interaction(SerreGreenNaghdiModel(), 0.2, 1.0, 0.8)
st_before = sgn_soliton_invariant(1.0, 0.2)
st_after = sgn_soliton_invariant(0.8, st_serre.a_out)
@assert st_serre.transmitted && st_after ≈ st_before
@assert isapprox(st_before, 1.09891522228445; atol=1e-13)
println("The Serre invariant on both sides is ",
        round(st_after, digits=10))
