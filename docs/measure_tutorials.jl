# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Each frame is an actual solution or one value of a parameter sweep.
# The animated and printed versions use the same stored rows.
include("measure.jl")

function fitting_frames()
    # The BBM case in the edge comparison, sampled every ten time units.
    # Each saved interval contains exactly 1000 steps.
    cfg = PDESimulationConfig(N=2048,L=1500.,t_end=240.,dt=.1,
                              transition_width=5.,n_snapshots=25)
    sim = simulate_dispersive_step(BBMModel(),.5,0.;config=cfg)
    fit = bbm_dsw_exact(.5,0.)
    @assert fit.admissibility.admissible
    times = sim.times
    ix = findall(x -> -40 <= x-sim.step_position <= 360,sim.x)
    x = sim.x[ix] .- sim.step_position
    write_columns("tut_el_fitting_anim"; frame=repeat(eachindex(times);inner=length(x)),
        time=repeat(times;inner=length(x)), x=repeat(x,length(times)),
        value=reduce(vcat,[v[ix] for v in sim.profiles]),
        harmonic=fit.s_minus .* times, solitary=fit.s_plus .* times)
end

function bore_frames()
    b = optimal_m3beta_model().beta
    delta = range(1.,1.6; length=25)
    regular = [sgn_bore_exact_fit(d,1.) for d in delta]
    modified = [sgn_bore_exact_fit(d,1.;beta=b) for d in delta]
    @assert regular[9].admissibility.admissible && !regular[21].admissibility.admissible
    write_columns("tut_sgn_m3beta_bores_anim"; frame=eachindex(delta), delta,
        sgn_minus=getproperty.(regular,:s_minus), sgn_plus=getproperty.(regular,:s_plus),
        mod_minus=getproperty.(modified,:s_minus), mod_plus=getproperty.(modified,:s_plus),
        sgn_ok=[Int(v.admissibility.admissible) for v in regular],
        mod_ok=[Int(v.admissibility.admissible) for v in modified])
end

function capillary_frames()
    bonds = collect(range(.24,.36;length=25))
    bonds[20] = 1/3
    k = range(0.,1.15;length=161)
    water,poly = Float64[],Float64[]
    for B in bonds
        euler = FullEulerWaterModel(surface_tension=B)
        kawahara = capillary_gravity_kawahara(B)
        append!(water,[dispersion_curvature(euler,q,(1.,0.)) for q in k])
        append!(poly,[dispersion_curvature(kawahara,q,0.) for q in k])
    end
    @assert minimum(water) < 0 < maximum(water)
    write_columns("tut_nonconvex_capillary_anim"; frame=repeat(eachindex(bonds);inner=length(k)),
        Bo=repeat(bonds;inner=length(k)), k=repeat(k,length(bonds)), water,poly)
end

function gravity_frames()
    # The fixed-mean and induced-mean coefficients of Whitham (1967).
    kh = range(.8,2.;length=25)
    modulations = whitham_gravity_modulation.(kh)
    threshold = finite_depth_bf_threshold()
    @assert all(v.unstable == (x > threshold) for (v,x) in zip(modulations,kh))
    write_columns("tut_averaged_lagrangian_anim"; frame=eachindex(kh), kh,
        fixed=getproperty.(modulations,:D0), induced=getproperty.(modulations,:X),
        threshold=[threshold])
end

function interaction_frames()
    # Sweep the incident amplitude on a unit rise in mean level.
    # Both profiles are solitary excesses centred in their own frames.
    model = KdVModel()
    amplitudes = range(.25,3.25;length=25)
    x = range(-8.,8.;length=201)
    incoming,outgoing,amplitude = Float64[],Float64[],Float64[]
    function excess(a)
        # The KdV solitary limit is the m = 1 cnoidal profile.
        return [kdv_cnoidal_profile(0.,a/2,a/2,s,0.) for s in x]
    end
    for a in amplitudes
        sol = soliton_dsw_interaction(model,a,0.,1.)
        append!(incoming,excess(a))
        append!(outgoing,excess(sol.a_out))
        push!(amplitude,sol.a_out)
    end
    @assert amplitude[15] == 0 && amplitude[19] == .5
    write_columns("tut_soliton_dsw_tunneling_anim"; frame=repeat(eachindex(amplitudes);inner=length(x)),
        input=amplitudes, output=amplitude, x=repeat(x,length(amplitudes)), incoming,outgoing)
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    fitting_frames()
    bore_frames()
    capillary_frames()
    gravity_frames()
    interaction_frames()
    println("Stored 25 samples for each of five animated tutorials.")
end
