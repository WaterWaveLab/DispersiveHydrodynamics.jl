# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Regenerate measurements used in the manual, reference pages and figures.
# The test environment provides Double64. The reported PDE speeds depend
# on both the sampling time and the initial transition width.
using DispersiveHydrodynamics
using DoubleFloats: Double64
using LinearAlgebra
using Printf

const data_dir = joinpath(@__DIR__, "data")

# Each shorter series has its own abscissas. Leave the unused tail empty.
function write_columns(key; columns...)
    mkpath(data_dir)
    open(joinpath(data_dir, key * ".csv"), "w") do io
        println(io, join(keys(columns), ','))
        for i in 1:maximum(length, values(columns))
            fields = (i <= length(v) ? v[i] : "" for v in values(columns))
            println(io, join(fields, ','))
        end
    end
end

json(x::Real) = isfinite(x) ? string(x) : error("A measurement is nonfinite")
json(x::AbstractString) = repr(x)
json(x::Union{Tuple,AbstractVector}) = "[" * join(json.(x), ", ") * "]"
function json(x::NamedTuple)
    fields = (json(string(k)) * ": " * json(v) for (k,v) in pairs(x))
    return "{\n" * join(fields, ",\n") * "\n}"
end
sci(x) = @sprintf("%.3e", Float64(x))
number(x,d=0) = (value=x,digits=d)

# A change in the sign of a continuous diagnostic or a change of
# admissibility can both be located by halving a bracket.
function boundary(past, lo, hi)
    @assert !past(lo) && past(hi)
    while true
        x = lo + (hi-lo)/2
        (lo == x || hi == x) && return x
        if past(x)
            hi = x
        else
            lo = x
        end
    end
end

# The 256-bit gravity root is compared with the midpoint of an independent
# dyadic bracket. Evaluate the sign of Whitham's effective coefficient
# (1967, equations 57 and 58) at 512 bits, without using the root solver.
function gravity_midpoint()
    setprecision(BigFloat,512) do
        lo,hi = big(1)//1,big(2)//1
        for _ in 1:320
            x = (hi+lo)/2
            f = whitham_gravity_modulation(BigFloat(x)).X
            if f > 0
                hi = x
            else
                lo = x
            end
        end
        return (lo+hi)/2
    end
end

function precision_row(T,midpoint)
    kc = finite_depth_bf_threshold(T)
    s = sgn_bore_exact_fit(T(6)/5,one(T))
    front = tdsw_front_solve(one(T))
    @assert s.admissibility.admissible && front.converged
    # Evaluate D(t) in a wider precision at the rounded numerical solution.
    # Use the actual input ratio of each computation.
    errors = setprecision(BigFloat,512) do
        gap = abs(BigFloat(kc) - BigFloat(midpoint))
        d = BigFloat(s.state_left[1])
        t = BigFloat(s.s_plus)
        D = (((4-t)/3)^21*((1+t)/2)^4/t^5)^(one(t)/10)
        (gap, abs(D - inv(d)))
    end
    label = T === Double64 ? "Double64" : string(T)
    return (label, sci(errors[1]), sci(errors[2]), sci(abs(front.zero_energy_residual)))
end

function precision_table()
    mid = gravity_midpoint()
    rows = [precision_row(T,mid) for T in (Float32,Float64,Double64,BigFloat)]
    table = (header=("Precision","BF kh_c error","SGN D(t) residual","TDSW energy residual"),
             digits=(0,0,0,0),rows=rows)
    @assert parse(Float64,last(rows)[2]) < 1e-70
    # The common constant, linear and quadratic terms cancel. Congy
    # et al. (2025) give the two competing solitary invariants.
    h = one(BigFloat)
    a = h/BigFloat(10)^18
    exact = sgn_soliton_invariant(h,a)
    fit = sgn_soliton_invariant(h,a; method=:el_fitting)
    diff3 = (exact-fit)/a^3
    @assert abs(diff3 + 23h/270) < BigFloat(1e-17)
    return table, Float64(finite_depth_bf_threshold(BigFloat)), last(rows)[2], Float64(diff3)
end

# Three snapshots are shown on the same grid.
# Each measurement approaches the oscillating region from the two plateaux.
function record_kdv(run, gp)
    ix = findall(x -> -114 <= x-run.step_position <= 83,run.x)
    x = run.x[ix] .- run.step_position
    t = run.times[2:end]
    edges = [measure_dsw_edges(x,u[ix],1.0,0.0,time) for
             (u,time) in zip(run.profiles[2:end],t)]
    @assert last(edges).s_plus ≈ run.measured_s_plus
    @assert last(edges).s_minus ≈ run.measured_s_minus
    write_columns("hero_dsw_overview"; x, early=run.profiles[5][ix],
        middle=run.profiles[11][ix], late=last(run.profiles)[ix],
        times=run.times[[5,11,length(run.times)]], time=t,
        harmonic=gp.s_minus .* t, solitary=gp.s_plus .* t,
        left=getproperty.(edges,:s_minus) .* t, right=getproperty.(edges,:s_plus) .* t)
end

function pde_records(gp)
    # All four equations use the package normalization. Smoothing
    # suppresses short transient packets. The BO tails persist longer.
    cases = (("KdV", KdVModel(), 1., 0., 2048, 512., 16., .005, 1.5, 17),
             ("BBM", BBMModel(), .5, 0., 2048, 1500., 240., .1, 5., 3),
             ("Kawahara", KawaharaModel(), 0., -.06, 3072, 3584., 6000., 1.5, 16., 3),
             ("Benjamin–Ono", BenjaminOnoModel(), 1., 0., 8192, 900., 90., .008, 6., 3))
    rows = map(cases) do case
        label,m,l,r,N,L,t,dt,w,ns = case
        cfg = PDESimulationConfig(;N,L,t_end=t,dt,transition_width=w,n_snapshots=ns)
        f = el_dsw_fit(m,l,r)
        sim = simulate_dispersive_step(m,l,r; config=cfg)
        sm,sp = sim.measured_s_minus,sim.measured_s_plus
        @assert f.admissibility.admissible && -L/4 < t*sm < t*sp < L/4-L/N
        @assert abs(sum(last(sim.profiles)-first(sim.profiles))) < 1e-9
        m isa KdVModel && record_kdv(sim,gp)
        (label, f.s_minus, sm, f.s_plus, sp, f.a_solitary, sim.measured_a_peak)
    end
    relative = [max(abs(r[3]-r[2]),abs(r[5]-r[4]))/(r[4]-r[2]) for r in rows]
    @assert maximum(relative[1:3]) < .05 && relative[4] < .25
    table = (header=("Model","Theory s-","PDE s-","Theory s+","PDE s+","Theory a+","PDE a+"),
             digits=(0,5,5,5,5,5,5),rows=rows)
    return table,relative
end
# Local periodic profiles in the Gurevich and Pitaevskii (1974) fan
# and the simple dark fan of El and Hoefer (2016).
function integrable_profiles(gp)
    t1,t2 = 5.,2.
    ξ = range(-7.,5.; length=1201)
    η = range(2.,11.; length=1201)
    a = [kdv_riemann_evaluate(gp,t1*x,t1) for x in ξ]
    dark = nls_riemann_solve(9.,4.,1.,0.)
    b = [nls_riemann_evaluate(dark,t2*x,t2) for x in η]
    @assert dark.cavitation_in_dsw && dark.regime === :dsw2
    @assert nls_riemann_evaluate(dark,t2*dark.vacuum_xi,t2).vacuum
    write_columns("kdv_nls_integrable"; xi=ξ, u=getproperty.(a,:u),
        low=getproperty.(a,:envelope_min), high=getproperty.(a,:envelope_max),
        eta=η, rho=getproperty.(b,:rho), trough=getproperty.(b,:rho_min),
        crest=getproperty.(b,:rho_max), vacuum=[dark.vacuum_xi], times=[t1,t2])
end

function scalar_edges()
    # Use the transport-speed ratio in BBM and the area ratio in a conduit.
    # The loss of curvature is at dimensionless squared wavenumber three.
    bbm(r) = bbm_dsw_exact(0., r-1).k_harmonic^2
    conduit(d) = d * conduit_dsw_exact(d,1.).k_harmonic^2
    whitham(d) = whitham_dsw_fit(d,0.).admissibility.harmonic_monotonicity
    bb = boundary(r -> bbm(r) < 3, .02, .15)
    co = boundary(d -> conduit(d) > 3, 5., 7.)
    wh = boundary(d -> whitham(d) > 0, .1, .2)
    @assert bb ≈ exp(-1.5)/4 && co ≈ 32/5
    @assert abs(wh - .1475804258) < 1e-9
    # The sign of the solitary parameter changes at a black soliton.
    # Its later fold prevents continuation of the saturation fit.
    function speed(d)
        f = saturable_nls_dsw(d)
        return f.s_minus - f.state_left[2]
    end
    black = boundary(d -> speed(d) < 0, 3., 4.)
    fold = boundary(d -> saturable_nls_dsw(d).admissibility.first_failure ===
                    :saturation_breakdown, 4.5, 5.)
    @assert abs(black-3.5175761647) < 1e-8 && abs(fold-4.8727903045) < 1e-8
    ratio = range(1.,.02; length=197)
    area = range(1.,8.; length=151)
    jump = range(.002,.25; length=151)
    density = [range(1.,4.8;length=96); range(4.81,fold-1e-5;length=24)]
    B = [bbm_dsw_exact(0.,r-1) for r in ratio]
    C = conduit_dsw_exact.(area,1.)
    W = whitham_dsw_fit.(jump,0.)
    S = saturable_nls_dsw.(density)
    write_columns("el_fitting_models"; ratio,
        bbm_k2=[f.k_harmonic^2 for f in B],
        conduit_k2=[f.u_left*f.k_harmonic^2 for f in C],
        slope=[f.admissibility.harmonic_monotonicity for f in W],
        relative_speed=[f.s_minus-f.state_left[2] for f in S],
        bbm_minus=getproperty.(B,:s_minus),
        bbm_plus=getproperty.(B,:s_plus), area, conduit_minus=getproperty.(C,:s_minus),
        conduit_plus=getproperty.(C,:s_plus), jump, whitham_minus=getproperty.(W,:s_minus),
        whitham_plus=getproperty.(W,:s_plus), density, sat_minus=getproperty.(S,:s_minus),
        sat_plus=getproperty.(S,:s_plus), limits=[bb,co,wh,black,fold])
    return (;bb,co,wh,black,fold)
end

function bore_records()
    b = optimal_m3beta_model().beta
    critical = boundary(d -> sgn_bore_exact_fit(d,1.).admissibility.harmonic_monotonicity > 0,
                        1.3,1.6)
    @assert abs(critical-1.430172898144403) < 1e-13
    # The peak bound applies to F = (s−u)²/(gh), the squared Froude number.
    peak = sqrt((b+1/3)/b)
    function row(label,f)
        flag = f.admissibility.admissible ? "Admissible" : "Formal"
        return (label,f.s_plus,f.s_minus,f.a_solitary,f.k_harmonic,flag)
    end
    fixed = [1.2,1.4302,1.5,2.]
    rows = [row(string(d),sgn_bore_exact_fit(d,1.)) for d in fixed]
    for Fr in (1.20,1.28)
        bore = favre_undular_bore(Fr)
        push!(rows,row(@sprintf("%.4f (Fr = %.2f)",bore.depth_ratio,Fr),bore.fit))
    end
    table = (header=("Depth ratio","s+","s-","a+","k-","Validity"),
             digits=(0,6,6,6,6,0),rows=rows)
    delta = range(1.,1.7;length=141)
    gravity = [sgn_bore_exact_fit(d,1.) for d in delta]
    modified = [sgn_bore_exact_fit(d,1.;beta=b) for d in delta]
    Fr = [1.1,1.2,1.28,1.3,1.4]
    wall = [favre_undular_bore(f;mode=:piston) for f in Fr]
    jump = favre_undular_bore.(Fr)
    write_columns("sgn_m3beta_favre"; delta,
        sgn_minus=getproperty.(gravity,:s_minus), sgn_plus=getproperty.(gravity,:s_plus),
        mod_minus=getproperty.(modified,:s_minus), mod_plus=getproperty.(modified,:s_plus),
        sgn_ok=[Int(v.admissibility.admissible) for v in gravity],
        mod_ok=[Int(v.admissibility.admissible) for v in modified],
        Fr, wall=getproperty.(wall,:depth_ratio), jump=getproperty.(jump,:depth_ratio),
        critical=[critical], peak=[peak])
    return table,critical,sgn_bore_exact_fit(1.2,1.),peak
end
# Compare the first two regular branches and the independent periodic
# front calculation of Sprenger and Hoefer (2017).
function kawahara_records()
    weak = kawahara_dsw_solve(0.,-.06)
    limits = weak.classification
    d = range(0.,limits.delta_fold; length=226)
    core = [kawahara_dsw_solve(0.,-x) for x in d]
    jump = range(limits.delta_tdsw_numeric,1.2;length=63)
    fronts = tdsw_front_solve.(jump)
    @assert all(f -> f.converged, fronts)
    front = tdsw_front_solve(1.)
    @assert front.converged && front.front_speed ≈ -(1+front.variance)/2
    @assert abs(front.zero_energy_residual) < 1e-13
    k = limits.k_resonant
    @assert phase_speed(weak.model,k,weak.u_right) ≈ weak.s_plus
    map = capillary_gravity_dsw_diagram(range(.2,.3333;length=251),[.001])
    write_columns("nonconvex_kawahara_capillary"; delta=d,
        harmonic=getproperty.(core,:s_minus), solitary=getproperty.(core,:s_plus),
        jump, speed=getproperty.(fronts,:front_speed), variance=getproperty.(fronts,:variance),
        bond=map.bond_grid, euler=map.euler_kz, kawahara=map.poly_kz,
        thresholds=[limits.delta_gnl, limits.delta_kz, limits.delta_fold,
                    limits.delta_tdsw_numeric])
    return k,front
end

function gardner_mcc_records()
    # The focusing double bore joins two periodic bands without a shelf.
    model = GardnerModel(alpha=-1.)
    fan = gardner_riemann_solve(.5,-1.;model)
    @assert fan.sector.regime === :double_bore
    t = 6.
    ξ = range(first(fan.edge_speeds)-1,last(fan.edge_speeds)+1;length=1441)
    wave = [gardner_riemann_evaluate(fan,x*t,t) for x in ξ]
    h = range(.251,5/16; length=81)
    low = [mcc_two_layer_bore(d,1/4;tau=.05) for d in h]
    high = [mcc_two_layer_bore(d,1/4;tau=.09) for d in h]
    @assert all(v -> v.admissible, low) && all(v -> v.admissible, high)
    write_columns("gardner_mcc_nonconvex_flux"; xi=ξ, u=getproperty.(wave,:u),
        lower=getproperty.(wave,:envelope_min), upper=getproperty.(wave,:envelope_max),
        edges=fan.edge_speeds, time=[t], h,
        low_minus=getproperty.(low,:s_minus), low_plus=getproperty.(low,:s_plus),
        high_minus=getproperty.(high,:s_minus), high_plus=getproperty.(high,:s_plus))
    return last(low),last(high)
end

function stability_records()
    # Positive nonlinear zeros are absent on curve one beyond kh critical.
    # Keep the shorter vector on its own explicitly recorded grid.
    x = range(.15,3.5;length=671)
    branch = djordjevic_redekopp_curves(x)
    active = isfinite.(branch.curve1)
    @assert all(active .== (x .< branch.gravity_threshold))
    write_columns("djordjevic_redekopp_diagram"; kh=x,
        kh1=x[active], c1=branch.curve1[active], c2=branch.curve2,
        c3=branch.curve3, c4=branch.curve4, c5=branch.curve5,
        critical=[branch.gravity_threshold])
    d = djordjevic_redekopp_curves([.5,1.,1.3628,2.,3.])
    rows = [(k, isfinite(d.curve1[j]) ? d.curve1[j] : "Absent",
             d.curve2[j],d.curve3[j],d.curve4[j],d.curve5[j])
             for (j,k) in enumerate(d.kh_grid)]
    z = wilton_resonance_bond(1.)
    @assert d.curve3[2] ≈ z
    @assert capillary_gravity_stability(1.,z).near_resonance === :wilton_2
    table = (header=("kh","Curve 1","Curve 2","Curve 3","Curve 4","Curve 5"),
             digits=(4,6,6,6,6,6),rows=rows)
    return table,z,d.curve5[2]
end

function interaction_records(relative)
    amplitude = range(.01,3.;length=300)
    interact(a) = soliton_dsw_interaction(KdVModel(),a,0.,1.)
    waves = interact.(amplitude)
    @assert !first(waves).transmitted && last(waves).transmitted
    # A slow linear bed change in the adiabatic model of El et al. (2012).
    A = .02
    wave = shoaling_undular_bore(A,x -> 1-x/200,0.:.5:100.)
    write_columns("soliton_shoaling_pde"; incident=amplitude,
        outgoing=getproperty.(waves,:a_out), threshold=[first(waves).threshold_amplitude],
        position=wave.x, depth=wave.depth, peak=wave.leading_amplitude ./ A,
        background=wave.background_amplitude ./ A, pde_relative=relative)
    return last(wave.leading_amplitude)/A
end
function measure_manual()
    BLAS.set_num_threads(1)
    gp = kdv_riemann_solve(1.,0.)
    integrable_profiles(gp)
    a = scalar_edges()
    table,critical,sgn,peak = bore_records()
    k,front = kawahara_records()
    low,high = gardner_mcc_records()
    stability,z,z5 = stability_records()
    ladder,kc,gap,cubic = setprecision(precision_table,256)
    println("Computed edge thresholds, periodic fronts and stability curves.")
    pde,relative = pde_records(gp)
    shoaling = interaction_records(relative)
    numbers = (
        kdvUnitSMinus=number(gp.s_minus,1), kdvUnitSPlus=number(gp.s_plus,1),
        kdvUnitAmplitude=number(gp.a_plus,1), kdvUnitWavenumber=number(gp.k_minus,1),
        kdvPdeRelErr=number(first(relative),4),
        sgnDeltaCrit=number(critical,6), sgnDelta12SPlus=number(sgn.s_plus,5),
        sgnDelta12SMinus=number(sgn.s_minus,5), sgnDelta12Amp=number(sgn.a_solitary,5),
        m3betaPeakFroude=number(peak,5), bbmCatastropheRatio=number(a.bb,6),
        conduitZeroCurvature=number(a.co,1), whithamExtremumJump=number(a.wh,6),
        satNlsBlackeningD=number(a.black,5), satNlsBreakdownD=number(a.fold,5),
        kawaharaRdswKr=number(k,5), kawaharaTdswSpeed=number(front.front_speed,5),
        kawaharaTdswVariance=number(front.variance,5),
        kawaharaTdswEnergyRes=number(sci(abs(front.zero_energy_residual))),
        mccLowSMinus=number(low.s_minus,5), mccLowSPlus=number(low.s_plus,5),
        mccLowAmp=number(low.solitary_height,5), mccHighSMinus=number(high.s_minus,5),
        mccHighSPlus=number(high.s_plus,5), bfGravityThreshold=number(kc,10),
        bfThresholdBigErr=number(gap), drX1WiltonZ=number(z,5), drX1Curve5Z=number(z5,5),
        congyCubicDiff=number(cubic,6), shoalingPeakRatio=number(shoaling,2),
        sgnBenchmarks=table, pdeTheoryCheck=pde, djordjevicBoundaries=stability,
        precisionLadder=ladder)
    @assert all(!occursin('|',cell) for t in (table,pde,stability,ladder) for cell in t.header)
    open(joinpath(@__DIR__,"numbers.json"),"w") do io
        println(io,json(numbers))
    end
    println("Measured four reference evolutions. Maximum KdV speed error / fan width = ",
            round(first(relative);digits=6))
end

if abspath(PROGRAM_FILE) == @__FILE__
    measure_manual()
end
