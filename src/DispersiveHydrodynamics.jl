# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    DispersiveHydrodynamics

Generic-precision Julia library for dispersive shock waves, Whitham modulation
theory, El's edge-fitting method, non-convex dispersive hydrodynamics, and
averaged Lagrangians across nonlinear water-wave and fluid equations
([Whitham (1974)](@cite:Whitham1974); [El (2005)](@cite:El2005);
[El and Hoefer (2016)](@cite:El2016)).

The library organizes six complementary mathematical capabilities under one
precision-polymorphic interface supporting `Float32`, `Float64`, `Double64`,
and `BigFloat` without downcasting.

- **Models and linear/conjugate dispersion**: thirteen concrete model types
  covering fourteen canonical scalar and bidirectional Eulerian systems
  including Korteweg–de Vries, Gardner, modified KdV, Benjamin–Bona–Mahony,
  Benjamin–Ono, Kawahara, full-dispersion Whitham, viscous conduit,
  Serre–Green–Naghdi and its dispersion-improved modified `M3β` family,
  defocusing cubic and saturable NLS, two-layer Miyata–Choi–Camassa, and full
  irrotational Euler capillary–gravity water waves.
- **Integrable Whitham modulation benchmarks**: exact Gurevich–Pitaevskii KdV
  modulation, complete six-regime defocusing NLS Riemann solver with cavitation
  and vacuum detection, exact Gardner and modified KdV non-convex flux solver
  covering cnoidal bores, kinks, trigonometric bores, and double bores, and the
  exact algebraic Benjamin–Ono dispersive shock wave.
- **El's DSW edge fitting**: automated scalar, bidirectional Eulerian, and
  user-defined non-integrable dispersive shock wave fitting with all three
  admissibility checks (spectral regularity and speed ordering, flux and
  dispersion convexity, and monotonicity / gradient-catastrophe detection),
  bidirectional Riemann wave splitting, and Favre undular bore hydraulics.
- **Non-convex dispersion and internal bores**: Kawahara and capillary–gravity
  radiating (`RDSW`), crossover (`CDSW`), and travelling (`TDSW`) dispersive
  shock waves across `Bo = 1/3` with the exact mean-flux front speed
  `c = −Δ/2 − Var(F)/(2 Δ)`, together with low- and high-tension two-layer
  Miyata–Choi–Camassa bores and solibores.
- **Averaged Lagrangians and modulational stability**: generic-precision
  Fourier–Galerkin periodic wave branches, automated Whitham averaged Lagrangian
  and quasilinear `(M, N)` pencil assembly, polynomial-root hyperbolicity and
  ellipticity classification, exact finite-depth Benjamin–Feir threshold
  `k h_c ≈ 1.3627827567`, corrected Djordjević–Redekopp capillary–gravity
  stability curves with Wilton-ripple resonances, and Bridges flux-fold and
  coalescence breakdown diagnostics.
- **Hydrodynamic phenomena and ecosystem bridges**: solitary-wave transmission
  and trapping through dispersive shock waves and rarefactions (KdV exact and
  strongly nonlinear SGN modulation invariants), adiabatic bore shoaling over
  sloping beds, dispersive pistons, a built-in Fourier pseudospectral reference
  simulator, and optional weak-dependency extensions for `DispersiveWaterWaves.jl`,
  `VariationalWaves.jl`, and `WaveTimeSteppers.jl`.

```jldoctest
julia> using DispersiveHydrodynamics

julia> sol = kdv_riemann_solve(1.0, 0.0);

julia> (sol.wave_type, sol.s_minus, sol.s_plus, sol.a_plus)
(:dsw, -6.0, 4.0, 2.0)
```
"""
module DispersiveHydrodynamics

using AbstractFFTs
using FFTW
using LinearAlgebra
using Random
using WaterWaveBase

# Abstract hierarchy
export AbstractDispersiveModel,
       AbstractScalarDispersiveModel,
       AbstractEulerianDispersiveModel,
       AbstractRiemannSolution,
       AbstractDSWFit,
       AbstractModulationSystem,
       AbstractWavePhenomenon

# Concrete dispersive models
export KdVModel,
       GardnerModel,
       ModifiedKdVModel,
       BBMModel,
       BenjaminOnoModel,
       KawaharaModel,
       WhithamModel,
       ConduitModel,
       SerreGreenNaghdiModel,
       DefocusingNLSModel,
       SaturableNLSModel,
       TwoLayerMCCModel,
       FullEulerWaterModel,
       optimal_m3beta_model

# Generic-precision elliptic functions
export elliptic_K,
       elliptic_E,
       elliptic_Pi,
       jacobi_elliptic

# Configuration and result structs
export ElFittingConfig,
       AdmissibilityReport,
       ScalarDSWFit,
       EulerianDSWFit,
       DispersiveRiemannResult,
       FavreBoreResult,
       KdVWhithamState,
       KdVRiemannSolution,
       NLSWhithamState,
       NLSRiemannSolution,
       GardnerSector,
       GardnerRiemannSolution,
       BenjaminOnoDSWSolution,
       NonconvexDispersionRegime,
       TDSWFrontSolution,
       KawaharaDSWResult,
       CapillaryGravityDSWMap,
       TwoLayerMCCBoreResult,
       PeriodicWaveBranch,
       AveragedLagrangianEval,
       WhithamModulationSystem,
       ModulationStabilityResult,
       GravityCapillaryStabilityPoint,
       DjordjevicRedekoppDiagram,
       ModulationBreakdownResult,
       SolitonInteractionResult,
       ShoalingBoreResult,
       DispersivePistonResult,
       PDESimulationConfig,
       PDESimulationResult

# Pillar 1: Models, dispersion relations, and hydrodynamic queries
export bond_number,
       linear_frequency,
       phase_speed,
       group_speed,
       dispersion_curvature,
       conjugate_frequency,
       solitary_speed,
       solitary_amplitude,
       hyperbolic_speed,
       riemann_invariants,
       state_from_invariants,
       is_convex_dispersion,
       is_convex_flux,
       zero_dispersion_wavenumber,
       resonant_wavenumber

# Pillar 2: Integrable Whitham modulation benchmarks
export kdv_whitham_speeds,
       kdv_riemann_solve,
       kdv_riemann_evaluate,
       kdv_cnoidal_profile,
       nls_whitham_speeds,
       nls_riemann_classify,
       nls_riemann_solve,
       nls_riemann_evaluate,
       gardner_classify_step,
       gardner_riemann_solve,
       gardner_riemann_evaluate,
       benjamin_ono_dsw,
       benjamin_ono_evaluate

# Pillar 3: El's DSW edge fitting and bidirectional Riemann splitting
export el_dsw_fit,
       el_admissibility_check,
       el_custom_dsw_fit,
       dispersive_riemann_split,
       sgn_bore_exact_fit,
       favre_undular_bore,
       bbm_dsw_exact,
       conduit_dsw_exact,
       saturable_nls_dsw,
       whitham_dsw_fit

# Pillar 4: Non-convex dispersive hydrodynamics and two-layer MCC bores
export classify_nonconvex_dsw,
       kawahara_dsw_solve,
       tdsw_front_solve,
       capillary_gravity_kawahara,
       capillary_gravity_dsw_diagram,
       mcc_two_layer_bore,
       mcc_solibore

# Pillar 5: Averaged Lagrangians and modulational stability
export solve_periodic_wave,
       averaged_lagrangian,
       whitham_modulation_system,
       classify_modulation_stability,
       lighthill_criterion,
       finite_depth_bf_threshold,
       whitham_gravity_modulation,
       capillary_gravity_stability,
       djordjevic_redekopp_curves,
       wilton_resonance_bond,
       detect_modulation_breakdown

# Pillar 6: Phenomena, PDE simulator, and ecosystem bridges
export soliton_dsw_interaction,
       sgn_soliton_invariant,
       shoaling_undular_bore,
       dispersive_piston,
       simulate_dispersive_step,
       measure_dsw_edges,
       from_dispersive_problem,
       from_variational_system,
       evolve_with_timestepper

include("special_math.jl")
include("types.jl")
include("models.jl")
include("integrable_dsw.jl")
include("el_fitting.jl")
include("nonconvex_dsw.jl")
include("averaged_lagrangian.jl")
include("phenomena.jl")
include("bridges.jl")

end # module DispersiveHydrodynamics
