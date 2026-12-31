<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## v0.1.0

The first release of DispersiveHydrodynamics.jl connects the prediction of a dispersive wave train with a direct measurement of its edges. The library solves integrable step problems, fits the edges of nonintegrable bores by the method of El (2005) and reports where ordering, convexity or monotonicity fails.

The water-wave calculations cover classical and modified shallow-water bores, interfacial tension in a two-layer fluid and the change of dispersion near the critical Bond number. The travelling-front calculation tests the mean flux and the energy of the periodic end state. The averaged-action formulation of Whitham (1967) gives modulation speeds and gravity-capillary stability diagnostics with explicit resonance flags.

The release also includes solitary-wave transmission and trapping, adiabatic shoaling, piston problems and periodic Fourier evolution. Optional Julia extensions connect to `DispersiveWaterWaves`, `VariationalWaves` and `WaveTimeSteppers`.

The [guide](docs/src/index.md), [five executable tutorials](docs/examples), [mathematical manual](docs/manual/manual.typ) and [bibliography](docs/refs.bib) share the examples and their conventions. The [validation record](VALIDATION.md) gives reference values, corrections to published expressions and the limits of the numerical comparisons.
