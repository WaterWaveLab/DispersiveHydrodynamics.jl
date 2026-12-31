<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Which equations describe the observation?

Choose a background and decide whether the measurement follows a crest, an edge of an expanding train or a perturbation of a periodic wave.

The same wavenumber can enter different tests. Group speed transports a small packet, phase speed can match a radiating front and frequency curvature helps determine stability. See [method-selection](@manual:method-selection) and the [dispersion guide](models-dispersion.md).

## From uniform states to a wave train

The exact modulation examples fix the normalization for the edge calculations. See [models-integrable](@manual:models-integrable).

[dh-scalar-dispersion](@model)

[dh-kdv-riemann](@model)

[dh-nls-riemann](@model)

## Predicting edges

A scalar step has one family. With a depth and a current, identify the family and any intermediate state before fitting an edge. See [el-fitting](@manual:el-fitting).

[dh-edge-fitting](@model)

[dh-bidirectional-fitting](@model)

## Changes of curvature

A change in dispersion can produce radiation. A change in the curvature of the flux can join several waves into one solution. Compare [nonconvex-dsw](@manual:nonconvex-dsw) with [sec-gardner-bo](@manual:sec-gardner-bo).

[dh-radiating-fronts](@model)

[dh-nonconvex-kinks](@model)

## Periodic carriers

Start with a stationary periodic solution. Test the modulation speeds and identify resonances before interpreting the sign of a stability coefficient. See [averaged-lagrangian](@manual:averaged-lagrangian).

[dh-averaged-action](@model)

[dh-gravity-capillary-stability](@model)

[dh-modulation-breakdown](@model)

## A pulse on a changing background

The incoming and outgoing states follow the path of the pulse. See [sec-soliton-interaction](@manual:sec-soliton-interaction) and the [transmission example](tutorial-soliton-dsw-tunneling.md).

[dh-soliton-transmission](@model)
