# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Emit canonical model-catalogue coverage identifiers verified by WaterWaveDocs.
using DispersiveHydrodynamics

const MODEL_CASES = [
    "dh-scalar-dispersion",
    "dh-kdv-riemann",
    "dh-nls-riemann",
    "dh-edge-fitting",
    "dh-bidirectional-fitting",
    "dh-radiating-fronts",
    "dh-nonconvex-kinks",
    "dh-averaged-action",
    "dh-gravity-capillary-stability",
    "dh-modulation-breakdown",
    "dh-soliton-transmission",
]

foreach(println, MODEL_CASES)
