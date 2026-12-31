# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module DispersiveHydrodynamicsDispersiveWaterWavesExt

import DispersiveHydrodynamics as DH
import DispersiveWaterWaves as DWW

function DH.from_dispersive_problem(prob::DWW.AbstractDispersiveProblem)
    prob isa Union{DWW.OneWay,DWW.SerreGreenNaghdi} ||
        throw(ArgumentError("Unsupported dispersive equation $(typeof(prob))"))
    all(iszero,prob.damping) && all(iszero,prob.noise) ||
        throw(ArgumentError("The hydrodynamic models require zero damping and noise"))
    h, g, B = prob.domain.depth, prob.domain.gravity, prob.τ
    T = typeof(B)
    if prob isa DWW.SerreGreenNaghdi
        prob.name === :SerreGreenNaghdi ||
            throw(ArgumentError("Unsupported two-way equation $(prob.name)"))
        iszero(B) || throw(ArgumentError("SerreGreenNaghdiModel has no surface-tension parameter"))
        return DH.SerreGreenNaghdiModel(gravity = g, beta = prob.β/2)
    end
    prob.nonlinearity === :quadratic ||
        throw(ArgumentError("Select the quadratic flux for a one-way conversion"))
    c = sqrt(g*h)
    alpha = 3c/(2h)
    d = (1-3B)*h^2/6
    if prob.name === :KortewegDeVries
        iszero(d) && throw(ArgumentError("The critical Bond number gives dispersionless KdV"))
        return DH.KdVModel(nonlinearity = alpha, dispersion = c*d, linear_speed = c)
    elseif prob.name === :BenjaminBonaMahony
        return DH.BBMModel(nonlinearity = alpha, dispersion = d, linear_speed = c)
    elseif prob.name === :Kawahara
        fifth = c*h^4*(T(19)/360 - B/12 - B^2/8)
        return DH.KawaharaModel(nonlinearity = alpha, third_order = c*d, fifth_order = fifth)
    elseif prob.name === :Whitham
        return DH.WhithamModel(nonlinearity = alpha, frame_speed = zero(T), bond = B,
                               gravity = g, depth = h)
    end
    throw(ArgumentError("Unsupported one-way equation $(prob.name)"))
end

end
