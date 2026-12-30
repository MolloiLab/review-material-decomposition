# How well can a set of basis materials describe the attenuation of real tissue?
#
#   julia --startup-file=no --project=. scripts/generate_basis_sets.jl
#
# Muscle and blood have the elemental compositions and densities that NIST lists from ICRU Report 44
# (https://doi.org/10.18434/T4D01F, Table 2). The attenuation of each element comes from NIST XCOM (https://doi.org/10.18434/T48G6X), through BasisSimulator.jl. Each tissue is replaced by a mixture of
# the basis materials with the most similar attenuation curve from 40 to 140 keV. The volume fractions are not negative and
# add up to 1. The third entry of each tissue is the error after the tissue is given the density of muscle. The error is the largest difference of the two curves in this range, in HU. Collagen represents
# the protein of the tissue, and calcium is hydroxyapatite (Paternò et al., 2020). In soft tissue, the small calcium fraction of the fit stands
# for elements that water, lipid, and collagen do not contain, such as phosphorus, sulfur, and potassium. The result is written to data/basis_sets.jl.

import BasisSimulator as BS
using LinearAlgebra: norm

const MATERIALS = BS.XA.Materials
const ENERGIES = 40.0:1.0:140.0
curve(name) = [BS.compute_μ_at_energy(MATERIALS[name], e) for e in ENERGIES]
const WATER = curve(:water)
density(name) = MATERIALS[name].density

# Least squares with fractions that are not negative and add up to 1. Every subset of the materials is tried.
function mixture(A, y)
    n = size(A, 2)
    best, error = zeros(n), Inf
    for s in 1:(2^n - 1)
        used = [m for m in 1:n if isodd(s >> (m - 1))]
        B, k = A[:, used], length(used)
        f = ([2B'B ones(k); ones(1, k) 0.0] \ [2B'y; 1.0])[1:k]
        all(>=(-1.0e-9), f) || continue
        r = norm(B * f - y)
        if r < error
            best, error = zeros(n), r
            best[used] = f
        end
    end
    return best
end

const SETS = (
    soft = (:basis_lipid, :muscle, :hydroxyapatite),
    collagen = (:basis_lipid, :water, :basis_collagen, :hydroxyapatite),
)
const TISSUES = (:muscle, :blood)

result = map(SETS) do set
    A = reduce(hcat, [curve(m) ./ WATER for m in set])
    map(TISSUES) do tissue
        y = curve(tissue) ./ WATER
        f = mixture(A, y)
        same = y * (density(:muscle) / density(tissue))
        (
            fractions = Tuple(round.(f; digits = 4)),
            error = round(1000 * maximum(abs, A * f - y); digits = 1),
            error_same_density = round(
                1000 * maximum(abs, A * mixture(A, same) - same);
                digits = 1,
            ),
        )
    end
end

open(joinpath(@__DIR__, "..", "data", "basis_sets.jl"), "w") do io
    println(io, "(tissues = ", TISSUES, ",")
    for name in keys(SETS)
        println(io, name, " = ", result[name], ",")
    end
    println(io, ")")
end
for name in keys(SETS), (t, r) in zip(TISSUES, result[name])
    println(rpad(name, 9), rpad(t, 11), r.fractions, "  ", r.error, " HU")
end
