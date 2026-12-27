# The photon counts of the chest and its solved path lengths, on a coarse grid for the pictures of the five routes (Section 2).
#
#   julia --startup-file=no -t 8 --project=. scripts/generate_routes.jl
#
# The phantom, the scan, and the solution of a ray are in chest_scan.jl. The result is written to data/routes.jl.

include(joinpath(@__DIR__, "chest_scan.jl"))

const EVERY = (v = 8, c = 6) # every 8th angle and every 6th detector cell
const VIEWS = 1:(EVERY.v):(SCAN.n_v)
const CELLS = 3:(EVERY.c):(SCAN.n_c)

counts = zeros(length(VIEWS), length(CELLS), 2)
lengths = zeros(length(VIEWS), length(CELLS), 2)
@threads for b in eachindex(CELLS)
    A = zeros(10)
    for a in eachindex(VIEWS)
        v, c = VIEWS[a], CELLS[b]
        paths!(A, v, c)
        for k in 1:2
            l = left(A, k)
            counts[a, b, k] = max(l + sqrt(l) * gauss((v, c, k)), 1.0)
        end
        lengths[a, b, :] .= solve_ray(counts[a, b, 1], counts[a, b, 2])
    end
end

# Three letters per number, as in the decoder decode_mat18 of the notebook.
function encode18(M)
    vmin, vmax = extrema(M)
    io = IOBuffer()
    for v in M
        q = round(Int, 262143.0 * (v - vmin) / (vmax - vmin))
        print(io, ABC[(q >> 12) + 1], ABC[((q >> 6) & 63) + 1], ABC[(q & 63) + 1])
    end
    return (nx = size(M, 1), ny = size(M, 2), vmin, vmax, s = String(take!(io)))
end

open(joinpath(ROOT, "data", "routes.jl"), "w") do io
    println(io, "(counts = ", map(k -> encode18(log10.(counts[:, :, k])), (1, 2)), ",")
    println(io, "lengths = ", map(k -> encode18(lengths[:, :, k]), (1, 2)), ")")
end
println("log10 counts ", extrema(log10.(counts)))
println(
    "water ",
    extrema(lengths[:, :, 1]),
    " cm, iodine ",
    extrema(lengths[:, :, 2]),
    " cm",
)
