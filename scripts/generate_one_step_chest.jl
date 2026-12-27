# Section 6: the maps of the chest in one step, from the photon counts of a dual-source scan.
#
#   julia --startup-file=no -t 13 --project=. scripts/generate_one_step_chest.jl
#
# The phantom and the number of photons are the same as for Section 5 (chest_scan.jl). Here, the second reading starts half an
# angle step later, so no ray is measured twice. The result is written to data/one_step_chest.jl, which the notebook reads.

include(joinpath(@__DIR__, "chest_scan.jl"))
include(joinpath(@__DIR__, "one_step.jl"))

const BETA = parse(Float64, get(ARGS, 1, "1000"))
const N_ROUND = parse(Int, get(ARGS, 2, "24"))
const HALF_SIZE = length(ARGS) >=
    3 # a quick test: voxels twice as large, half of the angles, and no file
const SHIFT = 0.5
const LIST = ((2, 3, 4), (3, 4, 5), (1, 2, 3)) # as in Section 5

const COUNTS = scan(; shift = SHIFT)
const IM = kvp_images(COUNTS; shift = SHIFT)

# --- the materials: air, fat, soft tissue, contrast (soft tissue with 40 mg/mL of iodine), calcium --------------------
const MUSCLE = MU[findfirst(==("ncat_muscle"), NAMES)]
const FAT = MU[findfirst(==("ncat_adipose"), NAMES)]
const CORNER = [zero(MUSCLE), FAT, MUSCLE, MUSCLE .+ 0.04 .* MU_I, MU_CA]
const BIN = 8 # steps of 4 keV
const STEPS = [i:min(i + BIN - 1, size(S, 2)) for i in 1:BIN:size(S, 2)]
const S_STEP = [[sum(S[k, r]) for r in STEPS] for k in 1:2]
const M = [
    sum((S[1, r] .+ S[2, r] .+ 1.0e-9) .* CORNER[m][r]) / sum(S[1, r] .+ S[2, r] .+ 1.0e-9)
    for r in STEPS, m in 1:5
]

# --- the start: the ordered list on the two kVp images -----------------------------------------------------------------
# The CT number of each material behind 20 cm of soft tissue, where most rays of a chest pass.
function corners()
    behind = [S[k, :] .* exp.(-20.0 .* MUSCLE) for k in 1:2]
    value(c, k) = 1000.0 * (sum(behind[k] .* c) / sum(behind[k] .* MU_W) - 1.0)
    return [value(c, k) for c in CORNER, k in 1:2]
end
const V = corners()

function first_triplet(x, y)
    for (a, p, q) in LIST
        A = [V[p, 1] - V[a, 1] V[q, 1] - V[a, 1]; V[p, 2] - V[a, 2] V[q, 2] - V[a, 2]]
        u, w = A \ [x - V[a, 1], y - V[a, 2]]
        (u >= 0.0 && w >= 0.0 && u + w <= 1.0) && return ntuple(
            m -> m == a ? 1.0 - u - w : m == p ? u : m == q ? w : 0.0,
            5,
        )
    end
    H = [V[m, 1] * V[o, 1] + V[m, 2] * V[o, 2] for m in 1:5, o in 1:5]
    return lowest(H, [V[m, 1] * x + V[m, 2] * y for m in 1:5], LIST)
end

middle(a, i, j) = sort(vec(a[
    max(i - 1, 1):min(i + 1, end),
    max(j - 1, 1):min(j + 1, end),
]))[(end + 1) ÷ 2]
function start_maps(im)
    n_x, n_y = size(im[1])
    F = zeros(5, n_x, n_y)
    @threads for j in 2:(n_y - 1)
        for i in 2:(n_x - 1)
            F[:, i, j] .= first_triplet(im[1][i, j], im[2][i, j])
        end
    end
    F[1, [1, n_x], :] .= 1.0
    F[1, :, [1, n_y]] .= 1.0
    out = zeros(5, n_x, n_y)
    @threads for j in 1:n_y
        for i in 1:n_x
            for m in 1:5
                out[m, i, j] = middle(view(F, m, :, :), i, j)
            end
            # A voxel whose five medians are all zero keeps its own fractions.
            total = sum(out[m, i, j] for m in 1:5)
            out[:, i, j] .= total > 0.0 ? out[:, i, j] ./ total : F[:, i, j]
        end
    end
    return reshape(out, 5, :)
end

# Neighbors: 1 inside a region, and a small weight where one of the CT images has an edge.
function weights(im, flat)
    n_x, n_y = size(im[1])
    mean(v) = sum(v) / length(v)
    soft = [
        [
            mean(a[max(i - 1, 1):min(i + 1, n_x), max(j - 1, 1):min(j + 1, n_y)])
            for i in 1:n_x, j in 1:n_y
        ]
        for a in im
    ]
    sd = [sqrt(mean(abs2.(a[flat] .- mean(a[flat])))) for a in im]
    W = zeros(n_x, n_y, 2)
    for j in 1:n_y, i in 1:n_x, h in 1:2
        i2, j2 = i + (h == 1), j + (h == 2)
        (i2 > n_x || j2 > n_y) && continue
        W[i, j, h] = all(abs(soft[k][i, j] - soft[k][i2, j2]) < 1.5 * sd[k] for k in 1:2) ?
            1.0 :
            0.002
    end
    return W
end

inside(l, m) = [
    I
    for I in findall(==(l), label)
    if all(label[I + CartesianIndex(a, b)] == l for a in -m:m, b in -m:m)
]
const FLAT = inside(findfirst(==("ncat_heart"), NAMES), 2)

half(a) = [
    sum(a[(2i - 1):(2i), (2j - 1):(2j)]) / 4
    for i in 1:(size(a, 1) ÷ 2), j in 1:(size(a, 2) ÷ 2)
]
const Y0 = permutedims(COUNTS, (2, 1, 3)) # cell, angle, reading
start = start_maps(IM)
W = weights(IM, FLAT)
if HALF_SIZE
    const G = Grid(GRID.nx ÷ 2, GRID.ny ÷ 2, 2 * GRID.h)
    const SC = Scan(SCAN.n_v ÷ 2, SCAN.n_c, SCAN.R, SCAN.half, 1, 0.5 * SHIFT)
    const Y = Y0[:, 1:2:end, :]
    start = reduce(vcat, [vec(half(reshape(start[m, :], GRID.nx, GRID.ny)))' for m in 1:5])
    W = min.(cat(half(W[:, :, 1]), half(W[:, :, 2]); dims = 3), 1.0)
    W[end, :, 1] .= 0.0
    W[:, end, 2] .= 0.0
else
    const G = Grid(GRID.nx, GRID.ny, GRID.h)
    const SC = Scan(SCAN.n_v, SCAN.n_c, SCAN.R, SCAN.half, 1, SHIFT)
    const Y = Y0
end
println("phantom voxel ", H, " cm; image voxel ", G.h, " cm; V ", round.(V))
t1 = @elapsed (A = all_lengths(SC, G))
t2 = @elapsed (
    (maps, costs) = one_step(
        start,
        A,
        Y,
        S_STEP,
        M,
        W,
        LIST,
        BETA,
        SC,
        G;
        n_round = N_ROUND,
        n_part = 12,
        keep = [N_ROUND],
    )
)
println(
    "lengths ",
    round(t1; digits = 1),
    " s, ",
    N_ROUND,
    " rounds ",
    round(t2; digits = 1),
    " s",
)
println("cost above the last round: ", round.(costs .- costs[end])[1:4:end])

function report(name, F)
    f = reshape(F, 5, G.nx, G.ny)
    big(I) = HALF_SIZE ? CartesianIndex((I[1] + 1) ÷ 2, (I[2] + 1) ÷ 2) : I
    x(I) = hypot(
        (I[1] - 0.5 - GRID.nx / 2) * GRID.h - AORTA.x,
        (I[2] - 0.5 - GRID.ny / 2) * GRID.h - AORTA.y,
    )
    for (tissue, r) in (
            ("aorta", [I for I in inside(BLOOD, 2) if x(I) < AORTA_R]),
            ("plaque", inside(10, 2)),
            ("heart", FLAT),
            ("adipose", inside(findfirst(==("ncat_adipose"), NAMES), 2)),
        )
        v = f[:, unique(big.(r))]
        a = sum(v; dims = 2) ./ size(v, 2)
        sd = sqrt.(sum(abs2, v .- a; dims = 2) ./ size(v, 2))
        println(
            rpad(name, 7),
            rpad(tissue, 9),
            join([
                " $n $(round(a[m]; digits = 3))±$(round(sd[m]; digits = 3))"
                for (m, n) in ((2, "fat"), (3, "soft"), (4, "contrast"), (5, "calcium"))
            ]),
        )
    end
    return nothing
end
report("start", maps[1])
report("last", maps[end])

function encode_maps(F)
    io = IOBuffer()
    for v in vec(permutedims(F[2:5, :]))
        q = clamp(round(Int, 4095.0 * v), 0, 4095)
        print(io, ABC[(q >> 6) + 1], ABC[(q & 63) + 1])
    end
    return String(take!(io))
end
if HALF_SIZE
    open(io -> write(io, Float32.(reduce(vcat, maps))), ENV["TEST_FILE"], "w")
else
    file = get(ENV, "ONE_STEP_FILE", joinpath(ROOT, "data", "one_step_chest.jl"))
    open(file, "w") do io
        println(
            io,
            "(beta = ",
            BETA,
            ", rounds = ",
            N_ROUND,
            ", costs = ",
            round.(costs; digits = 1),
            ",",
        )
        println(io, "start = ", repr(encode_maps(maps[1])), ",")
        println(io, "maps = ", repr(encode_maps(maps[end])), ")")
    end
    println(file, " ", round(filesize(file) / 1024), " KB")
end
