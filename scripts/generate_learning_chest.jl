# Section 7: a small neural network for the chest that never saw a chest, in the spirit of Gong et al. (2020).
#
#   julia --startup-file=no -t 12 --project=. scripts/generate_learning_chest.jl
#
# The network learns from drawings of random ellipses with known materials. Their CT numbers come from Eq. (11), and their
# noise comes from a simulated scan of plain soft tissue. It is then used on the two kVp images of the chest of Section 5. The
# result is written to data/learning_chest.jl, which the notebook reads.

include(joinpath(@__DIR__, "chest_scan.jl"))
include(joinpath(@__DIR__, "small_network.jl"))
using Random: Xoshiro
BLAS.set_num_threads(4)

const TISSUE(name) = findfirst(==(name), NAMES)
const MUSCLE = MU[TISSUE("ncat_muscle")]
# air, fat, soft tissue, contrast (soft tissue with 40 mg/mL of iodine), and calcium, as in Section 6
const CURVES = [
    zero(MUSCLE),
    MU[TISSUE("ncat_adipose")],
    MUSCLE,
    MUSCLE .+ 0.04 .* MU_I,
    MU_CA,
]

# The CT numbers of the five materials in the two kVp images, behind `cm` centimeters of soft tissue.
function corners(cm)
    behind = [S[k, :] .* exp.(-cm .* MUSCLE) for k in 1:2]
    value(m, k) = 1000.0 * (sum(behind[k] .* CURVES[m]) / sum(behind[k] .* MU_W) - 1.0)
    return [value(m, k) for m in 1:5, k in 1:2]
end

# The images of the chest, and then the noise of the same scanner behind a body of plain soft tissue.
const CHEST_IMAGES = kvp_images(scan())
for j in 1:NY, i in 1:NX
    LABEL[i, j] = hypot(at(i, NX) / 16.0, at(j, NY) / 10.5) < 1.0 ?
        TISSUE("ncat_muscle") :
        0
end
const NOISE = map(kvp_images(scan())) do im
    part = im[120:393, 90:250] # inside the body
    part .- sum(part) / length(part)
end

# --- the drawings ----------------------------------------------------------------------------------------------------------
const N = 96 # voxels along each side of a drawing
const N_DRAWING = 150
const REACH = 3 # the network sees 7 by 7 voxels

function random_material(rng)
    u = rand(rng)
    return (
        (0.0, u, 1.0 - u, 0.0, 0.0),                   # soft tissue with fat
        (0.0, 1.0, 0.0, 0.0, 0.0),                     # fat
        (0.0, 0.0, 1.0 - 0.5 * u, 0.5 * u, 0.0),       # soft tissue with contrast
        (0.0, 0.0, 1.0 - 0.25 * u, 0.0, 0.25 * u),     # bone
        (0.0, 0.0, 1.0 - 0.1 * u, 0.0, 0.1 * u),       # plaque
        (0.6 + 0.3 * u, 0.0, 0.4 - 0.3 * u, 0.0, 0.0), # lung
    )[rand(rng, 1:6)]
end

function drawing(rng)
    F = zeros(N, N, 5)
    F[:, :, 3] .= 1.0
    for _ in 1:14
        f = random_material(rng)
        a, b = 2.0 + 14.0 * rand(rng)^1.5, 2.0 + 14.0 * rand(rng)^1.5
        s, c = sincos(pi * rand(rng))
        x0, y0 = N * rand(rng), N * rand(rng)
        for j in 1:N, i in 1:N
            x, y = i - x0, j - y0
            hypot((x * c + y * s) / a, (y * c - x * s) / b) < 1.0 && (F[i, j, :] .= f)
        end
    end
    v, amount = corners(12.0 + 16.0 * rand(rng)), 0.7 + 0.8 * rand(rng)
    images = map(1:2) do k
        clean = [sum(F[i, j, m] * v[m, k] for m in 1:5) for i in 1:N, j in 1:N]
        near(i, j) = clean[clamp(i, 1, N), clamp(j, 1, N)]
        w = (0.2, 0.6, 0.2) # a CT image is a little less sharp than a drawing
        soft = [
            sum(w[p + 2] * w[q + 2] * near(i + p, j + q) for p in -1:1, q in -1:1)
            for i in 1:N, j in 1:N
        ]
        i0, j0 = rand(rng, 0:(size(NOISE[k], 1) - N)), rand(rng, 0:(size(NOISE[k], 2) - N))
        soft .+ amount .* NOISE[k][(i0 + 1):(i0 + N), (j0 + 1):(j0 + N)]
    end
    return images, F
end

const X, T = let
    xs, ts = [Vector{Matrix{Float32}}(undef, N_DRAWING) for _ in 1:2]
    @threads for n in 1:N_DRAWING
        rng = Xoshiro(n)
        images, F = drawing(rng)
        use = [i + N * (j - 1) for j in 5:(N - 4) for i in 5:(N - 4) if rand(rng) < 0.4]
        xs[n], ts[n] = squares(images, REACH)[:, use], wanted(F)[:, use]
    end
    reduce(hcat, xs), reduce(hcat, ts)
end
const RNG = Xoshiro(1)
const NET = Network((size(X, 1), 48, 48, length(PARTS)), RNG)
t = @elapsed train!(NET, X, T; n_round = 12, n_batch = 256, rate = 2.0f-3, rng = RNG)
println(n_numbers(NET), " numbers, ", size(X, 2), " examples, ", round(t; digits = 1), " s")

const F = image_maps(NET, CHEST_IMAGES, REACH)
inside(l) = [
    I
    for I in findall(==(l), label)
    if all(label[I + CartesianIndex(a, b)] == l for a in -2:2, b in -2:2)
]
for (name, l) in (
        ("heart", 8),
        ("adipose", 6),
        ("lung", 3),
        ("muscle", 2),
        ("blood", 7),
        ("plaque", 10),
    )
    print(rpad(name, 9))
    for m in 1:5
        v = F[inside(l), m]
        a = sum(v) / length(v)
        print(
            "  ",
            round(a; digits = 3),
            "±",
            round(sqrt(sum(abs2, v .- a) / length(v)); digits = 3),
        )
    end
    println()
end

function pack(F)
    io = IOBuffer()
    for v in F[:, :, 2:5]
        q = clamp(round(Int, 4095.0 * v), 0, 4095)
        print(io, ABC[(q >> 6) + 1], ABC[(q & 63) + 1])
    end
    return String(take!(io))
end
examples = [drawing(Xoshiro(n))[2] for n in 1:3]
open(joinpath(ROOT, "data", "learning_chest.jl"), "w") do io
    println(
        io,
        "(numbers = ",
        n_numbers(NET),
        ", drawings = ",
        N_DRAWING,
        ", side = ",
        N,
        ", examples = ",
        size(X, 2),
        ",",
    )
    println(io, "corners = ", round.(corners(20.0); digits = 2), ",")
    println(io, "samples = ", repr(Tuple(pack(e) for e in examples)), ",")
    println(io, "maps = ", repr(pack(F)), ")")
end
println(
    "data/learning_chest.jl ",
    round(Int, filesize(joinpath(ROOT, "data", "learning_chest.jl")) / 1024),
    " KB",
)
