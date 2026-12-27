# Section 6: the maps of the disk in one step, from the photon counts of a dual-source scan.
#
#   julia --startup-file=no -t 8 --project=. scripts/generate_one_step.jl
#
# The patient, the scan, the start, and the list are the functions of the notebook, so nothing is defined twice. The result is
# written to data/one_step.jl, which the notebook reads.

include(joinpath(@__DIR__, "one_step.jl"))
include(joinpath(@__DIR__, "notebook_cells.jl"))

foreach(
    take,
    [
        :SEC3B_DATA,
        :decode_mat18,
        :mix_tables,
        :mix_corners,
        :two_images,
        :list_maps,
        :LIST,
        :image_noise,
        :neighbor_weights,
        :cell_counts,
        :noise_source,
        :true_maps,
    ],
)

# --- the scan: 1.5 million photons per ray and reading, and no ray is measured twice ----------------------------------
const d = SEC3B_DATA
const S0 = decode_mat18(d.dect_S)
const MU = mix_tables(d)
const SCAN = Scan(FAN.n_v, FAN.n_c, FAN.R, FAN.half, 3, 0.5)

function measured()
    # The same random numbers in the same order as in `two_images`.
    gauss = noise_source(20261226 + 3)
    Y = zeros(FAN.n_c, FAN.n_v, 2)
    for k in 1:2, i in 1:FAN.n_v, c in 1:FAN.n_c
        lam = cell_counts(S0[k:k, :], MU, i + 0.5 * (k - 1), c, 3)[1]
        Y[c, i, k] = lam + sqrt(lam) * gauss()
    end
    return Y
end
const Y = measured()

# Steps of 2 keV: the photons of a step, and the attenuation averaged over them.
const BIN = 4
const STEPS = [i:min(i + BIN - 1, size(S0, 2)) for i in 1:BIN:size(S0, 2)]
const S = [[sum(S0[k, r]) for r in STEPS] for k in 1:2]
const M = [
    sum((S0[1, r] .+ S0[2, r] .+ 1.0e-9) .* MU[m][r]) / sum(S0[1, r] .+ S0[2, r] .+ 1.0e-9)
    for r in STEPS, m in 1:5
]

# --- the calculation on voxels that are `FINE` times smaller than the voxels of the maps ------------------------------
const FINE = 3
const BETA = 300.0
const N_ROUND = 40
grid(fine) = Grid(fine * N_G, fine * N_G, 12.0 / (fine * N_G))

# The voxel of the maps that contains voxel `i` of the calculation, and the maps on the two grids.
coarse(i, fine) = div(i - 1, fine) + 1
place(v, fine) = (
    coarse(mod(v - 1, fine * N_G) + 1, fine),
    coarse(div(v - 1, fine * N_G) + 1, fine),
)
split_voxels(F, fine) = [F[place(v, fine)..., m] for m in 1:5, v in 1:(fine * N_G)^2]
function display_maps(F, fine = FINE)
    out = zeros(N_G, N_G, 5)
    for v in axes(F, 2), m in 1:5
        out[place(v, fine)..., m] += F[m, v] / fine^2
    end
    return out
end

# The start: the ordered list on the two kVp images (Section 5), after the median of 3 by 3 voxels.
const V = mix_corners(d)
const IM = two_images(d, 3)
function start_maps()
    e = map(k -> argmin(abs.(decode_vec(d.E) .- k)), (70.0, 140.0))
    F = list_maps(IM, V, LIST, Tuple(decode_vec(d.mu_water)[k] for k in e))
    out = copy(F)
    for m in 1:5, j in 2:(N_G - 1), i in 2:(N_G - 1)
        out[i, j, m] = sort(vec(F[(i - 1):(i + 1), (j - 1):(j + 1), m]))[5]
    end
    out .= max.(out, 0.0)
    return out ./ sum(out; dims = 3)
end

# A start without any information: water inside the body.
function water_start()
    F = zeros(N_G, N_G, 5)
    for j in 1:N_G, i in 1:N_G
        F[i, j, hypot(voxel_cm(i), voxel_cm(j)) < 5.075 ? 3 : 1] = 1.0
    end
    return F
end

# Neighbors: 1 inside a region, and the small weight of Section 5 at an edge of the CT images.
function weights(fine)
    E = neighbor_weights(IM, image_noise(IM; linked = false))
    n = fine * N_G
    W = zeros(n, n, 2)
    for j in 1:n, i in 1:n, h in 1:2
        i2, j2 = i + (h == 1), j + (h == 2)
        (i2 > n || j2 > n) && continue
        a, b = coarse(i, fine), coarse(j, fine)
        W[i, j, h] = if (a, b) == (coarse(i2, fine), coarse(j2, fine))
            # inside one voxel of the maps: an edge if the maps have an edge next to it
            min(E[a, b, h], h == 1 ? E[max(a - 1, 1), b, 1] : E[a, max(b - 1, 1), 2])
        else
            E[a, b, h]
        end
    end
    return W
end

const KEEP = [1, 2, 3, 5, 10, 20, N_ROUND]
function solve(F0, Y, A, fine)
    return one_step(
        split_voxels(F0, fine),
        A,
        Y,
        S,
        M,
        weights(fine),
        LIST,
        BETA,
        SCAN,
        grid(fine);
        n_round = N_ROUND,
        n_part = 12,
        keep = KEEP,
    )
end

# The photons of angle `i` that the maps predict.
function predicted(F, A, i, k)
    return [
        sum(
            expected(F, A[i, k], SCAN.n_thin * (c - 1) + q, S[k], M)[1]
            for q in 1:SCAN.n_thin
        ) /
            SCAN.n_thin
        for c in 1:SCAN.n_c
    ]
end

const A = all_lengths(SCAN, grid(FINE))
t = @elapsed ((maps, costs) = solve(start_maps(), Y, A, FINE))
water_maps, water_costs = solve(water_start(), Y, A, FINE)

# Why is the fat a little too low? Two checks with voxels as large as those of the maps. Once with the scan of the round
# patient, and once with a scan of a patient that is made of the same square voxels.
const A1 = all_lengths(SCAN, grid(1))
function voxel_scan()
    F = split_voxels(true_maps(3), 1)
    gauss = noise_source(20261226)
    out = zeros(size(Y))
    for k in 1:2, i in 1:SCAN.n_v
        lam = predicted(F, A1, i, k)
        out[:, i, k] .= lam .+ sqrt.(lam) .* [gauss() for _ in lam]
    end
    return out
end
const LARGE = solve(start_maps(), Y, A1, 1)[1][end]
const SQUARE = solve(start_maps(), voxel_scan(), A1, 1)[1][end]
fat(F, fine) = (
    M_ = display_maps(F, fine);
    r = [
        I
        for I in CartesianIndices((N_G, N_G))
        if hypot(voxel_cm(I[1]), voxel_cm(I[2]) - 3.0) < 1.1
    ];
    sum(M_[I, 2] for I in r) / length(r)
)
const CHECKS = (large_voxels = fat(LARGE, 1), square_patient = fat(SQUARE, 1))
const VIEW = 1 # the angle that the notebook shows

function report(name, F)
    regions = (
        ("calcium", 2.5375, 0.0),
        ("iodine", -2.5375, 0.0),
        ("fatty", 0.0, 3.0),
        ("water", 0.0, -2.8),
    )
    print(rpad(name, 10))
    for (label, x, y) in regions
        r = [
            I
            for I in CartesianIndices((N_G, N_G))
            if hypot(voxel_cm(I[1]) - x, voxel_cm(I[2]) - y) < 1.1
        ]
        print(" | ", label)
        for m in 2:5
            v = F[r, m]
            a = sum(v) / length(v)
            print(
                " ",
                round(a; digits = 3),
                "±",
                round(sqrt(sum(abs2, v .- a) / length(v)); digits = 3),
            )
        end
    end
    println()
    return nothing
end
println(
    "grid ",
    FINE * N_G,
    ", beta ",
    BETA,
    ", ",
    round(t; digits = 1),
    " s; regions list fat, water, contrast, calcium",
)
report("true", true_maps(3))
for (i, r) in enumerate([0; KEEP])
    report("round $r", display_maps(maps[i]))
end
report("water", display_maps(water_maps[end]))
println("fat with large voxels, and with a patient made of square voxels: ", CHECKS)
println(
    "cost above the last round: ",
    round.(costs .- costs[end])[[1, 2, 3, 5, 10, 20, 30, N_ROUND]],
)
println("cost of the water start above it: ", round(water_costs[end] - costs[end]))

# --- the file ---------------------------------------------------------------------------------------------------------
const ABC = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
function encode(M)
    io = IOBuffer()
    for v in M
        q = clamp(round(Int, 4095.0 * v), 0, 4095)
        print(io, ABC[(q >> 6) + 1], ABC[(q & 63) + 1])
    end
    return String(take!(io))
end
open(joinpath(ROOT, "data", "one_step.jl"), "w") do io
    shown(maps) = Tuple(encode(display_maps(F)[:, :, 2:5]) for F in maps)
    photons(maps) = [[round.(Int, predicted(F, A, VIEW, k)) for k in 1:2] for F in maps]
    println(io, "(fine = ", FINE, ", beta = ", BETA, ", rounds = ", Tuple([0; KEEP]), ",")
    println(io, "checks = ", map(x -> round(x; digits = 4), CHECKS), ",")
    println(io, "measured = ", [round.(Int, Y[:, VIEW, k]) for k in 1:2], ",")
    for (name, m, c) in (("list", maps, costs), ("water", water_maps, water_costs))
        println(io, name, " = (maps = ", repr(shown(m)), ",")
        println(io, "photons = ", photons(m), ",")
        println(io, "costs = ", round.(c; digits = 1), "),")
    end
    println(io, ")")
end
println(
    "data/one_step.jl ",
    round(filesize(joinpath(ROOT, "data", "one_step.jl")) / 1024),
    " KB",
)

# --- Did 40 rounds reach the end? Both starts are continued for ten times as many rounds, and the complete cost of Eq. (18) is compared.
const LONG = 400
function continued(F0)
    maps, _ = one_step(
        split_voxels(F0, FINE),
        A,
        Y,
        S,
        M,
        weights(FINE),
        LIST,
        BETA,
        SCAN,
        grid(FINE);
        n_round = LONG,
        n_part = 12,
        keep = [N_ROUND, LONG],
    )
    return map(maps[2:3]) do F
        c = complete_cost(F, A, Y, S, M, weights(FINE), BETA, SCAN, grid(FINE))
        D = display_maps(F)
        inside(x, y) = [
            I
            for I in CartesianIndices((N_G, N_G))
            if hypot(voxel_cm(I[1]) - x, voxel_cm(I[2]) - y) < 1.1
        ]
        mean_sd(m, x, y) = (
            v = D[inside(x, y), m];
            a = sum(v) / length(v);
            (round(a; digits = 4), round(sqrt(sum(abs2, v .- a) / length(v)); digits = 4))
        )
        (;
            counts = c.counts,
            neighbors = c.neighbors,
            calcium = mean_sd(5, 2.5375, 0.0),
            contrast = mean_sd(4, -2.5375, 0.0),
            fat = mean_sd(2, 0.0, 3.0),
        )
    end
end
long = (list = continued(start_maps()), water = continued(water_start()))
low = minimum(r.counts + r.neighbors for runs in long for r in runs)
open(joinpath(ROOT, "data", "one_step_long.jl"), "w") do io
    println(
        io,
        "# Written by scripts/generate_one_step.jl. `cost`: Eq. (18), compared with the lowest one.",
    )
    println(io, "(rounds = ", (N_ROUND, LONG), ",")
    for (name, runs) in pairs(long)
        rows = map(
            r -> (; cost = round(
                r.counts + r.neighbors - low;
                digits = 1,
            ), r.calcium, r.contrast, r.fat),
            runs,
        )
        println(io, name, " = ", Tuple(rows), ",")
        println(name, " ", rows)
    end
    println(io, ")")
end
