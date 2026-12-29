# Section 9: five methods, one patient, and six scans.
#
#   julia --startup-file=no -t 12 --project=. scripts/generate_comparison.jl
#
# Every method is prepared for the first scan. Then one thing changes at a time: fewer photons, a harder beam that nobody knows
# about, a patient who moved between the readings, more material than expected, and a new scanner setting that is known. Four
# more scans are only reported as numbers: readings from different rays, scattered photons, photons that the detector misses, and
# a patient who moves during the scan. The methods are those of Sections 4 to 8. The result
# is written to data/comparison.jl, which the notebook reads. With one or more numbers as arguments, every scan is repeated with other
# noise for each number, and only the averages and the ranges of the results are written, to data/comparison_repeats.jl.

include(joinpath(@__DIR__, "one_step.jl"))
include(joinpath(@__DIR__, "small_network.jl"))
include(joinpath(@__DIR__, "notebook_cells.jl"))
import BasisSimulator as BS
using Random: Xoshiro
using LinearAlgebra: BLAS
BLAS.set_num_threads(1) # the loops below are already threaded

foreach(
    take,
    [
        :SEC3B_DATA,
        :decode_mat18,
        :mix_tables,
        :mix_corners,
        :kev_corners,
        :list_maps,
        :list_smooth,
        :LIST,
        :neighbor_weights,
        :image_noise,
        :noise_source,
        :fan_image,
        :lever_maps,
        :RODS,
        :FAN,
        :voxel_cm,
        :ray_chord,
        :true_maps,
        :spread,
    ],
)
const d = SEC3B_DATA
const S0 = decode_mat18(d.dect_S)
const MU = mix_tables(d)
const SENT = vec(sum(S0; dims = 2))
const E = decode_vec(d.E)
include(joinpath(@__DIR__, "random_patients.jl"))

# --- the scans ----------------------------------------------------------------------------------------------------------------
# `photons`: part of the usual number of photons. `shift`: angle steps between the two readings. `filter`: centimeters of
# aluminum that nobody knows about. `move`: how far the patient moved to the right between the readings (cm).
const USUAL = (
    photons = 1.0,
    shift = 0.0,
    filter = 0.0,
    move = 0.0,
    rods = RODS,
    beam = S0,
    scatter = 0.0, # scattered photons, as a share of the photons behind the middle of the patient
    loss = 0.0, # share of the photons that the detector misses when nothing is in the beam
    drift = 0.0, # cm that the patient moves during one turn of the scanner
)
const DENSE = (
    merge(RODS[1], (f = (0.0, 0.0, 0.8, 0.0, 0.2),)),
    merge(RODS[2], (f = (0.0, 0.0, 0.25, 0.75, 0.0),)),
    RODS[3],
)
# 140 kVp without the tin filter (the four energy bins of Section 4.4 together), with as many photons as before.
const NO_TIN = let s = vec(sum(decode_mat18(d.pcct_S); dims = 1))
    [S0[1:1, :]; (s .* SENT[2] / sum(s))']
end
const SCANS = (
    usual = USUAL,
    few_photons = merge(USUAL, (photons = 0.05,)),
    harder_beam = merge(USUAL, (filter = 0.1,)),
    moved = merge(USUAL, (move = 0.1,)),
    more_material = merge(USUAL, (rods = DENSE,)),
    new_setting = merge(USUAL, (beam = NO_TIN,)),
    different_rays = merge(USUAL, (shift = 0.5,)),
    scatter = merge(USUAL, (scatter = 0.05,)),
    count_loss = merge(USUAL, (loss = 0.05,)),
    drift = merge(USUAL, (drift = 0.1,)),
)
const ALUMINUM = [BS.compute_μ_at_energy(BS.XA.Elements.Aluminum, e) for e in E]

# The photons of reading `k`, without noise: Eq. (3), averaged over three thin rays per detector cell.
function counts(scan, k, i, c)
    # A scanner measures how many photons it sends, so a harder beam has the same number of photons.
    s = scan.beam[k, :] .* exp.(-scan.filter .* ALUMINUM)
    s .*= scan.photons * SENT[k] / sum(s)
    (; n_v, n_c, R, half) = FAN
    th = 2.0 * pi * (i - 1.0 + scan.shift * (k - 1)) / n_v + 0.5 * pi
    total, x0 = 0.0, scan.move * (k - 1) + scan.drift * (i - 1) / n_v
    for q in -1:1
        g = -half + 2.0 * half / n_c * (c - 0.5 + q / 3.0)
        ray = (-R * sin(th), R * cos(th), sin(g + th), -cos(g + th))
        t0, t1 = ray_chord(ray..., x0, 0.0, 5.075)
        cm = [0.0, 0.0, t1 - t0, 0.0, 0.0]
        for r in scan.rods
            u0, u1 = ray_chord(ray..., r.x + x0, r.y, 1.5)
            cm[3] -= u1 - u0
            cm .+= (u1 - u0) .* r.f
        end
        total += sum(s .* exp.(-sum(cm[m] .* MU[m] for m in 2:5))) / 3.0
    end
    return total
end
function measure(scan, seed)
    gauss = noise_source(seed)
    Y = zeros(FAN.n_c, FAN.n_v, 2)
    # The scatter is the same in every cell, and the methods do not know about it. A detector that needs time for each photon
    # misses more of them where many arrive. The scanner corrects this loss for the open beam only.
    middle = [counts(scan, k, 1, div(FAN.n_c + 1, 2)) for k in 1:2]
    open_beam = scan.photons .* SENT
    for k in 1:2, i in 1:FAN.n_v, c in 1:FAN.n_c
        l = counts(scan, k, i, c) + scan.scatter * middle[k]
        l *= (1.0 - scan.loss)^(l / open_beam[k] - 1.0)
        Y[c, i, k] = max(l + sqrt(l) * gauss(), 1.0)
    end
    return Y
end

# --- the five methods. They know the photons sent, the angles of both readings, and the beam of the setting, but not the extra
# aluminum, the movement, or the rods ------------------------------------------------------------------------------------------
const U, MU_K = kev_corners(d)
# What the methods prepare for a beam: the CT numbers of the five materials, the centimeters of water behind a reading, and the
# steps of 2 keV for Eq. (3).
function prepare(beam)
    behind = [beam[k, :] .* exp.(-10.0 .* MU[3]) for k in 1:2]
    V = [
        Tuple(1000.0 * (sum(b .* MU[m]) / sum(b .* MU[3]) - 1.0) for b in behind)
        for m in 1:5
    ]
    water = [
        [-log(sum(beam[k, :] .* exp.(-0.05 * w .* MU[3])) / SENT[k]) for w in 0:300]
        for k in 1:2
    ]
    n = vec(sum(beam; dims = 1)) .+ 1.0e-9
    return (;
        beam,
        V,
        water,
        S = [[sum(beam[k, r]) for r in STEPS] for k in 1:2],
        M = [sum(n[r] .* MU[m][r]) / sum(n[r]) for r in STEPS, m in 1:5],
    )
end
const READY = Dict(b => prepare(b) for b in (S0, NO_TIN))
function cm_of_water(water, p)
    j = clamp(searchsortedlast(water, p), 1, 300)
    return 0.05 * (j - 1 + (p - water[j]) / (water[j + 1] - water[j]))
end
const E70 = map(k -> argmin(abs.(E .- k)), (70.0, 140.0))
rebuild(P, shift) = fan_image(P, FAN.n_v, FAN.R, FAN.half, N_G, 6.0, shift)

# Section 4: every ray is solved for water and iodine. Both readings are used as if they had followed the same ray.
const IODINE = 4.93 .* decode_vec(d.mu_i_mass)
function solve_ray(beam, y1, y2, sent)
    p = (-log(y1 / sent[1]), -log(y2 / sent[2]))
    w, q = (p[1] + p[2]) / 0.4, 0.0
    for _ in 1:8
        left = exp.(-(w .* MU[3] .+ q .* IODINE))
        l = beam * left
        J = [
            sum(beam[k, e] * left[e] * b[e] for e in eachindex(left)) / l[k]
            for k in 1:2, b in (MU[3], IODINE)
        ]
        r = [p[k] + log(l[k] / SENT[k]) for k in 1:2]
        det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        w += (r[1] * J[2, 2] - J[1, 2] * r[2]) / det
        q += (J[1, 1] * r[2] - r[1] * J[2, 1]) / det
    end
    return w, q
end
# `beta` is the strength of the neighbors in Eqs. (16) and (17). With fewer photons, it is reduced in the same proportion, as in the
# one-step method, so the neighbors stay as strong as before, compared with the images.
function rays_first(Y, scan; beta = 30.0)
    P = [zeros(FAN.n_v, FAN.n_c) for _ in 1:2]
    @threads for i in 1:FAN.n_v
        for c in 1:FAN.n_c
            P[1][i, c], P[2][i, c] = solve_ray(
                scan.beam,
                Y[c, i, 1],
                Y[c, i, 2],
                scan.photons .* SENT,
            )
        end
    end
    water, iodine = rebuild(P[1], 0.0), rebuild(P[2], 0.0)
    kev = map(
        e -> 1000.0 .* (water .+ iodine .* (IODINE[e] / MU[3][e]) .- 1.0),
        collect(E70),
    )
    return last(list_smooth(kev, U, LIST, MU_K, beta, 25))
end

# Sections 5, 7, and 8 start from the CT images.
function kvp_images(Y, scan)
    return map(1:2) do k
        P = [
            cm_of_water(
                READY[scan.beam].water[k],
                -log(Y[c, i, k] / scan.photons / SENT[k]),
            )
            for i in 1:FAN.n_v, c in 1:FAN.n_c
        ]
        1000.0 .* (rebuild(P, scan.shift * (k - 1)) .- 1.0)
    end
end
voxels_first(im, V; beta = 30.0) = last(list_smooth(im, V, LIST, MU_K, beta, 25))
one_energy(im, V) = lever_maps(im[1], [V[m][1] for m in 1:5], 1:5)

# Section 6, with the start and the settings of generate_one_step.jl.
const FINE, BETA, N_ROUND = 3, 300.0, 40
const N_F = FINE * N_G
const G_F = Grid(N_F, N_F, 12.0 / N_F)
coarse(i) = div(i - 1, FINE) + 1
function start_maps(im, V)
    F = list_maps(im, V, LIST, MU_K)
    out = copy(F)
    for m in 1:5, j in 2:(N_G - 1), i in 2:(N_G - 1)
        out[i, j, m] = sort(vec(F[(i - 1):(i + 1), (j - 1):(j + 1), m]))[5]
    end
    out .= max.(out, 0.0)
    total = sum(out; dims = 3)
    for j in 1:N_G, i in 1:N_G
        total[i, j] > 0.0 || (out[i, j, 3] = total[i, j] = 1.0)
    end
    return out ./ total
end
function fine_weights(im)
    W0 = neighbor_weights(im, image_noise(im; linked = false))
    W = zeros(N_F, N_F, 2)
    for j in 1:N_F, i in 1:N_F, h in 1:2
        i2, j2 = i + (h == 1), j + (h == 2)
        (i2 > N_F || j2 > N_F) && continue
        a, b = coarse(i), coarse(j)
        W[i, j, h] = (a, b) == (coarse(i2), coarse(j2)) ?
            min(W0[a, b, h], h == 1 ? W0[max(a - 1, 1), b, 1] : W0[a, max(b - 1, 1), 2]) :
            W0[a, b, h]
    end
    return W
end
const LENGTHS = Dict(
    s => all_lengths(Scan(FAN.n_v, FAN.n_c, FAN.R, FAN.half, 3, s), G_F)
    for s in (0.0, 0.5)
)
function all_at_once(Y, im, scan)
    place(v) = (coarse(mod(v - 1, N_F) + 1), coarse(div(v - 1, N_F) + 1))
    (; V, S, M) = READY[scan.beam]
    F0 = start_maps(im, V)
    out = one_step(
        [F0[place(v)..., m] for m in 1:5, v in 1:N_F^2],
        LENGTHS[scan.shift],
        Y,
        scan.photons .* S,
        M,
        fine_weights(im),
        LIST,
        BETA * scan.photons, # as strong as before, compared with the photon counts
        Scan(FAN.n_v, FAN.n_c, FAN.R, FAN.half, 3, scan.shift),
        G_F;
        n_round = N_ROUND,
        n_part = 12,
        keep = [N_ROUND],
    )[1][end]
    F = zeros(N_G, N_G, 5)
    for v in 1:N_F^2, m in 1:5
        F[place(v)..., m] += out[m, v] / FINE^2
    end
    return F
end

const NET = train_image_network(training_set(0.5), 1:2).net # the network of Section 7.3

# --- run everything -----------------------------------------------------------------------------------------------------------
const START = time()
const METHODS = ("rays first", "voxels first", "one step", "network", "one energy")
const INSIDE = map(
    p -> [
        I
        for I in CartesianIndices((N_G, N_G))
        if hypot(voxel_cm(I[1]) - p[1], voxel_cm(I[2]) - p[2]) < 1.1
    ],
    (
        calcium = (2.5375, 0.0),
        iodine = (-2.5375, 0.0),
        fatty = (0.0, 3.0),
        water = (0.0, -2.8),
    ),
)
function solve_all(scan, seed)
    Y = measure(scan, seed)
    im = kvp_images(Y, scan)
    V = READY[scan.beam].V
    return (
        rays_first(Y, scan; beta = 30.0 * scan.photons),
        voxels_first(im, V; beta = 30.0 * scan.photons),
        all_at_once(Y, im, scan),
        image_maps(NET, im, REACH),
        one_energy(im, V),
    )
end
const SEEDS = isempty(ARGS) ? [20261227] : parse.(Int, ARGS)
const RESULTS = map(scan -> solve_all(scan, SEEDS[1]), SCANS)
# The average error of the contrast over the voxels at the edge of the iodine rod.
const EDGE = [
    I
    for I in CartesianIndices((N_G, N_G))
    if abs(hypot(voxel_cm(I[1]) + 2.5375, voxel_cm(I[2])) - 1.5) < 0.2
]
const EDGE_TRUE = true_maps(3)[:, :, 4]
const TRUE_MAPS = true_maps(3)
const BODY = [
    I
    for I in CartesianIndices((N_G, N_G))
    if hypot(voxel_cm(I[1]), voxel_cm(I[2])) < 5.4
]
more_of(scan, m) = m == 4 ?
    scan.rods[2].f[4] / RODS[2].f[4] :
    scan.rods[1].f[5] / RODS[1].f[5]
# The mean and the spread in each rod, from the maps before they are rounded for the file.
function report(F, scan)
    more = scan.rods[2].f[4] /
        RODS[2].f[4] # the iodine rod may hold more contrast than usual
    at(region, m) = round.(spread(F[:, :, m], INSIDE[region]); digits = 4)
    return (
        contrast = at(:iodine, 4),
        false_calcium = at(:iodine, 5),
        calcium = at(:calcium, 5),
        false_contrast = at(:calcium, 4),
        fat = at(:fatty, 2),
        false_fat = at(:water, 2),
        edge = round(
            sum(abs(F[I, 4] - more * EDGE_TRUE[I]) for I in EDGE) / length(EDGE);
            digits = 4,
        ),
        # typical error of a voxel in the whole body and at its edge, for fat, contrast, and calcium
        body = map(
            m -> round(
                sqrt(
                    sum(
                        abs2(F[I, m] - TRUE_MAPS[I, m] * (m == 2 ? 1.0 : more_of(scan, m)))
                        for I in BODY
                    ) /
                        length(BODY),
                );
                digits = 4,
            ),
            (2, 4, 5),
        ),
    )
end
const TABLE = map((maps, scan) -> map(F -> report(F, scan), maps), RESULTS, SCANS)
for (name, rows) in pairs(TABLE), (method, r) in zip(METHODS, rows)
    println(rpad(name, 15), rpad(method, 13), r)
end
println(round(time() - START; digits = 1), " s")

# The same scans with other noise. For each scan, method, and result: the lowest, the average, and the highest value of all repeats.
if !isempty(ARGS)
    tables = [TABLE]
    for seed in SEEDS[2:end]
        push!(tables, map(scan -> map(F -> report(F, scan), solve_all(scan, seed)), SCANS))
        println("noise ", seed, ": ", round(time() - START; digits = 1), " s")
    end
    fields = (
        :contrast,
        :false_calcium,
        :calcium,
        :false_contrast,
        :fat,
        :false_fat,
        :edge,
        :body_fat,
    )
    # `body_fat`: the typical fat error of a voxel in the whole body and at its edge
    of(r, x) = x === :body_fat ? r.body[1] : first(r[x])
    range_of(scan, n, x) = (
        v = [of(t[scan][n], x) for t in tables];
        round.((minimum(v), sum(v) / length(v), maximum(v)); digits = 4)
    )
    repeats = NamedTuple{keys(SCANS)}(map(
        scan -> ntuple(n -> NamedTuple{fields}(map(x -> range_of(scan, n, x), fields)), 5),
        keys(SCANS),
    ))
    # The scan with fewer photons again, but with the usual `beta` in the first two methods. The neighbors are then about 20 times
    # stronger, compared with the images: the fat in the fatty rod (average, spread) and the false fat in the water, averaged over
    # the repeats.
    stronger = let scan = SCANS.few_photons, beta = 30.0
        rows = map(SEEDS) do seed
            Y = measure(scan, seed)
            im = kvp_images(Y, scan)
            maps = (rays_first(Y, scan; beta), voxels_first(im, READY[scan.beam].V; beta))
            map(F -> report(F, scan), maps)
        end
        mean_of(g) = round(sum(g, rows) / length(rows); digits = 4)
        ntuple(2) do n
            (
                fat = (mean_of(r -> r[n].fat[1]), mean_of(r -> r[n].fat[2])),
                false_fat = mean_of(r -> r[n].false_fat[1]),
            )
        end
    end
    println("stronger neighbors ", stronger)
    open(joinpath(ROOT, "data", "comparison_repeats.jl"), "w") do io
        println(
            io,
            "# Written by scripts/generate_comparison.jl. Do not edit by hand. Lowest, average, and highest value.",
        )
        println(
            io,
            "(; repeats = ",
            length(SEEDS),
            ", stronger = ",
            stronger,
            ", table = ",
            repeats,
            ")",
        )
    end
end

# --- write the file. Two characters from 0 to 1 for each voxel, for fat, contrast, and calcium ----------------------------------
if isempty(ARGS)
    abc = ['A':'Z'; 'a':'z'; '0':'9'; '+'; '/']
    pack(F) = String(reduce(
        vcat,
        [
            (
                q = clamp(round(Int, 4095.0 * v), 0, 4095);
                [abc[(q >> 6) + 1], abc[(q & 63) + 1]]
            )
            for v in F[:, :, [2, 4, 5]]
        ],
    ))
    file = joinpath(ROOT, "data", "comparison.jl")
    open(file, "w") do io
        println(io, "# Written by scripts/generate_comparison.jl. Do not edit by hand.")
        println(io, "(; methods = ", METHODS, ",")
        println(io, "table = ", TABLE, ",")
        println(io, "maps = (")
        for name in keys(SCANS)
            name in (:different_rays, :scatter, :count_loss, :drift) && continue
            println(io, name, " = ", repr(map(pack, RESULTS[name])), ",")
        end
        println(io, "))")
    end
    println(round(Int, filesize(file) / 1024), " KB")
end
