# The chest of the review: one slice of the adult male XCAT phantom, scanned in the same way as the water disk.
#
#   julia --startup-file=no -t 8 --project=. scripts/generate_chest.jl
#
# The blood holds 12 mg/mL of iodine, and a calcified plaque (5% calcium mineral by volume, 159 mg/mL, in soft tissue) lies
# on the wall of the descending aorta. These are the concentrations of the two rods in the disk. Every tissue keeps the attenuation of its own
# XCAT material. The result is written to data/chest.jl, which the notebook reads.
#
# Phantom: W. P. Segars et al., Med. Phys. 37, 4902 (2010), as published by the XCIST project (M. Wu et al., Phys. Med.
# Biol. 67, 194002 (2022), github.com/xcist/phantoms-voxelized, BSD-3-Clause).

import BasisSimulator as BS
using LinearAlgebra: BLAS
using Base.Threads: @threads

BLAS.set_num_threads(1) # the loops below are already threaded
const ROOT = normpath(joinpath(@__DIR__, ".."))

# The same decoders as in the notebook.
const ABC = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
const CODE = Dict(UInt8(c) => i - 1 for (i, c) in enumerate(ABC))
decode(t) = [
    t.vmin + (t.vmax - t.vmin) * (4096 * CODE[a] + 64 * CODE[b] + CODE[c]) / 262143.0
    for (a, b, c) in Iterators.partition(codeunits(t.s), 3)
]
function encode(M; vmin = Float64(minimum(M)), vmax = Float64(maximum(M)))
    io = IOBuffer()
    for v in M
        q = clamp(round(Int, 4095.0 * (v - vmin) / (vmax - vmin)), 0, 4095)
        print(io, ABC[(q >> 6) + 1], ABC[(q & 63) + 1])
    end
    return (nx = size(M, 1), ny = size(M, 2), vmin, vmax, s = String(take!(io)))
end

const D = include(joinpath(ROOT, "data", "sec3b.jl"))
const E = decode(D.E)
# Photons per energy at 80 kVp and at 140 kVp with tin. A chest absorbs far more than the disk, so it receives four times as
# many photons (6 million per ray and reading), as a scanner raises the tube current for a large patient.
const S = 4.0 .* reshape(decode(D.dect_S), D.dect_S.nx, D.dect_S.ny)
const MU_W, MU_CA, MU_I = decode(D.mu_water),
    D.rho_ca .* decode(D.mu_ca_mass),
    decode(D.mu_i_mass)

# --- the patient: labels 1..9 of the phantom, 10 the plaque ---------------------------------------------------------
const P = BS.load_xcat_phantom(:male_slab; downsample = 2, quiet = true)
const H = P.voxel_size_cm[1]
const LABEL = P.mask[
    :,
    :,
    1,
] # y points up, so the spine is at the bottom, as in a clinical image
const NX, NY = size(LABEL)
const NAMES = [P.label_names[i] for i in 1:9]
at(k, n) = (k - 0.5 - n / 2) * H
const BLOOD = findfirst(==("ncat_blood"), NAMES)
const AORTA = (x = 1.601, y = -3.653) # center of the descending aorta (cm)
const AORTA_R = 0.76
for j in 1:NY, i in 1:NX
    x, y = at(i, NX) - AORTA.x, at(j, NY) - AORTA.y
    # a crescent on the outer wall
    LABEL[i, j] == BLOOD &&
        hypot(x, y) < 1.15 * AORTA_R &&
        hypot(x + 0.75 * AORTA_R, y - 0.6 * AORTA_R) > 1.05 * AORTA_R &&
        (LABEL[i, j] = 10)
end
curve(m) = [BS.compute_μ_at_energy(m, e) for e in E]
const MU = [
    [curve(P.materials[i]) for i in 1:9]...,
    0.95 .* curve(P.materials[findfirst(==("ncat_muscle"), NAMES)]) .+ 0.05 .* MU_CA,
]
MU[BLOOD] .+= 0.012 .* MU_I
println(
    "voxel ",
    H,
    " cm, body ",
    extrema(at(i, NX) for i in 1:NX if any(>(0), LABEL[i, :])),
    " aorta radius ",
    AORTA_R,
    " cm, plaque voxels ",
    count(==(10), LABEL),
)
for i in 1:9
    println(
        rpad(NAMES[i], 16),
        " 70 keV: ",
        round(1000 * (MU[i][101] / MU_W[101] - 1)),
        " HU",
    )
end

# The CT numbers of soft tissue (muscle) at 70 and 140 keV.
const SOFT = Tuple(
    1000.0 * (MU[findfirst(==("ncat_muscle"), NAMES)][e] / MU_W[e] - 1.0)
    for e in (101, 241)
)

# --- the scan: both readings on the same ray -------------------------------------------------------------------------
const SCAN = (n_v = 1200, n_c = 900, R = 59.5, half = 0.335)
const SENT = vec(sum(S; dims = 2))

function paths!(A, view, c)
    (; n_v, n_c, R, half) = SCAN
    g, th = -half + 2half / n_c * (c - 0.5), 2pi * (view - 1) / n_v + 0.5pi
    sx, sy = -R * sin(th), R * cos(th)
    dx, dy = sin(g) * cos(th) + cos(g) * sin(th), sin(g) * sin(th) - cos(g) * cos(th)
    fill!(A, 0.0)
    step = 0.4 * H
    for t in (R - 21.0):step:(R + 21.0)
        i, j = floor(Int, (sx + t * dx) / H + NX / 2) + 1,
            floor(Int, (sy + t * dy) / H + NY / 2) + 1
        (1 <= i <= NX && 1 <= j <= NY && LABEL[i, j] > 0) && (A[LABEL[i, j]] += step)
    end
    return A
end

function gauss(seed)
    # one number with average 0 and standard deviation 1, fixed by the seed
    h(k) = Float64(hash((seed, k), UInt(20261226)) >> 11) / 9007199254740992.0
    return sqrt(-2.0 * log(max(h(1), 1.0e-12))) * cos(2pi * h(2))
end

const MU_ALL = reduce(hcat, MU) # energies in rows, tissues in columns

function scan()
    (; n_v, n_c) = SCAN
    counts = zeros(n_v, n_c, 2)
    @threads for c in 1:n_c
        A = zeros(10)
        for v in 1:n_v
            paths!(A, v, c)
            l1 = l2 = 0.0
            for e in axes(S, 2)
                a = 0.0
                for m in 1:10
                    a += A[m] * MU_ALL[e, m]
                end
                left = exp(-a)
                l1 += S[1, e] * left
                l2 += S[2, e] * left
            end
            counts[v, c, 1] = max(l1 + sqrt(l1) * gauss((v, c, 1)), 1.0)
            counts[v, c, 2] = max(l2 + sqrt(l2) * gauss((v, c, 2)), 1.0)
        end
    end
    return counts
end

# --- reconstruction (Kak and Slaney, Section 3.4), on a clinical matrix: 512 voxels over 36 cm, or 0.7 mm -------------------------------------------------
const GRID = (nx = 512, ny = 340, h = 36.0 / 512)

function rebuild(Q0)
    (; n_v, n_c, R, half) = SCAN
    dg = 2half / n_c
    h = [
        n == 0 ? 1 / (8dg^2) : isodd(n) ? -0.5 / (pi * sin(n * dg))^2 : 0.0
        for n in 0:(n_c - 1)
    ]
    Q = zeros(n_c, n_v)
    @threads for v in 1:n_v
        for c in 1:n_c
            Q[c, v] = R *
                dg *
                sum(
                    Q0[v, k] * cos(-half + dg * (k - 0.5)) * h[abs(c - k) + 1]
                    for k in 1:n_c
                )
        end
    end
    im = zeros(GRID.nx, GRID.ny)
    @threads for b in 1:(GRID.ny)
        for a in 1:(GRID.nx), v in 1:n_v
            st, ct = sincos(2pi * (v - 1) / n_v + 0.5pi)
            x, y = (a - 0.5 - GRID.nx / 2) * GRID.h + R * st,
                (b - 0.5 - GRID.ny / 2) * GRID.h - R * ct
            along, side = x * st - y * ct, x * ct + y * st
            f = (atan(side, along) + half) / dg + 0.5
            j = floor(Int, f)
            1 <= j < n_c &&
                (
                    im[a, b] += ((1 - f + j) * Q[j, v] + (f - j) * Q[j + 1, v]) /
                        (along^2 + side^2) *
                        2pi /
                        n_v
                )
        end
    end
    return im
end

const COUNTS = scan()

# One CT image per tube voltage. Each reading is corrected as if the ray had crossed only water.
kvp = map(1:2) do k
    water = [-log(sum(S[k, :] .* exp.(-0.1 * w .* MU_W)) / SENT[k]) for w in 0:700]
    len(l) = (
        p = -log(l / SENT[k]);
        j = clamp(searchsortedlast(water, p), 1, 700);
        0.1 * (j - 1 + (p - water[j]) / (water[j + 1] - water[j]))
    )
    1000.0 .* (rebuild(len.(COUNTS[:, :, k])) .- 1.0)
end

# Every ray solved for water and iodine (the crossing of Section 4), then two maps and two images at one energy.
# Newton steps: the slopes of the two readings say how to correct the two lengths.
function solve_ray(l1, l2)
    w = max(-log(l1 / SENT[1]) / 0.25, 0.0)
    q = 0.0
    for _ in 1:12
        c1 = c2 = j11 = j12 = j21 = j22 = 0.0
        for e in axes(S, 2)
            m2 = 4.93 * MU_I[e]
            left = exp(-(w * MU_W[e] + q * m2))
            a, b = S[1, e] * left, S[2, e] * left
            c1 += a
            c2 += b
            j11 += a * MU_W[e]
            j12 += a * m2
            j21 += b * MU_W[e]
            j22 += b * m2
        end
        r1, r2 = c1 * log(c1 / l1), c2 * log(c2 / l2)
        det = j11 * j22 - j12 * j21
        w += (r1 * j22 - j12 * r2) / det
        q += (j11 * r2 - r1 * j21) / det
    end
    return (w, q)
end

A = zeros(SCAN.n_v, SCAN.n_c, 2)
@threads for c in 1:SCAN.n_c
    for v in 1:SCAN.n_v
        A[v, c, 1], A[v, c, 2] = solve_ray(COUNTS[v, c, 1], COUNTS[v, c, 2])
    end
end
water, iodine = rebuild(A[:, :, 1]), rebuild(A[:, :, 2])
kev = [
    1000.0 .* (water .+ iodine .* (4.93 * MU_I[e] / MU_W[e]) .- 1.0)
    for e in (argmin(abs.(E .- 70)), argmin(abs.(E .- 140)))
]

# The true label of every image voxel (the label at its center) and of the ray that the notebook follows.
label = [
    LABEL[
        clamp(floor(Int, (a - 0.5 - GRID.nx / 2) * GRID.h / H + NX / 2) + 1, 1, NX),
        clamp(floor(Int, (b - 0.5 - GRID.ny / 2) * GRID.h / H + NY / 2) + 1, 1, NY),
    ] *
        (
            abs((a - 0.5 - GRID.nx / 2) * GRID.h) < NX / 2 * H &&
                abs((b - 0.5 - GRID.ny / 2) * GRID.h) < NY / 2 * H
        )
    for a in 1:(GRID.nx), b in 1:(GRID.ny)
]

open(joinpath(ROOT, "data", "chest.jl"), "w") do io
    clip(M) = encode(clamp.(M, -1024.0, 3071.0); vmin = -1024.0, vmax = 3071.0)
    labels = String([codeunits(ABC)[l + 1] for l in vec(label)])
    println(
        io,
        "(names = ",
        repr(Tuple(NAMES)),
        ", soft = ",
        SOFT,
        ", h = ",
        GRID.h,
        ", aorta = ",
        (AORTA..., AORTA_R),
        ", label = ",
        repr(labels),
        ",",
    )
    println(io, "kvp = ", map(clip, Tuple(kvp)), ",")
    println(io, "kev = ", map(clip, Tuple(kev)), ")")
end
println("data/chest.jl ", round(filesize(joinpath(ROOT, "data", "chest.jl")) / 1024), " KB")
for (n, im) in (
        ("80 kVp", kvp[1]),
        ("140 kVp", kvp[2]),
        ("70 keV", kev[1]),
        ("140 keV", kev[2]),
    )
    print(rpad(n, 9))
    for l in (1:10)
        v = im[label .== l]
        m = sum(v) / length(v)
        print(
            "  ",
            l == 10 ? "plaque" : NAMES[l][6:min(end, 12)],
            " ",
            round(Int, m),
            "±",
            round(Int, sqrt(sum(abs2, v .- m) / length(v))),
        )
    end
    println()
end
