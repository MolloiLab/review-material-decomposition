# Simulated patients with random rods, and the image network that learns from them. Used by generate_learning.jl (Section 7) and
# generate_comparison.jl (Section 9), after `d`, `S0`, `MU`, and `SENT` are defined.

# --- simulated patients: a round body of water with up to five random rods ---------------------------------------------
const Rod = @NamedTuple{x::Float64, y::Float64, r::Float64, f::NTuple{5, Float64}}

# Every third rod is fatty tissue. The others hold calcium with the chance `calcium`, and otherwise contrast. If `calcium` is 1,
# no patient has any contrast.
function random_patient(rng, calcium)
    body = 4.6 + 0.8 * rand(rng)
    rods = Rod[]
    for _ in 1:60
        length(rods) == 5 && break
        r = 0.4 + 1.3 * rand(rng)
        a, z = 2.0 * pi * rand(rng), (body - r - 0.2) * sqrt(rand(rng))
        x, y = z * cos(a), z * sin(a)
        any(q -> hypot(q.x - x, q.y - y) < q.r + r + 0.1, rods) && continue
        u = rand(rng)
        f = if length(rods) % 3 == 2
            c = calcium < 1.0 ? 0.1 * rand(rng) : 0.0
            (0.0, u * (1.0 - c), (1.0 - u) * (1.0 - c), c, 0.0)
        elseif rand(rng) < calcium
            (0.0, 0.0, 1.0 - 0.1 * u, 0.0, 0.1 * u)
        else
            (0.0, 0.0, 1.0 - 0.5 * u, 0.5 * u, 0.0)
        end
        push!(rods, (; x, y, r, f))
    end
    return (; body, rods)
end

function patient_maps(p)
    F = zeros(N_G, N_G, 5)
    for j in 1:N_G, i in 1:N_G, a in -2:2, b in -2:2
        x, y = voxel_cm(i) + a / 30.0, voxel_cm(j) + b / 30.0
        f = hypot(x, y) > p.body ? (1.0, 0.0, 0.0, 0.0, 0.0) : (0.0, 0.0, 1.0, 0.0, 0.0)
        for q in p.rods
            hypot(x - q.x, y - q.y) <= q.r && (f = q.f)
        end
        for m in 1:5
            F[i, j, m] += f[m] / 25.0
        end
    end
    return F
end

# Steps of 2 keV: the photons of a step, and the attenuation averaged over them.
const STEPS = [i:min(i + 3, size(S0, 2)) for i in 1:4:size(S0, 2)]
const S = [[sum(S0[k, r]) for r in STEPS] for k in 1:2]
const M = [
    sum((S0[1, r] .+ S0[2, r] .+ 1.0e-9) .* MU[m][r]) / sum(S0[1, r] .+ S0[2, r] .+ 1.0e-9)
    for r in STEPS, m in 1:5
]
const WATER = [
    [-log(sum(S0[k, :] .* exp.(-0.05 * w .* MU[3])) / SENT[k]) for w in 0:300]
    for k in 1:2
]
function water_cm(k, photons)
    p = -log(photons / SENT[k])
    j = clamp(searchsortedlast(WATER[k], p), 1, 300)
    return 0.05 * (j - 1 + (p - WATER[k][j]) / (WATER[k][j + 1] - WATER[k][j]))
end

# The same scan as `two_images` of the notebook, for any patient.
function photons_of(p, k, view, c)
    (; n_v, n_c, R, half) = FAN
    th = 2.0 * pi * (view - 1.0) / n_v + 0.5 * pi
    s, total = S[k], 0.0
    for q in -1:1
        g = -half + 2.0 * half / n_c * (c - 0.5 + q / 3.0)
        ray = (-R * sin(th), R * cos(th), sin(g + th), -cos(g + th))
        t0, t1 = ray_chord(ray..., 0.0, 0.0, p.body)
        a2, a3, a4, a5 = 0.0, t1 - t0, 0.0, 0.0
        for r in p.rods
            u0, u1 = ray_chord(ray..., r.x, r.y, r.r)
            l = u1 - u0
            a2 += l * r.f[2]
            a3 += l * (r.f[3] - 1.0)
            a4 += l * r.f[4]
            a5 += l * r.f[5]
        end
        @inbounds @simd for e in eachindex(s)
            total += s[e] *
                exp(-(a2 * M[e, 2] + a3 * M[e, 3] + a4 * M[e, 4] + a5 * M[e, 5])) /
                3.0
        end
    end
    return total
end
function patient_images(p, rng)
    return map(1:2) do k
        P = zeros(FAN.n_v, FAN.n_c)
        for c in 1:FAN.n_c, i in 1:FAN.n_v
            l = photons_of(p, k, i + 0.5 * (k - 1), c)
            P[i, c] = water_cm(k, l + sqrt(l) * randn(rng))
        end
        1000.0 .* (fan_image(P, FAN.n_v, FAN.R, FAN.half, N_G, 6.0, 0.5 * (k - 1)) .- 1.0)
    end
end

# --- the image network of Section 7.3 -------------------------------------------------------------------------------------
const N_PATIENT = 200
const REACH = 2 # the network sees 5 by 5 voxels
const DIST = [hypot(voxel_cm(mod1(v, N_G)), voxel_cm(div(v - 1, N_G) + 1)) for v in 1:N_G^2]

function training_set(calcium)
    out = Vector{Any}(undef, N_PATIENT)
    @threads for n in 1:N_PATIENT
        rng = Xoshiro(n)
        p = random_patient(rng, calcium)
        out[n] = (patient_images(p, rng), patient_maps(p))
    end
    return out
end

# One example per voxel. Most voxels are plain water or air, so only 3 of 10 of them are used.
function train_image_network(set, scans; watch = (_, _) -> nothing)
    rng = Xoshiro(1)
    X, T = Matrix{Float32}[], Matrix{Float32}[]
    for (im, F) in set
        plain = max.(vec(F[:, :, 1]), vec(F[:, :, 3])) .> 0.99
        use = [
            v
            for v in eachindex(plain)
            if DIST[v] < 5.9 && (!plain[v] || rand(rng) < 0.3)
        ]
        push!(X, squares(im[scans], REACH)[:, use])
        push!(T, wanted(F)[:, use])
    end
    X, T = reduce(hcat, X), reduce(hcat, T)
    net = Network((size(X, 1), 48, 48, length(PARTS)), rng)
    train!(net, X, T; n_round = 20, n_batch = 256, rate = 2.0f-3, rng, watch)
    return (; net, examples = size(X, 2))
end
