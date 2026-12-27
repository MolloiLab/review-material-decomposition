# One-step decomposition of Section 6, after Long and Fessler (2014): the maps of all materials are found directly from the
# photon counts of all rays. Used by generate_one_step.jl, generate_one_step_chest.jl,
# and generate_learning.jl.
#
# Materials are numbered as in the notebook: 1 air, 2 fat, 3 water (or soft tissue), 4 contrast, 5 calcium. Air attenuates
# nothing, so only materials 2 to 5 appear in the counts.

using Base.Threads: @threads, nthreads

# A square grid of voxels, and a fan-beam scan with two readings. Reading 2 starts `shift` angle steps after reading 1.
struct Grid
    nx::Int
    ny::Int
    h::Float64
end

struct Scan
    n_v::Int
    n_c::Int
    R::Float64
    half::Float64
    n_thin::Int # thin rays per detector cell
    shift::Float64
end

# Source and direction of thin ray `q` of cell `c`, at angle `i` of reading `k`.
function thin_ray(s::Scan, q::Int, c::Int, i::Int, k::Int)
    g = -s.half + 2.0 * s.half / s.n_c * (c - 0.5 + (q - 0.5) / s.n_thin - 0.5)
    th = 2.0 * pi * (i - 1 + s.shift * (k - 1)) / s.n_v + 0.5 * pi
    return (
        -s.R * sin(th),
        s.R * cos(th),
        sin(g) * cos(th) + cos(g) * sin(th),
        sin(g) * sin(th) - cos(g) * cos(th),
    )
end

# The centimeters of one ray in each voxel (the numbers a_ij): `f(voxel, cm)` is called for every voxel that the ray crosses.
function cross(f::Function, g::Grid, (sx, sy, dx, dy))
    x0, y0 = -0.5 * g.nx * g.h, -0.5 * g.ny * g.h
    enter, leave = 0.0, Inf
    for (s, d, lo) in ((sx, dx, x0), (sy, dy, y0))
        if abs(d) < 1.0e-12
            lo <= s <= -lo || return nothing
        else
            a, b = minmax((lo - s) / d, (-lo - s) / d)
            enter, leave = max(enter, a), min(leave, b)
        end
    end
    enter < leave || return nothing
    t = enter
    i = clamp(floor(Int, (sx + (t + 1.0e-9) * dx - x0) / g.h) + 1, 1, g.nx)
    j = clamp(floor(Int, (sy + (t + 1.0e-9) * dy - y0) / g.h) + 1, 1, g.ny)
    while t < leave - 1.0e-9
        tx = abs(dx) < 1.0e-12 ? Inf : (x0 + (i - (dx < 0.0)) * g.h - sx) / dx
        ty = abs(dy) < 1.0e-12 ? Inf : (y0 + (j - (dy < 0.0)) * g.h - sy) / dy
        next = min(tx, ty, leave)
        next > t && f(i + g.nx * (j - 1), next - t)
        t = max(next, t)
        tx <= ty ? (i += dx > 0.0 ? 1 : -1) : (j += dy > 0.0 ? 1 : -1)
        (1 <= i <= g.nx && 1 <= j <= g.ny) || break
    end
    return nothing
end

# All a_ij, stored per angle and reading: thin ray `r` owns the entries first[r]:(first[r + 1] - 1).
struct Lengths
    first::Vector{Int}
    voxel::Vector{Int32}
    cm::Vector{Float32}
end

function all_lengths(s::Scan, g::Grid)
    A = Matrix{Lengths}(undef, s.n_v, 2)
    @threads for i in 1:s.n_v
        for k in 1:2
            first, voxel, cm = [1], Int32[], Float32[]
            for c in 1:s.n_c, q in 1:s.n_thin
                cross(g, thin_ray(s, q, c, i, k)) do v, l
                    push!(voxel, v)
                    push!(cm, l)
                end
                push!(first, length(voxel) + 1)
            end
            A[i, k] = Lengths(first, voxel, cm)
        end
    end
    return A
end

# Eq. (3) for one thin ray: the photons that arrive, and that number times the attenuation of each material (the slopes).
function expected(F, a::Lengths, r::Int, S, M)
    a2 = a3 = a4 = a5 = cm = 0.0
    @inbounds for p in a.first[r]:(a.first[r + 1] - 1)
        v, l = a.voxel[p], Float64(a.cm[p])
        cm += l
        a2 += l * F[2, v]
        a3 += l * F[3, v]
        a4 += l * F[4, v]
        a5 += l * F[5, v]
    end
    lam = b2 = b3 = b4 = b5 = 0.0
    @inbounds @simd for e in eachindex(S)
        left = S[e] * exp(-(a2 * M[e, 2] + a3 * M[e, 3] + a4 * M[e, 4] + a5 * M[e, 5]))
        lam += left
        b2 += left * M[e, 2]
        b3 += left * M[e, 3]
        b4 += left * M[e, 4]
        b5 += left * M[e, 5]
    end
    return (lam, (b2, b3, b4, b5), cm)
end

# The slope of the first part of Eq. (18) for every voxel and material, and the width of the bowl of Eq. (20). Each ray sends
# its mismatch back to the voxels that it crossed. Only the angles in `views` are used.
function send_back!(G, H, F, A, Y, S, M, s::Scan, views)
    n = nthreads()
    g_t, h_t = [zeros(size(G)) for _ in 1:n], [zeros(size(H)) for _ in 1:n]
    cost = zeros(n)
    @threads :static for t in 1:n
        g, h, total = g_t[t], h_t[t], 0.0
        for i in views[t:n:end], k in 1:2, c in 1:s.n_c
            a = A[i, k]
            r0 = s.n_thin * (c - 1)
            parts = ntuple(
                q -> q <= s.n_thin ?
                    expected(F, a, r0 + q, S[k], M) :
                    (0.0, (0.0, 0.0, 0.0, 0.0), 0.0),
                3,
            )
            lam = (parts[1][1] + parts[2][1] + parts[3][1]) / s.n_thin
            y = Y[c, i, k]
            total += lam - y * log(lam)
            miss = (y - lam) / lam / s.n_thin
            for q in 1:s.n_thin
                one, b, cm = parts[q]
                w = cm / one / s.n_thin
                @inbounds for p in a.first[r0 + q]:(a.first[r0 + q + 1] - 1)
                    v, l = a.voxel[p], Float64(a.cm[p])
                    z = 0
                    for m in 1:4
                        g[m + 1, v] += l * miss * b[m]
                        for o in 1:m
                            z += 1
                            h[z, v] += l * w * b[m] * b[o]
                        end
                    end
                end
            end
        end
        cost[t] = total
    end
    fill!(G, 0.0)
    fill!(H, 0.0)
    for t in 1:n
        G .+= g_t[t]
        H .+= h_t[t]
    end
    return sum(cost)
end

# The lowest point of the bowl 1/2 f'Hf - b'f of one voxel. Fractions are at least 0, add up to 1, and belong to one triplet of
# the list. Every triplet is tried, and the one with the lowest point is kept.
function lowest(H, b, list)
    cost(f) = sum(f[m] * (0.5 * sum(H[m, o] * f[o] for o in 1:5) - b[m]) for m in 1:5)
    best, low = (1.0, 0.0, 0.0, 0.0, 0.0), Inf
    for (a, p, q) in list
        side(u, w) = (H[w, w] - 2.0 * H[u, w] + H[u, u], b[w] - b[u] - H[u, w] + H[u, u])
        (hp, rp), (hq, rq) = side(a, p), side(a, q)
        hpq = H[p, q] - H[a, p] - H[a, q] + H[a, a]
        det = hp * hq - hpq^2
        x, y = (rp * hq - rq * hpq) / det, (hp * rq - hpq * rp) / det
        if x >= 0.0 && y >= 0.0 && x + y <= 1.0
            f = ntuple(m -> m == a ? 1.0 - x - y : m == p ? x : m == q ? y : 0.0, 5)
            z = cost(f)
            z < low && ((best, low) = (f, z))
        else
            for (u, w) in ((a, p), (p, q), (q, a))
                h, r = side(u, w)
                x_s = clamp(r / h, 0.0, 1.0)
                f = ntuple(m -> m == u ? 1.0 - x_s : m == w ? x_s : 0.0, 5)
                z = cost(f)
                z < low && ((best, low) = (f, z))
            end
        end
    end
    return best
end

# The maps after every round, starting from `F0` (material, voxel). One round uses all angles once, in `n_part` parts. `W` holds
# the weights between each voxel and its right (1) and upper (2) neighbor. Every update adds a part of the last step, which
# saves rounds (Nesterov's method). `keep` lists the rounds to return. With `target`, every voxel is also pulled toward these maps
# with the strength beta (Eq. 23).
function one_step(
    F0,
    A,
    Y,
    S,
    M,
    W,
    list,
    beta,
    s::Scan,
    g::Grid;
    n_round,
    n_part,
    keep,
    target = nothing,
)
    F, Z = copy(F0), copy(F0)
    G, H = zeros(size(F)), zeros(10, size(F, 2))
    speed = 1.0
    costs, maps = Float64[], [copy(F0)]
    for round in 1:n_round
        cost = 0.0
        for part in 0:(n_part - 1)
            views = (mod(5 * part, n_part) + 1):n_part:s.n_v
            cost += send_back!(G, H, Z, A, Y, S, M, s, views)
            new = similar(F)
            @threads for v in axes(F, 2)
                i, j = mod(v - 1, g.nx) + 1, div(v - 1, g.nx) + 1
                B, b, z = zeros(5, 5), zeros(5), 0
                for m in 2:5, o in 2:m
                    z += 1
                    B[m, o] = B[o, m] = n_part * H[z, v]
                end
                for m in 1:5
                    b[m] = -n_part * G[m, v]
                end
                for (u, w) in (
                        (v + 1, W[i, j, 1]),
                        (v - 1, i > 1 ? W[i - 1, j, 1] : 0.0),
                        (v + g.nx, W[i, j, 2]),
                        (v - g.nx, j > 1 ? W[i, j - 1, 2] : 0.0),
                    )
                    w > 0.0 || continue
                    for m in 1:5
                        B[m, m] += 4.0 * beta * w
                        b[m] -= 2.0 * beta * w * (Z[m, v] - Z[m, u])
                    end
                end
                if !isnothing(target)
                    for m in 1:5
                        B[m, m] += 2.0 * beta
                        b[m] -= 2.0 * beta * (Z[m, v] - target[m, v])
                    end
                end
                for m in 1:5
                    B[m, m] += 1.0e-3
                end
                for m in 1:5, o in 1:5
                    b[m] += B[m, o] * Z[o, v]
                end
                new[:, v] .= lowest(B, b, list)
            end
            next = 0.5 * (1.0 + sqrt(1.0 + 4.0 * speed^2))
            Z .= new .+ min((speed - 1.0) / next, 0.9) .* (new .- F)
            speed = next
            F .= new
        end
        push!(costs, cost)
        round in keep && push!(maps, copy(F))
    end
    return maps, costs
end

# The complete cost of Eq. (18) for the maps `F`: the agreement with the photon counts of all rays, and the agreement with the neighbors.
function complete_cost(F, A, Y, S, M, W, beta, s::Scan, g::Grid)
    counts = zeros(s.n_v)
    @threads for i in 1:s.n_v
        for k in 1:2, c in 1:s.n_c
            lam = sum(
                expected(F, A[i, k], s.n_thin * (c - 1) + q, S[k], M)[1]
                for q in 1:s.n_thin
            ) /
                s.n_thin
            counts[i] += lam - Y[c, i, k] * log(lam)
        end
    end
    neighbors = 0.0
    for v in axes(F, 2), h in 1:2
        i, j = mod(v - 1, g.nx) + 1, div(v - 1, g.nx) + 1
        w = W[i, j, h]
        w > 0.0 || continue
        u = v + (h == 1 ? 1 : g.nx)
        neighbors += w * sum(abs2(F[m, v] - F[m, u]) for m in 1:5)
    end
    return (counts = sum(counts), neighbors = beta * neighbors)
end
