# Sections 7 and 8: small neural networks for the disk patient.
#
#   julia --startup-file=no -t 12 --project=. scripts/generate_learning.jl
#
# The networks learn from simulated patients with random rods, and they are tested on the patient of the notebook, which they
# never saw. The patient, the scan, and the images are the functions of the notebook. The result is written to
# data/learning.jl, which the notebook reads.

include(joinpath(@__DIR__, "one_step.jl"))
include(joinpath(@__DIR__, "small_network.jl"))
include(joinpath(@__DIR__, "notebook_cells.jl"))
using Random: Xoshiro
using LinearAlgebra: BLAS, Diagonal, Symmetric, eigen
BLAS.set_num_threads(1) # the networks are trained next to each other

foreach(
    take,
    [
        :SEC3B_DATA,
        :decode_mat18,
        :mix_tables,
        :mix_corners,
        :kev_corners,
        :two_images,
        :list_maps,
        :LIST,
        :cell_counts,
        :noise_source,
        :true_maps,
        :fan_image,
        :spread,
        :scan_tables,
        :survive,
    ],
)
const d = SEC3B_DATA
const S0 = decode_mat18(d.dect_S)
const MU = mix_tables(d)
const SENT = vec(sum(S0; dims = 2))
const V = mix_corners(d)

# --- 7.1: a network with 10 numbers for one ray: 10 cm of water, calcium unknown, one reading at 80 kVp ----------------
const TB = scan_tables(d)
reading(w, c) = (
    -log(survive(TB.S1, TB.mw, TB.mc, Float64(w), c)),
    -log(survive(TB.S2, TB.mw, TB.mc, Float64(w), c)),
)
mean(v) = sum(v) / length(v)
const PLATES = collect(0.0:0.2:1.0)
const RAY_STEPS = [0, 10, 20, 40, 80, 150, 300, 600, 1500]
function ray_network()
    p = [reading(10.0, c)[1] for c in PLATES]
    scale = (p0 = mean(p), p1 = 0.5, c0 = mean(PLATES), c1 = 0.35)
    X = Float32.(reshape((p .- scale.p0) ./ scale.p1, 1, :))
    T = Float32.(reshape((PLATES .- scale.c0) ./ scale.c1, 1, :))
    kept = []
    watch(step, net) = step in RAY_STEPS &&
        push!(
            kept,
            (
                Float64.(vec(net.W[1])),
                Float64.(net.b[1]),
                Float64.(vec(net.W[2])),
                Float64(net.b[2][1]),
            ),
        )
    rng = Xoshiro(2)
    train!(
        Network((1, 3, 1), rng),
        X,
        T;
        n_round = 1500,
        n_batch = 6,
        rate = 1.0f-2,
        rng,
        watch,
    )
    return (; plates = PLATES, scale, steps = RAY_STEPS, kept)
end

# --- 7.2: two readings to two path lengths, with the formula of Eq. (8) and with a network -----------------------------
function ray_test()
    inside(r) = (12.0 * rand(r), 0.4 * rand(r))
    beyond(r) = (12.0 * rand(r), 0.4 + 0.4 * rand(r))
    r = Xoshiro(5)
    tests = ([inside(r) for _ in 1:400], [beyond(r) for _ in 1:400])
    # the typical error in cm, for water and calcium
    score(f) = [sqrt(mean([(f(a...)[k] - a[k])^2 for a in t])) for t in tests for k in 1:2]
    terms(p) = [1.0, p[1], p[2], p[1]^2, p[1] * p[2], p[2]^2]
    few = [(w, c) for w in 0.0:3.0:12.0 for c in 0.0:0.1:0.4]
    many = [(w, c) for w in 0.0:0.4:12.0 for c in 0.0:0.0125:0.4]
    column(f, list) = reduce(hcat, [collect(f(a...)) for a in list])
    function formula(list)
        K = column((w, c) -> terms(reading(w, c)), list)' \ column(tuple, list)'
        return (w, c) -> K' * terms(reading(w, c))
    end
    function network(list, n_round, n_batch)
        P, T = column(reading, list), column(tuple, list)
        # the two readings are nearly the same, so the network gets their average and their difference on equal scales
        mp, mt = mean(eachcol(P)), mean(eachcol(T))
        e = eigen(Symmetric((P .- mp) * (P .- mp)' ./ size(P, 2)))
        U = Diagonal(1.0 ./ sqrt.(e.values)) * e.vectors'
        st = sqrt.(mean(eachcol((T .- mt).^2)))
        rng = Xoshiro(1)
        net = Network((2, 32, 32, 2), rng)
        train!(
            net,
            Float32.(U * (P .- mp)),
            Float32.((T .- mt) ./ st);
            n_round,
            n_batch,
            rate = 5.0f-3,
            rng,
        )
        return (w, c) -> vec(net(reshape(
            Float32.(U * (collect(reading(w, c)) .- mp)),
            2,
            1,
        ))) .*
            st .+
            mt
    end
    return (;
        formula = score(formula(few)),
        few = score(network(few, 3000, 25)),
        many = score(network(many, 400, 64)),
        n_few = length(few),
        n_many = length(many),
    )
end

include(joinpath(@__DIR__, "random_patients.jl"))

# --- 7.3, 7.4, and 8.4: image networks ----------------------------------------------------------------------------------------
const IMAGE_STEPS = [0, 10, 40, 150, 1000]
const IM = two_images(d, 3)

# --- 7.5: a network that learns from the scan itself, and one step with it (after Fang et al., 2021) -----------------------
const SCAN = Scan(FAN.n_v, FAN.n_c, FAN.R, FAN.half, 3, 0.5)
function measured()
    # The same random numbers in the same order as in `two_images`.
    gauss = noise_source(20261226 + 3)
    Y = zeros(FAN.n_c, FAN.n_v, 2)
    for k in 1:2, i in 1:FAN.n_v, c in 1:FAN.n_c
        l = cell_counts(S0[k:k, :], MU, i + 0.5 * (k - 1), c, 3)[1]
        Y[c, i, k] = l + sqrt(l) * gauss()
    end
    return Y
end

const FINE = 3 # as in Section 6
const E70 = map(k -> argmin(abs.(decode_vec(d.E) .- k)), (70.0, 140.0))
const MU_W = Tuple(MU[3][e] for e in E70)
allowed(F) = (G = max.(F, 0.0); G ./ sum(G; dims = 3))
by_list(im) = allowed(list_maps(im, V, LIST, MU_W))

function learn_from_scan()
    Y = measured()
    # CT images from every second angle: `o` = 1 for the odd angles and 2 for the even angles
    part(o) = map(1:2) do k
        P = [water_cm(k, Y[c, i, k]) for i in o:2:FAN.n_v, c in 1:FAN.n_c]
        im = fan_image(
            P,
            FAN.n_v ÷ 2,
            FAN.R,
            FAN.half,
            N_G,
            6.0,
            0.5 * (o - 1 + 0.5 * (k - 1)),
        )
        1000.0 .* (im .- 1.0)
    end
    odd, even = part(1), part(2)
    # Examples: the squares of one half, and the middle voxel of the other half. Flipped and turned images give more examples.
    turns = (
        identity,
        a -> reverse(a; dims = 1),
        a -> reverse(a; dims = 2),
        reverse,
        permutedims,
        a -> reverse(permutedims(a); dims = 1),
        a -> reverse(permutedims(a); dims = 2),
        a -> reverse(permutedims(a)),
    )
    body = findall(<(5.7), DIST)
    n = (2 * REACH + 1)^2
    middle = [(n + 1) ÷ 2, n + (n + 1) ÷ 2]
    X, T = Matrix{Float32}[], Matrix{Float32}[]
    for t in turns, (a, b) in ((odd, even), (even, odd))
        Q = squares(map(t, a), REACH)[:, body]
        push!(X, 3.0f0 .* Q)
        push!(
            T,
            squares(map(t, b), 0)[:, body] .- Q[middle, :],
        ) # the correction of the middle voxel
    end
    rng = Xoshiro(3)
    net = Network((2 * n, 24, 24, 2), rng)
    net.W[end] .= 0.0f0 # at the start, no correction
    train!(
        net,
        reduce(hcat, X),
        reduce(hcat, T);
        n_round = 200,
        n_batch = 256,
        rate = 3.0f-3,
        rng,
    )
    clean(im) = begin
        Q = squares(im, REACH)
        out = net(3.0f0 .* Q) .+ Q[middle, :]
        [[DIST[v] < 5.7 ? 300.0 * out[k, v] : im[k][v] for v in 1:N_G^2] for k in 1:2]
    end
    a, b = clean(odd), clean(even)
    learned = [reshape((a[k] .+ b[k]) ./ 2.0, N_G, N_G) for k in 1:2]
    from_odd = [reshape(a[k], N_G, N_G) for k in 1:2]
    return (; Y, odd, even, from_odd, learned, numbers = n_numbers(net))
end

# --- run everything -----------------------------------------------------------------------------------------------------
const START = time()
note(s) = println(rpad(s, 44), round(time() - START; digits = 1), " s")
const RAY = ray_network()
const RAY_TEST = ray_test()
note("rays")
const SETS = [training_set(c) for c in (0.5, 1.0, 0.9, 0.1)]
note("simulated patients")

const KEPT = Dict{Int, Any}()
watch(step, net) = step in IMAGE_STEPS && (KEPT[step] = image_maps(net, IM, REACH))
const JOBS = [
    Threads.@spawn(train_image_network(SETS[1], 1:2; watch)),
    Threads.@spawn(train_image_network(SETS[2], 1:2)),
    Threads.@spawn(train_image_network(SETS[1], 1:1)),
    Threads.@spawn(train_image_network(SETS[3], 1:1)),
    Threads.@spawn(train_image_network(SETS[4], 1:1)),
]
const SELF = learn_from_scan()
const NETS = map(fetch, JOBS)
note("networks")
const MAPS = [image_maps(n.net, i < 3 ? IM : IM[1:1], REACH) for (i, n) in enumerate(NETS)]

const FROM_ODD, FROM_EVEN, FROM_LEARNED = map(by_list, (SELF.odd, SELF.even, SELF.learned))
const BETA = 100.0
const LEARNED_STEP = let
    n = FINE * N_G
    place(v) = (div(mod(v - 1, n), FINE) + 1, div(div(v - 1, n), FINE) + 1)
    F = [FROM_LEARNED[place(v)..., m] for m in 1:5, v in 1:n^2]
    g = Grid(n, n, 12.0 / n)
    out = one_step(
        F,
        all_lengths(SCAN, g),
        SELF.Y,
        S,
        M,
        zeros(n, n, 2),
        LIST,
        BETA,
        SCAN,
        g;
        n_round = 30,
        n_part = 12,
        keep = [30],
        target = F,
    )[1][end]
    A = zeros(N_G, N_G, 5)
    for v in 1:n^2, m in 1:5
        A[place(v)..., m] += out[m, v] / FINE^2
    end
    A
end
note("one step")

function report(name, F)
    print(rpad(name, 22))
    for (label, x, y) in (
            ("calcium", 2.5375, 0.0),
            ("iodine", -2.5375, 0.0),
            ("fatty", 0.0, 3.0),
            ("water", 0.0, -2.8),
        )
        r = [
            I
            for I in CartesianIndices((N_G, N_G))
            if hypot(voxel_cm(I[1]) - x, voxel_cm(I[2]) - y) < 1.1
        ]
        print(" | ", label)
        for m in (2, 4, 5)
            a, sd = spread(F[:, :, m], r)
            print(" ", round(a; digits = 3), "±", round(sd; digits = 3))
        end
    end
    println()
    return nothing
end
println(
    "regions list fat, contrast, calcium; numbers per image network ",
    n_numbers(NETS[1].net),
    ", examples ",
    NETS[1].examples,
)
for s in IMAGE_STEPS
    report("step $s", KEPT[s])
end
for (name, F) in zip(
        (
            "80 and 140 kVp",
            "never saw contrast",
            "80 kVp, half",
            "80 kVp, 9 of 10 Ca",
            "80 kVp, 1 of 10 Ca",
        ),
        MAPS,
    )
    report(name, F)
end
report("list, odd angles", FROM_ODD)
report("list, learned images", FROM_LEARNED)
report("one step, learned", LEARNED_STEP)
println(
    "rays, cm of water and calcium inside, then beyond: ",
    map(v -> v isa Vector ? round.(v; digits = 4) : v, RAY_TEST),
)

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
pack(F) = encode(F[:, :, 2:5])
short(x) = round(x; sigdigits = 7)
open(joinpath(ROOT, "data", "learning.jl"), "w") do io
    println(
        io,
        "(ray = (plates = ",
        RAY.plates,
        ", scale = ",
        map(short, RAY.scale),
        ", steps = ",
        RAY.steps,
        ",",
    )
    println(
        io,
        "kept = [",
        join(
            [
                repr((short.(a), short.(b), short.(c), short(e)))
                for (a, b, c, e) in RAY.kept
            ],
            ",\n",
        ),
        "]),",
    )
    println(io, "ray_test = ", map(v -> v isa Vector ? short.(v) : v, RAY_TEST), ",")
    println(
        io,
        "steps = ",
        IMAGE_STEPS,
        ", patients = ",
        N_PATIENT,
        ", examples = ",
        NETS[1].examples,
        ", batch = 256, numbers = ",
        n_numbers(NETS[1].net),
        ", numbers_self = ",
        SELF.numbers,
        ",",
    )
    println(io, "rounds = ", repr(Tuple(pack(KEPT[s]) for s in IMAGE_STEPS)), ",")
    println(io, "samples = ", repr(Tuple(pack(SETS[1][n][2]) for n in 1:3)), ",")
    println(
        io,
        "both = ",
        repr(pack(MAPS[1])),
        ",\nno_contrast = ",
        repr(pack(MAPS[2])),
        ",",
    )
    println(io, "one_scan = ", repr(Tuple(pack(F) for F in MAPS[3:5])), ",")
    println(
        io,
        "odd = ",
        repr(pack(FROM_ODD)),
        ",\neven = ",
        repr(pack(FROM_EVEN)),
        ",\nlearned = ",
        repr(pack(FROM_LEARNED)),
        ",\nstep = ",
        repr(pack(LEARNED_STEP)),
        ")",
    )
end
note(
    "data/learning.jl $(round(Int, filesize(joinpath(ROOT, "data", "learning.jl")) / 1024)) KB",
)
