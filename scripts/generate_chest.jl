# The chest of the review: one slice of the adult male XCAT phantom, scanned in the same way as the water disk.
#
#   julia --startup-file=no -t 8 --project=. scripts/generate_chest.jl
#
# The blood holds 12 mg/mL of iodine, and a calcified plaque (5% calcium mineral by volume, 159 mg/mL, in soft tissue) lies
# on the wall of the descending aorta. These are the concentrations of the two rods in the disk. Every tissue keeps the attenuation of its own
# XCAT material. The result is written to data/chest.jl, which the notebook reads.
#
# The phantom and the scan are in chest_scan.jl.

include(joinpath(@__DIR__, "chest_scan.jl"))

const COUNTS = scan()

kvp = kvp_images(COUNTS)

# Every ray solved for water and iodine, then two maps and two images at one energy.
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
