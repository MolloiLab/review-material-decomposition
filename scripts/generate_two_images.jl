# Section 7.5: the two images of one slice for Animation 7.4 (Noise2Noise).
#
#   julia --startup-file=no --project=. scripts/generate_two_images.jl
#
# This runs only the part of generate_learning.jl that learns from the scan itself, and it gives the same networks. It writes
# the 80 kVp readings of every angle (cm of water), the output of the network for the image of the odd angles, and the
# average of its outputs for both images, and the standard deviations from streaks and from photon noise to data/two_images.jl, which the notebook reads.

let text = read(joinpath(@__DIR__, "generate_learning.jl"), String)
    include_string(
        Main,
        first(split(text, "# --- run everything")),
        joinpath(@__DIR__, "generate_learning.jl"),
    )
end

const SELF = learn_from_scan()
const ABC = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
# Two letters per number, for numbers from `low` to `high`.
function encode(M, low, high)
    io = IOBuffer()
    for v in M
        q = clamp(round(Int, 4095.0 * (v - low) / (high - low)), 0, 4095)
        print(io, ABC[(q >> 6) + 1], ABC[(q & 63) + 1])
    end
    return String(take!(io))
end
const READINGS = [water_cm(1, SELF.Y[c, i, 1]) for i in 1:FAN.n_v, c in 1:FAN.n_c]
# The odd image without photon noise contains only the streaks. Its difference from the measured odd image is the photon noise.
const CLEAN = [
    water_cm(1, cell_counts(S0[1:1, :], MU, Float64(i), c, 3)[1])
    for i in 1:FAN.n_v, c in 1:FAN.n_c
]
odd_image(P) = 1000.0 .*
    (fan_image(P[1:2:end, :], FAN.n_v ÷ 2, FAN.R, FAN.half, N_G, 6.0) .- 1.0)
const WATER = [
    I
    for I in CartesianIndices((N_G, N_G))
    if hypot(voxel_cm(I[1]), voxel_cm(I[2]) + 2.8) < 1.1
]
deviation(M) = round(Int, spread(M, WATER)[2])
const STREAKS = deviation(odd_image(CLEAN))
const PHOTONS = deviation(odd_image(READINGS) .- odd_image(CLEAN))
println("readings ", extrema(READINGS), ", images ", extrema(SELF.learned[1]))
open(joinpath(ROOT, "data", "two_images.jl"), "w") do io
    println(io, "(readings = ", repr(encode(READINGS, -1.0, 15.0)), ",")
    println(io, "output = ", repr(encode(SELF.from_odd[1], -1500.0, 2500.0)), ",")
    println(io, "learned = ", repr(encode(SELF.learned[1], -1500.0, 2500.0)), ",")
    println(io, "streaks = ", STREAKS, ", photons = ", PHOTONS, ")")
end
