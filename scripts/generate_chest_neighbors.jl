# Section 9: the ordered list with neighbors on the two kVp images of the chest, around the aorta.
#
#   julia --startup-file=no -t 12 --project=. scripts/generate_chest_neighbors.jl
#
# The scan is the one of generate_one_step_chest.jl, in which no ray is measured twice. The method is the image-domain method of
# generate_comparison.jl. The result is written to data/chest_neighbors.jl, which the notebook reads.

include(joinpath(@__DIR__, "chest_scan.jl"))
include(joinpath(@__DIR__, "notebook_cells.jl"))
foreach(take, [:SEC3B_DATA, :kev_corners, :list_smooth, :LIST, :spread])

const IM = kvp_images(scan(; shift = 0.5); shift = 0.5)
const CORNERS = let v = include(joinpath(ROOT, "data", "learning_chest.jl")).corners
    [Tuple(v[m, :]) for m in 1:5]
end
inside(l) = [
    I
    for I in findall(==(l), label)
    if all(label[I + CartesianIndex(a, b)] == l for a in -2:2, b in -2:2)
]
from_aorta(I) = hypot(
    (I[1] - 0.5 - GRID.nx / 2) * GRID.h - AORTA.x,
    (I[2] - 0.5 - GRID.ny / 2) * GRID.h - AORTA.y,
)
const HEART = inside(findfirst(==("ncat_heart"), NAMES))
const MAPS = last(list_smooth(
    IM,
    CORNERS,
    LIST,
    kev_corners(SEC3B_DATA)[2],
    30.0,
    12;
    flat = HEART,
))

for (name, region) in (
        ("aorta", [I for I in inside(BLOOD) if from_aorta(I) < AORTA_R]),
        ("plaque", inside(10)),
    )
    println(
        name,
        "  contrast ",
        spread(MAPS[:, :, 4], region),
        "  calcium ",
        spread(MAPS[:, :, 5], region),
    )
end

# Only the voxels around the aorta are stored.
const I0 = argmin([abs((i - 0.5 - GRID.nx / 2) * GRID.h - AORTA.x) for i in 1:(GRID.nx)])
const J0 = argmin([abs((j - 0.5 - GRID.ny / 2) * GRID.h - AORTA.y) for j in 1:(GRID.ny)])
const BOX = (I0 - 24):(I0 + 24), (J0 - 24):(J0 + 24)
open(joinpath(ROOT, "data", "chest_neighbors.jl"), "w") do io
    text = IOBuffer()
    for v in MAPS[BOX..., 2:5]
        q = clamp(round(Int, 4095.0 * v), 0, 4095)
        print(text, ABC[(q >> 6) + 1], ABC[(q & 63) + 1])
    end
    println(
        io,
        "(columns = ",
        BOX[1],
        ", rows = ",
        BOX[2],
        ", maps = ",
        repr(String(take!(text))),
        ")",
    )
end
