# Reproducible physics simulation & data generator for Sections 3 and 4
# of material_decomposition.jl.
#
# Runs real BasisSimulator.jl + XrayAttenuation.jl + CTData fan-beam projections,
# damped Newton-Raphson Poisson maximum-likelihood solvers (DECT & 4-bin PCCT),
# and FDK reconstructions, then writes pure-Julia literal NamedTuple files into
# data/ so material_decomposition.jl opens in seconds and every @bind figure
# compiles to WasmGC via Snapshot.jl + WasmTarget.
#
# Usage (from repository root):
#   julia --startup-file=no --project=. scripts/generate_data.jl

using LinearAlgebra: Diagonal, cholesky, diag, dot, inv
using Statistics: mean, std
import BasisSimulator as BS

# One scan protocol for every section, so that methods can be compared on equal terms (Section 9).
const PROTOCOL = (
    photons_per_ray = 3.0e6, # detected air-ray photons per ray, summed over all channels
    sad_cm = 59.5,           # X-ray source to isocenter (SOMATOM Force)
    sdd_cm = 108.56,         # X-ray source to detector (SOMATOM Force)
    fov_cm = 35.0,
)

# "Calcium" is calcium mineral (hydroxyapatite), the form that calcium takes in bone and plaque. Densities (g/cm^3) of the
# pure basis materials, used for volume conservation: a voxel with mineral density c and iodine density i holds the
# water volume fraction 1 - c / 3.18 - i / 4.93, so that all fractions add up to 1.
const CALCIUM = BS.XA.Materials.hydroxyapatite
const RHO_CA = 3.18
const RHO_I = 4.93

const DATA_DIR = normpath(joinpath(@__DIR__, "..", "data"))
mkpath(DATA_DIR)

function downsample2(M::AbstractMatrix{<:Real})::Matrix{Float64}
    nx, ny = size(M)
    nx2 = nx ÷ 2
    ny2 = ny ÷ 2
    out = Matrix{Float64}(undef, nx2, ny2)
    for j in 1:ny2
        j0 = 2 * j - 1
        for i in 1:nx2
            i0 = 2 * i - 1
            out[i, j] = 0.25 *
                (
                    Float64(M[i0, j0]) +
                        Float64(M[i0 + 1, j0]) +
                        Float64(M[i0, j0 + 1]) +
                        Float64(M[i0 + 1, j0 + 1])
                )
        end
    end
    return out
end

function encode_mat12(
    M::AbstractMatrix{<:Real};
    vmin::Float64 = Float64(minimum(M)),
    vmax::Float64 = Float64(maximum(M)),
)
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
    nx, ny = size(M)
    n = nx * ny
    buf = Vector{UInt8}(undef, 2 * n)
    inv_span = 4095.0 / max(vmax - vmin, 1.0e-12)
    for i in 1:n
        q = clamp(round(Int, (Float64(M[i]) - vmin) * inv_span), 0, 4095)
        buf[2 * i - 1] = codeunit(alphabet, (q >> 6) + 1)
        buf[2 * i] = codeunit(alphabet, (q & 63) + 1)
    end
    return (nx = nx, ny = ny, vmin = vmin, vmax = vmax, s = String(buf))
end

encode_mat12(M::AbstractMatrix{<:Real}, vmin::Float64, vmax::Float64) = encode_mat12(
    M;
    vmin = vmin,
    vmax = vmax,
)

function encode_vec18(v::AbstractVector{<:Real})
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
    n = length(v)
    vmin = Float64(minimum(v))
    vmax = Float64(maximum(v))
    if !(vmax > vmin)
        vmax = vmin + 1.0
    end
    buf = Vector{UInt8}(undef, 3 * n)
    inv_span = 262143.0 / (vmax - vmin)
    for i in 1:n
        q = clamp(round(Int, (Float64(v[i]) - vmin) * inv_span), 0, 262143)
        buf[3 * i - 2] = codeunit(alphabet, ((q >> 12) & 63) + 1)
        buf[3 * i - 1] = codeunit(alphabet, ((q >> 6) & 63) + 1)
        buf[3 * i] = codeunit(alphabet, (q & 63) + 1)
    end
    return (n = n, vmin = vmin, vmax = vmax, s = String(buf))
end

function encode_mat18(M::AbstractMatrix{<:Real})
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"
    nx, ny = size(M)
    n = nx * ny
    vmin = Float64(minimum(M))
    vmax = Float64(maximum(M))
    if !(vmax > vmin)
        vmax = vmin + 1.0
    end
    buf = Vector{UInt8}(undef, 3 * n)
    inv_span = 262143.0 / (vmax - vmin)
    for i in 1:n
        q = clamp(round(Int, (Float64(M[i]) - vmin) * inv_span), 0, 262143)
        buf[3 * i - 2] = codeunit(alphabet, ((q >> 12) & 63) + 1)
        buf[3 * i - 1] = codeunit(alphabet, ((q >> 6) & 63) + 1)
        buf[3 * i] = codeunit(alphabet, (q & 63) + 1)
    end
    return (nx = nx, ny = ny, vmin = vmin, vmax = vmax, s = String(buf))
end

make_bakeable(x::Union{Bool, Int, Float64, String}) = x
make_bakeable(v::AbstractVector{<:Real}) = encode_vec18(v)
make_bakeable(m::AbstractMatrix{<:Real}) = encode_mat18(m)
make_bakeable(t::Tuple) = map(make_bakeable, t)
function make_bakeable(nt::NamedTuple)
    ks = keys(nt)
    vals = map(k -> make_bakeable(getfield(nt, k)), ks)
    return NamedTuple{ks}(vals)
end

function is_bakeable_const(v)::Bool
    v isa Union{Bool, Int, Float64, String} && return true
    v isa Tuple && return all(is_bakeable_const, v)
    v isa NamedTuple && return all(is_bakeable_const, values(v))
    return false
end

function write_jl_literal(io::IO, v::Vector{Vector{Float64}})
    print(io, "Vector{Float64}[")
    for (i, x) in enumerate(v)
        i > 1 && print(io, ", ")
        write_jl_literal(io, x)
    end
    print(io, "]")
end

function write_jl_literal(io::IO, x::Float64)
    if !isfinite(x)
        print(io, "0.0")
    else
        print(io, repr(round(x; sigdigits = 8)))
    end
end
write_jl_literal(io::IO, x::Int) = print(io, x)
write_jl_literal(io::IO, x::Bool) = print(io, x ? "true" : "false")
write_jl_literal(io::IO, x::String) = show(io, x)

function write_jl_literal(io::IO, x::Tuple)
    print(io, "(")
    for (i, v) in enumerate(x)
        i > 1 && print(io, ", ")
        write_jl_literal(io, v)
    end
    length(x) == 1 && print(io, ",")
    print(io, ")")
end

function write_jl_literal(io::IO, x::NamedTuple)
    print(io, "(")
    ks = keys(x)
    for (i, k) in enumerate(ks)
        i > 1 && print(io, ", ")
        print(io, k, " = ")
        write_jl_literal(io, getfield(x, k))
    end
    length(ks) == 1 && print(io, ",")
    print(io, ")")
end

function write_jl_literal(io::IO, v::Vector{Float64})
    print(io, "Float64[")
    for (i, x) in enumerate(v)
        i > 1 && print(io, ", ")
        write_jl_literal(io, x)
    end
    print(io, "]")
end

function write_jl_literal(io::IO, v::Vector{Int})
    print(io, "Int[")
    for (i, x) in enumerate(v)
        i > 1 && print(io, ", ")
        write_jl_literal(io, x)
    end
    print(io, "]")
end

function write_jl_literal(io::IO, v::Vector{String})
    print(io, "String[")
    for (i, x) in enumerate(v)
        i > 1 && print(io, ", ")
        write_jl_literal(io, x)
    end
    print(io, "]")
end

function write_jl_literal(io::IO, m::Matrix{Float64})
    nr, nc = size(m)
    print(io, "Float64[")
    for i in 1:nr
        i > 1 && print(io, "; ")
        for j in 1:nc
            j > 1 && print(io, " ")
            write_jl_literal(io, m[i, j])
        end
    end
    print(io, "]")
end

function write_data_file(name::String, val)
    baked = make_bakeable(val)
    @assert is_bakeable_const(baked) "Data file $(name) is not Snapshot _bakeable_const!"
    path = joinpath(DATA_DIR, name)
    open(path, "w") do io
        write_jl_literal(io, baked)
        println(io)
    end
    sz = filesize(path)
    println("Wrote ", name, " (", round(sz / 1024.0; digits = 1), " KB, bakeable=true)")
end

println("Computing Section 3 physics & phantoms...")

SEC3_PHYSICS = let
    E_grid = collect(20.0:0.5:140.0)
    nE = length(E_grid)

    mats = (
        water = BS.XA.Materials.water,
        adipose = BS.XA.Materials.adipose,
        muscle = BS.XA.Materials.muscle,
        bone = BS.XA.Materials.corticalbone,
        ca100 = BS.XA.Materials.gammex_472_ca100_0,
        ca200 = BS.XA.Materials.gammex_472_ca200_0,
        i10 = BS.XA.Materials.gammex_472_i10_0,
        i15 = BS.XA.Materials.gammex_472_i15_0,
        iodine_pure = BS.XA.Materials.iodine,
        gd_pure = BS.XA.Materials.gadolinium,
    )

    mu_curve(mat) = Float64[BS.compute_μ_at_energy(mat, e) for e in E_grid]
    mu_water = mu_curve(mats.water)
    mu_adipose = mu_curve(mats.adipose)
    mu_muscle = mu_curve(mats.muscle)
    mu_bone = mu_curve(mats.bone)
    mu_ca100 = mu_curve(mats.ca100)
    mu_ca200 = mu_curve(mats.ca200)
    mu_i10 = mu_curve(mats.i10)
    mu_i15 = mu_curve(mats.i15)
    # 10 mg/mL (0.01 g/cm^3) dilute iodine and gadolinium contrast basis curves for display.
    mu_i_10mg = Float64[
        0.01 * BS.compute_mass_μ_at_energy(mats.iodine_pure, e)
        for e in E_grid
    ]
    mu_gd_10mg = Float64[
        0.01 * BS.compute_mass_μ_at_energy(mats.gd_pure, e)
        for e in E_grid
    ]

    # Reference filtered clinical spectra interpolated onto E_grid.
    function interp_spectrum(
        E_src::Vector{Float64},
        S_src::Vector{Float64},
        E_dst::Vector{Float64},
    )
        out = zeros(Float64, length(E_dst))
        for (idx, e) in enumerate(E_dst)
            if e < E_src[1] || e > E_src[end]
                out[idx] = 0.0
            else
                j = clamp(searchsortedlast(E_src, e), 1, length(E_src) - 1)
                t = (e - E_src[j]) / max(E_src[j + 1] - E_src[j], 1.0e-9)
                out[idx] = (1.0 - t) * S_src[j] + t * S_src[j + 1]
            end
        end
        return out
    end

    E80_raw, S80_raw = BS.load_spectrum(80)
    E140_raw, S140_raw = BS.load_spectrum(140)
    E80_f, S80_f = BS.filter_spectrum(E80_raw, S80_raw; filters = [("aluminum", 3.0)])
    E140sn_f, S140sn_f = BS.filter_spectrum(
        E140_raw,
        S140_raw;
        filters = [("aluminum", 3.0), ("tin", 0.6)],
    )
    E140p_f, S140p_f = BS.filter_spectrum(
        E140_raw,
        S140_raw;
        filters = [("titanium", 0.9), ("aluminum", 3.0)],
    )

    s80 = interp_spectrum(E80_f, S80_f, E_grid)
    s140sn = interp_spectrum(E140sn_f, S140sn_f, E_grid)
    s140p = interp_spectrum(E140p_f, S140p_f, E_grid)

    # Normalize to the shared air-ray photon budget.
    I0_total = PROTOCOL.photons_per_ray
    dect_S = zeros(Float64, 2, nE)
    dect_S[1, :] .= (0.5 * I0_total / sum(s80)) .* s80
    dect_S[2, :] .= (0.5 * I0_total / sum(s140sn)) .* s140sn

    # 4-bin PCCT (NAEOTOM Alpha thresholds: 20-35, 35-55, 55-70, 70+ keV).
    bin_edges = [20.0, 35.0, 55.0, 70.0, 140.5]
    pcct_total = (I0_total / sum(s140p)) .* s140p
    pcct_S = zeros(Float64, 4, nE)
    for k in 1:4
        for e in 1:nE
            if E_grid[e] >= bin_edges[k] && E_grid[e] < bin_edges[k + 1]
                pcct_S[k, e] = pcct_total[e]
            end
        end
    end

    # Single-energy 120 kVp (SECT, K = 1) and Dual-Layer DECT (120 kVp, top/bottom scintillator layers, K = 2).
    E120_raw, S120_raw = BS.load_spectrum(120)
    E120_f, S120_f = BS.filter_spectrum(
        E120_raw,
        S120_raw;
        filters = [("aluminum", 3.0), ("titanium", 0.9)],
    )
    s120 = interp_spectrum(E120_f, S120_f, E_grid)
    sect_S = zeros(Float64, 1, nE)
    sect_S[1, :] .= (I0_total / sum(s120)) .* s120
    dl_S = zeros(Float64, 2, nE)
    for e in 1:nE
        # Physical top-layer thin YOS absorption fraction vs. bottom-layer thick GOS absorption.
        ee = E_grid[e]
        abs_top = 1.0 - exp(-0.85 * (55.0 / ee)^2.7)
        abs_bot = (1.0 - abs_top) * (1.0 - exp(-4.5 * (55.0 / ee)^2.7))
        dl_S[1, e] = sect_S[1, e] * abs_top
        dl_S[2, e] = sect_S[1, e] * abs_bot
    end
    dl_scale = I0_total / max(sum(dl_S), 1.0e-9)
    dl_S .*= dl_scale

    (;
        E_grid,
        mu_water,
        mu_adipose,
        mu_muscle,
        mu_bone,
        mu_ca100,
        mu_ca200,
        mu_i10,
        mu_i15,
        mu_i_10mg,
        mu_gd_10mg,
        dect_S,
        dl_S,
        pcct_S,
        sect_S,
        bin_edges,
        I0_total,
        mean_E80 = BS.spectrum_mean_energy(E80_f, S80_f),
        mean_E140sn = BS.spectrum_mean_energy(E140sn_f, S140sn_f),
        mean_E140p = BS.spectrum_mean_energy(E140p_f, S140p_f),
    )
end

REF_PHANTOMS = let
    n_xy = 256
    fov_cm = PROTOCOL.fov_cm
    dx_cm = fov_cm / Float64(n_xy)

    # 1. Quantitative calibration phantom: Gammex 472 (256 x 256, 35 cm FOV).
    gammex = BS.create_gammex_472(;
        n_voxels = n_xy,
        n_slices = 1,
        fov_cm = fov_cm,
        z_cm = 0.4,
    )
    g_mask = gammex.mask[:, :, 1]
    mu_w70 = BS.compute_μ_at_energy(BS.XA.Materials.water, 70.0)
    g_mu70 = Float64.(BS.compute_μ(gammex, 70.0)[:, :, 1])
    g_hu70 = 1000.0 .* (g_mu70 ./ mu_w70 .- 1.0)

    # Composition maps of the simulated phantom: every rod is an ideal mixture of water and its pure element, with
    # volume fractions that add up to 1. The real Gammex rods hold calcium as a carbonate in resin and attenuate more;
    # Figure 3A shows the real rod materials. (0-based mask IDs: 10..16 = Ca, 20..26 = I).
    g_f_water = zeros(Float64, n_xy, n_xy)
    g_ca_mgml = zeros(Float64, n_xy, n_xy)
    g_i_mgml = zeros(Float64, n_xy, n_xy)
    ca_map = Dict(
        10 => 50.0,
        11 => 100.0,
        12 => 200.0,
        13 => 300.0,
        14 => 400.0,
        15 => 500.0,
        16 => 600.0,
    )
    i_map = Dict(
        20 => 2.0,
        21 => 2.5,
        22 => 5.0,
        23 => 7.5,
        24 => 10.0,
        25 => 15.0,
        26 => 20.0,
    )

    for j in 1:n_xy, i in 1:n_xy
        id = Int(g_mask[i, j])
        if id == 3 || id == 4
            g_f_water[i, j] = 1.0
        elseif haskey(ca_map, id)
            g_f_water[i, j] = 1.0 - 0.001 * ca_map[id] / RHO_CA
            g_ca_mgml[i, j] = ca_map[id]
        elseif haskey(i_map, id)
            g_f_water[i, j] = 1.0 - 0.001 * i_map[id] / RHO_I
            g_i_mgml[i, j] = i_map[id]
        end
    end

    # Precompute center-view fan-beam path lengths across Gammex 472 for interactive Figure 3B.
    sad_cm = PROTOCOL.sad_cm
    sdd_cm = PROTOCOL.sdd_cm
    n_det = 256
    det_span_rad = 0.56
    ray_angles = collect(range(-0.5 * det_span_rad, 0.5 * det_span_rad; length = n_det))
    A_water = zeros(Float64, n_det)
    A_ca_g = zeros(Float64, n_det)
    A_i_g = zeros(Float64, n_det)
    n_steps = 400
    ds_cm = 42.0 / Float64(n_steps)
    src_x = 0.0
    src_y = sad_cm

    for k in 1:n_det
        ang = ray_angles[k]
        dir_x = sin(ang)
        dir_y = -cos(ang)
        s0 = sad_cm - 21.0
        sw = 0.0
        sca = 0.0
        si = 0.0
        for st in 1:n_steps
            s = s0 + (Float64(st) - 0.5) * ds_cm
            px = src_x + s * dir_x
            py = src_y + s * dir_y
            ix = round(Int, (px + 0.5 * fov_cm) / dx_cm + 0.5)
            iy = round(Int, (py + 0.5 * fov_cm) / dx_cm + 0.5)
            if 1 <= ix <= n_xy && 1 <= iy <= n_xy
                sw += g_f_water[ix, iy] * ds_cm
                sca += (g_ca_mgml[ix, iy] / 1000.0) * ds_cm
                si += (g_i_mgml[ix, iy] / 1000.0) * ds_cm
            end
        end
        A_water[k] = sw
        A_ca_g[k] = sca
        A_i_g[k] = si
    end

    # 2. Anatomical chest phantom: XCAT 1.0 adult male chest slab resampled onto 256 x 256 (35 cm FOV).
    xcat_raw = BS.load_xcat_male_slab()
    xm_raw = xcat_raw.mask[:, :, 1]
    nx_r, ny_r = size(xm_raw)
    vx_r, vy_r, _ = xcat_raw.voxel_size_cm
    x_mask = zeros(UInt8, n_xy, n_xy)
    x_mu70 = fill(Float64(BS.compute_μ_at_energy(BS.XA.Materials.air, 70.0)), n_xy, n_xy)
    # Substitute arterial-phase iodinated blood (10 mg/mL) for label 7 (blood) so VNC/iodine maps apply directly.
    x_mats = copy(xcat_raw.materials)
    x_mats[7] = BS.XA.Materials.ncat_blood_with_1_0pct_iodine
    mu_lookup = Dict(k => BS.compute_μ_at_energy(m, 70.0) for (k, m) in x_mats)

    for j in 1:n_xy, i in 1:n_xy
        wx = (Float64(i) - 0.5 * Float64(n_xy + 1)) * dx_cm
        wy = (Float64(j) - 0.5 * Float64(n_xy + 1)) * dx_cm
        ir = round(Int, wx / vx_r + 0.5 * Float64(nx_r + 1))
        jr = round(Int, wy / vy_r + 0.5 * Float64(ny_r + 1))
        if 1 <= ir <= nx_r && 1 <= jr <= ny_r
            lbl = xm_raw[ir, jr]
            x_mask[i, j] = lbl
            if lbl > 0 && haskey(mu_lookup, Int(lbl))
                x_mu70[i, j] = mu_lookup[Int(lbl)]
            end
        end
    end
    x_hu70 = 1000.0 .* (x_mu70 ./ mu_w70 .- 1.0)

    # Identify exact coordinates of the HU-matched pair (0-based IDs: Ca 100 mg/mL = 11, I 15 mg/mL = 25).
    rod_center(id::Int) = begin
        pts = findall(==(UInt8(id)), g_mask)
        cx = (sum(p[1] for p in pts) / length(pts) - 0.5 * Float64(n_xy + 1)) * dx_cm
        cy = (sum(p[2] for p in pts) / length(pts) - 0.5 * Float64(n_xy + 1)) * dx_cm
        (cx, cy)
    end

    (;
        n_xy,
        fov_cm,
        dx_cm,
        gammex,
        g_mask,
        g_hu70,
        g_f_water,
        g_ca_mgml,
        g_i_mgml,
        x_mask,
        x_hu70,
        x_mats,
        sad_cm,
        sdd_cm,
        ray_angles,
        A_water,
        A_ca_g,
        A_i_g,
        ca100_xy = rod_center(11),
        i15_xy = rod_center(25),
    )
end

SEC3A_DATA = let
    ph = REF_PHANTOMS
    p = SEC3_PHYSICS
    mask_e = p.E_grid .>= 40.0
    Ee = Float64.(p.E_grid[mask_e])
    hu_of(mu_v) = Float64.(1000.0 .* (mu_v[mask_e] ./ p.mu_water[mask_e] .- 1.0))
    (
        fov_cm = ph.fov_cm,
        n_xy = ph.n_xy,
        g_hu70 = encode_mat12(ph.g_hu70, -1024.0, 1800.0),
        x_hu70 = encode_mat12(ph.x_hu70, -1024.0, 1800.0),
        ca100_xy = (Float64(ph.ca100_xy[1]), Float64(ph.ca100_xy[2])),
        i15_xy = (Float64(ph.i15_xy[1]), Float64(ph.i15_xy[2])),
        Ee = Ee,
        hu_ca100 = hu_of(p.mu_ca100),
        hu_i15 = hu_of(p.mu_i15),
        hu_i10 = hu_of(p.mu_i10),
        hu_adip = hu_of(p.mu_adipose),
    )
end
write_data_file("sec3a.jl", SEC3A_DATA)

SEC3B_DATA = let
    ph = REF_PHANTOMS
    p = SEC3_PHYSICS
    E = p.E_grid
    mu_ca_mass = Float64[BS.compute_mass_μ_at_energy(CALCIUM, e) for e in E]
    mu_i_mass = Float64[BS.compute_mass_μ_at_energy(BS.XA.Materials.iodine, e) for e in E]
    (;
        E = E,
        mu_water = p.mu_water,
        mu_bone = p.mu_bone,
        mu_i_10mg = p.mu_i_10mg,
        mu_gd_10mg = p.mu_gd_10mg,
        mu_ca_mass = mu_ca_mass,
        rho_ca = RHO_CA,
        mu_fat = Float64[BS.compute_μ_at_energy(BS.XA.Materials.basis_lipid, e) for e in E],
        mu_i_mass = mu_i_mass,
        dect_S = p.dect_S,
        dl_S = p.dl_S,
        pcct_S = p.pcct_S,
        sect_S = p.sect_S,
        sad_cm = ph.sad_cm,
        sdd_cm = ph.sdd_cm,
        ray_angles = ph.ray_angles,
        A_water = ph.A_water,
        A_ca_g = ph.A_ca_g,
        A_i_g = ph.A_i_g,
    )
end

write_data_file("sec3b.jl", SEC3B_DATA)

SEC3C_DATA = let
    ph = REF_PHANTOMS
    p = SEC3_PHYSICS
    # Exact Cramér-Rao Fisher covariance across 3 scanner architectures (Dual-Layer, Dual-Source 80/140Sn, 4-Bin PCCT).
    E = p.E_grid
    nE = length(E)
    Aw_ref = 20.0
    Ai_ref = 0.02
    f1 = p.mu_water
    f2 = p.mu_i_10mg

    function fisher_cov(S_mat::Matrix{Float64})
        K = size(S_mat, 1)
        trans = Float64[exp(-(Aw_ref * f1[e] + (Ai_ref / 0.01) * f2[e])) for e in 1:nE]
        J = zeros(Float64, K, 2)
        lam = zeros(Float64, K)
        for k in 1:K, e in 1:nE
            w = S_mat[k, e] * trans[e]
            lam[k] += w
            J[k, 1] -= w * f1[e]
            J[k, 2] -= w * f2[e]
        end
        F = J' * Diagonal(1.0 ./ max.(lam, 1.0)) * J
        C = inv(F)
        return 0.5 .* (C .+ C')
    end

    # Fixed factor (cm^-2) that carries the path-length covariance to an illustrative voxel-level scale. It is the
    # same for all three systems, so the ratios between them and the correlations do not depend on it.
    scale_px = 0.053
    cov_dl = scale_px .* fisher_cov(p.dl_S)
    cov_ds = scale_px .* fisher_cov(p.dect_S)
    cov_pcct = scale_px .* fisher_cov(p.pcct_S)
    rho_dl = cov_dl[1, 2] / sqrt(cov_dl[1, 1] * cov_dl[2, 2])
    rho_ds = cov_ds[1, 2] / sqrt(cov_ds[1, 1] * cov_ds[2, 2])
    rho_pcct = cov_pcct[1, 2] / sqrt(cov_pcct[1, 1] * cov_pcct[2, 2])

    function sample_cloud(C::Matrix{Float64}, seed::UInt64)
        L = cholesky(C).L
        n_pts = 320
        dw = Vector{Float64}(undef, n_pts)
        di = Vector{Float64}(undef, n_pts)
        st = seed
        for idx in 1:n_pts
            st = st * UInt64(6364136223846793005) + UInt64(1442695040888963407)
            u1 = max(
                Float64((st >> 11) & UInt64(0x001fffffffffffff)) / 9007199254740992.0,
                1.0e-12,
            )
            st = st * UInt64(6364136223846793005) + UInt64(1442695040888963407)
            u2 = Float64((st >> 11) & UInt64(0x001fffffffffffff)) / 9007199254740992.0
            z1 = sqrt(-2.0 * log(u1)) * cos(2.0 * pi * u2)
            z2 = sqrt(-2.0 * log(u1)) * sin(2.0 * pi * u2)
            v = L * [z1, z2]
            dw[idx] = v[1]
            di[idx] = 10.0 * v[2]
        end
        return (dw, di)
    end
    dw_dl, di_dl = sample_cloud(cov_dl, UInt64(111222333))
    dw_ds, di_ds = sample_cloud(cov_ds, UInt64(135792468))
    dw_pcct, di_pcct = sample_cloud(cov_pcct, UInt64(246813579))

    (;
        fov_cm = ph.fov_cm,
        w_mat = encode_mat12(
            downsample2(downsample2(ph.g_f_water));
            vmin = 0.0,
            vmax = 1.0,
        ),
        ca_mat = encode_mat12(
            downsample2(downsample2(ph.g_ca_mgml));
            vmin = 0.0,
            vmax = 600.0,
        ),
        io_mat = encode_mat12(
            downsample2(downsample2(ph.g_i_mgml));
            vmin = 0.0,
            vmax = 20.0,
        ),
        dw_dl = dw_dl,
        di_dl = di_dl,
        dw_ds = dw_ds,
        di_ds = di_ds,
        dw_pcct = dw_pcct,
        di_pcct = di_pcct,
        rho_dl = rho_dl,
        rho_ds = rho_ds,
        rho_pcct = rho_pcct,
        sig_i = Float64[
            10.0 * sqrt(cov_dl[2, 2]),
            10.0 * sqrt(cov_ds[2, 2]),
            10.0 * sqrt(cov_pcct[2, 2]),
        ],
        sig_w_pct = Float64[
            100.0 * sqrt(cov_dl[1, 1]),
            100.0 * sqrt(cov_ds[1, 1]),
            100.0 * sqrt(cov_pcct[1, 1]),
        ],
    )
end

write_data_file("sec3c.jl", SEC3C_DATA)

println("Computing Section 4 fan-beam projections & ML solvers...")

SEC4_DATA = let
    ph = REF_PHANTOMS
    n_xy = ph.n_xy
    fov_cm = ph.fov_cm
    g_mask = ph.g_mask

    # Untruncated single-slice fan-beam geometry (384 detector channels, 240 views, 35 cm FOV).
    sc = BS.EICTScanner(
        BS.SOMATOM_FORCE;
        detector_rows = 1,
        detector_cols = 384,
        detector_col_size = 2.0 * BS.SOMATOM_FORCE.detector_col_size,
    )
    geom = BS.CTGeometry(sc; n_angles = 240, fov_cm = fov_cm, z_cm = 0.4, n_rows = 1)

    # Exact 3D single-slice basis maps for Gammex 472 (water volume fraction, Ca g/cm^3, contrast g/cm^3).
    f_w = Float32.(reshape(ph.g_f_water, n_xy, n_xy, 1))
    rho_ca = Float32.(reshape(ph.g_ca_mgml ./ 1000.0, n_xy, n_xy, 1))
    rho_c = Float32.(reshape(ph.g_i_mgml ./ 1000.0, n_xy, n_xy, 1))

    Aw_proj = BS.dd_forward_project(f_w, geom)
    Aca_proj = BS.dd_forward_project(rho_ca, geom)
    Ac_proj = BS.dd_forward_project(rho_c, geom)
    n_det, _, n_ang = size(Aw_proj)

    # 2 keV spectral quadrature grid (61 bins, matching 0.5 keV to <1e-5 while keeping ML sub-second).
    E_q = collect(20.0:2.0:140.0)
    nE = length(E_q)
    function interp_q(
        E_src::Vector{Float64},
        S_src::Vector{Float64},
        E_dst::Vector{Float64},
    )
        out = zeros(Float64, length(E_dst))
        for (idx, e) in enumerate(E_dst)
            if e >= E_src[1] && e <= E_src[end]
                j = clamp(searchsortedlast(E_src, e), 1, length(E_src) - 1)
                t = (e - E_src[j]) / max(E_src[j + 1] - E_src[j], 1.0e-9)
                out[idx] = (1.0 - t) * S_src[j] + t * S_src[j + 1]
            end
        end
        return out
    end

    E80, S80 = BS.filter_spectrum(BS.load_spectrum(80)...; filters = [("aluminum", 3.0)])
    E140, S140 = BS.filter_spectrum(
        BS.load_spectrum(140)...;
        filters = [("aluminum", 3.0), ("tin", 0.6)],
    )
    E140p, S140p = BS.filter_spectrum(
        BS.load_spectrum(140)...;
        filters = [("titanium", 0.9), ("aluminum", 3.0)],
    )
    s80 = interp_q(E80, S80, E_q)
    s140 = interp_q(E140, S140, E_q)
    s140p = interp_q(E140p, S140p, E_q)

    # Shared air-ray photon budget.
    I0 = PROTOCOL.photons_per_ray
    S_dect = zeros(Float64, 2, nE)
    S_dect[1, :] .= (0.5 * I0 / sum(s80)) .* s80
    S_dect[2, :] .= (0.5 * I0 / sum(s140)) .* s140
    I0_1 = sum(S_dect[1, :])
    I0_2 = sum(S_dect[2, :])

    # 4-bin PCCT bracketing the 50.2 keV Gadolinium K-edge (20-50, 50-65, 65-85, 85+ keV).
    be_gd = [20.0, 50.0, 65.0, 85.0, 141.0]
    pcct_tot = (I0 / sum(s140p)) .* s140p
    S_pcct = zeros(Float64, 4, nE)
    for k in 1:4, e in 1:nE
        if E_q[e] >= be_gd[k] && E_q[e] < be_gd[k + 1]
            S_pcct[k, e] = pcct_tot[e]
        end
    end
    I0_p = [sum(S_pcct[k, :]) for k in 1:4]

    mu_w = Float64[BS.compute_μ_at_energy(BS.XA.Materials.water, e) for e in E_q]
    mu_ca = Float64[BS.compute_mass_μ_at_energy(CALCIUM, e) for e in E_q]
    mu_i = Float64[BS.compute_mass_μ_at_energy(BS.XA.Materials.iodine, e) for e in E_q]
    mu_gd = Float64[BS.compute_mass_μ_at_energy(BS.XA.Materials.gadolinium, e) for e in E_q]

    function make_poisson_sampler(seed::UInt64)
        st = Ref(seed)
        rand_u() = begin
            st[] = st[] * UInt64(6364136223846793005) + UInt64(1442695040888963407)
            max(
                Float64((st[] >> 11) & UInt64(0x001fffffffffffff)) / 9007199254740992.0,
                1.0e-12,
            )
        end
        return function (lam::Float64)
            if lam <= 0.0
                return 0.0
            elseif lam < 25.0
                L = exp(-lam)
                k = 0
                p = 1.0
                while p > L
                    k += 1
                    p *= rand_u()
                end
                return Float64(k - 1)
            else
                u1 = rand_u()
                u2 = rand_u()
                z = sqrt(-2.0 * log(u1)) * cos(2.0 * pi * u2)
                return max(round(lam + sqrt(lam) * z), 0.0)
            end
        end
    end

    function poly_features(p1::Float64, p2::Float64, deg::Int)
        if deg == 1
            return Float64[1.0, p1, p2]
        elseif deg == 2
            return Float64[1.0, p1, p2, p1^2, p1 * p2, p2^2]
        else
            return Float64[
                1.0,
                p1,
                p2,
                p1^2,
                p1 * p2,
                p2^2,
                p1^3,
                p1^2 * p2,
                p1 * p2^2,
                p2^3,
            ]
        end
    end

    function eval_dect_log(aw::Float64, aca::Float64)
        l1 = 0.0
        l2 = 0.0
        @inbounds for e in 1:nE
            tr = exp(-(aw * mu_w[e] + aca * mu_ca[e]))
            l1 += S_dect[1, e] * tr
            l2 += S_dect[2, e] * tr
        end
        return (-log(l1 / I0_1), -log(l2 / I0_2), l1, l2)
    end

    function fit_poly_grid(aw_vec::Vector{Float64}, aca_vec::Vector{Float64}, deg::Int)
        n_rows = length(aw_vec) * length(aca_vec)
        n_feat = length(poly_features(0.0, 0.0, deg))
        X = zeros(Float64, n_rows, n_feat)
        Yw = zeros(Float64, n_rows)
        Yca = zeros(Float64, n_rows)
        r = 0
        for aca in aca_vec, aw in aw_vec
            r += 1
            p1, p2, _, _ = eval_dect_log(aw, aca)
            X[r, :] .= poly_features(p1, p2, deg)
            Yw[r] = aw
            Yca[r] = aca
        end
        return (X \ Yw, X \ Yca)
    end

    # Full step-wedge calibration grid (0..36 cm Water, 0..3.6 g/cm^2 Ca) vs. Narrow grid (0..16 cm, 0..0.5 cm of pure Ca).
    aw_cal = collect(range(0.0, 36.0; length = 15))
    aca_cal = collect(range(0.0, 3.6; length = 13))
    p1_cal = zeros(Float64, length(aw_cal), length(aca_cal))
    p2_cal = zeros(Float64, length(aw_cal), length(aca_cal))
    for (ic, aca) in enumerate(aca_cal), (iw, aw) in enumerate(aw_cal)
        p1, p2, _, _ = eval_dect_log(aw, aca)
        p1_cal[iw, ic] = p1
        p2_cal[iw, ic] = p2
    end
    aw_narrow = collect(range(0.0, 16.0; length = 11))
    aca_narrow = collect(range(0.0, 0.25 * RHO_CA; length = 9))

    poly_full = Dict(d => fit_poly_grid(aw_cal, aca_cal, d) for d in (1, 2, 3))
    poly_narrow = Dict(d => fit_poly_grid(aw_narrow, aca_narrow, d) for d in (1, 2, 3))

    mu_w_eff1 = sum(S_dect[1, e] * mu_w[e] for e in 1:nE) / I0_1
    mu_w_eff2 = sum(S_dect[2, e] * mu_w[e] for e in 1:nE) / I0_2
    mu_ca_eff1 = sum(S_dect[1, e] * mu_ca[e] for e in 1:nE) / I0_1
    mu_ca_eff2 = sum(S_dect[2, e] * mu_ca[e] for e in 1:nE) / I0_2

    # DECT 2-material projection-domain pipeline (returns full projection arrays + FDK verification).
    function run_dect_proj(mu_outer::Vector{Float64}; add_noise::Bool, seed::UInt64)
        sample_p = make_poisson_sampler(seed)
        cw3, cca3 = poly_full[3]
        p_low = zeros(Float64, n_det, n_ang)
        p_high = zeros(Float64, n_det, n_ang)
        Aw_ml_2d = zeros(Float64, n_det, n_ang)
        Aca_ml_2d = zeros(Float64, n_det, n_ang)

        for ia in 1:n_ang, id in 1:n_det
            aw = Float64(Aw_proj[id, 1, ia])
            aca = Float64(Aca_proj[id, 1, ia])
            ac = Float64(Ac_proj[id, 1, ia])
            l1 = 0.0
            l2 = 0.0
            @inbounds for e in 1:nE
                tr = exp(-(aw * mu_w[e] + aca * mu_ca[e] + ac * mu_outer[e]))
                l1 += S_dect[1, e] * tr
                l2 += S_dect[2, e] * tr
            end
            y1 = add_noise ? sample_p(l1) : l1
            y2 = add_noise ? sample_p(l2) : l2
            p1 = max(-log(max(y1, 1.0) / I0_1), 0.0)
            p2 = max(-log(max(y2, 1.0) / I0_2), 0.0)
            p_low[id, ia] = p1
            p_high[id, ia] = p2

            if aw < 1.0e-4 && aca < 1.0e-4 && ac < 1.0e-4
                continue
            end

            ap1 = cw3[1] +
                cw3[2] * p1 +
                cw3[3] * p2 +
                cw3[4] * p1^2 +
                cw3[5] * p1 * p2 +
                cw3[6] * p2^2 +
                cw3[7] * p1^3 +
                cw3[8] * p1^2 * p2 +
                cw3[9] * p1 * p2^2 +
                cw3[10] * p2^3
            ap2 = cca3[1] +
                cca3[2] * p1 +
                cca3[3] * p2 +
                cca3[4] * p1^2 +
                cca3[5] * p1 * p2 +
                cca3[6] * p2^2 +
                cca3[7] * p1^3 +
                cca3[8] * p1^2 * p2 +
                cca3[9] * p1 * p2^2 +
                cca3[10] * p2^3

            a1 = clamp(ap1, -2.0, 45.0)
            a2 = clamp(ap2, -0.5, 6.0)
            for _ in 1:6
                m1 = 0.0
                m2 = 0.0
                j11 = 0.0
                j12 = 0.0
                j21 = 0.0
                j22 = 0.0
                @inbounds for e in 1:nE
                    tr = exp(-(a1 * mu_w[e] + a2 * mu_ca[e]))
                    w1 = S_dect[1, e] * tr
                    w2 = S_dect[2, e] * tr
                    m1 += w1
                    m2 += w2
                    j11 -= w1 * mu_w[e]
                    j12 -= w1 * mu_ca[e]
                    j21 -= w2 * mu_w[e]
                    j22 -= w2 * mu_ca[e]
                end
                m1 = max(m1, 1.0e-6)
                m2 = max(m2, 1.0e-6)
                r1 = 1.0 - y1 / m1
                r2 = 1.0 - y2 / m2
                g1 = r1 * j11 + r2 * j21
                g2 = r1 * j12 + r2 * j22
                h11 = j11 * j11 / m1 + j21 * j21 / m2 + 1.0e-10
                h12 = j11 * j12 / m1 + j21 * j22 / m2
                h22 = j12 * j12 / m1 + j22 * j22 / m2 + 1.0e-10
                detH = h11 * h22 - h12 * h12
                da1 = clamp(-(h22 * g1 - h12 * g2) / detH, -4.0, 4.0)
                da2 = clamp(-(-h12 * g1 + h11 * g2) / detH, -0.5, 0.5)
                a1 += da1
                a2 += da2
                (abs(da1) < 1.0e-6 && abs(da2) < 1.0e-7) && break
            end
            Aw_ml_2d[id, ia] = a1
            Aca_ml_2d[id, ia] = a2
        end

        w_ml_img = Float64.(BS.fdk_reconstruct(
            Float32.(reshape(Aw_ml_2d, n_det, 1, n_ang)),
            geom,
            (n_xy, n_xy, 1),
        )[:, :, 1])
        ca_ml_img = 1000.0 .*
            Float64.(BS.fdk_reconstruct(
                Float32.(reshape(Aca_ml_2d, n_det, 1, n_ang)),
                geom,
                (n_xy, n_xy, 1),
            )[:, :, 1])
        return (; p_low, p_high, Aw_ml_2d, Aca_ml_2d, w_ml_img, ca_ml_img)
    end

    dect_noisy = run_dect_proj(mu_i; add_noise = true, seed = UInt64(24681357))
    dect_gd_noisy = run_dect_proj(mu_gd; add_noise = true, seed = UInt64(33333))

    # 4-bin PCCT 3-material K-edge projection-domain ML (Water + Calcium + Gadolinium, 50.2 keV K-edge).
    function run_pcct_proj(; add_noise::Bool, seed::UInt64)
        sample_p = make_poisson_sampler(seed)
        p_bins = zeros(Float64, 4, n_det, n_ang)
        Aw_p = zeros(Float64, n_det, n_ang)
        Aca_p = zeros(Float64, n_det, n_ang)
        Agd_p = zeros(Float64, n_det, n_ang)
        J3 = zeros(Float64, 4, 3)
        H3 = zeros(Float64, 3, 3)
        g3 = zeros(Float64, 3)
        lv = zeros(Float64, 4)
        yv = zeros(Float64, 4)

        for ia in 1:n_ang, id in 1:n_det
            aw = Float64(Aw_proj[id, 1, ia])
            aca = Float64(Aca_proj[id, 1, ia])
            agd = Float64(Ac_proj[id, 1, ia])
            fill!(lv, 0.0)
            @inbounds for e in 1:nE
                tr = exp(-(aw * mu_w[e] + aca * mu_ca[e] + agd * mu_gd[e]))
                for k in 1:4
                    lv[k] += S_pcct[k, e] * tr
                end
            end
            for k in 1:4
                yv[k] = add_noise ? sample_p(lv[k]) : lv[k]
                p_bins[k, id, ia] = max(-log(max(yv[k], 1.0) / I0_p[k]), 0.0)
            end
            if aw < 1.0e-4 && aca < 1.0e-4 && agd < 1.0e-4
                continue
            end
            a1 = clamp(p_bins[4, id, ia] / 0.17, 0.0, 40.0)
            a2 = 0.0
            a3 = 0.0
            for _ in 1:10
                fill!(lv, 0.0)
                fill!(J3, 0.0)
                @inbounds for e in 1:nE
                    tr = exp(-(a1 * mu_w[e] + a2 * mu_ca[e] + a3 * mu_gd[e]))
                    mw = mu_w[e]
                    mc = mu_ca[e]
                    mg = mu_gd[e]
                    for k in 1:4
                        w = S_pcct[k, e] * tr
                        lv[k] += w
                        J3[k, 1] -= w * mw
                        J3[k, 2] -= w * mc
                        J3[k, 3] -= w * mg
                    end
                end
                fill!(g3, 0.0)
                fill!(H3, 0.0)
                for k in 1:4
                    lk = max(lv[k], 1.0e-6)
                    rk = 1.0 - yv[k] / lk
                    invl = 1.0 / lk
                    for m in 1:3
                        g3[m] += rk * J3[k, m]
                        for n in 1:3
                            H3[m, n] += J3[k, m] * J3[k, n] * invl
                        end
                    end
                end
                H3[1, 1] += 1.0e-4
                H3[2, 2] += 1.0e-4
                H3[3, 3] += 1.0e-4
                d = -(H3 \ g3)
                a1 = clamp(a1 + clamp(d[1], -5.0, 5.0), -2.0, 45.0)
                a2 = clamp(a2 + clamp(d[2], -0.6, 0.6), -0.5, 6.0)
                a3 = clamp(a3 + clamp(d[3], -0.08, 0.08), -0.05, 0.5)
                (abs(d[1]) < 1.0e-5 && abs(d[2]) < 1.0e-6 && abs(d[3]) < 1.0e-7) && break
            end
            Aw_p[id, ia] = a1
            Aca_p[id, ia] = a2
            Agd_p[id, ia] = a3
        end

        ca_img = 1000.0 .*
            Float64.(BS.fdk_reconstruct(
                Float32.(reshape(Aca_p, n_det, 1, n_ang)),
                geom,
                (n_xy, n_xy, 1),
            )[:, :, 1])
        gd_img = 1000.0 .*
            Float64.(BS.fdk_reconstruct(
                Float32.(reshape(Agd_p, n_det, 1, n_ang)),
                geom,
                (n_xy, n_xy, 1),
            )[:, :, 1])
        return (; p_bins, Aw_p, Aca_p, Agd_p, ca_img, gd_img)
    end

    pcct_noisy = run_pcct_proj(; add_noise = true, seed = UInt64(987654321))

    # Eroded 2-pixel interior ROI helper for quantitative downstream verification.
    function roi_stats(img::Matrix{Float64}, id::Int)
        vals = Float64[]
        for j in 3:(n_xy - 2), i in 3:(n_xy - 2)
            if g_mask[i, j] == id &&
                    g_mask[i - 2, j] == id &&
                    g_mask[i + 2, j] == id &&
                    g_mask[i, j - 2] == id &&
                    g_mask[i, j + 2] == id
                push!(vals, img[i, j])
            end
        end
        return (mean(vals), std(vals))
    end

    (;
        n_det,
        n_ang,
        Aw_true = Float64.(Aw_proj[:, 1, :]),
        Aca_true = Float64.(Aca_proj[:, 1, :]),
        Ac_true = Float64.(Ac_proj[:, 1, :]),
        S_dect,
        S_pcct,
        I0_1,
        I0_2,
        I0_p,
        mu_w,
        mu_ca,
        mu_i,
        mu_gd,
        aw_cal,
        aca_cal,
        p1_cal,
        p2_cal,
        poly_full,
        poly_narrow,
        mu_w_eff1,
        mu_w_eff2,
        mu_ca_eff1,
        mu_ca_eff2,
        dect_noisy,
        dect_gd_noisy,
        pcct_noisy,
        roi_stats,
        make_poisson_sampler,
        eval_dect_log,
        poly_features,
        ca_ids = [10, 11, 12, 13, 14, 15, 16],
        ca_true = [50.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0],
        c_ids = [20, 21, 22, 23, 24, 25, 26],
        c_true = [2.0, 2.5, 5.0, 7.5, 10.0, 15.0, 20.0],
    )
end

# Average neighboring angles and detector cells (angle in rows, detector cell in columns).
function downsample_views(M::Matrix{Float64})
    return permutedims(downsample2(M))
end

SEC4A_DATA = let
    s = SEC4_DATA.dect_noisy
    (;
        p_low_mat = encode_mat12(downsample_views(s.p_low); vmin = 0.0, vmax = 11.5),
        p_high_mat = encode_mat12(downsample_views(s.p_high); vmin = 0.0, vmax = 7.5),
        aw_ml_mat = encode_mat12(downsample_views(s.Aw_ml_2d); vmin = -1.0, vmax = 36.0),
        aca_ml_mat = encode_mat12(downsample_views(s.Aca_ml_2d); vmin = -0.3, vmax = 3.5),
        w_img = encode_mat12(downsample2(s.w_ml_img); vmin = 0.0, vmax = 1.2),
        ca_img = encode_mat12(downsample2(s.ca_ml_img); vmin = 0.0, vmax = 620.0),
    )
end

write_data_file("sec4a.jl", SEC4A_DATA)

SEC4B_DATA = let
    s4 = SEC4_DATA
    # Calcium found by a polynomial calibration (Eq. 8) for 0..0.95 cm of true calcium mineral behind 12 cm of
    # water. The calibration covered 0..16 cm of water and 0..0.25 cm of calcium.
    ca_true = collect(range(0.0, 0.95; length = 39)) # cm
    function found_calcium(deg::Int)
        _, cca = s4.poly_narrow[deg]
        return map(ca_true) do aca
            p1, p2, _, _ = s4.eval_dect_log(12.0, RHO_CA * aca)
            dot(cca, s4.poly_features(p1, p2, deg)) / RHO_CA
        end
    end

    # Monte Carlo comparison of two-material estimators on 4-bin PCCT: 20,000 noisy realizations of one ray
    # (25 cm water, 0.4 cm calcium mineral). All estimators see the same counts. The polynomials are unweighted
    # least-squares fits in the four bin log-attenuations over the full step-wedge grid. The A-table is a
    # linearized maximum-likelihood estimate at the grid center followed by a table that removes its
    # nonlinear bias (Alvarez 2011).
    bench = let
        S = s4.S_pcct
        Mu = hcat(s4.mu_w, s4.mu_ca)
        lam(a) = S * exp.(-(Mu * a))
        jac(a) = -(S .* exp.(-(Mu * a))') * Mu
        logp(y) = -log.(max.(y, 1.0) ./ s4.I0_p)

        grid = [[aw, aca] for aca in s4.aca_cal for aw in s4.aw_cal]
        P = [logp(lam(a)) for a in grid]
        monomials(deg) = [
            m
            for m in Iterators.product(ntuple(_ -> 0:deg, 4)...)
            if sum(m) <= deg
        ]
        feats(p, ms) = Float64[prod(p.^m) for m in ms]
        function fit(deg)
            ms = monomials(deg)
            X = reduce(vcat, (feats(p, ms)' for p in P))
            return (ms, X \ reduce(vcat, (a' for a in grid)))
        end
        lin, cub = fit(1), fit(3)
        poly(y, f) = vec(feats(logp(y), f[1])' * f[2])

        a_c = [18.0, 1.8]
        l_c = lam(a_c)
        M_c = -(jac(a_c) ./ l_c)
        R = (M_c' * Diagonal(l_c) * M_c) \ (M_c' * Diagonal(l_c))
        tw = 0.0:0.5:40.0
        tc = -0.4:0.05:4.0
        T = [R * logp(lam([w, c])) for w in tw, c in tc]
        function table(a)
            x = clamp((a[1] - tw[1]) / step(tw), 0.0, length(tw) - 1.000001)
            y = clamp((a[2] - tc[1]) / step(tc), 0.0, length(tc) - 1.000001)
            i = floor(Int, x) + 1
            j = floor(Int, y) + 1
            fx = x - (i - 1)
            fy = y - (j - 1)
            t00, t10, t01, t11 = T[i, j], T[i + 1, j], T[i, j + 1], T[i + 1, j + 1]
            v = (1 - fx) * (1 - fy) * t00 +
                fx * (1 - fy) * t10 +
                (1 - fx) * fy * t01 +
                fx * fy * t11
            dw = ((1 - fy) * (t10 - t00) + fy * (t11 - t01)) / step(tw)
            dc = ((1 - fx) * (t01 - t00) + fx * (t11 - t10)) / step(tc)
            return (v, hcat(dw, dc))
        end
        function atable(y)
            target = R * logp(y)
            a = clamp.(target, [0.0, 0.0], [38.0, 3.8])
            for _ in 1:30
                v, D = table(a)
                d = D \ (target - v)
                a = clamp.(a + d, [0.0, -0.4], [40.0, 4.0])
                maximum(abs, d) < 1.0e-9 && break
            end
            return a
        end
        function ml(y)
            a = clamp.(poly(y, lin), [0.0, -0.4], [40.0, 4.0])
            for _ in 1:30
                l = lam(a)
                J = jac(a)
                d = -((J' * Diagonal(1.0 ./ l) * J) \ (J' * (1.0 .- y ./ l)))
                a = a + clamp.(d, [-5.0, -0.6], [5.0, 0.6])
                maximum(abs, d) < 1.0e-9 && break
            end
            return a
        end

        a_true = [25.0, 0.4 * RHO_CA]
        l_true = lam(a_true)
        J_true = jac(a_true)
        sd_crlb = sqrt.(diag(inv(J_true' * Diagonal(1.0 ./ l_true) * J_true)))
        sample_p = s4.make_poisson_sampler(UInt64(20261226))
        Y = [Float64[sample_p(l) for l in l_true] for _ in 1:20_000]
        ests = (y -> poly(y, lin), y -> poly(y, cub), atable, ml)
        A = [reduce(hcat, est.(Y)) for est in ests]
        (;
            bias_w_mm = Float64[10.0 * (mean(a[1, :]) - a_true[1]) for a in A],
            bias_ca_mm = Float64[10.0 * (mean(a[2, :]) - a_true[2]) / RHO_CA for a in A],
            rel_sd_w = Float64[std(a[1, :]) / sd_crlb[1] for a in A],
            rel_sd_ca = Float64[std(a[2, :]) / sd_crlb[2] for a in A],
        )
    end
    println("Estimator benchmark (linear, cubic, A-table, ML): ", bench)

    (;
        ca_true = ca_true,
        ca_calibrated = 0.25,
        ca_linear = found_calcium(1),
        ca_cubic = found_calcium(3),
        bench_bias_w_mm = bench.bias_w_mm,
        bench_bias_ca_mm = bench.bias_ca_mm,
        bench_rel_sd_w = bench.rel_sd_w,
        bench_rel_sd_ca = bench.rel_sd_ca,
    )
end

write_data_file("sec4b.jl", SEC4B_DATA)

SEC4C_DATA = let
    s4 = SEC4_DATA
    ps = s4.pcct_noisy
    gd = [s4.roi_stats(ps.gd_img, id) for id in s4.c_ids]
    gd_means = first.(gd)
    (;
        dect_ca_img = encode_mat12(
            downsample2(s4.dect_gd_noisy.ca_ml_img);
            vmin = 0.0,
            vmax = 620.0,
        ),
        ca_img = encode_mat12(downsample2(ps.ca_img); vmin = 0.0, vmax = 620.0),
        gd_img = encode_mat12(downsample2(ps.gd_img); vmin = 0.0, vmax = 22.0),
        c_true = s4.c_true,
        gd_means,
        gd_stds = last.(gd),
        gd_rmse = sqrt(mean((gd_means .- s4.c_true).^2)),
        dect_gd15_leak = first(s4.roi_stats(s4.dect_gd_noisy.ca_ml_img, 25)),
        ca100_gd = first(s4.roi_stats(ps.gd_img, 11)),
        ca500_gd = first(s4.roi_stats(ps.gd_img, 15)),
    )
end

write_data_file("sec4c.jl", SEC4C_DATA)

println("Done generating all Section 3 & 4 data files.")
