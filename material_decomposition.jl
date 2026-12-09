### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
begin
    import Pkg
    Pkg.activate(@__DIR__)
end

# ╔═╡ 8875e317-f725-44ce-ad84-d060d6c5fe20
using JSON: parsefile

# ╔═╡ c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
using PlutoUI: Select, Slider, TableOfContents

# ╔═╡ 1b2c3d4e-0003-4000-8000-000000000003
using Printf: @sprintf

# ╔═╡ 1b2c3d4e-0004-4000-8000-000000000004
using Statistics: mean, std

# ╔═╡ ce2de7b7-733c-44d1-a421-0f4625a4fe7f
using WasmMakie:
    Axis,
    Axis3,
    Colorbar,
    DataAspect,
    Figure,
    Fixed,
    Label,
    band!,
    barplot!,
    colgap!,
    heatmap!,
    hidedecorations!,
    hlines!,
    lines!,
    poly!,
    rowgap!,
    rowsize!,
    scatter!,
    surface!,
    text!,
    vlines!,
    vspan!,
    xlims!,
    ylims!

# ╔═╡ 3a010001-3000-4000-8000-000000000001
SEC3A_DATA = include(joinpath(@__DIR__, "data", "sec3a.jl"));

# ╔═╡ 3b010000-3000-4000-8000-000000000001
SEC3B_DATA = include(joinpath(@__DIR__, "data", "sec3b.jl"));

# ╔═╡ 3c010000-3000-4000-8000-000000000001
SEC3C_DATA = include(joinpath(@__DIR__, "data", "sec3c.jl"));

# ╔═╡ 4a010000-4000-4000-8000-000000000001
SEC4A_DATA = include(joinpath(@__DIR__, "data", "sec4a.jl"));

# ╔═╡ 4b010000-4000-4000-8000-000000000001
SEC4B_DATA = include(joinpath(@__DIR__, "data", "sec4b.jl"));

# ╔═╡ 4c010000-4000-4000-8000-000000000001
SEC4C_DATA = include(joinpath(@__DIR__, "data", "sec4c.jl"));

# ╔═╡ 5d4d772a-f271-11f1-82b8-4b836ddcba5a
md"""
# Material Decomposition in Computed Tomography: A Review

Open-source companion notebook for the *Medical Physics* review paper on computed tomography (CT) material decomposition.
"""

# ╔═╡ 138db6e6-95d1-4daa-ad6c-cbe071148600
md"""
## Imports
"""

# ╔═╡ 4b583f40-4dd8-4d39-9d60-cb56a08cc48b
TableOfContents(title = "Outline", depth = 2)

# ╔═╡ 0c289ea0-892e-4fce-b7d1-955e83a721d3
md"""
## Notebook Setup
"""

# ╔═╡ 0bdcc5b7-7fba-4998-a480-982a966efa14
begin
    REPO_ROOT = @__DIR__
    RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))
    FIGURES_DIR = mkpath(joinpath(REPO_ROOT, "paper", "figures"))
end

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c01
const FIG_STYLE = (
    primary = "#2a78d6",
    water = "#2563eb",
    iodine = "#9333ea",
    calcium = "#b45309",
    gadolinium = "#15803d",
    adipose = "#0d9488",
    ray = "#ea580c",
    danger = "#dc2626",
    bin1 = "#88d4ce",
    bin2 = "#18b5a8",
    bin3 = "#0c6b78",
    bin4 = "#0b2c38",
    muted = "#bcc4ce",
    gray_dark = "#52606d",
    gray_light = "#d8dee6",
    text = "#1f2933",
    subtitle = "#4b5563",
    spine = "#1f2937",
    pill_bg = "#ffffff",
    pill_border = "#cbd5e1",
    base_fs = 22,
    title_fs = 28,
    subtitle_fs = 20,
    label_fs = 23,
    tick_fs = 20,
    count_fs = 20,
    legend_fs = 19,
    spine_lw = 1.6,
    tick_size = 7.0,
    pad_frac = 0.032,
    figure_padding = 20,
    title_h = 32,
    subtitle_h = 22,
    header_gap = 12,
    panel_row_gap = 26,
    row_gap = 2,
    col_gap = 24,
)

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c02
function add_panel_header!(
    fig::Figure,
    title_row::Int,
    col::Int,
    title::String,
    subtitle::String;
    left_shift::Float64 = 0.0,
)
    Label(
        fig[title_row, col],
        title;
        fontsize = FIG_STYLE.title_fs,
        font = :bold,
        halign = :left,
        valign = :center,
        padding = left_shift,
        tellwidth = false,
        tellheight = false,
    )
    Label(
        fig[title_row + 1, col],
        subtitle;
        fontsize = FIG_STYLE.subtitle_fs,
        color = FIG_STYLE.subtitle,
        halign = :left,
        valign = :center,
        padding = left_shift,
        tellwidth = false,
        tellheight = false,
    )
    return nothing
end

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c03
function review_axis(pos; kwargs...)
    return Axis(
        pos;
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        yticksize = FIG_STYLE.tick_size,
        ytickwidth = FIG_STYLE.spine_lw,
        xticksvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
        kwargs...,
    )
end

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c04
function draw_axis_frame!(
    ax,
    xmin::Float64,
    xmax::Float64,
    y_spine::Float64,
    y_top::Float64,
    xtick_pos::Vector{Float64};
    break_x::Union{Nothing, Float64} = nothing,
    bar_y::Float64 = 1.0,
    bar_h::Float64 = 0.64,
    dx_gap::Float64 = 0.0,
    amp::Float64 = 0.0,
)
    pad = (FIG_STYLE.pad_frac / (1.0 - FIG_STYLE.pad_frac)) * (y_top - y_spine)
    y_clip_min = y_spine - pad
    tick_bot = y_spine - 0.72 * pad

    lines!(
        ax,
        [xmin, xmin],
        [y_spine, y_top];
        color = FIG_STYLE.spine,
        linewidth = 2.0 * FIG_STYLE.spine_lw,
    )

    if isnothing(break_x)
        lines!(
            ax,
            [xmin, xmax],
            [y_spine, y_spine];
            color = FIG_STYLE.spine,
            linewidth = FIG_STYLE.spine_lw,
        )
    else
        lines!(
            ax,
            [xmin, break_x - dx_gap],
            [y_spine, y_spine];
            color = FIG_STYLE.spine,
            linewidth = FIG_STYLE.spine_lw,
        )
        lines!(
            ax,
            [break_x + dx_gap, xmax],
            [y_spine, y_spine];
            color = FIG_STYLE.spine,
            linewidth = FIG_STYLE.spine_lw,
        )

        ts = collect(range(-1.0, 1.0; length = 40))

        # Twin S-wave cleanly slicing the horizontal bar.
        ys_bar = [bar_y + 0.58 * bar_h * t for t in ts]
        xs_l = [break_x - dx_gap + amp * sin(pi * t) for t in ts]
        xs_r = [break_x + dx_gap + amp * sin(pi * t) for t in ts]
        poly_pts = vcat(
            [(xs_l[i], ys_bar[i]) for i in eachindex(ts)],
            [(xs_r[i], ys_bar[i]) for i in reverse(eachindex(ts))],
        )
        poly!(ax, poly_pts; color = :white, strokecolor = :white, strokewidth = 0)
        lines!(ax, xs_l, ys_bar; color = FIG_STYLE.spine, linewidth = FIG_STYLE.spine_lw)
        lines!(ax, xs_r, ys_bar; color = FIG_STYLE.spine, linewidth = FIG_STYLE.spine_lw)

        # Matching twin S-wave centered symmetrically across the broken bottom spine.
        sp_half = 0.85 * pad
        ys_sp = [y_spine + sp_half * t for t in ts]
        xs_sl = [break_x - dx_gap + 0.85 * amp * sin(pi * t) for t in ts]
        xs_sr = [break_x + dx_gap + 0.85 * amp * sin(pi * t) for t in ts]
        lines!(ax, xs_sl, ys_sp; color = FIG_STYLE.spine, linewidth = FIG_STYLE.spine_lw)
        lines!(ax, xs_sr, ys_sp; color = FIG_STYLE.spine, linewidth = FIG_STYLE.spine_lw)
    end

    for xt in xtick_pos
        lines!(
            ax,
            [xt, xt],
            [y_spine, tick_bot];
            color = FIG_STYLE.spine,
            linewidth = FIG_STYLE.spine_lw,
        )
    end

    xlims!(ax, xmin, xmax)
    ylims!(ax, y_clip_min, y_top)
    return nothing
end

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c05
function standard_axis(pos; kwargs...)
    return Axis(
        pos;
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
        kwargs...,
    )
end

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c06
begin
    struct LegendEntry
        label::String
        color::String
        alpha::Float64
        kind::Int  # 0 = line, 1 = box, 2 = dot
        style::Int # 0 = solid, 1 = dash, 2 = dot
        lw::Float64
    end

    function le_line(
        label::String,
        color::String;
        alpha::Float64 = 1.0,
        style::Int = 0,
        lw::Float64 = 3.2,
    )::LegendEntry
        return LegendEntry(label, color, alpha, 0, style, lw)
    end

    function le_box(label::String, color::String; alpha::Float64 = 1.0)::LegendEntry
        return LegendEntry(label, color, alpha, 1, 0, 0.0)
    end

    function le_dot(label::String, color::String; alpha::Float64 = 1.0)::LegendEntry
        return LegendEntry(label, color, alpha, 2, 0, 0.0)
    end

    function b64_val(c::UInt8)::Int
        if c >= UInt8('A') && c <= UInt8('Z')
            return Int(c - UInt8('A'))
        elseif c >= UInt8('a') && c <= UInt8('z')
            return Int(c - UInt8('a')) + 26
        elseif c >= UInt8('0') && c <= UInt8('9')
            return Int(c - UInt8('0')) + 52
        elseif c == UInt8('+')
            return 62
        else
            return 63
        end
    end

    function decode_vec(p)::Vector{Float64}
        s::String = p.s
        n::Int = p.n
        vmin::Float64 = p.vmin
        vmax::Float64 = p.vmax
        cu = codeunits(s)
        out = Vector{Float64}(undef, n)
        scale = (vmax - vmin) / 262143.0
        for i in 1:n
            b1 = b64_val(cu[3 * i - 2])
            b2 = b64_val(cu[3 * i - 1])
            b3 = b64_val(cu[3 * i])
            q = (b1 << 12) | (b2 << 6) | b3
            out[i] = vmin + Float64(q) * scale
        end
        return out
    end

    function decode_mat18(p)::Matrix{Float64}
        s::String = p.s
        nx::Int = p.nx
        ny::Int = p.ny
        vmin::Float64 = p.vmin
        vmax::Float64 = p.vmax
        cu = codeunits(s)
        out = Matrix{Float64}(undef, nx, ny)
        scale = (vmax - vmin) / 262143.0
        n = nx * ny
        for i in 1:n
            b1 = b64_val(cu[3 * i - 2])
            b2 = b64_val(cu[3 * i - 1])
            b3 = b64_val(cu[3 * i])
            q = (b1 << 12) | (b2 << 6) | b3
            out[i] = vmin + Float64(q) * scale
        end
        return out
    end

    function decode_mat12(p)::Matrix{Float64}
        s::String = p.s
        nx::Int = p.nx
        ny::Int = p.ny
        vmin::Float64 = p.vmin
        vmax::Float64 = p.vmax
        cu = codeunits(s)
        out = Matrix{Float64}(undef, nx, ny)
        scale = (vmax - vmin) / 4095.0
        n = nx * ny
        for i in 1:n
            hi = b64_val(cu[2 * i - 1])
            lo = b64_val(cu[2 * i])
            out[i] = vmin + Float64((hi << 6) | lo) * scale
        end
        return out
    end

    function quad3d!(
        ax::Axis3,
        p1::Tuple{Float64, Float64, Float64},
        p2::Tuple{Float64, Float64, Float64},
        p3::Tuple{Float64, Float64, Float64},
        p4::Tuple{Float64, Float64, Float64},
        hex_col::String,
        alpha::Float64,
    )
        X = [p1[1] p2[1]; p4[1] p3[1]]
        Y = [p1[2] p2[2]; p4[2] p3[2]]
        Z = [p1[3] p2[3]; p4[3] p3[3]]
        if alpha < 0.999
            surface!(ax, X, Y, Z; color = (hex_col, alpha))
        else
            surface!(ax, X, Y, Z; color = hex_col)
        end
        return nothing
    end

    function cylinder3d!(
        ax::Axis3,
        cx::Float64,
        cy::Float64,
        r::Float64,
        z0::Float64,
        z1::Float64,
        wall_col::String,
        cap_col::String,
        edge_col::String,
        n_seg::Int,
    )
        Xw = Matrix{Float64}(undef, n_seg, 2)
        Yw = Matrix{Float64}(undef, n_seg, 2)
        Zw = Matrix{Float64}(undef, n_seg, 2)
        Xt = Matrix{Float64}(undef, n_seg, 2)
        Yt = Matrix{Float64}(undef, n_seg, 2)
        Zt = Matrix{Float64}(undef, n_seg, 2)
        ex = Vector{Float64}(undef, n_seg)
        ey = Vector{Float64}(undef, n_seg)
        ez = Vector{Float64}(undef, n_seg)
        for i in 1:n_seg
            t = 2.0 * pi * Float64(i - 1) / Float64(n_seg - 1)
            px = cx + r * cos(t)
            py = cy + r * sin(t)
            Xw[i, 1] = px
            Xw[i, 2] = px
            Yw[i, 1] = py
            Yw[i, 2] = py
            Zw[i, 1] = z0
            Zw[i, 2] = z1
            Xt[i, 1] = cx
            Xt[i, 2] = px
            Yt[i, 1] = cy
            Yt[i, 2] = py
            Zt[i, 1] = z1
            Zt[i, 2] = z1
            ex[i] = px
            ey[i] = py
            ez[i] = z1 + 0.06
        end
        surface!(ax, Xw, Yw, Zw; color = wall_col)
        surface!(ax, Xt, Yt, Zt; color = cap_col)
        lines!(ax, ex, ey, ez; color = edge_col, linewidth = 1.4)
        return nothing
    end

    function rod_cap3d!(
        ax::Axis3,
        cx::Float64,
        cy::Float64,
        r::Float64,
        z_top::Float64,
        cap_col::String,
        edge_col::String,
    )
        n_seg = 18
        Xt = Matrix{Float64}(undef, n_seg, 2)
        Yt = Matrix{Float64}(undef, n_seg, 2)
        Zt = Matrix{Float64}(undef, n_seg, 2)
        ex = Vector{Float64}(undef, n_seg)
        ey = Vector{Float64}(undef, n_seg)
        ez = Vector{Float64}(undef, n_seg)
        for i in 1:n_seg
            t = 2.0 * pi * Float64(i - 1) / Float64(n_seg - 1)
            px = cx + r * cos(t)
            py = cy + r * sin(t)
            Xt[i, 1] = cx
            Xt[i, 2] = px
            Yt[i, 1] = cy
            Yt[i, 2] = py
            Zt[i, 1] = z_top
            Zt[i, 2] = z_top
            ex[i] = px
            ey[i] = py
            ez[i] = z_top + 0.08
        end
        surface!(ax, Xt, Yt, Zt; color = cap_col)
        lines!(ax, ex, ey, ez; color = edge_col, linewidth = 1.4)
        return nothing
    end

    function box3d!(
        ax::Axis3,
        x0::Float64,
        x1::Float64,
        y0::Float64,
        y1::Float64,
        z0::Float64,
        z1::Float64,
        top_col::String,
        side_col::String,
        edge_col::String,
        lw::Float64,
    )
        quad3d!(ax, (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1), top_col, 1.0)
        quad3d!(ax, (x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1), side_col, 1.0)
        quad3d!(ax, (x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1), side_col, 1.0)
        quad3d!(ax, (x1, y1, z0), (x0, y1, z0), (x0, y1, z1), (x1, y1, z1), side_col, 1.0)
        quad3d!(ax, (x0, y1, z0), (x0, y0, z0), (x0, y0, z1), (x0, y1, z1), side_col, 1.0)
        lines!(
            ax,
            [x0, x1, x1, x0, x0],
            [y0, y0, y1, y1, y0],
            [z1 + 0.05, z1 + 0.05, z1 + 0.05, z1 + 0.05, z1 + 0.05];
            color = edge_col,
            linewidth = lw,
        )
        lines!(
            ax,
            [x0, x1, x1, x0, x0],
            [y0, y0, y1, y1, y0],
            [z0, z0, z0, z0, z0];
            color = edge_col,
            linewidth = lw * 0.7,
        )
        lines!(ax, [x0, x0], [y0, y0], [z0, z1]; color = edge_col, linewidth = lw * 0.8)
        lines!(ax, [x1, x1], [y0, y0], [z0, z1]; color = edge_col, linewidth = lw * 0.8)
        lines!(ax, [x1, x1], [y1, y1], [z0, z1]; color = edge_col, linewidth = lw * 0.8)
        lines!(ax, [x0, x0], [y1, y1], [z0, z1]; color = edge_col, linewidth = lw * 0.8)
        return nothing
    end

    function draw_gammex_3d!(ax::Axis3; outer_is_gd::Bool = false)
        # Solid water phantom disk (r = 16.5 cm, z in [-5.5, 5.5] cm) with exact 14 Gammex 472 rods.
        cylinder3d!(
            ax,
            0.0,
            0.0,
            16.5,
            -5.5,
            5.5,
            "#cbd5e1",
            "#e2e8f0",
            FIG_STYLE.gray_dark,
            44,
        )
        ca_xs = Float64[5.0, 3.12, -1.11, -4.51, -4.51, -1.11, 3.12]
        ca_ys = Float64[0.0, 3.91, 4.88, 2.18, -2.18, -4.88, -3.91]
        for k in 1:7
            rod_cap3d!(
                ax,
                ca_xs[k],
                ca_ys[k],
                1.45,
                5.65,
                FIG_STYLE.calcium,
                FIG_STYLE.text,
            )
        end
        out_xs = Float64[9.45, 2.34, -6.56, -10.51, -6.56, 2.34, 9.45]
        out_ys = Float64[4.55, 10.24, 8.21, 0.0, -8.21, -10.24, -4.55]
        out_col = outer_is_gd ? FIG_STYLE.gadolinium : FIG_STYLE.iodine
        for k in 1:7
            rod_cap3d!(ax, out_xs[k], out_ys[k], 1.45, 5.65, out_col, FIG_STYLE.text)
        end
        return nothing
    end

    function draw_scanner_arm_3d!(
        ax::Axis3,
        theta::Float64,
        R_src::Float64,
        SDD::Float64,
        tube_top_col::String,
        det_col::String,
        ray_col::String,
        gamma_ray::Float64;
        fan_half::Float64 = 0.34,
        dual_layer::Bool = false,
        draw_ray::Bool = true,
    )
        ct = cos(theta)
        st = sin(theta)
        # Local frame: source at (0, +R_src) rotated by theta; unit vector toward isocenter = (st, -ct), tangent = (ct, st).
        sx = -R_src * st
        sy = R_src * ct
        ux = ct
        uy = st
        vx = st
        vy = -ct

        # X-ray tube housing oriented around (sx, sy) via rotated 3D quad box.
        hw = 6.5
        hd = 3.8
        hz = 4.2
        p00 = (sx - hw * ux - hd * vx, sy - hw * uy - hd * vy, -hz)
        p10 = (sx + hw * ux - hd * vx, sy + hw * uy - hd * vy, -hz)
        p11 = (sx + hw * ux + hd * vx, sy + hw * uy + hd * vy, -hz)
        p01 = (sx - hw * ux + hd * vx, sy - hw * uy + hd * vy, -hz)
        q00 = (p00[1], p00[2], hz)
        q10 = (p10[1], p10[2], hz)
        q11 = (p11[1], p11[2], hz)
        q01 = (p01[1], p01[2], hz)
        quad3d!(ax, q00, q10, q11, q01, tube_top_col, 1.0)
        quad3d!(ax, p00, p10, q10, q00, "#1e293b", 1.0)
        quad3d!(ax, p10, p11, q11, q10, "#1e293b", 1.0)
        quad3d!(ax, p11, p01, q01, q11, "#1e293b", 1.0)
        quad3d!(ax, p01, p00, q00, q01, "#1e293b", 1.0)
        fx = sx + hd * vx
        fy = sy + hd * vy
        scatter!(ax, [fx], [fy], [0.0]; color = ray_col, markersize = 13)

        # Fan-beam boundary rays at z = 0.
        for g_edge in (-fan_half, fan_half)
            dx_e = sin(g_edge) * ux + cos(g_edge) * vx
            dy_e = sin(g_edge) * uy + cos(g_edge) * vy
            lines!(
                ax,
                [fx, sx + SDD * dx_e],
                [fy, sy + SDD * dy_e],
                [0.0, 0.0];
                color = (FIG_STYLE.muted, 0.65),
                linestyle = :dash,
                linewidth = 1.5,
            )
        end

        # Curved 3D detector arc (3 rows spanning z in [-9, +9] cm).
        n_arc = 28
        z_rows = (-9.0, 0.0, 9.0)
        Xd = Matrix{Float64}(undef, n_arc, 3)
        Yd = Matrix{Float64}(undef, n_arc, 3)
        Zd = Matrix{Float64}(undef, n_arc, 3)
        for j in 1:3, i in 1:n_arc
            g = -fan_half + 2.0 * fan_half * Float64(i - 1) / Float64(n_arc - 1)
            dx_g = sin(g) * ux + cos(g) * vx
            dy_g = sin(g) * uy + cos(g) * vy
            Xd[i, j] = sx + SDD * dx_g
            Yd[i, j] = sy + SDD * dy_g
            Zd[i, j] = z_rows[j]
        end
        surface!(ax, Xd, Yd, Zd; color = (det_col, 0.58))
        lines!(ax, Xd[:, 2], Yd[:, 2], Zd[:, 2]; color = FIG_STYLE.text, linewidth = 3.4)
        lines!(
            ax,
            Xd[:, 1],
            Yd[:, 1],
            Zd[:, 1];
            color = FIG_STYLE.gray_dark,
            linewidth = 1.4,
        )
        lines!(
            ax,
            Xd[:, 3],
            Yd[:, 3],
            Zd[:, 3];
            color = FIG_STYLE.gray_dark,
            linewidth = 1.4,
        )

        if dual_layer
            # Outer high-energy scintillator layer offset +5.0 cm radially behind top layer!
            SDD2 = SDD + 5.0
            Xd2 = Matrix{Float64}(undef, n_arc, 3)
            Yd2 = Matrix{Float64}(undef, n_arc, 3)
            for j in 1:3, i in 1:n_arc
                g = -fan_half + 2.0 * fan_half * Float64(i - 1) / Float64(n_arc - 1)
                dx_g = sin(g) * ux + cos(g) * vx
                dy_g = sin(g) * uy + cos(g) * vy
                Xd2[i, j] = sx + SDD2 * dx_g
                Yd2[i, j] = sy + SDD2 * dy_g
            end
            surface!(ax, Xd2, Yd2, Zd; color = (FIG_STYLE.bin3, 0.72))
            lines!(
                ax,
                Xd2[:, 2],
                Yd2[:, 2],
                Zd[:, 2];
                color = FIG_STYLE.bin3,
                linewidth = 2.6,
            )
        end

        if draw_ray
            dx_r = sin(gamma_ray) * ux + cos(gamma_ray) * vx
            dy_r = sin(gamma_ray) * uy + cos(gamma_ray) * vy
            SDD_end = dual_layer ? (SDD + 5.0) : SDD
            rx = sx + SDD_end * dx_r
            ry = sy + SDD_end * dy_r
            lines!(ax, [fx, rx], [fy, ry], [0.0, 0.0]; color = ray_col, linewidth = 4.2)
            scatter!(ax, [rx], [ry], [0.0]; color = ray_col, markersize = 15)
        end
        return nothing
    end

    function draw_pill_box!(ax::Axis, x0::Float64, x1::Float64, y0::Float64, y1::Float64)
        poly!(
            ax,
            [(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
            color = (FIG_STYLE.pill_bg, 0.9),
            strokecolor = (FIG_STYLE.pill_border, 0.88),
            strokewidth = 1.5,
        )
        return nothing
    end

    function draw_legend_pill!(
        ax::Axis,
        x0::Float64,
        x1::Float64,
        y0::Float64,
        y1::Float64,
        entries::Vector{LegendEntry};
        ncols::Int = 1,
        xlog::Bool = false,
        ylog::Bool = false,
        fontsize::Int = 18,
    )
        draw_pill_box!(ax, x0, x1, y0, y1)
        lx0 = xlog ? log10(x0) : x0
        lx1 = xlog ? log10(x1) : x1
        ly0 = ylog ? log10(y0) : y0
        ly1 = ylog ? log10(y1) : y1
        n = length(entries)
        nrows = cld(n, ncols)
        for idx in 1:n
            e = entries[idx]
            r = cld(idx, ncols)
            c = mod1(idx, ncols)
            fy = nrows == 1 ? 0.5 : (0.76 - Float64(r - 1) * (0.52 / Float64(nrows - 1)))
            col_w = 1.0 / Float64(ncols)
            fx_left = Float64(c - 1) * col_w + 0.04
            fx_sw_end = fx_left + (ncols == 1 ? 0.11 : 0.075)
            fx_txt = fx_sw_end + 0.025

            xl = xlog ? exp10(lx0 + fx_left * (lx1 - lx0)) : (x0 + fx_left * (x1 - x0))
            xr = xlog ? exp10(lx0 + fx_sw_end * (lx1 - lx0)) : (x0 + fx_sw_end * (x1 - x0))
            xm = xlog ?
                exp10(lx0 + 0.5 * (fx_left + fx_sw_end) * (lx1 - lx0)) :
                (x0 + 0.5 * (fx_left + fx_sw_end) * (x1 - x0))
            xt = xlog ? exp10(lx0 + fx_txt * (lx1 - lx0)) : (x0 + fx_txt * (x1 - x0))
            yv = ylog ? exp10(ly0 + fy * (ly1 - ly0)) : (y0 + fy * (y1 - y0))

            if e.kind == 2
                scatter!(ax, [xm], [yv]; color = (e.color, e.alpha), markersize = 12)
            elseif e.kind == 1
                df = 0.13 / Float64(max(nrows, 1))
                yb0 = ylog ?
                    exp10(ly0 + (fy - df) * (ly1 - ly0)) :
                    (y0 + (fy - df) * (y1 - y0))
                yb1 = ylog ?
                    exp10(ly0 + (fy + df) * (ly1 - ly0)) :
                    (y0 + (fy + df) * (y1 - y0))
                poly!(
                    ax,
                    [(xl, yb0), (xr, yb0), (xr, yb1), (xl, yb1)];
                    color = (e.color, e.alpha),
                    strokewidth = 0,
                )
            else
                ls = e.style == 1 ? :dash : e.style == 2 ? :dot : :solid
                lines!(
                    ax,
                    [xl, xr],
                    [yv, yv];
                    color = (e.color, e.alpha),
                    linestyle = ls,
                    linewidth = e.lw,
                )
            end
            text!(
                ax,
                xt,
                yv;
                text = e.label,
                align = (:left, :center),
                fontsize = fontsize,
                color = FIG_STYLE.text,
            )
        end
        return nothing
    end
end

# ╔═╡ d2d3eabc-131a-4dc8-9f88-36a4bd622729
md"""
# 1. Introduction

Conventional single-energy computed tomography (CT) reconstructs a single polychromatic linear attenuation map scaled in Hounsfield units (HU).
Because X-ray attenuation depends on both mass density and effective atomic number, chemically distinct materials such as iodinated contrast agent, calcified plaque, and hemorrhage can produce identical CT numbers at a single tube potential.
Material decomposition resolves this ambiguity by separating energy-dependent attenuation into basis material maps, enabling quantitative derived outputs including virtual monoenergetic images (VMI), virtual non-contrast (VNC) images, contrast-agent concentration maps, effective atomic number ($Z_{\mathrm{eff}}$), and relative electron density ($\rho_e$).

Modern CT material decomposition spans five decades of linked hardware and algorithmic advances.
Alvarez and Macovski (1976) introduced material decomposition in the projection domain (before tomographic reconstruction into CT images) to separate dual-energy line integrals and eliminate beam hardening, followed by linear decomposition in the image domain (after tomographic reconstruction into CT images) (Brooks, 1977) and anti-correlated noise suppression across decomposed density maps (Kalender, Klotz, and Kostaridou, 1988).
Scanner capabilities have since broadened from dual-energy CT (DECT, $K = 2$ spectra acquired through dual-source, rapid tube-voltage switching, dual-layer, or split-filter designs) to photon-counting CT (PCCT, $K \ge 2$ energy bins), supporting multi-material and K-edge separation of high-atomic-number contrast agents (Roessl and Proksa, 2007, Schlomka et al., 2008).
Over the same period, decomposition estimators expanded from two-material calibration to constrained multi-material decomposition ($M > K$) using mass or volume conservation (Liu et al., 2009, Mendonça, Lamb, and Sahani, 2014), joint (one-step) statistical reconstruction combining decomposition and tomographic reconstruction directly from polychromatic projection data (Sukovic and Clinthorne, 2000, Long and Fessler, 2014, Mechlem et al., 2018), multi-energy neural networks across projection-domain, image-domain, and physics-coupled formulations (Zhang et al., 2019, Zimmerman et al., 2020, Fang et al., 2021), and prior-driven single-energy CT (SECT, $K = 1$) estimation (Xue et al., 2021, Koike et al., 2024).

Existing consensus reports and surveys cover essential parts of this landscape.
The American Association of Physicists in Medicine (AAPM) Task Group 291 report (McCollough et al., 2020) summarizes clinical multi-energy CT principles and quality-assurance practice, and recent reviews catalog learning-based spectral reconstruction (Bousse et al., 2024).
Across the broader methodological literature, however, papers adopt incompatible material parameterizations — including basis line-integral thicknesses, mass densities, mass fractions, and volume fractions — and evaluate estimators on different phantoms, noise levels, and scanner geometries.
Directly comparing bias, noise amplification, beam-hardening behavior, and failure modes across projection-domain, image-domain, joint (one-step), learning-based, and single-energy families therefore remains difficult.

This companion notebook pairs a reproducible scoping review of the CT material decomposition literature (Section 2) with one unified physical formulation (Section 3) and executable worked demonstrations across all five decomposition families (Sections 4 through 8).
Using material volume fractions as the shared core links naturally to projection-domain path lengths, basis mass densities, and the volume-conservation constraints required whenever the number of target materials $M$ exceeds the number of spectral measurements $K$.
Every simulation, table, and figure is produced from open Julia code on two shared reference phantoms — a quantitative rod phantom and an anatomical chest phantom — so readers can inspect assumptions directly, compare trade-offs under matched physics, and reproduce every result.

### Structure of This Review

| Section | Topic | Role in This Companion |
| :--- | :--- | :--- |
| **Section 2** | Literature Search and Scope | Reproducible scoping corpus (1976–2026) and bibliometric breakdown by year, venue, spectral regime, and approach |
| **Section 3** | Physical Model, Derived Outputs, and Reference Phantoms | Unified polychromatic forward model, volume-fraction formulation, universal derived spectral outputs, and the two shared reference phantoms |
| **Section 4** | Projection-Domain Material Decomposition | Projection-domain calibration and maximum-likelihood estimators, including multi-bin K-edge separation |
| **Section 5** | Image-Domain Material Decomposition | Classical two-material inversion, volume-conserving multi-material decomposition, regularized image-domain inversion, and noise suppression |
| **Section 6** | Joint (One-Step) Material Decomposition | Joint statistical reconstruction directly from polychromatic projection data with image-domain regularization and unmatched-ray support |
| **Section 7** | Learning-Based Multi-Energy Material Decomposition | Multi-energy ($K \ge 2$) neural-network methods across projection-domain, image-domain, and physics-coupled formulations with out-of-distribution checks |
| **Section 8** | Single-Energy Material Decomposition | Prior-driven model-based and learned decomposition in the zero-spectral-diversity ($K = 1$) limit |
| **Section 9** | Cross-Family Comparison, Clinical Translation, and Discussion | Unified quantitative comparison across Sections 4 through 8, clinical quality assurance, and practical method selection |
| **Section 10** | Conclusion | Core methodological trade-offs and outlook for quantitative material decomposition |
"""

# ╔═╡ d98203cb-6ebc-49e3-8a31-3c2284a6de98
function load_literature_corpus(csv_path::AbstractString, meta_path::AbstractString)
    function parse_csv_row(line::AbstractString)
        fields = String[]
        buf = IOBuffer()
        in_quotes = false
        i = firstindex(line)
        while i <= lastindex(line)
            c = line[i]
            if in_quotes
                if c == '"'
                    nxt = nextind(line, i)
                    if nxt <= lastindex(line) && line[nxt] == '"'
                        write(buf, '"')
                        i = nextind(line, nxt)
                        continue
                    else
                        in_quotes = false
                    end
                else
                    write(buf, c)
                end
            else
                if c == '"'
                    in_quotes = true
                elseif c == ','
                    push!(fields, String(take!(buf)))
                else
                    write(buf, c)
                end
            end
            i = nextind(line, i)
        end
        push!(fields, String(take!(buf)))
        return fields
    end

    lines = readlines(csv_path)
    header = parse_csv_row(lines[1])
    col = Dict(name => idx for (idx, name) in enumerate(header))
    rows = NamedTuple[]
    for line in @view(lines[2:end])
        isempty(strip(line)) && continue
        f = parse_csv_row(line)
        length(f) < length(header) && continue
        push!(
            rows,
            (
                year = parse(Int, f[col["year"]]),
                doi = f[col["doi"]],
                title = f[col["title"]],
                venue = f[col["venue"]],
                doc_type = f[col["doc_type"]],
                cited_by_count = parse(Int, f[col["cited_by_count"]]),
                modality = f[col["modality"]],
                method_family = f[col["method_family"]],
                is_projection = f[col["is_projection"]] == "true",
                is_image = f[col["is_image"]] == "true",
                is_joint = f[col["is_joint"]] == "true",
                is_learning = f[col["is_learning"]] == "true",
                is_single_energy = f[col["is_single_energy"]] == "true",
                is_pcct = f[col["is_pcct"]] == "true",
                is_derived_outputs = f[col["is_derived_outputs"]] == "true",
                is_calibration_artifacts = f[col["is_calibration_artifacts"]] == "true",
                is_denoising_reg = f[col["is_denoising_reg"]] == "true",
                is_k_edge = f[col["is_k_edge"]] == "true",
                is_clinical_eval = f[col["is_clinical_eval"]] == "true",
                is_review = f[col["is_review"]] == "true",
                review_status = f[col["review_status"]],
            ),
        )
    end
    meta = parsefile(meta_path)
    return (rows = rows, meta = meta)
end

# ╔═╡ da4d5236-74ca-4d01-acb1-5e5e46088da7
LITERATURE = load_literature_corpus(
    joinpath(RESULTS_DIR, "literature_corpus.csv"),
    joinpath(RESULTS_DIR, "literature_search_meta.json"),
)

# ╔═╡ 22ac1095-1b3c-4f68-8b6c-b10ba8bcbbf5
let
    meta = LITERATURE.meta
    counts = meta["counts"]
    themes = meta["enabling_theme_counts"]
    year_start = meta["year_start"]
    search_date_label = meta["search_date_label"]
    search_date_utc = meta["search_date_utc"]
    clinical_pct = round(100 * themes["clinical_eval"] / counts["final_corpus"]; digits = 1)
    date_window = "January 1, $(year_start) through $(search_date_label) (all four sources searched on $(search_date_utc))"
    n_pubmed = counts["pubmed_raw"]
    n_europepmc = counts["europepmc_raw"]
    n_arxiv = counts["arxiv_raw"]
    n_medrxiv = counts["medrxiv_raw"]
    n_total_raw = counts["total_raw"]
    n_dups = counts["duplicates_removed"]
    n_unique = counts["unique_records"]
    n_excl_type = counts["excluded_doc_type_or_year"]
    n_excl_scope = counts["excluded_non_ct_scope"]
    n_final = counts["final_corpus"]
    corpus_breakdown = "$(counts["journal_articles"]) journal articles, $(counts["preprints"]) preprints"
    n_single_any = themes["single_energy_any"]

    md"""
    # 2. Literature Search and Scope

    To map the computed tomography (CT) material decomposition literature transparently and reproducibly, we follow the reporting structure of the Preferred Reporting Items for Systematic Reviews and Meta-Analyses extension for Scoping Reviews (PRISMA-ScR) and PRISMA-S search-reporting guidelines.
    All bibliographic queries, deduplication rules, and screening filters are implemented in `scripts/fetch_literature.jl`, which queries four open, key-free sources spanning **January 1, $(year_start)** (Alvarez and Macovski) through **$(search_date_label)** (all four databases last searched on $(search_date_utc)).

    This review adopts an explicit **methods-first scope**.
    Approximately **$(clinical_pct)%** of the screened corpus consists of clinical or vendor evaluation studies that apply established commercial pipelines rather than introduce new estimators.
    This section maps the complete bibliometric landscape using reproducible rule-based title and abstract screening, Sections 4 through 8 examine the core decomposition families in detail through manually curated technical synthesis and controlled two-phantom demonstrations, and Section 9 synthesizes clinical translation and quality assurance.

    ### Search Parameters and Inclusion Criteria

    | Parameter | Specification |
    | :--- | :--- |
    | **Databases Queried** | PubMed (NCBI E-utilities), Europe PMC (EMBL-EBI REST API), arXiv, and medRxiv (via the Europe PMC Preprint Index and the medRxiv API) |
    | **Date Window and Search Date** | $(date_window) |
    | **Topic Terms (Title or Abstract)** | `"material decomposition"`, `"basis material decomposition"`, `"multi-material decomposition"`, `"multimaterial decomposition"`, `"energy-selective reconstruction(s)"`, `"material-selective"`, `"dual-energy decomposition"` |
    | **Modality Terms (Title or Abstract)** | `"computed tomography"`, `"computerized/computerised tomography"`, `"CT"`, `"DECT"`, `"PCCT"`, `"CBCT"`, `"dual-energy"`, `"spectral CT"`, `"photon-counting"` |
    | **Included Record Types** | English-language peer-reviewed journal articles and preprints from arXiv and medRxiv (tracked separately by `doc_type`) |
    | **Excluded Records** | Duplicates (matched by Digital Object Identifier [DOI], published journal DOI for medRxiv preprints, PubMed ID, or normalized title), errata and retractions, and non-CT records (thermal or chemical decomposition, X-ray diffraction, dual-energy X-ray absorptiometry, mammography, and planar radiography) |

    ### PRISMA-ScR Automated Screening Summary

    | Screening Stage | Record Count |
    | :--- | ---: |
    | PubMed raw records retrieved | $(n_pubmed) |
    | Europe PMC raw records retrieved | $(n_europepmc) |
    | arXiv raw records retrieved | $(n_arxiv) |
    | medRxiv raw records retrieved | $(n_medrxiv) |
    | Combined raw records | $(n_total_raw) |
    | Duplicates removed across sources | $(n_dups) |
    | Unique candidate records | $(n_unique) |
    | Excluded (errata or outside date window) | $(n_excl_type) |
    | Excluded (non-CT or out of scope) | $(n_excl_scope) |
    | **Screened CT Material Decomposition Corpus** | **$(n_final)** ($(corpus_breakdown)) |

    ### Corpus Storage and Classification Axes

    Every screened record is saved in `results/literature_corpus.csv` with its bibliographic fields, normalized venue, citation count, direct URL, full abstract, and editable review columns (`review_status`, `method_family`, and `notes`) that persist across future script refreshes.
    Exact verbatim query strings, database search timestamps, and stage-by-stage audit counts are stored in `results/literature_search_meta.json` (last searched $(search_date_utc)).

    The figure below summarizes all **$(n_final)** screened records across four panels:

    - **Panel A** tracks annual CT material decomposition publications from $(year_start) through $(search_date_label), stacking preprints from arXiv and medRxiv in gray above peer-reviewed journal articles in blue.
    - **Panel B** shows the top 10 publication venues together with all remaining venues in gray under `Other` across a broken horizontal axis, preserving scale readability across the leading journals while accounting for all $(n_final) records.
    - **Panel C** partitions the corpus into mutually exclusive acquisition regimes: dual-energy CT (DECT, $K = 2$), photon-counting CT (PCCT, $K \ge 2$ energy bins, commonly two to four or more thresholds), comparative studies covering two or more regimes, single-energy CT only (SECT, $K = 1$, with $(n_single_any) total records including single-energy studies compared with dual-energy CT), and unspecified spectral CT.
    - **Panel D** reports title and abstract keyword matches across the five decomposition approaches examined in Sections 4 through 8 (projection-domain, image-domain, joint one-step, learning-based, and single-energy), with articles whose abstracts do not state a specific decomposition domain shown in gray across the same broken horizontal axis. Method tags in Panel D are non-exclusive because a single article can combine, for example, neural networks with projection-domain or joint decomposition.
    """
end

# ╔═╡ 23f40677-ade5-41f7-8fe1-73419a259638
let
    years = collect(1976:2026)
    n_years = length(years)

    # Panel A: annual peer-reviewed journal articles and preprints (arXiv + medRxiv).
    journal_counts = zeros(Float64, n_years)
    preprint_counts = zeros(Float64, n_years)
    venue_tally = Dict{String, Int}()
    n_unspecified_domain = 0

    for r in LITERATURE.rows
        idx = r.year - 1976 + 1
        if 1 <= idx <= n_years
            if r.doc_type == "journal-article"
                journal_counts[idx] += 1.0
            else
                preprint_counts[idx] += 1.0
            end
        end
        v = isempty(r.venue) ? "Unknown Venue" : r.venue
        venue_tally[v] = get(venue_tally, v, 0) + 1
        if !(
                r.is_projection ||
                    r.is_image ||
                    r.is_joint ||
                    r.is_learning ||
                    r.is_single_energy
            )
            n_unspecified_domain += 1
        end
    end
    annual_totals = journal_counts .+ preprint_counts

    # Panel B: top 10 venues plus Other (gray) across a broken x-axis.
    ranked_venues = sort(collect(venue_tally); by = last, rev = true)
    n_top = min(10, length(ranked_venues))
    top_venues = ranked_venues[1:n_top]
    other_venues = ranked_venues[(n_top + 1):end]
    n_other_articles = sum(last, other_venues; init = 0)
    n_other_titles = length(other_venues)

    venue_short(v) = v == "Physics in Medicine and Biology" ?
        "Phys. Med. Biol." :
        v == "IEEE Transactions on Medical Imaging" ?
            "IEEE TMI" :
            v == "Investigative Radiology" ?
                "Invest. Radiol." :
                v == "European Radiology" ?
                    "Eur. Radiol." :
                    v == "European Journal of Radiology" ?
                        "Eur. J. Radiol." :
                        v == "Journal of Medical Imaging" ?
                            "J. Med. Imaging" :
                            v == "Journal of Computer Assisted Tomography" ?
                                "JCAT" :
                                v == "Proceedings of SPIE" ? "Proc. SPIE" : v

    venue_entries = vcat(
        [("Other ($(n_other_titles))", n_other_articles)],
        [(venue_short(v), c) for (v, c) in reverse(top_venues)],
    )
    venue_labels = [lbl for (lbl, _) in venue_entries]
    venue_counts = Float64[c for (_, c) in venue_entries]
    venue_colors = [
        startswith(lbl, "Other") ? FIG_STYLE.muted : FIG_STYLE.primary
        for lbl in venue_labels
    ]

    # Panel C: mutually exclusive spectral acquisition regimes (compact two-line labels).
    mod = LITERATURE.meta["modality_counts"]
    regime_labels = [
        "Unspecified\nSpectral CT",
        "Single-Energy\nCT (K = 1)",
        "Comparative\n(≥2 Regimes)",
        "Photon-Counting\nCT (K ≥ 2)",
        "Dual-Energy\nCT (K = 2)",
    ]
    regime_counts = Float64[
        mod["Unspecified"],
        mod["SECT"],
        mod["Multi-Modality"],
        mod["PCCT"],
        mod["DECT"],
    ]
    regime_colors = [
        FIG_STYLE.muted,
        FIG_STYLE.primary,
        FIG_STYLE.primary,
        FIG_STYLE.primary,
        FIG_STYLE.primary,
    ]

    # Panel D: decomposition approaches (compact two-line labels; section refs in subtitle).
    alg = LITERATURE.meta["algorithm_tag_counts"]
    n_single_any = LITERATURE.meta["enabling_theme_counts"]["single_energy_any"]
    approach_labels = [
        "Clinical / Domain\nUnspecified",
        "Single-\nEnergy",
        "Joint\n(One-Step)",
        "Projection-\nDomain",
        "Learning-\nBased",
        "Image-\nDomain",
    ]
    approach_counts = Float64[
        n_unspecified_domain,
        n_single_any,
        alg["joint"],
        alg["projection"],
        alg["learning"],
        alg["image"],
    ]
    approach_colors = [
        FIG_STYLE.muted,
        FIG_STYLE.primary,
        FIG_STYLE.primary,
        FIG_STYLE.primary,
        FIG_STYLE.primary,
        FIG_STYLE.primary,
    ]

    n_corpus = LITERATURE.meta["counts"]["final_corpus"]
    col1_shift = -168.0
    col2_shift = -168.0

    fig = Figure(
        size = (1500, 1020),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    add_panel_header!(
        fig,
        1,
        1,
        "A. Publications per Year",
        "Screened Articles, 1976–2026 (n = $(n_corpus))";
        left_shift = col1_shift,
    )
    add_panel_header!(
        fig,
        1,
        2,
        "B. Publications by Venue",
        "Top 10 and $(n_other_titles) Other Venues (n = $(n_corpus))";
        left_shift = col2_shift,
    )

    # Panel A: Annual CT material decomposition publications (journal + stacked preprints).
    a_xticks = [1980.0, 1990.0, 2000.0, 2010.0, 2020.0]
    a_ytop = ceil(maximum(annual_totals) * 1.08 / 20.0) * 20.0
    ax1 = review_axis(
        fig[4, 1];
        xlabel = "Publication Year",
        ylabel = "Number of Articles",
        xticks = a_xticks,
        yticks = collect(0.0:20.0:a_ytop),
    )
    barplot!(ax1, Float64.(years), annual_totals; color = FIG_STYLE.muted, width = 0.82)
    barplot!(ax1, Float64.(years), journal_counts; color = FIG_STYLE.primary, width = 0.82)
    draw_axis_frame!(ax1, 1974.0, 2028.0, 0.0, a_ytop, a_xticks)

    # Clean minimal inline legend in upper-left whitespace of Panel A.
    leg_x0 = 1977.5
    leg_w = 2.6
    leg_h = 0.055 * a_ytop
    y_leg1 = 0.89 * a_ytop
    y_leg2 = 0.77 * a_ytop
    poly!(
        ax1,
        [
            (leg_x0, y_leg1 - 0.5 * leg_h),
            (leg_x0 + leg_w, y_leg1 - 0.5 * leg_h),
            (leg_x0 + leg_w, y_leg1 + 0.5 * leg_h),
            (leg_x0, y_leg1 + 0.5 * leg_h),
        ];
        color = FIG_STYLE.primary,
        strokewidth = 0,
    )
    text!(
        ax1,
        leg_x0 + leg_w + 1.3,
        y_leg1;
        text = "Journal Articles",
        align = (:left, :center),
        fontsize = FIG_STYLE.legend_fs,
        color = FIG_STYLE.text,
    )
    poly!(
        ax1,
        [
            (leg_x0, y_leg2 - 0.5 * leg_h),
            (leg_x0 + leg_w, y_leg2 - 0.5 * leg_h),
            (leg_x0 + leg_w, y_leg2 + 0.5 * leg_h),
            (leg_x0, y_leg2 + 0.5 * leg_h),
        ];
        color = FIG_STYLE.muted,
        strokewidth = 0,
    )
    text!(
        ax1,
        leg_x0 + leg_w + 1.3,
        y_leg2;
        text = "Preprints (arXiv, medRxiv)",
        align = (:left, :center),
        fontsize = FIG_STYLE.legend_fs,
        color = FIG_STYLE.text,
    )

    # Panel B: Single-axis Top 10 venues + Other (gray) with broken bottom spine & twin S-wave.
    n_v = length(venue_labels)
    ys_v = collect(1.0:Float64(n_v))
    b_break_x = 146.0
    other_display_x = 170.0 + (Float64(n_other_articles) - 450.0) * (36.0 / 50.0)
    display_counts = copy(venue_counts)
    display_counts[1] = other_display_x
    b_xtick_pos = [0.0, 50.0, 100.0, 170.0, 206.0]

    ax2 = review_axis(
        fig[4, 2];
        xlabel = "Number of Articles",
        yticks = (ys_v, venue_labels),
        xticks = (b_xtick_pos, ["0", "50", "100", "450", "500"]),
    )
    barplot!(ax2, ys_v, display_counts; direction = :x, color = venue_colors, width = 0.64)
    draw_axis_frame!(
        ax2,
        0.0,
        232.0,
        0.0,
        Float64(n_v) + 0.65,
        b_xtick_pos;
        break_x = b_break_x,
        bar_y = 1.0,
        bar_h = 0.64,
        dx_gap = 3.2,
        amp = 1.8,
    )
    for idx in 1:n_v
        text!(
            ax2,
            display_counts[idx] + 4.0,
            ys_v[idx];
            text = string(Int(venue_counts[idx])),
            align = (:left, :center),
            fontsize = FIG_STYLE.count_fs,
            color = FIG_STYLE.text,
        )
    end

    add_panel_header!(
        fig,
        6,
        1,
        "C. Spectral Measurement Regime",
        "Mutually Exclusive Regimes (n = $(n_corpus))";
        left_shift = col1_shift,
    )
    add_panel_header!(
        fig,
        6,
        2,
        "D. Decomposition Approach",
        "Non-Exclusive Tags (Sec. 4–8) and Unspecified";
        left_shift = col2_shift,
    )

    # Panel C: Spectral measurement regimes with exact counts.
    ys_c = collect(1.0:Float64(length(regime_labels)))
    c_xmax = 620.0
    c_xtick_pos = [0.0, 200.0, 400.0, 600.0]
    ax3 = review_axis(
        fig[9, 1];
        xlabel = "Number of Articles",
        yticks = (ys_c, regime_labels),
        xticks = c_xtick_pos,
    )
    barplot!(ax3, ys_c, regime_counts; direction = :x, color = regime_colors, width = 0.56)
    draw_axis_frame!(
        ax3,
        0.0,
        c_xmax,
        0.2,
        Float64(length(regime_labels)) + 0.55,
        c_xtick_pos,
    )
    for i in eachindex(regime_counts)
        text!(
            ax3,
            regime_counts[i] + 12.0,
            ys_c[i];
            text = string(Int(regime_counts[i])),
            align = (:left, :center),
            fontsize = FIG_STYLE.count_fs,
            color = FIG_STYLE.text,
        )
    end

    # Panel D: Decomposition approaches + Unspecified across broken bottom spine & twin S-wave.
    ys_d = collect(1.0:Float64(length(approach_labels)))
    d_break_x = 240.0
    unspec_display_x = 278.0 + (Float64(n_unspecified_domain) - 550.0) * (54.0 / 50.0)
    display_approach = copy(approach_counts)
    display_approach[1] = unspec_display_x
    d_xtick_pos = [0.0, 100.0, 200.0, 278.0, 332.0]

    ax4 = review_axis(
        fig[9, 2];
        xlabel = "Number of Articles",
        yticks = (ys_d, approach_labels),
        xticks = (d_xtick_pos, ["0", "100", "200", "550", "600"]),
    )
    barplot!(
        ax4,
        ys_d,
        display_approach;
        direction = :x,
        color = approach_colors,
        width = 0.58,
    )
    draw_axis_frame!(
        ax4,
        0.0,
        378.0,
        0.2,
        Float64(length(approach_labels)) + 0.55,
        d_xtick_pos;
        break_x = d_break_x,
        bar_y = 1.0,
        bar_h = 0.58,
        dx_gap = 5.2,
        amp = 3.0,
    )
    for i in eachindex(approach_counts)
        text!(
            ax4,
            display_approach[i] + 6.5,
            ys_d[i];
            text = string(Int(approach_counts[i])),
            align = (:left, :center),
            fontsize = FIG_STYLE.count_fs,
            color = FIG_STYLE.text,
        )
    end

    rowsize!(fig.layout, 1, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 2, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 3, Fixed(FIG_STYLE.header_gap))
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowsize!(fig.layout, 6, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 7, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 8, Fixed(FIG_STYLE.header_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)

    fig
end

# ╔═╡ 0e9e3de3-c467-41ab-b66b-9a8c28880e50
md"""
# 3. Physical Model, Derived Outputs, and Reference Phantoms

Every material decomposition estimator in Sections 4 through 8 inverts the same underlying X-ray attenuation physics.
To compare projection-domain, image-domain, joint (one-step), learning-based, and single-energy methods on identical ground, this section establishes one unified **volume-fraction** formulation, relates it to the alternative parameterizations used across the literature, introduces the two shared reference phantoms, and defines the universal derived spectral outputs.

### First: How to Read the Symbols in This Section

| Symbol | Plain-English Meaning | Where You See It in Figures 3A–3C |
| :--- | :--- | :--- |
| ``f_m(\mathbf{r})`` | Local **volume fraction** of pure reference material ``m`` at position ``\mathbf{r}`` (Eq. 1) | Ground-truth material maps of both phantoms (Fig. 3A) |
| ``\mu_m(E)`` | Linear attenuation coefficient of pure material ``m`` at X-ray energy ``E`` (in ``\mathrm{cm}^{-1}``) | Material curves and K-edges in Fig. 3B Panel B |
| ``A_{im}`` | Integrated **path length** of material ``m`` along X-ray beam ``i`` (Eq. 2, in ``\mathrm{cm}``) | Subtitle of Fig. 3B Panel A as you move the ray |
| ``S_{ke}`` | Effective air-ray photon weight of spectral channel ``k`` at energy bin ``E_e`` | Dashed air beam and colored channel bands in Fig. 3B Panels B and C |
| ``\lambda_{ik}, Y_{ik}`` | **Expected** and **noisy measured** photon counts in ray ``i``, channel ``k`` (Eqs. 3–4) | Channel counts and domain verdict in Fig. 3B Panel D |
| ``\mathrm{VMI}(E_0), \mathrm{VNC}, Z_{\mathrm{eff}}`` | Secondary **derived outputs** computed from basis maps ``\hat{f}_m(\mathbf{r})`` (Eqs. 5–8) | Switchable basis and derived maps in Fig. 3C Panel A |
| ``\boldsymbol{\Sigma}_f, \mathbf{F}^{-1}`` | **Anti-correlated basis noise covariance** and Cramér-Rao material precision (Eq. 9) | Basis error cloud and scanner precision in Fig. 3C Panels C–D |

## 3.1 Unified Volume-Fraction Model and Polychromatic Forward Physics (Eqs. 1–4)

In diagnostic CT (20 to 140 keV), X-ray attenuation arises primarily from photoelectric absorption and Compton scattering, plus abrupt K-edge absorption jumps when high-atomic-number contrast agents such as iodine (33.2 keV) or gadolinium (50.2 keV) are present.
Expressing each voxel as a mixture of ``M`` reference materials with local volume fractions ``f_m(\mathbf{r}) \ge 0`` gives a linear attenuation model that remains linear in energy ``E``:

```math
\mu(\mathbf{r}, E) = \sum_{m=1}^{M} f_m(\mathbf{r})\,\mu_m(E), \qquad \mu_m(E) = \rho_m^{\mathrm{pure}}\left(\frac{\mu}{\rho}\right)_m(E) \qquad \text{(Eq. 1)}
```

Published papers across Sections 4 through 8 adopt four closely related parameterizations.
Using volume fractions ``f_m(\mathbf{r})`` as the shared core connects directly to every one of them:

| Literature Parameterization | Relation to Volume Fraction ``f_m(\mathbf{r})`` | Where Commonly Used |
| :--- | :--- | :--- |
| **Volume fraction** ``f_m(\mathbf{r})`` | Primary variable (``f_m \ge 0``, optional ``\sum_{m=1}^{M} f_m = 1``) | Image-domain MMD (Mendonça et al., 2014), joint reconstruction (Long and Fessler, 2014), single-energy CT (Xue et al., 2021) |
| **Basis mass density** ``\rho_m(\mathbf{r})`` (``\mathrm{g/cm}^3``) | ``\rho_m(\mathbf{r}) = f_m(\mathbf{r})\,\rho_m^{\mathrm{pure}}`` | Dilute contrast quantification (iodine, gadolinium in ``\mathrm{mg/mL}``), joint benchmarks (Mory et al., 2018), neural networks (Gong et al., 2020) |
| **Mass fraction** ``w_m(\mathbf{r})`` | ``w_m(\mathbf{r}) = \rho_m(\mathbf{r}) / \sum_{j=1}^{M} \rho_j(\mathbf{r})`` with ``\sum_{m=1}^{M} w_m = 1`` | Mass-conserving three-material decomposition without volume conservation (Liu et al., 2009) |
| **Projection-domain path length** ``A_{im}`` (``\mathrm{cm}``) | ``A_{im} = \int_{\mathcal{L}_i} f_m(\mathbf{r})\,\mathrm{d}\ell`` (or areal density ``\rho_m^{\mathrm{pure}} A_{im}`` in ``\mathrm{g/cm}^2``) | Projection-domain calibration and maximum likelihood (Alvarez and Macovski, 1976, Roessl and Proksa, 2007) |

Integrating Eq. (1) along X-ray line ``\mathcal{L}_i`` defines the vector of basis material path lengths ``\mathbf{A}_i = (A_{i1}, \dots, A_{iM})^\top`` (**Eq. 2**).
Passing a polychromatic spectrum through the object attenuates each energy ``E_e`` exponentially, producing the expected count ``\lambda_{ik}`` in spectral channel ``k \in \{1, \dots, K\}`` (**Eq. 3**) and random measured count ``Y_{ik}`` (**Eq. 4**):

```math
A_{im} = \int_{\mathcal{L}_i} f_m(\mathbf{r})\,\mathrm{d}\ell \qquad \text{(Eq. 2)}
```

```math
\lambda_{ik}(\mathbf{A}_i) = \sum_{e=1}^{N_E} S_{ke}\,\exp\!\left[-\sum_{m=1}^{M} A_{im}\,\mu_m(E_e)\right] \qquad \text{(Eq. 3)}
```

```math
Y_{ik} \sim \operatorname{Poisson}(\lambda_{ik}) \qquad \text{(Eq. 4)}
```

Here ``S_{ke}`` bundles the incident tube spectrum, beam filtration, and detector spectral sensitivity for channel ``k`` (weighted by detected energy ``E_e`` on energy-integrating detectors, or integrated across pulse-height thresholds on photon-counting detectors). Real scanners also add electronic noise at low counts and finite detector dispersion ``D_k``.
When ``M \le K`` and the channel spectra span ``M`` independent attenuation directions (for example, two materials under DECT, or two background materials plus a K-edge contrast agent under multi-bin PCCT), the inverse problem is **determined**.
When ``M > K`` (such as three-material decomposition under DECT or multi-material decomposition under SECT with ``K = 1``), Eq. (3) is **underdetermined** and requires explicit closure such as volume conservation (``\sum_{m=1}^M f_m(\mathbf{r}) = 1``), per-voxel material sparsity, or learned anatomical priors.
All reference phantoms, polychromatic spectra, fan-beam projections, and maximum-likelihood decompositions in Sections 3 and 4 are generated reproducibly with `BasisSimulator.jl` and `XrayAttenuation.jl` via `scripts/generate_data.jl` and stored as compact pure-Julia datasets in `data/`.
"""

# ╔═╡ 3a010003-3000-4000-8000-000000000001
let
    d = SEC3A_DATA
    g_hu70 = decode_mat12(d.g_hu70)
    x_hu70 = decode_mat12(d.x_hu70)
    xs = collect(range(-0.5 * d.fov_cm, 0.5 * d.fov_cm; length = d.n_xy))

    fig = Figure(
        size = (1500, 560),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    add_panel_header!(
        fig,
        1,
        1,
        "A. Gammex 472 Rod Phantom",
        "70 keV Reference (Ca 50–600, I 2–20 mg/mL)",
    )
    add_panel_header!(
        fig,
        1,
        2,
        "B. XCAT 1.0 Chest Phantom",
        "70 keV Arterial-Phase Adult Male Chest",
    )
    add_panel_header!(
        fig,
        1,
        3,
        "C. Single-Energy HU Ambiguity",
        "Ca 100 and I 15 mg/mL Overlap at 80 keV";
        left_shift = -78.0,
    )

    ax1 = Axis(
        fig[4, 1];
        aspect = DataAspect(),
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
    )
    heatmap!(ax1, xs, xs, g_hu70; colormap = :grays, colorrange = (-300.0, 600.0))
    # Circle the HU-matched pair: Ca 100 mg/mL (amber) and I 15 mg/mL (purple).
    ang = collect(range(0.0, 2.0 * pi; length = 60))
    r_ring = 1.65
    lines!(
        ax1,
        d.ca100_xy[1] .+ r_ring .* cos.(ang),
        d.ca100_xy[2] .+ r_ring .* sin.(ang);
        color = FIG_STYLE.calcium,
        linewidth = 3.2,
    )
    lines!(
        ax1,
        d.i15_xy[1] .+ r_ring .* cos.(ang),
        d.i15_xy[2] .+ r_ring .* sin.(ang);
        color = FIG_STYLE.iodine,
        linewidth = 3.2,
    )
    lines!(
        ax1,
        [d.ca100_xy[1] + 1.15, 8.8],
        [d.ca100_xy[2] + 1.15, 12.6];
        color = FIG_STYLE.calcium,
        linewidth = 2.4,
    )
    lines!(
        ax1,
        [d.i15_xy[1] + 1.35, 8.8],
        [d.i15_xy[2] - 0.95, -12.6];
        color = FIG_STYLE.iodine,
        linewidth = 2.4,
    )
    draw_pill_box!(ax1, 3.2, 16.9, 12.6, 16.8)
    text!(
        ax1,
        10.05,
        14.7;
        text = "Ca 100 mg/mL",
        align = (:center, :center),
        fontsize = 17,
        font = :bold,
        color = FIG_STYLE.calcium,
    )
    draw_pill_box!(ax1, 4.4, 16.9, -16.8, -12.6)
    text!(
        ax1,
        10.65,
        -14.7;
        text = "I 15 mg/mL",
        align = (:center, :center),
        fontsize = 17,
        font = :bold,
        color = FIG_STYLE.iodine,
    )
    hidedecorations!(ax1)

    ax2 = Axis(
        fig[4, 2];
        aspect = DataAspect(),
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
    )
    heatmap!(ax2, xs, xs, x_hu70; colormap = :grays, colorrange = (-1000.0, 600.0))
    hidedecorations!(ax2)

    ax3 = standard_axis(
        fig[4, 3];
        xlabel = "X-Ray Energy (keV)",
        ylabel = "CT Number (HU)",
        xticks = [40.0, 60.0, 80.0, 100.0, 120.0, 140.0],
        yticks = [-200.0, 0.0, 400.0, 800.0, 1200.0],
    )
    Ee = decode_vec(d.Ee)
    hu_ca100 = decode_vec(d.hu_ca100)
    hu_i15 = decode_vec(d.hu_i15)
    hu_i10 = decode_vec(d.hu_i10)
    hu_adip = decode_vec(d.hu_adip)

    hlines!(ax3, 0.0; color = FIG_STYLE.water, linestyle = :dash, linewidth = 2.0)
    lines!(ax3, Ee, hu_adip; color = FIG_STYLE.adipose, linewidth = 2.8)
    lines!(ax3, Ee, hu_ca100; color = FIG_STYLE.calcium, linewidth = 3.4)
    lines!(ax3, Ee, hu_i15; color = FIG_STYLE.iodine, linewidth = 3.4)
    lines!(
        ax3,
        Ee,
        hu_i10;
        color = (FIG_STYLE.iodine, 0.55),
        linestyle = :dash,
        linewidth = 2.4,
    )

    # Mark exact crossover at 80 keV (~275 vs 276 HU).
    idx80 = argmin(abs.(Ee .- 80.0))
    vlines!(ax3, 80.0; color = FIG_STYLE.ray, linestyle = :dot, linewidth = 2.2)
    scatter!(ax3, [80.0], [hu_ca100[idx80]]; color = FIG_STYLE.ray, markersize = 14)
    draw_pill_box!(ax3, 85.0, 138.0, 360.0, 560.0)
    text!(
        ax3,
        111.5,
        495.0;
        text = "Overlap at 80 keV",
        align = (:center, :center),
        fontsize = 16,
        font = :bold,
        color = FIG_STYLE.ray,
    )
    text!(
        ax3,
        111.5,
        415.0;
        text = "275 vs. 276 HU",
        align = (:center, :center),
        fontsize = 16,
        color = FIG_STYLE.text,
    )

    draw_legend_pill!(
        ax3,
        85.0,
        138.0,
        750.0,
        1310.0,
        LegendEntry[
            le_line("Iodine 15 mg/mL", FIG_STYLE.iodine; lw = 3.4),
            le_line("Calcium 100 mg/mL", FIG_STYLE.calcium; lw = 3.4),
            le_line("Iodine 10 mg/mL", FIG_STYLE.iodine; alpha = 0.55, style = 1, lw = 2.4),
            le_line("Water (0 HU)", FIG_STYLE.water; style = 1, lw = 2.0),
            le_line("Adipose Tissue", FIG_STYLE.adipose; lw = 2.8),
        ];
        ncols = 1,
        fontsize = 16,
    )
    xlims!(ax3, 40.0, 140.0)
    ylims!(ax3, -220.0, 1360.0)

    rowsize!(fig.layout, 1, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 2, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 3, Fixed(FIG_STYLE.header_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 3b010001-3000-4000-8000-000000000001
md"""
## 3.2 Polychromatic Beam Hardening and Hardware Constraints

Two physical realities shape the choice of decomposition domain across clinical CT scanners.
First, because low-energy photons attenuate far more strongly than high-energy photons, the exiting polychromatic spectrum in Eq. (3) shifts upward in mean energy along thick or dense paths (**beam hardening**), creating a nonlinear mapping between path lengths ``\mathbf{A}_i`` and measured log-attenuations.
Second, scanner hardware dictates whether all ``K`` spectral channels sample geometrically identical X-ray rays, which determines whether projection-domain decomposition can be applied directly:

| Scanner Architecture | Spectral Channels (``K``) | Matched Rays? | Key Hardware Constraint | Primary Decomposition Domains |
| :--- | :---: | :---: | :--- | :--- |
| **Dual-Source DECT** | 2 (80 / 140Sn kVp) | No (orthogonal tubes, ~90–95° offset) | Cross-scatter, smaller secondary FOV, unmatched projection rays | Image-domain, joint (one-step) |
| **Rapid kVp-Switching DECT** | 2 (80 / 140 kVp) | Nearly (adjacent view interpolation) | Limited tube-current modulation, residual view mismatch | Projection-domain, joint (one-step) |
| **Dual-Layer DECT** | 2 (top / bottom scintillator) | Yes (exact ray coincidence) | Broader spectral overlap between layers | Projection-domain, image-domain, joint |
| **Split-Filter DECT** | 2 (Au / Sn split beam) | No (helical axial offset) | Longitudinal interpolation and motion sensitivity | Image-domain |
| **Photon-Counting CT (PCCT)** | ``K \ge 2`` (typically 2–4+ bins) | Yes (exact ray coincidence) | Charge sharing, pulse pile-up, fluorescence escape | Projection-domain, image-domain, joint |
| **Single-Energy CT (SECT)** | 1 | Not applicable | Zero spectral diversity (``M > K`` for all multi-material tasks) | Prior-driven model-based and learned (Section 8) |

Use the controls below to switch among four 3D CT scanner architectures (**Dual-Source DECT**, **Dual-Layer DECT**, **4-Bin PCCT**, and **Single-Energy CT**), drag the 3D scanner view to inspect ray coincidence around the Gammex 472 phantom, and sweep the active X-ray beam to watch Eqs. (1)–(4) respond live.
"""

# ╔═╡ 3b010002-3000-4000-8000-000000000001
md"""
**Scanner Architecture (3D Geometry and Spectral Channels):** $(@bind sec3_scanner Select(["dualsource" => "Dual-Source DECT (80 / 140Sn kVp, 90° Offset Tubes, Unmatched Rays)", "duallayer" => "Dual-Layer DECT (120 kVp, Stacked Detector, Exact Matched Rays)", "pcct" => "4-Bin Photon-Counting CT (140 kVp, Multi-Bin Detector, Exact Matched Rays)", "sect" => "Single-Energy CT (120 kVp, K = 1, Zero Spectral Diversity)"]; default = "dualsource"))

**Aim X-Ray Beam Across Phantom (Detector Channel):** $(@bind sec3_ray_col Slider(36:2:220, default = 144, show_value = true))
"""

# ╔═╡ 3b010003-3000-4000-8000-000000000001
let
    d = SEC3B_DATA
    E_vec = decode_vec(d.E)
    mu_water_v = decode_vec(d.mu_water)
    mu_bone_v = decode_vec(d.mu_bone)
    mu_i_10mg_v = decode_vec(d.mu_i_10mg)
    mu_gd_10mg_v = decode_vec(d.mu_gd_10mg)
    mu_ca_mass_v = decode_vec(d.mu_ca_mass)
    mu_i_mass_v = decode_vec(d.mu_i_mass)
    ray_angles_v = decode_vec(d.ray_angles)
    A_water_v = decode_vec(d.A_water)
    A_ca_g_v = decode_vec(d.A_ca_g)
    A_i_g_v = decode_vec(d.A_i_g)
    col = clamp(Int(sec3_ray_col), 1, length(ray_angles_v))
    arch = String(sec3_scanner)
    is_ds = (arch == "dualsource")
    is_dl = (arch == "duallayer")
    is_pcct = (arch == "pcct")
    is_sect = (arch == "sect")

    Aw = A_water_v[col]
    Aca = A_ca_g_v[col]
    Ai = A_i_g_v[col]

    E = E_vec
    nE = length(E)
    trans = Vector{Float64}(undef, nE)
    for e in 1:nE
        trans[e] = exp(-(Aw * mu_water_v[e] + Aca * mu_ca_mass_v[e] + Ai * mu_i_mass_v[e]))
    end

    S_mat = is_pcct ?
        decode_mat18(d.pcct_S) :
        (
            is_dl ?
                decode_mat18(d.dl_S) :
                (is_sect ? decode_mat18(d.sect_S) : decode_mat18(d.dect_S))
        )
    K = is_pcct ? 4 : (is_sect ? 1 : 2)
    exiting = Vector{Vector{Float64}}(undef, K)
    lambdas = Vector{Float64}(undef, K)
    entering_sum = zeros(Float64, nE)
    for k in 1:K
        exk = Vector{Float64}(undef, nE)
        sk = 0.0
        for e in 1:nE
            s_val = S_mat[k, e]
            entering_sum[e] += s_val
            v = s_val * trans[e]
            exk[e] = v
            sk += v
        end
        exiting[k] = exk
        lambdas[k] = sk
    end

    ch_colors = is_pcct ?
        String[FIG_STYLE.bin1, FIG_STYLE.bin2, FIG_STYLE.bin3, FIG_STYLE.bin4] :
        (is_sect ? String[FIG_STYLE.gray_dark] : String[FIG_STYLE.water, FIG_STYLE.bin3])
    ch_names = is_pcct ?
        String["B1 (20–35)", "B2 (35–55)", "B3 (55–70)", "B4 (70+)"] :
        (
            is_dl ?
                String["Top Layer (Low)", "Bottom Layer (High)"] :
                (
                    is_sect ?
                        String["120 kVp EID (K = 1)"] :
                        String["Tube A (80 kVp)", "Tube B (140Sn)"]
                )
        )

    gamma_ray = ray_angles_v[col]

    fig = Figure(
        size = (1500, 1200),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    # Panel A: Real 3D Rotatable CT Scanner Architecture + 3D Gammex 472 Phantom!
    panelA_sub = is_ds ?
        "Drag to Rotate | Two 90°-Offset Tubes → Unmatched Rays" :
        (
            is_dl ?
                "Drag to Rotate | Stacked Scintillators → Exact Matched Rays" :
                (
                    is_pcct ?
                        "Drag to Rotate | 4-Bin CdTe Detector → Exact Matched Rays" :
                        "Drag to Rotate | Single 120 kVp Beam → Zero Spectral Diversity"
                )
        )
    add_panel_header!(fig, 1, 1, "A. 3D CT Scanner & Ray Geometry (Eq. 2)", panelA_sub)
    axA = Axis3(
        fig[4, 1];
        xlabel = "X (cm)",
        ylabel = "Y (cm)",
        zlabel = "Z (cm)",
        zticks = ([-15.0, 0.0, 15.0], ["-15", "0", "+15"]),
        limits = ((-68.0, 68.0), (-68.0, 68.0), (-22.0, 22.0)),
        xlabelsize = 19,
        ylabelsize = 19,
        zlabelsize = 19,
        xticklabelsize = 15,
        yticklabelsize = 15,
        zticklabelsize = 15,
        azimuth = -0.82,
        elevation = 0.56,
    )
    # 3D Gantry bore ring at z = 0.
    n_g = 96
    gx = Vector{Float64}(undef, n_g)
    gy = Vector{Float64}(undef, n_g)
    gz = zeros(Float64, n_g)
    for k in 1:n_g
        th = 2.0 * pi * Float64(k - 1) / Float64(n_g - 1)
        gx[k] = 63.0 * cos(th)
        gy[k] = 63.0 * sin(th)
    end
    lines!(axA, gx, gy, gz; color = (FIG_STYLE.gray_light, 0.95), linewidth = 3.0)
    draw_gammex_3d!(axA; outer_is_gd = false)

    if is_ds
        # Dual-Source DECT: Tube A (80 kVp, blue) at 0° + Tube B (140Sn kVp, teal) at 90°!
        draw_scanner_arm_3d!(
            axA,
            0.0,
            61.0,
            111.3,
            FIG_STYLE.water,
            FIG_STYLE.water,
            FIG_STYLE.water,
            gamma_ray;
            fan_half = 0.34,
        )
        draw_scanner_arm_3d!(
            axA,
            0.5 * pi,
            61.0,
            111.3,
            FIG_STYLE.bin3,
            FIG_STYLE.bin3,
            FIG_STYLE.ray,
            -0.5 * gamma_ray;
            fan_half = 0.28,
        )
    elseif is_dl
        # Dual-Layer DECT: Single tube + 2 stacked scintillator arcs capturing exact same ray!
        draw_scanner_arm_3d!(
            axA,
            0.0,
            61.0,
            108.0,
            "#334155",
            FIG_STYLE.water,
            FIG_STYLE.ray,
            gamma_ray;
            fan_half = 0.34,
            dual_layer = true,
        )
    elseif is_pcct
        # 4-Bin PCCT: Single tube + multi-bin CdTe detector arc!
        draw_scanner_arm_3d!(
            axA,
            0.0,
            61.0,
            111.3,
            "#334155",
            FIG_STYLE.bin2,
            FIG_STYLE.ray,
            gamma_ray;
            fan_half = 0.34,
        )
    else
        # Single-Energy CT: Single tube + conventional EID arc!
        draw_scanner_arm_3d!(
            axA,
            0.0,
            61.0,
            111.3,
            "#334155",
            FIG_STYLE.muted,
            FIG_STYLE.ray,
            gamma_ray;
            fan_half = 0.34,
        )
    end

    # Panel B: Basis linear attenuation curves + active scanner spectral channels.
    add_panel_header!(
        fig,
        1,
        2,
        "B. Material Attenuation & Channels (Eq. 1)",
        @sprintf(
            "Ray Path: %.1f cm Water, %.0f mg/cm² Ca, %.0f mg/cm² I",
            Aw,
            1000.0 * Aca,
            1000.0 * Ai,
        );
        left_shift = -78.0,
    )
    axB = Axis(
        fig[4, 2];
        xlabel = "X-Ray Energy (keV)",
        ylabel = "Attenuation Coefficient (cm⁻¹)",
        yscale = log10,
        xticks = [20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0],
        yticks = ([0.01, 0.1, 1.0, 10.0], ["0.01", "0.1", "1", "10"]),
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    if is_pcct
        be = [20.0, 35.0, 55.0, 70.0, 140.0]
        ba = [0.16, 0.12, 0.1, 0.08]
        bl = ["B1", "B2", "B3", "B4"]
        for k in 1:4
            vspan!(axB, be[k], be[k + 1]; color = (ch_colors[k], ba[k]))
            text!(
                axB,
                0.5 * (be[k] + be[k + 1]),
                0.0056;
                text = bl[k],
                align = (:center, :center),
                fontsize = 16,
                font = :bold,
                color = FIG_STYLE.gray_dark,
            )
        end
        vlines!(axB, 35.0; color = FIG_STYLE.muted, linestyle = :dash, linewidth = 1.6)
        vlines!(axB, 55.0; color = FIG_STYLE.muted, linestyle = :dash, linewidth = 1.6)
        vlines!(axB, 70.0; color = FIG_STYLE.muted, linestyle = :dash, linewidth = 1.6)
    elseif is_sect
        vspan!(axB, 25.0, 120.0; color = (FIG_STYLE.muted, 0.14))
        text!(
            axB,
            72.0,
            0.0056;
            text = "Single 120 kVp Channel (K = 1)",
            align = (:center, :center),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.gray_dark,
        )
    elseif is_dl
        vspan!(axB, 25.0, 120.0; color = (FIG_STYLE.water, 0.08))
        vspan!(axB, 55.0, 120.0; color = (FIG_STYLE.bin3, 0.08))
        text!(
            axB,
            42.0,
            0.0056;
            text = "Top Layer",
            align = (:center, :center),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.water,
        )
        text!(
            axB,
            92.0,
            0.0056;
            text = "Overlapping Bottom Layer",
            align = (:center, :center),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.bin3,
        )
    else
        vspan!(axB, 25.0, 80.0; color = (FIG_STYLE.water, 0.09))
        vspan!(axB, 80.0, 140.0; color = (FIG_STYLE.bin3, 0.09))
        text!(
            axB,
            52.0,
            0.0056;
            text = "Tube A (80 kVp)",
            align = (:center, :center),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.water,
        )
        text!(
            axB,
            110.0,
            0.0056;
            text = "Tube B (140Sn kVp)",
            align = (:center, :center),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.bin3,
        )
    end
    lines!(axB, E, mu_water_v; color = FIG_STYLE.water, linewidth = 3.2)
    lines!(axB, E, mu_bone_v; color = FIG_STYLE.calcium, linewidth = 3.2)
    lines!(axB, E, mu_i_10mg_v; color = FIG_STYLE.iodine, linewidth = 3.2)
    lines!(axB, E, mu_gd_10mg_v; color = FIG_STYLE.gadolinium, linewidth = 3.2)
    draw_legend_pill!(
        axB,
        74.0,
        138.0,
        1.15,
        11.8,
        LegendEntry[
            le_line("Cortical Bone", FIG_STYLE.calcium; lw = 3.2),
            le_line("Water", FIG_STYLE.water; lw = 3.2),
            le_line("Iodine (33.2 keV Edge)", FIG_STYLE.iodine; lw = 3.2),
            le_line("Gadolinium (50.2 keV Edge)", FIG_STYLE.gadolinium; lw = 3.2),
        ];
        ncols = 1,
        ylog = true,
        fontsize = 15,
    )
    xlims!(axB, 20.0, 140.0)
    ylims!(axB, 0.0038, 15.0)

    # Panel C: Exiting polychromatic photon spectra vs. entering air beam (Eq. 3).
    add_panel_header!(
        fig,
        6,
        1,
        "C. Exiting Polychromatic Spectra (Eq. 3)",
        "Low-Energy Depletion Shifts Surviving Spectrum Rightward";
        left_shift = -62.0,
    )
    axC = Axis(
        fig[9, 1];
        xlabel = "X-Ray Energy (keV)",
        ylabel = "Exiting Photons per 0.5 keV",
        xticks = [20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0],
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    ymax_c = 1.0e-6
    for k in 1:K
        for e in 1:nE
            if exiting[k][e] > ymax_c
                ymax_c = exiting[k][e]
            end
        end
    end
    ent_max = 1.0e-6
    for e in 1:nE
        if entering_sum[e] > ent_max
            ent_max = entering_sum[e]
        end
    end
    ent_scaled = Vector{Float64}(undef, nE)
    for e in 1:nE
        ent_scaled[e] = 0.62 * ymax_c * (entering_sum[e] / ent_max)
    end
    zeros_e = zeros(Float64, nE)
    lines!(axC, E, ent_scaled; color = FIG_STYLE.muted, linestyle = :dash, linewidth = 2.6)
    vlines!(axC, 50.2; color = FIG_STYLE.gadolinium, linestyle = :dot, linewidth = 2.2)
    for k in 1:K
        band!(axC, E, zeros_e, exiting[k]; color = (ch_colors[k], 0.36))
        lines!(axC, E, exiting[k]; color = ch_colors[k], linewidth = 2.4)
    end
    yC_top = 1.68 * ymax_c
    leg_c_entries = is_pcct ?
        LegendEntry[
            le_line("Entering Beam (Air)", FIG_STYLE.muted; style = 1, lw = 2.6),
            le_line("Gd K-Edge (50.2)", FIG_STYLE.gadolinium; style = 2, lw = 2.2),
            le_box("Bin 1 (20–35 keV)", FIG_STYLE.bin1),
            le_box("Bin 2 (35–55 keV)", FIG_STYLE.bin2),
            le_box("Bin 3 (55–70 keV)", FIG_STYLE.bin3),
            le_box("Bin 4 (70+ keV)", FIG_STYLE.bin4),
        ] :
        (
            is_sect ?
                LegendEntry[
                    le_line("Entering Beam (Air)", FIG_STYLE.muted; style = 1, lw = 2.6),
                    le_box("Surviving 120 kVp", FIG_STYLE.gray_dark),
                ] :
                LegendEntry[
                    le_line("Entering Beam (Air)", FIG_STYLE.muted; style = 1, lw = 2.6),
                    le_line("Gd K-Edge (50.2)", FIG_STYLE.gadolinium; style = 2, lw = 2.2),
                    le_box(is_dl ? "Top Layer (Low)" : "Tube A (80 kVp)", FIG_STYLE.water),
                    le_box(
                        is_dl ? "Bottom Layer (High)" : "Tube B (140Sn)",
                        FIG_STYLE.bin3,
                    ),
                ]
        )
    draw_legend_pill!(
        axC,
        24.0,
        138.0,
        1.12 * ymax_c,
        1.62 * ymax_c,
        leg_c_entries;
        ncols = 2,
        fontsize = 15,
    )
    xlims!(axC, 20.0, 140.0)
    ylims!(axC, 0.0, yC_top)

    # Panel D: Expected counts + clear Review-Paper Decomposition-Domain Verdict!
    verdict_sub = is_ds ?
        "Unmatched Rays → Image-Domain (Sec. 5) or Joint (Sec. 6)" :
        (
            is_dl ?
                "Matched Rays (K = 2) → Projection-Domain (Sec. 4) Capable" :
                (
                    is_pcct ?
                        "Matched Rays (K = 4) → Projection-Domain K-Edge (Sec. 4.3)" :
                        "K = 1 Underdetermined → Prior / Learned SECT Only (Sec. 8)"
                )
        )
    add_panel_header!(
        fig,
        6,
        2,
        "D. Channel Counts & Decomposition Domain",
        verdict_sub;
        left_shift = -78.0,
    )
    xt_d = is_pcct ?
        Float64[1.0, 2.0, 3.0, 4.0] :
        (is_sect ? Float64[1.0] : Float64[1.0, 2.0])
    axD = Axis(
        fig[9, 2];
        xlabel = is_pcct ?
            "Photon-Counting Energy Bin (keV)" :
            "Spectral Measurement Channel",
        ylabel = "Expected Photons per Ray (Eqs. 3–4)",
        xticks = (xt_d, ch_names),
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    bar_hw = is_pcct ? 0.3 : 0.24
    yD_max = 10.0
    for k in 1:K
        xk = Float64(k)
        lam = lambdas[k]
        poly!(
            axD,
            [
                (xk - bar_hw, 0.0),
                (xk + bar_hw, 0.0),
                (xk + bar_hw, lam),
                (xk - bar_hw, lam),
            ];
            color = ch_colors[k],
            strokewidth = 0,
        )
        sd = sqrt(max(lam, 0.0))
        lo = max(lam - sd, 0.0)
        hi = lam + sd
        if hi > yD_max
            yD_max = hi
        end
        lines!(axD, [xk, xk], [lo, hi]; color = FIG_STYLE.text, linewidth = 2.6)
        lines!(
            axD,
            [xk - 0.09, xk + 0.09],
            [lo, lo];
            color = FIG_STYLE.text,
            linewidth = 2.6,
        )
        lines!(
            axD,
            [xk - 0.09, xk + 0.09],
            [hi, hi];
            color = FIG_STYLE.text,
            linewidth = 2.6,
        )
    end
    for k in 1:K
        xk = Float64(k)
        top_k = lambdas[k] + sqrt(max(lambdas[k], 0.0))
        text!(
            axD,
            xk,
            top_k + 0.04 * yD_max;
            text = @sprintf("%.0f", lambdas[k]),
            align = (:center, :bottom),
            fontsize = 19,
            font = :bold,
            color = FIG_STYLE.text,
        )
    end
    xlims!(axD, 0.35, Float64(K) + 0.65)
    ylims!(axD, 0.0, 1.24 * yD_max)

    rowsize!(fig.layout, 1, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 2, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 3, Fixed(FIG_STYLE.header_gap))
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowsize!(fig.layout, 6, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 7, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 8, Fixed(FIG_STYLE.header_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 3b010004-3000-4000-8000-000000000001
md"""
### Step-by-Step Guide to Figure 3B (Connecting Hardware Geometry to Sections 4–8)

1. **Panel A (3D Scanner & Ray Coincidence, Eq. 2):** Drag the 3D view to rotate the gantry around the Gammex 472 phantom (amber inner calcium rods, purple outer iodine rods). Under **Dual-Source DECT**, Tube A (`80 kVp`, blue) and Tube B (`140Sn kVp`, teal) sit `90°` apart so their beams intersect different material paths at every view angle, blocking direct projection-domain decomposition. Switch to **Dual-Layer DECT** or **4-Bin PCCT** to see exact ray coincidence along a single beam.
2. **Panel B (Spectral Separation vs. Overlap, Eq. 1):** Compare the tin-filtered separation of Dual-Source DECT (`80 / 140Sn kVp`) with the broader overlapping top/bottom scintillator responses of Dual-Layer DECT and the sharp threshold bins of 4-Bin PCCT around the iodine (`33.2 keV`) and gadolinium (`50.2 keV`) K-edges.
3. **Panel C (Polychromatic Beam Hardening, Eq. 3):** Sweep the detector channel slider from air (`36`) through the dense center rods (`144`). Low-energy photons deplete rapidly, shifting every surviving curve rightward toward higher mean energy and bending Eq. (3) away from linearity.
4. **Panel D (Channel Counts & Review-Paper Roadmap, Eqs. 3–4):** The subtitle links each hardware configuration directly to the decomposition families reviewed in Sections 4 through 8.

## 3.3 Basis Material Space, Noise Covariance, and Derived Outputs (Eqs. 5–9)

The **primary outputs** of material decomposition are the spatial basis volume-fraction maps ``\hat{f}_m(\mathbf{r})`` (or equivalently basis mass densities ``\hat{\rho}_m(\mathbf{r}) = \hat{f}_m(\mathbf{r})\,\rho_m^{\mathrm{pure}}``).
Two geometric principles govern what basis maps can be separated and how noisy they become:

- **Attenuation-space rank and K-edge dimensionality:** Without a K-edge inside the diagnostic beam, all biological tissues (adipose, water, muscle, calcium) lie almost flat on a **two-dimensional photoelectric–Compton sheet** in multi-energy attenuation space. A two-channel DECT scan spans any two basis materials on that sheet, whereas separating three non-K-edge materials requires an extra physical closure such as volume conservation (Section 5). Introducing a high-``Z`` K-edge agent such as gadolinium (`50.2 keV`) lifts its attenuation vector perpendicularly **out of the 2D sheet into a third dimension**, enabling unconstrained three-material separation under ``K \ge 3`` PCCT (Section 4.3).
- **Anti-correlated basis noise and Cramér-Rao precision (Eq. 9):** Spectral overlap makes the forward Jacobian ``\mathbf{J}`` (``J_{km} = \partial \lambda_k / \partial A_m``) ill-conditioned, yielding strongly **negatively correlated** basis errors (``\Sigma_{12} < 0``) governed by the Fisher inverse:

```math
\boldsymbol{\Sigma}_A = \left(\mathbf{J}^\top \boldsymbol{\Lambda}^{-1} \mathbf{J}\right)^{-1}, \qquad \rho_{12} = \frac{\Sigma_{12}}{\sqrt{\Sigma_{11}\Sigma_{22}}} < 0 \qquad \text{(Eq. 9)}
```

Once basis maps ``\hat{f}_m(\mathbf{r})`` are estimated by any method in Sections 4 through 8, secondary clinical outputs follow linearly or algebraically from them:

1. **Virtual Monoenergetic Image (VMI, Eq. 5):** ``\hat{\mu}(\mathbf{r}, E_0) = \sum_{m=1}^{M} \hat{f}_m(\mathbf{r})\,\mu_m(E_0)`` scaled to HU relative to water ``\mu_{\mathrm{w}}(E_0)`` (whose variance minimizes near `70 keV` where anti-correlated basis noise cancels).
2. **Virtual Non-Contrast Image (VNC, Eq. 6):** ``\hat{\mu}_{\mathrm{VNC}}(\mathbf{r}, E_{\mathrm{ref}}) = \sum_{m \neq \mathrm{I}} \hat{f}_m(\mathbf{r})\,\mu_m(E_{\mathrm{ref}})`` removing contrast while retaining soft tissue and calcium.
3. **Relative Electron Density (``\rho_e``, Eq. 7) and Effective Atomic Number (``Z_{\mathrm{eff}}``, Eq. 8):**

```math
\hat{\rho}_e(\mathbf{r}) = \sum_{m=1}^{M} \hat{f}_m(\mathbf{r})\,\rho_{e,m} \quad \text{(Eq. 7)}, \qquad \hat{Z}_{\mathrm{eff}}(\mathbf{r}) = \left(\frac{\sum_{m=1}^{M} \hat{f}_m(\mathbf{r})\,\rho_{e,m}\,Z_m^{\beta}}{\hat{\rho}_e(\mathbf{r})}\right)^{1/\beta} \quad \text{(Eq. 8)}
```

Use the selector below to inspect the **primary basis material maps** alongside the **derived spectral outputs** on Gammex 472, rotate the 3D attenuation-space material manifold, and compare Cramér-Rao material-decomposition noise across scanner architectures.
"""

# ╔═╡ 3c010001-3000-4000-8000-000000000001
md"""
**Inspect Ground-Truth Material Basis or Derived Output (Panel A):** $(@bind sec3_map_mode Select(["ca" => "Primary Basis: Calcium Concentration (mg/mL)", "iodine" => "Primary Basis: Iodine Concentration (mg/mL)", "water" => "Primary Basis: Water Volume Fraction f_w", "vmi70" => "Derived Output: VMI at 70 keV (Eq. 5)", "vnc" => "Derived Output: VNC Image (Eq. 6)", "zeff" => "Derived Output: Effective Atomic Number Z_eff (Eq. 8)"]; default = "ca"))
"""

# ╔═╡ 3c010002-3000-4000-8000-000000000001
let
    d = SEC3C_DATA
    w3_v = decode_vec(d.w3)
    ad3_v = decode_vec(d.ad3)
    ca_x_v = decode_vec(d.ca_x)
    ca_y_v = decode_vec(d.ca_y)
    ca_z_v = decode_vec(d.ca_z)
    io_x_v = decode_vec(d.io_x)
    io_y_v = decode_vec(d.io_y)
    io_z_v = decode_vec(d.io_z)
    gd_x_v = decode_vec(d.gd_x)
    gd_y_v = decode_vec(d.gd_y)
    gd_z_v = decode_vec(d.gd_z)
    dw_dl_v = decode_vec(d.dw_dl)
    di_dl_v = decode_vec(d.di_dl)
    dw_ds_v = decode_vec(d.dw_ds)
    di_ds_v = decode_vec(d.di_ds)
    dw_pcct_v = decode_vec(d.dw_pcct)
    di_pcct_v = decode_vec(d.di_pcct)
    sig_w_pct_v = decode_vec(d.sig_w_pct)
    sig_i_v = decode_vec(d.sig_i)
    mode = String(sec3_map_mode)

    img_mat = mode == "ca" ?
        decode_mat12(d.ca_mat) :
        (
            mode == "iodine" ?
                decode_mat12(d.io_mat) :
                (
                    mode == "water" ?
                        decode_mat12(d.w_mat) :
                        (
                            mode == "vmi70" ?
                                decode_mat12(d.vmi70_mat) :
                                (
                                    mode == "vnc" ?
                                        decode_mat12(d.vnc_mat) :
                                        decode_mat12(d.zeff_mat)
                                )
                        )
                )
        )
    crange = mode == "ca" ?
        (0.0, 600.0) :
        (
            mode == "iodine" ?
                (0.0, 20.0) :
                (
                    mode == "water" ?
                        (0.0, 1.15) :
                        (mode == "zeff" ? (5.0, 14.0) : (-300.0, 800.0))
                )
        )
    panelA_title = mode == "ca" ?
        "A. Primary Basis: Calcium Map" :
        (
            mode == "iodine" ?
                "A. Primary Basis: Iodine Map" :
                (
                    mode == "water" ?
                        "A. Primary Basis: Water Fraction" :
                        (
                            mode == "vmi70" ?
                                "A. Derived Output: 70 keV VMI" :
                                (
                                    mode == "vnc" ?
                                        "A. Derived Output: VNC Image" :
                                        "A. Derived Output: Effective Z"
                                )
                        )
                )
        )
    panelA_sub = mode == "ca" ?
        "Inner Ring Only (50–600 mg/mL), Iodine = 0" :
        (
            mode == "iodine" ?
                "Outer Ring Only (2–20 mg/mL), Calcium = 0" :
                (
                    mode == "water" ?
                        "Uniform Solid Water Disk (f = 1.0 Inside Phantom)" :
                        (
                            mode == "vmi70" ?
                                "Eq. (5): Linear Combination of Basis Maps" :
                                (
                                    mode == "vnc" ?
                                        "Eq. (6): Iodine Zeroed, Calcium Preserved" :
                                        "Eq. (8): Atomic Number Map Computed From f_m"
                                )
                        )
                )
        )

    nx_p = size(img_mat, 1)
    xs = Vector{Float64}(undef, nx_p)
    for i in 1:nx_p
        xs[i] = -0.5 * d.fov_cm + d.fov_cm * Float64(i - 1) / Float64(nx_p - 1)
    end

    fig = Figure(
        size = (1500, 1140),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    add_panel_header!(fig, 1, 1, panelA_title, panelA_sub)
    add_panel_header!(
        fig,
        1,
        2,
        "B. 3D Attenuation-Space Geometry",
        "Drag to Rotate | Non-K-Edge Lies on 2D Sheet, Gd Lifts Into 3D",
    )
    add_panel_header!(
        fig,
        6,
        1,
        "C. Anti-Correlated Basis Noise (Eq. 9)",
        @sprintf(
            "Dual-Layer ρ = %.2f | Dual-Source ρ = %.2f | PCCT ρ = %.2f",
            d.rho_dl,
            d.rho_ds,
            d.rho_pcct,
        );
        left_shift = -62.0,
    )
    add_panel_header!(
        fig,
        6,
        2,
        "D. Cramér-Rao Material Precision (Eq. 9)",
        "Matched Clinical Dose: Spectral Separation Shrinks Basis Noise";
        left_shift = -78.0,
    )

    ax1 = Axis(
        fig[4, 1];
        aspect = DataAspect(),
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
    )
    heatmap!(ax1, xs, xs, img_mat; colormap = :grays, colorrange = crange)
    hidedecorations!(ax1)

    # Panel B: Real 3D Rotatable Attenuation-Space Material Manifold!
    ax2 = Axis3(
        fig[4, 2];
        xlabel = "μ at 42 keV (cm⁻¹)",
        ylabel = "μ at 56 keV (cm⁻¹)",
        zlabel = "μ at 95 keV (cm⁻¹)",
        limits = ((0.12, 1.4), (0.12, 0.72), (0.1, 0.36)),
        xlabelsize = 18,
        ylabelsize = 18,
        zlabelsize = 18,
        xticklabelsize = 14,
        yticklabelsize = 14,
        zticklabelsize = 14,
        azimuth = -0.62,
        elevation = 0.42,
    )
    # 2D Photoelectric-Compton sheet spanned by Water and Calcium (all non-K-edge tissues lie flat on this sheet!).
    v1x = w3_v[1]
    v1y = w3_v[2]
    v1z = w3_v[3]
    v2x = ca_x_v[end] - v1x
    v2y = ca_y_v[end] - v1y
    v2z = ca_z_v[end] - v1z
    Xs = Matrix{Float64}(undef, 2, 2)
    Ys = Matrix{Float64}(undef, 2, 2)
    Zs = Matrix{Float64}(undef, 2, 2)
    s_u = (0.55, 1.35)
    s_v = (-0.05, 1.05)
    for j in 1:2, i in 1:2
        Xs[i, j] = s_u[i] * v1x + s_v[j] * v2x
        Ys[i, j] = s_u[i] * v1y + s_v[j] * v2y
        Zs[i, j] = s_u[i] * v1z + s_v[j] * v2z
    end
    surface!(ax2, Xs, Ys, Zs; color = (FIG_STYLE.gray_light, 0.28))

    # Plot Calcium ladder (amber, lies flat on sheet), Iodine ladder (purple), and Gadolinium ladder (green, LIFTS OFF sheet!).
    lines!(ax2, ca_x_v, ca_y_v, ca_z_v; color = FIG_STYLE.calcium, linewidth = 4.0)
    scatter!(ax2, ca_x_v, ca_y_v, ca_z_v; color = FIG_STYLE.calcium, markersize = 11)
    lines!(ax2, io_x_v, io_y_v, io_z_v; color = FIG_STYLE.iodine, linewidth = 3.2)
    scatter!(ax2, io_x_v, io_y_v, io_z_v; color = FIG_STYLE.iodine, markersize = 9)
    lines!(ax2, gd_x_v, gd_y_v, gd_z_v; color = FIG_STYLE.gadolinium, linewidth = 4.6)
    scatter!(ax2, gd_x_v, gd_y_v, gd_z_v; color = FIG_STYLE.gadolinium, markersize = 12)
    # Mark Adipose and Water on the 2D sheet.
    scatter!(
        ax2,
        [ad3_v[1]],
        [ad3_v[2]],
        [ad3_v[3]];
        color = FIG_STYLE.adipose,
        markersize = 13,
    )
    scatter!(ax2, [w3_v[1]], [w3_v[2]], [w3_v[3]]; color = FIG_STYLE.water, markersize = 15)

    # Panel C: Anti-correlated basis material noise clouds (Dual-Layer vs Dual-Source vs 4-Bin PCCT).
    ax3 = Axis(
        fig[9, 1];
        xlabel = "Water Volume-Fraction Error (Δf)",
        ylabel = "Iodine Error (mg/mL)",
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    hlines!(ax3, 0.0; color = FIG_STYLE.gray_light, linewidth = 1.6)
    vlines!(ax3, 0.0; color = FIG_STYLE.gray_light, linewidth = 1.6)
    scatter!(ax3, dw_dl_v, di_dl_v; color = (FIG_STYLE.muted, 0.45), markersize = 9)
    scatter!(ax3, dw_ds_v, di_ds_v; color = (FIG_STYLE.water, 0.42), markersize = 9)
    scatter!(ax3, dw_pcct_v, di_pcct_v; color = (FIG_STYLE.bin3, 0.48), markersize = 9)
    draw_legend_pill!(
        ax3,
        0.004,
        0.086,
        1.25,
        3.25,
        LegendEntry[
            le_dot("Dual-Layer DECT (Broad Overlap)", FIG_STYLE.muted),
            le_dot("Dual-Source DECT (80 / 140Sn)", FIG_STYLE.water),
            le_dot("4-Bin PCCT (140 kVp)", FIG_STYLE.bin3),
        ];
        ncols = 1,
        fontsize = 15,
    )
    xlims!(ax3, -0.09, 0.09)
    ylims!(ax3, -3.5, 3.5)

    # Panel D: Cramér-Rao material precision across scanner architectures (Iodine mg/mL and Water %).
    ax4 = Axis(
        fig[9, 2];
        xlabel = "Spectral CT Scanner Architecture",
        ylabel = "Cramér-Rao Basis Noise (1σ)",
        xticks = (
            Float64[1.0, 2.0, 3.0],
            String["Dual-Layer", "Dual-Source", "4-Bin PCCT"],
        ),
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    y4_max = max(maximum(sig_i_v), maximum(sig_w_pct_v)) * 1.38
    for k in 1:3
        xk = Float64(k)
        # Left bar: Water volume-fraction noise (%).
        vw = sig_w_pct_v[k]
        poly!(
            ax4,
            [(xk - 0.32, 0.0), (xk - 0.03, 0.0), (xk - 0.03, vw), (xk - 0.32, vw)];
            color = FIG_STYLE.water,
            strokewidth = 0,
        )
        text!(
            ax4,
            xk - 0.175,
            vw + 0.025 * y4_max;
            text = @sprintf("%.1f%%", vw),
            align = (:center, :bottom),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.water,
        )
        # Right bar: Iodine concentration noise (mg/mL).
        vi = sig_i_v[k]
        poly!(
            ax4,
            [(xk + 0.03, 0.0), (xk + 0.32, 0.0), (xk + 0.32, vi), (xk + 0.03, vi)];
            color = FIG_STYLE.iodine,
            strokewidth = 0,
        )
        text!(
            ax4,
            xk + 0.175,
            vi + 0.025 * y4_max;
            text = @sprintf("%.2f", vi),
            align = (:center, :bottom),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.iodine,
        )
    end
    draw_legend_pill!(
        ax4,
        1.52,
        3.48,
        0.74 * y4_max,
        0.96 * y4_max,
        LegendEntry[
            le_box("Water Fraction σ (%)", FIG_STYLE.water),
            le_box("Iodine σ (mg/mL)", FIG_STYLE.iodine),
        ];
        ncols = 1,
        fontsize = 15,
    )
    xlims!(ax4, 0.4, 3.6)
    ylims!(ax4, 0.0, y4_max)

    rowsize!(fig.layout, 1, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 2, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 3, Fixed(FIG_STYLE.header_gap))
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowsize!(fig.layout, 6, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 7, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 8, Fixed(FIG_STYLE.header_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 3c010003-3000-4000-8000-000000000001
md"""
### Step-by-Step Guide to Figure 3C (Material-Decomposition Geometry and Noise Limits)

1. **Panel A (Primary basis maps vs. derived outputs):** Switch the dropdown between the three primary basis maps (**Calcium**, **Iodine**, **Water**) and the secondary derived outputs (**VMI**, **VNC**, **Effective Z**). Every derived spectral image is computed directly from the underlying basis volume fractions ``\hat{f}_m(\mathbf{r})`` (Eqs. 5–8).
2. **Panel B (Why non-K-edge materials live on a 2D sheet, while K-edge lifts into 3D):** Drag the 3D attenuation plot edge-on to the gray sheet. Water (blue), adipose (teal), and all seven calcium rods (amber) lie nearly flat on one 2D photoelectric–Compton plane, which is why separating three non-K-edge materials under DECT requires an extra closure such as volume conservation (Section 5). Gadolinium (green, `50.2 keV` K-edge) lifts perpendicularly **off the sheet** into the third dimension, unlocking unconstrained 3-material separation under multi-bin PCCT (Section 4.3).
3. **Panel C and Panel D (Hardware trade-off in basis noise, Eq. 9):** Notice the fundamental trade-off between geometry and spectral conditioning. Dual-Layer DECT provides exact ray coincidence (Fig. 3B) but suffers broader spectral overlap between its top and bottom scintillators, widening the anti-correlated basis error cloud compared with tin-filtered Dual-Source DECT (`80 / 140Sn kVp`) and 4-Bin PCCT.

!!! tip "Section 3 Checkpoint: What We Built and Why It Matters"
    - **One shared mathematical language:** Every estimator in Sections 4 through 8 maps onto volume fractions ``f_m(\mathbf{r})`` (Eq. 1), polychromatic transmission physics (Eqs. 2–4), Cramér-Rao basis noise covariance (Eq. 9), and secondary derived outputs (Eqs. 5–8).
    - **Hardware dictates the domain:** Matched-ray architectures (Dual-Layer DECT, Rapid kVp-Switching DECT, and Multi-Bin PCCT) unlock **projection-domain** decomposition (Section 4), whereas unmatched-ray Dual-Source DECT requires **image-domain** (Section 5) or **joint one-step** (Section 6) methods.
    - **Where we go next (Section 4):** We stay squarely inside the **projection domain** (before tomographic reconstruction) to compare empirical polynomial calibration, fast lookup-table estimators, statistical Poisson maximum likelihood, and multi-bin PCCT K-edge separation.
"""

# ╔═╡ c0b889f8-f3c7-403d-a546-ef10309e4b64
md"""
# 4. Projection-Domain Material Decomposition

Projection-domain material decomposition inverts the nonlinear polychromatic forward model (Eq. 3) ray by ray **before** tomographic reconstruction.
Rather than reconstructing raw polychromatic log-attenuations into CT images first, every measured X-ray beam ``(s, \theta)`` is mapped directly into linear basis material path lengths ``\hat{A}_{im}`` (Eq. 2).
Because those decomposed basis projections obey the exact linear Radon transform, subsequent filtered backprojection (FBP) or Feldkamp-Davis-Kress (FDK) reconstruction yields basis volume-fraction maps ``\hat{f}_m(\mathbf{r})`` that are theoretically free of beam-hardening cupping and inter-rod dark streaks.
The strict prerequisite is **geometric ray coincidence**: every spectral channel ``k \in \{1, \dots, K\}`` must sample the same X-ray line ``\mathcal{L}_i`` (as shown in 3D in Figure 3B), which holds on dual-layer DECT, rapid kVp-switching DECT (after view interpolation), and multi-bin PCCT, but not on dual-source or split-filter DECT.

### First: How to Read the Symbols in This Section

| Symbol | Plain-English Meaning | Where You See It in Figures 4A–4C |
| :--- | :--- | :--- |
| ``(s, \theta)`` | **Detector channel** ``s`` and **gantry view angle** ``\theta`` indexing one X-ray beam | 3D rotating gantry and projection maps in Fig. 4A |
| ``p_{ik}`` | Measured polychromatic **log-attenuation** of ray ``i`` in channel ``k`` (Eq. 10) | Raw projection inputs in Fig. 4A Panel B and curved grid in Fig. 4B Panel A |
| ``\hat{\mathbf{A}}_i`` | Estimated basis **path-length vector** ``(\hat{A}_{i1}, \dots, \hat{A}_{iM})^\top`` along ray ``i`` | Decomposed projection maps and profiles in Fig. 4A Panels C–D |
| ``c_{m,ab}`` | Empirical **polynomial calibration** coefficients fitted on step-wedge thicknesses (Eq. 11) | Calibration bounds and extrapolation breakdown in Fig. 4B Panels A and C |
| ``\mathcal{L}(\mathbf{A}_i)`` | Negative **Poisson log-likelihood** minimized per ray by maximum likelihood (Eq. 12) | 2D likelihood bowl and Newton-Raphson path in Fig. 4B Panel B |
| ``\mathbf{g}_i, \mathbf{H}_i, \mathbf{F}_i^{-1}`` | Analytical **gradient**, **Fisher scoring Hessian**, and **Cramér-Rao lower bound** (Eqs. 13–14) | Convergence steps, 2σ ellipse, and estimator benchmark in Figs. 4B–4C |

## 4.1 Polychromatic Log-Attenuation and Projection-Domain Inversion (Eqs. 10–14)

Normalizing measured counts ``Y_{ik}`` by the unattenuated air-ray flux ``\lambda_{0k} = \sum_{e} S_{ke}`` defines the measured polychromatic log-attenuation (**Eq. 10**):

```math
p_{ik} = -\ln\!\left(\frac{\max(Y_{ik}, 1)}{\lambda_{0k}}\right) \approx -\ln\!\left(\frac{\sum_{e=1}^{N_E} S_{ke}\exp\!\left[-\sum_{m=1}^{M} A_{im}\,\mu_m(E_e)\right]}{\sum_{e=1}^{N_E} S_{ke}}\right) \qquad \text{(Eq. 10)}
```

Because low-energy photons attenuate much faster than high-energy photons, ``p_{ik}`` bends downward relative to a straight line as material path lengths ``\mathbf{A}_i`` grow.
Reconstructing ``p_{ik}`` directly with linear FBP mistakes that downward bend for lower attenuation in the object center, producing **cupping artifacts** and dark bone streaks.
Two main estimator families invert Eq. (10) directly in the projection domain:

1. **Empirical Polynomial, Rational, and Lookup-Table Calibration (Alvarez and Macovski, 1976, Cardinal and Fenster, 1990, Alvarez, 2011, Wu et al., 2016):** Map measured log-attenuations ``\mathbf{p}_i`` directly to basis path lengths through a calibrated degree-``d`` polynomial (**Eq. 11**), conic rational surface, or locally linear lookup table (A-table) fitted to reference step-wedge measurements:

```math
\hat{A}_{im}^{\mathrm{poly}} = \sum_{a + b \le d} c_{m,ab}\,p_{i1}^{a}\,p_{i2}^{b} \qquad \text{(Eq. 11)}
```

   Empirical calibration requires no explicit tube spectrum and runs in a single non-iterative pass. Its weaknesses appear when patient rays exceed the calibrated step-wedge thickness range (extrapolation error) or when ``K > M`` photon-counting bins are inverted without optimal variance weighting.

2. **Statistical Poisson Maximum Likelihood (Roessl and Proksa, 2007, Schlomka et al., 2008):** Given calibrated channel spectra ``S_{ke}``, minimize the negative Poisson log-likelihood (**Eq. 12**) independently on each ray:

```math
\hat{\mathbf{A}}_i^{\mathrm{ML}} = \arg\min_{\mathbf{A}_i}\; \sum_{k=1}^{K}\Big[\lambda_{ik}(\mathbf{A}_i) - Y_{ik}\ln \lambda_{ik}(\mathbf{A}_i)\Big] \qquad \text{(Eq. 12)}
```

   Because each ray is an independent low-dimensional optimization (``M = 2`` or ``3``), damped Fisher-scoring Newton-Raphson updates (**Eq. 13**) using the analytical Jacobian ``J_{km} = \partial \lambda_{ik}/\partial A_{im}`` converge cleanly in 4 to 8 steps:

```math
g_m = \sum_{k=1}^{K}\left(1 - \frac{Y_{ik}}{\lambda_{ik}}\right) J_{km}, \qquad H_{mn} = \sum_{k=1}^{K}\frac{J_{km}\,J_{kn}}{\lambda_{ik}}, \qquad \mathbf{A}_i^{(t+1)} = \mathbf{A}_i^{(t)} - \mathbf{H}_i^{-1}\mathbf{g}_i \qquad \text{(Eq. 13)}
```

   Statistical ML handles arbitrary thickness without calibration-domain boundaries, weights every energy bin by its true Poisson variance when ``K > M``, generalizes directly to K-edge contrast agents, and asymptotically attains the **Cramér-Rao lower bound** (**Eq. 14**):

```math
\operatorname{Cov}\!\left(\hat{\mathbf{A}}_i^{\mathrm{ML}}\right) \succeq \mathbf{F}(\mathbf{A}_i)^{-1} = \left(\mathbf{J}_i^\top \operatorname{diag}(\boldsymbol{\lambda}_i)^{-1} \mathbf{J}_i\right)^{-1} \qquad \text{(Eq. 14)}
```

### Key Reference Papers and Formulations

| Reference | Core Contribution | Parameterization and Estimator |
| :--- | :--- | :--- |
| **Alvarez and Macovski (1976)**, *Phys. Med. Biol.* ([doi:10.1088/0031-9155/21/5/002](https://doi.org/10.1088/0031-9155/21/5/002)) | Foundational projection-domain decomposition eliminating beam hardening before FBP | Photoelectric and Compton line integrals ``(A_1, A_2)`` solved via polynomial approximation and Newton-Raphson |
| **Cardinal and Fenster (1990)**, *Med. Phys.* ([doi:10.1118/1.596512](https://doi.org/10.1118/1.596512)) | Canonical empirical calibration using conic and rational surface fits without spectrum modeling | Basis thicknesses ``(t_1, t_2)`` mapped non-iteratively from dual-energy log-attenuations ``(p_1, p_2)`` |
| **Roessl and Proksa (2007)**, *Phys. Med. Biol.* ([doi:10.1088/0031-9155/52/15/020](https://doi.org/10.1088/0031-9155/52/15/020)) | Statistical multi-bin Poisson ML formulation extending Alvarez-Macovski to ``M \ge 3`` K-edge bases | Ray-by-ray basis weights ``(A_{\mathrm{PE}}, A_{\mathrm{CS}}, A_K)`` maximizing multi-bin Poisson log-likelihood |
| **Schlomka et al. (2008)**, *Phys. Med. Biol.* ([doi:10.1088/0031-9155/53/15/002](https://doi.org/10.1088/0031-9155/53/15/002)) | Landmark experimental PCCT K-edge demonstration separating iodine and gadolinium simultaneously | Line-integral photoelectric, Compton, iodine, and gadolinium weights via Poisson ML before FBP |
| **Alvarez (2011)**, *Med. Phys.* ([doi:10.1118/1.3574861](https://doi.org/10.1118/1.3574861)) and **Wu et al. (2016)**, *Phys. Med. Biol.* ([doi:10.1088/0031-9155/61/10/3749](https://doi.org/10.1088/0031-9155/61/10/3749)) | Fast non-iterative A-table and weighted polynomial estimators approaching Cramér-Rao variance on multi-bin PCCT | Basis line-integral vector ``\mathbf{A}_i`` via locally linear and weighted polynomial lookup corrections |
"""

# ╔═╡ 4a010002-4000-4000-8000-000000000001
md"""
**Rotate 3D CT Gantry Angle θ (Degrees):** $(@bind sec4_view_deg Slider(0:15:345, default = 45, show_value = true))

**Sweep X-Ray Beam Across Detector Channel s:** $(@bind sec4_det_ch Slider(80:4:304, default = 212, show_value = true))
"""

# ╔═╡ 4a010003-4000-4000-8000-000000000001
let
    d = SEC4A_DATA
    ch_axis_v = decode_vec(d.ch_axis)
    aw_true_v_m = decode_mat18(d.aw_true_v)
    aca_true_v_m = decode_mat18(d.aca_true_v)
    aw_ml_v_m = decode_mat18(d.aw_ml_v)
    aca_ml_v_m = decode_mat18(d.aca_ml_v)
    deg = clamp(Int(sec4_view_deg), 0, 345)
    iv = clamp(div(deg, 15) + 1, 1, 24)
    ch = clamp(Int(sec4_det_ch), d.ch_lo, d.ch_hi)
    ic_sel = ch - d.ch_lo + 1
    theta = Float64(deg) * pi / 180.0

    # Map detector channel 1..384 to fan angle [-0.34, +0.34] rad.
    gamma_ray = ((Float64(ch) - 0.5 * Float64(d.n_det + 1)) / (0.5 * Float64(d.n_det))) *
        0.34

    aw_sel = aw_ml_v_m[ic_sel, iv]
    aca_sel = aca_ml_v_m[ic_sel, iv]

    fig = Figure(
        size = (1500, 1180),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    add_panel_header!(
        fig,
        1,
        1,
        "A. 3D CT Scanner at Live Ray (s, θ)",
        @sprintf(
            "θ = %d°, s = %d | Water %.1f cm, Ca %.2f g/cm²",
            deg,
            ch,
            aw_sel,
            aca_sel,
        ),
    )
    add_panel_header!(
        fig,
        1,
        2,
        "B. Input: Raw Polychromatic Projections (Eq. 10)",
        "Top: Low (80 kVp) | Bottom: High (140Sn kVp) | Crosshair = (θ, s)";
        left_shift = -78.0,
    )
    add_panel_header!(
        fig,
        6,
        1,
        "C. Output: Decomposed Basis Projections (Eq. 12)",
        "Top: Water Path Length | Bottom: Calcium Density Before FDK";
        left_shift = -62.0,
    )
    add_panel_header!(
        fig,
        6,
        2,
        @sprintf("D. Projection-Domain Profile at θ = %d°", deg),
        "Decomposed Basis Path Lengths (Solid) vs. Ground Truth (Dashed)";
        left_shift = -78.0,
    )

    # Panel A: 3D CT Scanner physically rotating to gantry angle θ with live orange ray s!
    axA = Axis3(
        fig[4, 1];
        xlabel = "X (cm)",
        ylabel = "Y (cm)",
        zlabel = "Z (cm)",
        zticks = ([-15.0, 0.0, 15.0], ["-15", "0", "+15"]),
        limits = ((-68.0, 68.0), (-68.0, 68.0), (-22.0, 22.0)),
        xlabelsize = 19,
        ylabelsize = 19,
        zlabelsize = 19,
        xticklabelsize = 15,
        yticklabelsize = 15,
        zticklabelsize = 15,
        azimuth = -0.82,
        elevation = 0.56,
    )
    n_g = 96
    gx = Vector{Float64}(undef, n_g)
    gy = Vector{Float64}(undef, n_g)
    gz = zeros(Float64, n_g)
    for k in 1:n_g
        th = 2.0 * pi * Float64(k - 1) / Float64(n_g - 1)
        gx[k] = 63.0 * cos(th)
        gy[k] = 63.0 * sin(th)
    end
    lines!(axA, gx, gy, gz; color = (FIG_STYLE.gray_light, 0.95), linewidth = 3.0)
    draw_gammex_3d!(axA; outer_is_gd = false)
    draw_scanner_arm_3d!(
        axA,
        theta,
        61.0,
        111.3,
        "#334155",
        FIG_STYLE.bin2,
        FIG_STYLE.ray,
        gamma_ray;
        fan_half = 0.34,
    )

    # Panel B: Stacked Raw Polychromatic Projections (Top: 80 kVp, Bottom: 140Sn kVp).
    p_lo = decode_mat12(d.p_low_mat)
    p_hi = decode_mat12(d.p_high_mat)
    na_s, nd_s = size(p_lo)
    # Crop active detector band (cols 32..160 of 192 -> 129 cols) for crisp framing.
    c1 = 32
    c2 = 160
    nc_s = c2 - c1 + 1
    raw_stack = Matrix{Float64}(undef, na_s, 2 * nc_s + 8)
    fill!(raw_stack, NaN)
    for j in 1:nc_s, i in 1:na_s
        raw_stack[i, j] = p_hi[i, c1 + j - 1] / 7.5
        raw_stack[i, nc_s + 8 + j] = p_lo[i, c1 + j - 1] / 11.5
    end
    ang_ax = Vector{Float64}(undef, na_s)
    for i in 1:na_s
        ang_ax[i] = 360.0 * Float64(i - 1) / Float64(na_s - 1)
    end
    y_stack = Vector{Float64}(undef, 2 * nc_s + 8)
    for j in 1:(2 * nc_s + 8)
        y_stack[j] = Float64(j)
    end
    axB = Axis(
        fig[4, 2];
        xlabel = "Gantry View Angle θ (Degrees)",
        ylabel = "Detector Channel (Stacked)",
        xticks = [0.0, 90.0, 180.0, 270.0, 360.0],
        yticks = (
            Float64[0.5 * nc_s, Float64(nc_s + 8) + 0.5 * nc_s],
            String["140Sn kVp", "80 kVp"],
        ),
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    heatmap!(axB, ang_ax, y_stack, raw_stack; colormap = :grays, colorrange = (0.0, 0.95))
    y_ch_bot = clamp(0.5 * Float64(ch) - Float64(c1) + 1.0, 1.0, Float64(nc_s))
    y_ch_top = y_ch_bot + Float64(nc_s + 8)
    vlines!(
        axB,
        Float64(deg);
        color = (FIG_STYLE.ray, 0.85),
        linestyle = :dash,
        linewidth = 2.0,
    )
    scatter!(
        axB,
        [Float64(deg), Float64(deg)],
        [y_ch_bot, y_ch_top];
        color = FIG_STYLE.ray,
        markersize = 13,
    )
    xlims!(axB, 0.0, 360.0)
    ylims!(axB, 1.0, Float64(2 * nc_s + 8))

    # Panel C: Stacked Decomposed Basis Path-Length Projections (Top: Water Â_w, Bottom: Calcium Â_Ca).
    aw_s = decode_mat12(d.aw_ml_mat)
    aca_s = decode_mat12(d.aca_ml_mat)
    dec_stack = Matrix{Float64}(undef, na_s, 2 * nc_s + 8)
    fill!(dec_stack, NaN)
    for j in 1:nc_s, i in 1:na_s
        dec_stack[i, j] = clamp(aca_s[i, c1 + j - 1] / 2.8, 0.0, 1.0)
        dec_stack[i, nc_s + 8 + j] = clamp(aw_s[i, c1 + j - 1] / 34.0, 0.0, 1.0)
    end
    axC = Axis(
        fig[9, 1];
        xlabel = "Gantry View Angle θ (Degrees)",
        ylabel = "Decomposed Basis Path",
        xticks = [0.0, 90.0, 180.0, 270.0, 360.0],
        yticks = (
            Float64[0.5 * nc_s, Float64(nc_s + 8) + 0.5 * nc_s],
            String["Calcium", "Water"],
        ),
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    heatmap!(axC, ang_ax, y_stack, dec_stack; colormap = :grays, colorrange = (0.0, 0.98))
    vlines!(
        axC,
        Float64(deg);
        color = (FIG_STYLE.ray, 0.85),
        linestyle = :dash,
        linewidth = 2.0,
    )
    scatter!(
        axC,
        [Float64(deg), Float64(deg)],
        [y_ch_bot, y_ch_top];
        color = FIG_STYLE.ray,
        markersize = 13,
    )
    xlims!(axC, 0.0, 360.0)
    ylims!(axC, 1.0, Float64(2 * nc_s + 8))

    # Panel D: Live 1D Projection-Domain Profile at View θ (Decomposed Â_w and 10×Â_Ca vs. Exact Ground Truth).
    axD = Axis(
        fig[9, 2];
        xlabel = "Detector Channel s",
        ylabel = "Path Length (cm Water / 0.1 g/cm² Ca)",
        xticks = [80.0, 140.0, 200.0, 260.0, 300.0],
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    n_c = length(ch_axis_v)
    wt = Vector{Float64}(undef, n_c)
    wm = Vector{Float64}(undef, n_c)
    ct = Vector{Float64}(undef, n_c)
    cm = Vector{Float64}(undef, n_c)
    for k in 1:n_c
        wt[k] = aw_true_v_m[k, iv]
        wm[k] = aw_ml_v_m[k, iv]
        ct[k] = 10.0 * aca_true_v_m[k, iv]
        cm[k] = 10.0 * aca_ml_v_m[k, iv]
    end
    lines!(axD, ch_axis_v, wm; color = FIG_STYLE.water, linewidth = 2.8)
    lines!(axD, ch_axis_v, wt; color = FIG_STYLE.text, linestyle = :dash, linewidth = 2.0)
    lines!(axD, ch_axis_v, cm; color = FIG_STYLE.calcium, linewidth = 2.8)
    lines!(
        axD,
        ch_axis_v,
        ct;
        color = FIG_STYLE.gray_dark,
        linestyle = :dot,
        linewidth = 2.2,
    )
    vlines!(axD, Float64(ch); color = FIG_STYLE.ray, linestyle = :dash, linewidth = 2.2)
    scatter!(
        axD,
        [Float64(ch), Float64(ch)],
        [wm[ic_sel], cm[ic_sel]];
        color = FIG_STYLE.ray,
        markersize = 13,
    )
    draw_legend_pill!(
        axD,
        70.0,
        314.0,
        35.5,
        46.5,
        LegendEntry[
            le_line("Water (ML)", FIG_STYLE.water; lw = 2.8),
            le_line("Water Truth", FIG_STYLE.text; style = 1, lw = 2.0),
            le_line("10×Calcium (ML)", FIG_STYLE.calcium; lw = 2.8),
            le_line("10×Calcium Truth", FIG_STYLE.gray_dark; style = 2, lw = 2.2),
        ];
        ncols = 2,
        fontsize = 15,
    )
    xlims!(axD, 64.0, 320.0)
    ylims!(axD, -2.5, 48.0)

    rowsize!(fig.layout, 1, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 2, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 3, Fixed(FIG_STYLE.header_gap))
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowsize!(fig.layout, 6, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 7, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 8, Fixed(FIG_STYLE.header_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 4a010004-4000-4000-8000-000000000001
md"""
### Step-by-Step Guide to Figure 4A (Locating Projection-Domain Decomposition in the Scanner)

1. **Panel A (Live 3D gantry position):** Drag the **Gantry Angle** and **Detector Channel** sliders to watch the X-ray tube, curved detector arc, and orange ray rotate around the 3D Gammex 472 phantom. Every pixel ``(s, \theta)`` in Panels B and C represents one X-ray line through this physical geometry.
2. **Panel B (Raw polychromatic inputs, Eq. 10):** The scanner records two nonlinearly attenuated projection maps (`80 kVp` on top, `140Sn kVp` on bottom). Notice that both maps contain the water disk plus bright sinusoidal tracks from all calcium and iodine rods.
3. **Panel C (Decomposed basis projections, Eq. 12):** Solving Eq. (12) ray by ray converts those two raw projections into a **pure water path-length projection** ``\hat{A}_{\mathrm{w}}(s, \theta)`` (top, smooth cylinder envelope) and a **calcium areal-density projection** ``\hat{A}_{\mathrm{Ca}}(s, \theta)`` (bottom, sinusoidal tracks only) **before tomographic reconstruction ever runs**.
4. **Panel D (Live 1D profile vs. ground truth):** The decomposed water and calcium projections track the dashed ground-truth line integrals closely across the detector arc, while small bumps where `Â_Ca` exceeds the calcium truth reveal the outer iodine rods leaking into the ``K = 2`` calcium basis (which Section 4.3 resolves with 4-bin PCCT K-edge imaging).

## 4.2 How Projection-Domain Estimators Invert Eq. (10): Calibration Surfaces vs. Statistical ML

Having located the projection domain, how do the classical methods in Section 4 actually invert the nonlinear mapping ``\mathbf{A}_i \mapsto \mathbf{p}_i``?
Below, compare **empirical polynomial calibration** (Alvarez and Macovski, 1976, Cardinal and Fenster, 1990) under both full and narrow step-wedge calibration bounds with **ray-by-ray Poisson maximum likelihood** (Roessl and Proksa, 2007) and **fast weighted multi-bin lookup estimators** (Alvarez, 2011, Wu et al., 2016).
"""

# ╔═╡ 4b010001-4000-4000-8000-000000000001
md"""
**Calibration Step-Wedge Range (Eq. 11):** $(@bind sec4_cal_mode Select(["narrow" => "Narrow Head Step-Wedge (0–16 cm W, 0–0.8 g/cm² Ca — Extrapolation Test)", "full" => "Full Body Step-Wedge (0–36 cm W, 0–3.6 g/cm² Ca)"]; default = "narrow"))

**Inspect One X-Ray Beam in Likelihood Space (Eqs. 12–14):** $(@bind sec4_ray_preset Select(["bone" => "Dense Calcium Ray (32 cm Water, 1.8 g/cm² Ca)", "water" => "Thick Water Ray (33 cm Water, 0 Ca)", "iodine" => "Unmodeled Iodine Ray (30 cm Water, 45 mg/cm² I)"]; default = "bone"))
"""

# ╔═╡ 4b010002-4000-4000-8000-000000000001
let
    d = SEC4B_DATA
    aw_cal_v = decode_vec(d.aw_cal)
    aca_cal_v = decode_vec(d.aca_cal)
    p1_cal_m = decode_mat18(d.p1_cal)
    p2_cal_m = decode_mat18(d.p2_cal)
    narrow_box_p1_v = decode_vec(d.narrow_box_p1)
    narrow_box_p2_v = decode_vec(d.narrow_box_p2)
    aw_err_grid_v = decode_vec(d.aw_err_grid)
    full_d1_v = decode_vec(d.full_d1)
    full_d2_v = decode_vec(d.full_d2)
    full_d3_v = decode_vec(d.full_d3)
    narr_d1_v = decode_vec(d.narr_d1)
    narr_d2_v = decode_vec(d.narr_d2)
    narr_d3_v = decode_vec(d.narr_d3)
    bench_rel_sd_v = decode_vec(d.bench_rel_sd)
    is_narrow = (String(sec4_cal_mode) == "narrow")
    preset = String(sec4_ray_preset)
    rc = preset == "water" ?
        d.case_water :
        (preset == "iodine" ? d.case_iodine : d.case_bone)
    rc_path_w = decode_vec(rc.path_w)
    rc_path_ca = decode_vec(rc.path_ca)
    rc_el_w = decode_vec(rc.el_w)
    rc_el_ca = decode_vec(rc.el_ca)

    fig = Figure(
        size = (1500, 1140),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    add_panel_header!(
        fig,
        1,
        1,
        "A. Curved Projection Space (Low vs. High)",
        is_narrow ?
            "Red Box = Narrow Head Bounds; Dot = Test Ray" :
            "Curved Polychromatic Grid (Eq. 10) vs. Linear Lines";
        left_shift = -62.0,
    )
    add_panel_header!(
        fig,
        1,
        2,
        "B. Poisson Likelihood Bowl & Newton Path",
        @sprintf(
            "Eqs. (12–14): Converges in 4 Steps to (%.1f cm, %.2f g/cm²)",
            rc.a1_opt,
            rc.a2_opt,
        );
        left_shift = -78.0,
    )
    add_panel_header!(
        fig,
        6,
        1,
        "C. Calibration Extrapolation vs. Exact ML",
        is_narrow ?
            "Past 16 cm Bounds Polynomial Drifts; ML Stays at 0.00 cm" :
            "Inside Full Bounds Cubic Matches ML to < 0.003 cm";
        left_shift = -62.0,
    )
    add_panel_header!(
        fig,
        6,
        2,
        "D. Literature Benchmark (Multi-Bin PCCT)",
        "Noise Relative to Cramér-Rao Bound (Eq. 14)";
        left_shift = -78.0,
    )

    # Panel A: Curved (p_L, p_H) mesh + calibration box + test ray dot!
    ax1 = Axis(
        fig[4, 1];
        xlabel = "Low-Energy Log-Attenuation (80 kVp)",
        ylabel = "High-Energy Log-Attenuation (140Sn)",
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    nw = length(aw_cal_v)
    nc = length(aca_cal_v)
    if is_narrow
        poly!(
            ax1,
            Tuple{
                Float64,
                Float64,
            }[
                (narrow_box_p1_v[1], narrow_box_p2_v[1]),
                (narrow_box_p1_v[2], narrow_box_p2_v[2]),
                (narrow_box_p1_v[3], narrow_box_p2_v[3]),
                (narrow_box_p1_v[4], narrow_box_p2_v[4]),
            ];
            color = (FIG_STYLE.danger, 0.14),
            strokecolor = FIG_STYLE.danger,
            strokewidth = 2.4,
        )
    end
    for ic in Int[1, 5, 9, 13]
        p1_lin = Vector{Float64}(undef, nw)
        p2_lin = Vector{Float64}(undef, nw)
        p1_cur = Vector{Float64}(undef, nw)
        p2_cur = Vector{Float64}(undef, nw)
        aca = aca_cal_v[ic]
        for iw in 1:nw
            aw = aw_cal_v[iw]
            p1_lin[iw] = d.mu_w_eff1 * aw + d.mu_ca_eff1 * aca
            p2_lin[iw] = d.mu_w_eff2 * aw + d.mu_ca_eff2 * aca
            p1_cur[iw] = p1_cal_m[iw, ic]
            p2_cur[iw] = p2_cal_m[iw, ic]
        end
        lines!(
            ax1,
            p1_lin,
            p2_lin;
            color = (FIG_STYLE.muted, 0.8),
            linestyle = :dash,
            linewidth = 1.8,
        )
        lines!(ax1, p1_cur, p2_cur; color = FIG_STYLE.water, linewidth = 2.6)
    end
    for iw in Int[1, 4, 8, 12, 15]
        p1_w = Vector{Float64}(undef, nc)
        p2_w = Vector{Float64}(undef, nc)
        for ic in 1:nc
            p1_w[ic] = p1_cal_m[iw, ic]
            p2_w[ic] = p2_cal_m[iw, ic]
        end
        lines!(ax1, p1_w, p2_w; color = FIG_STYLE.calcium, linewidth = 2.4)
    end
    scatter!(ax1, [rc.p1], [rc.p2]; color = FIG_STYLE.ray, markersize = 16)
    draw_legend_pill!(
        ax1,
        5.8,
        14.2,
        0.25,
        3.55,
        LegendEntry[
            le_line("Constant Ca (Eq. 10)", FIG_STYLE.water; lw = 2.6),
            le_line("Constant Water (Eq. 10)", FIG_STYLE.calcium; lw = 2.4),
            le_line("Linear (No Hardening)", FIG_STYLE.muted; style = 1, lw = 2.0),
            le_dot("Selected Test Ray", FIG_STYLE.ray),
        ];
        ncols = 1,
        fontsize = 15,
    )
    xlims!(ax1, 0.0, 14.5)
    ylims!(ax1, 0.0, 9.0)

    # Panel B: 2D Poisson Negative Log-Likelihood Landscape + Live Newton-Raphson Trajectory + 6σ CRLB Ellipse!
    L_img = decode_mat12(rc.nll_mat)
    ng = size(L_img, 1)
    wg = Vector{Float64}(undef, ng)
    cg = Vector{Float64}(undef, ng)
    for k in 1:ng
        wg[k] = rc.w_lo + (rc.w_hi - rc.w_lo) * Float64(k - 1) / Float64(ng - 1)
        cg[k] = rc.c_lo + (rc.c_hi - rc.c_lo) * Float64(k - 1) / Float64(ng - 1)
    end
    ax2 = Axis(
        fig[4, 2];
        xlabel = "Water Path Length (cm)",
        ylabel = "Calcium Path Length (g/cm²)",
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    heatmap!(ax2, wg, cg, L_img; colormap = :grays, colorrange = (0.0, 3.8))
    lines!(ax2, rc_el_w, rc_el_ca; color = FIG_STYLE.bin2, linewidth = 3.2)
    lines!(ax2, rc_path_w, rc_path_ca; color = FIG_STYLE.ray, linewidth = 3.4)
    scatter!(ax2, rc_path_w, rc_path_ca; color = FIG_STYLE.ray, markersize = 12)
    scatter!(ax2, [rc.a1_opt], [rc.a2_opt]; color = FIG_STYLE.gadolinium, markersize = 16)
    draw_legend_pill!(
        ax2,
        rc.w_lo + 0.41 * (rc.w_hi - rc.w_lo),
        rc.w_hi - 0.03 * (rc.w_hi - rc.w_lo),
        rc.c_lo + 0.66 * (rc.c_hi - rc.c_lo),
        rc.c_lo + 0.96 * (rc.c_hi - rc.c_lo),
        LegendEntry[
            le_line("Newton-Raphson (Eq. 13)", FIG_STYLE.ray; lw = 3.4),
            le_line("Cramér-Rao 3σ (Eq. 14)", FIG_STYLE.bin2; lw = 3.2),
            le_dot("Converged ML Optimum", FIG_STYLE.gadolinium),
        ];
        ncols = 1,
        fontsize = 14,
    )
    xlims!(ax2, rc.w_lo, rc.w_hi)
    ylims!(ax2, rc.c_lo, rc.c_hi)

    # Panel C: Calibration Error Across Water Thickness (Full vs. Narrow Extrapolation Failure!).
    e1 = is_narrow ? narr_d1_v : full_d1_v
    e2 = is_narrow ? narr_d2_v : full_d2_v
    e3 = is_narrow ? narr_d3_v : full_d3_v
    ax3 = Axis(
        fig[9, 1];
        xlabel = "True Water Path Length at 1.8 g/cm² Ca (cm)",
        ylabel = "Water Path-Length Error (cm)",
        xticks = [0.0, 10.0, 16.0, 24.0, 30.0, 35.0],
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    if is_narrow
        vspan!(ax3, 16.0, 35.0; color = (FIG_STYLE.danger, 0.1))
        vlines!(ax3, 16.0; color = FIG_STYLE.danger, linestyle = :dash, linewidth = 2.0)
    end
    hlines!(ax3, 0.0; color = FIG_STYLE.bin3, linewidth = 3.4)
    lines!(
        ax3,
        aw_err_grid_v,
        e1;
        color = FIG_STYLE.danger,
        linestyle = :dash,
        linewidth = 2.4,
    )
    lines!(ax3, aw_err_grid_v, e2; color = FIG_STYLE.calcium, linewidth = 2.8)
    lines!(ax3, aw_err_grid_v, e3; color = FIG_STYLE.water, linewidth = 3.4)
    y3_lo = is_narrow ? -0.45 : -0.32
    y3_hi = is_narrow ? 0.95 : 0.35
    draw_legend_pill!(
        ax3,
        0.8,
        22.0,
        y3_hi - 0.44 * (y3_hi - y3_lo),
        y3_hi - 0.03 * (y3_hi - y3_lo),
        LegendEntry[
            le_line("Poisson ML (Roessl & Proksa)", FIG_STYLE.bin3; lw = 3.4),
            le_line("Cubic Poly (Cardinal & Fenster)", FIG_STYLE.water; lw = 3.4),
            le_line("Quadratic Poly (d = 2)", FIG_STYLE.calcium; lw = 2.8),
            le_line("Linear Approx. (d = 1)", FIG_STYLE.danger; style = 1, lw = 2.4),
        ];
        ncols = 1,
        fontsize = 14,
    )
    xlims!(ax3, 0.0, 35.0)
    ylims!(ax3, y3_lo, y3_hi)

    # Panel D: Literature Estimator Benchmark on Multi-Bin PCCT (Relative Noise σ / σ_CRLB).
    ax4 = Axis(
        fig[9, 2];
        xlabel = "Projection-Domain Estimator Family",
        ylabel = "Relative Noise (vs. CRLB)",
        xticks = (
            Float64[1.0, 2.0, 3.0, 4.0],
            String["Linear (d=1)", "Cubic Poly", "A-Table / W-Poly", "Poisson ML"],
        ),
        yticks = [0.0, 0.5, 1.0, 1.5],
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    hlines!(ax4, 1.0; color = FIG_STYLE.gadolinium, linestyle = :dash, linewidth = 2.4)
    bcols = String[FIG_STYLE.danger, FIG_STYLE.calcium, FIG_STYLE.water, FIG_STYLE.bin3]
    for k in 1:4
        xk = Float64(k)
        v = bench_rel_sd_v[k]
        poly!(
            ax4,
            [(xk - 0.28, 0.0), (xk + 0.28, 0.0), (xk + 0.28, v), (xk - 0.28, v)];
            color = bcols[k],
            strokewidth = 0,
        )
        text!(
            ax4,
            xk,
            v + 0.04;
            text = @sprintf("%.2f×", v),
            align = (:center, :bottom),
            fontsize = 18,
            font = :bold,
            color = FIG_STYLE.text,
        )
    end
    draw_pill_box!(ax4, 1.75, 4.42, 1.38, 1.66)
    text!(
        ax4,
        3.08,
        1.52;
        text = "Dashed 1.00× = Cramér-Rao Limit",
        align = (:center, :center),
        fontsize = 15,
        font = :bold,
        color = FIG_STYLE.gadolinium,
    )
    xlims!(ax4, 0.4, 4.6)
    ylims!(ax4, 0.0, 1.72)

    rowsize!(fig.layout, 1, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 2, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 3, Fixed(FIG_STYLE.header_gap))
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowsize!(fig.layout, 6, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 7, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 8, Fixed(FIG_STYLE.header_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 4b010003-4000-4000-8000-000000000001
md"""
### Step-by-Step Guide to Figure 4B (Understanding Calibration vs. Maximum Likelihood)

1. **Panel A and Panel C (When empirical calibration breaks):** Compare **Full Body Step-Wedge** and **Narrow Head Step-Wedge** modes. Inside the calibrated thickness box, cubic calibration (Cardinal and Fenster, 1990) matches exact Poisson ML to better than `0.003 cm` with zero iterations. Once a thick body ray steps outside the narrow red box (past `16 cm` water or `0.8 g/cm²` calcium), polynomial extrapolation drifts rapidly while physics-based Poisson ML remains unbiased.
2. **Panel B (Why Newton-Raphson converges in 4–6 steps, Eqs. 12–14):** The Poisson negative log-likelihood forms a smooth, convex-like elongated valley along the anti-correlated water-calcium ridge. Fisher-scoring Newton-Raphson (orange steps, Eq. 13) jumps cleanly into the minimum, and the tilted teal Cramér-Rao ellipse (Eq. 14) visualizes the negative basis noise correlation directly in projection space. Switch to the **Unmodeled Iodine Ray** to see how `45 mg/cm²` iodine pulls the `K = 2` minimum away from `0 g/cm²` calcium!
3. **Panel D (Connecting all five Section 4 papers on multi-bin PCCT):** Unweighted polynomial inversion loses statistical efficiency when ``K > M`` because noisy low-count energy bins receive equal weight. Locally linear A-tables (Alvarez, 2011) and weighted polynomials (Wu et al., 2016) recover near-Cramér-Rao variance (`~1.03×`) without per-ray iteration, approaching exact Poisson ML (`1.00×`, Roessl and Proksa, 2007).

## 4.3 Multi-Bin PCCT K-Edge Projection-Domain Decomposition (``M = 3 \le K = 4``)

How does projection-domain decomposition separate **water, calcium, and a contrast agent simultaneously** without volume conservation?
In Section 3.3 (Figure 3C Panel B), we saw that gadolinium's `50.2 keV` K-edge lifts its attenuation vector out of the 2D photoelectric–Compton plane into 3D.
Here we observe that exact same **3D K-edge lift-off directly inside real 4-bin PCCT projection space** (`20–50`, `50–65`, `65–85`, and `85+ keV`) on the Gammex 472 phantom with `2–20 mg/mL` outer gadolinium rods, solving the unconstrained 3-material Poisson ML problem (Roessl and Proksa, 2007, Schlomka et al., 2008) ray by ray.
"""

# ╔═╡ 4c010001-4000-4000-8000-000000000001
md"""
**PCCT K-Edge Noise Mode:** $(@bind sec4_pcct_noise Select(["noisy" => "Clinical Poisson Noise (3×10⁶ Photons/Ray)", "noiseless" => "Noiseless (Exact Separation Limit)"]; default = "noisy"))
"""

# ╔═╡ 4c010002-4000-4000-8000-000000000001
let
    d = SEC4C_DATA
    ps = (String(sec4_pcct_noise) == "noisy") ? d.noisy : d.clean
    wc_x_v = decode_vec(d.wc_x)
    wc_y_v = decode_vec(d.wc_y)
    wc_z_v = decode_vec(d.wc_z)
    gd_x_v = decode_vec(d.gd_x)
    gd_y_v = decode_vec(d.gd_y)
    gd_z_v = decode_vec(d.gd_z)
    ch_ax_v = decode_vec(d.ch_ax)
    ca_true_45_v = decode_vec(d.ca_true_45)
    gd_true_45_v = decode_vec(d.gd_true_45)
    c_true_v = decode_vec(d.c_true)
    ps_ca_ml_45 = decode_vec(ps.ca_ml_45)
    ps_gd_ml_45 = decode_vec(ps.gd_ml_45)
    ps_gd_means = decode_vec(ps.gd_means)
    ps_gd_stds = decode_vec(ps.gd_stds)

    fig = Figure(
        size = (1500, 1140),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    add_panel_header!(
        fig,
        1,
        1,
        "A. 3D Multi-Bin Projection Space",
        "Drag to Rotate | Water+Ca Rays (Amber) vs. Gd K-Edge Lift-Off (Green)",
    )
    add_panel_header!(
        fig,
        1,
        2,
        "B. Output: Gadolinium K-Edge Projection",
        "Only Outer Gd Sinusoidal Tracks Remain; Inner Ca Tracks Vanish";
        left_shift = -78.0,
    )
    add_panel_header!(
        fig,
        6,
        1,
        "C. 1D Projection-Domain Separation (θ = 45°)",
        "4-Bin PCCT ML Tracks True Gd & Ca Path Lengths Without Cross-Talk";
        left_shift = -62.0,
    )
    add_panel_header!(
        fig,
        6,
        2,
        "D. Downstream FDK Verification (Eq. 14)",
        @sprintf(
            "PCCT Gd RMSE = %.2f mg/mL (vs. DECT %.0f mg/mL Ca Leakage)",
            ps.gd_rmse,
            d.dect_gd15_leak,
        );
        left_shift = -78.0,
    )

    # Panel A: 3D Rotatable Multi-Bin PCCT Projection Space (Bin 1, Bin 2, Bin 4)!
    ax1 = Axis3(
        fig[4, 1];
        xlabel = "Bin 4 Total Atten.",
        ylabel = "Below-Edge Excess",
        zlabel = "K-Edge Jump (Bin 2)",
        xlabelsize = 18,
        ylabelsize = 18,
        zlabelsize = 18,
        xticklabelsize = 14,
        yticklabelsize = 14,
        zticklabelsize = 14,
        azimuth = -0.62,
        elevation = 0.28,
    )
    scatter!(ax1, wc_x_v, wc_y_v, wc_z_v; color = (FIG_STYLE.calcium, 0.45), markersize = 7)
    scatter!(ax1, gd_x_v, gd_y_v, gd_z_v; color = FIG_STYLE.gadolinium, markersize = 9)

    # Panel B: Full 2D Decomposed Gadolinium K-Edge Projection Map Â_Gd(s, θ)!
    agd_s = decode_mat12(ps.agd_sino)
    na_s, nd_s = size(agd_s)
    c1 = 32
    c2 = 160
    nc_s = c2 - c1 + 1
    agd_crop = Matrix{Float64}(undef, na_s, nc_s)
    for j in 1:nc_s, i in 1:na_s
        agd_crop[i, j] = agd_s[i, c1 + j - 1]
    end
    ang_ax = Vector{Float64}(undef, na_s)
    for i in 1:na_s
        ang_ax[i] = 360.0 * Float64(i - 1) / Float64(na_s - 1)
    end
    det_ax = Vector{Float64}(undef, nc_s)
    for j in 1:nc_s
        det_ax[j] = 2.0 * Float64(c1 + j - 1)
    end
    ax2 = Axis(
        fig[4, 2];
        xlabel = "Gantry View Angle θ (Degrees)",
        ylabel = "Detector Channel s",
        xticks = [0.0, 90.0, 180.0, 270.0, 360.0],
        yticks = [100.0, 150.0, 200.0, 250.0, 300.0],
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    heatmap!(ax2, ang_ax, det_ax, agd_crop; colormap = :grays, colorrange = (-8.0, 85.0))
    vlines!(ax2, 45.0; color = (FIG_STYLE.ray, 0.85), linestyle = :dash, linewidth = 2.2)
    xlims!(ax2, 0.0, 360.0)
    ylims!(ax2, 64.0, 320.0)

    # Panel C: 1D Decomposed 3-Material Projection Profiles at θ = 45° (Gd mg/cm² & 25×Ca g/cm² vs Truth)!
    ax3 = Axis(
        fig[9, 1];
        xlabel = "Detector Channel s (at θ = 45°)",
        ylabel = "Areal Density (mg/cm² Gd; 25×g/cm² Ca)",
        xticks = [80.0, 140.0, 200.0, 260.0, 300.0],
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    n_ch45 = length(ps_ca_ml_45)
    ca_s_ml = Vector{Float64}(undef, n_ch45)
    ca_s_tr = Vector{Float64}(undef, n_ch45)
    for k in 1:n_ch45
        ca_s_ml[k] = 25.0 * ps_ca_ml_45[k]
        ca_s_tr[k] = 25.0 * ca_true_45_v[k]
    end
    lines!(ax3, ch_ax_v, ca_s_ml; color = FIG_STYLE.calcium, linewidth = 2.6)
    lines!(
        ax3,
        ch_ax_v,
        ca_s_tr;
        color = FIG_STYLE.text,
        linestyle = :dash,
        linewidth = 1.9,
    )
    lines!(ax3, ch_ax_v, ps_gd_ml_45; color = FIG_STYLE.gadolinium, linewidth = 2.8)
    lines!(
        ax3,
        ch_ax_v,
        gd_true_45_v;
        color = FIG_STYLE.bin4,
        linestyle = :dot,
        linewidth = 2.2,
    )
    draw_legend_pill!(
        ax3,
        68.0,
        316.0,
        102.0,
        129.0,
        LegendEntry[
            le_line("Gadolinium (PCCT ML)", FIG_STYLE.gadolinium; lw = 2.8),
            le_line("Gadolinium Truth", FIG_STYLE.bin4; style = 2, lw = 2.2),
            le_line("25×Calcium (PCCT ML)", FIG_STYLE.calcium; lw = 2.6),
            le_line("25×Calcium Truth", FIG_STYLE.text; style = 1, lw = 1.9),
        ];
        ncols = 2,
        fontsize = 15,
    )
    xlims!(ax3, 64.0, 320.0)
    ylims!(ax3, -18.0, 134.0)

    # Panel D: Compact Downstream FDK Verification (True vs. Measured Gd + Ca Cross-Talk Anchored at 0).
    ax4 = Axis(
        fig[9, 2];
        xlabel = "True Gadolinium Concentration (mg/mL)",
        ylabel = "Measured Gadolinium (mg/mL)",
        xticks = [0.0, 5.0, 10.0, 15.0, 20.0],
        yticks = [0.0, 5.0, 10.0, 15.0, 20.0],
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
    )
    lines!(
        ax4,
        [0.0, 22.0],
        [0.0, 22.0];
        color = FIG_STYLE.muted,
        linestyle = :dash,
        linewidth = 2.4,
    )
    for k in 1:length(c_true_v)
        x0 = c_true_v[k]
        y0 = ps_gd_means[k]
        sd = ps_gd_stds[k]
        lines!(
            ax4,
            [x0, x0],
            [y0 - sd, y0 + sd];
            color = FIG_STYLE.gadolinium,
            linewidth = 2.4,
        )
    end
    scatter!(ax4, c_true_v, ps_gd_means; color = FIG_STYLE.gadolinium, markersize = 14)
    scatter!(
        ax4,
        [0.0, 0.0],
        [ps.ca100_gd, ps.ca500_gd];
        color = FIG_STYLE.calcium,
        markersize = 13,
    )
    draw_legend_pill!(
        ax4,
        0.5,
        13.6,
        14.6,
        22.0,
        LegendEntry[
            le_dot("PCCT K-Edge Gd Rods (Mean ± SD)", FIG_STYLE.gadolinium),
            le_dot("PCCT Ca 100 & 500 Rods (True Gd = 0)", FIG_STYLE.calcium),
            le_line("Ideal 1:1 Identity Line", FIG_STYLE.muted; style = 1, lw = 2.4),
        ];
        ncols = 1,
        fontsize = 15,
    )
    xlims!(ax4, -1.2, 22.0)
    ylims!(ax4, -3.5, 22.8)

    rowsize!(fig.layout, 1, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 2, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 3, Fixed(FIG_STYLE.header_gap))
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowsize!(fig.layout, 6, Fixed(FIG_STYLE.title_h))
    rowsize!(fig.layout, 7, Fixed(FIG_STYLE.subtitle_h))
    rowsize!(fig.layout, 8, Fixed(FIG_STYLE.header_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 4c010003-4000-4000-8000-000000000001
md"""
### Step-by-Step Guide to Figure 4C (3D Multi-Bin K-Edge Separation in Projection Space)

1. **Panel A (Why K-edge separation works in 3D projection space):** Drag the 3D scatter plot of real Gammex 472 PCCT scan rays `(Bin 1, Bin 2, Bin 4)`. Every water and calcium ray (amber) hugs a thin curved 2D sheet, whereas rays passing through the `50.2 keV` gadolinium rods (green) jump sharply off that sheet into the third dimension because Bin 2 (`50–65 keV`) sits right above the K-edge.
2. **Panel B and Panel C (Clean 3-material projection-domain output):** Solving Eq. (12) on all four bins isolates the sinusoidal gadolinium projection tracks cleanly in Panel B while removing the inner calcium tracks completely. Panel C overlays the noisy 1D projection profiles directly on top of exact ground truth along `θ = 45°`, revealing both zero cross-talk and the real Cramér-Rao projection-noise cost of adding a third basis (Eq. 14).
3. **Panel D (Downstream linear FDK check):** Once decomposed in the projection domain, standard linear FDK recovers all seven gadolinium concentrations with `RMSE = 0.15 mg/mL` and anchors both the `100` and `500 mg/mL` calcium rods right at `0 mg/mL` gadolinium (compared with `204 mg/mL` calcium-equivalent cross-talk under `K = 2` DECT).

!!! tip "Section 4 Checkpoint: What We Built and Why It Matters"
    - **Projection-domain inversion removes beam hardening at the source:** Inverting Eq. (10) ray by ray converts nonlinear polychromatic measurements into linear basis path-length projections (Fig. 4A) ready for artifact-free FBP/FDK reconstruction.
    - **Calibration surfaces vs. statistical ML:** Empirical polynomial calibration (Alvarez and Macovski, 1976, Cardinal and Fenster, 1990) is fast and spectrum-free inside its step-wedge bounds but fails under extrapolation and unweighted multi-bin PCCT, whereas Poisson ML (Roessl and Proksa, 2007, Schlomka et al., 2008) and weighted A-tables (Alvarez, 2011, Wu et al., 2016) attain Cramér-Rao efficiency and unlock unconstrained 3-material K-edge separation.
    - **Where we go next (Sections 5–7):** Projection-domain decomposition fails whenever scanner hardware lacks matched rays (such as dual-source DECT in Fig. 3B), cannot enforce spatial or anatomical priors directly across rays, and amplifies basis noise as `M` grows (Fig. 4C Panel C). Section 5 moves into the **image domain** to handle unmatched rays, volume-conserving multi-material decomposition (`M > K`), and anti-correlated noise suppression, followed by **joint (one-step)** statistical reconstruction in Section 6 and **learning-based** estimators in Section 7.
"""

# ╔═╡ 13806cb2-7a9e-4526-a4a2-edda20330d5d
md"""
# 5. Image-Domain Material Decomposition

*Classical image-domain two-material inversion, Mendonça volume-conserving multi-material decomposition ($M > K$), regularized image-domain inversion, and analytical anti-correlated noise reduction, compared directly with projection-domain results.*

### Key Reference Papers and Formulations

1. **Brooks (1977)** — *A quantitative theory of the Hounsfield unit and its application to dual energy scanning*, *Journal of Computer Assisted Tomography* ([doi:10.1097/00004728-197710000-00016](https://doi.org/10.1097/00004728-197710000-00016)).
   - **Role:** Classical linear image-domain dual-energy framework connecting reconstructed CT numbers at two effective energies directly to physical attenuation components without requiring matched projection rays.
   - **Parameterization:** Linear $2 \times 2$ image-domain inversion of effective linear attenuation coefficients $\mu(\bar{E}_k)$ into photoelectric and Compton or two-basis material weights.
2. **Kalender, Klotz, and Kostaridou (1988)** — *An algorithm for noise suppression in dual energy CT material density images*, *IEEE Transactions on Medical Imaging* ([doi:10.1109/42.7785](https://doi.org/10.1109/42.7785)).
   - **Role (Image-Domain Noise Suppression):** Seminal anti-correlated noise reduction (ACNR) method exploiting the negative noise correlation between decomposed basis images while keeping VMI values unchanged. Originally demonstrated on material density images from projection-domain decomposition, the same image-domain filter applies to image-domain basis maps.
   - **Parameterization:** Two-basis material mass densities $(\rho_1, \rho_2)$ in $\mathrm{g/cm^3}$.
3. **Liu, Yu, Primak, and McCollough (2009)** — *Quantitative imaging of element composition and mass fraction using dual-energy CT: three-material decomposition*, *Medical Physics* ([doi:10.1118/1.3097632](https://doi.org/10.1118/1.3097632)).
   - **Role:** Foundational image-domain three-material decomposition ($M = 3 > K = 2$) explicitly noting that volume conservation does not always hold and formulating closure via mass conservation instead.
   - **Parameterization:** Material mass fractions $w_m$ satisfying mass conservation ($\sum_{m=1}^3 w_m = 1$) without requiring volume conservation.
4. **Mendonça, Lamb, and Sahani (2014)** — *A Flexible Method for Multi-Material Decomposition of Dual-Energy CT Images*, *IEEE Transactions on Medical Imaging* ([doi:10.1109/tmi.2013.2281719](https://doi.org/10.1109/tmi.2013.2281719)).
   - **Role:** Canonical multi-material decomposition (MMD) framework supporting $M > 3$ candidate tissues by partitioning attenuation space into three-material sub-simplices selected per voxel.
   - **Parameterization:** Nonnegative volume fractions $f_m \ge 0$ satisfying exact volume conservation ($\sum_{m=1}^3 f_m = 1$) inside the active triplet, yielding linear attenuation $\mu_k = \sum_m f_m \mu_{m,k}$.
5. **Niu, Dong, Petrongolo, and Zhu (2014)** — *Iterative image-domain decomposition for dual-energy CT*, *Medical Physics* ([doi:10.1118/1.4866386](https://doi.org/10.1118/1.4866386)).
   - **Role:** Landmark regularized iterative image-domain estimator coupling the full noise variance-covariance matrix of the decomposed basis maps with edge-predetected smoothness regularization. *(See also Maass et al., 2009, [doi:10.1118/1.3157235](https://doi.org/10.1118/1.3157235), for beam-hardening-precorrected image-domain DECT with unmatched rays.)*
   - **Parameterization:** Linear image-domain basis material weights solved iteratively by penalized weighted least squares (PWLS).
"""

# ╔═╡ 33454f82-d62a-4915-9c9a-6f0c77784324
md"""
# 6. Joint (One-Step) Material Decomposition

*Joint statistical reconstruction directly from polychromatic projection data with image-domain regularization and unmatched-ray support, with a worked example compared with Sections 4 and 5.*

### Key Reference Papers and Formulations

1. **Sukovic and Clinthorne (2000)** — *Penalized weighted least-squares image reconstruction for dual energy X-ray transmission tomography*, *IEEE Transactions on Medical Imaging* ([doi:10.1109/42.896783](https://doi.org/10.1109/42.896783)).
   - **Role:** Early foundational joint (one-step) penalized weighted least-squares (PWLS) dual-energy reconstruction estimating basis maps directly from polychromatic projection data.
   - **Parameterization:** Two-basis material density maps reconstructed jointly inside the polychromatic projection forward model.
2. **Cai, Rodet, Legoupil, and Mohammad-Djafari (2013)** — *A full-spectral Bayesian reconstruction approach based on the material decomposition model applied in dual-energy computed tomography*, *Medical Physics* ([doi:10.1118/1.4820478](https://doi.org/10.1118/1.4820478)).
   - **Role:** Full-spectral Bayesian maximum a posteriori (MAP) joint (one-step) reconstruction handling polychromatic dual-energy measurements directly without negative-log preprocessing.
   - **Parameterization:** Soft-tissue (water) and hard-matter (bone) material fractions estimated jointly via nonlinear conjugate gradient with observation-variance priors.
3. **Long and Fessler (2014)** — *Multi-Material Decomposition Using Statistical Image Reconstruction for Spectral CT*, *IEEE Transactions on Medical Imaging* ([doi:10.1109/tmi.2014.2320284](https://doi.org/10.1109/tmi.2014.2320284)).
   - **Role:** Landmark joint (one-step) penalized-likelihood reconstruction directly estimating multi-material images from polychromatic projection data via optimization transfer and pixel-wise separable quadratic surrogates (PWSQS) with edge-preserving regularization.
   - **Parameterization:** Basis volume fractions $f_m$ (under volume conservation) or basis densities (under mass conservation) embedded directly in the nonlinear polychromatic projection forward model.
4. **Barber, Sidky, Schmidt, and Pan (2016)** — *An algorithm for constrained one-step inversion of spectral CT data*, *Physics in Medicine and Biology* ([doi:10.1088/0031-9155/61/10/3784](https://doi.org/10.1088/0031-9155/61/10/3784)).
   - **Role:** Influential primal-dual constrained joint (one-step) algorithm (MOCCA / Chambolle-Pock) solving nonlinear polychromatic spectral CT inversion under convex total-variation constraints.
   - **Parameterization:** Basis material concentration or density images reconstructed directly from multi-energy projection measurements.
5. **Mechlem et al. (2018)** — *Joint Statistical Iterative Material Image Reconstruction for Spectral Computed Tomography Using a Semi-Empirical Forward Model*, *IEEE Transactions on Medical Imaging* ([doi:10.1109/tmi.2017.2726687](https://doi.org/10.1109/tmi.2017.2726687)).
   - **Role:** Practical Nesterov-accelerated joint (one-step) SQS reconstruction replacing explicit detector-response physics with a calibrated semi-empirical forward model for experimental photon-counting CT. *(See Mory et al., 2018, [doi:10.1088/1361-6560/aaeaf2](https://doi.org/10.1088/1361-6560/aaeaf2), for a direct five-algorithm convergence benchmark comparing Cai, Long-Fessler, Weidinger, Barber, and Mechlem using mass densities $\rho_m$ in $\mathrm{g/cm^3}$.)*
   - **Parameterization:** Basis material densities or volume coefficients calibrated directly to reference phantom attenuation measurements.
"""

# ╔═╡ 09616cf4-d6ce-413e-8353-5207b62f7efc
md"""
# 7. Learning-Based Multi-Energy Material Decomposition

*Multi-energy ($K \ge 2$) neural-network methods mirroring Sections 4 through 6 across projection-domain, image-domain, and joint or physics-coupled formulations, with one worked example per domain and out-of-distribution checks.*

### Key Reference Papers and Formulations

1. **Zimmerman et al. (2020)** — *Experimental investigation of neural network estimator and transfer learning techniques for K-edge spectral CT imaging*, *Medical Physics* ([doi:10.1002/mp.13946](https://doi.org/10.1002/mp.13946)).
   - **Role (Projection-Domain Learning):** Experimental validation of a feedforward multilayer perceptron with transfer learning mapping raw multi-bin photon-counting projection data directly to K-edge basis projections before filtered backprojection.
   - **Parameterization:** Ray-wise multi-bin detector measurements mapped directly to basis path lengths (acrylic and aluminum) and K-edge contrast mass length (gadolinium).
2. **Zhang et al. (2019)** — *Image domain dual material decomposition for dual-energy CT using butterfly network*, *Medical Physics* ([doi:10.1002/mp.13489](https://doi.org/10.1002/mp.13489)).
   - **Role (Image-Domain Learning):** Widely cited double-entry, double-exit crossover convolutional neural network (Butterfly-Net) exchanging multiscale features across low- and high-energy pathways to jointly denoise and decompose basis images.
   - **Parameterization:** Dual-energy CT image pairs mapped directly to two-basis material images.
3. **Gong et al. (2020)** — *Deep-learning-based direct inversion for material decomposition*, *Medical Physics* ([doi:10.1002/mp.14523](https://doi.org/10.1002/mp.14523)).
   - **Role (Image-Domain Direct Multi-Energy Inversion):** Multiscale encoder-decoder convolutional neural network (Incept-Net) with an image-gradient-correlation regularizer directly estimating multi-material maps from photon-counting CT images without conventional matrix inversion.
   - **Parameterization:** Multi-energy CT images mapped directly to material mass density labels (hydroxyapatite, iodine in $\mathrm{mgI/cc}$, blood, and fat) with implicit mass conservation.
4. **Su et al. (2022)** — *DIRECT-Net: A unified mutual-domain material decomposition network for quantitative dual-energy CT imaging*, *Medical Physics* ([doi:10.1002/mp.15413](https://doi.org/10.1002/mp.15413)).
   - **Role (Mutual-Domain Learning):** Convolutional neural network ingesting both projection-domain and image-domain data to suppress artifacts and quantify basis materials jointly.
   - **Parameterization:** Mutual-domain dual-energy inputs mapped to quantitative water and bone basis images and calcium chloride or iodine concentrations (in $\mathrm{mg/cm^3}$).
5. **Fang et al. (2021)** — *Iterative material decomposition for spectral CT using self-supervised Noise2Noise prior*, *Physics in Medicine and Biology* ([doi:10.1088/1361-6560/ac0afd](https://doi.org/10.1088/1361-6560/ac0afd)).
   - **Role (Physics-Coupled Joint Iterative Learning):** Joint (one-step) polychromatic SQS reconstruction alternating with a self-supervised Noise2Noise learned denoiser prior, avoiding external paired ground-truth labels. *(See also Lantz and Ongie, 2023, [doi:10.1109/ISBI53787.2023.10230700](https://doi.org/10.1109/ISBI53787.2023.10230700), for unrolled DECT estimation and Bousse et al., 2024, [doi:10.1109/trpms.2023.3314131](https://doi.org/10.1109/trpms.2023.3314131), for a systematic survey of learning-based spectral CT.)*
   - **Parameterization:** Basis material images estimated directly from polychromatic projection data under alternating physics data fidelity and a self-supervised learned prior.
"""

# ╔═╡ 97fb98cc-032a-476b-9970-0d29fdcaa3cf
md"""
# 8. Single-Energy Material Decomposition

*The zero-spectral-diversity ($K = 1$) limit spanning prior-driven model-based (constrained optimization and statistical MAP) and learned methods, with a worked example on XCAT anatomy and HU-matched calcium and iodine Gammex rods.*

### Key Reference Papers and Formulations

1. **Xue et al. (2021)** — *Multi-Material Decomposition for Single Energy CT Using Material Sparsity Constraint*, *IEEE Transactions on Medical Imaging* ([doi:10.1109/tmi.2021.3051416](https://doi.org/10.1109/tmi.2021.3051416)).
   - **Role (Sparsity- and Volume-Constrained Model-Based SECT):** Resolves the severely underdetermined $K = 1, M \ge 3$ image-domain problem by combining an $\ell_0$ material sparsity constraint (at most two materials per voxel), total variation, and exact volume conservation via an accelerated primal-dual solver. *(Extends Xue et al., 2020, [doi:10.1088/1361-6560/ab7503](https://doi.org/10.1088/1361-6560/ab7503).)*
   - **Parameterization:** Nonnegative material volume fractions $f_m \ge 0$ constrained to the unit simplex ($\sum_{m=1}^M f_m = 1$), evaluated directly by volume fraction accuracy.
2. **Cong, Xi, Fitzgerald, De Man, and Wang (2020)** — *Virtual Monoenergetic CT Imaging via Deep Learning*, *Patterns* ([doi:10.1016/j.patter.2020.100128](https://doi.org/10.1016/j.patter.2020.100128)).
   - **Role (Supervised Deep-Learning VMI and SECT Decomposition):** Residual neural network trained on clinical DECT pairs to synthesize VMI directly from conventional single-energy CT and enable three-tissue material decomposition.
   - **Parameterization:** Single-energy CT attenuation image mapped to VMI and downstream three-class tissue decomposition.
3. **Koike et al. (2024)** — *Artificial intelligence-based image-domain material decomposition in single-energy computed tomography for head and neck cancer*, *International Journal of Computer Assisted Radiology and Surgery* ([doi:10.1007/s11548-023-03058-y](https://doi.org/10.1007/s11548-023-03058-y)).
   - **Role (Clinical Supervised Image-Domain AI SECT):** Multi-keV neural network trained with an explicit material-density-image (MDI) loss alongside VMI losses and validated on paired clinical 120-kVp SECT and DECT patient scans.
   - **Parameterization:** Single-energy 120-kVp CT images mapped to dual-energy VMI and basis material density images.
4. **Wu et al. (2025, preprint)** — *JSolver: Joint Spectrum Estimation and Multi-Material Decomposition from Single-Energy CT Projections*, *arXiv* ([arXiv:2505.08123](https://arxiv.org/abs/2505.08123)).
   - **Role (Emerging Self-Supervised Joint SECT Preprint):** Recent unrefereed preprint formulating joint (one-step) single-energy multi-material decomposition by jointly estimating the polychromatic X-ray spectrum and continuous material maps via implicit neural representations directly from single-energy projection data.
   - **Parameterization:** Multi-material composition maps embedded inside a polychromatic single-energy projection forward model with learned spectral and spatial priors.
"""

# ╔═╡ 17c20fac-2ce8-4659-b319-05db94a75db1
md"""
# 9. Cross-Family Comparison, Clinical Translation, and Discussion

*Unified comparison across Sections 4 through 8, clinical applications and AAPM Task Group 291 quality assurance, practitioner method-selection guide, unmodeled clinical realities, and open challenges.*
"""

# ╔═╡ f04fbced-a57b-4637-a2e7-84a993d0efb9
md"""
# 10. Conclusion

*Summary of core trade-offs and outlook for quantitative material decomposition.*
"""

# ╔═╡ Cell order:
# ╟─5d4d772a-f271-11f1-82b8-4b836ddcba5a
# ╟─138db6e6-95d1-4daa-ad6c-cbe071148600
# ╠═9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
# ╠═8875e317-f725-44ce-ad84-d060d6c5fe20
# ╠═c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
# ╠═1b2c3d4e-0003-4000-8000-000000000003
# ╠═1b2c3d4e-0004-4000-8000-000000000004
# ╠═ce2de7b7-733c-44d1-a421-0f4625a4fe7f
# ╠═4b583f40-4dd8-4d39-9d60-cb56a08cc48b
# ╟─0c289ea0-892e-4fce-b7d1-955e83a721d3
# ╠═0bdcc5b7-7fba-4998-a480-982a966efa14
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c01
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c02
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c03
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c04
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c05
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c06
# ╟─d2d3eabc-131a-4dc8-9f88-36a4bd622729
# ╟─22ac1095-1b3c-4f68-8b6c-b10ba8bcbbf5
# ╠═d98203cb-6ebc-49e3-8a31-3c2284a6de98
# ╠═da4d5236-74ca-4d01-acb1-5e5e46088da7
# ╟─23f40677-ade5-41f7-8fe1-73419a259638
# ╟─0e9e3de3-c467-41ab-b66b-9a8c28880e50
# ╟─3a010001-3000-4000-8000-000000000001
# ╟─3a010003-3000-4000-8000-000000000001
# ╟─3b010001-3000-4000-8000-000000000001
# ╟─3b010000-3000-4000-8000-000000000001
# ╟─3b010002-3000-4000-8000-000000000001
# ╟─3b010003-3000-4000-8000-000000000001
# ╟─3b010004-3000-4000-8000-000000000001
# ╟─3c010000-3000-4000-8000-000000000001
# ╟─3c010001-3000-4000-8000-000000000001
# ╟─3c010002-3000-4000-8000-000000000001
# ╟─3c010003-3000-4000-8000-000000000001
# ╟─c0b889f8-f3c7-403d-a546-ef10309e4b64
# ╟─4a010000-4000-4000-8000-000000000001
# ╟─4a010002-4000-4000-8000-000000000001
# ╟─4a010003-4000-4000-8000-000000000001
# ╟─4a010004-4000-4000-8000-000000000001
# ╟─4b010000-4000-4000-8000-000000000001
# ╟─4b010001-4000-4000-8000-000000000001
# ╟─4b010002-4000-4000-8000-000000000001
# ╟─4b010003-4000-4000-8000-000000000001
# ╟─4c010000-4000-4000-8000-000000000001
# ╟─4c010001-4000-4000-8000-000000000001
# ╟─4c010002-4000-4000-8000-000000000001
# ╟─4c010003-4000-4000-8000-000000000001
# ╟─13806cb2-7a9e-4526-a4a2-edda20330d5d
# ╟─33454f82-d62a-4915-9c9a-6f0c77784324
# ╟─09616cf4-d6ce-413e-8353-5207b62f7efc
# ╟─97fb98cc-032a-476b-9970-0d29fdcaa3cf
# ╟─17c20fac-2ce8-4659-b319-05db94a75db1
# ╟─f04fbced-a57b-4637-a2e7-84a993d0efb9
