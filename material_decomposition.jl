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

# ╔═╡ 1b2c3d4e-0002-4000-8000-000000000002
using LinearAlgebra: Diagonal, cholesky, dot, inv

# ╔═╡ c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
using PlutoUI: Select, Slider, TableOfContents

# ╔═╡ 1b2c3d4e-0003-4000-8000-000000000003
using Printf: @sprintf

# ╔═╡ 1b2c3d4e-0004-4000-8000-000000000004
using Statistics: mean, std

# ╔═╡ ce2de7b7-733c-44d1-a421-0f4625a4fe7f
using WasmMakie:
    Axis,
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
    hidespines!,
    hlines!,
    lines!,
    poly!,
    rowgap!,
    rowsize!,
    scatter!,
    text!,
    vlines!,
    vspan!,
    xlims!,
    ylims!

# ╔═╡ 5d4d772a-f271-11f1-82b8-4b836ddcba5a
md"""
# Material Decomposition in Computed Tomography: A Review

Open-source companion notebook for the *Medical Physics* review paper on computed tomography (CT) material decomposition.
"""

# ╔═╡ 138db6e6-95d1-4daa-ad6c-cbe071148600
md"""
## Imports
"""

# ╔═╡ 1b2c3d4e-0001-4000-8000-000000000001
import BasisSimulator as BS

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
FIG_STYLE = (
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
    fig,
    title_row::Int,
    col::Int,
    title::AbstractString,
    subtitle::AbstractString;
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

    le_line(
        label::AbstractString,
        color::String;
        alpha::Float64 = 1.0,
        style::Int = 0,
        lw::Float64 = 3.2,
    ) = LegendEntry(String(label), color, alpha, 0, style, lw)

    le_box(label::AbstractString, color::String; alpha::Float64 = 1.0) = LegendEntry(
        String(label),
        color,
        alpha,
        1,
        0,
        0.0,
    )

    le_dot(label::AbstractString, color::String; alpha::Float64 = 1.0) = LegendEntry(
        String(label),
        color,
        alpha,
        2,
        0,
        0.0,
    )

    function draw_pill_box!(ax, x0::Float64, x1::Float64, y0::Float64, y1::Float64)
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
        ax,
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
| ``\lambda_{ik}, Y_{ik}`` | **Expected** and **noisy measured** photon counts in ray ``i``, channel ``k`` (Eqs. 3–4) | Colored bar heights and error whiskers in Fig. 3B Panel D |
| ``\mathrm{VMI}(E_0), \mathrm{VNC}`` | **Virtual monoenergetic** and **virtual non-contrast** CT images in HU (Eqs. 5–6) | Live synthesized phantom maps in Fig. 3C Panels A and B |
| ``\boldsymbol{\Sigma}_f, \sigma_{\mathrm{VMI}}(E_0)`` | **Basis noise covariance** and resulting **VMI noise** across energy (Eq. 9) | Tilted anti-correlated cloud and U-shaped curve in Fig. 3C Panels C and D |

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
"""

# ╔═╡ 3a010001-3000-4000-8000-000000000001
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

    # Normalize to matched clinical body-CT air-ray photon budget (1.0e6 photons/ray total).
    I0_total = 1.0e6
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
        pcct_S,
        bin_edges,
        I0_total,
        mean_E80 = BS.spectrum_mean_energy(E80_f, S80_f),
        mean_E140sn = BS.spectrum_mean_energy(E140sn_f, S140sn_f),
        mean_E140p = BS.spectrum_mean_energy(E140p_f, S140p_f),
    )
end

# ╔═╡ 3a010002-3000-4000-8000-000000000001
REF_PHANTOMS = let
    n_xy = 256
    fov_cm = 35.0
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

    # Exact physical composition maps for Gammex 472 (0-based mask IDs: 10..16 = Ca, 20..26 = I).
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
            g_f_water[i, j] = 1.0
            g_ca_mgml[i, j] = ca_map[id]
        elseif haskey(i_map, id)
            g_f_water[i, j] = 1.0
            g_i_mgml[i, j] = i_map[id]
        end
    end

    # Precompute center-view fan-beam path lengths across Gammex 472 for interactive Figure 3B.
    sad_cm = 61.0
    sdd_cm = 111.3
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

# ╔═╡ 3a010003-3000-4000-8000-000000000001
let
    ph = REF_PHANTOMS
    p = SEC3_PHYSICS
    xs = collect(range(-0.5 * ph.fov_cm, 0.5 * ph.fov_cm; length = ph.n_xy))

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

    ax1 = Axis(fig[4, 1]; aspect = DataAspect())
    heatmap!(ax1, xs, xs, ph.g_hu70; colormap = :grays, colorrange = (-300.0, 600.0))
    # Circle the HU-matched pair: Ca 100 mg/mL (amber) and I 15 mg/mL (purple).
    ang = collect(range(0.0, 2.0 * pi; length = 60))
    r_ring = 1.65
    lines!(
        ax1,
        ph.ca100_xy[1] .+ r_ring .* cos.(ang),
        ph.ca100_xy[2] .+ r_ring .* sin.(ang);
        color = FIG_STYLE.calcium,
        linewidth = 3.2,
    )
    lines!(
        ax1,
        ph.i15_xy[1] .+ r_ring .* cos.(ang),
        ph.i15_xy[2] .+ r_ring .* sin.(ang);
        color = FIG_STYLE.iodine,
        linewidth = 3.2,
    )
    lines!(
        ax1,
        [ph.ca100_xy[1] + 1.15, 8.8],
        [ph.ca100_xy[2] + 1.15, 12.6];
        color = FIG_STYLE.calcium,
        linewidth = 2.4,
    )
    lines!(
        ax1,
        [ph.i15_xy[1] + 1.35, 8.8],
        [ph.i15_xy[2] - 0.95, -12.6];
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
    hidespines!(ax1)

    ax2 = Axis(fig[4, 2]; aspect = DataAspect())
    heatmap!(ax2, xs, xs, ph.x_hu70; colormap = :grays, colorrange = (-1000.0, 600.0))
    hidedecorations!(ax2)
    hidespines!(ax2)

    ax3 = standard_axis(
        fig[4, 3];
        xlabel = "X-Ray Energy (keV)",
        ylabel = "CT Number (HU)",
        xticks = [40.0, 60.0, 80.0, 100.0, 120.0, 140.0],
        yticks = [-200.0, 0.0, 400.0, 800.0, 1200.0],
    )
    mask_e = p.E_grid .>= 40.0
    Ee = p.E_grid[mask_e]
    hu_of(mu_v) = 1000.0 .* (mu_v[mask_e] ./ p.mu_water[mask_e] .- 1.0)
    hu_ca100 = hu_of(p.mu_ca100)
    hu_i15 = hu_of(p.mu_i15)
    hu_i10 = hu_of(p.mu_i10)
    hu_adip = hu_of(p.mu_adipose)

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

Use the controls below to switch between **Dual-Energy CT (`80 / 140Sn kVp`)** and **4-Bin Photon-Counting CT (`140 kVp`)** and sweep the orange X-ray beam across the Gammex 472 phantom to watch Eqs. (1)–(4) respond live.
"""

# ╔═╡ 3b010002-3000-4000-8000-000000000001
md"""
**Scanner Architecture:** $(@bind sec3_scanner Select(["dect" => "Dual-Energy CT (80 / 140Sn kVp, K = 2)", "pcct" => "Photon-Counting CT (140 kVp, 4 Bins, K = 4)"]))

**Aim X-Ray Beam Across Phantom (Detector Channel):** $(@bind sec3_ray_col Slider(36:2:220, default = 144, show_value = true))
"""

# ╔═╡ 3b010003-3000-4000-8000-000000000001
let
    ph = REF_PHANTOMS
    p = SEC3_PHYSICS
    col = clamp(Int(sec3_ray_col), 1, length(ph.ray_angles))
    is_pcct = (sec3_scanner == "pcct")

    Aw = ph.A_water[col]
    Aca = ph.A_ca_g[col]
    Ai = ph.A_i_g[col]

    # Exact mass attenuation curves for Water, Calcium, and Iodine along the ray (Eq. 3).
    E = p.E_grid
    nE = length(E)
    mu_ca_mass = Float64[BS.compute_mass_μ_at_energy(BS.XA.Materials.calcium, e) for e in E]
    mu_i_mass = Float64[BS.compute_mass_μ_at_energy(BS.XA.Materials.iodine, e) for e in E]
    trans = Float64[
        exp(-(Aw * p.mu_water[e] + Aca * mu_ca_mass[e] + Ai * mu_i_mass[e]))
        for e in 1:nE
    ]

    S_mat = is_pcct ? p.pcct_S : p.dect_S
    K = size(S_mat, 1)
    exiting = [S_mat[k, :] .* trans for k in 1:K]
    lambdas = [sum(exiting[k]) for k in 1:K]
    entering_sum = vec(sum(S_mat; dims = 1))

    ch_colors = is_pcct ?
        [FIG_STYLE.bin1, FIG_STYLE.bin2, FIG_STYLE.bin3, FIG_STYLE.bin4] :
        [FIG_STYLE.water, FIG_STYLE.bin3]
    ch_names = is_pcct ?
        ["B1 (20–35)", "B2 (35–55)", "B3 (55–70)", "B4 (70+)"] :
        ["Low (80 kVp)", "High (140Sn kVp)"]

    # Fan-beam gantry geometry for Panel A.
    sx, sy = 0.0, ph.sad_cm
    arc_x = Float64[sx + ph.sdd_cm * sin(a) for a in ph.ray_angles]
    arc_y = Float64[sy - ph.sdd_cm * cos(a) for a in ph.ray_angles]
    rx, ry = arc_x[col], arc_y[col]

    fig = Figure(
        size = (1500, 1120),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    # Panel A: 2D gantry schematic + live orange ray.
    add_panel_header!(
        fig,
        1,
        1,
        "A. X-Ray Beam Through Phantom (Eq. 2)",
        @sprintf(
            "Path: %.1f cm Water, %.0f mg/cm² Ca, %.0f mg/cm² I",
            Aw,
            1000.0 * Aca,
            1000.0 * Ai,
        ),
    )
    axA = Axis(fig[4, 1]; aspect = DataAspect())
    hidedecorations!(axA)
    hidespines!(axA)
    ring_t = collect(range(0.0, 2.0 * pi; length = 120))
    lines!(
        axA,
        66.0 .* cos.(ring_t),
        66.0 .* sin.(ring_t);
        color = FIG_STYLE.gray_light,
        linewidth = 5.5,
    )
    fan_pts = vcat([(sx, sy)], [(arc_x[k], arc_y[k]) for k in eachindex(arc_x)])
    poly!(axA, fan_pts; color = (FIG_STYLE.gray_light, 0.35), strokewidth = 0)

    ph_disp = copy(ph.g_hu70)
    for j in axes(ph_disp, 2), i in axes(ph_disp, 1)
        ph_disp[i, j] <= -900.0 && (ph_disp[i, j] = NaN)
    end
    xs_ph = collect(range(-0.5 * ph.fov_cm, 0.5 * ph.fov_cm; length = ph.n_xy))
    heatmap!(axA, xs_ph, xs_ph, ph_disp; colormap = :grays, colorrange = (-300.0, 600.0))
    lines!(axA, arc_x, arc_y; color = FIG_STYLE.gray_dark, linewidth = 8.0)
    lines!(axA, [sx, rx], [sy, ry]; color = FIG_STYLE.ray, linewidth = 4.0)
    scatter!(axA, [rx], [ry]; color = FIG_STYLE.ray, markersize = 16)
    scatter!(axA, [sx], [sy]; marker = :rect, color = FIG_STYLE.text, markersize = 22)
    scatter!(axA, [sx], [sy]; marker = :circle, color = FIG_STYLE.ray, markersize = 9)
    draw_pill_box!(axA, -24.0, 24.0, 68.0, 80.0)
    text!(
        axA,
        0.0,
        74.0;
        text = "X-Ray Tube",
        align = (:center, :center),
        fontsize = 18,
        font = :bold,
        color = FIG_STYLE.text,
    )
    draw_pill_box!(axA, -50.0, 50.0, -76.0, -64.0)
    text!(
        axA,
        0.0,
        -70.0;
        text = is_pcct ? "4-Bin PCCT Detector Arc" : "DECT Detector Arc",
        align = (:center, :center),
        fontsize = 18,
        font = :bold,
        color = FIG_STYLE.gray_dark,
    )
    xlims!(axA, -84.0, 84.0)
    ylims!(axA, -82.0, 84.0)

    # Panel B: Basis linear attenuation curves + spectral bin/band overlays.
    add_panel_header!(
        fig,
        1,
        2,
        "B. Material Attenuation Curves (Eq. 1)",
        "Water, Bone, and High-Z K-Edges (I 33.2, Gd 50.2 keV)";
        left_shift = -78.0,
    )
    axB = standard_axis(
        fig[4, 2];
        xlabel = "X-Ray Energy (keV)",
        ylabel = "Attenuation Coefficient (cm⁻¹)",
        yscale = log10,
        xticks = [20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0],
        yticks = ([0.01, 0.1, 1.0, 10.0], ["0.01", "0.1", "1", "10"]),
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
        for thr in (35.0, 55.0, 70.0)
            vlines!(axB, thr; color = FIG_STYLE.muted, linestyle = :dash, linewidth = 1.6)
        end
    else
        vspan!(axB, 25.0, 80.0; color = (FIG_STYLE.water, 0.08))
        vspan!(axB, 80.0, 140.0; color = (FIG_STYLE.bin3, 0.08))
        text!(
            axB,
            52.0,
            0.0056;
            text = "80 kVp Band",
            align = (:center, :center),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.water,
        )
        text!(
            axB,
            110.0,
            0.0056;
            text = "140Sn kVp Band",
            align = (:center, :center),
            fontsize = 16,
            font = :bold,
            color = FIG_STYLE.bin3,
        )
    end
    lines!(axB, E, p.mu_water; color = FIG_STYLE.water, linewidth = 3.2)
    lines!(axB, E, p.mu_bone; color = FIG_STYLE.calcium, linewidth = 3.2)
    lines!(axB, E, p.mu_i_10mg; color = FIG_STYLE.iodine, linewidth = 3.2)
    lines!(axB, E, p.mu_gd_10mg; color = FIG_STYLE.gadolinium, linewidth = 3.2)
    draw_legend_pill!(
        axB,
        74.0,
        138.0,
        1.15,
        11.8,
        LegendEntry[
            le_line("Cortical Bone", FIG_STYLE.calcium; lw = 3.2),
            le_line("Water", FIG_STYLE.water; lw = 3.2),
            le_line("Iodine (10 mg/mL)", FIG_STYLE.iodine; lw = 3.2),
            le_line("Gadolinium (10 mg/mL)", FIG_STYLE.gadolinium; lw = 3.2),
        ];
        ncols = 1,
        ylog = true,
        fontsize = 16,
    )
    xlims!(axB, 20.0, 140.0)
    ylims!(axB, 0.0038, 15.0)

    # Panel C: Exiting polychromatic photon spectra vs. entering air beam (Eq. 3).
    add_panel_header!(
        fig,
        6,
        1,
        "C. Exiting Polychromatic Spectra (Eq. 3)",
        "Filled Area = Surviving Photons; Dashed = Entering Air Beam";
        left_shift = -78.0,
    )
    axC = standard_axis(
        fig[9, 1];
        xlabel = "X-Ray Energy (keV)",
        ylabel = "Exiting Photons per 0.5 keV",
        xticks = [20.0, 40.0, 60.0, 80.0, 100.0, 120.0, 140.0],
    )
    ymax_c = max(maximum(maximum.(exiting)), 1.0e-6)
    ent_scaled = 0.62 * ymax_c .* (entering_sum ./ max(maximum(entering_sum), 1.0e-6))
    zeros_e = zeros(Float64, nE)
    lines!(axC, E, ent_scaled; color = FIG_STYLE.muted, linestyle = :dash, linewidth = 2.6)
    vlines!(axC, 33.2; color = FIG_STYLE.iodine, linestyle = :dot, linewidth = 2.4)
    for k in 1:K
        band!(axC, E, zeros_e, exiting[k]; color = (ch_colors[k], 0.36))
        lines!(axC, E, exiting[k]; color = ch_colors[k], linewidth = 2.4)
    end
    yC_top = 1.68 * ymax_c
    leg_c_entries = is_pcct ?
        LegendEntry[
            le_line("Entering Beam (Air)", FIG_STYLE.muted; style = 1, lw = 2.6),
            le_line("Iodine Edge (33.2)", FIG_STYLE.iodine; style = 2, lw = 2.4),
            le_box("Bin 1 (20–35 keV)", FIG_STYLE.bin1),
            le_box("Bin 2 (35–55 keV)", FIG_STYLE.bin2),
            le_box("Bin 3 (55–70 keV)", FIG_STYLE.bin3),
            le_box("Bin 4 (70+ keV)", FIG_STYLE.bin4),
        ] :
        LegendEntry[
            le_line("Entering Beam (Air)", FIG_STYLE.muted; style = 1, lw = 2.6),
            le_line("Iodine Edge (33.2)", FIG_STYLE.iodine; style = 2, lw = 2.4),
            le_box("Low (80 kVp)", FIG_STYLE.water),
            le_box("High (140Sn kVp)", FIG_STYLE.bin3),
        ]
    draw_legend_pill!(
        axC,
        24.0,
        138.0,
        1.12 * ymax_c,
        1.62 * ymax_c,
        leg_c_entries;
        ncols = 2,
        fontsize = 16,
    )
    xlims!(axC, 20.0, 140.0)
    ylims!(axC, 0.0, yC_top)

    # Panel D: Expected counts and Poisson noise spread (Eqs. 3–4).
    add_panel_header!(
        fig,
        6,
        2,
        "D. Expected Counts and Poisson Spread (Eqs. 3–4)",
        "Bars = Expected Counts (Eq. 3); Whiskers = ±√λ (Eq. 4)";
        left_shift = -78.0,
    )
    axD = standard_axis(
        fig[9, 2];
        xlabel = is_pcct ?
            "Photon-Counting Energy Bin (keV)" :
            "Dual-Energy Spectral Channel",
        ylabel = "Photons per Ray",
        xticks = (collect(1.0:Float64(K)), ch_names),
    )
    bar_hw = is_pcct ? 0.3 : 0.24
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
        lines!(axD, [xk, xk], [lo, hi]; color = FIG_STYLE.text, linewidth = 2.6)
        lines!(axD, [xk - 0.1, xk + 0.1], [lo, lo]; color = FIG_STYLE.text, linewidth = 2.6)
        lines!(axD, [xk - 0.1, xk + 0.1], [hi, hi]; color = FIG_STYLE.text, linewidth = 2.6)
    end
    yD_max = max(maximum(lambdas .+ sqrt.(max.(lambdas, 0.0))), 10.0)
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

    for r in (1, 6)
        rowsize!(fig.layout, r, Fixed(FIG_STYLE.title_h))
        rowsize!(fig.layout, r + 1, Fixed(FIG_STYLE.subtitle_h))
        rowsize!(fig.layout, r + 2, Fixed(FIG_STYLE.header_gap))
    end
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 3b010004-3000-4000-8000-000000000001
md"""
### Step-by-Step Guide to Figure 3B (Reading Eqs. 1–4 Visually)

1. **Panel A (Material path lengths, Eq. 2):** The orange ray traces one line through the Gammex 472 phantom from the X-ray tube to the detector arc. The subtitle reports the exact integrated water, calcium, and iodine path lengths along that beam. *Try this:* drag the channel slider from `40` (air) into the phantom center (`128`, water) and onto the `100 mg/mL` calcium and `15 mg/mL` iodine rods (`140`–`148`).
2. **Panel B (Pure attenuation physics, Eq. 1):** Water and cortical bone decrease smoothly with energy, whereas iodine and gadolinium exhibit sharp K-edge jumps at `33.2 keV` and `50.2 keV`. Switch **Scanner Architecture** between DECT and PCCT to see how four photon-counting bins subdivide the same `140 kVp` beam around the K-edge region.
3. **Panel C (Beam hardening, Eq. 3):** Compare the surviving colored spectra with the dashed entering air beam. Low-energy photons attenuate much faster than high-energy photons, shifting every surviving curve rightward toward higher mean energy.
4. **Panel D (Measured channel counts, Eqs. 3–4):** Summing the area under each colored curve in Panel C yields the expected counts ``\lambda_{ik}``, and the black whiskers mark the ``\pm\sqrt{\lambda_{ik}}`` Poisson spread.

## 3.3 Universal Derived Spectral Outputs and Anti-Correlated Basis Noise (Eqs. 5–9)

Once any estimator from Sections 4 through 8 produces basis volume-fraction maps ``\hat{f}_m(\mathbf{r})``, clinical quantitative images follow directly from four universal formulas:

1. **Virtual Monoenergetic Image (VMI, Eq. 5):** Synthesize linear attenuation at any target energy ``E_0`` (typically 40 to 140 keV) and convert to Hounsfield units:

```math
\hat{\mu}(\mathbf{r}, E_0) = \sum_{m=1}^{M} \hat{f}_m(\mathbf{r})\,\mu_m(E_0), \qquad \mathrm{VMI}(\mathbf{r}, E_0) = 1000\left(\frac{\hat{\mu}(\mathbf{r}, E_0)}{\mu_{\mathrm{w}}(E_0)} - 1\right) \qquad \text{(Eq. 5)}
```

2. **Virtual Non-Contrast Image (VNC, Eq. 6):** Remove the iodinated contrast component (``\hat{f}_{\mathrm{I}}(\mathbf{r}) \to 0``) while retaining background soft tissue, fat, and calcium at a reference energy ``E_{\mathrm{ref}}`` (typically 70 keV):

```math
\hat{\mu}_{\mathrm{VNC}}(\mathbf{r}, E_{\mathrm{ref}}) = \sum_{m \neq \mathrm{I}} \hat{f}_m(\mathbf{r})\,\mu_m(E_{\mathrm{ref}}) \qquad \text{(Eq. 6)}
```

3. **Relative Electron Density (``\rho_e``, Eq. 7) and Effective Atomic Number (``Z_{\mathrm{eff}}``, Eq. 8):** For pure basis densities ``\rho_{e,m}`` and atomic numbers ``Z_m`` (with standard exponent ``\beta \approx 2.94`` to ``3.8``):

```math
\hat{\rho}_e(\mathbf{r}) = \sum_{m=1}^{M} \hat{f}_m(\mathbf{r})\,\rho_{e,m} \quad \text{(Eq. 7)}, \qquad \hat{Z}_{\mathrm{eff}}(\mathbf{r}) = \left(\frac{\sum_{m=1}^{M} \hat{f}_m(\mathbf{r})\,\rho_{e,m}\,Z_m^{\beta}}{\hat{\rho}_e(\mathbf{r})}\right)^{1/\beta} \quad \text{(Eq. 8)}
```

4. **Basis Noise Covariance and Anti-Correlated VMI Variance (Eq. 9):** Because spectral overlap makes the basis Jacobian ``\mathbf{J}`` (with entries ``J_{km} = \partial \lambda_k / \partial A_m``) ill-conditioned, unbiased basis estimates carry **strongly negative noise covariance** (``\Sigma_{12} < 0``). When an estimate fluctuates upward in iodine, it fluctuates downward in water so that total polychromatic attenuation stays nearly unchanged. Projecting that covariance through the VMI weights ``\mathbf{u}(E_0) = [\mu_1(E_0), \dots, \mu_M(E_0)]^\top`` produces the classic U-shaped VMI noise curve:

```math
\boldsymbol{\Sigma}_A = \left(\mathbf{J}^\top \boldsymbol{\Lambda}^{-1} \mathbf{J}\right)^{-1}, \qquad \sigma_{\mathrm{VMI}}^2(E_0) = \left(\frac{1000}{\mu_{\mathrm{w}}(E_0)}\right)^2 \mathbf{u}(E_0)^\top \boldsymbol{\Sigma}_f\,\mathbf{u}(E_0) \qquad \text{(Eq. 9)}
```

Drag the **VMI Energy** slider below to inspect how iodine contrast, the VNC map, the anti-correlated noise projection direction, and VMI noise evolve from 40 to 140 keV.
"""

# ╔═╡ 3c010001-3000-4000-8000-000000000001
md"""
**Synthesize Virtual Monoenergetic Energy (keV):** $(@bind sec3_vmi_kev Slider(40:5:140, default = 70, show_value = true))
"""

# ╔═╡ 3c010002-3000-4000-8000-000000000001
let
    ph = REF_PHANTOMS
    p = SEC3_PHYSICS
    E0 = Float64(sec3_vmi_kev)
    xs = collect(range(-0.5 * ph.fov_cm, 0.5 * ph.fov_cm; length = ph.n_xy))

    # Synthesize exact VMI at E0 and exact VNC at 70 keV across the Gammex 472 phantom.
    mu_w_E0 = BS.compute_μ_at_energy(BS.XA.Materials.water, E0)
    vmi_mu = Float64.(BS.compute_μ(ph.gammex, E0)[:, :, 1])
    vmi_hu = 1000.0 .* (vmi_mu ./ mu_w_E0 .- 1.0)

    # VNC at 70 keV: replace all 7 iodine rods (0-based IDs 20..26) with water while keeping all calcium rods.
    mu_w70 = BS.compute_μ_at_energy(BS.XA.Materials.water, 70.0)
    vnc_hu = copy(ph.g_hu70)
    for j in axes(vnc_hu, 2), i in axes(vnc_hu, 1)
        id = Int(ph.g_mask[i, j])
        if 20 <= id <= 26
            vnc_hu[i, j] = 0.0
        end
    end

    # Compute exact Cramér-Rao Fisher covariance for Water + Iodine (10 mg/mL basis) through 20 cm water + 20 mg/cm^2 I.
    E = p.E_grid
    nE = length(E)
    Aw_ref = 20.0
    Ai_ref = 0.02 # 20 mg/cm^2 = 2.0 cm of 10 mg/mL iodine basis
    f1 = p.mu_water
    f2 = p.mu_i_10mg # cm^-1 per 10 mg/mL iodine unit

    function fisher_cov(S_mat::Matrix{Float64})
        K = size(S_mat, 1)
        trans = Float64[exp(-(Aw_ref * f1[e] + (Ai_ref / 0.01) * f2[e])) for e in 1:nE]
        J = zeros(Float64, K, 2)
        lam = zeros(Float64, K)
        for k in 1:K
            for e in 1:nE
                w = S_mat[k, e] * trans[e]
                lam[k] += w
                J[k, 1] -= w * f1[e]
                J[k, 2] -= w * f2[e]
            end
        end
        F = J' * Diagonal(1.0 ./ max.(lam, 1.0)) * J
        C = inv(F)
        return 0.5 .* (C .+ C')
    end

    # Scale projection covariance to representative 1-pixel image-domain standard deviations (~10 HU at 70 keV).
    cov_dect = 0.053 .* fisher_cov(p.dect_S)
    cov_pcct = 0.053 .* fisher_cov(p.pcct_S)
    rho_dect = cov_dect[1, 2] / sqrt(cov_dect[1, 1] * cov_dect[2, 2])
    rho_pcct = cov_pcct[1, 2] / sqrt(cov_pcct[1, 1] * cov_pcct[2, 2])

    # Deterministic 450-point Gaussian cloud from Cholesky of cov_dect for Panel C.
    L_d = cholesky(cov_dect).L
    n_pts = 450
    dw = Vector{Float64}(undef, n_pts)
    di = Vector{Float64}(undef, n_pts)
    st = UInt64(135792468)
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
        v = L_d * [z1, z2]
        dw[idx] = v[1]
        di[idx] = 10.0 * v[2] # convert basis unit to mg/mL iodine fluctuation
    end

    # VMI noise vs. energy curves (Eq. 9): correlated vs. hypothetical uncorrelated (rho = 0).
    Es_vmi = collect(40.0:1.0:140.0)
    sigma_dect = zeros(Float64, length(Es_vmi))
    sigma_pcct = zeros(Float64, length(Es_vmi))
    sigma_uncorr = zeros(Float64, length(Es_vmi))
    cov_diag = Diagonal([cov_dect[1, 1], cov_dect[2, 2]])
    for (idx, ee) in enumerate(Es_vmi)
        mw = BS.compute_μ_at_energy(BS.XA.Materials.water, ee)
        mi = 0.01 * BS.compute_mass_μ_at_energy(BS.XA.Materials.iodine, ee)
        u = [mw, mi]
        scale = 1000.0 / mw
        sigma_dect[idx] = scale * sqrt(max(dot(u, cov_dect * u), 0.0))
        sigma_pcct[idx] = scale * sqrt(max(dot(u, cov_pcct * u), 0.0))
        sigma_uncorr[idx] = scale * sqrt(max(dot(u, cov_diag * u), 0.0))
    end
    idx_e0 = argmin(abs.(Es_vmi .- E0))
    idx_opt = argmin(sigma_dect)

    fig = Figure(
        size = (1500, 1080),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = FIG_STYLE.figure_padding,
    )

    add_panel_header!(
        fig,
        1,
        1,
        @sprintf("A. Virtual Monoenergetic Image (%.0f keV)", E0),
        "Eq. (5): Iodine Brightens at Low keV, Fades at High keV",
    )
    add_panel_header!(
        fig,
        1,
        2,
        "B. Virtual Non-Contrast Image (70 keV)",
        "Eq. (6): Iodine Removed; Water and Calcium Preserved",
    )
    add_panel_header!(
        fig,
        6,
        1,
        "C. Anti-Correlated Basis Noise Cloud",
        @sprintf("DECT Basis Correlation ρ = %.2f (PCCT ρ = %.2f)", rho_dect, rho_pcct);
        left_shift = -78.0,
    )
    add_panel_header!(
        fig,
        6,
        2,
        "D. VMI Noise Across Energy (Eq. 9)",
        @sprintf("Minimum Near %.0f keV Where Anti-Correlation Cancels", Es_vmi[idx_opt]);
        left_shift = -78.0,
    )

    ax1 = Axis(fig[4, 1]; aspect = DataAspect())
    heatmap!(ax1, xs, xs, vmi_hu; colormap = :grays, colorrange = (-300.0, 800.0))
    hidedecorations!(ax1)
    hidespines!(ax1)

    ax2 = Axis(fig[4, 2]; aspect = DataAspect())
    heatmap!(ax2, xs, xs, vnc_hu; colormap = :grays, colorrange = (-300.0, 800.0))
    hidedecorations!(ax2)
    hidespines!(ax2)

    ax3 = standard_axis(
        fig[9, 1];
        xlabel = "Water Volume-Fraction Error (Δf)",
        ylabel = "Iodine Error (mg/mL)",
    )
    hlines!(ax3, 0.0; color = FIG_STYLE.gray_light, linewidth = 1.6)
    vlines!(ax3, 0.0; color = FIG_STYLE.gray_light, linewidth = 1.6)
    scatter!(ax3, dw, di; color = (FIG_STYLE.primary, 0.38), markersize = 10)
    # Exact VMI weight gradient in displayed screen coordinates: Δμ(E0) = (μ_w lim_w) X + (μ_I lim_i) Y.
    mw0 = BS.compute_μ_at_energy(BS.XA.Materials.water, E0)
    mi0 = 0.001 * BS.compute_mass_μ_at_energy(BS.XA.Materials.iodine, E0)
    lim_w = max(3.2 * std(dw), 0.04)
    lim_i = max(3.2 * std(di), 0.8)
    gx_scr = mw0 * lim_w
    gy_scr = mi0 * lim_i
    gnorm = hypot(gx_scr, gy_scr)
    px = 0.72 * (gx_scr / gnorm) * lim_w
    py = 0.72 * (gy_scr / gnorm) * lim_i
    lines!(ax3, [-px, px], [-py, py]; color = FIG_STYLE.ray, linewidth = 3.6)
    scatter!(ax3, [px], [py]; color = FIG_STYLE.ray, markersize = 14)
    draw_pill_box!(ax3, -0.96 * lim_w, 0.96 * lim_w, 0.68 * lim_i, 0.96 * lim_i)
    text!(
        ax3,
        0.0,
        0.82 * lim_i;
        text = @sprintf("Orange Line: %.0f keV VMI Weight Direction", E0),
        align = (:center, :center),
        fontsize = 16,
        font = :bold,
        color = FIG_STYLE.ray,
    )
    xlims!(ax3, -lim_w, lim_w)
    ylims!(ax3, -lim_i, lim_i)

    ax4 = standard_axis(
        fig[9, 2];
        xlabel = "Virtual Monoenergetic Energy (keV)",
        ylabel = "Relative VMI Noise (HU)",
        xticks = [40.0, 60.0, 80.0, 100.0, 120.0, 140.0],
    )
    lines!(
        ax4,
        Es_vmi,
        sigma_uncorr;
        color = FIG_STYLE.muted,
        linestyle = :dash,
        linewidth = 2.8,
    )
    lines!(ax4, Es_vmi, sigma_dect; color = FIG_STYLE.water, linewidth = 3.4)
    lines!(ax4, Es_vmi, sigma_pcct; color = FIG_STYLE.bin3, linewidth = 3.4)
    vlines!(ax4, E0; color = FIG_STYLE.ray, linestyle = :dot, linewidth = 2.6)
    scatter!(ax4, [E0], [sigma_dect[idx_e0]]; color = FIG_STYLE.ray, markersize = 15)
    y4_max = max(maximum(sigma_uncorr), maximum(sigma_dect)) * 1.12
    draw_legend_pill!(
        ax4,
        76.0,
        138.0,
        0.56 * y4_max,
        0.96 * y4_max,
        LegendEntry[
            le_line("DECT (80 / 140Sn kVp)", FIG_STYLE.water; lw = 3.4),
            le_line("PCCT (140 kVp, 4 Bins)", FIG_STYLE.bin3; lw = 3.4),
            le_line("If Uncorrelated (ρ = 0)", FIG_STYLE.muted; style = 1, lw = 2.8),
            le_dot(@sprintf("Selected Energy (%.0f keV)", E0), FIG_STYLE.ray),
        ];
        ncols = 1,
        fontsize = 16,
    )
    xlims!(ax4, 40.0, 140.0)
    ylims!(ax4, 0.0, y4_max)

    for r in (1, 6)
        rowsize!(fig.layout, r, Fixed(FIG_STYLE.title_h))
        rowsize!(fig.layout, r + 1, Fixed(FIG_STYLE.subtitle_h))
        rowsize!(fig.layout, r + 2, Fixed(FIG_STYLE.header_gap))
    end
    rowsize!(fig.layout, 5, Fixed(FIG_STYLE.panel_row_gap))
    rowgap!(fig.layout, FIG_STYLE.row_gap)
    colgap!(fig.layout, FIG_STYLE.col_gap)
    fig
end

# ╔═╡ 3c010003-3000-4000-8000-000000000001
md"""
### Step-by-Step Guide to Figure 3C (Reading Eqs. 5–9 Visually)

1. **Panel A (Live VMI, Eq. 5):** Drag the **VMI Energy** slider down to `40 keV` and watch the outer iodine rods brighten sharply as attenuation climbs toward the `33.2 keV` K-edge. Drag it up to `120–140 keV` and iodine contrast drops while beam-hardening sensitivity falls.
2. **Panel B (VNC, Eq. 6):** Setting the iodine fraction to zero removes the outer iodine rods cleanly to the water baseline (`0 HU`) while leaving the inner calcium rods untouched.
3. **Panel C (Anti-correlated basis noise, Eq. 9):** Each blue dot is one noisy water-iodine estimate from the exact Fisher covariance. Notice the steep negative tilt (``\rho \approx -0.86``): whenever noise pushes iodine upward, it pushes water downward. The orange line shows the weighting direction of your selected VMI energy.
4. **Panel D (Why VMI noise has a minimum near 70 keV):** Compare the solid correlated curves with the dashed uncorrelated curve (``\rho = 0``). Around `68–75 keV`, the VMI weight vector runs nearly perpendicular to the long axis of the noise cloud in Panel C, canceling out most of the basis noise. Toward `40 keV`, the orange vector rotates into alignment with the long axis and VMI noise rises sharply, motivating the noise-reduction methods in Sections 5 through 7.

!!! tip "Section 3 Checkpoint: What We Built and Why It Matters"
    - **One shared mathematical language:** Every method in Sections 4 through 8 maps onto volume fractions ``f_m(\mathbf{r})`` (Eq. 1), polychromatic transmission physics (Eqs. 2–4), and universal derived outputs (Eqs. 5–9).
    - **Two shared reference phantoms:** Both the Gammex 472 quantitative rod phantom (with its HU-matched `100 mg/mL` calcium and `15 mg/mL` iodine pair at `80 keV`) and the XCAT 1.0 arterial-phase chest phantom are now built and ready in memory.
    - **Where we go next (Section 4):** We invert Eq. (3) directly in the **projection domain** (before tomographic reconstruction) to eliminate beam hardening, comparing empirical polynomial calibration with statistical maximum likelihood and multi-bin PCCT K-edge separation.
"""

# ╔═╡ c0b889f8-f3c7-403d-a546-ef10309e4b64
md"""
# 4. Projection-Domain Material Decomposition

*Model-based projection-domain methods (empirical polynomial and lookup-table calibration compared with statistical maximum likelihood), multi-bin photon-counting K-edge extension, and worked example displaying basis images and derived VMI and VNC outputs.*

### Key Reference Papers and Formulations

1. **Alvarez and Macovski (1976)** — *Energy-selective reconstructions in X-ray computerized tomography*, *Physics in Medicine and Biology* ([doi:10.1088/0031-9155/21/5/002](https://doi.org/10.1088/0031-9155/21/5/002)).
   - **Role:** Foundational projection-domain decomposition separating polychromatic line integrals before tomographic reconstruction to eliminate beam hardening.
   - **Parameterization:** Physical photoelectric and Compton basis coefficients $a_1(\mathbf{r}), a_2(\mathbf{r})$ in $\mu(\mathbf{r}, E) = a_1(\mathbf{r}) f_1(E) + a_2(\mathbf{r}) f_2(E)$, solved ray-by-ray for basis line integrals $A_1, A_2$ via polynomial approximation and Newton-Raphson inversion.
2. **Cardinal and Fenster (1990)** — *An accurate method for direct dual-energy calibration and decomposition*, *Medical Physics* ([doi:10.1118/1.596512](https://doi.org/10.1118/1.596512)).
   - **Role:** Canonical empirical calibration framework using conic and rational surface fits for fast, non-iterative projection-domain decomposition without explicit spectral knowledge.
   - **Parameterization:** Basis-material equivalent thicknesses $(t_1, t_2)$ in $\mathrm{cm}$ (or areal mass densities in $\mathrm{g/cm^2}$) mapped directly from measured dual-energy log-attenuations.
3. **Roessl and Proksa (2007)** — *K-edge imaging in x-ray computed tomography using multi-bin photon counting detectors*, *Physics in Medicine and Biology* ([doi:10.1088/0031-9155/52/15/020](https://doi.org/10.1088/0031-9155/52/15/020)).
   - **Role:** Foundational statistical maximum-likelihood (ML) projection-domain formulation extending Alvarez-Macovski to $M \ge 3$ bases with a high-$Z$ K-edge contrast agent and Poisson photon-counting bin statistics.
   - **Parameterization:** Basis line-integral weights $(A_{\mathrm{PE}}, A_{\mathrm{CS}}, A_K)$ estimated ray-by-ray by maximizing the multi-bin Poisson log-likelihood.
4. **Schlomka et al. (2008)** — *Experimental feasibility of multi-energy photon-counting K-edge imaging in pre-clinical computed tomography*, *Physics in Medicine and Biology* ([doi:10.1088/0031-9155/53/15/002](https://doi.org/10.1088/0031-9155/53/15/002)).
   - **Role:** Landmark experimental validation of multi-bin photon-counting K-edge projection-domain decomposition separating iodine and gadolinium simultaneously from soft tissue and bone.
   - **Parameterization:** Line-integral basis coefficients and contrast concentrations (photoelectric, Compton, iodine, and gadolinium) inverted via Poisson ML before filtered backprojection.
5. **Alvarez (2011)** — *Estimator for photon counting energy selective x-ray imaging with multibin pulse height analysis*, *Medical Physics* ([doi:10.1118/1.3574861](https://doi.org/10.1118/1.3574861)).
   - **Role:** Fast non-iterative lookup-table (A-table) estimator achieving near-Cramér-Rao lower bound variance for multi-bin photon-counting projection-domain decomposition. *(See also Wu et al., 2016, [doi:10.1088/0031-9155/61/10/3749](https://doi.org/10.1088/0031-9155/61/10/3749), for weighted multi-bin polynomial inversion.)*
   - **Parameterization:** Basis-material line-integral vector $\mathbf{A}$ (equivalent thicknesses or areal densities) estimated through locally linear and polynomial correction of log-normalized bin counts.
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
# ╠═1b2c3d4e-0001-4000-8000-000000000001
# ╠═8875e317-f725-44ce-ad84-d060d6c5fe20
# ╠═1b2c3d4e-0002-4000-8000-000000000002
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
# ╠═3a010001-3000-4000-8000-000000000001
# ╠═3a010002-3000-4000-8000-000000000001
# ╟─3a010003-3000-4000-8000-000000000001
# ╟─3b010001-3000-4000-8000-000000000001
# ╟─3b010002-3000-4000-8000-000000000001
# ╟─3b010003-3000-4000-8000-000000000001
# ╟─3b010004-3000-4000-8000-000000000001
# ╟─3c010001-3000-4000-8000-000000000001
# ╟─3c010002-3000-4000-8000-000000000001
# ╟─3c010003-3000-4000-8000-000000000001
# ╟─c0b889f8-f3c7-403d-a546-ef10309e4b64
# ╟─13806cb2-7a9e-4526-a4a2-edda20330d5d
# ╟─33454f82-d62a-4915-9c9a-6f0c77784324
# ╟─09616cf4-d6ce-413e-8353-5207b62f7efc
# ╟─97fb98cc-032a-476b-9970-0d29fdcaa3cf
# ╟─17c20fac-2ce8-4659-b319-05db94a75db1
# ╟─f04fbced-a57b-4637-a2e7-84a993d0efb9
