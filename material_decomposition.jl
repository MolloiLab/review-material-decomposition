### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
begin
    import Pkg
    Pkg.activate(@__DIR__)
end

# ╔═╡ 8875e317-f725-44ce-ad84-d060d6c5fe20
using JSON: parsefile

# ╔═╡ c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
using PlutoUI: TableOfContents

# ╔═╡ ce2de7b7-733c-44d1-a421-0f4625a4fe7f
using WasmMakie:
    Axis,
    Figure,
    Label,
    barplot!,
    colgap!,
    lines!,
    poly!,
    rowgap!,
    text!,
    xlims!,
    ylims!,
    rowsize!,
    Fixed

# ╔═╡ 5d4d772a-f271-11f1-82b8-4b836ddcba5a
md"""
# Material Decomposition in Computed Tomography: A Review

Open-source companion notebook for the *Medical Physics* review paper on computed tomography (CT) material decomposition.
"""

# ╔═╡ 4b583f40-4dd8-4d39-9d60-cb56a08cc48b
TableOfContents(title = "Outline", depth = 2)

# ╔═╡ 0bdcc5b7-7fba-4998-a480-982a966efa14
begin
    REPO_ROOT = @__DIR__
    RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))
    FIGURES_DIR = mkpath(joinpath(REPO_ROOT, "paper", "figures"))
end

# ╔═╡ d2d3eabc-131a-4dc8-9f88-36a4bd622729
md"""
# 1. Introduction

*Clinical motivation, historical arc since Alvarez and Macovski (1976), positioning relative to AAPM Task Group 291 and prior reviews, and guide to the interactive companion.*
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
md"""
# 2. Literature Search and Scope

To map the computed tomography (CT) material decomposition literature transparently and reproducibly, we follow the reporting structure of the Preferred Reporting Items for Systematic Reviews and Meta-Analyses extension for Scoping Reviews (PRISMA-ScR).
All bibliographic queries, deduplication rules, and screening filters are implemented in `scripts/fetch_literature.jl`, which queries three open, key-free databases spanning **$(LITERATURE.meta["year_start"])** (Alvarez and Macovski) through **$(LITERATURE.meta["year_end"])**.

This review adopts an explicit **methods-first scope**.
Approximately **$(round(100 * LITERATURE.meta["enabling_theme_counts"]["clinical_eval"] / LITERATURE.meta["counts"]["final_corpus"]; digits = 1))%** of the screened corpus consists of clinical or vendor evaluation studies that apply established commercial pipelines rather than introduce new estimators.
This section maps the complete bibliometric landscape, Sections 4 through 8 examine the core decomposition families in detail using controlled two-phantom demonstrations, and Section 9 synthesizes clinical translation and quality assurance.

### Search Parameters and Inclusion Criteria

| Parameter | Specification |
| :--- | :--- |
| **Databases Queried** | PubMed (NCBI E-utilities), Europe PMC (EMBL-EBI REST API), and arXiv |
| **Date Range** | January 1976 through December 2026 |
| **Topic Terms (Title or Abstract)** | `"material decomposition"`, `"basis material decomposition"`, `"multi-material decomposition"`, `"multimaterial decomposition"`, `"energy-selective reconstruction(s)"`, `"material-selective"`, `"dual-energy decomposition"` |
| **Modality Terms (Title or Abstract)** | `"computed tomography"`, `"computerized/computerised tomography"`, `"CT"`, `"DECT"`, `"PCCT"`, `"CBCT"`, `"dual-energy"`, `"spectral CT"`, `"photon-counting"` |
| **Included Record Types** | English-language peer-reviewed journal articles and arXiv preprints (tracked separately by `doc_type`) |
| **Excluded Records** | Duplicates (matched by Digital Object Identifier [DOI], PubMed ID, or normalized title), errata and retractions, and non-CT records (thermal or chemical decomposition, X-ray diffraction, dual-energy X-ray absorptiometry, mammography, and planar radiography) |

### Automated Screening Summary

| Screening Stage | Record Count |
| :--- | ---: |
| PubMed raw records retrieved | $(LITERATURE.meta["counts"]["pubmed_raw"]) |
| Europe PMC raw records retrieved | $(LITERATURE.meta["counts"]["europepmc_raw"]) |
| arXiv raw records retrieved | $(LITERATURE.meta["counts"]["arxiv_raw"]) |
| Combined raw records | $(LITERATURE.meta["counts"]["total_raw"]) |
| Duplicates removed across databases | $(LITERATURE.meta["counts"]["duplicates_removed"]) |
| Unique candidate records | $(LITERATURE.meta["counts"]["unique_records"]) |
| Excluded (errata or outside year window) | $(LITERATURE.meta["counts"]["excluded_doc_type_or_year"]) |
| Excluded (non-CT or out of scope) | $(LITERATURE.meta["counts"]["excluded_non_ct_scope"]) |
| **Screened CT Material Decomposition Corpus** | **$(LITERATURE.meta["counts"]["final_corpus"])** ($(LITERATURE.meta["counts"]["journal_articles"]) journal articles, $(LITERATURE.meta["counts"]["preprints"]) preprints) |

### Corpus Storage and Classification Axes

Every screened record is saved in `results/literature_corpus.csv` with its bibliographic fields, normalized venue, citation count, direct URL, full abstract, and editable review columns (`review_status`, `method_family`, and `notes`) that persist across future script refreshes.
Full query strings and audit counts are stored in `results/literature_search_meta.json` (retrieved `$(LITERATURE.meta["retrieved_utc"][1:10])`).

The figure below summarizes all **$(LITERATURE.meta["counts"]["final_corpus"])** screened articles across four panels:

- **Panel A** tracks annual CT material decomposition publications from 1976 through 2026.
- **Panel B** shows the top 10 publication venues together with all remaining venues in gray under `Other` across a broken horizontal axis, preserving scale readability across the leading journals while accounting for all $(LITERATURE.meta["counts"]["final_corpus"]) articles.
- **Panel C** partitions the corpus into mutually exclusive acquisition regimes: dual-energy CT (DECT, $K = 2$), photon-counting CT (PCCT, $K \ge 2$ energy bins, commonly two to four or more thresholds), comparative studies covering two or more regimes, single-energy CT only (SECT, $K = 1$, with $(LITERATURE.meta["enabling_theme_counts"]["single_energy_any"]) total articles including single-energy studies compared with dual-energy CT), and unspecified spectral CT.
- **Panel D** reports title and abstract keyword matches across the five decomposition approaches examined in Sections 4 through 8 (projection-domain, image-domain, joint one-step, learning-based, and single-energy), with articles whose abstracts do not state a specific decomposition domain shown in gray across the same broken horizontal axis. Method tags in Panel D are non-exclusive because a single article can combine, for example, neural networks with projection-domain or joint decomposition.
"""

# ╔═╡ 23f40677-ade5-41f7-8fe1-73419a259638
let
    years = collect(1976:2026)
    n_years = length(years)

    # Panel A: total annual CT material decomposition publications.
    annual_counts = zeros(Float64, n_years)
    venue_tally = Dict{String, Int}()
    n_unspecified_domain = 0

    for r in LITERATURE.rows
        idx = r.year - 1976 + 1
        if 1 <= idx <= n_years
            annual_counts[idx] += 1.0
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

    primary_color = "#2a78d6"
    muted_color = "#bcc4ce"
    text_color = "#1f2933"

    venue_entries = vcat(
        [("Other ($(n_other_titles))", n_other_articles)],
        [(venue_short(v), c) for (v, c) in reverse(top_venues)],
    )
    venue_labels = [lbl for (lbl, _) in venue_entries]
    venue_counts = Float64[c for (_, c) in venue_entries]
    venue_colors = [
        startswith(lbl, "Other") ? muted_color : primary_color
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
        muted_color,
        primary_color,
        primary_color,
        primary_color,
        primary_color,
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
        muted_color,
        primary_color,
        primary_color,
        primary_color,
        primary_color,
        primary_color,
    ]

    subtitle_color = "#4b5563"
    spine_color = "#1f2937"
    title_fs = 28
    subtitle_fs = 20
    label_fs = 23
    tick_fs = 20
    count_fs = 20
    spine_lw = 1.6
    pad_frac = 0.032

    # Align panel titles and subtitles with the leftmost edge of each column's axis labels.
    col1_title_shift = -168.0
    col2_title_shift = -168.0

    fig = Figure(size = (1500, 1020), fontsize = 22, figure_padding = 20)

    # Rows 1-2: tightly paired, left-aligned panel titles and subtitles for A and B.
    Label(
        fig[1, 1],
        "A. Publications per Year";
        fontsize = title_fs,
        font = :bold,
        halign = :left,
        valign = :center,
        padding = col1_title_shift,
        tellwidth = false,
        tellheight = false,
    )
    Label(
        fig[2, 1],
        "Screened Articles, 1976–2026 (n = $(LITERATURE.meta["counts"]["final_corpus"]))";
        fontsize = subtitle_fs,
        color = subtitle_color,
        halign = :left,
        valign = :center,
        padding = col1_title_shift,
        tellwidth = false,
        tellheight = false,
    )
    Label(
        fig[1, 2],
        "B. Publications by Venue";
        fontsize = title_fs,
        font = :bold,
        halign = :left,
        valign = :center,
        padding = col2_title_shift,
        tellwidth = false,
        tellheight = false,
    )
    Label(
        fig[2, 2],
        "Top 10 and $(n_other_titles) Other Venues (n = $(LITERATURE.meta["counts"]["final_corpus"]))";
        fontsize = subtitle_fs,
        color = subtitle_color,
        halign = :left,
        valign = :center,
        padding = col2_title_shift,
        tellwidth = false,
        tellheight = false,
    )

    # Helper to draw crisp custom spines and downward x-ticks with an optional open gap
    # and matching twin S-waves on both the broken bar and the broken bottom axis spine.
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
        pad = (pad_frac / (1.0 - pad_frac)) * (y_top - y_spine)
        y_clip_min = y_spine - pad
        tick_bot = y_spine - 0.72 * pad

        # Left spine drawn at xmin (2x linewidth compensates for clip along t.rx).
        lines!(
            ax,
            [xmin, xmin],
            [y_spine, y_top];
            color = spine_color,
            linewidth = 2.0 * spine_lw,
        )

        # Bottom spine (either unbroken or split with a true open gap at break_x ± dx_gap).
        if isnothing(break_x)
            lines!(
                ax,
                [xmin, xmax],
                [y_spine, y_spine];
                color = spine_color,
                linewidth = spine_lw,
            )
        else
            lines!(
                ax,
                [xmin, break_x - dx_gap],
                [y_spine, y_spine];
                color = spine_color,
                linewidth = spine_lw,
            )
            lines!(
                ax,
                [break_x + dx_gap, xmax],
                [y_spine, y_spine];
                color = spine_color,
                linewidth = spine_lw,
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
            lines!(ax, xs_l, ys_bar; color = spine_color, linewidth = 1.6)
            lines!(ax, xs_r, ys_bar; color = spine_color, linewidth = 1.6)

            # Matching twin S-wave centered symmetrically across the broken bottom spine.
            sp_half = 0.85 * pad
            ys_sp = [y_spine + sp_half * t for t in ts]
            xs_sl = [break_x - dx_gap + 0.85 * amp * sin(pi * t) for t in ts]
            xs_sr = [break_x + dx_gap + 0.85 * amp * sin(pi * t) for t in ts]
            lines!(ax, xs_sl, ys_sp; color = spine_color, linewidth = 1.6)
            lines!(ax, xs_sr, ys_sp; color = spine_color, linewidth = 1.6)
        end

        # Downward x-tick marks directly anchored on y_spine.
        for xt in xtick_pos
            lines!(
                ax,
                [xt, xt],
                [y_spine, tick_bot];
                color = spine_color,
                linewidth = spine_lw,
            )
        end

        xlims!(ax, xmin, xmax)
        ylims!(ax, y_clip_min, y_top)
        return nothing
    end

    # Panel A: Annual CT material decomposition publications since 1976.
    a_xticks = [1980.0, 1990.0, 2000.0, 2010.0, 2020.0]
    a_ytop = ceil(maximum(annual_counts) * 1.08 / 20.0) * 20.0
    ax1 = Axis(
        fig[4, 1];
        xlabel = "Publication Year",
        ylabel = "Number of Articles",
        xlabelsize = label_fs,
        ylabelsize = label_fs,
        xticklabelsize = tick_fs,
        yticklabelsize = tick_fs,
        xticks = a_xticks,
        yticks = collect(0.0:20.0:a_ytop),
        yticksize = 7.0,
        ytickwidth = spine_lw,
        xticksvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
    )
    barplot!(ax1, Float64.(years), annual_counts; color = primary_color, width = 0.82)
    draw_axis_frame!(ax1, 1974.0, 2028.0, 0.0, a_ytop, a_xticks)

    # Panel B: Single-axis Top 10 venues + Other (gray) with broken bottom spine & twin S-wave.
    n_v = length(venue_labels)
    ys_v = collect(1.0:Float64(n_v))
    b_break_x = 146.0
    other_display_x = 170.0 + (Float64(n_other_articles) - 450.0) * (36.0 / 50.0)
    display_counts = copy(venue_counts)
    display_counts[1] = other_display_x
    b_xtick_pos = [0.0, 50.0, 100.0, 170.0, 206.0]

    ax2 = Axis(
        fig[4, 2];
        xlabel = "Number of Articles",
        xlabelsize = label_fs,
        xticklabelsize = tick_fs,
        yticklabelsize = tick_fs,
        yticks = (ys_v, venue_labels),
        xticks = (b_xtick_pos, ["0", "50", "100", "450", "500"]),
        yticksize = 7.0,
        ytickwidth = spine_lw,
        xticksvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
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
            fontsize = count_fs,
            color = text_color,
        )
    end

    # Rows 6-7: tightly paired, left-aligned panel titles and subtitles for C and D.
    Label(
        fig[6, 1],
        "C. Spectral Measurement Regime";
        fontsize = title_fs,
        font = :bold,
        halign = :left,
        valign = :center,
        padding = col1_title_shift,
        tellwidth = false,
        tellheight = false,
    )
    Label(
        fig[7, 1],
        "Mutually Exclusive Regimes (n = $(LITERATURE.meta["counts"]["final_corpus"]))";
        fontsize = subtitle_fs,
        color = subtitle_color,
        halign = :left,
        valign = :center,
        padding = col1_title_shift,
        tellwidth = false,
        tellheight = false,
    )
    Label(
        fig[6, 2],
        "D. Decomposition Approach";
        fontsize = title_fs,
        font = :bold,
        halign = :left,
        valign = :center,
        padding = col2_title_shift,
        tellwidth = false,
        tellheight = false,
    )
    Label(
        fig[7, 2],
        "Non-Exclusive Tags (Sec. 4–8) and Unspecified";
        fontsize = subtitle_fs,
        color = subtitle_color,
        halign = :left,
        valign = :center,
        padding = col2_title_shift,
        tellwidth = false,
        tellheight = false,
    )

    # Panel C: Spectral measurement regimes with exact counts.
    ys_c = collect(1.0:Float64(length(regime_labels)))
    c_xmax = 620.0
    c_xtick_pos = [0.0, 200.0, 400.0, 600.0]
    ax3 = Axis(
        fig[9, 1];
        xlabel = "Number of Articles",
        xlabelsize = label_fs,
        xticklabelsize = tick_fs,
        yticklabelsize = tick_fs,
        yticks = (ys_c, regime_labels),
        xticks = c_xtick_pos,
        yticksize = 7.0,
        ytickwidth = spine_lw,
        xticksvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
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
            fontsize = count_fs,
            color = text_color,
        )
    end

    # Panel D: Decomposition approaches + Unspecified across broken bottom spine & twin S-wave.
    ys_d = collect(1.0:Float64(length(approach_labels)))
    d_break_x = 240.0
    unspec_display_x = 278.0 + (Float64(n_unspecified_domain) - 550.0) * (54.0 / 50.0)
    display_approach = copy(approach_counts)
    display_approach[1] = unspec_display_x
    d_xtick_pos = [0.0, 100.0, 200.0, 278.0, 332.0]

    ax4 = Axis(
        fig[9, 2];
        xlabel = "Number of Articles",
        xlabelsize = label_fs,
        xticklabelsize = tick_fs,
        yticklabelsize = tick_fs,
        yticks = (ys_d, approach_labels),
        xticks = (d_xtick_pos, ["0", "100", "200", "550", "600"]),
        yticksize = 7.0,
        ytickwidth = spine_lw,
        xticksvisible = false,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
        bottomspinevisible = false,
        leftspinevisible = false,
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
            fontsize = count_fs,
            color = text_color,
        )
    end

    rowsize!(fig.layout, 1, Fixed(32))
    rowsize!(fig.layout, 2, Fixed(22))
    rowsize!(fig.layout, 3, Fixed(12))
    rowsize!(fig.layout, 5, Fixed(26))
    rowsize!(fig.layout, 6, Fixed(32))
    rowsize!(fig.layout, 7, Fixed(22))
    rowsize!(fig.layout, 8, Fixed(12))
    rowgap!(fig.layout, 2)
    colgap!(fig.layout, 24)

    fig
end

# ╔═╡ 0e9e3de3-c467-41ab-b66b-9a8c28880e50
md"""
# 3. Physical Model, Derived Outputs, and Reference Phantoms

*Polychromatic CT forward model, determined ($M \le K$, including K-edge) versus underdetermined ($M > K$) regimes, compact hardware-constraint summary, universal derived spectral outputs (basis maps, VMI, VNC, $Z_{\mathrm{eff}}$, $\rho_e$) with basis noise anti-correlation, and the two reference phantoms (Gammex rod phantom and XCAT 1.0 chest slab).*
"""

# ╔═╡ c0b889f8-f3c7-403d-a546-ef10309e4b64
md"""
# 4. Projection-Domain Material Decomposition

*Model-based pre-reconstruction methods (empirical polynomial and lookup-table calibration compared with statistical maximum likelihood), multi-bin photon-counting K-edge extension, and worked example displaying basis images and derived VMI and VNC outputs.*
"""

# ╔═╡ 13806cb2-7a9e-4526-a4a2-edda20330d5d
md"""
# 5. Image-Domain Material Decomposition

*Post-reconstruction classical two-material inversion, Mendonça volume-conserving multi-material decomposition ($M > K$), and analytical anti-correlated noise reduction, compared directly with projection-domain results.*
"""

# ╔═╡ 33454f82-d62a-4915-9c9a-6f0c77784324
md"""
# 6. Joint (One-Step) Material Decomposition

*Direct statistical reconstruction combining polychromatic projection physics with image-domain regularization and unmatched-ray support, with a worked example compared with Sections 4 and 5.*
"""

# ╔═╡ 09616cf4-d6ce-413e-8353-5207b62f7efc
md"""
# 7. Learning-Based Multi-Energy Material Decomposition

*Multi-energy ($K \ge 2$) neural-network methods mirroring Sections 4 through 6 across projection, image, and joint unrolled domains, with one worked example per domain and out-of-distribution checks.*
"""

# ╔═╡ 97fb98cc-032a-476b-9970-0d29fdcaa3cf
md"""
# 8. Single-Energy Material Decomposition

*The zero-spectral-diversity ($K = 1$) limit spanning analytical, Bayesian, and learned prior-driven methods, with a worked example on XCAT anatomy and HU-matched calcium and iodine Gammex rods.*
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
# ╠═9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
# ╠═8875e317-f725-44ce-ad84-d060d6c5fe20
# ╠═c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
# ╠═ce2de7b7-733c-44d1-a421-0f4625a4fe7f
# ╠═4b583f40-4dd8-4d39-9d60-cb56a08cc48b
# ╠═0bdcc5b7-7fba-4998-a480-982a966efa14
# ╟─d2d3eabc-131a-4dc8-9f88-36a4bd622729
# ╟─22ac1095-1b3c-4f68-8b6c-b10ba8bcbbf5
# ╠═d98203cb-6ebc-49e3-8a31-3c2284a6de98
# ╠═da4d5236-74ca-4d01-acb1-5e5e46088da7
# ╟─23f40677-ade5-41f7-8fe1-73419a259638
# ╟─0e9e3de3-c467-41ab-b66b-9a8c28880e50
# ╟─c0b889f8-f3c7-403d-a546-ef10309e4b64
# ╟─13806cb2-7a9e-4526-a4a2-edda20330d5d
# ╟─33454f82-d62a-4915-9c9a-6f0c77784324
# ╟─09616cf4-d6ce-413e-8353-5207b62f7efc
# ╟─97fb98cc-032a-476b-9970-0d29fdcaa3cf
# ╟─17c20fac-2ce8-4659-b319-05db94a75db1
# ╟─f04fbced-a57b-4637-a2e7-84a993d0efb9
