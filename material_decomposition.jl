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
FIG_STYLE = (
    primary = "#2a78d6",
    muted = "#bcc4ce",
    text = "#1f2933",
    subtitle = "#4b5563",
    spine = "#1f2937",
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

*Polychromatic CT forward model, determined ($M \le K$, including K-edge) versus underdetermined ($M > K$) regimes, compact hardware-constraint summary, universal derived spectral outputs (basis maps, VMI, VNC, $Z_{\mathrm{eff}}$, $\rho_e$) with basis noise anti-correlation, and the two reference phantoms (Gammex rod phantom and XCAT 1.0 chest slab).*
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
# ╠═8875e317-f725-44ce-ad84-d060d6c5fe20
# ╠═c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
# ╠═ce2de7b7-733c-44d1-a421-0f4625a4fe7f
# ╠═4b583f40-4dd8-4d39-9d60-cb56a08cc48b
# ╟─0c289ea0-892e-4fce-b7d1-955e83a721d3
# ╠═0bdcc5b7-7fba-4998-a480-982a966efa14
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c01
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c02
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c03
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c04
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
