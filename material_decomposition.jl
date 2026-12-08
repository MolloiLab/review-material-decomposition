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
using WasmMakie: Axis, Figure, axislegend, barplot!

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

### Corpus Storage and Orthogonal Categorization

Every screened record is saved in `results/literature_corpus.csv` with its bibliographic fields, normalized venue, citation count, direct URL, full abstract, and editable review columns (`review_status`, `method_family`, and `notes`) that persist across future script refreshes.
Full query strings and audit counts are stored in `results/literature_search_meta.json` (retrieved `$(LITERATURE.meta["retrieved_utc"][1:10])`).

To avoid conflating scanner hardware with reconstruction algorithms, the corpus is indexed along three separate axes:

1. **Acquisition Modality (mutually exclusive):** Each article is assigned to dual-energy CT (DECT), photon-counting CT (PCCT), single-energy CT (SECT), **Multi-Modality / Comparative** (articles naming two or more modalities, such as PCCT compared with DECT or SECT trained against DECT), or **General Spectral CT** (articles that do not specify scanner hardware in the title or abstract).
2. **Algorithm Domain and Paradigm (non-exclusive):** Title and abstract keyword tags for projection-domain, image-domain or multi-material decomposition (MMD), joint (one-step), and learning-based methods. Tags overlap because a single paper can combine neural networks with projection, image, or joint models, and clinical evaluation abstracts frequently omit algorithm domain.
3. **Enabling Physics and Spectral Tasks (non-exclusive):** Cross-cutting technical themes tracked across all domains, including derived spectral outputs (virtual monoenergetic imaging, virtual non-contrast, effective atomic number, electron density, and proton stopping-power ratio), calibration and artifact correction, noise reduction and regularization, and K-edge or multi-contrast imaging.
"""

# ╔═╡ 23f40677-ade5-41f7-8fe1-73419a259638
let
    years = collect(1976:2026)
    n_years = length(years)

    # Panel A: mutually exclusive modality counts per year.
    c_dect = zeros(Float64, n_years)
    c_pcct = zeros(Float64, n_years)
    c_multi = zeros(Float64, n_years)
    c_other = zeros(Float64, n_years)

    venue_tally = Dict{String, Int}()
    for r in LITERATURE.rows
        idx = r.year - 1976 + 1
        if 1 <= idx <= n_years
            if r.modality == "DECT"
                c_dect[idx] += 1.0
            elseif r.modality == "PCCT"
                c_pcct[idx] += 1.0
            elseif r.modality == "Multi-Modality"
                c_multi[idx] += 1.0
            else
                c_other[idx] += 1.0
            end
        end
        if !isempty(r.venue)
            venue_tally[r.venue] = get(venue_tally, r.venue, 0) + 1
        end
    end

    # Panel B: top 8 publication venues (ascending for bottom-to-top horizontal bars).
    top_venues = sort(
        collect(venue_tally);
        by = last,
        rev = true,
    )[1:min(8, length(venue_tally))]
    reverse!(top_venues)
    venue_short(v) = v == "Physics in Medicine and Biology" ?
        "Phys. Med. Biol." :
        v == "IEEE Transactions on Medical Imaging" ?
            "IEEE Trans. Med. Imaging" :
            v == "European Journal of Radiology" ?
                "Eur. J. Radiol." :
                v == "Investigative Radiology" ?
                    "Invest. Radiol." :
                    v == "European Radiology" ?
                        "Eur. Radiol." :
                        v == "Proceedings of SPIE" ? "Proc. SPIE" : v
    venue_labels = [venue_short(v) for (v, _) in top_venues]
    venue_counts = Float64[c for (_, c) in top_venues]
    venue_colors = [v == "Medical Physics" ? "#2a78d6" : "#6b7a8c" for (v, _) in top_venues]

    # Panel C: 4 pure algorithm domain / paradigm tags (non-exclusive).
    alg = LITERATURE.meta["algorithm_tag_counts"]
    alg_labels = [
        "Joint / One-Step",
        "Projection-Domain",
        "Learning-Based",
        "Image-Domain / MMD",
    ]
    alg_counts = Float64[alg["joint"], alg["projection"], alg["learning"], alg["image"]]

    # Panel D: 4 cross-cutting enabling physics and spectral output tags (non-exclusive).
    thm = LITERATURE.meta["enabling_theme_counts"]
    thm_labels = [
        "K-Edge / Multi-Contrast",
        "Noise Reduction / Reg.",
        "Calibration / Artifacts",
        "Derived Spectral Outputs",
    ]
    thm_counts = Float64[
        thm["k_edge"],
        thm["denoising_reg"],
        thm["calibration_artifacts"],
        thm["derived_outputs"],
    ]

    mod_counts = LITERATURE.meta["modality_counts"]
    n_other_mod = mod_counts["SECT"] + mod_counts["Unspecified"]

    fig = Figure(size = (1040, 740))

    # Panel A: Publications per year stacked by mutually exclusive modality.
    ax1 = Axis(
        fig[1, 1];
        title = "A. Annual Publications by Acquisition Modality",
        xlabel = "Publication Year",
        ylabel = "Number of Articles",
    )
    xs_s = vcat(Float64.(years), Float64.(years), Float64.(years), Float64.(years))
    ys_s = vcat(c_dect, c_pcct, c_multi, c_other)
    gs_s = vcat(fill(1, n_years), fill(2, n_years), fill(3, n_years), fill(4, n_years))
    mod_palette = ("#2a78d6", "#d95f02", "#1b9e77", "#9aa4b2")
    barplot!(
        ax1,
        xs_s,
        ys_s;
        stack = gs_s,
        color = [mod_palette[g] for g in gs_s],
        width = 0.84,
    )
    barplot!(
        ax1,
        [1976.0],
        [0.0];
        color = mod_palette[1],
        label = "DECT ($(mod_counts["DECT"]))",
    )
    barplot!(
        ax1,
        [1976.0],
        [0.0];
        color = mod_palette[2],
        label = "PCCT ($(mod_counts["PCCT"]))",
    )
    barplot!(
        ax1,
        [1976.0],
        [0.0];
        color = mod_palette[3],
        label = "Multi-Modality ($(mod_counts["Multi-Modality"]))",
    )
    barplot!(
        ax1,
        [1976.0],
        [0.0];
        color = mod_palette[4],
        label = "SECT / Unspecified ($(n_other_mod))",
    )
    axislegend(ax1; position = :lt)

    # Panel B: Top publication venues.
    ax2 = Axis(
        fig[1, 2];
        title = "B. Top Publication Venues",
        xlabel = "Number of Articles",
        yticks = (collect(1.0:length(venue_labels)), venue_labels),
    )
    barplot!(
        ax2,
        collect(1.0:length(venue_labels)),
        venue_counts;
        direction = :x,
        color = venue_colors,
        width = 0.68,
    )

    # Panel C: Pure algorithm domains and paradigms.
    ax3 = Axis(
        fig[2, 1];
        title = "C. Algorithm Domains and Paradigms (Non-Exclusive)",
        xlabel = "Number of Articles",
        yticks = (collect(1.0:4.0), alg_labels),
    )
    barplot!(
        ax3,
        collect(1.0:4.0),
        alg_counts;
        direction = :x,
        color = "#2a78d6",
        width = 0.58,
    )

    # Panel D: Cross-cutting physics and spectral output themes.
    ax4 = Axis(
        fig[2, 2];
        title = "D. Enabling Physics and Spectral Outputs (Non-Exclusive)",
        xlabel = "Number of Articles",
        yticks = (collect(1.0:4.0), thm_labels),
    )
    barplot!(
        ax4,
        collect(1.0:4.0),
        thm_counts;
        direction = :x,
        color = "#5b6b7c",
        width = 0.58,
    )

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
