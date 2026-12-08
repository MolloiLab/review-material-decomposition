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

*Clinical motivation, historical context since Alvarez and Macovski (1976), and positioning relative to prior reviews.*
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
                method_family = f[col["method_family"]],
                is_projection = f[col["is_projection"]] == "true",
                is_image = f[col["is_image"]] == "true",
                is_joint = f[col["is_joint"]] == "true",
                is_learning = f[col["is_learning"]] == "true",
                is_single_energy = f[col["is_single_energy"]] == "true",
                is_pcct = f[col["is_pcct"]] == "true",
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

To survey computed tomography (CT) material decomposition transparently and reproducibly, we follow the reporting framework of the Preferred Reporting Items for Systematic Reviews and Meta-Analyses extension for Scoping Reviews (PRISMA-ScR).
All bibliographic queries, deduplication rules, and screening filters are defined in code in `scripts/fetch_literature.jl`, which queries three open, key-free databases covering medical physics, diagnostic radiology, biomedical engineering, and recent machine-learning research from **$(LITERATURE.meta["year_start"])** (Alvarez and Macovski) through **$(LITERATURE.meta["year_end"])**.

### Search Parameters and Inclusion Criteria

| Parameter | Specification |
| :--- | :--- |
| **Databases Queried** | PubMed (NCBI E-utilities), Europe PMC (EMBL-EBI REST API), and arXiv |
| **Date Range** | January 1976 through December 2026 |
| **Topic Terms (Title or Abstract)** | `"material decomposition"`, `"basis material decomposition"`, `"multi-material decomposition"`, `"multimaterial decomposition"`, `"energy-selective reconstruction(s)"`, `"material-selective"`, `"dual-energy decomposition"` |
| **Modality Terms (Title or Abstract)** | `"computed tomography"`, `"computerized/computerised tomography"`, `"CT"`, `"DECT"`, `"PCCT"`, `"CBCT"`, `"dual-energy"`, `"spectral CT"`, `"photon-counting"` |
| **Included Record Types** | English-language peer-reviewed journal articles and arXiv preprints (tracked separately by `doc_type`) |
| **Excluded Records** | Duplicates (matched by Digital Object Identifier [DOI], PubMed ID, or normalized title), errata and retractions, and non-CT records (such as thermal or chemical decomposition, X-ray diffraction, dual-energy X-ray absorptiometry, mammography, and planar radiography) |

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

### Corpus Storage for Ongoing Manual Review

Every screened record is stored in `results/literature_corpus.csv` with its publication year, DOI, PubMed ID, arXiv ID, title, authors, normalized venue, document type, citation count, source databases, direct URL, full abstract, and preliminary title/abstract keyword flags.
Three dedicated columns (`review_status`, `method_family`, and `notes`) are preserved automatically when `scripts/fetch_literature.jl` is re-run, allowing full manual screening and curation over time without overwriting prior notes.
The full query strings and exact screening counts are archived in `results/literature_search_meta.json` (last retrieved `$(LITERATURE.meta["retrieved_utc"][1:10])`).

### Publication Growth and Method Themes

The figure below summarizes the screened corpus (`n = $(LITERATURE.meta["counts"]["final_corpus"])`).
On the left, annual publications from 1976 through 2026 show sparse foundational work in the first three decades, steady expansion following clinical dual-energy CT (DECT) systems in 2006–2008, and rapid acceleration after 2017 driven by photon-counting CT (PCCT) and deep learning.
On the right, preliminary title and abstract keyword counts show how the corpus distributes across the methodological themes examined in Sections 4 through 8 (categories overlap because a single paper can combine, for example, photon-counting detectors with neural networks in the projection domain).
"""

# ╔═╡ 23f40677-ade5-41f7-8fe1-73419a259638
let
    years = collect(1976:2026)
    n_years = length(years)
    journal_counts = zeros(Float64, n_years)
    preprint_counts = zeros(Float64, n_years)

    for r in LITERATURE.rows
        idx = r.year - 1976 + 1
        if 1 <= idx <= n_years
            if r.doc_type == "journal-article"
                journal_counts[idx] += 1.0
            else
                preprint_counts[idx] += 1.0
            end
        end
    end

    tags = LITERATURE.meta["keyword_tag_counts"]
    theme_labels = [
        "Single-Energy",
        "Joint / One-Step",
        "Projection-Domain",
        "Learning-Based",
        "Image-Domain / MMD",
        "Photon-Counting / K-Edge",
    ]
    theme_counts = Float64[
        tags["single_energy"],
        tags["joint"],
        tags["projection"],
        tags["learning"],
        tags["image"],
        tags["pcct"],
    ]

    fig = Figure(size = (980, 390))

    ax1 = Axis(
        fig[1, 1];
        title = "A. CT Material Decomposition Publications per Year",
        xlabel = "Publication Year",
        ylabel = "Number of Articles",
    )
    xs_stack = vcat(Float64.(years), Float64.(years))
    ys_stack = vcat(journal_counts, preprint_counts)
    grp_stack = vcat(fill(1, n_years), fill(2, n_years))
    barplot!(
        ax1,
        xs_stack,
        ys_stack;
        stack = grp_stack,
        color = [g == 1 ? "#2a78d6" : "#9aa4b2" for g in grp_stack],
        width = 0.82,
    )
    # Minimal legend proxies using zero-height bars at year 1976.
    barplot!(
        ax1,
        [1976.0],
        [0.0];
        color = "#2a78d6",
        label = "Journal Articles ($(LITERATURE.meta["counts"]["journal_articles"]))",
    )
    barplot!(
        ax1,
        [1976.0],
        [0.0];
        color = "#9aa4b2",
        label = "Preprints ($(LITERATURE.meta["counts"]["preprints"]))",
    )
    axislegend(ax1; position = :lt)

    ax2 = Axis(
        fig[1, 2];
        title = "B. Corpus Breakdown by Method Theme (Keyword Tags)",
        xlabel = "Number of Articles",
        yticks = (collect(1.0:6.0), theme_labels),
    )
    barplot!(
        ax2,
        collect(1.0:6.0),
        theme_counts;
        direction = :x,
        color = ["#5b6b7c", "#5b6b7c", "#5b6b7c", "#2a78d6", "#5b6b7c", "#2a78d6"],
        width = 0.65,
    )

    fig
end

# ╔═╡ 0e9e3de3-c467-41ab-b66b-9a8c28880e50
md"""
# 3. Physical Model and Reference Phantoms

*Unified polychromatic CT forward model, hardware overview, and the two reference phantoms (Gammex rod phantom and XCAT 1.0 chest slab).*
"""

# ╔═╡ c0b889f8-f3c7-403d-a546-ef10309e4b64
md"""
# 4. Projection-Domain Material Decomposition

*Pre-reconstruction methods, worked example, and derived spectral outputs (basis images, virtual monoenergetic images, virtual non-contrast).*
"""

# ╔═╡ 13806cb2-7a9e-4526-a4a2-edda20330d5d
md"""
# 5. Image-Domain Material Decomposition

*Classical two-material decomposition and Mendonça multi-material decomposition, compared with projection-domain results.*
"""

# ╔═╡ 33454f82-d62a-4915-9c9a-6f0c77784324
md"""
# 6. Joint Material Decomposition

*One-step methods combining projection-domain physics with image-domain regularization, with a worked example.*
"""

# ╔═╡ 09616cf4-d6ce-413e-8353-5207b62f7efc
md"""
# 7. Learning-Based Material Decomposition

*Neural-network methods across projection, image, and joint domains, with one worked example in each domain.*
"""

# ╔═╡ 97fb98cc-032a-476b-9970-0d29fdcaa3cf
md"""
# 8. Single-Energy Material Decomposition

*Prior-driven material decomposition from single-energy CT scans, including strengths and physical failure cases.*
"""

# ╔═╡ 17c20fac-2ce8-4659-b319-05db94a75db1
md"""
# 9. Comparison, Clinical Translation, and Discussion

*Cross-family comparison across both phantoms, hardware constraints, quality assurance, and open challenges.*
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
