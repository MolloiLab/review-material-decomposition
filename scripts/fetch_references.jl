# Literature search for computed tomography (CT) material decomposition (1976-2026), step 2 of 3: follow the references.
#
# A search with terms misses papers that use other words. This step reads the reference lists of the key papers of the review and of
# three earlier reviews through OpenAlex. A reference is added when it is an English paper on CT with a spectral or material term
# in its title or abstract and the search of step 1 did not find it. The share of the relevant references that the search did find
# is the recall reported in Section 2. Methods that the review cites and that are still missing are added at the end.
#
# Run step 1 first. Writes:
#   - scratch/literature/references.json (with the abstracts, which are not published in this repository)
#   - results/literature_references.json (the reference lists used, and the records of step 1 that they cite)
#
#     julia --startup-file=no --project=. scripts/fetch_references.jl

include("fetch_literature.jl")

const KEY_PAPERS = [
    "Roessl 2007" => "10.1088/0031-9155/52/15/020",
    "Mendonca 2014" => "10.1109/tmi.2013.2281719",
    "Niu 2014" => "10.1118/1.4866386",
    "Long 2014" => "10.1109/tmi.2014.2320284",
    "Mechlem 2018" => "10.1109/tmi.2017.2726687",
    "Mory 2018" => "10.1088/1361-6560/aaeaf2",
    "Zhang 2019" => "10.1002/mp.13489",
    "Zimmerman 2020" => "10.1002/mp.13946",
    "Fang 2021" => "10.1088/1361-6560/ac0afd",
    "Xue 2021" => "10.1109/tmi.2021.3051416",
    "Jacobsen 2020 (review)" => "10.1002/mp.14241",
    "McCollough 2020 (review)" => "10.1002/mp.14157",
    "Bousse 2024 (review)" => "10.1109/trpms.2023.3314131",
]
# Methods that this review explains or cites and that neither the search nor the reference lists contain.
const KNOWN_PAPERS = ["10.1016/j.compmedimag.2020.101821", "10.1088/1361-6560/ad00fb"]
const ON_CT = r"tomograph|\bct\b|dect|x-?ray|radiograph"i
const ON_TOPIC = r"dual|spectral|energy|energies|material|photon.count|k.?edge|decompos|mono(chrom|energ)|non.?contrast|calci|iodine"i

function fetch_references()
    cited_in = Dict{String, Vector{String}}()
    for (name, doi) in KEY_PAPERS
        paper = JSON.parse(http_get_string(
            "https://api.openalex.org/works/doi:$(doi)?select=title,referenced_works",
        ))
        println(
            name,
            ": ",
            first(paper["title"], 60),
            " (",
            length(paper["referenced_works"]),
            " references)",
        )
        foreach(
            w -> push!(get!(cited_in, basename(w), String[]), name),
            paper["referenced_works"],
        )
        sleep(0.5)
    end
    records = Dict{String, Any}[]
    for ids in Iterators.partition(sort!(collect(keys(cited_in))), 50)
        url = "https://api.openalex.org/works?per-page=50&select=$(OPENALEX_FIELDS)&filter=openalex_id:$(join(ids, "|"))"
        for w in JSON.parse(http_get_string(url))["results"]
            r = openalex_record(w)
            r["language"] = something(get(w, "language", nothing), "en")
            r["cited_in"] = join(cited_in[basename(w["id"])], "; ")
            push!(records, r)
        end
        sleep(0.5)
    end
    return records
end

function add_references()
    candidates = JSON.parsefile(CANDIDATES_JSON)
    by_doi = Dict(c["doi"] => c["id"] for c in candidates if !isempty(c["doi"]))
    by_title = Dict(normalize_title(c["title"]) => c["id"] for c in candidates)
    found, new, other = Dict{String, String}(), Dict{String, Any}[], 0
    for r in fetch_references()
        id = get(by_doi, r["doi"], get(by_title, normalize_title(r["title"]), ""))
        text = r["title"] * " " * r["abstract"]
        if !isempty(id)
            found[id] = r["cited_in"]
        elseif r["language"] == "en" &&
                in_english(r) &&
                r["doc_type"] in DOC_TYPES &&
                YEAR_START <= r["year"] <= YEAR_END &&
                occursin(ON_CT, text) &&
                occursin(ON_TOPIC, text)
            r["id"], r["source_dbs"] = record_id(r), "Reference lists"
            push!(new, r)
        else
            other += 1
        end
    end
    known = filter(d -> !haskey(by_doi, d) && !any(r -> r["doi"] == d, new), KNOWN_PAPERS)
    for doi in known
        url = "https://api.openalex.org/works/doi:$(doi)?select=$(OPENALEX_FIELDS)"
        r = openalex_record(JSON.parse(http_get_string(url)))
        r["id"], r["source_dbs"], r["cited_in"] = record_id(r), "This review", ""
        push!(new, r)
    end
    sort!(new; by = r -> (r["year"], lowercase(r["title"])))
    write(joinpath(PRIVATE_DIR, "references.json"), JSON.json(new, 1) * "\n")
    summary = Dict(
        "key_papers" => [Dict("name" => n, "doi" => d) for (n, d) in KEY_PAPERS],
        "references" => length(found) + length(new) + other,
        "found_by_search" => length(found),
        "added" => length(new) - length(known),
        "known_papers" => length(known),
        "other_topic" => other,
        "cited_candidates" => sort!(
            [Dict("id" => k, "cited_in" => v) for (k, v) in found];
            by = d -> d["id"],
        ),
    )
    write(joinpath(RESULTS_DIR, "literature_references.json"), JSON.json(summary, 2) * "\n")
    println(
        "found by the search: ",
        length(found),
        ", added: ",
        length(new),
        ", other topic: ",
        other,
    )
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && add_references()
