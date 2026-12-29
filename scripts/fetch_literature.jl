# Literature search for computed tomography (CT) material decomposition (1976-2026), step 1 of 3: find the records.
#
# Six databases are searched with the same terms: PubMed, Europe PMC, arXiv, medRxiv (through Europe PMC), OpenAlex, and Scopus.
# OpenAlex and Scopus also hold conference papers and engineering journals (IEEE, SPIE). Scopus needs a license, so SCOPUS_QUERY is
# entered on its website (advanced document search), and all results are exported as a CSV file with abstracts to SCOPUS_EXPORT. A record is a candidate when its title or abstract has
#   a decomposition term (CORE_TERMS) and a CT term (CT_TERMS), or
#   a wider term (WIDE_TERMS), a CT term, and a spectral term (SPECTRAL_TERMS).
# Words for the products of a decomposition alone, such as "iodine map" or "virtual non-contrast", are not searched.
#
# Duplicates are merged by Digital Object Identifier (DOI), PubMed number, and title, and a preprint is merged with its article.
# Writes:
#   - scratch/literature/candidates.json (with the abstracts, which are not published in this repository)
#   - results/literature_search_meta.json
# Step 2 (scripts/fetch_references.jl) adds the papers in the reference lists of key papers. All records are then read twice, and
# step 3 (scripts/sort_literature.jl) combines the two readings.
#
#     julia --startup-file=no --project=. scripts/fetch_literature.jl

using Dates: UTC, format, now
using Downloads: download
import JSON
using URIs: escapeuri

const REPO_ROOT = dirname(@__DIR__)
const RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))
const PRIVATE_DIR = mkpath(joinpath(REPO_ROOT, "scratch", "literature"))
const CANDIDATES_JSON = joinpath(PRIVATE_DIR, "candidates.json")
const META_JSON = joinpath(RESULTS_DIR, "literature_search_meta.json")

const SCOPUS_EXPORT = joinpath(PRIVATE_DIR, "exports", "scopus_full.csv")

const YEAR_START = 1976
const YEAR_END = 2026

const CORE_TERMS = [
    "material decomposition",
    "materials decomposition",
    "basis material",
    "basis materials",
    "material-selective",
    "energy-selective",
    "dual-energy decomposition",
    "image-domain decomposition",
    "projection-domain decomposition",
    "K-edge imaging",
]
const WIDE_TERMS = [
    "material separation",
    "material differentiation",
    "material discrimination",
    "material quantification",
    "material classification",
    "material identification",
    "material density",
    "material-specific",
    "three-material",
    "multi-material",
    "multimaterial",
    "basis image",
    "basis images",
    "spectral CT reconstruction",
    "K-edge",
]
const CT_TERMS = [
    "computed tomography",
    "computerized tomography",
    "computerised tomography",
    "tomographic",
    "CT",
    "DECT",
    "PCCT",
    "CBCT",
]
const SPECTRAL_TERMS = [
    "dual-energy",
    "single-energy",
    "multi-energy",
    "multienergy",
    "spectral",
    "photon-counting",
    "energy-resolved",
    "polychromatic",
]

# The same condition in the language of each database. `field` writes one term.
either(field, terms) = "(" * join((field(t) for t in terms), " OR ") * ")"
function condition(field)
    core, wide = either(field, CORE_TERMS), either(field, WIDE_TERMS)
    ct, spectral = either(field, CT_TERMS), either(field, SPECTRAL_TERMS)
    return "$(ct) AND ($(core) OR ($(wide) AND $(spectral)))"
end
quoted(t) = "\"$(t)\""

const PUBMED_QUERY = condition(t -> quoted(t) * "[tiab]") *
    " AND English[Language] AND $(YEAR_START):$(YEAR_END)[dp]"
const EUROPEPMC_QUERY = condition(t -> "(TITLE:$(quoted(t)) OR ABSTRACT:$(quoted(t)))") *
    " AND PUB_YEAR:[$(YEAR_START) TO $(YEAR_END)] NOT SRC:PAT NOT SRC:ETH" # patents and theses
const MEDRXIV_QUERY = EUROPEPMC_QUERY * " AND SRC:PPR AND PUBLISHER:\"medRxiv\""
# arXiv has no combined field for title and abstract, so all of its fields are searched and the records are checked afterward.
const ARXIV_QUERY = condition(t -> "all:" * quoted(replace(t, "-" => " ")))
const OPENALEX_FIELD = "title_and_abstract.search"
const OPENALEX_QUERIES = let e(terms) = either(t -> quoted(replace(t, "-" => " ")), terms)
    [
        "$(e(CORE_TERMS)) AND $(e(CT_TERMS))",
        "$(e(WIDE_TERMS)) AND $(e(CT_TERMS)) AND $(e(SPECTRAL_TERMS))",
    ]
end

const SCOPUS_QUERY = let q(terms) = either(quoted, terms)
    "TITLE-ABS($(q(CT_TERMS)) AND ($(q(CORE_TERMS)) OR ($(q(WIDE_TERMS)) AND $(q(SPECTRAL_TERMS)))))" *
        " AND PUBYEAR > $(YEAR_START - 1) AND LANGUAGE(english)"
end

function http_get_string(url::AbstractString; retries::Int = 6, timeout_s::Float64 = 60.0)
    last_err = nothing
    for attempt in 1:retries
        try
            buf = IOBuffer()
            download(url, buf; timeout = timeout_s)
            return String(take!(buf))
        catch err
            last_err = err
            @warn "attempt $(attempt) failed" error = first(sprint(showerror, err), 200)
            sleep(2.0^attempt)
        end
    end
    error("HTTP request failed after $(retries) attempts: $(last_err)")
end

function journal_title(r)
    info = get(r, "journalInfo", nothing)
    info === nothing && return ""
    return get(get(info, "journal", Dict{String, Any}()), "title", "")
end

function publication_types(r)
    list = get(r, "pubTypeList", nothing)
    list === nothing && return ""
    kinds = get(list, "pubType", Any[])
    return lowercase(kinds isa AbstractString ? kinds : join(kinds, "; "))
end

function normalize_doi(raw)
    raw === nothing && return ""
    s = lowercase(strip(String(raw)))
    isempty(s) && return ""
    s = replace(s, r"^https?://(dx\.)?doi\.org/" => "")
    s = replace(s, r"^doi:\s*" => "")
    return strip(s)
end

function normalize_title(raw)
    raw === nothing && return ""
    s = lowercase(strip(String(raw)))
    s = replace(s, r"<[^>]+>" => "")
    s = replace(s, r"[^a-z0-9]+" => " ")
    return strip(s)
end

function clean_text(raw)
    raw isa AbstractString || return ""
    s = String(raw)
    s = replace(s, r"<[^>]+>" => "")
    s = replace(s, "&amp;" => "&")
    s = replace(s, "&lt;" => "<")
    s = replace(s, "&gt;" => ">")
    s = replace(s, "&quot;" => "\"")
    s = replace(s, "&#39;" => "'")
    s = replace(s, r"\s+" => " ")
    return strip(s)
end

function normalize_venue(raw::AbstractString)
    v = clean_text(raw)
    isempty(v) && return ""
    lv = lowercase(v)
    lv in ("med phys", "medical physics") && return "Medical Physics"
    lv in
        (
            "phys med biol",
            "physics in medicine and biology",
        ) && return "Physics in Medicine and Biology"
    lv == "arxiv" && return "arXiv"
    lv == "medrxiv" && return "medRxiv"
    startswith(lv, "proceedings of spie") && return "Proceedings of SPIE"
    lv in
        (
            "ieee trans med imaging",
            "ieee transactions on medical imaging",
        ) && return "IEEE Transactions on Medical Imaging"
    lv in ("invest radiol", "investigative radiology") && return "Investigative Radiology"
    lv in ("eur radiol", "european radiology") && return "European Radiology"
    lv in
        (
            "eur j radiol",
            "european journal of radiology",
        ) && return "European Journal of Radiology"
    startswith(lv, "journal of medical imaging") && return "Journal of Medical Imaging"
    lv in
        (
            "j comput assist tomogr",
            "journal of computer assisted tomography",
        ) && return "Journal of Computer Assisted Tomography"
    lv == "radiology" && return "Radiology"
    lv == "scientific reports" && return "Scientific Reports"
    lv in
        (
            "quant imaging med surg",
            "quantitative imaging in medicine and surgery",
        ) && return "Quantitative Imaging in Medicine and Surgery"
    lv == "plos one" && return "PLOS ONE"
    startswith(lv, "diagnostics") && return "Diagnostics"
    startswith(lv, "physica medica") && return "Physica Medica"
    startswith(lv, "radiographics") && return "RadioGraphics"
    startswith(lv, "ajr.") && return "American Journal of Roentgenology"
    startswith(lv, "abdominal radiology") && return "Abdominal Radiology"
    return v
end

function extract_xml_tag(block::AbstractString, tag::AbstractString)
    m = match(Regex("<$(tag)(?:\\s[^>]*)?>(.*?)</$(tag)>", "s"), block)
    return m === nothing ? "" : clean_text(m.captures[1])
end

function parse_pubmed_xml(xml_str::AbstractString)
    records = Dict{String, Any}[]
    for m in eachmatch(r"<PubmedArticle>(.*?)</PubmedArticle>"s, xml_str)
        art = m.captures[1]
        pmid = extract_xml_tag(art, "PMID")
        title = extract_xml_tag(art, "ArticleTitle")
        venue = normalize_venue(extract_xml_tag(art, "Title"))

        year = 0
        pd_match = match(r"<PubDate>(.*?)</PubDate>"s, art)
        if pd_match !== nothing
            y_str = extract_xml_tag(pd_match.captures[1], "Year")
            if isempty(y_str)
                md = extract_xml_tag(pd_match.captures[1], "MedlineDate")
                ym = match(r"(19\d{2}|20\d{2})", md)
                ym !== nothing && (y_str = ym.captures[1])
            end
            !isempty(y_str) && (year = parse(Int, y_str))
        end

        doi_match = match(r"<ArticleId IdType=\"doi\">(.*?)</ArticleId>"s, art)
        doi = doi_match === nothing ? "" : normalize_doi(doi_match.captures[1])

        abs_parts = String[]
        for am in eachmatch(r"<AbstractText[^>]*>(.*?)</AbstractText>"s, art)
            txt = clean_text(am.captures[1])
            !isempty(txt) && push!(abs_parts, txt)
        end
        abstract = join(abs_parts, " ")

        auths = String[]
        for aum in eachmatch(r"<Author[^>]*>(.*?)</Author>"s, art)
            au = aum.captures[1]
            ln = extract_xml_tag(au, "LastName")
            fn = extract_xml_tag(au, "ForeName")
            if !isempty(ln)
                push!(auths, isempty(fn) ? ln : "$(fn) $(ln)")
            end
        end
        authors = length(auths) <= 6 ?
            join(auths, "; ") :
            join(auths[1:6], "; ") * " et al."

        pub_types = [
            lowercase(clean_text(pm.captures[1]))
            for pm in eachmatch(r"<PublicationType[^>]*>(.*?)</PublicationType>"s, art)
        ]
        doc_type = any(
            t -> occursin("retract", t) ||
                occursin("erratum", t) ||
                occursin("published erratum", t),
            pub_types,
        ) ?
            "erratum" :
            "journal-article"

        url_str = !isempty(doi) ?
            "https://doi.org/$(doi)" :
            "https://pubmed.ncbi.nlm.nih.gov/$(pmid)/"

        push!(
            records,
            Dict{String, Any}(
                "year" => year,
                "doi" => doi,
                "pmid" => pmid,
                "arxiv_id" => "",
                "title" => title,
                "authors" => authors,
                "venue" => venue,
                "doc_type" => doc_type,
                "cited_by_count" => -1,
                "source_dbs" => "PubMed",
                "url" => url_str,
                "abstract" => abstract,
            ),
        )
    end
    return records
end

function fetch_pubmed()
    res = JSON.parse(http_get_string(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" *
            "db=pubmed&retmode=json&retmax=10000&term=$(escapeuri(PUBMED_QUERY))",
    ))
    pmids = String[String(id) for id in res["esearchresult"]["idlist"]]
    records = Dict{String, Any}[]
    batch_size = 200
    for start_idx in 1:batch_size:length(pmids)
        stop_idx = min(start_idx + batch_size - 1, length(pmids))
        id_csv = join(pmids[start_idx:stop_idx], ",")
        fetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" *
            "db=pubmed&retmode=xml&id=$(id_csv)"
        xml_str = http_get_string(fetch_url)
        append!(records, parse_pubmed_xml(xml_str))
        sleep(0.35)
    end
    return records
end

function fetch_europepmc()
    records = Dict{String, Any}[]
    cursor = "*"
    seen_cursors = Set{String}()
    while true
        cursor in seen_cursors && break
        push!(seen_cursors, cursor)
        data = JSON.parse(http_get_string(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" *
                "format=json&resultType=core&pageSize=200" *
                "&cursorMark=$(escapeuri(cursor))&query=$(escapeuri(EUROPEPMC_QUERY))",
        ))
        res_list = get(get(data, "resultList", Dict{String, Any}()), "result", Any[])
        isempty(res_list) && break
        for r in res_list
            # Preprints have no language field.
            get(r, "language", "eng") == "eng" || continue
            pmid = clean_text(get(r, "pmid", ""))
            doi = normalize_doi(get(r, "doi", nothing))
            title = clean_text(get(r, "title", ""))
            y_raw = get(r, "pubYear", nothing)
            year = y_raw === nothing ? 0 : something(tryparse(Int, String(y_raw)), 0)
            cites = Int(get(r, "citedByCount", 0))
            abstract = clean_text(get(r, "abstractText", ""))
            venue = normalize_venue(clean_text(journal_title(r)))
            authors = clean_text(get(r, "authorString", ""))
            src = clean_text(get(r, "source", ""))
            pub_type_str = publication_types(r)
            doc_type = src == "PPR" || occursin("preprint", pub_type_str) ?
                "preprint" :
                occursin("erratum", pub_type_str) || occursin("retract", pub_type_str) ?
                    "erratum" :
                    "journal-article"

            url_str = !isempty(doi) ?
                "https://doi.org/$(doi)" :
                !isempty(pmid) ?
                    "https://pubmed.ncbi.nlm.nih.gov/$(pmid)/" :
                    "https://europepmc.org/article/$(src)/$(clean_text(get(r, "id", "")))"

            push!(
                records,
                Dict{String, Any}(
                    "year" => year,
                    "doi" => doi,
                    "pmid" => pmid,
                    "arxiv_id" => "",
                    "title" => title,
                    "authors" => authors,
                    "venue" => venue,
                    "doc_type" => doc_type,
                    "cited_by_count" => cites,
                    "source_dbs" => "EuropePMC",
                    "url" => url_str,
                    "abstract" => abstract,
                ),
            )
        end
        next_cursor = get(data, "nextCursorMark", nothing)
        (next_cursor === nothing || String(next_cursor) == cursor) && break
        cursor = String(next_cursor)
        sleep(0.15)
    end
    return records
end

function fetch_arxiv()
    records = Dict{String, Any}[]
    start_idx = 0
    page_size = 50
    while true
        url = "https://export.arxiv.org/api/query?search_query=$(escapeuri(ARXIV_QUERY))" *
            "&start=$(start_idx)&max_results=$(page_size)&sortBy=submittedDate&sortOrder=ascending"
        xml_str = http_get_string(url; retries = 5, timeout_s = 45.0)
        entries = collect(eachmatch(r"<entry>(.*?)</entry>"s, xml_str))
        isempty(entries) && break
        for m in entries
            entry = m.captures[1]
            id_url = extract_xml_tag(entry, "id")
            arxiv_id = replace(id_url, r"^https?://arxiv\.org/abs/" => "")
            title = extract_xml_tag(entry, "title")
            abstract = extract_xml_tag(entry, "summary")
            published = extract_xml_tag(entry, "published")
            year = length(published) >= 4 ? something(tryparse(Int, published[1:4]), 0) : 0
            doi = normalize_doi(extract_xml_tag(entry, "arxiv:doi"))

            auths = [
                clean_text(am.captures[1])
                for am in eachmatch(r"<author>\s*<name>(.*?)</name>"s, entry)
            ]
            authors = length(auths) <= 6 ?
                join(auths, "; ") :
                join(auths[1:6], "; ") * " et al."

            push!(
                records,
                Dict{String, Any}(
                    "year" => year,
                    "doi" => doi,
                    "pmid" => "",
                    "arxiv_id" => arxiv_id,
                    "title" => title,
                    "authors" => authors,
                    "venue" => "arXiv",
                    "doc_type" => "preprint",
                    "cited_by_count" => 0,
                    "source_dbs" => "arXiv",
                    "url" => id_url,
                    "abstract" => abstract,
                ),
            )
        end
        length(entries) < page_size && break
        start_idx += page_size
        sleep(1.0)
    end
    return records
end

function fetch_medrxiv()
    records = Dict{String, Any}[]
    cursor = "*"
    seen_cursors = Set{String}()
    while true
        cursor in seen_cursors && break
        push!(seen_cursors, cursor)
        data = JSON.parse(http_get_string(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" *
                "format=json&resultType=core&pageSize=200" *
                "&cursorMark=$(escapeuri(cursor))&query=$(escapeuri(MEDRXIV_QUERY))",
        ))
        res_list = get(get(data, "resultList", Dict{String, Any}()), "result", Any[])
        isempty(res_list) && break
        for r in res_list
            doi = normalize_doi(get(r, "doi", nothing))
            title = clean_text(get(r, "title", ""))
            y_raw = get(r, "pubYear", nothing)
            year = y_raw === nothing ? 0 : something(tryparse(Int, String(y_raw)), 0)
            cites = Int(get(r, "citedByCount", 0))
            authors = clean_text(get(r, "authorString", ""))
            abstract = clean_text(get(r, "abstractText", ""))
            published_doi = ""

            if !isempty(doi)
                try
                    detail_url = "https://api.medrxiv.org/details/medrxiv/$(doi)"
                    detail_data = JSON.parse(http_get_string(
                        detail_url;
                        retries = 2,
                        timeout_s = 20.0,
                    ))
                    col = get(detail_data, "collection", Any[])
                    if !isempty(col)
                        latest = col[end]
                        api_abs = clean_text(get(latest, "abstract", ""))
                        !isempty(api_abs) && (abstract = api_abs)
                        pub_raw = clean_text(get(latest, "published", ""))
                        if !isempty(pub_raw) && lowercase(pub_raw) != "na"
                            published_doi = normalize_doi(pub_raw)
                        end
                    end
                    sleep(0.15)
                catch
                    # Fall back to Europe PMC metadata if medRxiv API lookup fails.
                end
            end

            url_str = !isempty(doi) ?
                "https://doi.org/$(doi)" :
                "https://europepmc.org/article/PPR/$(clean_text(get(r, "id", "")))"

            push!(
                records,
                Dict{String, Any}(
                    "year" => year,
                    "doi" => doi,
                    "published_doi" => published_doi,
                    "pmid" => "",
                    "arxiv_id" => "",
                    "title" => title,
                    "authors" => authors,
                    "venue" => "medRxiv",
                    "doc_type" => "preprint",
                    "cited_by_count" => cites,
                    "source_dbs" => "medRxiv",
                    "url" => url_str,
                    "abstract" => abstract,
                ),
            )
        end
        next_cursor = get(data, "nextCursorMark", nothing)
        (next_cursor === nothing || String(next_cursor) == cursor) && break
        cursor = String(next_cursor)
        sleep(0.15)
    end
    return records
end

# OpenAlex stores an abstract as the positions of each word.
function abstract_text(index)
    index === nothing && return ""
    words = [(p, w) for (w, positions) in index for p in positions]
    return clean_text(join(last.(sort!(words)), " "))
end

const OPENALEX_TYPES = Dict(
    "article" => "journal-article",
    "review" => "journal-article",
    "letter" => "journal-article",
    "conference-paper" => "conference-paper",
    "conference-abstract" => "conference-abstract",
    "proceedings-article" => "conference-paper",
    "book-chapter" => "book-chapter",
    "preprint" => "preprint",
)

function openalex_type(w)
    source = something(
        get(something(get(w, "primary_location", nothing), Dict()), "source", nothing),
        Dict(),
    )
    kind = get(OPENALEX_TYPES, String(something(get(w, "type", ""), "")), "other")
    place = something(get(source, "type", nothing), "")
    name = lowercase(something(get(source, "display_name", nothing), ""))
    if kind == "journal-article"
        (
            place == "conference" ||
                occursin(
                    r"proceedings of spie|conference|symposium|proceedings of the ieee eng",
                    name,
                )
        ) && return "conference-paper"
        (
            place == "repository" ||
                occursin(r"arxiv|medrxiv|biorxiv|research square", name)
        ) && return "preprint"
        startswith(
            something(get(w, "type_crossref", nothing), ""),
            "proceedings",
        ) && return "conference-paper"
    end
    return kind
end

const OPENALEX_FIELDS = "id,doi,ids,title,publication_year,type,language,primary_location,authorships,cited_by_count," *
    "is_retracted,abstract_inverted_index"

function openalex_record(w)
    doi = normalize_doi(get(w, "doi", nothing))
    pmid = replace(something(get(w["ids"], "pmid", nothing), ""), r"^.*/" => "")
    place = something(get(w, "primary_location", nothing), Dict())
    source = something(get(place, "source", nothing), Dict())
    names = [String(something(a["author"]["display_name"], "")) for a in w["authorships"]]
    arxiv = match(r"^10\.48550/arxiv\.(.+)$", doi)
    return Dict{String, Any}(
        "year" => something(w["publication_year"], 0),
        "doi" => doi,
        "pmid" => pmid,
        "arxiv_id" => arxiv === nothing ? "" : String(arxiv[1]),
        "title" => clean_text(something(w["title"], "")),
        "authors" =>
            length(names) <= 6 ? join(names, "; ") : join(names[1:6], "; ") * " et al.",
        "venue" => normalize_venue(something(get(source, "display_name", nothing), "")),
        "doc_type" => w["is_retracted"] ? "erratum" : openalex_type(w),
        "cited_by_count" => w["cited_by_count"],
        "source_dbs" => "OpenAlex",
        "url" => isempty(doi) ? w["id"] : "https://doi.org/$(doi)",
        "abstract" => abstract_text(get(w, "abstract_inverted_index", nothing)),
    )
end

function fetch_openalex()
    records, seen = Dict{String, Any}[], Set{String}()
    for query in OPENALEX_QUERIES
        for page in 1:50
            # without a key, page numbers reach the first 10,000 records
            url = "https://api.openalex.org/works?per-page=200&page=$(page)&select=$(OPENALEX_FIELDS)" *
                "&filter=language:en,publication_year:$(YEAR_START)-$(YEAR_END)," *
                "$(OPENALEX_FIELD):$(escapeuri(query))"
            data = JSON.parse(http_get_string(url))
            for w in data["results"]
                w["id"] in seen && continue
                push!(seen, w["id"])
                push!(records, openalex_record(w))
            end
            200 * page >= data["meta"]["count"] && break
            sleep(1.0)
        end
    end
    return records
end

const SCOPUS_TYPES = Dict(
    "Article" => "journal-article",
    "Review" => "journal-article",
    "Letter" => "journal-article",
    "Note" => "journal-article",
    "Short survey" => "journal-article",
    "Data paper" => "journal-article",
    "Conference paper" => "conference-paper",
    "Book chapter" => "book-chapter",
    "Erratum" => "erratum",
    "Retracted" => "erratum",
)

# The rows of a CSV file as dictionaries. A value in quotes can contain commas and line breaks.
function read_csv(path)
    text = replace(chopprefix(read(path, String), "\ufeff"), "\r\n" => "\n")
    rows, row = Vector{String}[], String[]
    for m in eachmatch(r"(?:\"((?:[^\"]++|\"\")*+)\"|([^,\n]*+))(,|\n|\z)", text)
        push!(row, m[1] === nothing ? m[2] : replace(m[1], "\"\"" => "\""))
        m[3] == "," && continue
        length(row) > 1 && push!(rows, row)
        row = String[]
    end
    return [Dict(zip(rows[1], r)) for r in rows[2:end]]
end

# The export gives "Last, First (author number)" for each author, and a translated title in brackets after the English one.
function scopus_record(r)
    doi = normalize_doi(r["DOI"])
    names = map(split(r["Author full names"], ";"; keepempty = false)) do name
        join(
            reverse(strip.(split(replace(name, r"\s*\(\d+\)" => ""), ","; limit = 2))),
            " ",
        )
    end
    abstract = clean_text(r["Abstract"])
    return Dict{String, Any}(
        "year" => something(tryparse(Int, r["Year"]), 0),
        "doi" => doi,
        "pmid" => "",
        "arxiv_id" => "",
        "title" => clean_text(replace(r["Title"], r"; \[.*\]$"s => "")),
        "authors" =>
            length(names) <= 6 ? join(names, "; ") : join(names[1:6], "; ") * " et al.",
        "venue" => normalize_venue(r["Source title"]),
        "doc_type" => get(SCOPUS_TYPES, r["Document Type"], "other"),
        "cited_by_count" => -1, # citation counts of Scopus are not published here
        "source_dbs" => "Scopus",
        "url" =>
            isempty(doi) ?
                "https://www.scopus.com/pages/publications/$(replace(r["EID"], "2-s2.0-" => ""))" :
                "https://doi.org/$(doi)",
        "abstract" => startswith(abstract, "[No abstract") ? "" : abstract,
    )
end

fetch_scopus() = isfile(SCOPUS_EXPORT) ?
    scopus_record.(read_csv(SCOPUS_EXPORT)) :
    error("Export the results of this Scopus search to $(SCOPUS_EXPORT):\n$(SCOPUS_QUERY)")

const DOC_TYPES = ["journal-article", "conference-paper", "preprint"]

function merge_records!(dest::Dict{String, Any}, src::Dict{String, Any})
    dbs = unique(vcat(split(dest["source_dbs"], ";"), split(src["source_dbs"], ";")))
    dest["source_dbs"] = join(sort!(dbs), ";")
    isempty(dest["doi"]) && !isempty(src["doi"]) && (dest["doi"] = src["doi"])
    isempty(dest["pmid"]) && !isempty(src["pmid"]) && (dest["pmid"] = src["pmid"])
    isempty(dest["arxiv_id"]) &&
        !isempty(src["arxiv_id"]) &&
        (dest["arxiv_id"] = src["arxiv_id"])
    isempty(dest["abstract"]) &&
        !isempty(src["abstract"]) &&
        (dest["abstract"] = src["abstract"])
    preprint_venues = ("", "arXiv", "medRxiv", "arXiv (Cornell University)")
    if (dest["venue"] in preprint_venues) && !(src["venue"] in preprint_venues)
        dest["venue"] = src["venue"]
    end
    isempty(dest["authors"]) &&
        !isempty(src["authors"]) &&
        (dest["authors"] = src["authors"])
    if src["cited_by_count"] > dest["cited_by_count"]
        dest["cited_by_count"] = src["cited_by_count"]
    end
    # The most complete form of a work counts: a journal article before a conference paper, and that before a preprint.
    rank(kind) = something(findfirst(==(kind), DOC_TYPES), length(DOC_TYPES) + 1)
    if "erratum" in (dest["doc_type"], src["doc_type"])
        dest["doc_type"] = "erratum"
    elseif rank(src["doc_type"]) < rank(dest["doc_type"])
        dest["doc_type"] = src["doc_type"]
        if src["year"] > 0
            dest["year"] = src["year"]
        end
    end
    return dest
end

function deduplicate_records(records)
    merged = Dict{String, Any}[]
    doi_index = Dict{String, Int}()
    pmid_index = Dict{String, Int}()
    title_index = Dict{String, Int}()

    for rec in records
        d = rec["doi"]
        pd = get(rec, "published_doi", "")
        p = rec["pmid"]
        t = normalize_title(rec["title"])
        isempty(t) && continue

        idx = 0
        if !isempty(d) && haskey(doi_index, d)
            idx = doi_index[d]
        elseif !isempty(pd) && haskey(doi_index, pd)
            idx = doi_index[pd]
        elseif !isempty(p) && haskey(pmid_index, p)
            idx = pmid_index[p]
        elseif haskey(title_index, t)
            idx = title_index[t]
        end

        if idx > 0
            merge_records!(merged[idx], rec)
            !isempty(merged[idx]["doi"]) && (doi_index[merged[idx]["doi"]] = idx)
            !isempty(pd) && (doi_index[pd] = idx)
            !isempty(merged[idx]["pmid"]) && (pmid_index[merged[idx]["pmid"]] = idx)
        else
            push!(merged, copy(rec))
            new_idx = length(merged)
            !isempty(d) && (doi_index[d] = new_idx)
            !isempty(pd) && (doi_index[pd] = new_idx)
            !isempty(p) && (pmid_index[p] = new_idx)
            title_index[t] = new_idx
        end
    end
    return merged
end

# A preprint and its journal article report the same work. They are one record when they share the start of the abstract, or when
# they share the first author and most words of the title.
abstract_start(rec) = first(replace(lowercase(rec["abstract"]), r"[^a-z0-9]" => ""), 180)
first_author(rec) = lowercase(first(split(rec["authors"], r"[;,]")))
title_words(rec) = Set(split(replace(lowercase(rec["title"]), r"[^a-z0-9]+" => " ")))
function same_work(a, b)
    start = abstract_start(a)
    length(start) == 180 && start == abstract_start(b) && return true
    abs(a["year"] - b["year"]) <= 4 || return false
    names = split(first_author(a)), split(first_author(b))
    isempty(intersect(
        filter(n -> length(n) > 2, names[1]),
        filter(n -> length(n) > 2, names[2]),
    )) && return false
    ta, tb = title_words(a), title_words(b)
    return length(intersect(ta, tb)) >= 0.7 * length(union(ta, tb))
end
function merge_preprints(records)
    published = filter(r -> r["doc_type"] != "preprint", records)
    kept = Dict{String, Any}[]
    for preprint in filter(r -> r["doc_type"] == "preprint", records)
        i = findfirst(r -> r["doc_type"] in DOC_TYPES && same_work(preprint, r), published)
        i === nothing ? push!(kept, preprint) : merge_records!(published[i], preprint)
    end
    return vcat(published, kept)
end

# OpenAlex marks some papers as English although their abstract is not.
function in_english(rec)
    text = rec["title"] * " " * rec["abstract"]
    other_letters = count(
        c -> isletter(c) && !(c <= 'ɏ' || 'Ͱ' <= c <= 'Ͽ' || 'Ḁ' <= c <= '⯿'),
        text,
    )
    english = length(collect(eachmatch(r"\b(the|of|and|with|for)\b"i, rec["abstract"])))
    return other_letters <= 15 && (length(rec["abstract"]) < 300 || english >= 4)
end

# Every candidate has the terms of the search in its title or abstract. The databases differ in how they treat hyphens and word
# endings, so all records are checked with the same rule.
plain(text) = " " * replace(lowercase(text), r"[^a-z0-9]+" => " ") * " "
has_term(text, terms) = any(t -> occursin(" " * strip(plain(t)) * " ", text), terms)
function has_search_terms(rec)
    text = plain(rec["title"] * " " * rec["abstract"])
    return has_term(text, CT_TERMS) &&
        (
            has_term(text, CORE_TERMS) ||
                (has_term(text, WIDE_TERMS) && has_term(text, SPECTRAL_TERMS))
        )
end

record_id(r) = isempty(r["doi"]) ?
    isempty(r["pmid"]) ? r["url"] : "pmid:" * r["pmid"] :
    r["doi"]
function fetch_all()
    sources = (
        "pubmed" => fetch_pubmed,
        "europepmc" => fetch_europepmc,
        "arxiv" => fetch_arxiv,
        "medrxiv" => fetch_medrxiv,
        "openalex" => fetch_openalex,
        "scopus" => fetch_scopus,
    )
    tasks = [name => Threads.@spawn(fetch_()) for (name, fetch_) in sources]
    return [name => fetch(task) for (name, task) in tasks]
end

function main(found = fetch_all())
    for (name, records) in found
        println(name, ": ", length(records))
    end
    unique_records = merge_preprints(deduplicate_records(reduce(vcat, last.(found))))
    typed = filter(unique_records) do r
        r["doc_type"] in DOC_TYPES && YEAR_START <= r["year"] <= YEAR_END
    end
    english = filter(in_english, typed)
    candidates = filter(has_search_terms, english)
    sort!(candidates; by = r -> (r["year"], lowercase(r["title"])))
    foreach(r -> r["id"] = record_id(r), candidates)
    write(CANDIDATES_JSON, JSON.json(candidates, 1) * "\n")
    total = sum(length(last(f)) for f in found)
    counts = Dict{String, Int}(
        name * "_raw" => length(records)
        for (name, records) in found
    )
    merge!(
        counts,
        Dict(
            "total_raw" => total,
            "duplicates_removed" => total - length(unique_records),
            "unique_records" => length(unique_records),
            "excluded_type" => length(unique_records) - length(typed),
            "excluded_language" => length(typed) - length(english),
            "excluded_terms" => length(english) - length(candidates),
            "candidates" => length(candidates),
        ),
    )
    run_utc = now(UTC)
    meta = Dict{String, Any}(
        "retrieved_utc" => string(run_utc),
        "search_date_utc" => format(run_utc, "yyyy-mm-dd"),
        "search_date_label" => format(run_utc, "U d, yyyy") * " (UTC)",
        "year_start" => YEAR_START,
        "year_end" => YEAR_END,
        "terms" => Dict(
            "core" => CORE_TERMS,
            "wide" => WIDE_TERMS,
            "ct" => CT_TERMS,
            "spectral" => SPECTRAL_TERMS,
        ),
        "queries" => Dict(
            "pubmed" => PUBMED_QUERY,
            "europepmc" => EUROPEPMC_QUERY,
            "arxiv" => ARXIV_QUERY,
            "medrxiv" => MEDRXIV_QUERY,
            "openalex" => OPENALEX_QUERIES,
            "scopus" => SCOPUS_QUERY,
        ),
        "counts" => counts,
    )
    write(META_JSON, JSON.json(meta, 2) * "\n")
    display(sort(collect(counts); by = first))
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main()
