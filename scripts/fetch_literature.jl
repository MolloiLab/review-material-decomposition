# Reproducible bibliographic search and extraction for CT material decomposition (1976-2026).
#
# Queries four open, key-free bibliographic APIs using explicit Boolean parameters:
#   1. PubMed (NCBI E-utilities)
#   2. Europe PMC (EMBL-EBI REST API, including citation counts)
#   3. arXiv (Atom API for physics and machine-learning preprints)
#   4. medRxiv (Europe PMC preprint index + medRxiv API for full abstracts)
#
# Deduplicates records by DOI and normalized title, applies transparent document-type
# and CT-modality screening, preserves any manual review annotations already saved in
# results/literature_corpus.csv, and writes:
#   - results/literature_corpus.csv
#   - results/literature_search_meta.json
#
# Run from the repository root:
#     julia --startup-file=no --project=. scripts/fetch_literature.jl

using Dates: UTC, format, now
using Downloads: download
import JSON
using URIs: escapeuri

const REPO_ROOT = dirname(@__DIR__)
const RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))
const CORPUS_CSV = joinpath(RESULTS_DIR, "literature_corpus.csv")
const META_JSON = joinpath(RESULTS_DIR, "literature_search_meta.json")

const YEAR_START = 1976
const YEAR_END = 2026
const POLITE_EMAIL = "djblack@uci.edu"

const PUBMED_QUERY = join(
    [
        "(\"material decomposition\"[Title/Abstract]",
        "OR \"basis material decomposition\"[Title/Abstract]",
        "OR \"multi-material decomposition\"[Title/Abstract]",
        "OR \"multimaterial decomposition\"[Title/Abstract]",
        "OR \"energy-selective reconstruction\"[Title/Abstract]",
        "OR \"energy-selective reconstructions\"[Title/Abstract]",
        "OR \"material-selective\"[Title/Abstract]",
        "OR \"dual-energy decomposition\"[Title/Abstract])",
        "AND (\"computed tomography\"[Title/Abstract]",
        "OR \"computerized tomography\"[Title/Abstract]",
        "OR \"computerised tomography\"[Title/Abstract]",
        "OR \"CT\"[Title/Abstract]",
        "OR \"DECT\"[Title/Abstract]",
        "OR \"PCCT\"[Title/Abstract]",
        "OR \"CBCT\"[Title/Abstract]",
        "OR \"dual-energy\"[Title/Abstract]",
        "OR \"dual energy\"[Title/Abstract]",
        "OR \"spectral CT\"[Title/Abstract]",
        "OR \"photon-counting\"[Title/Abstract]",
        "OR \"photon counting\"[Title/Abstract])",
        "AND English[Language]",
        "AND (\"$(YEAR_START)/01/01\"[PDAT] : \"$(YEAR_END)/12/31\"[PDAT])",
    ],
    " ",
)

const EUROPEPMC_QUERY = join(
    [
        "(TITLE:\"material decomposition\" OR ABSTRACT:\"material decomposition\"",
        "OR TITLE:\"basis material decomposition\" OR ABSTRACT:\"basis material decomposition\"",
        "OR TITLE:\"multi-material decomposition\" OR ABSTRACT:\"multi-material decomposition\"",
        "OR TITLE:\"multimaterial decomposition\" OR ABSTRACT:\"multimaterial decomposition\"",
        "OR TITLE:\"energy-selective reconstruction\" OR ABSTRACT:\"energy-selective reconstruction\"",
        "OR TITLE:\"energy-selective reconstructions\" OR ABSTRACT:\"energy-selective reconstructions\"",
        "OR TITLE:\"material-selective\" OR ABSTRACT:\"material-selective\"",
        "OR TITLE:\"dual-energy decomposition\" OR ABSTRACT:\"dual-energy decomposition\")",
        "AND (TITLE:\"computed tomography\" OR ABSTRACT:\"computed tomography\"",
        "OR TITLE:\"computerized tomography\" OR ABSTRACT:\"computerized tomography\"",
        "OR TITLE:\"computerised tomography\" OR ABSTRACT:\"computerised tomography\"",
        "OR TITLE:\"dual-energy\" OR ABSTRACT:\"dual-energy\"",
        "OR TITLE:\"dual energy\" OR ABSTRACT:\"dual energy\"",
        "OR TITLE:\"spectral CT\" OR ABSTRACT:\"spectral CT\"",
        "OR TITLE:\"photon-counting\" OR ABSTRACT:\"photon-counting\"",
        "OR TITLE:\"photon counting\" OR ABSTRACT:\"photon counting\"",
        "OR TITLE:\"DECT\" OR ABSTRACT:\"DECT\"",
        "OR TITLE:\"PCCT\" OR ABSTRACT:\"PCCT\"",
        "OR TITLE:\"CBCT\" OR ABSTRACT:\"CBCT\")",
        "AND LANG:\"eng\"",
        "AND (PUB_YEAR:[$(YEAR_START) TO $(YEAR_END)])",
    ],
    " ",
)

const ARXIV_QUERY = join(
    [
        "(all:\"material decomposition\"",
        "OR all:\"basis material decomposition\"",
        "OR all:\"multi-material decomposition\"",
        "OR all:\"multimaterial decomposition\"",
        "OR all:\"energy-selective reconstruction\")",
        "AND (all:\"computed tomography\"",
        "OR all:\"dual-energy\"",
        "OR all:\"spectral CT\"",
        "OR all:\"photon-counting\"",
        "OR all:\"DECT\"",
        "OR all:\"PCCT\"",
        "OR all:\"CBCT\")",
    ],
    " ",
)

const MEDRXIV_QUERY = join(
    [
        "(TITLE:\"material decomposition\" OR ABSTRACT:\"material decomposition\"",
        "OR TITLE:\"basis material decomposition\" OR ABSTRACT:\"basis material decomposition\"",
        "OR TITLE:\"multi-material decomposition\" OR ABSTRACT:\"multi-material decomposition\"",
        "OR TITLE:\"multimaterial decomposition\" OR ABSTRACT:\"multimaterial decomposition\"",
        "OR TITLE:\"energy-selective reconstruction\" OR ABSTRACT:\"energy-selective reconstruction\"",
        "OR TITLE:\"energy-selective reconstructions\" OR ABSTRACT:\"energy-selective reconstructions\"",
        "OR TITLE:\"material-selective\" OR ABSTRACT:\"material-selective\"",
        "OR TITLE:\"dual-energy decomposition\" OR ABSTRACT:\"dual-energy decomposition\")",
        "AND (TITLE:\"computed tomography\" OR ABSTRACT:\"computed tomography\"",
        "OR TITLE:\"computerized tomography\" OR ABSTRACT:\"computerized tomography\"",
        "OR TITLE:\"computerised tomography\" OR ABSTRACT:\"computerised tomography\"",
        "OR TITLE:\"dual-energy\" OR ABSTRACT:\"dual-energy\"",
        "OR TITLE:\"dual energy\" OR ABSTRACT:\"dual energy\"",
        "OR TITLE:\"spectral CT\" OR ABSTRACT:\"spectral CT\"",
        "OR TITLE:\"photon-counting\" OR ABSTRACT:\"photon-counting\"",
        "OR TITLE:\"photon counting\" OR ABSTRACT:\"photon counting\"",
        "OR TITLE:\"DECT\" OR ABSTRACT:\"DECT\"",
        "OR TITLE:\"PCCT\" OR ABSTRACT:\"PCCT\"",
        "OR TITLE:\"CBCT\" OR ABSTRACT:\"CBCT\")",
        "AND SRC:PPR AND PUBLISHER:\"medRxiv\"",
        "AND (PUB_YEAR:[$(YEAR_START) TO $(YEAR_END)])",
    ],
    " ",
)

function http_get_string(url::AbstractString; retries::Int = 3, timeout_s::Float64 = 30.0)
    last_err = nothing
    for attempt in 1:retries
        try
            buf = IOBuffer()
            download(url, buf; timeout = timeout_s)
            return String(take!(buf))
        catch err
            last_err = err
            sleep(1.5 * attempt)
        end
    end
    error("HTTP request failed after $(retries) attempts: $(last_err)")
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
    search_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" *
        "db=pubmed&retmode=json&retmax=10000&email=$(POLITE_EMAIL)" *
        "&term=$(escapeuri(PUBMED_QUERY))"
    res = JSON.parse(http_get_string(search_url))
    pmids = String[String(id) for id in res["esearchresult"]["idlist"]]
    records = Dict{String, Any}[]
    batch_size = 200
    for start_idx in 1:batch_size:length(pmids)
        stop_idx = min(start_idx + batch_size - 1, length(pmids))
        id_csv = join(pmids[start_idx:stop_idx], ",")
        fetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" *
            "db=pubmed&retmode=xml&email=$(POLITE_EMAIL)&id=$(id_csv)"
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
        url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" *
            "format=json&resultType=lite&pageSize=1000" *
            "&cursorMark=$(escapeuri(cursor))&query=$(escapeuri(EUROPEPMC_QUERY))"
        data = JSON.parse(http_get_string(url))
        res_list = get(get(data, "resultList", Dict{String, Any}()), "result", Any[])
        isempty(res_list) && break
        for r in res_list
            pmid = clean_text(get(r, "pmid", ""))
            doi = normalize_doi(get(r, "doi", nothing))
            title = clean_text(get(r, "title", ""))
            y_raw = get(r, "pubYear", nothing)
            year = y_raw === nothing ? 0 : something(tryparse(Int, String(y_raw)), 0)
            cites = Int(get(r, "citedByCount", 0))
            abstract = clean_text(get(r, "abstractText", ""))
            venue = normalize_venue(clean_text(get(r, "journalTitle", "")))
            authors = clean_text(get(r, "authorString", ""))
            src = clean_text(get(r, "source", ""))
            pub_type_str = lowercase(clean_text(get(r, "pubType", "")))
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
        url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" *
            "format=json&resultType=lite&pageSize=1000" *
            "&cursorMark=$(escapeuri(cursor))&query=$(escapeuri(MEDRXIV_QUERY))"
        data = JSON.parse(http_get_string(url))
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
    preprint_venues = ("", "arXiv", "medRxiv")
    if (dest["venue"] in preprint_venues) && !(src["venue"] in preprint_venues)
        dest["venue"] = src["venue"]
    end
    isempty(dest["authors"]) &&
        !isempty(src["authors"]) &&
        (dest["authors"] = src["authors"])
    if src["cited_by_count"] > dest["cited_by_count"]
        dest["cited_by_count"] = src["cited_by_count"]
    end
    if dest["doc_type"] != "journal-article" && src["doc_type"] == "journal-article"
        dest["doc_type"] = "journal-article"
        if src["year"] > 0
            dest["year"] = src["year"]
        end
    end
    return dest
end

function deduplicate_records(pm_records, epmc_records, arxiv_records, medrxiv_records)
    merged = Dict{String, Any}[]
    doi_index = Dict{String, Int}()
    pmid_index = Dict{String, Int}()
    title_index = Dict{String, Int}()

    for rec in vcat(pm_records, epmc_records, arxiv_records, medrxiv_records)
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

const ALLOWED_DOC_TYPES = Set(["journal-article", "preprint"])

const CT_MODALITY_RE = r"\b(computed tomography|computerized tomography|computerised tomography|tomographic|tomography|dual-energy ct|dual energy ct|spectral ct|photon-counting ct|photon counting ct|cone-beam ct|cone beam ct|micro-ct|microct|dect|pcct|cbct|sect|x-ray ct|ct imaging|ct scanner|ct reconstruction|sinogram|hounsfield|virtual monoenergetic|virtual monochromatic|virtual non-contrast|virtual noncontrast)\b"i

const MD_TOPIC_RE = r"(material decomposition|basis material|multi-material decomposition|multimaterial decomposition|energy-selective reconstruction|material-selective|dual-energy decomposition)"i

const NON_CT_EXCLUDE_RE = r"\b(thermogravimetric|pyrolysis|electrolyte|lithium-ion|photocataly|x-ray diffraction|x-ray photoelectron spectroscopy|absorptiometry|dxa|dexa|mammography|chest radiography|computed radiography)\b"i

function passes_ct_screen(rec::Dict{String, Any})
    text = lowercase(rec["title"] * " " * rec["abstract"])
    occursin(MD_TOPIC_RE, text) || return false
    occursin(CT_MODALITY_RE, text) || return false
    if occursin(NON_CT_EXCLUDE_RE, text) &&
            !occursin(CT_MODALITY_RE, lowercase(rec["title"]))
        return false
    end
    return true
end

function classify_tags(rec::Dict{String, Any})
    title_lc = lowercase(rec["title"])
    text = lowercase(rec["title"] * " " * rec["abstract"])

    # Mutually exclusive acquisition modality.
    has_dect = occursin(
        r"\b(dual[- ]energy|dect|dual[- ]source|kvp[- ]switching|kv[- ]switching|dual[- ]layer|split[- ]filter|dual[- ]spin|rapid[- ]kv)\b",
        text,
    )
    has_pcct = occursin(
        r"\b(photon[- ]counting|pcct|pcd|cdte|czt|energy[- ]resolving detector|spectral detector)\b",
        text,
    )
    has_sect = occursin(
        r"(single[- ]energy\s+(ct\s+)?(multi[- ]?)?material\s+decomposition|single[- ]spectrum\s+(ct\s+)?(multi[- ]?)?material\s+decomposition|material\s+decomposition\s+(from|using|of|in)\s+single[- ]energy|virtual\s+dual[- ]energy|pseudo[- ]dual[- ]energy|synthetic\s+dual[- ]energy|single[- ]k?vp\s+material\s+decomposition)",
        text,
    ) ||
        occursin(r"\bsingle[- ]energy\b", title_lc)
    n_mod = Int(has_dect) + Int(has_pcct) + Int(has_sect)
    modality = if n_mod >= 2
        "Multi-Modality"
    elseif has_pcct
        "PCCT"
    elseif has_dect
        "DECT"
    elseif has_sect
        "SECT"
    else
        "Unspecified"
    end

    # Pure algorithm domain / paradigm tags (non-exclusive).
    is_proj = occursin(
        r"\b(projection-domain|projection domain|sinogram-domain|sinogram domain|pre-reconstruction|data-domain|data domain|projection-based|projection based)\b",
        text,
    )
    is_img = occursin(
        r"\b(image-domain|image domain|post-reconstruction|image-based|image based|multi-material decomposition|multimaterial decomposition|volume conservation|mass conservation|mendonca|mendonça)\b",
        text,
    )
    is_joint = occursin(
        r"\b(one-step|one step|joint reconstruction|joint decomposition|direct reconstruction|model-based iterative|penalized likelihood|penalized weighted least|mbir|statistical iterative)\b",
        text,
    )
    is_learning = occursin(
        r"\b(deep learning|neural network|convolutional|u-net|unet|transformer|diffusion model|generative adversarial|machine learning|unrolled|physics-informed|data-driven)\b",
        text,
    )

    # Cross-cutting enabling physics and spectral output tags (non-exclusive).
    is_derived = occursin(
        r"\b(virtual monoenergetic|virtual monochromatic|vmi|virtual non[- ]contrast|virtual noncontrast|vnc|virtual non[- ]calcium|vnca|effective atomic number|zeff|electron density|stopping[- ]power|proton therapy|proton range)\b",
        text,
    )
    is_calib = occursin(
        r"\b(beam hardening|scatter|calibration|cupping|metal artifact|ring artifact|cross[- ]talk|crosstalk|misregistration|motion)\b",
        text,
    )
    is_denoise = occursin(
        r"\b(noise reduction|denoising|regularization|total variation|anti[- ]correlated|anticorrelated|bilateral filter|non[- ]local means|hypr|prior)\b",
        text,
    )
    is_kedge = occursin(
        r"\b(k[- ]edge|gadolinium|gold nanoparticle|bismuth|ytterbium|tungsten|holmium|multi[- ]contrast|dual[- ]contrast)\b",
        text,
    )
    is_clinical = occursin(
        r"\b(patients|clinical|diagnostic|lesion|tumor|tumour|stone|calculi|gout|urate|liver|fat|steatosis|bone mineral|myocard|coronary|plaque|atheroscler|hemorrhage|stroke|lung|pulmonary|embolism|oncolog|myeloma|kidney|renal|thyroid)\b",
        text,
    )
    is_review = occursin(r"\b(review|survey|overview|tutorial|task group)\b", title_lc)

    primary = is_review ?
        "review" :
        has_sect ?
            "single_energy" :
            is_learning ?
                "learning" :
                is_joint ?
                    "joint" :
                    is_proj && !is_img ?
                        "projection" :
                        is_img && !is_proj ?
                            "image" :
                            is_proj && is_img ? "proj_and_image" : "general_md"

    return (
        modality = modality,
        method_family = primary,
        is_projection = is_proj,
        is_image = is_img,
        is_joint = is_joint,
        is_learning = is_learning,
        is_single_energy = has_sect,
        is_pcct = has_pcct,
        is_derived_outputs = is_derived,
        is_calibration_artifacts = is_calib,
        is_denoising_reg = is_denoise,
        is_k_edge = is_kedge,
        is_clinical_eval = is_clinical,
        is_review = is_review,
    )
end

function csv_escape(val)
    s = replace(String(val), '\r' => ' ', '\n' => ' ')
    if occursin(',', s) || occursin('"', s)
        return "\"" * replace(s, "\"" => "\"\"") * "\""
    end
    return s
end

function parse_csv_line(line::AbstractString)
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

function load_existing_annotations(path::AbstractString)
    annotations = Dict{String, Tuple{String, String, String}}()
    isfile(path) || return annotations
    lines = readlines(path)
    length(lines) <= 1 && return annotations
    header = parse_csv_line(lines[1])
    col = Dict(name => i for (i, name) in enumerate(header))
    for line in @view(lines[2:end])
        isempty(strip(line)) && continue
        f = parse_csv_line(line)
        length(f) < length(header) && continue
        key = !isempty(f[col["doi"]]) ? f[col["doi"]] : normalize_title(f[col["title"]])
        annotations[key] = (
            f[col["review_status"]],
            f[col["method_family"]],
            f[col["notes"]],
        )
    end
    return annotations
end

function main()
    println("Querying PubMed...")
    pm_records = fetch_pubmed()
    println("  PubMed raw records: $(length(pm_records))")

    println("Querying Europe PMC...")
    epmc_records = fetch_europepmc()
    println("  Europe PMC raw records: $(length(epmc_records))")

    println("Querying arXiv...")
    arxiv_records = fetch_arxiv()
    println("  arXiv raw records: $(length(arxiv_records))")

    println("Querying medRxiv (via Europe PMC + medRxiv API)...")
    medrxiv_records = fetch_medrxiv()
    println("  medRxiv raw records: $(length(medrxiv_records))")

    total_raw = length(pm_records) +
        length(epmc_records) +
        length(arxiv_records) +
        length(medrxiv_records)
    unique_records = deduplicate_records(
        pm_records,
        epmc_records,
        arxiv_records,
        medrxiv_records,
    )
    n_dups = total_raw - length(unique_records)
    println(
        "  Unique after deduplication: $(length(unique_records)) (removed $(n_dups) duplicates)",
    )

    typed_records = Dict{String, Any}[]
    n_excluded_type = 0
    for rec in unique_records
        if rec["doc_type"] in ALLOWED_DOC_TYPES && YEAR_START <= rec["year"] <= YEAR_END
            push!(typed_records, rec)
        else
            n_excluded_type += 1
        end
    end

    screened = Dict{String, Any}[]
    n_excluded_scope = 0
    for rec in typed_records
        if passes_ct_screen(rec)
            push!(screened, rec)
        else
            n_excluded_scope += 1
        end
    end
    println("  Excluded errata/year: $(n_excluded_type)")
    println("  Excluded out-of-scope (non-CT): $(n_excluded_scope)")
    println("  Final screened corpus: $(length(screened))")

    sort!(screened; by = r -> (r["year"], -r["cited_by_count"], lowercase(r["title"])))
    prior = load_existing_annotations(CORPUS_CSV)

    cols = [
        "year",
        "doi",
        "pmid",
        "arxiv_id",
        "title",
        "authors",
        "venue",
        "doc_type",
        "cited_by_count",
        "source_dbs",
        "url",
        "modality",
        "method_family",
        "is_projection",
        "is_image",
        "is_joint",
        "is_learning",
        "is_single_energy",
        "is_pcct",
        "is_derived_outputs",
        "is_calibration_artifacts",
        "is_denoising_reg",
        "is_k_edge",
        "is_clinical_eval",
        "is_review",
        "review_status",
        "notes",
        "abstract",
    ]

    modality_counts = Dict(
        "DECT" => 0,
        "PCCT" => 0,
        "Multi-Modality" => 0,
        "SECT" => 0,
        "Unspecified" => 0,
    )
    algorithm_tag_counts = Dict(
        "projection" => 0,
        "image" => 0,
        "joint" => 0,
        "learning" => 0,
    )
    enabling_theme_counts = Dict(
        "derived_outputs" => 0,
        "calibration_artifacts" => 0,
        "denoising_reg" => 0,
        "k_edge" => 0,
        "clinical_eval" => 0,
        "single_energy_any" => 0,
        "review" => 0,
    )
    n_journal = 0
    n_preprint = 0

    open(CORPUS_CSV, "w") do io
        println(io, join(cols, ","))
        for rec in screened
            tags = classify_tags(rec)
            key = !isempty(rec["doi"]) ? rec["doi"] : normalize_title(rec["title"])
            status = "unreviewed"
            family = tags.method_family
            notes = ""
            if haskey(prior, key)
                old_status, old_family, old_notes = prior[key]
                status = old_status
                old_status != "unreviewed" && (family = old_family)
                notes = old_notes
            end

            modality_counts[tags.modality] += 1
            tags.is_projection && (algorithm_tag_counts["projection"] += 1)
            tags.is_image && (algorithm_tag_counts["image"] += 1)
            tags.is_joint && (algorithm_tag_counts["joint"] += 1)
            tags.is_learning && (algorithm_tag_counts["learning"] += 1)
            tags.is_derived_outputs && (enabling_theme_counts["derived_outputs"] += 1)
            tags.is_calibration_artifacts &&
                (enabling_theme_counts["calibration_artifacts"] += 1)
            tags.is_denoising_reg && (enabling_theme_counts["denoising_reg"] += 1)
            tags.is_k_edge && (enabling_theme_counts["k_edge"] += 1)
            tags.is_clinical_eval && (enabling_theme_counts["clinical_eval"] += 1)
            tags.is_single_energy && (enabling_theme_counts["single_energy_any"] += 1)
            tags.is_review && (enabling_theme_counts["review"] += 1)
            rec["doc_type"] == "journal-article" ? (n_journal += 1) : (n_preprint += 1)

            row = [
                string(rec["year"]),
                rec["doi"],
                rec["pmid"],
                rec["arxiv_id"],
                rec["title"],
                rec["authors"],
                rec["venue"],
                rec["doc_type"],
                string(max(rec["cited_by_count"], 0)),
                rec["source_dbs"],
                rec["url"],
                tags.modality,
                family,
                string(tags.is_projection),
                string(tags.is_image),
                string(tags.is_joint),
                string(tags.is_learning),
                string(tags.is_single_energy),
                string(tags.is_pcct),
                string(tags.is_derived_outputs),
                string(tags.is_calibration_artifacts),
                string(tags.is_denoising_reg),
                string(tags.is_k_edge),
                string(tags.is_clinical_eval),
                string(tags.is_review),
                status,
                notes,
                rec["abstract"],
            ]
            println(io, join((csv_escape(v) for v in row), ","))
        end
    end

    run_utc = now(UTC)
    meta = Dict{String, Any}(
        "retrieved_utc" => string(run_utc),
        "search_date_utc" => format(run_utc, "yyyy-mm-dd"),
        "search_date_label" => format(run_utc, "U d, yyyy") * " (UTC)",
        "year_start" => YEAR_START,
        "year_end" => YEAR_END,
        "pubmed_query" => PUBMED_QUERY,
        "europepmc_query" => EUROPEPMC_QUERY,
        "arxiv_query" => ARXIV_QUERY,
        "medrxiv_query" => MEDRXIV_QUERY,
        "counts" => Dict(
            "pubmed_raw" => length(pm_records),
            "europepmc_raw" => length(epmc_records),
            "arxiv_raw" => length(arxiv_records),
            "medrxiv_raw" => length(medrxiv_records),
            "total_raw" => total_raw,
            "duplicates_removed" => n_dups,
            "unique_records" => length(unique_records),
            "excluded_doc_type_or_year" => n_excluded_type,
            "excluded_non_ct_scope" => n_excluded_scope,
            "final_corpus" => length(screened),
            "journal_articles" => n_journal,
            "preprints" => n_preprint,
        ),
        "modality_counts" => modality_counts,
        "algorithm_tag_counts" => algorithm_tag_counts,
        "enabling_theme_counts" => enabling_theme_counts,
    )
    write(META_JSON, JSON.json(meta, 2) * "\n")
    println("Wrote $(CORPUS_CSV) and $(META_JSON)")
    return nothing
end

main()
