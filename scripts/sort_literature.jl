# Literature search for computed tomography (CT) material decomposition (1976-2026), step 3 of 3: combine the readings.
#
# Two independent readers sorted every record from its title and abstract with the rules in results/literature_rules.md. The labels of
# both readers and the final label are in results/literature_labels.csv. A third reader decided the records on which they differ. The third
# reader also sorted 100 records on which they agree, without their labels (results/literature_check.csv). This step measures how often the readers agree, joins
# the final labels with the records of steps 1 and 2, and counts the records at every stage. Writes:
#   - results/literature_corpus.csv (one row for each record that was read, with its labels, without the abstract)
#   - results/literature_sorting.json (agreement of the readers and counts)
#
#     julia --startup-file=no --project=. scripts/sort_literature.jl

import JSON
using Statistics: mean

const RESULTS_DIR = joinpath(dirname(@__DIR__), "results")
const PRIVATE_DIR = joinpath(dirname(@__DIR__), "scratch", "literature")

const FIELDS = ["kind", "reason", "domain", "learning", "input", "tested_on", "materials"]
const WORDS = Dict(
    "kind" => Dict(
        'M' => "method",
        'E' => "evaluation",
        'U' => "use",
        'R' => "review",
        'X' => "excluded",
    ),
    "domain" => Dict('P' => "projection", 'I' => "image", 'O' => "one step"),
    "learning" => Dict('1' => "yes", '0' => "no"),
    "input" => Dict(
        'S' => "single energy",
        'D' => "dual energy",
        'B' => "three or more energies",
    ),
    "tested_on" => Dict(
        'S' => "simulation",
        'P' => "phantom",
        'A' => "animal or specimen",
        'H' => "patients",
    ),
    "materials" => Dict(
        'i' => "iodine",
        'c' => "calcium or bone",
        'w' => "water or soft tissue",
        'f' => "fat",
        'g' => "gadolinium",
        'a' => "gold",
        'u' => "uric acid",
        'o' => "other",
    ),
)
const REASONS = Dict(
    "ct" => "not CT",
    "md" => "no material decomposition",
    "med" => "not medical",
    "other" => "too little text",
)

in_words(field, codes) = field == "reason" ?
    get(REASONS, codes, "") :
    join((WORDS[field][c] for c in codes if haskey(WORDS[field], c)), "; ")

# Methods that this review read in full and whose abstract is missing, wrong, or unclear in the databases. The label follows from the full
# text and has the fields of FIELDS.
const FULL_TEXT = Dict(
    "10.1109/42.896783" => "M - O 0 D S cw",
    "10.1118/1.3097632" => "M - I 0 D P ?",
    "10.1016/j.compmedimag.2020.101821" => "M - O 0 D PS ?",
    "10.1088/1361-6560/ad00fb" => "M - O 1 D HP ?",
)

# Agreement beyond chance (Cohen's kappa).
function kappa(a, b)
    observed = mean(a .== b)
    chance = sum(mean(a .== k) * mean(b .== k) for k in union(a, b))
    return (observed - chance) / (1 - chance)
end

function read_labels(path)
    rows = map(eachline(path)) do line
        id, a, b, final = rsplit(line, ","; limit = 4)
        (; id = String(strip(id, '"')), a = String.(split(a)), b = String.(split(
            b,
        )), final = String.(split(final)))
    end
    return rows[2:end]
end

function agreement(labels)
    result = Dict{String, Any}()
    add(name, rows, f) = result[name] = Dict(
        "records" => length(rows),
        "agree" => mean(f(r.a) == f(r.b) for r in rows),
        "kappa" => kappa([f(r.a) for r in rows], [f(r.b) for r in rows]),
    )
    in_both(r, kinds) = r.a[1] in kinds && r.b[1] in kinds
    letters(j) = label -> join(sort(collect(label[j])))
    add("included", labels, label -> label[1] != "X")
    add("kind", labels, label -> label[1])
    technical = filter(r -> in_both(r, ("M", "E")), labels)
    foreach(j -> add(FIELDS[j], technical, letters(j)), 3:6)
    add("materials", filter(r -> in_both(r, ("M", "E", "U")), labels), letters(7))
    return result
end

# The rows of a small CSV file as dictionaries.
function csv_rows(path)
    split_row(line) = [
        replace(String(m[1] === nothing ? m[2] : m[1]), "\"\"" => "\"")
        for m in eachmatch(r"(?:^|(?<=,))(?:\"((?:[^\"]|\"\")*)\"|([^,]*))(?=,|$)", line)
    ]
    lines = readlines(path)
    header = split_row(lines[1])
    return [Dict(zip(header, split_row(line))) for line in lines[2:end]]
end

# Test 1 with human decisions: studies that people selected for published systematic reviews. Did each reader include the studies about a
# result of material decomposition, and exclude the studies on other topics? How many are among the included papers?
function compare_with_human_studies(path)
    rows = csv_rows(path)
    wanted, others = (
        filter(r -> r["has_decomposition"] == answer, rows)
        for answer in ("yes", "no")
    )
    included(r, reader) = !startswith(r[reader], "X")
    return Dict(
        "reviews" => length(unique(r["review"] for r in rows)),
        "wanted" => length(wanted),
        "wanted_included" => [
            count(r -> included(r, reader), wanted)
            for reader in ("reader_a", "reader_b")
        ],
        "others" => length(others),
        "others_excluded" => [
            count(r -> !included(r, reader), others)
            for reader in ("reader_a", "reader_b")
        ],
        "wanted_in_map" => count(r -> r["in_map"] == "yes", wanted),
    )
end

# Test 2 with human decisions: the experts of a published review describe methods in sections for the projection domain, the image domain, and one step. How
# often is the domain in this review the same? Methods with two expert families or without a stated domain in this review are left out.
function compare_with_human_families(path, label)
    rows = csv_rows(path)
    found = filter(r -> haskey(label, r["id"]), rows)
    code = Dict("projection" => "P", "image" => "I", "one step" => "O")
    compared = filter(
        r -> haskey(code, r["families"]) &&
            label[r["id"]][1] in ("M", "E") &&
            label[r["id"]][3] != "?",
        found,
    )
    same = count(r -> label[r["id"]][3] == code[r["families"]], compared)
    return Dict(
        "cited" => length(rows),
        "in_map" => length(found),
        "compared" => length(compared),
        "same" => same,
    )
end

# The main percentages of Section 2, computed from the labels of one reader alone or from the final labels.
function main_shares(labels, year)
    methods = [(l, year[id]) for (id, l) in labels if l[1] == "M"]
    share(test, rows) = 100 * count(test, rows) / length(rows)
    recent = filter(m -> m[2] >= 2021, methods)
    raw = filter(m -> m[1][4] == "0" && m[1][3] in ("P", "O"), methods)
    image = filter(m -> m[1][4] == "0" && m[1][3] == "I", methods)
    return Dict(
        "learning" => share(m -> m[1][4] == "1", methods),
        "learning_recent" => share(m -> m[1][4] == "1", recent),
        "simulation" => share(m -> 'S' in m[1][6], methods),
        "phantom" => share(m -> 'P' in m[1][6], methods),
        "patients" => share(m -> 'H' in m[1][6], methods),
        "patients_image" => share(m -> 'H' in m[1][6], image),
        "patients_raw" => share(m -> 'H' in m[1][6], raw),
    )
end

csv(value) = "\"" * replace(string(value), "\"" => "\"\"", r"\s+" => " ") * "\""

function sort_literature()
    labels = read_labels(joinpath(RESULTS_DIR, "literature_labels.csv"))
    label = Dict(r.id => r.final for r in labels)
    foreach(((id, text),) -> label[id] = String.(split(text)), pairs(FULL_TEXT))
    candidates = JSON.parsefile(joinpath(PRIVATE_DIR, "candidates.json"))
    references = JSON.parsefile(joinpath(PRIVATE_DIR, "references.json"))
    records = vcat(candidates, references)
    missing_labels = filter(r -> !haskey(label, r["id"]), records)
    isempty(missing_labels) ||
        error(
            "$(length(missing_labels)) records have no label, for example $(missing_labels[1]["id"])",
        )

    columns = [
        "id",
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
    ]
    open(joinpath(RESULTS_DIR, "literature_corpus.csv"), "w") do io
        println(io, join([columns; FIELDS], ","))
        for r in sort(records; by = r -> (r["year"], lowercase(r["title"])))
            words = (in_words(f, c) for (f, c) in zip(FIELDS, label[r["id"]]))
            println(
                io,
                join(
                    Iterators.flatten((
                        (csv(r[c]) for c in columns),
                        (csv(w) for w in words)
                    )),
                    ",",
                ),
            )
        end
    end

    function kinds(rows)
        counts = Dict{String, Int}("read" => length(rows))
        for (code, name) in WORDS["kind"]
            counts[name] = count(r -> label[r["id"]][1] == string(code), rows)
        end
        for (code, name) in REASONS
            counts[name] = count(r -> label[r["id"]][2] == code, rows)
        end
        return counts
    end
    # Recall: of the relevant papers in the reference lists, how many did the search with terms find?
    lists = JSON.parsefile(joinpath(RESULTS_DIR, "literature_references.json"))
    cited = lists["cited_candidates"]
    listed = filter(r -> r["source_dbs"] == "Reference lists", references)
    is_kind(kinds) = id -> label[id][1] in kinds
    recall(kinds) = Dict(
        "found" => count(is_kind(kinds), (c["id"] for c in cited)),
        "relevant" =>
            count(is_kind(kinds), (c["id"] for c in cited)) +
                count(is_kind(kinds), (r["id"] for r in listed)),
    )
    # The blind check of records on which both readers agree.
    check = map(
        line -> String.(rsplit(line, ","; limit = 2)),
        readlines(joinpath(RESULTS_DIR, "literature_check.csv"))[2:end],
    )
    compared = [(split(b), label[String(strip(id, '"'))]) for (id, b) in check]
    year = Dict(r["id"] => r["year"] for r in records)
    final_shares = main_shares(label, year)
    reader_shares = [
        main_shares(Dict(r.id => getfield(r, reader) for r in labels), year)
        for reader in (:a, :b)
    ]
    summary = Dict(
        "human_studies" => compare_with_human_studies(joinpath(
            RESULTS_DIR,
            "literature_human_studies.csv",
        )),
        "human_families" => compare_with_human_families(
            joinpath(RESULTS_DIR, "literature_human_families.csv"),
            label,
        ),
        "shares" => Dict(
            "final" => final_shares,
            "reader_a" => reader_shares[1],
            "reader_b" => reader_shares[2],
        ),
        "largest_change" => maximum(
            abs(shares[k] - final_shares[k])
            for shares in reader_shares
            for k in keys(final_shares)
        ),
        "key_papers" => length(lists["key_papers"]),
        "listed_papers" => length(listed),
        "known_papers" => lists["known_papers"],
        "from_full_text" => length(FULL_TEXT),
        "check" => Dict(
            "records" => length(compared),
            "same_inclusion" => count(
                ((a, b),) -> (a[1] == "X") == (b[1] == "X"),
                compared,
            ),
            "same_kind" => count(((a, b),) -> a[1] == b[1], compared),
        ),
        "recall" => Dict(
            "methods" => recall(("M",)),
            "methods_and_evaluations" => recall(("M", "E")),
            "all_included" => recall(("M", "E", "U", "R")),
        ),
        "agreement" => agreement(labels),
        "changed_or_decided" => count(r -> r.a != r.b, labels),
        "search" => kinds(candidates),
        "reference_lists" => kinds(references),
    )
    write(joinpath(RESULTS_DIR, "literature_sorting.json"), JSON.json(summary, 2) * "\n")
    display(summary["search"])
    display(summary["reference_lists"])
    return nothing
end

sort_literature()
