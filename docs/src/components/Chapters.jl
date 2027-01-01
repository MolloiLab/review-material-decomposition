# The chapters of the notebook and the page of one chapter.

const EXPORT_DIR = normpath(joinpath(@__DIR__, "..", "..", "notebook"))

# The short name of each chapter for the list on the left, and what the chapter shows for the home page.
const NAMES = Dict(
    "introduction" => (
        "Introduction",
        "Why one CT image is not enough, what basis materials are, and how the four families of methods differ.",
    ),
    "literature" => (
        "Literature",
        "A scoping review: which methods exist, and how they were tested.",
    ),
    "model" => (
        "Physical Model",
        "From the X-ray tube to the photon count, one part of the scanner at a time.",
    ),
    "projection-domain" => (
        "Projection Domain",
        "Solve for the materials along each ray, then reconstruct the maps.",
    ),
    "image-domain" => (
        "Image Domain",
        "Reconstruct the images first, then solve for the materials in each voxel.",
    ),
    "one-step" => (
        "One Step",
        "Reconstruct and separate at the same time, directly from all photon counts.",
    ),
    "learning" => (
        "Learning",
        "A small network learns a step of the other three families from examples.",
    ),
    "single-energy" => (
        "Single Energy",
        "One reading is less information, so each family needs constraints to find the materials.",
    ),
    "comparison" => (
        "Comparison",
        "The same simulated patients with five methods, one scan condition at a time.",
    ),
    "conclusion" => ("Conclusion", "The whole path in three equations and one table."),
    "code" => ("Code", "The functions behind the animations."),
)

# The export writes some characters as HTML codes, such as &#40; for a parenthesis.
plain_text(s) = replace(
    replace(
        s,
        r"<[^>]*>" => "",
        r"&#(\d+);" => c -> string(Char(parse(Int, c[3:(end - 1)]))),
    ),
    "&lt;" => "<",
    "&gt;" => ">",
    "&quot;" => "\"",
    "&amp;" => "&",
)

const CHAPTERS = let
    rows = [
        plain_text.(split(line, '\t'))
        for line in eachline(joinpath(EXPORT_DIR, "chapters.tsv"))
    ]
    [
        (;
            slug = r[1],
            id = r[3],
            title = r[4],
            name = NAMES[r[1]][1],
            text = NAMES[r[1]][2],
            number = something(match(r"^\d*", r[4])).match,
            parts = [
                (; id = q[3], title = q[4])
                for q in rows
                if q[1] == r[1] && q[2] == "2"
            ],
        )
        for r in rows
        if r[2] == "1"
    ]
end

# The list of chapters on the left. Chapter `current` is open, and the other names lead to other pages.
function ChapterList(current)
    item(k, c) = Li(
        :class => k == current ? "chapter open" : "chapter",
        A(
            :href => k == current ? "#" * c.id : site_link(c.slug * "/"),
            :class => "chapter-name",
            (k == current ? (Symbol("aria-current") => "page",) : ())...,
            Span(:class => "chapter-number", c.number),
            c.name,
        ),
        (
            k == current && !isempty(c.parts) ?
                (Ol([Li(A(:href => "#" * p.id, p.title)) for p in c.parts]...),) :
                ()
        )...,
    )
    return Nav(
        :class => "chapters",
        :id => "chapters",
        Symbol("aria-label") => "Chapters",
        Ol([item(k, c) for (k, c) in enumerate(CHAPTERS)]...),
    )
end

notebook_html(name) = SnapshotNotebook(
    joinpath(EXPORT_DIR, name * ".fragment.html");
    assets_base = site_link(""),
)

function ChapterPage(k::Int)
    c = CHAPTERS[k]
    turn(j, class, word) = checkbounds(Bool, CHAPTERS, j) ?
        A(
            :href => site_link(CHAPTERS[j].slug * "/"),
            :class => "turn $(class)",
            Span(:class => "turn-word", word),
            CHAPTERS[j].title,
        ) :
        Span()
    return Page(
        Div(
            :class => "reader",
            ChapterList(k),
            MainEl(
                notebook_html(c.slug),
                Nav(
                    :class => "turns",
                    Symbol("aria-label") => "Next and previous chapter",
                    turn(k - 1, "turn-back", "Previous"),
                    turn(k + 1, "turn-next", "Next"),
                ),
                SiteFooter(),
            ),
        ),
        "chapters";
        chapters = c.slug * "/",
        notebook = "notebook/#" * c.id,
    )
end
