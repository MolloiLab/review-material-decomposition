# The chapters of the notebook, the page of one chapter, and the page of the whole notebook.

const EXPORT_DIR = normpath(joinpath(@__DIR__, "..", "..", "notebook"))

# The short name of each chapter for the list on the left, and what the chapter shows for the home page.
const NAMES = Dict(
    "introduction" => (
        "Introduction",
        "Why one CT image is not enough, and where each family of methods solves for the materials.",
    ),
    "literature" => ("Literature", "How the papers were found, and what they study."),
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
    "one-step" => ("One Step", "Go from all photon counts directly to all maps."),
    "learning" => ("Learning", "A small network learns the step from examples."),
    "single-energy" => (
        "Single Energy",
        "One reading per ray, with added information in place of the second reading.",
    ),
    "comparison" => ("Comparison", "The same patient with five methods and six scans."),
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

# The list of chapters on the left. In the view "chapters", chapter `current` is open and the other names lead to other pages.
# In the view "notebook", every name leads to a place on the same page.
function ChapterList(view, current)
    here = view == "notebook"
    item(k, c) = Li(
        :class => k == current ? "chapter open" : "chapter",
        Symbol("data-page") => site_link(c.slug * "/"),
        A(
            :href => here || k == current ? "#" * c.id : site_link(c.slug * "/"),
            :class => "chapter-name",
            (k == current && !here ? (Symbol("aria-current") => "page",) : ())...,
            Span(:class => "chapter-number", c.number),
            c.name,
        ),
        (
            (here || k == current) && !isempty(c.parts) ?
                (Ol([Li(A(:href => "#" * p.id, p.title)) for p in c.parts]...),) :
                ()
        )...,
    )
    return Nav(
        :class => "chapters",
        :id => "chapters",
        Symbol("data-view") => view,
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
            ChapterList("chapters", k),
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

function NotebookPage()
    return Page(
        Div(
            :class => "reader",
            ChapterList("notebook", 1),
            MainEl(notebook_html("notebook"), SiteFooter()),
        ),
        "notebook",
    )
end
