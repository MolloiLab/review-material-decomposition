# The sections of the notebook, and the page of one section.

const NOTEBOOK_DIR = normpath(joinpath(@__DIR__, "..", "..", "notebook"))

# What each section shows, for the list on the home page.
const SUMMARIES = Dict(
    "introduction" =>
        "Why one CT image is not enough, and where each family of methods solves for the materials.",
    "literature" => "How the papers were found, and what they study.",
    "model" =>
        "From the X-ray tube to the photon count, one part of the scanner at a time.",
    "projection-domain" =>
        "Solve for the materials along each ray, then reconstruct the maps.",
    "image-domain" =>
        "Reconstruct the images first, then solve for the materials in each voxel.",
    "one-step" => "Go from all photon counts directly to all maps.",
    "learning" => "A small network learns the step from examples.",
    "single-energy" =>
        "One reading per ray, with added information in place of the second reading.",
    "comparison" => "The same patient with five methods and six scans.",
    "conclusion" => "The whole path in three equations and one table.",
    "code" => "The functions behind the animations.",
)

# The export writes some characters as HTML codes, such as &#40; for a parenthesis.
plain_text(s) = replace(
    replace(s, r"&#(\d+);" => c -> string(Char(parse(Int, c[3:(end - 1)])))),
    "&amp;" => "&",
)

const SECTIONS = [
    let (slug, title) = split(line, '\t')
        (; slug = String(slug), title = plain_text(title))
    end
    for line in eachline(joinpath(NOTEBOOK_DIR, "sections.tsv"))
]

function SectionPage(k::Int)
    s = SECTIONS[k]
    before = k > 1 ? SECTIONS[k - 1] : nothing
    after = k < length(SECTIONS) ? SECTIONS[k + 1] : nothing
    turn(section, class, word) = section === nothing ?
        Span() :
        A(
            :href => site_link(section.slug * "/"),
            :class => class,
            Span(:class => "turn-word", word),
            section.title,
        )
    return Div(
        :class => "section-page",
        SnapshotNotebook(
            joinpath(NOTEBOOK_DIR, s.slug * ".fragment.html");
            assets_base = site_link("notebook"),
        ),
        Nav(
            :class => "turns",
            Symbol("aria-label") => "Sections",
            turn(before, "turn", "Previous"),
            turn(after, "turn turn-next", "Next"),
        ),
    )
end
