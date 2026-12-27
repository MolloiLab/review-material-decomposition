# Export material_decomposition.jl for the website: one HTML fragment per section and one file per animation.
#
# Run from repo root:
#   julia --project=snapshot-build snapshot-build/build_notebook.jl [out_dir]
#
# Snapshot.jl runs the notebook and renders its cells to HTML. The result is about 100 MB in one page, nearly all of it recorded
# animations, so it is divided here. A section page holds the text, and docs/assets/figures.js loads each animation when
# the reader gets close to it.

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
push!(LOAD_PATH, REPO_ROOT)

using Snapshot

const NB_PATH = joinpath(REPO_ROOT, "material_decomposition.jl")
const OUT_DIR = length(ARGS) >= 1 ?
    abspath(ARGS[1]) :
    joinpath(REPO_ROOT, "docs", "notebook")

# The address of each section page, in the order of the level-1 headings of the notebook.
const SLUGS = [
    "introduction",
    "literature",
    "model",
    "projection-domain",
    "image-domain",
    "one-step",
    "learning",
    "single-energy",
    "comparison",
    "conclusion",
    "code",
]

# The whole notebook as one HTML fragment.
function export_fragment()
    dir = mktempdir()
    Snapshot.export_notebook(NB_PATH;
        output_dir = dir,
        islands = false, # no sliders, so nothing is compiled
        theme_picker = false,
        fragment = true,
        fragment_dependencies = :host,
        assets_base = "__PI_ASSETS_BASE__",
    )
    return read(joinpath(dir, "material_decomposition.fragment.html"), String)
end

# Moves the animation of a cell into its own file and leaves a box of the same shape in its place.
function split_figure(cell::AbstractString, dir::AbstractString)
    open_tag = "<div class=\"looping-figure\" style=\"position:relative\">"
    a = findfirst(open_tag, cell)
    a === nothing && return cell
    b = findlast("</div>\n</pluto-output>", cell)
    size_ = match(r"canvas2d_setup_hidpi\(top, (\d+), (\d+)\)", cell)
    id = match(r"id=\"out-([\w-]+)\"", cell)
    (b === nothing || size_ === nothing || id === nothing) &&
        error(
            "an animation of the export has a new layout, so snapshot-build/build_notebook.jl has to be adapted",
        )
    write(
        joinpath(dir, id[1] * ".html"),
        SubString(cell, last(a) + 1, prevind(cell, first(b))),
    )
    box = "<div class=\"looping-figure lazy-figure\" style=\"position:relative;aspect-ratio:$(size_[1])/$(size_[2])\" " *
        "data-src=\"__PI_ASSETS_BASE__/figures/$(id[1]).html\"><p class=\"lazy-note\">Loading the animation</p>"
    return cell[1:prevind(cell, first(a))] * box * cell[first(b):end]
end

function write_sections(html::AbstractString)
    rm(OUT_DIR; force = true, recursive = true)
    figures = mkpath(joinpath(OUT_DIR, "figures"))
    cell_tag = "<div class=\"pl-cell\">"
    starts = [first(r) for r in findall(cell_tag, html)]
    stop = findlast("</div>\n</div>\n</div>", html)
    stop === nothing && error("the end of the cells was not found")
    head = html[1:prevind(html, starts[1])]
    # The last cell ends before the two closing tags of the cell list and of the page layout.
    last_end = first(stop) + ncodeunits("</div>\n")
    tail = html[last_end:end]
    ends = [starts[2:end]; last_end]
    sections = Vector{Vector{String}}()
    titles = String[]
    for (a, b) in zip(starts, ends)
        cell = html[a:prevind(html, b)]
        heads = [m[1] for m in eachmatch(r"<h1[^>]*>(.*?)</h1>"s, cell)]
        # The first cell has the title of the notebook and the title of Section 1.
        if !isempty(heads)
            push!(sections, String[])
            push!(titles, replace(last(heads), "&#58;" => ":"))
        end
        push!(last(sections), split_figure(cell, figures))
    end
    length(sections) == length(SLUGS) ||
        error(
            "the notebook has $(length(sections)) level-1 headings, but $(length(SLUGS)) addresses are listed",
        )
    for (slug, cells) in zip(SLUGS, sections)
        write(joinpath(OUT_DIR, slug * ".fragment.html"), head * join(cells) * tail)
    end
    write(
        joinpath(OUT_DIR, "sections.tsv"),
        join(("$s\t$t\n" for (s, t) in zip(SLUGS, titles))),
    )
    println(
        "$(length(SLUGS)) sections and $(length(readdir(figures))) animations in $(OUT_DIR)",
    )
    return nothing
end

write_sections(export_fragment())
