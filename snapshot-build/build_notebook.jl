# Export material_decomposition.jl for the website: one HTML fragment per chapter, one of the whole notebook, and one file
# per animation.
#
# Run from repo root:
#   julia --project=snapshot-build snapshot-build/build_notebook.jl [out_dir]
#
# Snapshot.jl runs the notebook and renders its cells to HTML. The result is about 100 MB in one page, nearly all of it recorded
# animations, so it is divided here. A page holds the text, and docs/assets/site.js loads each animation when
# the reader gets close to it.

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
push!(LOAD_PATH, REPO_ROOT)

using Snapshot

const NB_PATH = joinpath(REPO_ROOT, "material_decomposition.jl")
const OUT_DIR = length(ARGS) >= 1 ?
    abspath(ARGS[1]) :
    joinpath(REPO_ROOT, "docs", "notebook")

# The address of each chapter, in the order of the level-1 headings of the notebook.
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

# The website has its own list of chapters, so the table of contents of the notebook is left out.
function without_contents(head::AbstractString)
    a = findfirst("<nav class=\"plutoui-toc", head)
    b = a === nothing ? nothing : findnext("</script>", head, last(a))
    (b === nothing || !occursin("<div class=\"snap-toc-layout\">", head)) &&
        error(
            "the table of contents of the export has a new layout, so snapshot-build/build_notebook.jl has to be adapted",
        )
    kept = head[1:prevind(head, first(a))] * head[nextind(head, last(b)):end]
    return replace(
        kept,
        "<div class=\"snap-toc-layout\">" => "<div>",
        " data-has-toc=\"1\"" => "",
    )
end

headings(html, level) = [
    (m[1], m[2])
    for m in eachmatch(Regex("<h$level id=\"([^\"]*)\">(.*?)</h$level>", "s"), html)
]

is_code(cell) = occursin("<pre class=\"pl-code\">", cell)

function write_pages(html::AbstractString)
    rm(OUT_DIR; force = true, recursive = true)
    figures = mkpath(joinpath(OUT_DIR, "figures"))
    starts = [first(r) for r in findall("<div class=\"pl-cell\">", html)]
    stop = findlast("</div>\n</div>\n</div>", html)
    stop === nothing && error("the end of the cells was not found")
    head = without_contents(html[1:prevind(html, starts[1])])
    # The last cell ends before the two closing tags of the cell list and of the page layout.
    last_end = first(stop) + ncodeunits("</div>\n")
    tail = html[last_end:end]
    cells = [
        split_figure(html[a:prevind(html, b)], figures)
        for (a, b) in zip(starts, [starts[2:end]; last_end])
    ]
    page(name, parts) = write(
        joinpath(OUT_DIR, name * ".fragment.html"),
        head * join(parts) * tail,
    )
    page("notebook", cells)

    # A chapter starts at each level-1 heading. The first cell has the title of the notebook before that of Section 1.
    chapters = Vector{Vector{String}}()
    titles = Tuple{String, String}[]
    for cell in cells
        h1 = headings(cell, 1)
        if !isempty(h1)
            push!(chapters, String[])
            push!(titles, last(h1))
            if length(h1) > 1
                a = first(findfirst("<h1", cell))
                b = first(findlast("<h1", cell))
                cell = cell[1:prevind(cell, a)] * cell[b:end]
            end
        end
        push!(last(chapters), cell)
    end
    length(chapters) == length(SLUGS) ||
        error(
            "the notebook has $(length(chapters)) level-1 headings, but $(length(SLUGS)) addresses are listed",
        )
    # Code between two chapters is shown with the other code in the appendix.
    for k in 1:(length(chapters) - 1)
        append!(last(chapters), filter(is_code, chapters[k]))
        filter!(!is_code, chapters[k])
    end

    # Lines of `chapters.tsv`: address, level, id, and title of a heading. A chapter without level-2 headings lists level 3.
    open(joinpath(OUT_DIR, "chapters.tsv"), "w") do io
        for (slug, parts, (id, title)) in zip(SLUGS, chapters, titles)
            page(slug, parts)
            println(io, join((slug, 1, id, title), '\t'))
            h2 = headings(join(parts), 2)
            for (i, s) in (isempty(h2) ? headings(join(parts), 3) : h2)
                println(io, join((slug, 2, i, s), '\t'))
            end
        end
    end
    println(
        "$(length(SLUGS)) chapters and $(length(readdir(figures))) animations in $(OUT_DIR)",
    )
    return nothing
end

write_pages(export_fragment())
