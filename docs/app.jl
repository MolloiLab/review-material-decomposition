#!/usr/bin/env julia
# The website of the notebook, built with Therapy.jl.
#
# Run from repo root:
#   julia --project=docs docs/app.jl dev      # local preview
#   julia --project=docs docs/app.jl build    # static site in docs/dist/
#
# The pages embed the notebook export in docs/notebook/, made by snapshot-build/build_notebook.jl.

using Therapy

cd(@__DIR__)

const IS_BUILD = !isempty(ARGS) && ARGS[1] == "build"

# GitHub Pages serves the site below the name of the repository. The preview is at the root.
ENV["SITE_BASE"] = get(ENV, "SITE_BASE", IS_BUILD ? "/review-material-decomposition" : "")

const KATEX = "https://cdn.jsdelivr.net/npm/katex@0.11.1/dist"

app = App(;
    routes_dir = "src/routes",
    components_dir = "src/components",
    title = "Basis Material Decomposition Methods in Computed Tomography",
    output_dir = "dist",
    base_path = ENV["SITE_BASE"],
    tailwind = false,
    dark_mode = false,
    view_transitions = false,
    google_fonts = false,
    head_extra = """
    <meta name="description" content="Basis material decomposition methods in computed tomography: an animated tutorial review and systematic map by MolloiLab, with first-year calculus.">
    <link rel="stylesheet" href="$(KATEX)/katex.min.css" crossorigin="anonymous">
    <script defer src="$(KATEX)/katex.min.js" crossorigin="anonymous"></script>
    <link rel="stylesheet" href="$(ENV["SITE_BASE"])/assets/shared.css">
    <link rel="stylesheet" href="$(ENV["SITE_BASE"])/assets/site.css">
    <script defer src="$(ENV["SITE_BASE"])/assets/site.js"></script>
    """,
)

Therapy.load_app!(app)

# One page for each chapter, and Pluto's own page of the whole notebook.
let host = isdefined(Main, :TherapyApp) ? Main.TherapyApp : Main
    for (k, chapter) in enumerate(host.CHAPTERS)
        push!(
            app.routes,
            "/$(chapter.slug)/" => () -> Base.invokelatest(host.ChapterPage, k),
        )
    end
    load(path) = endswith(path, ".html") ?
        Base.invokelatest(host.with_header, read(path, String)) :
        read(path)
    Therapy.staticfiles(
        app,
        joinpath(@__DIR__, "notebook", "pluto"),
        "notebook";
        loadfile = load,
    )
end

Therapy.staticfiles(app, joinpath(@__DIR__, "assets"), "assets")
Therapy.staticfiles(app, joinpath(@__DIR__, "notebook", "figures"), "figures")

Therapy.run(app)
