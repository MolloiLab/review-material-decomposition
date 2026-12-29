# The frame around every page.

const REPO_URL = "https://github.com/MolloiLab/review-material-decomposition"

site_link(path) = string(ENV["SITE_BASE"], "/", path)

SiteFooter() = Footer(
    :class => "site-footer",
    P(
        "Every animation and number comes from one open ",
        A(:href => REPO_URL * "/blob/main/material_decomposition.jl", "Pluto notebook"),
        ". MolloiLab, University of California, Irvine.",
    ),
)

# `view` is "home", "chapters", or "notebook". The links to the chapters and to the notebook lead to the same place in both.
function SiteHeader(view; chapters = "introduction/", notebook = "notebook/")
    tab(name, href) = A(
        :href => site_link(href),
        :class => "tab tab-$(name)",
        (view == name ? (Symbol("aria-current") => "page",) : ())...,
        titlecase(name),
    )
    menu = view != "chapters" ?
        () :
        (Button(
            :class => "menu-button",
            :type => "button",
            Symbol("aria-expanded") => "false",
            Symbol("aria-controls") => "chapters",
            "Contents",
        ),)
    return Header(
        :class => "site-header",
        menu...,
        A(
            :href => site_link(""),
            :class => "site-name",
            "Basis Material Decomposition in CT",
        ),
        Nav(
            Symbol("aria-label") => "Site",
            tab("chapters", chapters),
            tab("notebook", notebook),
            A(:href => REPO_URL, :class => "tab", "GitHub"),
        ),
    )
end

Page(content, view; links...) = Div(
    :class => "site view-$(view)",
    SiteHeader(view; links...),
    content,
)

# Pluto's own page of the notebook with the header of the site above it. docs/assets/notebook.js reads the addresses of
# the chapters, so that the link to the chapters opens the one that the reader is at.
function with_header(html::AbstractString)
    asset(name) = site_link("assets/" * name)
    addresses = join((c.id * "\t" * site_link(c.slug * "/") for c in CHAPTERS), "\n")
    return replace(
        html,
        "</head>" =>
            """
        <title>Notebook | Basis Material Decomposition Methods in Computed Tomography</title>
        <link rel="stylesheet" href="$(asset("shared.css"))">
        <link rel="stylesheet" href="$(asset("notebook.css"))">
        <script src="figures.js"></script>
        <script defer src="$(asset("site.js"))"></script>
        <script src="$(asset("notebook.js"))"></script>
        </head>""",
        r"<body[^>]*>" =>
            tag -> tag *
                render_to_string(Div(
                    :id => "site",
                    Symbol("data-chapters") => addresses,
                    SiteHeader("notebook"),
                )),
    )
end
