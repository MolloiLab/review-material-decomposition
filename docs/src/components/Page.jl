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

# `view` is "home", "chapters", or "notebook". The two links lead to the same place of the review in the other view.
function Page(content, view; chapters = "introduction/", notebook = "notebook/")
    tab(name, href) = A(
        :href => site_link(href),
        :class => "tab tab-$(name)",
        (view == name ? (Symbol("aria-current") => "page",) : ())...,
        titlecase(name),
    )
    menu = view == "home" ?
        () :
        (Button(
            :class => "menu-button",
            :type => "button",
            Symbol("aria-expanded") => "false",
            Symbol("aria-controls") => "chapters",
            "Contents",
        ),)
    return Div(
        :class => "site view-$(view)",
        Header(
            :class => "site-header",
            menu...,
            A(
                :href => site_link(""),
                :class => "site-name",
                "Material Decomposition in CT",
            ),
            Nav(
                Symbol("aria-label") => "Site",
                tab("chapters", chapters),
                tab("notebook", notebook),
                A(:href => REPO_URL, :class => "tab", "GitHub"),
            ),
        ),
        content,
    )
end
