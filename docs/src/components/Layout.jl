# The frame around every page.

const REPO_URL = "https://github.com/MolloiLab/review-material-decomposition"

site_link(path) = string(ENV["SITE_BASE"], "/", path)

function Layout(content)
    return Div(
        :class => "site",
        Header(
            :class => "site-header",
            A(
                :href => site_link(""),
                :class => "site-name",
                "Material Decomposition in CT",
            ),
            Nav(
                Symbol("aria-label") => "Site",
                A(:href => site_link("introduction/"), "Notebook"),
                A(:href => REPO_URL, "GitHub"),
            ),
        ),
        MainEl(:id => "page-content", content),
        Footer(
            :class => "site-footer",
            P(
                "Every animation and number comes from one open ",
                A(
                    :href => REPO_URL * "/blob/main/material_decomposition.jl",
                    "Pluto notebook",
                ),
                ". MolloiLab, University of California, Irvine.",
            ),
        ),
    )
end
