# The home page.

function index()
    return Page(
        MainEl(
            :class => "home",
            H1("Material Decomposition in Computed Tomography"),
            P(
                :class => "lead",
                "An animated companion to a review paper in preparation. It follows one patient from the X-ray tube to the material maps, one step at a time, with first-year calculus.",
            ),
            P(
                :class => "actions",
                A(:href => site_link("introduction/"), :class => "button", "Start Reading"),
                A(
                    :href => site_link("notebook/"),
                    :class => "button button-plain",
                    "Full Notebook",
                ),
            ),
            Ol(
                :class => "contents",
                [
                    Li(A(
                        :href => site_link(c.slug * "/"),
                        Span(:class => "contents-title", c.title),
                        Span(:class => "contents-text", c.text),
                    ))
                    for c in CHAPTERS
                ]...,
            ),
            SiteFooter(),
        ),
        "home",
    )
end
