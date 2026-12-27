# The home page.

function index()
    return Div(
        :class => "home",
        H1("Material Decomposition in Computed Tomography"),
        P(
            :class => "lead",
            "An animated companion to a review paper in preparation. It follows one patient from the X-ray tube to the material maps, one step at a time, with first-year calculus.",
        ),
        P(
            :class => "actions",
            A(:href => site_link("introduction/"), :class => "button", "Start Reading"),
            A(:href => REPO_URL, :class => "button button-plain", "Code on GitHub"),
        ),
        Ol(
            :class => "contents",
            [
                Li(A(
                    :href => site_link(s.slug * "/"),
                    Span(:class => "contents-title", s.title),
                    Span(:class => "contents-text", SUMMARIES[s.slug]),
                ))
                for s in SECTIONS
            ]...,
        ),
    )
end
