### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
begin
    import Pkg
    Pkg.activate(@__DIR__)
end

# ╔═╡ c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
using PlutoUI: TableOfContents

# ╔═╡ 5d4d772a-f271-11f1-82b8-4b836ddcba5a
md"""
# Material Decomposition in Computed Tomography: A Review

Open-source companion notebook for the *Medical Physics* review paper on computed tomography (CT) material decomposition.
"""

# ╔═╡ 4b583f40-4dd8-4d39-9d60-cb56a08cc48b
TableOfContents(title = "Outline", depth = 2)

# ╔═╡ 0bdcc5b7-7fba-4998-a480-982a966efa14
begin
    REPO_ROOT = @__DIR__
    RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))
    FIGURES_DIR = mkpath(joinpath(REPO_ROOT, "paper", "figures"))
end

# ╔═╡ d2d3eabc-131a-4dc8-9f88-36a4bd622729
md"""
# 1. Introduction

*Clinical motivation, historical context since Alvarez and Macovski (1976), and positioning relative to prior reviews.*
"""

# ╔═╡ 22ac1095-1b3c-4f68-8b6c-b10ba8bcbbf5
md"""
# 2. Literature Search and Scope

*Reproducible bibliographic search parameters, inclusion and exclusion criteria, corpus storage, and publication trends since 1976.*
"""

# ╔═╡ 0e9e3de3-c467-41ab-b66b-9a8c28880e50
md"""
# 3. Physical Model and Reference Phantoms

*Unified polychromatic CT forward model, hardware overview, and the two reference phantoms (Gammex rod phantom and XCAT 1.0 chest slab).*
"""

# ╔═╡ c0b889f8-f3c7-403d-a546-ef10309e4b64
md"""
# 4. Projection-Domain Material Decomposition

*Pre-reconstruction methods, worked example, and derived spectral outputs (basis images, virtual monoenergetic images, virtual non-contrast).*
"""

# ╔═╡ 13806cb2-7a9e-4526-a4a2-edda20330d5d
md"""
# 5. Image-Domain Material Decomposition

*Classical two-material decomposition and Mendonça multi-material decomposition, compared with projection-domain results.*
"""

# ╔═╡ 33454f82-d62a-4915-9c9a-6f0c77784324
md"""
# 6. Joint Material Decomposition

*One-step methods combining projection-domain physics with image-domain regularization, with a worked example.*
"""

# ╔═╡ 09616cf4-d6ce-413e-8353-5207b62f7efc
md"""
# 7. Learning-Based Material Decomposition

*Neural-network methods across projection, image, and joint domains, with one worked example in each domain.*
"""

# ╔═╡ 97fb98cc-032a-476b-9970-0d29fdcaa3cf
md"""
# 8. Single-Energy Material Decomposition

*Prior-driven material decomposition from single-energy CT scans, including strengths and physical failure cases.*
"""

# ╔═╡ 17c20fac-2ce8-4659-b319-05db94a75db1
md"""
# 9. Comparison, Clinical Translation, and Discussion

*Cross-family comparison across both phantoms, hardware constraints, quality assurance, and open challenges.*
"""

# ╔═╡ f04fbced-a57b-4637-a2e7-84a993d0efb9
md"""
# 10. Conclusion

*Summary of core trade-offs and outlook for quantitative material decomposition.*
"""

# ╔═╡ Cell order:
# ╟─5d4d772a-f271-11f1-82b8-4b836ddcba5a
# ╠═9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
# ╠═c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
# ╠═4b583f40-4dd8-4d39-9d60-cb56a08cc48b
# ╠═0bdcc5b7-7fba-4998-a480-982a966efa14
# ╟─d2d3eabc-131a-4dc8-9f88-36a4bd622729
# ╟─22ac1095-1b3c-4f68-8b6c-b10ba8bcbbf5
# ╟─0e9e3de3-c467-41ab-b66b-9a8c28880e50
# ╟─c0b889f8-f3c7-403d-a546-ef10309e4b64
# ╟─13806cb2-7a9e-4526-a4a2-edda20330d5d
# ╟─33454f82-d62a-4915-9c9a-6f0c77784324
# ╟─09616cf4-d6ce-413e-8353-5207b62f7efc
# ╟─97fb98cc-032a-476b-9970-0d29fdcaa3cf
# ╟─17c20fac-2ce8-4659-b319-05db94a75db1
# ╟─f04fbced-a57b-4637-a2e7-84a993d0efb9
