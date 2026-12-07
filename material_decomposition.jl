### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
begin
    import Pkg
    Pkg.activate(@__DIR__)
end

# ╔═╡ c2447f92-7937-47ef-93d8-899ca167374c
begin
    using PlutoUI: Slider
    using WasmMakie: Axis, Figure, axislegend, lines!
end

# ╔═╡ 5d4d772a-f271-11f1-82b8-4b836ddcba5a
md"""
# Material Decomposition in Computed Tomography

Open-source companion notebook for the *Medical Physics* review paper on computed tomography (CT) material decomposition.
All analyses, interactive demonstrations, tables, and figures live in this single notebook, with numerical outputs written to `results/` and figures written to `paper/figures/` using `WasmMakie`.
"""

# ╔═╡ 0bdcc5b7-7fba-4998-a480-982a966efa14
begin
    REPO_ROOT = @__DIR__
    RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))
    FIGURES_DIR = mkpath(joinpath(REPO_ROOT, "paper", "figures"))
end

# ╔═╡ e91f1c34-7a9e-4448-b9c7-0b096b73fecf
md"""
## Setup Check

Adjust the photoelectric energy exponent to verify live `WasmMakie` plotting with `PlutoUI`.
"""

# ╔═╡ 9d10b289-9502-40f5-993f-20f36846f1bf
@bind photo_power Slider(2.5:0.1:3.5; default = 3.0, show_value = true)

# ╔═╡ 40a72b3d-7dac-408e-b2ea-d122a0b77a12
let
    energies = collect(range(30.0, 120.0; length = 180))
    photoelectric = (50.0 ./ energies).^photo_power
    compton = 0.2 .* (50.0 ./ energies).^0.25

    fig = Figure(size = (640, 360))
    ax = Axis(
        fig[1, 1];
        title = "Schematic Basis Attenuation Scaling",
        xlabel = "Photon Energy (keV)",
        ylabel = "Relative Attenuation",
    )
    lines!(
        ax,
        energies,
        photoelectric;
        linewidth = 2.2,
        label = "Photoelectric ~ E^(-$(photo_power))",
    )
    lines!(ax, energies, compton; linewidth = 2.2, linestyle = :dash, label = "Compton")
    axislegend(ax; position = :rt)
    fig
end

# ╔═╡ Cell order:
# ╟─5d4d772a-f271-11f1-82b8-4b836ddcba5a
# ╠═9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
# ╠═c2447f92-7937-47ef-93d8-899ca167374c
# ╠═0bdcc5b7-7fba-4998-a480-982a966efa14
# ╟─e91f1c34-7a9e-4448-b9c7-0b096b73fecf
# ╟─9d10b289-9502-40f5-993f-20f36846f1bf
# ╟─40a72b3d-7dac-408e-b2ea-d122a0b77a12
