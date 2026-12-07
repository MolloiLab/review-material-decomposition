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
using BasisSimulator:
    XA,
    compute_mass_μ_at_energy,
    compute_μ_at_energy,
    filter_spectrum,
    get_material,
    load_spectrum_unfiltered

# ╔═╡ 44525ae4-1f6b-4299-a257-6b9a6b4d6a2b
using LinearAlgebra: cond, eigen, inv, svd

# ╔═╡ c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
using PlutoUI: Slider, TableOfContents

# ╔═╡ e1fa6e26-8e4f-4830-aab8-7829aba74672
using Printf: @sprintf

# ╔═╡ 9ee888d0-587c-4f8a-823c-0f961f02c797
using WasmMakie: Axis, Cycled, Figure, axislegend, lines!, scatter!, vlines!

# ╔═╡ 5d4d772a-f271-11f1-82b8-4b836ddcba5a
md"""
# Material Decomposition in Computed Tomography: An Interactive Review

Open-source companion notebook for the *Medical Physics* review article on computed tomography (CT) material decomposition.
Every analytical derivation, simulation, quantitative table, and figure in the manuscript is produced directly from this single notebook, with numerical outputs written to `results/` and figures plotted with `WasmMakie`.
"""

# ╔═╡ 4b583f40-4dd8-4d39-9d60-cb56a08cc48b
TableOfContents(title = "Review Outline", depth = 3)

# ╔═╡ 0bdcc5b7-7fba-4998-a480-982a966efa14
begin
    REPO_ROOT = @__DIR__
    RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))
    FIGURES_DIR = mkpath(joinpath(REPO_ROOT, "paper", "figures"))
end

# ╔═╡ d2d3eabc-131a-4dc8-9f88-36a4bd622729
md"""
# 1. Introduction, Scope, and Guide to the Interactive Companion

Conventional single-energy computed tomography (CT) reconstructs a scalar linear attenuation map scaled in Hounsfield units (HU).
Because linear attenuation depends on both physical density and elemental composition, two distinct materials can produce identical HU values at a single tube voltage.
A dilute iodine contrast solution and a mild calcium deposit, for example, can appear indistinguishable in a standard 120 kVp image.
Material decomposition resolves this ambiguity by exploiting the energy dependence of X-ray attenuation to estimate quantitative maps of constituent basis materials, effective atomic number, electron density, and contrast agent concentration.

Clinical adoption of material decomposition spans oncology, cardiovascular imaging, musculoskeletal assessment, urinary stone characterization, and radiotherapy treatment planning, where accurate electron density and stopping-power ratio (SPR) estimates directly govern proton range accuracy.
Historically, the field progressed from the two-basis projection formulation of Alvarez and Macovski (1976) to clinical dual-energy CT (DECT) hardware, constraint-based multi-material decomposition (MMD), one-step statistical iterative reconstruction, clinical multi-bin photon-counting CT (PCCT), physics-informed deep learning, and recent efforts in single-energy material decomposition (SEMD).

### Scope and Positioning Relative to Prior Reviews

Several landmark reviews already anchor parts of this literature.
AAPM Task Group 291 (McCollough et al., *Medical Physics*, 2020) established clinical principles, acquisition designs, and quality assurance benchmarks for multi-energy CT.
Taguchi and Iwanczyk (*Medical Physics*, 2013) and subsequent PCCT reviews examined detector physics and hardware engineering, and recent machine-learning surveys (such as Bousse et al., 2024) cataloged neural-network architectures for spectral CT.
In contrast, this review connects **every major algorithmic family** under one unified polychromatic forward model, one consistent notation, and two shared reference phantoms:

1. **A Gammex-style calibration rod phantom** with known ground-truth concentrations, including a calcium and iodine pair matched in single-energy 120 kVp HU, a high-concentration out-of-distribution iodine rod, and a gadolinium K-edge rod.
2. **An anatomical XCAT 1.0 chest slab phantom** (from `BasisSimulator.jl`) containing bone, lung, adipose, soft tissue, contrast-enhanced vessels, and targeted out-of-distribution calcified lesions.

Each worked example in this notebook serves as a controlled pedagogical demonstration under a declared physical model rather than a universal ranking across every clinical scanner.
Readers can vary physical parameters live in the browser via `Snapshot.jl` and `WasmMakie` to inspect how spectral separation, path length, dose, regularization, and model mismatch alter quantitative bias and noise.
"""

# ╔═╡ 0e9e3de3-c467-41ab-b66b-9a8c28880e50
md"""
# 2. Physical and Mathematical Foundations

Every material decomposition algorithm is a strategy for inverting the same polychromatic X-ray measurement equation under different hardware geometries, statistical models, and prior assumptions.
Before comparing algorithms, this section establishes four physical foundations: X-ray attenuation physics and intrinsic rank, the unified polychromatic forward model, the Cramér–Rao lower bound (CRLB) and anti-correlated noise, and the two-dimensional taxonomy organizing the rest of the review.

## 2.1 X-Ray Attenuation Physics, Intrinsic Rank, and Basis Representations

Across diagnostic CT photon energies ($E \in [20, 140]\text{ keV}$), X-ray attenuation arises from three photon–matter interactions: photoelectric absorption, incoherent (Compton) scattering, and coherent (Rayleigh) scattering.
Away from elemental absorption edges, photoelectric attenuation scales steeply with effective atomic number $Z$ and inversely with photon energy (approximately $Z^n / E^3$, with $n \approx 3\text{–}4$), whereas Compton scattering scales linearly with electron density $\rho_e$ and varies slowly with energy according to the Klein–Nishina cross section $f_{\mathrm{KN}}(E)$.
Coherent scattering contributes a smaller low-energy term that slightly perturbs pure two-term photoelectric–Compton approximations in light tissues and dense bone.

Because only two smoothly varying physical mechanisms dominate diagnostic attenuation in elements without K-edges in the clinical band, the linear attenuation coefficient $\mu(\mathbf{x}, E)$ of biological tissues is well approximated as a linear combination of two energy-dependent basis functions $\psi_1(E)$ and $\psi_2(E)$:

$$\mu(\mathbf{x}, E) = \sum_{m=1}^{M} c_m(\mathbf{x})\,\psi_m(E)$$

Two equivalent physical parameterizations appear throughout the literature:

- **Mass-density basis:** $\psi_m(E) = (\mu/\rho)_m(E)$ in $\text{cm}^2/\text{g}$, where $c_m(\mathbf{x})$ is the partial mass density in $\text{g/cm}^3$ (common for water/iodine and water/calcium quantification).
- **Volume-fraction basis:** $\psi_m(E) = \mu_m(E)$ in $\text{cm}^{-1}$, where $c_m(\mathbf{x}) = f_m(\mathbf{x})$ is the dimensionless volume fraction subject to non-negativity ($f_m \ge 0$) and volume conservation ($\sum_m f_m = 1$, required for underdetermined multi-material decomposition).

Heavy contrast elements introduce discrete K-shell absorption edges inside the diagnostic energy window, such as iodine ($33.2\text{ keV}$), barium ($37.4\text{ keV}$), gadolinium ($50.2\text{ keV}$), and gold ($80.7\text{ keV}$).
A K-edge adds a genuinely independent third energy basis function ($M = 3$), enabling determined three-material decomposition when three or more spectral measurements straddle the edge.
In an adult chest, however, photons below $35\text{ keV}$ are almost completely absorbed, which makes the $33.2\text{ keV}$ iodine K-edge difficult to observe directly in adult torso scans compared with gadolinium at $50.2\text{ keV}$.

Below, we compute exact NIST XCOM attenuation curves from `BasisSimulator.jl` and apply singular value decomposition (SVD) to measure the intrinsic dimensionality of biological tissues with and without a gadolinium K-edge agent.
"""

# ╔═╡ 44390430-5a03-4ff4-bb77-6386f168b519
ENERGY_GRID_KEV = collect(20.0:1.0:140.0)

# ╔═╡ 35422f4c-957f-483f-9d72-677b1f6093f3
function solution_linear_attenuation(element, conc_mg_per_ml::Float64, energies_kev)
    water = get_material(:water)
    conc_g_per_cm3 = conc_mg_per_ml / 1000.0
    return [
        compute_μ_at_energy(water, e) +
            conc_g_per_cm3 * compute_mass_μ_at_energy(element, e)
        for e in energies_kev
    ]
end

# ╔═╡ f2d52963-3f2c-4a5b-8b99-495457df4202
ATTENUATION_CURVES = let
    μ_of(sym) = [compute_μ_at_energy(get_material(sym), e) for e in ENERGY_GRID_KEV]
    (
        adipose = μ_of(:adipose),
        water = μ_of(:water),
        soft_tissue = μ_of(:soft_tissue),
        muscle = μ_of(:muscle),
        blood = μ_of(:blood),
        cortical_bone = μ_of(:cortical_bone),
        iodine_10 = solution_linear_attenuation(XA.Elements.Iodine, 10.0, ENERGY_GRID_KEV),
        gadolinium_10 = solution_linear_attenuation(
            XA.Elements.Gadolinium,
            10.0,
            ENERGY_GRID_KEV,
        ),
    )
end

# ╔═╡ 954cad5b-1e35-4d51-bbea-b570cc921710
RANK_SVD_RESULTS = let
    idx = findall(e -> 30.0 <= e <= 140.0, ENERGY_GRID_KEV)
    bio_matrix = hcat(
        ATTENUATION_CURVES.adipose[idx],
        ATTENUATION_CURVES.water[idx],
        ATTENUATION_CURVES.soft_tissue[idx],
        ATTENUATION_CURVES.muscle[idx],
        ATTENUATION_CURVES.blood[idx],
        ATTENUATION_CURVES.cortical_bone[idx],
    )
    kedge_matrix = hcat(bio_matrix, ATTENUATION_CURVES.gadolinium_10[idx])

    s_bio = svd(bio_matrix).S
    s_kedge = svd(kedge_matrix).S
    bio_norm = s_bio ./ s_bio[1]
    kedge_norm = s_kedge ./ s_kedge[1]
    bio_rank2_energy = sum(abs2, s_bio[1:2]) / sum(abs2, s_bio)
    kedge_rank2_energy = sum(abs2, s_kedge[1:2]) / sum(abs2, s_kedge)
    kedge_rank3_energy = sum(abs2, s_kedge[1:3]) / sum(abs2, s_kedge)

    open(joinpath(RESULTS_DIR, "section2_svd_rank.csv"), "w") do io
        println(io, "component,biological_tissues_norm_sv,with_gadolinium_norm_sv")
        for k in 1:6
            line = @sprintf("%d,%.6e,%.6e", k, bio_norm[k], kedge_norm[k])
            println(io, line)
        end
    end

    (
        bio_norm = bio_norm,
        kedge_norm = kedge_norm,
        bio_rank2_energy = bio_rank2_energy,
        kedge_rank2_energy = kedge_rank2_energy,
        kedge_rank3_energy = kedge_rank3_energy,
    )
end

# ╔═╡ 3ae0122e-eae4-4a69-bfc3-42a35c85c35d
let
    fig = Figure(size = (900, 380))

    ax1 = Axis(
        fig[1, 1];
        title = "Linear Attenuation Curves (NIST XCOM)",
        xlabel = "Photon Energy (keV)",
        ylabel = "Linear Attenuation Coefficient (cm^-1)",
        yscale = log10,
    )
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        ATTENUATION_CURVES.adipose;
        linewidth = 2.0,
        label = "Adipose",
    )
    lines!(ax1, ENERGY_GRID_KEV, ATTENUATION_CURVES.water; linewidth = 2.0, label = "Water")
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        ATTENUATION_CURVES.cortical_bone;
        linewidth = 2.2,
        label = "Cortical Bone",
    )
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        ATTENUATION_CURVES.iodine_10;
        linewidth = 2.2,
        linestyle = :dash,
        label = "Iodine (10 mg/mL)",
    )
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        ATTENUATION_CURVES.gadolinium_10;
        linewidth = 2.2,
        linestyle = :dot,
        label = "Gadolinium (10 mg/mL)",
    )
    vlines!(ax1, [33.2]; color = (:gray, 0.7), linestyle = :dash)
    vlines!(ax1, [50.2]; color = (:black, 0.7), linestyle = :dot)
    axislegend(ax1; position = :rt)

    ax2 = Axis(
        fig[1, 2];
        title = "Intrinsic Spectral Rank (30 to 140 keV)",
        xlabel = "Singular Value Index",
        ylabel = "Normalized Singular Value (sigma_k / sigma_1)",
        yscale = log10,
    )
    ks = collect(1.0:6.0)
    lines!(
        ax2,
        ks,
        RANK_SVD_RESULTS.bio_norm[1:6];
        linewidth = 2.2,
        color = Cycled(1),
        label = "Six Biological Tissues",
    )
    scatter!(ax2, ks, RANK_SVD_RESULTS.bio_norm[1:6]; markersize = 8.0, color = Cycled(1))
    lines!(
        ax2,
        ks,
        RANK_SVD_RESULTS.kedge_norm[1:6];
        linewidth = 2.2,
        linestyle = :dash,
        color = Cycled(2),
        label = "Tissues + Gadolinium (50.2 keV)",
    )
    scatter!(ax2, ks, RANK_SVD_RESULTS.kedge_norm[1:6]; markersize = 8.0, color = Cycled(2))
    axislegend(ax2; position = :rt)

    fig
end

# ╔═╡ bb054fe9-4b41-454e-9883-4085d66bfea4
md"""
Over 30 to 140 keV, the first two singular values account for **$(@sprintf("%.4f", 100 * RANK_SVD_RESULTS.bio_rank2_energy))%** of the squared energy across all six biological tissues (adipose, water, soft tissue, muscle, blood, and cortical bone), whereas adding a 10 mg/mL gadolinium solution raises the third singular value by nearly two orders of magnitude (rank-3 energy **$(@sprintf("%.4f", 100 * RANK_SVD_RESULTS.kedge_rank3_energy))%**).
This spectral rank structure directly explains why decomposing three or more non-K-edge materials is rank-deficient without physical conservation or anatomical priors.

## 2.2 Unified Polychromatic Forward Model and Beam Hardening

For ray path $\ell$ and spectral measurement channel $k \in \{1, \dots, K\}$, every CT scanner architecture obeys the same polychromatic Beer–Lambert measurement model:

$$\bar{y}_k(\ell) = I_{0,k}(\ell) \int_0^{E_{\max}} S_k(E)\,\exp\!\left(-\sum_{m=1}^{M} A_m(\ell)\,\psi_m(E)\right) dE + s_k(\ell)$$

Here $A_m(\ell) = \int_\ell c_m(\mathbf{x})\,ds$ is the basis line integral along ray $\ell$, $I_{0,k}(\ell)$ is the unattenuated channel signal, $s_k(\ell)$ represents additive scatter and background offset, and $S_k(E)$ is the normalized effective spectral weighting ($\int S_k(E)\,dE = 1$).
The definition of $S_k(E)$ unifies energy-integrating detectors (EID) and photon-counting detectors (PCD):

- **Energy-integrating detector:** $S_k(E) \propto \Phi_k(E)\,\eta(E)\,E$, where photons are weighted proportionally to their deposited energy $E$ and electronic noise adds an approximately Gaussian variance floor $\sigma_{e,k}^2$.
- **Ideal photon-counting detector:** $S_k(E) \propto \Phi(E)\,\eta(E)\,\mathbf{1}_{[T_k, T_{k+1})}(E)$, where each detected photon above threshold $T_k$ receives unit weight and electronic noise is rejected by setting $T_1 \ge 20\text{ keV}$.
- **Realistic photon-counting detector:** $S_k(E) \propto \int \Phi(E')\,\eta(E')\,R_k(E', E_{\mathrm{dep}})\,dE'$, where the detector response matrix $R_k$ models charge sharing, cadmium/tellurium K-escape, and pulse pileup, which broaden bin edges and induce inter-bin noise correlations.

When the incident spectrum $S_k(E)$ is polychromatic, low-energy photons are attenuated more strongly than high-energy photons as path length increases.
Consequently, the mean transmitted photon energy shifts upward (beam hardening), and the negative log-attenuation $p_k(\mathbf{A}) = -\ln(\bar{y}_k(\mathbf{A}) / I_{0,k})$ bends below the straight monochromatic line.
This single nonlinearity explains the core architectural split of material decomposition:

1. **Projection-domain methods** invert the nonlinear integral directly in sinogram space before reconstruction, eliminating beam hardening when spectral rays are geometrically matched.
2. **Image-domain methods** reconstruct each channel first with a linear assumption and therefore inherit polychromatic cupping and streak bias unless corrected iteratively.
3. **Joint (one-step) methods** embed both the nonlinear polychromatic integral and the tomographic projection operator inside one optimization objective, removing beam hardening without requiring matched rays.
"""

# ╔═╡ 270f6990-7549-4430-b468-39f8d1a96efb
function build_channel_weights(
    energies_kev,
    photon_flux;
    mode::Symbol = :eid,
    bin_edges = nothing,
)
    if mode == :eid
        w = photon_flux .* energies_kev
        return [w ./ sum(w)]
    elseif mode == :pcd
        channels = Vector{Vector{Float64}}()
        for b in 1:(length(bin_edges) - 1)
            lo, hi = bin_edges[b], bin_edges[b + 1]
            mask = (energies_kev .>= lo) .& (energies_kev .< hi)
            w = photon_flux .* mask
            push!(channels, w ./ sum(w))
        end
        return channels
    else
        error("Unsupported detector mode: $(mode)")
    end
end

# ╔═╡ 655a41cb-e7a5-4eb1-828a-4fc11216d267
REFERENCE_SPECTRA = let
    e80, f80_raw = load_spectrum_unfiltered(80)
    _, f80 = filter_spectrum(e80, f80_raw; filters = [("Al", 2.5), ("Ti", 0.2)])

    e120, f120_raw = load_spectrum_unfiltered(120)
    _, f120 = filter_spectrum(e120, f120_raw; filters = [("Al", 2.5), ("Ti", 0.2)])

    e140, f140_raw = load_spectrum_unfiltered(140)
    _, f140 = filter_spectrum(e140, f140_raw; filters = [("Al", 2.5), ("Ti", 0.2)])
    _, f140_sn = filter_spectrum(
        e140,
        f140_raw;
        filters = [("Al", 2.5), ("Ti", 0.2), ("Sn", 0.5)],
    )

    # Interpolate all spectra onto the common 1 keV grid from 20 to 140 keV.
    function resample_to_grid(es, fs, target)
        out = zeros(Float64, length(target))
        for (i, t) in enumerate(target)
            idx = searchsortedlast(es, t)
            if 1 <= idx < length(es)
                frac = (t - es[idx]) / (es[idx + 1] - es[idx])
                out[i] = (1.0 - frac) * fs[idx] + frac * fs[idx + 1]
            elseif idx == length(es) && t == es[end]
                out[i] = fs[end]
            end
        end
        return max.(out, 0.0)
    end

    phi80 = resample_to_grid(e80, f80, ENERGY_GRID_KEV)
    phi120 = resample_to_grid(e120, f120, ENERGY_GRID_KEV)
    phi140 = resample_to_grid(e140, f140, ENERGY_GRID_KEV)
    phi140_sn = resample_to_grid(e140, f140_sn, ENERGY_GRID_KEV)

    (
        phi80 = phi80 ./ sum(phi80),
        phi120 = phi120 ./ sum(phi120),
        phi140 = phi140 ./ sum(phi140),
        phi140_sn = phi140_sn ./ sum(phi140_sn),
        eid80 = build_channel_weights(ENERGY_GRID_KEV, phi80; mode = :eid)[1],
        eid140 = build_channel_weights(ENERGY_GRID_KEV, phi140; mode = :eid)[1],
        eid140_sn = build_channel_weights(ENERGY_GRID_KEV, phi140_sn; mode = :eid)[1],
        pcd_bins = [20.0, 50.0, 70.0, 90.0, 141.0],
        pcd120_weights = build_channel_weights(
            ENERGY_GRID_KEV,
            phi120;
            mode = :pcd,
            bin_edges = [20.0, 50.0, 70.0, 90.0, 141.0],
        ),
        pcd120_bin_fractions = [
            sum(phi120[(ENERGY_GRID_KEV .>= lo) .& (ENERGY_GRID_KEV .< hi)]) / sum(phi120)
            for (lo, hi) in ((20.0, 50.0), (50.0, 70.0), (70.0, 90.0), (90.0, 141.0))
        ],
    )
end

# ╔═╡ 25016f51-74c7-46ca-9794-8bb417a8ea3f
function polychromatic_forward_and_jacobian(
    channel_weights::Vector{Vector{Float64}},
    basis_matrix::Matrix{Float64},
    line_integrals::Vector{Float64},
)
    n_channels = length(channel_weights)
    n_basis = size(basis_matrix, 2)
    exponent = -(basis_matrix * line_integrals)
    transmission = exp.(exponent)

    expected_ratio = zeros(Float64, n_channels)
    neg_log_att = zeros(Float64, n_channels)
    jacobian = zeros(Float64, n_channels, n_basis)

    for k in 1:n_channels
        transmitted_spectrum = channel_weights[k] .* transmission
        ratio = sum(transmitted_spectrum)
        expected_ratio[k] = ratio
        neg_log_att[k] = -log(max(ratio, 1.0e-300))
        norm_trans = transmitted_spectrum ./ max(ratio, 1.0e-300)
        for m in 1:n_basis
            jacobian[k, m] = sum(norm_trans .* @view(basis_matrix[:, m]))
        end
    end

    return (expected_ratio = expected_ratio, neg_log_att = neg_log_att, jacobian = jacobian)
end

# ╔═╡ edacfa93-fb81-41f5-aad2-94c4f8e71d78
@bind bh_bone_cm Slider(0.0:0.5:8.0; default = 4.0, show_value = true)

# ╔═╡ 8c29164b-dca2-47f6-9030-6aafe4f6721f
let
    basis_wb = hcat(ATTENUATION_CURVES.water, ATTENUATION_CURVES.cortical_bone)
    water_cm = 20.0
    trans_80 = REFERENCE_SPECTRA.phi80 .*
        exp.(
            -(
                water_cm .* ATTENUATION_CURVES.water .+
                    bh_bone_cm .* ATTENUATION_CURVES.cortical_bone
            ),
        )
    trans_80_norm = trans_80 ./ sum(trans_80)

    bone_grid = collect(0.0:0.25:8.0)
    poly_80 = Float64[]
    poly_140sn = Float64[]
    mono_80 = Float64[]

    mean_e80 = sum(ENERGY_GRID_KEV .* REFERENCE_SPECTRA.eid80)
    mu_w_eff = compute_μ_at_energy(get_material(:water), mean_e80)
    mu_b_eff = compute_μ_at_energy(get_material(:cortical_bone), mean_e80)

    for b in bone_grid
        res = polychromatic_forward_and_jacobian(
            [REFERENCE_SPECTRA.eid80, REFERENCE_SPECTRA.eid140_sn],
            basis_wb,
            [water_cm, b],
        )
        push!(poly_80, res.neg_log_att[1])
        push!(poly_140sn, res.neg_log_att[2])
        push!(mono_80, water_cm * mu_w_eff + b * mu_b_eff)
    end

    fig = Figure(size = (900, 380))

    ax1 = Axis(
        fig[1, 1];
        title = "Incident and Hardened X-Ray Spectra",
        xlabel = "Photon Energy (keV)",
        ylabel = "Normalized Fluence",
    )
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        REFERENCE_SPECTRA.phi80;
        linewidth = 2.0,
        label = "80 kVp Incident",
    )
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        trans_80_norm;
        linewidth = 2.2,
        linestyle = :dash,
        label = "80 kVp Through 20 cm Water + $(bh_bone_cm) cm Bone",
    )
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        REFERENCE_SPECTRA.phi140;
        linewidth = 1.8,
        label = "140 kVp Incident",
    )
    lines!(
        ax1,
        ENERGY_GRID_KEV,
        REFERENCE_SPECTRA.phi140_sn;
        linewidth = 2.2,
        label = "140 kVp + 0.5 mm Sn",
    )
    vlines!(ax1, [20.0, 50.0, 70.0, 90.0]; color = (:gray, 0.45), linestyle = :dot)
    axislegend(ax1; position = :rt)

    ax2 = Axis(
        fig[1, 2];
        title = "Beam-Hardening Nonlinearity (20 cm Water Base)",
        xlabel = "Cortical Bone Path Length (cm)",
        ylabel = "Negative Log Attenuation (-ln I / I_0)",
    )
    lines!(
        ax2,
        bone_grid,
        mono_80;
        linewidth = 2.0,
        linestyle = :dash,
        label = "Monochromatic Linear Extrapolation (80 kVp Mean E)",
    )
    lines!(ax2, bone_grid, poly_80; linewidth = 2.2, label = "Polychromatic 80 kVp EID")
    lines!(
        ax2,
        bone_grid,
        poly_140sn;
        linewidth = 2.2,
        label = "Polychromatic 140Sn kVp EID",
    )
    vlines!(ax2, [bh_bone_cm]; color = (:black, 0.55), linestyle = :dot)
    axislegend(ax2; position = :lt)

    fig
end

# ╔═╡ 0f5abe4e-4cb6-4d52-8395-1639f9522be8
md"""
## 2.3 Conditioning, Cramér–Rao Lower Bound, and Anti-Correlated Noise

Even with an exact forward model, material decomposition amplifies measurement noise because the spectral basis curves $\psi_1(E)$ and $\psi_2(E)$ overlap substantially across diagnostic energies.
For small perturbations around a true basis line-integral vector $\mathbf{A}$, the local sensitivity of the negative log-attenuation measurements is given by the spectral Jacobian matrix $J \in \mathbb{R}^{K \times M}$:

$$J_{km}(\mathbf{A}) = -\frac{\partial \ln \bar{y}_k(\mathbf{A})}{\partial A_m} = \frac{\int S_k(E)\,\psi_m(E)\,\exp\!\left(-\sum_j A_j \psi_j(E)\right) dE}{\int S_k(E)\,\exp\!\left(-\sum_j A_j \psi_j(E)\right) dE} = \langle \psi_m(E) \rangle_{\mathrm{trans}, k}$$

Each entry of $J$ is simply the transmitted-spectrum average of basis function $\psi_m(E)$ in channel $k$.
When measurement noise in the log-domain has covariance $\Sigma_p$, the Fisher information matrix is $\mathcal{I}(\mathbf{A}) = J^\top \Sigma_p^{-1} J$, and the Cramér–Rao lower bound (CRLB) establishes the minimum achievable covariance of any unbiased estimator $\hat{\mathbf{A}}$:

$$\mathrm{Cov}(\hat{\mathbf{A}}) \succeq \mathcal{I}(\mathbf{A})^{-1} = \left(J^\top \Sigma_p^{-1} J\right)^{-1}$$

Two fundamental consequences govern every method in this review:

1. **The CRLB sets an algorithm-independent variance floor.** Spectral separation (such as adding a 0.5 mm tin filter to the high-energy beam or resolving photon energies with a PCD) lowers the condition number $\kappa(J)$ and shrinks $\mathcal{I}^{-1}$ directly. Any regularized or neural-network estimator that achieves lower variance than the CRLB necessarily introduces bias or relies on spatial and anatomical priors.
2. **Basis noise is strongly anti-correlated.** Because an upward noise fluctuation in one basis material is partially offset by a downward fluctuation in the other to match the total measured attenuation, the off-diagonal correlation coefficient $\rho_{12} = \Sigma_{12} / \sqrt{\Sigma_{11}\Sigma_{22}}$ typically lies between $-0.85$ and $-0.98$.
When the two basis estimates are linearly recombined into a virtual monoenergetic image (VMI) at energy $E$, the resulting variance is

$$\mathrm{Var}\!\left[\hat{\mu}(E)\right] = \psi_1(E)^2 \Sigma_{11} + \psi_2(E)^2 \Sigma_{22} + 2\,\psi_1(E)\psi_2(E)\,\Sigma_{12}$$

Because $\Sigma_{12} < 0$, the cross term cancels noise and produces a sharp minimum-noise VMI energy $E_{\mathrm{opt}}$ near 65 to 75 keV, whereas low-keV VMIs (40 to 50 keV) amplify both noise and residual beam-hardening bias.
"""

# ╔═╡ 76af13f6-0361-4303-9a59-71e72ae4c349
function compute_protocol_crlb(
    channel_weights::Vector{Vector{Float64}},
    channel_photons::Vector{Float64},
    basis_matrix::Matrix{Float64},
    line_integrals::Vector{Float64};
    mode::Symbol = :eid,
)
    fwd = polychromatic_forward_and_jacobian(channel_weights, basis_matrix, line_integrals)
    J = fwd.jacobian
    n_channels = length(channel_weights)

    # Log-domain measurement variance per channel (matched incident photon budget).
    inv_var = zeros(Float64, n_channels)
    trans_factor = exp.(-(basis_matrix * line_integrals))
    for k in 1:n_channels
        w = channel_weights[k]
        if mode == :eid
            # Compound Poisson variance in energy-integrating mode: Var(y)/E[y]^2.
            phi_k = w ./ ENERGY_GRID_KEV
            phi_k = phi_k ./ sum(phi_k)
            mean_e = sum(phi_k .* trans_factor .* ENERGY_GRID_KEV)
            mean_e2 = sum(phi_k .* trans_factor .* (ENERGY_GRID_KEV.^2))
            log_var = mean_e2 / max(channel_photons[k] * mean_e^2, 1.0e-30)
            inv_var[k] = 1.0 / log_var
        else
            # Ideal Poisson counting variance: Var(ln y) ≈ 1 / E[N_k].
            expected_counts = channel_photons[k] * fwd.expected_ratio[k]
            inv_var[k] = max(expected_counts, 1.0e-30)
        end
    end

    fisher = J' * (inv_var .* J)
    cov_A = inv(fisher)
    sd1 = sqrt(cov_A[1, 1])
    sd2 = sqrt(cov_A[2, 2])
    rho12 = cov_A[1, 2] / (sd1 * sd2)

    total_path_cm = sum(line_integrals)
    vmi_energies = collect(40.0:2.0:140.0)
    vmi_sd_hu = zeros(Float64, length(vmi_energies))
    for (i, e) in enumerate(vmi_energies)
        idx = findfirst(==(e), ENERGY_GRID_KEV)
        psi = vec(basis_matrix[idx, :])
        mu_w = ATTENUATION_CURVES.water[idx]
        var_att = (psi' * cov_A * psi)
        vmi_sd_hu[i] = 1000.0 * sqrt(max(var_att, 0.0)) / (mu_w * total_path_cm)
    end
    opt_idx = argmin(vmi_sd_hu)

    return (
        cov_A = cov_A,
        sd1 = sd1,
        sd2 = sd2,
        rho12 = rho12,
        cond_J = cond(J),
        vmi_energies = vmi_energies,
        vmi_sd_hu = vmi_sd_hu,
        opt_energy_kev = vmi_energies[opt_idx],
        opt_vmi_sd_hu = vmi_sd_hu[opt_idx],
    )
end

# ╔═╡ 4645e29b-8624-4063-9bb9-567340390afa
@bind path_water_cm Slider(15.0:2.5:40.0; default = 25.0, show_value = true)

# ╔═╡ e726447d-65de-4d23-8a59-740e27bcda99
CRLB_COMPARISON = let
    basis_wb = hcat(ATTENUATION_CURVES.water, ATTENUATION_CURVES.cortical_bone)
    line_integrals = [path_water_cm, 2.0]
    total_photons = 2.0e5

    dect_std = compute_protocol_crlb(
        [REFERENCE_SPECTRA.eid80, REFERENCE_SPECTRA.eid140],
        [0.55 * total_photons, 0.45 * total_photons],
        basis_wb,
        line_integrals;
        mode = :eid,
    )
    dect_sn = compute_protocol_crlb(
        [REFERENCE_SPECTRA.eid80, REFERENCE_SPECTRA.eid140_sn],
        [0.55 * total_photons, 0.45 * total_photons],
        basis_wb,
        line_integrals;
        mode = :eid,
    )
    pcct_4bin = compute_protocol_crlb(
        REFERENCE_SPECTRA.pcd120_weights,
        total_photons .* REFERENCE_SPECTRA.pcd120_bin_fractions,
        basis_wb,
        line_integrals;
        mode = :pcd,
    )

    open(joinpath(RESULTS_DIR, "section2_crlb_summary.csv"), "w") do io
        println(
            io,
            "protocol,water_cm,bone_cm,cond_J,water_sd_cm,bone_sd_cm,rho12,opt_vmi_kev,opt_vmi_sd_hu",
        )
        for (name, r) in (
                ("DECT_80_140", dect_std),
                ("DECT_80_140Sn", dect_sn),
                ("PCCT_120_4bin", pcct_4bin),
            )
            println(
                io,
                @sprintf(
                    "%s,%.1f,%.1f,%.2f,%.4f,%.4f,%.4f,%.1f,%.2f",
                    name,
                    path_water_cm,
                    2.0,
                    r.cond_J,
                    r.sd1,
                    r.sd2,
                    r.rho12,
                    r.opt_energy_kev,
                    r.opt_vmi_sd_hu,
                ),
            )
        end
    end

    (dect_std = dect_std, dect_sn = dect_sn, pcct_4bin = pcct_4bin)
end

# ╔═╡ 1e644081-858f-4653-a9ae-37a406e43def
let
    function covariance_ellipse(cov_mat; n_pts = 160)
        eig = eigen(cov_mat)
        vals = max.(eig.values, 0.0)
        vecs = eig.vectors
        theta = range(0.0, 2pi; length = n_pts)
        xs = Float64[]
        ys = Float64[]
        for t in theta
            pt = vecs * [sqrt(vals[1]) * cos(t), sqrt(vals[2]) * sin(t)]
            push!(xs, pt[1])
            push!(ys, pt[2])
        end
        return xs, ys
    end

    fig = Figure(size = (900, 380))

    ax1 = Axis(
        fig[1, 1];
        title = "1-SD CRLB Basis Noise Ellipses ($(path_water_cm) cm Water + 2 cm Bone)",
        xlabel = "Water Line-Integral Error (cm)",
        ylabel = "Cortical Bone Line-Integral Error (cm)",
    )
    for (label, res, style) in (
            (
                "DECT 80/140 kVp (rho = $(@sprintf("%.2f", CRLB_COMPARISON.dect_std.rho12)))",
                CRLB_COMPARISON.dect_std,
                :solid,
            ),
            (
                "DECT 80/140Sn kVp (rho = $(@sprintf("%.2f", CRLB_COMPARISON.dect_sn.rho12)))",
                CRLB_COMPARISON.dect_sn,
                :dash,
            ),
            (
                "PCCT 120 kVp 4-Bin (rho = $(@sprintf("%.2f", CRLB_COMPARISON.pcct_4bin.rho12)))",
                CRLB_COMPARISON.pcct_4bin,
                :dot,
            ),
        )
        ex, ey = covariance_ellipse(res.cov_A)
        lines!(ax1, ex, ey; linewidth = 2.2, linestyle = style, label = label)
    end
    axislegend(ax1; position = :rt)

    ax2 = Axis(
        fig[1, 2];
        title = "VMI Noise Standard Deviation vs. Energy",
        xlabel = "Virtual Monoenergetic Energy (keV)",
        ylabel = "Relative VMI Noise SD (HU-Equivalent)",
    )
    lines!(
        ax2,
        CRLB_COMPARISON.dect_std.vmi_energies,
        CRLB_COMPARISON.dect_std.vmi_sd_hu;
        linewidth = 2.2,
        label = "DECT 80/140 kVp (min at $(Int(CRLB_COMPARISON.dect_std.opt_energy_kev)) keV)",
    )
    lines!(
        ax2,
        CRLB_COMPARISON.dect_sn.vmi_energies,
        CRLB_COMPARISON.dect_sn.vmi_sd_hu;
        linewidth = 2.2,
        linestyle = :dash,
        label = "DECT 80/140Sn kVp (min at $(Int(CRLB_COMPARISON.dect_sn.opt_energy_kev)) keV)",
    )
    lines!(
        ax2,
        CRLB_COMPARISON.pcct_4bin.vmi_energies,
        CRLB_COMPARISON.pcct_4bin.vmi_sd_hu;
        linewidth = 2.2,
        linestyle = :dot,
        label = "PCCT 120 kVp 4-Bin (min at $(Int(CRLB_COMPARISON.pcct_4bin.opt_energy_kev)) keV)",
    )
    axislegend(ax2; position = :rt)

    fig
end

# ╔═╡ 20dc2d82-be6f-4294-8310-6d0a34d7b916
md"""
## 2.4 Unified Notation and Two-Dimensional Method Taxonomy

Two orthogonal questions distinguish every material decomposition algorithm in the literature: **where** the inverse problem is solved (inversion domain) and **whether** the spectral measurements alone determine the material densities (spectral rank).

### Table 1. Unified Mathematical Notation

| Symbol | Quantity | Typical Units |
| :--- | :--- | :--- |
| $E$ | X-ray photon energy | $\text{keV}$ |
| $\mu(\mathbf{x}, E)$ | Linear attenuation coefficient at position $\mathbf{x}$ | $\text{cm}^{-1}$ |
| $\psi_m(E)$ | Energy dependence of basis material $m \in \{1, \dots, M\}$ | $\text{cm}^{-1}$ or $\text{cm}^2/\text{g}$ |
| $c_m(\mathbf{x}),\, f_m(\mathbf{x})$ | Basis mass density or volume fraction | $\text{g/cm}^3$ or dimensionless |
| $A_m(\ell)$ | Line integral of basis $m$ along ray $\ell$ | $\text{cm}$ or $\text{g/cm}^2$ |
| $S_k(E)$ | Normalized spectral weighting of channel $k \in \{1, \dots, K\}$ | $\text{keV}^{-1}$ |
| $\bar{y}_k(\ell),\, p_k(\ell)$ | Expected transmitted signal and negative log-attenuation | counts or energy, dimensionless |
| $J(\mathbf{A}),\, \mathcal{I}(\mathbf{A})$ | Spectral Jacobian and Fisher information matrix | basis-dependent |
| $\rho_{12}$ | Inter-basis noise correlation coefficient | dimensionless ($[-1, 1]$) |

### Two-Dimensional Taxonomy Organizing Sections 5 through 10

| Spectral Rank Regime | Physical Condition | Projection Domain (Sec. 5) | Image Domain (Sec. 6) | Joint / One-Step (Sec. 7) | Learning-Based (Sec. 9) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Determined two-material ($K=2, M=2$)** | Rank-2 non-K-edge tissue space | Alvarez–Macovski, Roessl–Proksa ML | Linear inversion, iterative BH correction | Polychromatic PWLS / MBIR | Proj / Image / Unrolled networks |
| **Overdetermined K-edge ($K \ge M \ge 3$)** | Multi-bin PCCT straddling K-edge | $K$-bin ML (water, bone, Gd) | Linear/WLS $K$-bin image MD | Multi-bin statistical MBIR | Spectral-bin CNN / Unrolled |
| **Underdetermined MMD ($K=2, M \ge 3$)** | Volume/mass conservation or sparsity | Constrained sinogram decomposition | Mendonça simplex MMD | Constrained joint MBIR (Long–Fessler) | Prior-regularized networks |
| **Single-energy ($K=1, M \ge 2$)** | Zero spectral diversity, prior-driven | — | — | — | Dedicated SEMD analysis (Sec. 10) |
"""

# ╔═╡ 476580cc-d79b-4fa0-bf76-7ba3a5d1e7f2
md"""
# 3. Spectral CT Hardware Architectures and Physical Confounders

*Planned content:* How dual-source CT, rapid kVp-switching, dual-layer detectors, split-filter beams, multi-bin photon-counting detectors (charge sharing, K-escape, pulse pileup, threshold drift), and single-energy CT govern ray matching, spectral separation, and admissible decomposition domains (Table 2).
"""

# ╔═╡ 0e0b9fb0-c332-46ff-9c28-608da7bb3691
md"""
# 4. Unified Simulation Testbed and Fair Evaluation Protocol

*Planned content:* Construction of the two reference phantoms (the Gammex calibration rod phantom with an HU-matched calcium/iodine pair, out-of-distribution iodine rod, and gadolinium K-edge rod, plus the XCAT 1.0 chest slab from `BasisSimulator.jl`), dose-matched acquisition protocols, and evaluation metrics beyond single-point RMSE.
"""

# ╔═╡ c0b889f8-f3c7-403d-a546-ef10309e4b64
md"""
# 5. Projection-Domain Material Decomposition

*Planned content:* Empirical polynomial and lookup-table calibration compared with statistical maximum-likelihood estimation (Roessl and Proksa), worked example on matched DECT and 4-bin PCCT with gadolinium, and spectral calibration-mismatch sensitivity.
"""

# ╔═╡ 13806cb2-7a9e-4526-a4a2-edda20330d5d
md"""
# 6. Image-Domain and Hybrid Two-Step Material Decomposition

*Planned content:* Classical two-material linear inversion, hybrid iterative beam-hardening-corrected image-domain methods, and classical Mendonça volume-conserving simplex multi-material decomposition (MMD), compared directly with projection-domain outputs.
"""

# ╔═╡ 33454f82-d62a-4915-9c9a-6f0c77784324
md"""
# 7. Joint and One-Step Model-Based Material Decomposition

*Planned content:* Polychromatic penalized weighted least squares and statistical iterative reconstruction (Long and Fessler), edge-preserving regularization, and worked example demonstrating simultaneous beam-hardening removal, noise control, and native unmatched-ray support.
"""

# ╔═╡ 0bb671b3-8ce8-4be7-8521-77d4d906e1f4
md"""
# 8. Derived Spectral Products and Quantitative Biomarkers

*Planned content:* Unified derivation and error propagation from Sections 5 through 7 into virtual monoenergetic images (VMI and Mono+), virtual non-contrast (VNC), virtual non-calcium (VNCa), effective atomic number ($Z_{\mathrm{eff}}$), electron density ($\rho_e$), proton stopping-power ratio (SPR), and contrast concentration maps.
"""

# ╔═╡ 09616cf4-d6ce-413e-8353-5207b62f7efc
md"""
# 9. Learning-Based Material Decomposition Across All Three Domains

*Planned content:* Taxonomy of supervised, physics-informed unrolled, self-supervised, and generative learning methods with zero-overlap procedural training and one worked example each in the projection, image, and unrolled joint domains, plus out-of-distribution and spectrum-mismatch stress tests.
"""

# ╔═╡ 97fb98cc-032a-476b-9970-0d29fdcaa3cf
md"""
# 10. Single-Energy Material Decomposition (The $K = 1$ Limit)

*Planned content:* Prior-driven inference with zero spectral diversity, covering analytical conservation priors, Bayesian uncertainty-aware models, and neural-network virtual DECT, evaluated on both XCAT anatomy and the HU-matched calcium/iodine Gammex failure test.
"""

# ╔═╡ 17c20fac-2ce8-4659-b319-05db94a75db1
md"""
# 11. Cross-Cutting Synthesis, Clinical Translation, Quality Assurance, and Outlook

*Planned content:* Master quantitative comparison across all worked examples (bias–variance, noise–resolution, CRLB efficiency, out-of-distribution degradation, and compute time), calibration and AAPM Task Group 291 quality assurance, practitioner's method-selection guide, and unmodeled 3D/scatter/motion realities.
"""

# ╔═╡ f04fbced-a57b-4637-a2e7-84a993d0efb9
md"""
# 12. Conclusion

*Planned content:* Concise synthesis of the unifying polychromatic physics, practical trade-offs across decomposition domains, and priorities for quantitative clinical translation.
"""

# ╔═╡ Cell order:
# ╟─5d4d772a-f271-11f1-82b8-4b836ddcba5a
# ╠═9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
# ╠═c2447f92-7937-47ef-93d8-899ca167374c
# ╠═44525ae4-1f6b-4299-a257-6b9a6b4d6a2b
# ╠═c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
# ╠═e1fa6e26-8e4f-4830-aab8-7829aba74672
# ╠═9ee888d0-587c-4f8a-823c-0f961f02c797
# ╠═4b583f40-4dd8-4d39-9d60-cb56a08cc48b
# ╠═0bdcc5b7-7fba-4998-a480-982a966efa14
# ╟─d2d3eabc-131a-4dc8-9f88-36a4bd622729
# ╟─0e9e3de3-c467-41ab-b66b-9a8c28880e50
# ╠═44390430-5a03-4ff4-bb77-6386f168b519
# ╠═35422f4c-957f-483f-9d72-677b1f6093f3
# ╠═f2d52963-3f2c-4a5b-8b99-495457df4202
# ╠═954cad5b-1e35-4d51-bbea-b570cc921710
# ╟─3ae0122e-eae4-4a69-bfc3-42a35c85c35d
# ╟─bb054fe9-4b41-454e-9883-4085d66bfea4
# ╠═270f6990-7549-4430-b468-39f8d1a96efb
# ╠═655a41cb-e7a5-4eb1-828a-4fc11216d267
# ╠═25016f51-74c7-46ca-9794-8bb417a8ea3f
# ╟─edacfa93-fb81-41f5-aad2-94c4f8e71d78
# ╟─8c29164b-dca2-47f6-9030-6aafe4f6721f
# ╟─0f5abe4e-4cb6-4d52-8395-1639f9522be8
# ╠═76af13f6-0361-4303-9a59-71e72ae4c349
# ╟─4645e29b-8624-4063-9bb9-567340390afa
# ╠═e726447d-65de-4d23-8a59-740e27bcda99
# ╟─1e644081-858f-4653-a9ae-37a406e43def
# ╟─20dc2d82-be6f-4294-8310-6d0a34d7b916
# ╟─476580cc-d79b-4fa0-bf76-7ba3a5d1e7f2
# ╟─0e0b9fb0-c332-46ff-9c28-608da7bb3691
# ╟─c0b889f8-f3c7-403d-a546-ef10309e4b64
# ╟─13806cb2-7a9e-4526-a4a2-edda20330d5d
# ╟─33454f82-d62a-4915-9c9a-6f0c77784324
# ╟─0bb671b3-8ce8-4be7-8521-77d4d906e1f4
# ╟─09616cf4-d6ce-413e-8353-5207b62f7efc
# ╟─97fb98cc-032a-476b-9970-0d29fdcaa3cf
# ╟─17c20fac-2ce8-4659-b319-05db94a75db1
# ╟─f04fbced-a57b-4637-a2e7-84a993d0efb9
