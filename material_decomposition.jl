### A Pluto.jl notebook ###
# v1.1.2

using Markdown
using InteractiveUtils

# ╔═╡ 9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
begin
    import Pkg
    Pkg.activate(@__DIR__)
end

# ╔═╡ 8875e317-f725-44ce-ad84-d060d6c5fe20
using JSON: parsefile

# ╔═╡ c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
using PlutoUI: TableOfContents

# ╔═╡ 1b2c3d4e-0003-4000-8000-000000000003
using Printf: @sprintf

# ╔═╡ ce2de7b7-733c-44d1-a421-0f4625a4fe7f
using WasmMakie:
    @L_str,
    WasmMakie,
    Axis,
    BBox,
    Figure,
    heatmap!,
    hidedecorations!,
    hidespines!,
    lines!,
    poly!,
    scatter!,
    text!,
    xlims!,
    ylims!

# ╔═╡ 3b010000-3000-4000-8000-000000000001
SEC3B_DATA = include(joinpath(@__DIR__, "data", "sec3b.jl"));

# ╔═╡ d530fa6d-f62b-4802-a4ac-53f2a65da749
# Both starts of Section 6.4 after 40 and 400 rounds, and the complete cost of Eq. (18) above the lowest one.
ONE_STEP_LONG = include(joinpath(@__DIR__, "data", "one_step_long.jl"));

# ╔═╡ 6d42dd8f-5635-47b7-92a3-32e981b3a2d9
# The nine scans of Section 9 with other noise: (lowest, average, highest) average of each method.
COMPARISON_REPEATS = include(joinpath(@__DIR__, "data", "comparison_repeats.jl"));

# ╔═╡ 2b108ce7-a43c-4778-9dc6-c4cc4baf6762
# Section 3.1: muscle and blood, each described by two basis sets (scripts/generate_basis_sets.jl).
BASIS_SETS = include(joinpath(@__DIR__, "data", "basis_sets.jl"));

# ╔═╡ d2d3eabc-131a-4dc8-9f88-36a4bd622729
md"""
# Basis Material Decomposition Methods in Computed Tomography: A Tutorial and Scoping Review

Open-source companion notebook for the *Medical Physics* review paper on computed tomography (CT) basis material decomposition.

# 1. Introduction

A computed tomography (CT) image consists of small boxes of tissue, called **voxels**. Each voxel has one **CT number**, which says how strongly the tissue **attenuates** X-rays. **Attenuation** is the loss of photons from the X-ray beam, because the tissue absorbs some photons and scatters others out of the beam. Bone attenuates more than muscle, and muscle attenuates more than fatty tissue. The CT number compares the attenuation of a voxel with that of water. The scale is in Hounsfield units (HU): water is 0 HU, and air is -1000 HU.

Attenuation also changes with the energy of the photons, and this change is different for each material. Material decomposition uses this difference.

One CT number cannot tell what is in the voxel. A dense calcified plaque and blood with a contrast agent can have the same CT number, although they are different materials. **Basis material decomposition** describes each voxel as a mixture of a few chosen materials, called **basis materials**, and estimates the amount of each one. Most methods measure the attenuation at two or more X-ray energies for this purpose. The result is one map per basis material. The usual short name is **material decomposition**, and this review uses both names.

These maps can help to detect disease, to characterize lesions, and to measure the amount of a contrast agent. They can also be combined into other images, which Section 3.4 explains. How much this adds to an ordinary CT image depends on the clinical question, the scanner, and the noise of the maps.

**Two units look alike.** The peak voltage of the X-ray tube is given in kilovolts peak (**kVp**). It sets the highest energy of the X-rays. The energy of one photon is given in kiloelectronvolts (**keV**). A scan at 80 kVp therefore contains photons of many energies up to 80 keV.

### Animation 1.1: Why One CT Image Is Not Enough

**How to read the animation.** The large gray picture on the left is one CT slice through the chest of the **XCAT patient**, a detailed computer model of the human body, after a contrast injection. The small white square marks the aorta, the large artery next to the spine. The small gray pictures on the right enlarge this square: first at 140 kVp (teal title), then also at 80 kVp (orange title). In each of them, one line points at the blood, which contains contrast agent, and one line points at a calcified plaque on the wall of the aorta. The CT numbers of both are listed below the slice. In step 3, two colored pictures appear on the lower right. They are the contrast map (purple) and the calcium map (brown) of the same square. The color bar below each map gives its volume fractions.

**What is a CT image, and what is a map in this review?** Clinical programs show both in many ways, for example a map in gray or an iodine map on top of a CT image. This review uses one fixed rule so that the two are never confused. Here, a CT image is always gray, and brighter means a higher CT number. A picture in material colors always shows materials, either the estimated map or the true content. **In a map, black means none of the material, and a brighter color means more of it.** The color bar next to a map gives the numbers. White squares, lines, circles, and words are drawn on top and are not part of an image.

**One color, one meaning in this review.** The patient is drawn in natural tissue colors. Materials are blue (water or soft tissue), yellow (lipid, the main part of fatty tissue), brown (calcium), and purple (iodine or contrast agent). On the black background of a map, these colors are brighter, so the brown of calcium looks like copper. Orange is an X-ray beam or the low-energy reading, and teal is the high-energy reading. Green marks a solution or a true value, and red marks an error. Black and gray lines and shapes are models, estimates, and equipment.
"""

# ╔═╡ 9efc28ac-a120-49f4-b6f7-1b0d0e266b5c
md"""
**What Animation 1.1 shows.** The question is where the blood ends and the plaque begins.

- **Small gray picture at 140 kVp (teal title).** The blood has 215 HU and the plaque has 189 HU. Both have nearly the same gray, so the border between them is hard to see.
- **Small gray picture at 80 kVp (orange title).** The blood has 559 HU and the plaque has 354 HU. The blood is now clearly brighter, and the border is visible. However, the gray value does not say what the darker part is. It could be a plaque, but it could also be blood with less contrast agent.
- **Two colored maps below them (step 3).** The blood appears in the purple contrast map, and the plaque appears in the brown calcium map. The two materials are now separate. The curved bright band in the lower left corner of the calcium map is the edge of a vertebra, because bone also contains calcium.

This is the reason for material decomposition, and the rest of the review explains how such maps are made.

**A map is an estimate, not the patient.** Real tissue contains many molecules and structures, far more than two or three materials. A material map describes this tissue with a few chosen basis materials. All basis materials of a method together are its **basis set**.

The word *basis* comes from mathematics. The position of a house can be given by two numbers, how far east and how far north it is. In the same way, the attenuation of a tissue can be given by the amount of each basis material that is needed to build it. This works well for the body: soft tissues such as muscle, liver, and blood consist almost completely of water, lipid, and protein, and bone also contains calcium mineral ([Paternò et al., 2020](https://doi.org/10.1088/1361-6560/aba7d2)). **Lipid** is the chemical name for fat, and **collagen** is the most common protein of the body. Four basis materials, namely water, lipid, collagen, and calcium mineral, can therefore describe most tissues. Muscle, for example, is mostly water, with some lipid and collagen. The maps give these amounts, even though muscle is much more than a mixture of three materials.

**The choice of the basis set matters.** One basis material called soft tissue is simple, but it describes muscle, liver, and blood as the same material. A larger set, such as air, lipid, water, collagen, calcium, and iodine, describes these tissues much more closely (Section 3.1). However, every further basis material is one more unknown. Two measurements cannot determine six unknowns, so a larger set needs more **constraints**, which are conditions that the answer must fulfill. This trade-off appears in every section of this review.

**A short history.** Material decomposition is about 50 years old. Four families of methods have developed: projection domain, image domain, one step, and learning-based.

- **Projection domain.** Alvarez and Macovski (1976) separated each ray into two parts, photoelectric effect and Compton scatter, before the CT image was made. These two effects are a basis set, too.
- **Image domain.** Brooks (1977) separated the same two parts after the CT images were made. Later methods estimated three materials from two images, with the constraint that volume or mass is conserved (Liu et al., 2009). Mendonça, Lamb, and Sahani (2014) allowed more than three materials in the whole image, with at most three in each voxel.
- **One step.** These methods estimate the maps directly from all rays. An early method described each beam with one photon energy (Sukovic and Clinthorne, 2000). Later ones use the full spectrum (Cai et al., 2013, Long and Fessler, 2014) or a few fitted energies (Mechlem et al., 2018).
- **Learning-based.** Neural networks learn a part of the calculation from examples (Zhang et al., 2019, Zimmerman et al., 2020) or from the scan itself (Fang et al., 2021).

**How scanners measure more than one energy.** The answer depends on the system. Dual-energy CT measures the patient with two different spectra. Some scanners use two tube voltages, from two scans in a row, from two tubes, or from one tube that switches between them. Other scanners use one beam and separate the energies with two filters or in two detector layers. Photon-counting CT counts the electrical pulses of single photons and sorts them by height, which is an estimate of the photon energy, into two or more energy bins. The number of bins depends on the scanner and its settings. Section 4.6 compares these systems. In this review, every measurement with its own spectrum is called a **reading**: one tube voltage, one detector layer, or one energy bin.

**How many materials can the energies separate?** Two different spectra are generally enough for two materials, and more spectra add little for ordinary tissue (Section 4.5 explains why). A contrast agent can be an exception. The attenuation of iodine or gadolinium rises suddenly at one photon energy, which is called the **K-edge**. Water, soft tissue, and calcium have no such rise in the energy range of CT. If a photon-counting scanner places energy bins below and above this energy, the contrast agent can be recognized as a third material (Roessl and Proksa, 2007, Schlomka et al., 2008). Section 4.4 shows this step by step.

**Single-energy CT has less information, so it needs more constraints.** One reading leaves many possible mixtures for every ray and every voxel. Methods for single-energy CT cannot measure which one is true. They restrict the answer with assumptions about the patient, for example that a voxel contains at most two materials, or with training examples (Xue et al., 2021, Li et al., 2023, Chen et al., 2025, Liu et al., 2025). A constraint is not a measurement. It is useful when it is true for the patient, and it leads to a wrong map when it is not.

**What this review adds.** Task Group 291 of the American Association of Physicists in Medicine (McCollough et al., 2020) explains the physics, the scanners, and the clinical uses, Task Group 299 (Layman et al., 2024) describes the quality tests, and Bousse et al. (2024) review the learning-based methods. The methods themselves are hard to compare, because each paper uses its own symbols, phantom, and noise level. This notebook therefore writes all four families (projection domain, image domain, one step, and learning-based) in the same symbols and applies them to the same two simulated patients. Every animation, table, and simulation comes from open Julia code in this repository. Long calculations (Sections 6, 7, and 9) were run once with the programs in the folder `scripts`, and the notebook loads their results.

**Two simulated patients.** Both are used in every family, and they have different tasks:

- **The simplified patient** is a disk of water with a calcium rod. The disk stands for the body, and the rod stands for a calcified plaque. This patient is simple enough that the main numbers can be checked by hand. The simplified patient runs through Sections 3 to 9, and each section continues the example of the section before. Where a third material is needed, a rod with iodine contrast agent is added. Where more than three are needed, a rod of fatty tissue is added.
- **The XCAT patient** is the chest of Animation 1.1, with lungs, bones, and blood vessels ([Segars et al., 2010](https://doi.org/10.1118/1.3480985)). For this review, we added iodine to the blood and a calcified plaque on the wall of the aorta. This patient shows whether a method still works with realistic anatomy and more tissues than basis materials.

**Why simulated patients?** Studies that replace the patient and the scanner with computer models are called **virtual imaging trials** ([Abadi et al., 2020](https://doi.org/10.1117/1.JMI.7.4.042805)). They are useful for developing and comparing methods of material decomposition for three reasons:

1. **The true materials are known in every voxel.** The error of a map can be measured directly. In a real patient, the exact content of a voxel is almost never known.
2. **The same patient can be scanned many times without any radiation dose.** One condition can change at a time, such as the spectrum, the number of photons, or a small movement.
3. **Every method receives the same scan.** A difference between two maps then comes from the methods and not from the patients.

This review uses the same idea in a simple form. The scanner is an ideal one, with X-ray spectra and attenuation data from [BasisSimulator.jl](https://doi.org/10.1016/j.softx.2026.102910), so that each effect can be shown alone. The open code can be a starting point for larger studies with more patients and more realistic scanners. A simulation does not replace tests with phantoms and real patients, and Section 9 discusses published results of both.

### Structure of This Review

| Section | Topic | Role in This Companion |
| :--- | :--- | :--- |
| **Section 2** | Scoping Review of the Literature | Which methods exist, which data they use, and how they were tested |
| **Section 3** | The Physical Model: One Patient, One Ray | From the patient to the photon counts, the choice of the basis set, the shared symbols, the focus paper of each section, and the shared settings |
| **Section 4** | Projection-Domain Decomposition: Solve Each Ray First | From the photon counts of each ray to its water and calcium, including noise, calibration, and K-edge separation |
| **Section 5** | Image-Domain Decomposition: Reconstruct First, Then Solve Each Voxel | From two CT images to two and then three basis materials per voxel, and more than three in the whole image, one constraint at a time, and an iterative solution that reduces the noise |
| **Section 6** | Joint (One-Step) Material Decomposition | From the photon counts of all rays directly to all maps: estimate, predict, compare, and update, also when no ray is measured twice |
| **Section 7** | Learning-Based Material Decomposition | What a network is, how it learns to solve rays, images, or a whole scan from examples, and what happens when a material was missing from the examples |
| **Section 8** | Single-Energy Material Decomposition | One reading in each of the four families, and which constraints make up for the missing second reading |
| **Section 9** | Comparison, Clinical Use, and Discussion | Five methods in six scans of the simplified patient and in the chest of the XCAT patient, which method fits which question, three more scans with scatter, lost counts, and a slow movement, and what changes in a real clinic |
| **Section 10** | Conclusion | The whole path in three equations and one table |
"""

# ╔═╡ 0d3a8c9a-a9a8-4823-abf6-9ebd75b2b9b2
md"""
### Animation 1.2: Where Each Family Solves for the Materials

**How to read the animation.** Every step reads from left to right: the data at the start, one or two calculations (arrows), and the material maps at the end. The orange sheet is the 80 kVp reading, and the teal sheet behind it is the 140 kVp reading. Gray pictures are CT images, and colored pictures are path lengths or maps of one material. They are black where this material is absent.

The XCAT patient is drawn in natural tissue colors, because real tissue is more than a few basis materials. The scanner measures photon counts, and every method in this review estimates material maps from them. **Reconstruction** turns the rays of all scanner angles into an image. The four families differ in where the materials are separated:

- **Projection domain** (step 2) separates the materials in each ray and then reconstructs one map per material.
- **Image domain** (step 3) reconstructs one CT image per reading and then separates the materials in each voxel.
- **One step** (step 4) reconstructs and separates at the same time, directly from all photon counts.
- **Learning-based** (step 5) methods train a network to do the separation. The network can work on the rays, on the images, or inside a one-step method, so this family can follow each of the three routes above.

**Single-energy CT** (step 6) is a type of input and not a fifth family. The scanner provides one reading in place of two, which is less information. Methods of all four families can use it, but only with constraints that restrict the possible answers.

The maps in Animation 1.2 are results of this notebook for the same chest. Step 3 solves the 80 and 140 kVp images directly. In the pictures of the photon counts and the path lengths, each column is one scanner angle and each row is one detector cell. Such a picture is called a **sinogram**. In step 2, two readings per ray give two maps, water and iodine, so the plaque has no map of its own. In step 6, the calcium map at the lower right is empty. One CT number cannot separate calcium from contrast, and the constraint that was used here (the closest pair of materials, Section 8.2) chose contrast.
"""

# ╔═╡ b26e4797-6c1b-4a8d-9f89-31d0735ad23a
md"""
# 3. The Physical Model: One Patient, One Ray

This section answers one question: **if we know what is inside a patient, how many photons does the scanner count?**
The answer is one equation. The methods in this review work backward from counts to materials, some with this equation itself and others with a simpler or learned version of it.

The example is the **simplified patient**, a disk of water with one calcium rod. Section 3.1 follows one ray through the chest of the XCAT patient and then through the simplified patient. Sections 3.2 and 3.3 turn this ray into a number of photons, and Section 3.4 shows why material maps are useful. Each later section starts from the numbers of the section before, so the example grows step by step.
"""

# ╔═╡ d0c1e1d2-8d26-4540-98d2-9129a66d5d9d
md"""
## 3.1 One Patient, Two Descriptions: Points and Rays (Eqs. 1–2)

We want to know which materials are at each **point** of the patient, because this is what a material map shows. The scanner, however, does not measure single points. It measures **rays**, and each ray crosses the whole patient. The same patient therefore needs two descriptions, and each one has its own equation:

| | Question | Quantity | Equation |
| :--- | :--- | :--- | :--- |
| **At one point** | Which materials are here, and how strongly do they attenuate together? | **Volume fraction** ``f_m`` | Eq. (1) |
| **Along one ray** | How much of each material does the ray cross in total? | **Path length** ``A_{im}`` | Eq. (2) |

Both equations are needed. Equation (1) describes what we want to find, and Eq. (2) connects it to what the scanner can measure. The families of methods differ in which description they solve first. Projection-domain methods (Section 4) start with the rays, image-domain methods (Section 5) start with the points, and one-step methods (Section 6) use both at the same time.

Animation 3.1 starts with the ray. The detector cannot tell in which order the tissues came. It only responds to the total amount of each material, which is the path length.

### Animation 3.1: What One Ray Crosses

**How to read the animation.** The orange line is one ray from the tube on the left to the detector on the right. The bar below the patient shows what the ray crosses, in order. A second bar below it sorts the same pieces by basis material and adds up their lengths. Its colors are those of the materials: yellow, blue, brown, and purple. Gray is lung.

Steps 1 and 2 follow one ray through the chest of the XCAT patient. Each tissue is assigned to a basis material, for example muscle to soft tissue. This is already a simplification. Steps 3 and 4 do the same with the simplified patient, the water disk, which is used from here on. In step 4, the 3 cm of the rod are split into 2.85 cm of water and 0.15 cm of calcium. The rod with calcium stands for the plaque, and later rods stand for a vessel with contrast agent and for a fatty liver.
"""

# ╔═╡ fa9f42ab-fc51-4ee3-bc15-943380437e68
md"""
### The Symbols of the Simplified Patient

The simplified patient is `10.15 cm` wide. The rod is `3 cm` wide, and calcium fills 5% of the rod by volume. Water fills the rest. "Calcium" means calcium mineral (hydroxyapatite) in every section, because this is the form of calcium in bone and in plaque.

**At one point: Eq. (1).** The **volume fraction** ``f_m`` is the part of a tiny piece of tissue that material ``m`` fills. Inside the rod, ``f_{\mathrm{Ca}} = 0.05`` and ``f_{\mathrm{w}} = 0.95``. Outside the rod, ``f_{\mathrm{w}} = 1``.
If the volumes of the materials simply add up when they mix, the attenuation of the mixture at a point ``\mathbf{r}`` is the sum of the attenuations of the pure basis materials, weighted by their volume fractions. The attenuation is described by the **linear attenuation coefficient** ``\mu``, in units of 1/cm. It is the fraction of photons that a very thin layer attenuates, per centimeter of its thickness, and it depends on the photon energy ``E``. Adding the materials in this way is a good approximation for many tissues, but not an exact law:

```math
\mu(\mathbf{r}, E) = \sum_{m=1}^{M} f_m(\mathbf{r})\,\mu_m(E) \qquad \text{(Eq. 1)}
```

**Linear or mass attenuation?** Physics tables often list the **mass attenuation coefficient** ``\mu / \rho`` in cm²/g, which is ``\mu`` divided by the density ``\rho`` of the material. The product of the two is the linear attenuation coefficient. For example, calcium mineral has 0.406 cm²/g at 60 keV and a density of 3.18 g/cm³, so ``\mu_{\mathrm{Ca}} = 0.406 \cdot 3.18 = 1.29`` per cm. A CT image shows the linear coefficient, and Eq. (1) needs it too, because ``f_m`` is a fraction of the volume. **In this review, the attenuation ``\mu`` of a material or a voxel always means the linear attenuation coefficient, per cm.**

**Along one ray: Eq. (2).** A ray does not show the fractions at each point. It shows only their total along its line. The **path length** ``A_{im}`` is how many centimeters of pure material ``m`` ray ``i`` crosses in total. In mathematics, a total along a line is called a **line integral**. The ray through the middle of the simplified patient crosses `3 cm` of rod at 5% calcium, which gives ``A_{\mathrm{Ca}} = 0.05 \times 3 = 0.15`` cm. The rest of the `10.15 cm` is water, so ``A_{\mathrm{w}} = 10.0`` cm:

```math
A_{im} = \int_{\mathcal{L}_i} f_m(\mathbf{r})\,\mathrm{d}\ell \qquad \text{(Eq. 2)}
```

!!! info "Math Reminder: Sums and Integrals"
    ``\sum_m`` means "add this up for every material". The integral ``\int_{\mathcal{L}_i} f\,\mathrm{d}\ell`` does the same along a line: cut ray ``i`` into tiny pieces, multiply the length of each piece by the fraction ``f`` found there, and add all pieces. Here ``\mathcal{L}_i`` is the line of ray ``i``.

**How the two equations work together.** The total attenuation of a ray is the attenuation ``\mu`` of Eq. (1), added up along the line of the ray. The attenuation ``\mu_m(E)`` of a pure material is the same at every point, so only the fractions are added up along the line. Their total is the path length of Eq. (2):

```math
\int_{\mathcal{L}_i} \mu(\mathbf{r}, E)\,\mathrm{d}\ell
= \sum_{m=1}^{M} \mu_m(E) \underbrace{\int_{\mathcal{L}_i} f_m(\mathbf{r})\,\mathrm{d}\ell\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}A_{im}}
= \sum_{m=1}^{M} A_{im}\,\mu_m(E)
```

For the ray through the middle at 60 keV, the attenuation is 0.206 per cm for water and 1.292 per cm for calcium. The total is ``10.0 \times 0.206 + 0.15 \times 1.292 = 2.25``. Section 3.2 turns this total into a number of photons.

**All symbols.** The table lists the symbols of this section. The rows from ``S_k(E)`` on belong to the photon counts of Sections 3.2 and 3.3.

| Symbol | Meaning | In Our Example |
| :---: | :--- | :--- |
| ``m`` | Which **basis material** (``M`` materials in the basis set) | Water or calcium |
| ``i`` | Which **ray** (one tube position and one detector cell) | The ray through the middle |
| ``k`` | Which **reading** (``K`` readings in total) | 80 kVp or 140 kVp |
| ``E`` | **Energy** of a photon | 20 to 140 keV |
| ``f_m`` | **Volume fraction**, from 0 to 1 | 0.05 calcium in the rod |
| ``A_{im}`` | **Path length** in cm of pure material | 10.0 cm and 0.15 cm |
| ``\mu_m(E)`` | **Attenuation** of material ``m``, always the linear attenuation coefficient, per cm | 0.206 per cm for water at 60 keV |
| ``S_k(E)`` | Photons **sent** at each energy ``E``, the incident spectrum | 1.5 million per reading, added up over all energies |
| ``\lambda_{ik}`` | Photons **expected** at the detector | 107,826 at 80 kVp |
| ``Y_{ik}`` | Photons **counted** in one real scan | Close to 107,826, different every time |

A CT image shows the attenuation ``\mu`` of a voxel as a **CT number**, ``1000\,(\mu - \mu_{\mathrm{w}}) / \mu_{\mathrm{w}}`` in Hounsfield units (HU), where ``\mu_{\mathrm{w}}`` is the attenuation of water. Water therefore has 0 HU and air has about -1000 HU.
"""

# ╔═╡ 993c4369-7707-4cb1-85a8-4572954f3e77
let
    soft, collagen = BASIS_SETS.soft[2], BASIS_SETS.collagen[2]
    @assert BASIS_SETS.tissues[2] == :blood &&
        collagen.error < 1 &&
        soft.error_same_density < 1
    Markdown.parse(
        """
    ### Basis Materials and the Choice of the Basis Set

    Equation (1) describes a point of the patient as a mixture of ``M`` pure materials. These are the **basis materials**, and together they are the **basis set**. In the simplified patient, this description is exact, because the patient was built from the basis materials. Real tissue is more than a few materials, so Eq. (1) becomes an approximation, and its quality depends on the basis set.

    **What is tissue made of?** [Paternò et al. (2020)](https://doi.org/10.1088/1361-6560/aba7d2) describe every tissue with four basis materials: water, lipid, collagen, and calcium mineral. The reason is simple. Soft tissues, which include muscle, organs, fatty tissue, and body fluids, consist almost completely of water, lipid, and protein. Collagen represents the protein, because it is the most common protein in the body. Bone is calcium mineral in a frame of collagen, with marrow between. The table shows their results for five measured samples, in percent of the mass:

    | Tissue | Water | Lipid | Collagen | Calcium Mineral |
    | :--- | ---: | ---: | ---: | ---: |
    | **Muscle** | 73 | 15 | 12 | 0 |
    | **Liver** | 70 | 14 | 16 | 0 |
    | **Kidney** | 87 | 13 | 0 | 0 |
    | **Fatty tissue** | 22 | 78 | 0 | 0 |
    | **Bone** | 22 | 22 | 19 | 37 |

    Five different tissues are now five mixtures of the same four materials. The values are estimates from X-ray scattering, and other samples of the same tissue gave other values. For example, the water content of the four muscle samples was between 73% and 91%. The kidney also contains protein, although the estimate gives no collagen: chemical measurements found about 18% of its mass ([Yang et al., 2012](https://doi.org/10.1088/0031-9155/57/13/4095), Table A3).

    **One soft tissue material hides the composition.** Published methods often describe all soft tissue with one basis material:

    - **Bone and soft tissue only:** [Sukovic and Clinthorne (2000)](https://doi.org/10.1109/42.896783) and [Zhang et al. (2019)](https://doi.org/10.1002/mp.13489) use these two basis materials. The maps then have no lipid map, so they do not show directly how much lipid a fatty liver contains.
    - **Air, fat, blood, bone, and a contrast agent:** [Mendonça et al. (2014)](https://doi.org/10.1109/tmi.2013.2281719) and [Long and Fessler (2014)](https://doi.org/10.1109/tmi.2014.2320284) show examples with this set. The fat map can show the lipid, but blood stands for all other soft tissue, so the maps do not separate water from protein.

    **It also changes the attenuation.** We calculated one example for this review. Blood was replaced by the mixture of basis materials with the most similar attenuation from 40 to 140 keV. With lipid, muscle as the soft tissue, and calcium mineral, the largest error in this range is **$(@sprintf("%.0f", soft.error)) HU**. The cause is the density: blood has 1.06 g/mL and muscle has 1.05 g/mL. The volume fractions add up to 1, so the soft tissue material cannot become denser. With water, lipid, collagen, and calcium mineral, the error is **below 1 HU**, because more collagen describes the denser tissue. In this mixture, a calcium fraction of $(@sprintf("%.1f", 100 * collagen.fractions[4]))% stands for traces of other elements, such as chlorine, potassium, and iron. The compositions and densities come from [NIST](https://doi.org/10.18434/T4D01F), which lists the values of ICRU Report 44, and the attenuation of each element comes from the [NIST XCOM database](https://doi.org/10.18434/T48G6X).

    **Six basis materials for a contrast-enhanced scan.** The lungs also contain air, and the blood contains iodine after an injection. Together with the four materials of the table, this gives a basis set of air, lipid, water, collagen, calcium, and iodine. Such a set can describe most tissues of the chest.

    **Why not always use six?** A CT scan does not measure six numbers per voxel. Two readings give two equations, and six basis materials are six unknowns. The missing equations have to come from **constraints**, for example that all fractions add up to 1 (Section 5.3) or a list of the materials that can occur together (Section 5.5). A small basis set is easier to solve, and a large basis set is closer to real tissue. Each method in this review chooses a point between the two.
    """,
    )
end

# ╔═╡ 956e5ed8-5093-4bd4-94dc-c2f589cf1b68
md"""
## 3.2 Building the Equation, One Piece at a Time (Eq. 3)

### Animation 3.2: From One Centimeter of Water to the Full Equation

**How to read the animation.** The tube is on the left, the material is in the middle (blue for water, brown for calcium), and the detector is on the right. The height of the orange beam is the **transmission**, the fraction of the photons that the patient does not attenuate, and its final value is written next to the detector. The box at the bottom holds the equation. The piece that a step adds has a gray background.

Step 4 draws three energies as three layers of the beam, so that they can be compared. A real beam has no layers: photons of every energy travel together along the same ray. Step 5 therefore replaces the beam by three plots over the photon energy: the photons that the tube sends (left), the transmission at each energy (middle), and the product of both, the photons that are expected at the detector (right). Every animation can be paused, and its timeline can be dragged to any moment.
"""

# ╔═╡ 6de69738-ef22-4764-b78e-1d595827b598
md"""
!!! info "Math Reminder: Why an Exponential"
    Suppose that ``N_0`` photons enter a material and ``N`` of them reach the depth ``x``. A thin slice of thickness ``\mathrm{d}x`` attenuates the fraction ``\mu\,\mathrm{d}x`` of these photons, so ``N`` changes as ``\frac{\mathrm{d}N}{\mathrm{d}x} = -\mu N``. The function whose slope is proportional to itself is the exponential, so ``N(x) = N_0\,e^{-\mu x}``. This is the **Beer–Lambert law**. The transmission is ``N / N_0 = e^{-\mu x}``. Here ``\exp[u]`` is another way to write ``e^u``.

!!! info "Math Reminder: Why the Exponents Add"
    Water transmits the fraction ``e^{-A_{\mathrm{w}}\mu_{\mathrm{w}}}`` of the photons, and calcium transmits the fraction ``e^{-A_{\mathrm{Ca}}\mu_{\mathrm{Ca}}}`` of the remaining photons. The two transmissions multiply, and ``e^{-a}\,e^{-b} = e^{-(a+b)}``.

!!! info "Physics Reminder: The Two Causes of Attenuation"
    In the **photoelectric effect**, an atom absorbs the photon. This effect is strong at low energies and in heavy elements such as calcium and iodine, and it falls roughly as ``1/E^3``. In **Compton scattering**, an electron deflects the photon, and this effect changes little with energy. The attenuation of every material is nearly a sum of these two curves, unless it has a sudden jump, called a K-edge (Section 4.4). Section 4.5 shows what follows from this.

The five steps together give the equation that this review builds on:

```math
\underbrace{\lambda_{ik}\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{expected count}} = \underbrace{\sum_{E}\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{all energies}}\; \underbrace{S_k(E)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{photons sent}}\; \underbrace{\exp\!\left[-\sum_{m=1}^{M} A_{im}\,\mu_m(E)\right]\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{transmission}} \qquad \text{(Eq. 3)}
```

Read from left to right: the expected count of unscattered photons is what the tube sends, times the transmission, added up over all energies. A larger attenuation ``\mu_m`` or a longer path length ``A_{im}`` means a lower transmission.
The tube and the detector are combined in ``S_k(E)``, which therefore means photons that would be counted if no patient were there.

## 3.3 One Ray in the Scanner (Eqs. 3 and 4)

### Animation 3.3: Equation (3) on the Scanner

**How to read the animation.** The tube is on the left, the simplified patient is in the middle, and the detector is on the right. The thin orange line is the ray, and the orange detector cell counts its photons. The equation below the scanner belongs to this ray, and the number of each term is written below it. Water is blue, calcium is brown, and the 80 kVp beam and its photons are orange. Every orange dot is one simulated photon. A photon that is attenuated flashes in the color of the material that absorbed or scattered it.
"""

# ╔═╡ 521629c4-fbd6-436f-bccf-dc06f8c40f3a
md"""
**Before we go backward.** Equation (3) starts with a known patient and gives the count. A real scan is the reverse: the count is measured, and the water and calcium are unknown. Section 4 solves this reverse problem. Four questions show what it needs:

1. **What do we compare the count with?** We compare it with the number of photons sent. A ray that passes beside the patient measures this number. Its path lengths are 0, and ``e^0 = 1``, so all `1,500,000` photons arrive. The ray through the patient has `107,826` photons, so its transmission is 7.2%.
2. **Is one count enough?** One count is not enough for two unknowns. A patient with more calcium and less water can give the same `107,826` photons. A second scan at 140 kVp crosses the same water and calcium but gives a different count, `230,969`. This is a second equation for the same two unknowns.
3. **Can we use one attenuation value for the whole beam?** One value is only an approximation. In step 4 of Animation 3.2, the transmission is 1% at 30 keV and 11% at 60 keV. The beam loses more of its low-energy photons, so its average energy rises on the way through the patient. This is called **beam hardening**. Section 4 keeps every energy in the equation. Section 5 uses one value for each material and image, and a part of this effect remains there as an error.
4. **Is the measured count exact?** The count is random. Equation (3) gives the average count, and one real scan gives a count ``Y_{ik}`` that scatters around this average:

```math
Y_{ik} \sim \operatorname{Poisson}(\lambda_{ik}) \qquad \text{(Eq. 4)}
```

!!! info "Math Reminder: Random Counts"
    The symbol ``\sim`` means "is drawn at random from". For an average of ``\lambda``, the probability of counting ``Y`` photons is ``\lambda^Y e^{-\lambda} / Y!``. A Poisson count typically differs from the average by about ``\sqrt{\lambda}``. This typical difference is called the **standard deviation**. For our ray, ``\sqrt{107{,}826} \approx 330`` photons, or 0.3%. More photons make the relative error smaller.

**How a real scanner differs.** Animation 3.3 and Eqs. (3) and (4) describe an ideal scanner. Four things differ from a real one:

- **The distances are shorter.** The tube and the detector are drawn close to the patient, so that everything fits in the picture. The transmission of the ray stays the same, because it depends only on the materials that the ray crosses.
- **Scattered photons never reach the detector.** In the animation, a scattered photon is simply lost. In a real scanner, some scattered photons change direction and still hit a detector cell. This cell then counts photons that do not belong to its ray, so the patient seems to attenuate less than it does. Section 9.4 tests this effect.
- **The detector counts perfectly.** In our simulation, each photon that reaches the detector adds exactly 1 to the count. A real photon-counting detector does not count photons directly. It counts electrical pulses ([Chen et al., 2026](https://doi.org/10.1002/mp.70586)). A photon creates a small electric charge in the detector, and the charge becomes a pulse. The pulse is counted if it is higher than a threshold, and further thresholds sort the pulses by height into energy bins. The height is an estimate of the photon energy and can be wrong. The charge of one photon can spread over neighboring detector cells (**charge sharing**), and two photons that arrive close together can look like one (**pulse pileup**). One photon can therefore be counted twice, in the wrong bin, or not at all. Section 4.4 tests photons in the wrong bin, and Section 9.4 tests lost counts.
- **Most dual-energy scanners do not count at all.** They have an **energy-integrating detector**, which adds up the energy of the photons. A photon of 100 keV then adds about twice as much to the signal as a photon of 50 keV. Our scans at 80 and 140 kVp use the ideal counting detector instead, so that Eqs. (3) and (4) apply to every example.

**Can we still use Eqs. (3) and (4) for real detectors?** Yes, as approximations. Equation (3) keeps its form when ``S_k(E)`` includes the detector. For an energy-integrating detector, for example, ``S_k(E)`` gives more weight to photons of high energy. For Eq. (4), each measurement can be divided by the ratio of its variance (the square of the standard deviation) to its average, which is 1 for a Poisson count. In a simulated photon-counting scanner with charge sharing and corrected pileup, this ratio was between 0.99 and 1.17 in the four energy bins, so the noise was already close to Eq. (4) ([Black et al., 2026](https://doi.org/10.48550/arXiv.2612.14353), preprint). The approximation is weakest for the rays with the fewest photons.

## 3.4 Why We Want Material Maps (Eq. 5)

A CT number mixes everything in a voxel into one value. A material map ``\hat{f}_m`` shows how much of one material is there. The hat on a symbol means "estimated from the scan". Animation 3.4 shows the difference with the simplified patient, which now receives an iodine contrast agent. A second `3 cm` rod, which stands for a blood vessel, holds `12 mg/mL` of iodine.

**What we call contrast.** An injected contrast agent is always diluted in blood. In this review, the material **contrast** is therefore not pure iodine but water with `40 mg/mL` of iodine. A rod with `12 mg/mL` is then 30% contrast and 70% water, so its contrast fraction is 0.30.

**From a fraction to an amount.** The concentration of a material is its volume fraction times the density of the pure material. Pure calcium mineral has `3,180 mg/mL`. The calcium rod is the same as before, so its calcium fraction of 0.05 means `159 mg/mL`.

### Animation 3.4: One CT Number, Two Materials

**How to read the animation.** The iodine rod is always on the left, and the calcium rod is always on the right.

- **Step 1:** the gray picture is the CT image at `100 keV`. Both rods have nearly the same gray (134 and 138 HU), so this image alone does not tell them apart.
- **Step 2:** the three colored pictures are the maps of water (blue), calcium (copper), and contrast (purple). In this ideal simulation, each rod appears in its own map. The attenuation of each pure material is written below its map. Each map is multiplied by this number, and the gray picture on the far right is the sum of the three products.
- **Step 3:** the energy falls from `100` to `40 keV`. The three maps do not change, but the gray picture does. The attenuation of contrast at `40 keV` is 4.7 times that at `100 keV`. The part that iodine adds to the water grows more than tenfold, so the left rod becomes much brighter than the right one.
- **Step 4:** water takes the place of the contrast. The left rod disappears from the gray picture, which is now a virtual non-contrast image.
"""

# ╔═╡ 5bd724c7-80f2-4f3f-9db6-f4abf38c812e
md"""
**What Animation 3.4 shows.** At `100 keV`, the gray image cannot tell the two rods apart, but the maps can. The same three maps also give other images, for example at another energy or without the contrast agent.

**From maps to other images.** The sums in steps 2 to 4 are Equation (1), applied to the maps at a chosen energy ``E_0``:

```math
\hat{\mu}(\mathbf{r}, E_0) = \sum_{m=1}^{M} \hat{f}_m(\mathbf{r})\,\mu_m(E_0) \qquad \text{(Eq. 5)}
```

The result is called a **virtual monoenergetic image (VMI)**, as in step 3. If the contrast agent is replaced by the same volume of water or blood, the result is a **virtual non-contrast image**, as in step 4. Errors in the maps carry over into both images.

**What the maps are used for.** The map is often the result itself, because many diseases change what tissue is made of or how much contrast agent it takes up.

| Use | Example |
| :--- | :--- |
| **Detect disease** | Urate deposits in [gout](https://doi.org/10.1093/rheumatology/kez180), or [bone marrow edema](https://doi.org/10.1016/j.ejrad.2017.08.005) that becomes visible after calcium is removed |
| **Characterize a finding** | Iodine in a [renal mass](https://doi.org/10.2214/AJR.10.5541), which helps to separate an enhancing mass from a cyst |
| **Measure composition** | Water, lipid, protein, and calcium in [coronary plaque](https://doi.org/10.1007/s10554-020-01961-y), so far in a simulation study |
| **Plan treatment** | Tissue properties that set the range of [proton and ion beams](https://doi.org/10.1088/1361-6560/acabfa) |
| **Make other images** | Virtual monoenergetic and virtual non-contrast images (Eq. 5) |

**The benefit depends on the disease and the scan.** Dual-energy CT detects established gout well, but its sensitivity is lower in the first weeks of the disease ([Gamala et al., 2019](https://doi.org/10.1093/rheumatology/kez180)). In the lung, an iodine map can show reduced perfusion without any embolism: it did in 40 of 67 patients with COVID-19 and in 21 of 79 patients with other pneumonias ([Le Berre et al., 2021](https://doi.org/10.1186/s13244-021-00972-0)). An iodine map alone therefore does not name the cause. For liver fat without contrast agent, a water–fat map from two energies agreed less well with the reference than the ordinary CT number ([Kramer et al., 2017](https://doi.org/10.2214/AJR.16.16565)). Each use therefore needs its own evidence, which Section 9 will discuss.
"""

# ╔═╡ 104f7520-2406-4a13-8dd7-c870dd917961
md"""
## 3.5 Shared Settings

| Setting | Value in Every Section |
| :--- | :--- |
| **Simplified patient** | `10.15 cm` water disk with a `3 cm` calcium rod (5% mineral by volume, `159 mg/mL`) |
| **After contrast injection** | The same patient with a second `3 cm` rod that holds `12 mg/mL` of iodine |
| **More than three materials in the patient** | The same patient with a third `3 cm` rod of fatty tissue: 50% lipid, 46% water, and 4% contrast, which is `1.6 mg/mL` of iodine (used in a table of Section 4.5 and in the patient from Section 5.3 on) |
| **Photons per ray** | 3 million without a patient, summed over all readings |
| **Two spectra** | 80 kVp and 140 kVp with 0.6 mm tin, 1.5 million photons each |
| **Photon counting** | 140 kVp, four energy bins, ideal detector |

Every rod is an ideal mixture of pure materials. The attenuation of each element comes from the [NIST XCOM database](https://doi.org/10.18434/T48G6X), and the attenuation of a pure material is the sum over its elements. `scripts/generate_data.jl` creates the data of the simplified patient, and `scripts/generate_chest.jl` creates the chest of the XCAT patient (6 million photons per ray and spectrum).

### How Other Papers Write the Same Quantities

Papers use different variables for the same patient. Under the assumption of Eq. (1), the quantities below convert to ``f_m`` and ``A_{im}``, where ``\rho_m`` is the density of pure material ``m``.

| In the Literature | In Our Symbols | Example |
| :--- | :--- | :--- |
| **Concentration or mass density** | ``\rho_m f_m`` | [Mory et al. (2018)](https://doi.org/10.1088/1361-6560/aaeaf2) |
| **Mass fraction** | ``\rho_m f_m / \sum_n \rho_n f_n`` | [Liu et al. (2009)](https://doi.org/10.1118/1.3097632) |
| **Area density of a ray** | ``\rho_m A_{im}``, used with the mass attenuation coefficient ``\mu_m / \rho_m`` | Calibration in g/cm² |
| **Photoelectric and Compton parts** | An approximate change of the basis set: two parts of attenuation in place of two materials | [Alvarez and Macovski (1976)](https://doi.org/10.1088/0031-9155/21/5/002) |
"""

# ╔═╡ 5ec39947-5012-4750-beb3-5fa7ecf283fc
md"""
## 3.6 What Comes Next: One Example and One Focus Paper per Section

Section 3 went from the patient to the photon counts. The next sections go back from the counts to the materials. The table shows what each section knows at the start, what it asks, and what it finds for the simplified patient:

| Section | What Is Known | Question | Answer for the Simplified Patient |
| :--- | :--- | :--- | :--- |
| **3** | The patient | How many photons are counted? | `107,826` at 80 kVp and `230,969` at 140 kVp |
| **4** | The two counts of each ray | How much water and calcium did the ray cross? | `10.0 cm` and `0.15 cm` |
| **5** | Two CT images | What is inside each voxel? | 0.96 water and 0.047 calcium (true 0.95 and 0.05), later also 0.30 contrast and 0.45 lipid (true 0.30 and 0.50) |
| **6** | All counts of the scan | Can the maps be found in one step? | 0.05 calcium, 0.29 contrast (true 0.30), and 0.48 lipid (true 0.50), without shared rays |
| **7** | The same data and many examples | Can a network learn the solving step? | 0.05 calcium, 0.30 contrast, and 0.55 lipid (true 0.50), but wrong maps for a material that was missing from the examples |
| **8** | Only one count per ray | What can still be found? | 0.05 calcium without contrast agent. With contrast agent, calcium and iodine can no longer be told apart |

Many papers exist for each family. Each section therefore works through one focus paper, rewritten in the symbols of this section, and cites other papers where they add something. Section 5 uses two focus papers. Section 7 uses three, because a network can solve the rays, solve the voxels, or work inside a one-step method (step 5 of Animation 1.2).

| Section | Focus Paper | What We Take, in Our Symbols | Why This Paper |
| :--- | :--- | :--- | :--- |
| **4** | [Roessl and Proksa (2007)](https://doi.org/10.1088/0031-9155/52/15/020) | Find the path lengths ``A_{im}`` of each ray from its counts ``Y_{ik}`` | The same step works for any number of readings, and it allows a contrast agent with a K-edge as a third material |
| **5** | [Mendonça et al. (2014)](https://doi.org/10.1109/tmi.2013.2281719) | Find ``f_m`` in each voxel from two CT images at single photon energies, with fractions that add up to 1 | The paper already uses volume fractions, and allows more than three materials in the image, with at most three per voxel |
| **5** | [Niu et al. (2014)](https://doi.org/10.1118/1.4866386) | Solve all voxels together from two kVp images, with the noise of the images and the neighbors | The paper shows how to reduce the noise that every direct solution has |
| **6** | [Long and Fessler (2014)](https://doi.org/10.1109/tmi.2014.2320284) | Find all maps ``f_m`` directly from all counts ``Y_{ik}``, with at most three materials per voxel | The paper uses volume fractions and the nonlinear model of Eqs. (1) to (4), and compares its result with Mendonça's method |
| **7** | [Zimmerman et al. (2020)](https://doi.org/10.1002/mp.13946), [Zhang et al. (2019)](https://doi.org/10.1002/mp.13489), [Fang et al. (2021)](https://doi.org/10.1088/1361-6560/ac0afd) | Learn part of the solution from data | One paper for each of the three routes |
| **8** | [Xue et al. (2021)](https://doi.org/10.1109/tmi.2021.3051416) | Find ``f_m`` from one kVp image, with fractions that add up to 1 and few materials per voxel | The paper uses volume fractions with a single spectrum |

!!! tip "Section 3 Checkpoint"
    - **The patient is described by ``f_m``**, the volume fraction of each material at each point.
    - **A ray sees only the totals ``A_{im}``**, the centimeters of each material along its line.
    - **Equation (3) turns these totals into a count.** For our ray, 10.0 cm of water and 0.15 cm of calcium give 107,826 photons at 80 kVp and 230,969 at 140 kVp.
    - **Next:** Section 4 receives only these two counts and has to find the 10.0 cm and the 0.15 cm.
"""

# ╔═╡ c84255be-08c3-400e-9013-b49dab048a8d
md"""
# 4. Projection-Domain Decomposition: Solve Each Ray First

Section 3 went from the patient to the counts. This section goes back: **from the two counts of one ray to the water and calcium that the ray crossed.** Every ray is solved in this way, and the images are reconstructed afterward.

The example is the ray through the middle of the simplified patient. Of the 1,500,000 photons sent at each voltage, the detector counted 107,826 (7.2%) at 80 kVp and 230,969 (15.4%) at 140 kVp. The ray crossed 10.0 cm of water and 0.15 cm of calcium, but we pretend not to know this.

## 4.1 The Example: One Ray, Solved (Eqs. 6–7)

### Animation 4.1: Which Patient Has These Two Transmissions?

**How to read the animation.** The patient is the one from before the contrast injection. The upper picture sends the beam through an estimate of the patient, with the tube on the left and the detector on the right. As in Animation 3.2, the height of the beam is the transmission. The lower plot is not a picture of the patient. **Each dot in the plot is one estimate**: its horizontal position is the water, and its vertical position is the calcium in that estimate. The estimates with the right transmission at 80 kVp form the orange line, and those with the right transmission at 140 kVp form the teal line. In step 5, the green dot marks the point where the two lines cross. This is the answer.
"""

# ╔═╡ d1de58c9-c26b-469b-a337-db460d31d697
md"""
**What Animation 4.1 shows.** Many mixtures of water and calcium have the right transmission at one voltage, but only one mixture has the right transmission at both. This is why the second reading is needed.

**The lines in symbols.** In Section 3, the patient was known, so ``\lambda_{ik}`` was one number: the average count behind this patient. Now the path lengths are unknown, and we try many of them. We write ``\lambda_{ik}(A_{i\mathrm{w}},\, A_{i\mathrm{Ca}})`` for the count that Eq. (3) gives for the path lengths in the parentheses. The equation is the same, but its input is now an estimate and not the true patient. An estimate is on line ``k`` if this count equals the measured count ``Y_{ik}``. Two readings give two equations:

```math
\lambda_{ik}(A_{i\mathrm{w}},\, A_{i\mathrm{Ca}}) = Y_{ik} \qquad \text{for } \underbrace{k = 1\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{80 kVp}} \text{ and } \underbrace{k = 2\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{140 kVp}} \qquad \text{(Eq. 6)}
```

The index ``k`` stands for the spectrum ``S_k(E)`` of the reading. The two equations contain the same water and calcium but different spectra. If both spectra were the same, the two lines would be the same, and they would not cross in one point.

!!! info "Math Reminder: Two Equations, Two Unknowns"
    One equation with two unknowns has a whole line of solutions. In step 3 of Animation 4.1, water is traded for calcium along the orange line, and the transmission is always 7.2%. A second equation gives a second line, and the solution is the point where the lines cross. For this reason, two materials need two readings, or in general ``K \ge M``, unless a constraint removes the other solutions.

**From counts to log-attenuation.** The count falls exponentially when the patient has more material, and this is hard to reverse directly. The logarithm removes the exponential. The **log-attenuation** ``p_{ik}`` grows almost in proportion to the centimeters of material, so a simple formula can turn it back into centimeters (Section 4.2). Divide the count by the photons sent, ``\lambda_{0k} = \sum_E S_k(E)``, which gives the transmission, and take the negative logarithm:

```math
p_{ik} = -\ln\!\left(\frac{Y_{ik}}{\lambda_{0k}}\right) \qquad \text{(Eq. 7)}
```

For our ray, ``-\ln(0.0719) = 2.63`` at 80 kVp and ``-\ln(0.154) = 1.87`` at 140 kVp. The two values belong to the same ray. They differ only because the two spectra differ. A larger ``p`` means stronger attenuation.

!!! info "Math Reminder: The Logarithm"
    The logarithm undoes the exponential: ``-\ln(e^{-x}) = x``. With a single photon energy, ``p`` would be exactly ``A_{\mathrm{w}}\mu_{\mathrm{w}} + A_{\mathrm{Ca}}\mu_{\mathrm{Ca}}``, a straight-line equation. With many energies the lines bend slightly, because the beam hardens.
"""

# ╔═╡ c811ad4e-8dbd-4b12-add8-5ed708e4dd4f
md"""
### Animation 4.2: Every Ray, Then the Maps

The scanner measures many rays at every angle, and each ray is solved in the same way.

**How to read the animation.** On the left, the tube and the detector turn around the patient. The upper row belongs to water (blue) and the lower row to calcium (brown). The solved rays of one angle form one column of the two pictures in the middle, which are called **sinograms**. All columns together give the two maps on the right. The orange detector cell on the left and the orange points in the middle belong to the same ray.
"""

# ╔═╡ a239435a-3ed6-4727-80d8-78e98f117739
md"""
!!! info "Math Reminder: Reconstructing an Image"
    Each solved ray is a line integral (Eq. 2). **Filtered backprojection** finds the image that has these totals: it sharpens every column, then smears each value back along its ray and adds up all angles. One angle does not show where along the ray the material is. All angles together do.

**What Animation 4.2 shows.** Solving the rays one by one gives one map of water and one map of calcium. The maps of this simulation show no visible beam hardening, because Eq. (3) already includes all energies when each ray is solved. In a real scan, some of it can stay because of scatter (Section 9.4), an error in the assumed spectrum (Section 9.1), or a tissue that the two chosen materials do not describe exactly (Section 4.5).

**Focus paper.** [Roessl and Proksa (2007)](https://doi.org/10.1088/0031-9155/52/15/020) find the amounts ``A_{im}`` along one ray that best explain its photon counts ``Y_{ik}``. They simulate a photon-counting scanner with eight energy bins and separate a contrast agent from calcified plaque in a coronary artery, which look alike in their conventional CT image. We take their solving step, which is Eq. (9) below, and use it first for the simplest case, two readings and two materials. The idea to solve rays before the image is reconstructed comes from [Alvarez and Macovski (1976)](https://doi.org/10.1088/0031-9155/21/5/002), who also described the most likely answer and its noise limit for two readings.
"""

# ╔═╡ e939fa0f-36b1-4c80-bf9d-8b7178b15e43
md"""
## 4.2 Two Ways to Find the Crossing (Eqs. 8–9)

Animation 4.1 found the crossing by trying many estimates. A scanner measures millions of rays, so it needs a faster way. There are two common options. They do the same job, so a scanner needs only one of them:

| | Option 1: Calibration Formula (Eq. 8) | Option 2: Physics Model (Eq. 9) |
| :--- | :--- | :--- |
| **Idea** | Measure known plates, and fit a formula from the readings to the centimeters | Search for the path lengths that make the measured counts most likely |
| **Needs** | Scans of known plates | The spectrum and the response of the detector |
| **Where the energy is** | Hidden in the fitted numbers, which belong to one pair of spectra | Written out as ``S_k(E)`` and ``\mu_m(E)`` for every energy |
| **Advantage** | Fast, and the spectrum does not have to be known | Includes the noise of each reading |
| **Risk** | Not tested beyond the plates | An error in the spectrum becomes an error in the answer |

Animation 4.3 shows how a formula is made and compares it with the physics model for one ray.

### Animation 4.3: Where a Calibration Formula Comes From

**How to read the animation.** The upper picture shows the scan of one calcium plate (brown) behind water (blue), and the reading at 80 kVp is written next to the detector. In the plot below, the horizontal position is the reading, and the vertical position is the calcium. Each brown dot is one known plate. The dashed line is the formula, and the solid line in step 4 is the physics model (Eq. 3).

The water is always `10 cm` here, so one reading is enough to find the calcium. With unknown water, the formula uses both readings in the same way.
"""

# ╔═╡ 5d8679a7-0e9a-48df-81bf-d59677ddd7e1
md"""
**What Animation 4.3 shows.** The formula works between the calibration plates (step 3). Beyond them (step 4), the dashed straight line reads `0.75 cm` of calcium as `0.69 cm`, because the true relation, the solid line, bends upward. A formula with more terms can follow the bend, but it has not been tested beyond the plates. The physics model stays exact here because the simulation uses the same spectrum. In a real scanner, an error in the assumed spectrum also affects the physics model.

The dashed line belongs to 80 kVp only. At 140 kVp, the same plates give other readings, so they need another line.

**Option 1: the calibration formula.** Scan plates of water and calcium with known thickness first, and record the readings at both voltages. Then fit a formula that turns the log-attenuation of both readings directly into centimeters. The numbers ``c`` are chosen so that the formula agrees with the calibration plates:

```math
\hat{A}_{im} = c_{m,0} + c_{m,1}\,{\underbrace{p_{i1}\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{80 kVp}}} + c_{m,2}\,{\underbrace{p_{i2}\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{140 kVp}}} + c_{m,3}\,p_{i1}^2 + \dots \qquad \text{(Eq. 8)}
```

**Equation (8) depends on the energy, although it contains no ``E``.** The readings ``p_{i1}`` and ``p_{i2}`` come from two different spectra, and the numbers ``c`` belong to this pair of spectra. Another tube voltage or another filter needs a new calibration.

!!! info "Math Reminder: Where the Energy Hides"
    Suppose that each reading had a single photon energy, ``E_1`` and ``E_2``. Each log-attenuation is then a straight-line equation:

    ```math
    p_{i1} = A_{i\mathrm{w}}\,\mu_{\mathrm{w}}(E_1) + A_{i\mathrm{Ca}}\,\mu_{\mathrm{Ca}}(E_1), \qquad p_{i2} = A_{i\mathrm{w}}\,\mu_{\mathrm{w}}(E_2) + A_{i\mathrm{Ca}}\,\mu_{\mathrm{Ca}}(E_2)
    ```

    Solving these two equations for the water gives

    ```math
    A_{i\mathrm{w}} = \frac{\mu_{\mathrm{Ca}}(E_2)\,p_{i1} - \mu_{\mathrm{Ca}}(E_1)\,p_{i2}}{\mu_{\mathrm{w}}(E_1)\,\mu_{\mathrm{Ca}}(E_2) - \mu_{\mathrm{w}}(E_2)\,\mu_{\mathrm{Ca}}(E_1)}
    ```

    The numbers in front of ``p_{i1}`` and ``p_{i2}`` are the numbers ``c``. They contain only the attenuation of the two materials at the two energies. If ``E_1`` and ``E_2`` were the same, the denominator would be 0, and there would be no answer. With full spectra, this simple solution is only approximate. The numbers ``c`` are therefore fitted, and the squared terms follow the bend from beam hardening.

**Option 2: the physics model (focus paper).** This option uses Eq. (3) itself, so it needs no fitted formula. Write ``\mathbf{A}_i`` for the list of all path lengths of ray ``i``, here water and calcium. Try path lengths in Eq. (3), compare the expected counts ``\lambda_{ik}`` with the measured counts ``Y_{ik}``, and keep the path lengths that make the measured counts most likely:

```math
\hat{\mathbf{A}}_i = \arg\min_{\mathbf{A}_i}\; \sum_{k=1}^{K}\Big[\lambda_{ik}(\mathbf{A}_i) - Y_{ik}\ln \lambda_{ik}(\mathbf{A}_i)\Big] \qquad \text{(Eq. 9)}
```

**Which symbols have a hat?** The hat marks the answer that is found from the scan, ``\hat{\mathbf{A}}_i``. Without a hat, ``\mathbf{A}_i`` stands for any path lengths that we try. The expected count ``\lambda_{ik}(\mathbf{A}_i)`` has no hat either, because Eq. (3) calculates it from these path lengths. Only ``Y_{ik}`` is measured.

The energy enters through the expected count, which is Eq. (3) for the spectrum of reading ``k``:

```math
\lambda_{ik}(\mathbf{A}_i) = \sum_{E} \underbrace{S_k(E)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{spectrum of reading } k} \exp\!\Big[-\sum_{m=1}^{M} A_{im} \underbrace{\mu_m(E)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{attenuation at } E}\Big]
```

!!! info "Math Reminder: Finding a Minimum"
    ``\arg\min`` means "the input that gives the smallest value". The negative logarithm of the Poisson probability in Section 3.3 is ``\lambda - Y \ln \lambda`` plus a number that does not depend on the path lengths. In Eq. (4), the readings are independent, so their probabilities multiply and the logarithms add up. The smallest sum therefore makes the measured counts most likely. The slope of one bracket with respect to ``\lambda`` is ``1 - Y/\lambda``. If photons were counted, it is negative below ``Y``, zero at ``\lambda = Y``, and positive above ``Y``. The minimum is therefore where the expected counts equal the measured counts, which is the crossing in Animation 4.1. The computer finds it in a few iterations. We use Newton's method, and Roessl and Proksa use a different search (Nelder-Mead) for the same minimum.

In a real photon-counting detector, charge sharing and pulse pileup connect the readings of a ray, so Eq. (9) is an approximation there.

With more readings than materials, the lines no longer cross in a single point. Equation (9) then finds the path lengths that make the counts most likely, and bins with more photons have more influence. If a reading counts no photon at all, the slope of its bracket is 1 for every ``\lambda``, so it pushes the expected count toward zero. If too few other readings of the ray contain photons, the path lengths then grow without limit unless they are restricted.

**Every detector cell needs its own measurement.** A shaped filter in the beam makes the spectrum different for rays through the center and through the edge of the patient, and neighboring cells do not respond in exactly the same way. A small error of one cell repeats at every angle of the scanner and becomes a **ring** in the image. The separation of the materials amplifies this error, as it amplifies noise (Section 4.3). Photon-counting studies therefore measure plates or step wedges with every cell and adjust its model ([Schmidt et al., 2017](https://doi.org/10.1109/tmi.2017.2696338), [Mechlem et al., 2018](https://doi.org/10.1109/tmi.2017.2726687)).

## 4.3 How Sure Is the Answer? (Eq. 10)

Counts are random (Eq. 4). If the same patient is scanned again, the detector counts a few hundred photons more or fewer. The two lines of Animation 4.1 then shift a little, and the crossing moves with them.

### Animation 4.4: The Same Patient, a Different Answer Every Time

**How to read the animation.** In steps 1 and 2, the two beams on the left show one repetition of the scan, and the plot on the right shows its answer. The orange and teal lines are those of Animation 4.1, enlarged around the crossing. Each green dot is the answer of one scan. In steps 2 and 3, the shaded **bands** show where each line lands in 95% of the scans. Step 3 compares two scanners: the left plot uses two tube voltages with very different spectra, and the right plot uses one tube with two detector layers, which have similar spectra.
"""

# ╔═╡ a722b34a-434d-4764-b4a9-8e643bfd2e1e
md"""
**What Animation 4.4 shows.** A count is random, so each line is only known to within its band. The answer must agree with both readings, so about nine of ten green dots lie where the two bands overlap. In step 2, the bands cross at a clear angle, and the overlap is small. In step 3, the bands of the similar spectra are almost parallel. They overlap over a long distance, and the cloud is long.

The cloud is tilted from the upper left to the lower right. If a scan finds too much water, it finds too little calcium, because the total attenuation still has to fit the counts.

The similar spectra come from one tube and a detector with two layers. The front layer absorbs more of the low energies, and the back layer receives the rest. The two tube voltages differ more, also because the tin filter in the 140 kVp beam attenuates mostly the low energies. Without a patient, both systems count the same number of photons in this comparison. This is not the same patient dose.

**Equation (10) calculates the size of the cloud.** Two things determine it: the width of the bands and the difference between their slopes.

**1. The width comes from the counts.** A Poisson count typically differs from its average by ``\sqrt{\lambda}`` (Eq. 4). At 80 kVp, this is 328 of 107,826 photons, or 0.3%. The logarithm of Eq. (7) turns this relative error, ``1/\sqrt{\lambda}``, into the error of ``p``. More photons make the bands narrower.

**2. The slopes come from the spectra.** The table shows how much ``p`` rises for one more centimeter of each material. This is the average attenuation ``\bar{\mu}`` of the material:

| Reading | One More cm of Water | One More cm of Calcium | Calcium Compared with Water |
| :--- | :---: | :---: | :---: |
| **80 kVp** | ``\bar{\mu}_{\mathrm{w},1} = 0.223`` | ``\bar{\mu}_{\mathrm{Ca},1} = 1.80`` | 8.1 times |
| **140 kVp** | ``\bar{\mu}_{\mathrm{w},2} = 0.175`` | ``\bar{\mu}_{\mathrm{Ca},2} = 0.726`` | 4.2 times |

One centimeter of calcium attenuates like 8.1 cm of water at 80 kVp, but only like 4.2 cm at 140 kVp. This difference separates the two materials. If both numbers were the same, the bands would be parallel.

**The energy is inside ``\bar{\mu}``.** It is the average of ``\mu_m(E)`` over the photons that reach the detector:

```math
\bar{\mu}_{m,k} = \sum_E \underbrace{\frac{S_k(E)\,\exp\!\big[-\sum_n A_n\,\mu_n(E)\big]}{\lambda_k}\rule[-1.2em]{0pt}{1.2em}}_{\rule{0pt}{1.2em}\text{share of the arriving photons with energy } E}\; \mu_m(E)
```

Another tube voltage or filter changes the shares, so it also changes ``\bar{\mu}`` and the noise.

**The noise is the first part divided by the second.** For the water of one ray, without the index ``i``:

```math
\operatorname{sd}(\hat{A}_{\mathrm{w}}) \approx \frac{\overbrace{\sqrt{\bar{\mu}_{\mathrm{Ca},2}^2/\lambda_1 + \bar{\mu}_{\mathrm{Ca},1}^2/\lambda_2}\rule[-0.7em]{0pt}{2.8em}}^{\text{random errors of the two counts}\rule[-0.5em]{0pt}{0.5em}}}{\underbrace{\big|\,\bar{\mu}_{\mathrm{w},1}\,\bar{\mu}_{\mathrm{Ca},2} - \bar{\mu}_{\mathrm{w},2}\,\bar{\mu}_{\mathrm{Ca},1}\big|\rule[-0.8em]{0pt}{2.1em}}_{\rule{0pt}{1.2em}\text{difference between the two spectra}}} \qquad \text{(Eq. 10)}
```

Here, ``\operatorname{sd}`` is the standard deviation, the typical error of the answer. The fraction is the one from "Where the Energy Hides" (Section 4.2), with the random error ``1/\sqrt{\lambda_k}`` in place of each reading ``p_k``. The two errors are independent and sometimes cancel, so their squares are added. For calcium, w and Ca are exchanged in the top part.

**The two scanners in Eq. (10).** The numbers of the two plots in step 3 are:

| Scanner | Top: Random Errors | Bottom: Difference | Noise of Water |
| :--- | :---: | :---: | :---: |
| **80 and 140 kVp** | 0.00435 | 0.153 | 0.00435 / 0.153 = 0.028 cm |
| **Two detector layers** | 0.00434 | 0.0526 | 0.00434 / 0.0526 = 0.083 cm |

The top is almost the same for both scanners. The bottom makes the difference: it is about three times smaller for the similar spectra, so the noise is about three times larger. The noise of calcium is `0.05 mm` with the two tube voltages and `0.13 mm` with the two layers.

!!! info "Optional: More Than Two Readings or Materials"
    The idea stays the same, but the fraction becomes a calculation with tables of numbers (matrices), which a computer does:

    ```math
    \operatorname{Cov}(\hat{\mathbf{A}}_i) \approx \big(\,\bar{\boldsymbol{\mu}}_i^\top\, \operatorname{diag}(\boldsymbol{\lambda}_i)\; \bar{\boldsymbol{\mu}}_i\big)^{-1}
    ```

    The table ``\bar{\boldsymbol{\mu}}_i`` holds the average attenuations, as in the table above, with one row for each reading. The symbol ``^\top`` exchanges its rows and columns, and ``\operatorname{diag}(\boldsymbol{\lambda}_i)`` is a table with the expected counts on its diagonal and zeros elsewhere. The inverse takes the place of the division. The result ``\operatorname{Cov}`` is called the covariance matrix. The square roots of its diagonal are the standard deviations, and its other entries state how two errors change together. For two readings and two materials, this is exactly Eq. (10). Where the rest of this section has more bins or materials, the computer uses this form. The meaning is the same: random errors divided by the difference between the spectra.

**The lowest possible noise.** With Eq. (10), two scanners can be compared before anyone is scanned. The equation is also a limit. A method is **unbiased** if it is right on average. An unbiased method that solves each ray alone cannot have less noise than Eq. (10). This limit is called the **Cramér-Rao lower bound**.

**Formula or physics model?** The two options of Section 4.2 also differ in noise when there are more readings than materials. We tested this with an ideal photon-counting detector that sorts the photons into four energy bins (split at 50, 65, and 85 keV). The calcium noise of the linear formula was `3.4` times the lowest possible value (Eq. 10 in its matrix form), and that of a polynomial (Eq. 8 with powers up to 3) was `3.1` times. Both formulas were fitted without regard to the noise, so bins with few photons received too much weight. The physics model (Eq. 9) gives each bin the right weight and reached the lowest value. This comparison used 20,000 simulated scans of a thicker ray with 25 cm of water and 0.4 cm of calcium. [Alvarez (2011)](https://doi.org/10.1118/1.3570658) reported a faster method whose noise was also at or close to the lowest value in simulations.

## 4.4 A Third Material Needs More Energy Bins

After the contrast injection of Animation 3.4, the ray through the middle of the simplified patient crosses three materials: water, calcium, and iodine. Are two readings and two basis materials still enough? The answer depends on the question.

**For the attenuation, two materials are often a good approximation.** We solved this ray for water and calcium only, although it also contains iodine. The two path lengths still give its log-attenuation within `0.6%` at every energy from 40 to 140 keV (calculated for this review, without noise). This agrees with the experience in tissue. [Alvarez and Macovski (1976)](https://doi.org/10.1088/0031-9155/21/5/002) described the measured attenuation of body materials with two functions of energy, and the largest error from 30 to 200 keV was below 1%.

**For the amounts, two materials are not enough.** The ray really crosses `0.15 cm` of calcium. We only allowed water and calcium as answers, however, so the attenuation of the iodine has to be explained by these two. It is counted as extra calcium and a little extra water. The answer is then `0.48 cm` of calcium, about three times too much. The table compares the real ray with this answer, and with the answer for water and contrast:

| Path Length (cm) | Water | Calcium | Contrast |
| :--- | :---: | :---: | :---: |
| **What the ray really crosses** | 9.10 | 0.15 | 0.90 |
| **Answer with water and calcium** | 9.17 | 0.48 | Not allowed |
| **Answer with water and contrast** | 9.03 | Not allowed | 1.33 |

All three rows have nearly the same attenuation, but only the first row has the right amounts. To find three separate amounts, we need a third reading, as in this section, or a constraint, as in Section 5.3.

A third basis material also has a price. [Grönberg et al. (2022)](https://doi.org/10.48550/arXiv.2208.05362) describe the number of basis functions as a trade-off: a further one can add information, but it nearly always adds noise.

**What makes iodine different?** In the diagnostic energy range, here 20 to 140 keV, the attenuation of water and calcium falls smoothly with energy. Calcium also has a sudden jump, but at `4 keV`, far below this range. The jump of iodine lies inside the range: its attenuation jumps up at `33.2 keV`, the **K-edge**. A photon-counting detector sorts photons by their estimated energy and can place bins on both sides of the jump. The detector in this example is ideal, so every photon is counted once and in the right bin. Our four bins are 20 to 33.2, 33.2 to 50, 50 to 70, and 70 to 140 keV. Equation (9) stays the same, now with ``M = 3`` materials and ``K = 4`` bins.

### Animation 4.5: How Four Bins Recognize Iodine

**How to read the animation.** The left plot shows the attenuation of the pure materials over the photon energy: iodine (purple), calcium (brown), and water (blue). Each number of its vertical scale is ten times the number below. Diluted iodine has its jump at the same energy. The shaded areas are the four bins. The right plot has one bar per bin for a ray through both rods. The gray part of a bar is the log-attenuation of water and calcium, and the purple part is what the iodine adds. During the animation, the iodine rises from 0 to 12 mg/mL.
"""

# ╔═╡ e7cf2087-f981-415b-a6a5-5841f738f906
md"""
**What Animation 4.5 shows.** In the right plot, the purple part is largest in bin 2, just above the jump. More calcium or more water would add the most to bin 1, so the pattern across the four bins tells the materials apart.

**Do the four bins give the right amounts?** We test this in the computer. The same ray is scanned 1,000 times, each time with new random noise. Every scan is solved for water, calcium, and contrast with Eq. (9):

| Path Length (cm) | Water | Calcium | Contrast |
| :--- | :---: | :---: | :---: |
| **What the ray really crosses** | 9.10 | 0.15 | 0.90 |
| **Average answer of 1,000 scans** | 9.10 | 0.15 | 0.90 |
| **Random error of one scan** | ± 0.03 | ± 0.03 | ± 0.07 |

**On average, the answer is right.** Two readings gave 0.48 cm of calcium for this ray. Four bins give the real 0.15 cm, and they need no constraint.

**One single scan is not exact.** The last row is the standard deviation of the 1,000 answers. The matrix form of Eq. (10) predicts nearly the same values without any simulation.

**The same error in mg/mL of iodine.** The 0.90 cm of contrast fill 30% of the 3 cm rod. Pure contrast has 40 mg/mL of iodine, so the rod has 12 mg/mL. In the same way, the error of 0.07 cm is an error of 0.9 mg/mL. One ray therefore gives `12 ± 0.9 mg/mL`. We call the 0.9 mg/mL the **iodine noise**. The next tests use it as a score: a lower value is better.

**How the focus paper differs.** Roessl and Proksa use eight bins, and their three parts are the photoelectric effect, the Compton effect, and gadolinium. They choose gadolinium because its jump is at `50.2 keV`, where more photons are left behind a patient. We keep the iodine of the simplified patient, which is the more common contrast agent in CT but the harder case for this method.

!!! info "Why Patient Size Matters"
    A larger patient attenuates almost all photons near `33.2 keV`, so the bins around the jump become nearly empty. With `30 cm` of water in place of `10 cm`, the standard deviation grows from `0.9` to about `23 mg/mL`, which is larger than the `12 mg/mL` in the rod. This is the random error of one ray. A higher dose reduces it. An average over many rays also reduces it, but behind `30 cm` of water most rays have no photon at all in the lowest bin, and a ray that is solved alone then also has a **bias**, an error of the average (Section 6.6). Other options are a contrast agent with a jump at a higher energy, such as the gadolinium of Roessl and Proksa, or the constraint of Section 5: the volume fractions in every voxel add up to 1.
"""

# ╔═╡ a94e6b13-2f58-4c07-8d3a-71b5c0e9d842
md"""
## 4.5 How Many Materials Can Energy Separate?

Four bins are four readings. Can they find four materials? The number of readings alone is not enough. A third material can be found only if no other amounts of water and calcium look the same to the detector.

The test is a **swap**. Patient A has a third material in the ray. Patient B does not have this material, but has slightly different amounts of water and calcium in its place. If the detector counts the same photons in every bin, it cannot tell the two patients apart.

### Animation 4.6: Can Water and Calcium Replace a Third Material?

**How to read the animation.** The upper beam goes through patient A and the lower beam through patient B. The third material of patient A is yellow or purple. Below the beams, each pair of bars compares the photons in one energy bin: the dark bar is patient A, and the white bar is patient B. Two bars count as the same if they differ by less than their noise. Steps 1 and 2 swap the lipid (yellow), and steps 3 and 4 swap the contrast (purple).
"""

# ╔═╡ 27e27478-2e16-4842-a2a0-9438f992d941
md"""
## 4.6 When This Route Is Harder to Use

The two lines of Animation 4.1 can be combined directly if both beams crossed **the same centimeters of water and calcium**. In symbols, both equations of Eq. (6) must contain the same ``A_{im}``. Whether this is true depends on the scanner.

### Animation 4.7: Did Both Beams Cross the Same Centimeters?

**How to read the animation.** The three steps are three scanners: two tubes, one tube with fast voltage switching, and one tube with two detector layers. On the left, each beam crosses the patient in the scanner. On the right, everything that the beam crosses is laid flat, in the same order, with the shrinking beam of Animation 3.2. The upper beam on the right is the low-energy reading (orange), and the lower beam is the high-energy reading (teal). The centimeters of water and calcium are written below each beam, so the two readings can be compared.
"""

# ╔═╡ 55716d23-6bf4-4c04-a812-beee099a40f9
md"""
The table lists the common scanner types ([McCollough et al., 2020](https://doi.org/10.1002/mp.14157)):

| Scanner | Same Line, As Measured? | Solve Each Ray? |
| :--- | :---: | :--- |
| **Dual-layer** | Yes | Yes |
| **Photon-counting** | Yes | Yes |
| **Fast voltage switching** | Nearly | Yes, after interpolation between neighboring angles |
| **Two scans in a row** | Only if both scans follow the same path and nothing moves | Yes, under the same condition |
| **Dual-source** | No | Possible after the data of both tubes are interpolated to the same lines. Other choices are solving the images (Section 5) or one step (Section 6) |
| **Split filter** (two halves of one beam with different filters) | No | Not directly. Common choices are solving the images (Section 5) or one step (Section 6) |
| **Single-energy** | Only one reading | Only with constraints (Section 8) |

**Different lines do not rule out this method.** The table describes the lines as they are measured. Processing can bring the two readings together afterward. For dual-source CT, [Yu and McCollough (2014)](https://patents.google.com/patent/US8705822B2/en) describe in a patent how the helical data of both tubes are interpolated to the same table positions, aligned with each other (registered), and then solved before the reconstruction. An interpolated reading is an estimate, so small differences can remain at edges, in small structures, or when the patient moves. [Maaß et al. (2011)](https://doi.org/10.1118/1.3533686) noted that combining rays that coincide only roughly generally reduces the image quality. They also noted that a dual-source helical scan cannot measure even such rays, that the processing of the manufacturers is not public, and that it was probably mostly image-based at that time. Task Group 291 states that methods that solve each ray cannot be used with dual-source scanners, because the low and high energies are not measured along the same line at the same table position and time. This is true for the data as measured. The interpolation in the patent brings the table positions together, but not the times. The type of scanner alone therefore does not tell which method was used.

The example in this section uses the 80 and 140 kVp spectra as if both followed the same line. A dual-source scanner does not measure such data directly. Its second tube reaches the angle of the first tube about a quarter of a rotation later, and in a helical scan the table has moved by then ([Yu et al., 2011](https://doi.org/10.1118/1.3658568)). The simulation also has no scatter and an ideal detector, so real errors are larger. Section 9.4 adds both.

### The Papers of This Section

| Paper | What It Adds, in Our Symbols |
| :--- | :--- |
| **[Roessl and Proksa (2007)](https://doi.org/10.1088/0031-9155/52/15/020)**, focus paper | Finds ``\mathbf{A}_i`` from the counts of eight energy bins by maximum likelihood (Eq. 9), with gadolinium as the K-edge material. Tested in a simulation with an ideal detector |
| **[Alvarez and Macovski (1976)](https://doi.org/10.1088/0031-9155/21/5/002)** | Introduced the idea of solving each ray first, with photoelectric and Compton parts in place of two materials. A formula fitted to known samples predicts the two readings, and Newton's method finds the answer |
| **[Schlomka et al. (2008)](https://doi.org/10.1088/0031-9155/53/15/002)** | Separated iodine and gadolinium in an experiment with a photon-counting detector |
| **[Alvarez (2011)](https://doi.org/10.1118/1.3570658)** | A linear first estimate, then a correction from a table that was measured with a step phantom. In simulations, the noise was at or close to the limit of Eq. (10). Also tests direct formulas such as Eq. (8) |
| **[Wu et al. (2016)](https://doi.org/10.1088/0031-9155/61/10/3749)** | Combines several formulas such as Eq. (8), each for a few energy bins, so that the noise is low. Close to the limit of Eq. (10) in simulations, and also tested with a phantom |

!!! tip "Section 4 Checkpoint"
    - **Two counts became two path lengths.** From 107,826 and 230,969 photons we found 10.0 cm of water and 0.15 cm of calcium.
    - **The answer is where two lines cross.** Spectra that differ more make the crossing sharper.
    - **Energy generally separates two materials, and one more for each K-edge inside the detected spectrum if there are enough readings.** Any further basis material needs a constraint, which is an assumption about the patient.
    - **Next:** in dual-source CT the two readings are measured along different lines, so one ray does not give a crossing without further processing. Section 5 reconstructs two CT images first and solves the same simplified patient voxel by voxel.
"""

# ╔═╡ 13806cb2-7a9e-4526-a4a2-edda20330d5d
md"""
# 5. Image-Domain Decomposition: Reconstruct First, Then Solve Each Voxel

Section 4 solved each ray and then reconstructed the maps. This section changes the order: **each scan is first reconstructed into its own CT image, and then every voxel is solved.** The two scans no longer need to share a ray. They only need to show the same voxel.

The section is one path with five stops. Each stop solves the simplified patient, shows what still goes wrong, and adds one idea to fix it. Two images give only two numbers per voxel, so most of these ideas are **constraints**: they restrict which answers are allowed, and they are based on assumptions about the patient.

| Stop | New Idea | What It Solves | What Still Goes Wrong |
| :--- | :--- | :--- | :--- |
| **5.2 Two materials** | Two images give two fractions | Water and calcium | Iodine is misread as calcium |
| **5.3 Three materials** | All fractions add up to 1 | Water, calcium, and contrast | The contrast is too low, and a voxel with a fourth material, such as lipid, gets a wrong answer |
| **5.4 From kVp to keV** | Use images at one photon energy | The contrast value | A fourth material still gets a wrong answer |
| **5.5 Mendonça's list** | Each voxel picks its own three materials | Five materials in the image, at most three per voxel | The maps are noisy |
| **5.6 Niu's iteration** | Neighboring voxels help each other | Most of the noise | Small, faint details can be smoothed away |

**Focus papers.** [Mendonça et al. (2014)](https://doi.org/10.1109/tmi.2013.2281719) find the volume fractions ``f_m`` from two images at single photon energies (keV). The image can hold more than three materials, and each voxel at most three. [Niu et al. (2014)](https://doi.org/10.1118/1.4866386) reduce the noise of maps that are solved directly from two CT images at different tube voltages (kVp). Both are written here in the symbols of Section 3.

## 5.1 From Two Images to One Dot (Eq. 11)

### Animation 5.1: Every Voxel Is a Dot

**How to read the animation.** The two gray pictures on the left are the CT images of the patient from before the contrast injection, at 80 kVp (orange title, top) and at 140 kVp (teal title, bottom). In step 1, the small white square marks the same voxel in both. Next to each image are the CT number of this voxel in HU and the attenuation ``\mu`` that follows from it. In the plot on the right, the voxel is one dot. Its horizontal position is its attenuation at 80 kVp, and its vertical position is its attenuation at 140 kVp. Step 2 adds the dots of all voxels. Step 3 circles the five groups of dots one after the other, and the square in the CT images moves to the place where the voxels of this group lie.
"""

# ╔═╡ 8ccc779e-6b15-4920-a723-dde072adda85
md"""
The plot on the right of Animation 5.1 is not a picture of the patient. It shows **what** is in a voxel and not **where** the voxel is. The rest of this section works in this plot.

**What the five groups are (step 3).** Three groups are compact, because all of their voxels have the same content: pure air, pure water, and the inside of the rod with 95% water and 5% calcium. Noise spreads the dots of a group a little. The other two groups are long, because their voxels lie on an edge and contain two materials. This is the **partial volume effect**, which every CT image has, because its voxels have a finite size. A voxel at the edge of the body is part air and part water, so its dot lies between air and water. A voxel at the edge of the rod is part water and part rod, so its dot lies between water and rod. The position on the way shows how much of each side is in the voxel.

**From HU to attenuation.** A scanner shows its images in HU, but the equations of this review add attenuation. Each CT number is therefore converted once, with the attenuation of water ``\mu_{\mathrm{w},k}`` in image ``k``:

```math
\mu_k = \mu_{\mathrm{w},k} \left(1 + \frac{\mathrm{HU}_k}{1000}\right)
```

For example, the calcium rod has 364 HU at 80 kVp, and water has 0.2276 per cm in this image. The rod therefore has ``0.2276 \cdot 1.364 = 0.3104`` per cm. This step changes only the scale of the axes. On the new scale, an empty voxel has the value 0, and every material in the voxel adds its own part. **All images in this section stay in HU, and all plots and equations use ``\mu``.**

Section 3 defined a mixture by the volume fractions ``f_m``. The attenuation of a voxel is then the sum of its materials, weighted by these fractions. This holds in each of the two images:

```math
\mu_k = \sum_m f_m\, \mu_{m,k}, \qquad k = 1, 2 \qquad \text{(Eq. 11)}
```

| Symbol | Meaning | Where It Comes From |
| :---: | :--- | :--- |
| ``\mu_k`` | Attenuation of this voxel in image ``k`` | Measured: the CT number, converted as above |
| ``\mu_{m,k}`` | Attenuation of pure material ``m`` in image ``k`` | Known: an average over the spectrum of image ``k``, see below |
| ``f_m`` | Volume fraction of material ``m`` in this voxel | Unknown |

**The energy is inside ``\mu_{m,k}``.** A kVp image contains many photon energies, so the value of a pure material has to be an average. We take the average over the photons that are left behind 10 cm of water:

```math
\mu_{m,k} = \frac{\sum_E S_k(E)\, e^{-10\,\mu_{\mathrm{w}}(E)}\; \mu_m(E)}{\sum_E S_k(E)\, e^{-10\,\mu_{\mathrm{w}}(E)}}
```

| Pure Material | ``k = 1`` (80 kVp) | ``k = 2`` (140 kVp) |
| :--- | :---: | :---: |
| **Water** | 0.2276 per cm | 0.1752 per cm |
| **Calcium** | 1.939 per cm | 0.7328 per cm |

**Equation (11) for the calcium rod.** The rod holds 95% water and 5% calcium. At 80 kVp, Eq. (11) gives ``0.95 \cdot 0.2276 + 0.05 \cdot 1.939 = 0.3132`` per cm. The CT image gives 0.3104 per cm, which is 1% lower. A part of this difference comes from beam hardening, as explained next. The image also contains noise.

**The kVp images were corrected for water, but only approximately for everything else.** Before the reconstruction, each log-attenuation was converted to the thickness of water that would cause it. This correction treats every ray as if it had crossed only water. In our simulation, the average of plain water stays within about 1 HU of 0, because the spectrum is known exactly. In a real scan, the spectrum is known less well, so an error can remain in water, too. Iodine and calcium harden the beam in a different way than water, so a part of their beam hardening usually remains. Section 5.3 shows how large this error is for the iodine rod.

**Compared with Section 4.** Equation (3) kept every energy and is **nonlinear**, so its lines are curved. Equation (11) uses one attenuation value per material and image and is **linear**, so everything becomes a straight line. The equations are simpler, but they are an approximation: the spectrum of the beam changes along its way through the patient, and one value cannot follow it.

## 5.2 Two Materials (Eq. 12)

### Animation 5.2: Fill the Voxel

Picture a voxel as a glass box. We want to know what is in the box, but we only have its attenuation in two images. So we take an empty box and fill it until it has the same attenuation as the rod in both images.

**How to read the animation.** The glass box on the upper left is the voxel that we fill. The gray CT images below it show the measured rod, marked by a white square, with its CT number in HU and its attenuation ``\mu``. The plot on the right is that of Animation 5.1, with a gauge along each axis: the gauge at the bottom is ``\mu`` at 80 kVp (orange), and the gauge on the left is ``\mu`` at 140 kVp (teal). The black mark on each gauge is the measured value. The blue arrow adds water, and the brown arrow adds calcium.

| In the Animation | In Eq. (11) |
| :--- | :--- |
| **Lower gauge** | The attenuation ``\mu_1`` of our voxel at 80 kVp. It starts at 0, the empty box |
| **Left gauge** | The attenuation ``\mu_2`` of the same voxel at 140 kVp |
| **Black marks** | The measured ``\mu_1`` and ``\mu_2`` of the rod. Both gauges have to reach their mark |
| **An arrow** | One term of the sum, ``f_m\, \mu_{m,k}``: to the right for ``k = 1`` and up for ``k = 2`` |
| **Direction of an arrow** | The material. Water adds 1.3 times as much at 80 kVp as at 140 kVp, and calcium adds 2.6 times as much |
| **Length of an arrow** | The amount. A longer arrow means a larger fraction ``f_m`` |
"""

# ╔═╡ 6d6d9407-d1d0-42e0-89e8-8b1c0ab0685e
md"""
In step 3, the brown arrow starts at the tip of the blue one, so the two arrows add up on each gauge. **Each gauge is Eq. (11) for one image**, with these numbers for the calcium rod:

| Attenuation (per cm) | 80 kVp (to the Right) | 140 kVp (Up) |
| :--- | :---: | :---: |
| **Blue arrow**, ``f_{\mathrm{w}}\, \mu_{\mathrm{w},k}`` | 0.2188 | 0.1684 |
| **Brown arrow**, ``f_{\mathrm{Ca}}\, \mu_{\mathrm{Ca},k}`` | 0.0916 | 0.0346 |
| **Sum** = measured ``\mu_k`` | 0.3104 | 0.2030 |

**An arrow divided by the arrow of a full box is the volume fraction.** A box full of water has 0.2276 per cm at 80 kVp, so the water fraction is ``0.2188 / 0.2276 = 0.96``. A box full of calcium would have 1.939 per cm, so the calcium fraction is ``0.0916 / 1.939 = 0.047``. The 140 kVp column gives the same two fractions.

**How do we find these arrows?** One image is not enough, because many mixtures of water and calcium reach the first mark. Only one of them reaches both marks. With ``m`` equal to water and calcium, Eq. (11) is two equations with two unknowns, and the solution can be written down directly:

```math
\hat{f}_{\mathrm{w}} = \frac{\mu_1\, \mu_{\mathrm{Ca},2} - \mu_2\, \mu_{\mathrm{Ca},1}}{\mu_{\mathrm{w},1}\, \mu_{\mathrm{Ca},2} - \mu_{\mathrm{w},2}\, \mu_{\mathrm{Ca},1}}, \qquad
\hat{f}_{\mathrm{Ca}} = \frac{\mu_2\, \mu_{\mathrm{w},1} - \mu_1\, \mu_{\mathrm{w},2}}{\mu_{\mathrm{w},1}\, \mu_{\mathrm{Ca},2} - \mu_{\mathrm{w},2}\, \mu_{\mathrm{Ca},1}} \qquad \text{(Eq. 12)}
```

The hat has the same meaning as in Section 4.2: the fractions are estimated from the scan. For the calcium rod, the calcium fraction is

```math
\hat{f}_{\mathrm{Ca}} = \frac{0.2030 \cdot 0.2276 - 0.3104 \cdot 0.1752}{0.2276 \cdot 0.7328 - 0.1752 \cdot 1.939} = \frac{-0.00818}{-0.1729} = 0.047
```

The true values are 0.95 water and 0.05 calcium, and the scan gives 0.96 and 0.047. Small errors like these are expected. Equation (11) is only an approximation, and every scan contains **quantum noise**, because the photon counts are random (Eq. 4). A real scan adds further errors, for example from scatter, movement, and the detector, so its result can be less accurate than in this simple simulation. Section 4 found `0.15 cm` of calcium along a ray that crosses `3 cm` of rod, which is the same amount: ``0.15 / 3 = 0.05``.

!!! info "Math Reminder: Two Equations, Two Unknowns"
    Multiply the first equation by ``\mu_{\mathrm{Ca},2}`` and the second by ``\mu_{\mathrm{Ca},1}``, then subtract. Calcium cancels, and only ``f_{\mathrm{w}}`` is left. The denominator is close to zero when both materials change in the same way between the images. The two arrows are then nearly parallel, and a small error in the dot changes the two lengths a lot. This is the same problem as the two nearly parallel bands in Animation 4.4, and the denominator has the same form as the bottom part of Eq. (10).

**What goes wrong (step 5 of Animation 5.2).** After the contrast injection, we solve the iodine rod in the same way, with water and calcium. There is no calcium in this rod:

| Iodine Rod | Water | Contrast | Calcium | Sum |
| :--- | :---: | :---: | :---: | :---: |
| **True content** | 0.70 | 0.30 | 0 | 1.00 |
| **Answer with water and calcium** | 0.79 | Not allowed | 0.094 | 0.88 |

The calcium is false, but the two arrows still reach both marks, so the two images alone do not show the mistake. Section 4.4 had the same problem and solved it with more energy bins. Here we still have only two images, but the last column contains a clue: **the two fractions add up to 0.88 and not to 1.** The box is still 12% empty, although it already has the attenuation of the rod in both images.

## 5.3 Three Materials (Eq. 13)

A voxel is full. If its materials keep their volume when they mix, then their fractions add up to 1. This assumption is called **volume conservation**, and the equation that follows from it is the **sum-to-one constraint**. Long and Fessler (Section 6) and Xue et al. (Sections 5.6 and 8) use the same name. Mendonça et al. describe the assumption as an **ideal solution**. The constraint is a third equation without a third scan. It measures nothing new, but it removes every answer in which the voxel is partly empty or overfull.

### Animation 5.3: Three Pure Voxels Make a Triangle

The axes are the same as in Animation 5.2. Now we start with a box that is already full. We may only swap one material for another, so the box always stays full. The three corners are a box full of water, a box full of contrast, and a box full of calcium.

**How to read the animation.** The box on the left shows what is in the voxel, and the dot in the triangle on the right shows the attenuation of this voxel in the two images. The corners are marked with small boxes: water (blue), contrast (purple), and calcium (brown). In step 1, the CT number of each full box is converted to ``\mu``, and the two values of ``\mu`` give the place of its corner. The real triangle is very thin. From step 3 on, it is therefore drawn stretched, without the axes, so that its inside is visible. Step 5 solves the iodine rod. Step 6 solves a new rod at the top of the patient, which contains lipid, a material that has no corner in this triangle. In both steps, the gray CT images on the lower left mark the rod.
"""

# ╔═╡ 243a5eb5-8f73-47e4-bee0-bfd70c52996e
md"""
Call the three chosen materials ``a``, ``b``, and ``c``, here water, contrast, and calcium. Three equations now give three fractions:

```math
f_a\, \mu_{a,k} + f_b\, \mu_{b,k} + f_c\, \mu_{c,k} = \mu_k \quad (k = 1, 2), \qquad f_a + f_b + f_c = 1 \qquad \text{(Eq. 13)}
```

For the iodine rod, the solution is 0.738 water, 0.255 contrast, and 0.007 calcium. Each fraction times the attenuation of its pure material gives one part of the measured value:

| Iodine Rod | Water | Contrast | Calcium | Sum |
| :--- | :---: | :---: | :---: | :---: |
| **Attenuation at 80 kVp** (per cm) | 0.1679 | 0.1794 | 0.0143 | 0.3616 |
| **Attenuation at 140 kVp** (per cm) | 0.1292 | 0.0723 | 0.0054 | 0.2069 |
| **Volume fraction** | 0.738 | 0.255 | 0.007 | 1.000 |

The first two sums are the measured values, and the last sum is the sum-to-one constraint.

The solution also has a simple picture. The three pure voxels are the corners of a triangle, and every full voxel lies somewhere between them. **Each fraction is the area opposite its corner, divided by the area of the whole triangle.** In step 4, each area has the color of its material. To see why, move the dot onto a corner: the part opposite this corner then fills the whole triangle, and the voxel is full of this one material. A dot inside the triangle is a mixture of all three. A dot outside gives a negative fraction, which no real mixture has.

The corner for contrast is the diluted contrast agent of Section 3.4, water with `40 mg/mL` of iodine. Mendonça et al. also use a diluted contrast agent. The iodine rod has `12 mg/mL`, which is a contrast fraction of 0.30.

**Did the third equation help?** The table compares the true fractions with the averages over each rod:

| Volume Fraction | True | Two Materials | Three Materials |
| :--- | :---: | :---: | :---: |
| **Calcium in the calcium rod** | 0.05 | 0.047 | 0.054 |
| **Contrast in the iodine rod** | 0.30 | Not allowed | 0.25 |
| **Calcium in the iodine rod** (false) | 0 | 0.094 | 0.007 |

The false calcium is almost gone, and the contrast appears.

**The sum-to-one constraint is only as good as volume conservation.** This assumption is reasonable for many mixtures of soft tissue, lipid, and diluted contrast agent, but volumes do not always add up. [Liu et al. (2009)](https://doi.org/10.1118/1.3097632) use the conservation of mass in its place.

**What goes wrong.** Two problems are left: the contrast is too low, and a voxel can contain a material that we did not include.

**Problem 1: the contrast is 15% too low (step 5).** The method finds 0.255, and the true value is 0.30. This error comes mainly from beam hardening: when we repeat the noise-free simulation with a single energy per scan, the contrast is 0.30.

**Problem 2: what if the voxel contains a fourth material (step 6)?** So far, the patient held only water, calcium, and contrast, and these are also the three materials that we solve for. A real body contains more. The most common example is **lipid**, the main part of fatty tissue (Section 3.1). To test what happens, we add a third rod at the top of the patient, the **fatty rod**. It stands for a fatty liver after a contrast injection, and half of it is lipid. We still solve for water, contrast, and calcium only, as if we did not know about the lipid:

| Fatty Rod | Lipid | Water | Contrast | Calcium | Sum |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **True content** | 0.50 | 0.46 | 0.04 | 0 | 1.00 |
| **Answer with water, contrast, and calcium** | Not allowed | 0.93 | 0.09 | -0.02 | 1.00 |

The answer is wrong for every material, and a negative amount of calcium is impossible. The reason is the place of the dot. Lipid attenuates less than water, and contrast attenuates more. In this rod, the two effects nearly cancel at 80 kVp: the rod has 0.2278 per cm and water has 0.2276 per cm, so the rod is almost invisible in this image. At 140 kVp, the effect of the lipid is larger, and the rod has 0.1710 per cm, less than water with 0.1752 per cm. Contrast and calcium can only raise the attenuation above that of water. No mixture of the three materials can therefore describe this rod, and its dot lies outside the triangle.

The negative fraction is a useful warning: it shows that a material is missing. It does not show which one.

**Why not simply add lipid now?** We can try it. We take the same kVp images and solve Eq. (13) with lipid, water, and contrast. The fatty rod is then almost correct, with 0.49 lipid (true: 0.50). But the iodine rod, which contains no lipid, gets a wrong answer:

| Iodine Rod | Lipid | Water | Contrast | Sum |
| :--- | :---: | :---: | :---: | :---: |
| **True content** | 0 | 0.70 | 0.30 | 1.00 |
| **Answer from the kVp images** | -0.15 | 0.88 | 0.27 | 1.00 |

This is Problem 1 again. Beam hardening makes the attenuation of the iodine rod about 2% too low at 80 kVp: it has 0.362 per cm, and Eq. (11) expects 0.370 per cm. Lipid and water have similar attenuation, so their corners lie close together and the triangle is thin. In a thin triangle, a small shift of the dot changes the fractions a lot. Here, a shift of 2% becomes a lipid error of 15% of the volume.

The two problems are therefore connected, and we solve them in this order:

1. **Section 5.4** reduces the beam hardening of the contrast agent with keV images, so that the dot of the iodine rod lies where Eq. (11) expects it.
2. **Section 5.5** then allows more than three materials **in the image**. We add lipid and air, and the list could be longer. **One voxel still holds at most three.** The method chooses these three by checking whether the dot of the voxel lies inside a triangle, so the dots and the corners have to be in the right place first.

## 5.4 From kVp to keV (Eq. 14)

**The goal of this section** is a pair of images in which each material has one fixed attenuation value. We need them before Section 5.5 adds lipid, or any number of other materials, to the image. Each voxel still holds at most three of them.

An 80 kVp image is not an image at 80 keV. The tube sends photons of many energies, up to 80 keV, and the mixture changes on the way through the patient. Equation (11) needs **one** attenuation value per material, and a kVp image does not have one.

In the triangle, this means that the corners are not fixed. Step 1 of the next animation puts the same contrast agent behind more and more water and shows what happens to its corner.

### Animation 5.4: One Value per Material

**How to read the animation.** Each step has its own picture.

- **Step 1:** the beam at the top crosses more and more water before it reaches the contrast agent. The two plots below show the triangle of Animation 5.3. The axes are again the attenuation in the two images. In the left plot (kVp images), the purple corner of the contrast moves. In the right plot (keV images), it stays in its place.
- **Step 2:** the two colored pictures are the maps of water (blue, top) and contrast (purple, bottom).
- **Step 3:** the upper row is one equation. The water map times a number **plus** the contrast map times a number gives the gray image on the right. The plot below shows where the two numbers come from: they are the attenuation of water (blue) and of contrast (purple) at the chosen energy. The vertical line moves from 40 to 140 keV and stops at 70 and at 140 keV, the two energies that we use. The two maps never change. Only the two numbers and the image change.
- **Step 4:** the bars compare the result from kVp images (light gray) and from keV images (dark gray) with the true value (green).
"""

# ╔═╡ f3e882a8-b7fc-4416-b780-ccb8228ab515
md"""
**Step 1 shows the problem in numbers.** At 80 kVp, the contrast agent has 0.738 per cm at the surface and 0.660 per cm behind 20 cm of water, although it is the same material. Water stays in its place, because this calculation assumes an exact correction for water. The table of Section 5.1 can give only one value per material, so it is wrong at most depths.

Step 2 of Animation 5.4 is the method of Section 4, now with contrast in place of calcium. Step 3 is Eq. (5), used at two photon energies ``E_1`` and ``E_2``. We use 70 and 140 keV. Mendonça et al. use this pair in their noise test, and Long and Fessler (Section 6) use it in their own version of the method:

```math
\mu_k = \hat{f}_{\mathrm{w}}\, \mu_{\mathrm{w}}(E_k) + \hat{f}_{\mathrm{con}}\, \mu_{\mathrm{con}}(E_k), \qquad E_1 = 70\ \text{keV}, \quad E_2 = 140\ \text{keV} \qquad \text{(Eq. 14)}
```

These are the virtual monoenergetic images of Section 3.4. The corners of the triangle become simpler too: ``\mu_{m,k}`` is now the value ``\mu_m(E_k)`` from a physics table, and no average is needed. For the true content of the iodine rod, 0.70 water and 0.30 contrast, Eq. (14) gives ``0.70 \cdot 0.1928 + 0.30 \cdot 0.3919 = 0.253`` per cm at 70 keV. The scan also gives 0.253 per cm. The 70 keV image in step 3 shows it as 310 HU.

**Every keV image needs both maps.** The water map does not belong to one energy and the contrast map to the other. The same two maps give an image at 40, 70, 100, 140 keV, or any other energy in this range, and only the two numbers in front of them change. At 40 keV, contrast attenuates 4.3 times as much as water, so the iodine rod is very bright. At 140 keV, it is only 1.2 times as much, so the rod is almost as gray as water.

Step 2 solves each ray without the sum-to-one constraint, so ``\hat{f}_{\mathrm{w}}`` and ``\hat{f}_{\mathrm{con}}`` do not have to add up to 1. In the calcium rod, their sum is 1.07. The dot of this rod therefore lies off the line between water and contrast, and Eq. (13) can still find calcium in the keV images.

**Is this circular?** It looks like it: we want a material decomposition, and to make the keV images we already need one. But the two decompositions have different jobs:

| | First Decomposition (Step 2) | Second Decomposition (Eq. 13) |
| :--- | :--- | :--- |
| **Where** | In each ray, before reconstruction (Section 4) | In each voxel, after reconstruction (Section 5) |
| **Basis materials** | Always two: water and contrast | Always at most three in one voxel. The list of Section 5.5 only allows more than three in the whole image |
| **Extra constraint** | None | Sum-to-one |
| **Its job** | Use the known spectrum to reduce beam hardening | Find out what is in the voxel |
| **Its result** | Two maps, combined into two keV images | The material maps that we want |

The first decomposition does not have to name the right materials. It only has to describe the **attenuation** well, and two basis materials do this well for most tissues (Section 4.5). For example, the fatty rod contains lipid, which is not in the pair of water and contrast. Its two maps therefore do not show its true content, but the CT numbers of the rod in the two keV images are within 3 HU of the true values. The second decomposition starts from these images. With lipid, water, and contrast, it finds 0.45 lipid (true: 0.50).

The first step adds no new information. Two readings go in, and two keV images come out. It matters because the spectrum can be included in each ray, but not in a finished kVp image, where each voxel is crossed by many rays with different beam hardening. The third material still comes from the sum-to-one constraint. An error of the first step also stays in the keV images, as the calcium rod shows next.

**Did the keV images help?** We solve Eq. (13) twice, once for each kind of image, and average over each rod:

| Volume Fraction | True | From kVp Images | From keV Images |
| :--- | :---: | :---: | :---: |
| **Contrast in the iodine rod** | 0.30 | 0.25 | 0.30 |
| **Calcium in the calcium rod** | 0.05 | 0.054 | 0.040 |
| **Contrast in the calcium rod** (false) | 0 | -0.02 | 0.05 |

**What it solves, and what it does not (step 4).** The contrast is now correct, because water and contrast are the two materials of the maps. Calcium is neither of them, so two maps cannot describe it fully: the calcium is about 20% too low, and some of it appears as contrast. In this simulation, the keV images reduced the error from beam hardening, but they did not make every material exact.

**Are we ready for lipid?** We repeat the test from the end of Section 5.3 and solve the iodine rod with lipid, water, and contrast:

| Iodine Rod | Lipid | Water | Contrast | Sum |
| :--- | :---: | :---: | :---: | :---: |
| **True content** | 0 | 0.70 | 0.30 | 1.00 |
| **Answer from the kVp images** | -0.15 | 0.88 | 0.27 | 1.00 |
| **Answer from the keV images** | 0.00 | 0.70 | 0.30 | 1.00 |

In this simulation, the lipid error of the iodine rod falls from 0.15 to 0.00, so Section 5.5 can add lipid and other materials to the image. keV images are not the only way. Xue et al. (Section 5.6) work directly on kVp images, and the beam hardening then stays in the result.

**What it needs.** Both readings must belong to the same ray, either as measured or after interpolation (Section 4.6). Mendonça et al. used a scanner with fast voltage switching. Dual-layer and photon-counting scanners also allow this step. In dual-source CT, the readings can be interpolated to the same rays first. Another common way is to make the two kVp images and combine them into keV images, but a part of the beam hardening then remains. As in Section 4, we simply assume that our two spectra follow the same ray.

## 5.5 Many Materials in the Image, Three per Voxel: Mendonça's List (Eq. 15)

With the keV images, we can return to the second problem of Section 5.3: a voxel with lipid gets a wrong answer when lipid is not one of the three materials. We could add lipid and air as a fourth and a fifth material in every voxel, but then each voxel would have five unknowns and still only three equations.

[Mendonça et al. (2014)](https://doi.org/10.1109/tmi.2013.2281719) solve this with one observation: **the patient holds many materials, but one voxel usually holds only a few.** This is a second constraint. The basis set of the whole image has five materials, but each voxel may use at most three of them. A longer list allows more materials in the image, but never more than three in a voxel. The materials are arranged in a list of **triplets**, ordered from the most to the least expected:

| Priority | Triplet | What It Describes |
| :---: | :--- | :--- |
| **1** | Lipid, water, contrast | Soft tissue and vessels after an injection |
| **2** | Water, contrast, calcium | Bone or plaque next to contrast |
| **3** | Air, lipid, water | The edge of the body, and lung |

As in the paper, the list receives two images at single photon energies, here the keV images of Animation 5.4.

### Animation 5.5: Go Down the List

**How to read the animation.** In the plot on the left, the axes are now the attenuation at 70 keV (horizontal) and at 140 keV (vertical). Each triplet is one triangle, and each corner is again a voxel full of one material. Step 1 shows all five pure materials. The later steps zoom in on water, because the voxels of the body lie there. Contrast, calcium, and air are outside of the zoomed plot, and an arrow shows the direction to each of them. The list is at the upper right. "In" and "Out" tell whether the dot lies inside the triangle of that row, and the row that is used has a black frame. The gray CT image below the list marks the tested place. Next to it, the two CT numbers of this place are converted to ``\mu``, and the box at the lower right shows the solved content.
"""

# ╔═╡ bb5695c2-9200-44f5-afbb-055841e4ef6d
md"""
Every voxel follows the same three steps:

1. Take the first triplet of the list and solve Eq. (13).
2. If all three fractions are between 0 and 1, the dot lies inside this triangle. Keep the fractions and stop.
3. If not, go to the next triplet. If no triangle contains the dot, use the triangle that is closest to it in attenuation. If two are equally close, use the first one in the list.

```math
\text{Use the first triplet } (a, b, c) \text{ in the list with} \quad 0 \le f_a,\, f_b,\, f_c \le 1 \qquad \text{(Eq. 15)}
```

Step 3 is not a rare case. Water is a corner of all three triangles, so noise can easily push a water voxel out of all of them. This happens in 40% of the voxels in the body of the simplified patient. The solution of the closest triangle then has a slightly negative fraction, as in step 5 of Animation 5.5.

### Animation 5.6: Why the Order Matters

The first two triangles of the list share only an edge, so their order changes little. The first and the third triangle overlap in a small area next to the water corner. Voxels of water with a little air lie there, and they cause the thin yellow ring of false lipid around the disk in Animation 5.8. The order matters when two triangles overlap. To test this inside a rod, we add a fourth triplet, lipid, water, and calcium, which overlaps with the first one.

**How to read the animation.** In step 1, the white dot has the same position in both plots, so it is the same measurement. The left plot solves it with lipid, water, and contrast (purple triangle), and the right plot solves it with lipid, water, and calcium (brown triangle). The boxes below show the two answers. They have different contents but the same attenuation in both images. In step 2, the left plot uses the triplet with contrast first, and the right plot uses the triplet with calcium first. The box in the middle of the lower row is the true content of the rod.
"""

# ╔═╡ 4a1d2309-c106-489d-8ad9-b9562a6ae238
md"""
Half of the voxels in the fatty rod lie in both triangles. For these voxels, both triplets agree with the two images and with the sum-to-one constraint. With contrast first (left box in step 2), the average lipid in the rod is 0.45. With calcium first (right box), it is 0.65. The true value is 0.50 (middle box). With calcium first, the voxels outside the thin triangle of lipid, water, and calcium still go on to the triplet with contrast, so the average of the rod contains both materials.

**The order of the list is therefore an assumption that we make, and not something that the scan measured.** Mendonça et al. describe it as a strong prior. A list that fits a contrast-enhanced liver may not fit a joint or a lung.

Mendonça et al. use such maps for two clinical tasks. The first is to replace the contrast by the same volume of blood, which gives an image that looks like a scan without contrast. The second is to measure liver fat, also after an injection. The paper notes that the first task has no simple counterpart with kVp images, because the relation between kVp images and material maps is nonlinear (Eq. 3).

| | Two Materials | Three Materials | Mendonça's List |
| :--- | :--- | :--- | :--- |
| **Images we used** | 80 and 140 kVp | kVp, then keV | 70 and 140 keV |
| **Equations per voxel** | 2 | 3 (with the sum-to-one constraint) | 3 (with the sum-to-one constraint) |
| **Unknowns per voxel** | 2 | 3 | 3, chosen from 5 materials |
| **What we assume** | Which two materials | Which three materials, and the sum-to-one constraint | The list, its order, and the sum-to-one constraint |
| **Picture** | An empty voxel that is filled along two arrows | A full voxel inside one triangle | The first triangle that holds the dot |
| **Warning sign** | The sum is far from 1 | A negative fraction | No triangle contains the dot |

**What goes wrong.** So far we looked at the average of each rod. The table adds how much the single voxels of a region differ from each other. The number after ± is the standard deviation, and it comes from noise:

| Lipid Fraction | True | Mendonça's List |
| :--- | :---: | :---: |
| **Fatty rod** | 0.50 | 0.45 ± 0.12 |
| **Plain water** | 0 | 0.04 ± 0.06 |

The averages are close to the true values, but a single voxel can be far off. The triangle of lipid, water, and contrast is thin, so a small noise in the two images becomes a large noise in the fractions.

## 5.6 Neighbors Help: Niu's Iterative Decomposition (Eqs. 16 and 17)

All methods so far solved each voxel alone. [Niu et al. (2014)](https://doi.org/10.1118/1.4866386) solve all voxels together. They use two facts: we know how noisy each CT image is, and neighboring voxels usually hold the same tissue. Their method is for two materials and works directly on two kVp images (75 and 125 kVp in the paper), without the keV step. The attenuation of the two pure materials is measured in regions of the CT images that are marked by hand. The authors mention calibration scans of the pure materials as an alternative. We therefore return to the first patient, with water and calcium in the 80 and 140 kVp images.

### Animation 5.7: Each Voxel Uses Its Neighbors

**How to read the animation.** The blue picture on the left is the water map, and the brown picture on the right is the calcium map of the same patient. The calcium rod is on the right side of both. It is darker in the water map, because it holds less water, and bright in the calcium map. The words in the lower right corner give the noise, which is the standard deviation over the voxels of the water. Step 1 solves each voxel alone, and step 2 adds the neighbors.
"""

# ╔═╡ 2d69b886-7941-4025-99ba-9eeb60162c57
md"""
In step 1, both maps are noisy, and their errors are linked for the same reason as in Section 4.3. If a voxel gets too much water, it gets too little calcium, because the sum still has to give the measured attenuation.

**Start with one voxel and one neighbor.** Suppose that the two images give a water fraction of 0.970 for a voxel, with a noise of 0.0115. Its neighbor has 0.950. Which value should the voxel get? A good compromise ``f`` is close to both:

```math
\min_f\; \frac{(0.970 - f)^2}{0.0115^2} + \beta\,(f - 0.950)^2
```

This is a parabola in ``f``. Its slope is zero at a weighted average of the two values. With ``\beta = 10{,}000``, the value that we use below, and ``1/0.0115^2 = 7561``:

```math
f = \frac{7561 \cdot 0.970 + 10{,}000 \cdot 0.950}{7561 + 10{,}000} = 0.959
```

A noisy voxel has a small first weight, so it follows its neighbor more. A larger ``\beta`` has the same effect.

**Now all voxels at once.** Niu et al. search for the maps with the smallest **cost**. The two measured attenuations of each voxel take the place of 0.970, and every voxel has several neighbors. The first part of the cost, called the **data term**, is small when the maps agree with the two CT images. The second part is small when neighbors agree. A part that prefers such maps is called **regularization**:

```math
\min_{f} \; \underbrace{\sum_{j} \sum_{k=1}^{2} \frac{\left(\mu_{k,j} - \sum_m f_{m,j}\, \mu_{m,k}\right)^2}{\sigma_k^2}\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{agree with the two CT images}} \; + \; \beta\, \underbrace{\sum_{j,\,n} \sum_m w_{jn} \left(f_{m,j} - f_{m,n}\right)^2\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{agree with the neighbors}} \qquad \text{(Eq. 16)}
```

| Symbol | Meaning |
| :---: | :--- |
| ``j``, ``n`` | Two neighboring voxels. Each pair is counted once |
| ``\mu_{k,j}`` | Attenuation of voxel ``j`` in image ``k``, measured |
| ``f_{m,j}`` | Volume fraction of material ``m`` in voxel ``j``. It has no hat, because it stands for any map that we try |
| ``\mu_{m,k}`` | Attenuation of pure material ``m`` in image ``k``, the average over the spectrum from Eq. (11) |
| ``\sigma_k`` | Noise of CT image ``k``: the standard deviation of ``\mu_{k,j}``, in the same unit. The image with less noise counts more |
| ``w_{jn}`` | 1 between voxels of the same region, and a small number across an edge (0.1 in the paper, 0.002 here) |
| ``\beta`` | Strength of the regularization: how strongly neighbors have to agree. With ``\beta = 0``, the result is Eq. (12) again |

!!! info "Math Reminder: Finding the Minimum"
    Equation (16) is a sum of squares, so it has the shape of a bowl. At its minimum, every slope is zero. All slopes together are called the **gradient**. The method starts at the direct solution and goes downhill in small steps, called **iterations**. Each direction is chosen so that it does not undo the progress of earlier iterations. This is called the **conjugate gradient** method.

**Smoothing also affects sharpness.** A voxel that follows its neighbors gives up a part of its own detail. The weight ``w_{jn}`` limits this loss, because it is small across an edge, so the two sides of an edge hardly mix. This only works for edges that are **detected**. The edges are found in the two CT images before the decomposition, where they are easier to see than in the noisy maps. A faint edge can be missed. It then gets the full weight of 1 and is blurred like noise. The test below Animation 5.7 measures both cases.

The edge weight is a choice too. The paper uses 0.1, and we use 0.002. With 0.1 and our value of ``\beta = 10{,}000``, the edge of the calcium rod would widen from 1.2 to 1.3 mm.

In the simplified patient, the noise of the water fraction falls by 79%, from 0.0115 to 0.0024, and the averages do not change. In a physical phantom, Niu et al. report that the noise fell by 98% in one map and by 93% in the other, compared with the direct solution. The size of the gain depends on ``\beta``, the object, and the noise of the scan.

The paper starts from the noise of the two maps, including the link between their errors, and simplifies this form to the data term of Eq. (16). For two materials and two images with separate noise, both forms are the same equation.
"""

# ╔═╡ 7a4e1c52-93b6-4d0f-8e27-5c1b60d9f3a8
md"""
### Both Ideas Together: The List and the Neighbors

Mendonça's list allows many materials in the image, and Niu's neighbors reduce the noise. [Xue et al. (2017)](https://doi.org/10.1002/mp.12096), from the same group as Niu et al., combine triplets and neighbors. Each voxel still uses one triplet. Its fractions add up to 1, may lie slightly outside 0 to 1, and now also have to agree with those of the neighbors. Their list has no order: every triplet is tried, and the one with the smallest cost is kept. We do the same with fractions between 0 and 1, and the ordered list of Section 5.5 gives the start. The result can still depend on this start, because each voxel uses only one triplet and is linked to its neighbors.

**The input is different again.** Xue et al. work directly on kVp images, for example 80 and 140 kVp. We use the idea on the keV images, so that the result can be compared with Mendonça's list.

One detail changes when the list uses keV images. The 80 and 140 kVp images come from separate photons, so their noise is separate. The 70 and 140 keV images are both made from the same two maps, so **their noise is linked**: in the simplified patient, the correlation is ``\kappa = 0.74``. Mendonça et al. also measured linked noise in their 70 and 140 keV images. For each voxel, the data term of Eq. (16) then becomes:

```math
\frac{d_1^2 - 2\kappa\, d_1 d_2 + d_2^2}{1 - \kappa^2}, \qquad d_k = \frac{\mu_k - \sum_m f_m\, \mu_{m,k}}{\sigma_k} \qquad \text{(Eq. 17)}
```

Here ``d_k`` is the **residual** of image ``k``, the measured value minus the value from the maps, in units of its noise. With ``\kappa = 0``, this is the data term of Eq. (16). With a positive ``\kappa``, two residuals in the same direction are probably noise and count less, and two residuals in opposite directions count more. With ``\kappa = 0.74`` and residuals of one noise unit each:

| Residuals | Separate Noise (``\kappa = 0``) | Linked Noise (``\kappa = 0.74``) |
| :--- | :---: | :---: |
| **Same direction**, ``d_1 = 1`` and ``d_2 = 1`` | 2 | 1.1 |
| **Opposite directions**, ``d_1 = 1`` and ``d_2 = -1`` | 2 | 7.7 |

Animation 5.8 uses ``\beta = 30`` in place of 10,000. Maps of three materials have about ten times more noise than maps of two, so the squared differences between neighbors are about 100 times larger and need a smaller weight.

### Animation 5.8: The Whole Section in One Picture

**How to read the animation.** Each row is the map of one material, with its name and its color bar on the left. The first column shows the true materials, and each new column is the result of one stop of this section. In every map, the fatty rod is at the top, the iodine rod is on the left, and the calcium rod is on the right. The number in the corner of a map is the average in the rod that is named at the left of the row, with the standard deviation. A black map means that the material was not found or, where it is marked "Not Included", that it was not one of the materials. Compare each column with the first one.
"""

# ╔═╡ 4ba10ebb-eec8-4047-a311-fe78b2f942c9
md"""
**Which problems are solved?** The table gives the averages of Animation 5.8. For lipid, the number after ± is the noise, the standard deviation over the voxels:

| Volume Fraction | True | Three Materials (80 and 140 kVp) | Mendonça's List (70 and 140 keV) | List With Neighbors (70 and 140 keV) |
| :--- | :---: | :---: | :---: | :---: |
| **Contrast in the iodine rod** | 0.30 | 0.25 | 0.30 | 0.30 |
| **Calcium in the calcium rod** | 0.05 | 0.054 | 0.040 | 0.040 |
| **Lipid in the fatty rod** | 0.50 | Not allowed | 0.45 ± 0.12 | 0.45 ± 0.03 |
| **Lipid in water** (false) | 0 | Not allowed | 0.04 ± 0.06 | 0.02 ± 0.02 |
| **Contrast in the calcium rod** (false) | 0 | -0.02 | 0.05 | 0.05 |

In the last column of Animation 5.8, the maps have less noise than in the column before, but the averages in the rods do not change. Calcium is still too low and lipid is slightly too low, because the keV images were made from maps of water and contrast only (Section 4.5). The attenuation of the calcium rod is wrong by only about 1% in these images, but the thin triangle turns this into a calcium error of 20%. The last method is a short version of the idea of Xue et al., on keV images, and not their full algorithm. For Animations 5.7 and 5.8, we chose ``\beta`` by comparing the maps with the true patient, which is not possible in a real scan. The noise values are therefore favorable.

## 5.7 The Same Steps in a Chest

The simplified patient makes every number easy to check. The XCAT patient has more tissues, a larger body, and small structures, as a real patient does. The same code is now applied to the chest of the XCAT patient (Animation 1.1). Each ray is solved, the two keV images are made, the list is used with the same three triplets, and the neighbors of Section 5.6 reduce the noise.

The basis set changes in two places. Most of a chest is soft tissue, which is slightly denser than water, so soft tissue replaces water as a basis material. It also replaces the water in the diluted contrast. The scan uses four times as many photons as the scan of the simplified patient, because a chest attenuates far more.

### Animation 5.9: From Two Images of a Chest to Four Maps

**How to read the animation.** Step 1 shows the two gray input images, 70 keV at the top and 140 keV at the bottom. In steps 2 and 3, four colored maps appear next to them: soft tissue (blue), lipid (yellow), contrast (purple), and calcium (brown). The white square in step 3 marks the aorta and its plaque. Step 4 enlarges this square. The upper row is the list alone, the lower row is the list with neighbors, and the bars on the right compare both with the true values (green).
"""

# ╔═╡ 9bfe7fed-f630-4538-b959-28164ef8e45f
md"""
## 5.8 Projection Domain or Image Domain?

| | Section 4: Projection Domain | Section 5: Image Domain |
| :--- | :--- | :--- |
| **Order** | Solve each ray, then reconstruct | Reconstruct each scan, then solve each voxel |
| **Unknown** | Path lengths ``A_{im}`` in cm | Volume fractions ``f_m`` |
| **Equations** | Nonlinear, with every energy (Eq. 3) | Linear, with one value per material and image (Eq. 11) |
| **Beam hardening** | Part of the model | With kVp images, part of it remains. With keV images, it is reduced before |
| **Two readings of the same ray** | Needed, as measured or after interpolation | Not needed for kVp images, needed for keV images that are made ray by ray |
| **More materials than readings** | Difficult, because a ray crosses many tissues | Possible, because one voxel holds few materials |
| **Data needed** | Raw counts of the scanner | CT images, which are easier to obtain |

The two are also partners: Mendonça's list solves voxels, but its keV images come from Section 4. Neither order is better in every case. The simulation has no scatter, no motion between the two scans, and an ideal detector. In a real scan, a small movement between the two images also moves the dots. Sections 9.1 and 9.4 test what these effects do to the maps.

### The Papers of This Section

| Paper | What It Adds, in Our Symbols |
| :--- | :--- |
| **[Mendonça et al. (2014)](https://doi.org/10.1109/tmi.2013.2281719)**, focus paper | Finds ``f_m`` from two keV images for many materials in the image, at most three per voxel, with an ordered list of triplets (Eqs. 13 and 15) |
| **[Niu et al. (2014)](https://doi.org/10.1118/1.4866386)**, focus paper | Solves all voxels together from two kVp images, with noise weights and neighbors (Eq. 16) |
| **[Brooks (1977)](https://doi.org/10.1097/00004728-197710000-00016)** | Early theory that links two CT numbers to the material of a voxel, the idea behind Eq. (12) |
| **[Kalender et al. (1988)](https://doi.org/10.1109/42.7785)** | Uses the tilt of the noise cloud to reduce the noise of both maps after a projection-domain decomposition, by factors of 2 to 5. Errors at edges can occur |
| **[Liu et al. (2009)](https://doi.org/10.1118/1.3097632)** | Three materials with conservation of mass in place of volume |
| **[Maaß et al. (2009)](https://doi.org/10.1118/1.3157235)** | Image-domain decomposition in which the correction of the raw data is chosen for the material maps, not for water. Reduced the beam hardening errors in simulations |
| **[Xue et al. (2017)](https://doi.org/10.1002/mp.12096)** | Combines triplets of materials with noise weights and neighbors, from two kVp images |

!!! tip "Section 5 Checkpoint"
    - **A voxel is a dot with two values of ``\mu``, one per image.** Its position tells which materials it can hold, and each material adds its own part ``f_m\, \mu_{m,k}``.
    - **Most steps added a constraint.** The sum-to-one constraint allowed three materials per voxel. The list allowed five in the whole image, still with at most three per voxel. The neighbors reduced the noise.
    - **A constraint can also be wrong.** A material that is missing from the list, or a wrong order, gives a wrong answer that still agrees with the scan.
    - **kVp and keV images are not the same input.** keV images give each material one attenuation value, but making them ray by ray needs both readings on the same ray, as measured or after interpolation.
    - **Next:** kVp images left an error from beam hardening, and keV images left an error in the calcium. Section 6 keeps the nonlinear equations of Section 4 and the maps and neighbors of this section, and solves everything in one step.
"""

# ╔═╡ 97c6c540-aa65-4331-a1d5-341d7957017c
md"""
# 6. Joint (One-Step) Material Decomposition

A scan has to go through two tasks before it becomes material maps. **Decomposition** separates the materials, and **reconstruction** turns rays into an image. Sections 4 and 5 did these tasks one after the other, in opposite order. One-step methods do both at the same time, which is why they are also called **joint** methods:

| | First | Then |
| :--- | :--- | :--- |
| **Section 4: projection domain** | Decompose each ray | Reconstruct one map per material |
| **Section 5: image domain** | Reconstruct one CT image per reading | Decompose each voxel |
| **Section 6: one step** | Reconstruct the material maps directly from the counts of all rays | No second step |

**Focus paper.** [Long and Fessler (2014)](https://doi.org/10.1109/tmi.2014.2320284) find all material maps directly from the photon counts of all rays. The input is the raw data of two scans at 80 and 140 kVp. The calculation itself uses only the counts. Separately reconstructed CT images only help: they give the initial estimate (70 and 140 keV images in the paper, 80 and 140 kVp images here) and, in our version, the places of the edges.

When the two tasks are done one after the other, something is lost between them:

| | What It Keeps | What It Loses |
| :--- | :--- | :--- |
| **Section 4: projection domain** | Every energy (Eq. 3) and the noise of the counts (Eq. 4) | It needs two readings of the same ray, as measured or after interpolation, and it cannot use constraints on voxels |
| **Section 5: image domain** | The constraints on a voxel: few materials, fractions that add up to 1, and similar neighbors | It uses one attenuation value per material and image, so an error from beam hardening remains |
| **Section 6: one step** | Every energy, the noise of the counts, and the constraints on a voxel, without shared rays | Time, because the whole scan is solved at once. It also needs the raw data, and the result can depend on the first estimate |

**Example.** The simplified patient again, with all three rods. The scan is the difficult one of Section 4.6: two tubes, and the angles of the second scan lie halfway between those of the first, so **no ray is measured twice**. For this small offset, solving each ray would still give the same averages, but the errors at the edges would be larger. With larger offsets or movement, the problem grows. Each ray and reading uses 1.5 million photons, as before.

## 6.1 The Idea: Estimate, Predict, Compare, Update

**If the maps were known,** Eq. (3) would give the photon count of every ray. The computer would add up the centimeters of each material along the ray and calculate how many photons pass through at each energy.

**In a real scan, it is the other way around.** The counts are known, and the maps are the question. Equation (3) does not give the maps directly, because each count depends on all voxels along its ray and on all energies of the beam. Section 4 solved one ray at a time, but this needs two readings of the same ray. Here, no ray is measured twice, so the rays have to be used together.

One-step methods therefore begin with an estimate and correct it step by step:

1. **Estimate** the maps.
2. **Predict** the count of every ray for these maps with Eq. (3).
3. **Compare** the predicted counts with the measured counts.
4. **Update** the maps, so that the difference becomes smaller. Then go back to step 2.

**One ray as an example.** In Section 4, 107,826 photons were counted on the central ray at 80 kVp. If the estimate contains only the 10 cm of water on this ray, Eq. (3) predicts 142,671 photons. The prediction is too high, so something that attenuates is missing in the estimate. The update adds a little calcium, and the next prediction is closer.

**Where is the reconstruction?** It is the loop itself. The estimate is a set of images, one map per material, and step 4 changes the voxels of these images with the information from the rays. This is called **iterative reconstruction**. An ordinary iterative reconstruction improves one CT image in this way. Here, the loop improves all material maps together, so the materials are separated while the images are formed.

The calculation stops after a chosen number of iterations or when the maps hardly change. The prediction is then close to the scan, but a small difference remains. A close prediction also does not prove that the maps are correct, because different maps can give nearly the same counts. The constraints of Section 5 and a good first estimate help to choose between them (Section 6.4).

### Animation 6.1: The Loop

**How to read the animation.** The small picture at the top left is the true patient with its three rods. It never changes, and the computer does not know it. We show it so that you can see how close the estimate comes. The large picture is the current estimate, in the same colors. It lies between the tube (left) and the detector (right), and two plots follow. The vertical position in both plots is the detector cell, from top to bottom. The first plot compares the predicted photons (black) with the counted photons (orange). The second plot shows their difference, the mismatch (red). In step 4, the red rays carry the mismatch back into the estimate.
"""

# ╔═╡ 3db3fe57-8f5c-4a84-8785-95b6262fe4bf
md"""
The mismatch, also called the residual, is the counted minus the predicted number of photons, divided by the predicted number. The plot of the photons ends at 400,000, so the rays that miss the patient are not shown. In the picture of the patient, dark blue is water. Every other voxel shows the material that is strongest relative to its full color: lipid (0.60), contrast (0.35), or calcium (0.06). A rod with only 5% calcium therefore has almost the full color. The fatty rod is still too dark after 40 iterations, because this run starts from plain water (Section 6.4).

The animation shows one angle at 80 kVp. The computer uses all 180 angles of both scans in the same way. **It does not matter that the two scans use different rays**, because each ray is compared only with its own prediction. The two scans meet in the voxels, not on the rays.

A small mismatch always remains, because photon counts are random (Eq. 4). Behind both rods together, about 70,000 photons arrive, so their noise alone is about 0.4%.

**Why are there thin yellow rings?** Yellow is lipid, but there is no lipid around the disk or around the iodine rod. The rings come from the **partial volume effect**, a known limit of every CT image (Section 5.2). A voxel at the edge of the disk contains both water and air, but the map stores only one mixture for the whole voxel, not where the edge runs through it. The predicted photons of the rays through the edge are therefore slightly wrong, even with the best possible maps. The method compensates for this small difference mainly with a little lipid, because lipid changes the photon counts less than contrast or calcium. Smaller voxels reduce the effect but do not remove it (Section 6.4). In a real scanner, each detector cell also averages over its own width, so the effect is already present in the measured counts.

## 6.2 The Equation (Eq. 18)

All parts are known from earlier sections. The path length of Eq. (2) is a sum over voxels, ``A_{im} = \sum_j a_{ij} f_{m,j}``, where ``a_{ij}`` is the length of ray ``i`` in voxel ``j``. Here, the two scans use different rays, so each scan has its own lengths, and we leave out the index ``k`` of ``a_{ij}``. The expected photons ``\lambda_{ik}`` of Eq. (3) are therefore a function of the maps ``f``. The best maps have the smallest cost, which again has a data term and a regularization:

```math
\min_{f}\; \underbrace{\sum_i \sum_{k=1}^{K} \Big[\lambda_{ik}(f) - Y_{ik} \ln \lambda_{ik}(f)\Big]\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{agree with the counted photons (Section 4)}} \; + \; \beta\, \underbrace{\sum_{j,\,n} \sum_m w_{jn} \left(f_{m,j} - f_{m,n}\right)^2\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{agree with the neighbors (Section 5)}} \qquad \text{(Eq. 18)}
```

**The energy is inside the expected count.** Written out, ``\lambda_{ik}(f)`` is Eq. (3) with the path lengths calculated from the maps:

```math
\lambda_{ik}(f) = \sum_{E} \underbrace{S_k(E)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{spectrum of scan } k} \exp\!\Big[-\sum_{m} \underbrace{\Big(\sum_j a_{ij}\, f_{m,j}\Big)\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{path length } A_{im}}\; \underbrace{\mu_m(E)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{attenuation at } E}\Big]
```

As in Eq. (9), ``f`` has no hat, because it stands for any maps that we try. The maps with the smallest cost are the answer. In every voxel, the fractions are at least 0, they add up to 1, and they belong to one triplet of the list. The strength ``\beta`` has another scale than in Eq. (16), because Eq. (16) adds squared errors of the images over the voxels, and Eq. (18) adds photon terms over the rays.

| Symbol | Meaning | From |
| :---: | :--- | :--- |
| ``f_{m,j}`` | Volume fraction of material ``m`` in voxel ``j``. This is the unknown | Eq. 1 |
| ``a_{ij}`` | Centimeters of ray ``i`` inside voxel ``j``, known from the geometry of the scanner | Eq. 2 |
| ``\lambda_{ik}(f)`` | Photons that the maps predict for ray ``i`` and scan ``k``, with every energy | Eq. 3 |
| ``Y_{ik}`` | Photons that were counted | Eq. 4 |
| First sum | The data term: the bracket of Eq. (9), now added up over all rays | Eq. 9 |
| Second sum | The regularization: the neighbors, with each pair ``j, n`` counted once | Eq. 16 |
| Triplets | At most three materials per voxel | Eq. 15 |

!!! info "Math Reminder: Why the Bracket Is Lowest at the Counted Photons"
    The slope of ``\lambda - Y \ln \lambda`` with respect to ``\lambda`` is ``1 - Y/\lambda``. It is zero when ``\lambda = Y``. If too many photons are predicted, the slope is positive and the cost falls toward fewer photons. Seen as a function of the volume fractions, a ray with many photons gives a sharper minimum than a ray with few photons, so noisy rays count less.

**How large is the problem?** Section 4 solved 2 unknowns per ray. Here, all voxels are linked, because each ray crosses many voxels and each voxel is crossed by many rays. An ordinary slice of 512 by 512 voxels with three materials per voxel has two free fractions per voxel, because the third one follows from the sum-to-one constraint. That is more than 500,000 unknowns, so the computer approaches the minimum in many iterations.

## 6.3 Finding the Minimum With the Gradient (Eqs. 19 and 20)

Animation 6.1 changed the estimate again and again. In every iteration, the computer has to answer two questions: **which way** should the estimate change, and **how far**? We first answer both for one ray with one unknown, and then for the whole patient.

### Animation 6.2: Downhill With Parabolas

**How to read the animation.** The horizontal axis is the estimate of the calcium, and the vertical axis is its cost. The solid curve is the cost, the dashed curve is the parabola, and the white dot is the current estimate. In step 3, the black dot below it is the cost at the new estimate. The green line marks the true amount. The bars on the right compare the predicted photons (dark gray) with the counted photons (orange). They become equal as the dot approaches the green line.

The cost in Animation 6.2 is one term of Eq. (18), for the central ray of Section 4 at 80 kVp and without neighbors. It has one unknown: 10 cm of water is known, and the calcium is not.
"""

# ╔═╡ 3d583690-33a0-4711-b36e-ed1122ebe9f5
md"""
**Which way? The slope.** In step 1 of Animation 6.2, the estimate is 0 cm of calcium. Equation (3) then predicts 142,671 photons, but only 107,826 were counted. The slope of the cost is the attenuation of calcium, multiplied by this mismatch:

```math
\text{slope} = \underbrace{1.94 \text{ per cm}\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{attenuation}}\;\cdot\; \underbrace{(107{,}826 - 142{,}671)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{counted minus predicted}} \;\approx\; -67{,}600 \text{ per cm}
```

The slope is negative, so the cost falls when we add calcium. The value 1.94 per cm is ``\bar{\mu}_{\mathrm{Ca}}``, the attenuation of calcium averaged over the photons that the current estimate transmits, as in Eq. (10). Every energy of the spectrum is inside this average.

**The same slope for one voxel of the patient (Eq. 19).** Two things are added. A ray has only about a millimeter of its path in one voxel, so the slope is multiplied by this length. And many rays cross the same voxel, so their slopes are added up:

```math
\text{slope}_{m,j} = \sum_i \sum_{k=1}^{K} \underbrace{a_{ij}\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{cm in this voxel}}\quad \underbrace{\bar{\mu}_{m,ik}\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{attenuation of } m}\quad \underbrace{\big(Y_{ik} - \lambda_{ik}\big)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{mismatch in photons}} \qquad \text{(Eq. 19)}
```

This is step 4 of Animation 6.1 as a formula: every ray sends its mismatch back to the voxels that it crossed. All slopes together are the gradient. The neighbors in Eq. (18) add their own slope. Each slope tells how the cost changes when one fraction changes and the others stay the same. The rule that the fractions add up to 1 enters in the next step, when the fractions of one triplet change together.

!!! info "Math Reminder: Where the Three Factors Come From"
    The chain rule multiplies three slopes. The path length changes with ``f_{m,j}`` by ``a_{ij}``. The expected count changes with the path length by ``-\bar{\mu}_{m,ik}\,\lambda_{ik}``. The cost changes with the expected count by ``1 - Y_{ik}/\lambda_{ik}``. In the product, ``\lambda_{ik}`` cancels, and ``a_{ij}\,\bar{\mu}_{m,ik}\,(Y_{ik} - \lambda_{ik})`` is left.

**How far? The parabola (Eq. 20).** Near the current estimate, the cost is replaced by a parabola, which is called a **quadratic surrogate**. The minimum of a parabola needs only one division:

```math
f^{\text{new}} = f - \frac{\text{slope at } f}{\text{curvature of the parabola}} \qquad \text{(Eq. 20)}
```

The curvature is the second derivative of the parabola. A larger curvature means a narrower parabola and a shorter step. In step 3 of Animation 6.2, the curvature is about 573,000 per cm², so the new estimate is ``0 + 67{,}600 / 573{,}000 = 0.118`` cm. Two more iterations give 0.146 cm, close to the true 0.15 cm.

!!! info "Math Reminder: Why a Parabola Above the Curve Is Safe"
    The parabola touches the curve at the current estimate. At its minimum, the parabola is lower than before. For amounts of 0 or more, the curve lies below the parabola, so the curve is lower than before, too. The cost can therefore never rise. The method is called **optimization transfer**, because the minimization of the difficult curve is transferred to an easy one in every iteration.

In the patient, the cost links all voxels on the same ray. In every iteration, this cost is replaced by a sum of separate parabolas, one for each voxel, which are narrow enough that their sum still lies above the cost. All voxels can then be updated at the same time, and only the materials inside one voxel stay linked. The fractions of a triplet must stay at least 0 and add up to 1, so the lowest allowed point of its parabola takes a small calculation in place of the one division of Eq. (20). This has a useful consequence for the list: **every triplet is tried in every voxel, and the one whose parabola has the lowest minimum is kept.** Mendonça's list needed an order (Section 5.5). This list does not.

Long and Fessler use parabolas that always lie above the curve. They also divide the angles into groups, called **ordered subsets**, and update the maps after each group, which is faster, but the cost can then rise in an iteration. We use 12 groups, a parabola with the curvature of the cost at the current estimate, which can fall below the curve, and a part of the last step on top of the next one, which is called **momentum**. All three save time but can also let the cost rise. The cost of the simplified patient still fell in every iteration.

## 6.4 The Result, and Why the Start Matters

A parabola leads downhill, but only to the nearest minimum. Equation (18) can have more than one **local minimum**, because Eq. (3) is nonlinear and because each voxel has to choose a triplet. [Cai et al. (2013)](https://doi.org/10.1118/1.4820478) point out that most one-step methods with the full spectrum share this risk. Long and Fessler therefore start from a good initial estimate: the maps of Mendonça's method (Section 5.5), made less noisy with a small filter.

We do the same with one difference. Their initial estimate comes from keV images, which need both readings on the same ray. Our two scans share no ray, so we use the list on the **80 and 140 kVp images**, smoothed with a median filter. Negative fractions of this list are then set to 0, such as the contrast fraction of -0.02 in the calcium rod (Section 5.4). For comparison, a second run starts from plain water.

### Animation 6.3: Two Starts for the Same Scan

**How to read the animation.** The rows are the maps of lipid (yellow), contrast (purple), and calcium (brown). The first column starts from the list, the second column starts from plain water, and the third column shows the true materials. The number in the corner of a map is the average in the rod that is named at the left of the row. Step 2 runs the iterations. The white circles in step 3 mark the fatty rod in the two lipid maps, where the two starts end with different results.
"""

# ╔═╡ 6750caf2-dde9-46d1-8a9d-ea2b46384710
md"""
## 6.6 Three Ways to the Same Maps

| | Section 4: Projection Domain | Section 5: Image Domain | Section 6: One Step |
| :--- | :--- | :--- | :--- |
| **Order** | Solve rays, then reconstruct | Reconstruct, then solve voxels | Solve and reconstruct together |
| **Input** | Raw counts | kVp or keV images | Raw data, usually the counts |
| **Every energy in the model** | Yes | No | Yes in most methods |
| **Same ray for all readings** | Needed, as measured or after interpolation | Needed only for keV images that are made ray by ray | Not needed |
| **Facts about voxels (sum, triplets, neighbors)** | Cannot be used | Can be used | Can be used |
| **Noise of the counts in the model** | Yes, ray by ray | Only through the noise of the images | Yes |
| **Time** | Short, each ray alone | Shortest | Long, every iteration uses all rays |
| **Result depends on the start** | Usually not | With triplets and neighbors, it can | Yes |

**What one step costs.** Every iteration needs one projection (step 2 of Animation 6.1) and one backprojection (step 4) per material, for each scan if the scans use different rays. The methods also need many iterations. [Mory et al. (2018)](https://doi.org/10.1088/1361-6560/aaeaf2) gave five one-step methods the same simulated scan with three materials and five energy bins, and started all of them from empty maps. They counted the iterations until the average of every material was within 10% of the true value:

| Method | Iterations |
| :--- | ---: |
| Mechlem et al. (2018) | 10 |
| Long and Fessler (2014) | 280 |
| [Weidinger et al. (2016)](https://doi.org/10.1155/2016/5871604) | 390 |
| Cai et al. (2013) | 430 |
| Barber et al. (2016) | 8,300 |

The time per iteration also differs, from 0.5 to 5 seconds, so the iterations alone do not give the total time. The first and the third method use nearly the same parabolas in this comparison. The fast one adds only ordered subsets and momentum, the same two changes as in Section 6.3. The table is about speed. Mory et al. could not say which method gives the best maps, and they note that a later version of the last method is about ten times faster.

**Modeling every energy.** [Sukovic and Clinthorne (2000)](https://doi.org/10.1109/42.896783) already solved both halves together, but for two beams with a single energy each (60 and 100 keV). For one energy, the logarithm of the counts is linear in ``f``, as in Eq. (11). A real tube sends many energies. [Cai et al. (2013)](https://doi.org/10.1118/1.4820478) tried the linear method on simulated scans at 70 and 150 kVp, and the fractions of a bone-like material and of aluminum were more than 30% wrong. With every energy in the model, the reported separation errors were below 3%. This is the beam hardening of Section 5 again.

**The accuracy of the spectrum.** In measured scans, the errors of Cai et al. stayed below 5% for materials between water and bone and were about 10% for the others, mostly because the assumed spectrum was not exact. [Mechlem et al. (2018)](https://doi.org/10.1109/tmi.2017.2726687) reduce this problem. They scan plastic blocks of known thickness and fit a few energies for each detector cell, so that the predicted counts are close to the measured ones. Scatter still has to be small or removed, and ``\beta`` has to be chosen as well.

**Rays with few photons.** When a ray has few photons, solving this ray alone can give a path length with a bias, an error of the average, and not only noise. Averaging voxels does not remove a bias. In a simulated low-dose scan of Mechlem et al., bone with a density of 800 mg/mL came out 59 mg/mL too high when the rays were solved first, and less than 1 mg/mL wrong in one step.

**When can one step help?** The studies above and our example point to three situations in which a one-step method can be an advantage:

- **The readings do not share rays.** One step uses each ray at its true position. Interpolation to shared rays (Section 4.6) is another option. The offset in our example is small: when the rays are simply treated as shared, the averages in the rods stay the same, and the contrast error near the edge of the iodine rod increases from 0.009 to 0.023.
- **The dose is low.** One step can reduce the bias of rays with few photons, as in the simulation of Mechlem et al.
- **Small structures matter.** Errors at edges affect a large part of a small structure, so a better model of the rays can help there.

The size of the advantage depends on the scanner, the dose, and how well the spectrum is known, and much of the evidence comes from simulations and phantoms. When both readings share every ray and the noise is low, the projection domain (Section 4) also models every energy and usually needs less computing time. The three families are therefore different compromises, and none of them is the best choice for every scan.

### The Papers of This Section

| Paper | What It Adds, in Our Symbols |
| :--- | :--- |
| **[Long and Fessler (2014)](https://doi.org/10.1109/tmi.2014.2320284)**, focus paper | Finds ``f_m`` from the raw counts of two kVp scans, with triplets, neighbors, and quadratic surrogates (Eqs. 18 to 20). The neighbor term keeps edges by itself, and each material has its own ``\beta`` |
| **[Sukovic and Clinthorne (2000)](https://doi.org/10.1109/42.896783)** | Solves soft tissue and bone in one step from the logarithm of the data, for two single-energy beams. Uses squared residuals, a neighbor term, and densities that cannot be negative |
| **[Maaß et al. (2011)](https://doi.org/10.1118/1.3533686)** | Starts from two image-domain maps, predicts the readings of every measured ray with the whole spectrum, and corrects the maps by the difference. The two readings do not have to share rays. Tested with a phantom in a dual-source scanner |
| **[Cai et al. (2013)](https://doi.org/10.1118/1.4820478)** | Finds the fractions of water and bone with every energy in the model. The data are ``Y_{ik}`` divided by the reading without a patient, and no logarithm is taken |
| **[Barber et al. (2016)](https://doi.org/10.1088/0031-9155/61/10/3784)** | Works with energy windows of a photon-counting detector. A limit on the total variation of each map, the sum of all jumps between neighboring voxels, replaces ``\beta``. The windows do not have to share rays |
| **[Mechlem et al. (2018)](https://doi.org/10.1109/tmi.2017.2726687)** | Replaces the spectrum in Eq. (3) by a few energies per detector cell, fitted to scans of plastic blocks, and speeds up the iterations. Shown for two materials, in a simulation and in a scanned knee |
| **[Mory et al. (2018)](https://doi.org/10.1088/1361-6560/aaeaf2)** | Compares the speed and the memory of five one-step methods on one small simulated slice |

!!! tip "Section 6 Checkpoint"
    - **Reconstruction and decomposition happen together.** The loop is an iterative reconstruction, and its images are the material maps.
    - **Estimate, predict, compare, update.** Equation (3) predicts the counts for the current maps, and the difference from the measured counts corrects the maps.
    - **One equation joins the earlier sections.** The counts come from Section 4, and the constraints (sum-to-one, the triplets, and the neighbors) come from Section 5.
    - **The two scans meet in the voxels.** They do not have to share rays, so dual-source and split-filter scanners can use every energy without interpolation.
    - **The answer depends on the model, the start, and ``\beta``.** Lower noise alone does not show that a map is correct.
    - **Next:** the calculation takes many iterations, and ``\beta`` and the list have to be chosen by hand. Section 7 asks which of these parts a computer can learn from examples.
"""

# ╔═╡ e842e42b-044a-4e8c-bb1b-1f89fab58969
md"""
# 7. Learning-Based Material Decomposition

In Sections 4 to 6, the calculation from counts to maps was based on the physics of the scan, and rules such as the regularization were chosen by hand. In **learning-based** methods, a part of this calculation or all of it is a function with adjustable **parameters**, usually a **neural network**. The parameters are determined from data. This process is called **training**.

This section uses two types of training. **Supervised** training needs examples of an input together with its known output, such as CT images together with the true material maps (Sections 7.1 to 7.4 and 7.6). **Self-supervised** training needs only the scan itself, without known maps (Section 7.5).

A network can replace a step in each of the other three families (projection domain, image domain, and one step) or the complete calculation from counts to maps. This section has one focus paper for each of the three families:

| Family That the Network Joins | Focus Paper | What Is Learned | Here |
| :--- | :--- | :--- | :---: |
| **Projection domain** | [Zimmerman et al. (2020)](https://doi.org/10.1002/mp.13946) | A function from the counts ``Y_{ik}`` of a ray to its path lengths ``A_{im}`` | 7.2 |
| **Image domain** | [Zhang et al. (2019)](https://doi.org/10.1002/mp.13489) | A function from two kVp images to two material maps | 7.3 |
| **One step** | [Fang et al. (2021)](https://doi.org/10.1088/1361-6560/ac0afd) | The regularization inside the iterations of Section 6 | 7.5 |

**Example.** Sections 7.1 and 7.2 use single rays. Sections 7.3 to 7.5 use the simplified patient with all three rods and the same scan as in Section 6, where no ray is measured twice. The networks of Sections 7.3 and 7.4 are trained with other simulated patients, and the network of Section 7.5 is trained with the scan itself. Section 7.6 uses the chest.

## 7.1 A Neural Network, Step by Step (Eq. 21)

We start with a problem that already has a solution: the calibration of Section 4.2. A ray crosses 10 cm of water, which is known, and an unknown thickness of calcium. The input is the log-attenuation ``p`` at 80 kVp (Eq. 7), and the output is the path length of calcium. Six plates of known thickness provide the calibration data. Section 4.2 fitted a formula to such data. Here, we fit a small neural network, which calculates its output in three steps.

**Step 1: a weighted sum.** The input is multiplied by a **weight** ``w_n``, and a constant ``b_n``, called the **bias**, is added:

```math
z_n = w_n\, p + b_n
```

This is the equation of a straight line with the slope ``w_n`` and the intercept ``b_n``. In a network, the word bias means this added constant and not a systematic error.

**Step 2: an activation function.** The result passes through a nonlinear function. We use the **rectified linear unit (ReLU)**, which keeps positive values and replaces negative values by zero:

```math
h_n = \operatorname{ReLU}(z_n) = \max(z_n,\, 0)
```

The activation function is necessary, because a sum of linear functions is again linear. The relation between ``p`` and the calcium is not linear, because of beam hardening (Section 4.2). Steps 1 and 2 together form one **neuron**.

**Step 3: the output.** A second weighted sum combines the values ``h_n`` of all neurons. Our network has three neurons:

```math
\hat{A}_{\mathrm{Ca}} = v_0 + \sum_{n=1}^{3} \underbrace{v_n\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{output weight}}\; \underbrace{\max(w_n\, p + b_n,\, 0)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{neuron } n} \qquad \text{(Eq. 21)}
```

The three neurons form a **hidden layer**, because their values are neither the input nor the output of the network.

**What kind of function is this?** A neuron is zero on one side of the point ``p = -b_n / w_n`` and a straight line on the other side. The output is therefore a **piecewise linear** function. It consists of straight segments, and its slope changes at these points. More neurons give more segments, so the function can follow a curve more closely.

### Animation 7.1: A Small Neural Network Learns a Calibration Curve

**How to read the animation.** In the large plot on the left, the horizontal axis is the input ``p``, and the vertical axis is the path length of calcium. The brown dots are the six plates, and the black line is the output of the network. The red lines are the errors at the plates. The three small plots on the right show the three neurons, each multiplied by its output weight ``v_n``. A neuron with a negative output weight points down. Their sum plus the constant ``v_0`` is the black line. In step 4, the vertical dashed line marks the thickest plate, and the green line is the true relation beyond it.
"""

# ╔═╡ 61c8975e-8fba-4a5a-91ed-d813233d6d9b
md"""
**The symbols of Eq. (21).** The network of Animation 7.1 has ten parameters: three weights, three biases, three output weights, and one constant.

| Symbol | Name | In Animation 7.1 |
| :---: | :--- | :--- |
| ``p`` | Input: the log-attenuation of the ray at 80 kVp (Eq. 7), which already contains the effect of the whole spectrum | Horizontal axis |
| ``w_n``, ``b_n`` | Weight and bias of neuron ``n`` | They set the slope of the neuron and the point where it becomes zero |
| ``\max(\cdot, 0)`` | Activation function (ReLU) | Each neuron is zero on one side |
| ``v_n``, ``v_0`` | Output weights and output constant. An output weight can be negative | They set how much each neuron contributes to the black line |
| ``\hat{A}_{\mathrm{Ca}}`` | Output: the estimated path length of calcium in cm | Vertical axis |

**Equation (21) with numbers.** After the training, the plate with 0.6 cm of calcium has the input ``p = 3.382``. The numbers are rounded, so the last digit can differ:

| Neuron | Step 1: ``z_n = w_n\, p + b_n`` | Step 2: ``h_n = \max(z_n, 0)`` | Step 3: ``v_n\, h_n`` |
| :---: | :---: | :---: | :---: |
| **1** | ``1.119 \cdot 3.382 - 2.639 = 1.146`` | 1.146 | ``0.524 \cdot 1.146 = 0.600`` cm |
| **2** | ``4.259 \cdot 3.382 - 13.777 = 0.626`` | 0.626 | ``0.020 \cdot 0.626 = 0.013`` cm |
| **3** | ``-1.644 \cdot 3.382 + 4.635 = -0.926`` | 0 | 0 cm |

With the constant ``v_0 = -0.015`` cm, the output is ``0.600 + 0.013 + 0 - 0.015 = 0.598`` cm. The true value is 0.6 cm.

**How are the parameters found? (Eq. 22)** Training minimizes a **loss function**, which measures the error of the network for the training data. We use the sum of the squared errors over all training examples ``e`` and all outputs ``m``. The symbol ``\theta`` stands for all parameters together:

```math
\min_{\theta}\; \sum_{e}\, \sum_{m} \Big(\underbrace{\hat f_{m,e}(\theta)\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{output of the network}} - \underbrace{f_{m,e}\rule[-0.65em]{0pt}{0.65em}}_{\rule{0pt}{1.2em}\text{known output}}\Big)^2 \qquad \text{(Eq. 22)}
```

Equation (22) is written for networks that estimate volume fractions ``f``. For a network that solves rays, path lengths ``A`` take their place. In Animation 7.1, the training examples are the six plates, and the loss is the sum of the squared lengths of the red lines.

In our example, the weights start with random values. The training then repeats four steps:

1. **Forward pass.** Calculate the output of the network for the training examples (Eq. 21).
2. **Loss.** Compare the outputs with the known outputs (Eq. 22).
3. **Backpropagation.** Calculate the derivative of the loss with respect to every parameter with the chain rule. These derivatives form the gradient.
4. **Update.** Change every parameter by a small step in the direction that reduces the loss (**gradient descent**).

This is the same principle as in Section 6.3. There, the unknowns were the maps ``f`` of one patient. Here, the unknowns are the parameters ``\theta`` of the network. After the training, ``\theta`` usually stays fixed, and a new scan needs only one forward pass, which is fast.

**Interpolation and extrapolation.** Our loss function (Eq. 22) contains no attenuation, no spectrum, and no photon counts, so the physics enters here only through the training data. Other loss functions include the physics directly. For example, [Li et al. (2023)](https://doi.org/10.1002/mp.16352) also compare the estimated maps with the measured projections during the training (Section 8.4). Between the plates, the output is close to the true relation. Beyond the thickest plate, there are no training data, and none of our three neurons changes its slope there. The output therefore continues as a straight line and underestimates the calcium: 1.90 cm for a true value of 2.00 cm (step 4). A network should be used within the range of its training data, like the calibration formula of Section 4.2.

!!! info "Optional: Several Inputs and Layers"
    With several inputs, each neuron adds all inputs, each with its own weight. For a whole layer, the weights form a matrix ``\mathbf{W}``, and Steps 1 and 2 become ``\mathbf{h} = \max(\mathbf{W}\mathbf{x} + \mathbf{b},\, 0)``, where ``\mathbf{x}`` contains the inputs and ``\mathbf{h}`` the values of all neurons. In a network with several hidden layers, the values ``\mathbf{h}`` of one layer are the inputs of the next layer. Such a network is called deep, which is the origin of the term **deep learning**.

## 7.2 Projection Domain: From Counts to Path Lengths

[Zimmerman et al. (2020)](https://doi.org/10.1002/mp.13946) use a neural network for the first step of the projection domain, which solves each ray (Section 4). Their photon-counting detector sorts the photons into four energy bins. The inputs are the logarithms of the four counts. The outputs are the path lengths of acrylic and aluminum and the amount of gadolinium. The network has one hidden layer with 100 ReLU neurons.

**One ray or several rays.** The network of Zimmerman et al. receives one ray at a time, as in Section 4. This is a choice of the design and not a limit of networks. A network can also receive neighboring rays or the complete projection data. For example, a part of the network of [Su et al. (2022)](https://doi.org/10.1002/mp.15413) combines each ray with its neighbors along the detector row to reduce the noise.

**Limited training data.** The scanner measured 50 combinations of plates, which is a small number for a network. The authors therefore trained in two stages. The first stage used 8,000 simulated combinations or the measurements of all detector cells together. The second stage continued the training with the measurements of each single cell. This procedure is called **transfer learning**.

**A comparison for an ideal scanner.** As a simple example, we compared a small network (two hidden layers with 32 neurons each, 1,218 parameters) with the calibration formula of Section 4 (Eq. 8, 6 coefficients per material). Both estimate the path lengths of water and calcium from our two readings without noise:
"""

# ╔═╡ b8214576-37de-4780-85f0-339b0e23dea9
md"""
## 7.3 Image Domain: From CT Images to Material Maps

The same idea can be applied after the reconstruction. The input is now a part of the two CT images, and the output is the volume fractions. Our example network receives each voxel together with its **neighbors**, so it can also learn to reduce noise. In Section 5.6, the regularization was chosen by hand (Eq. 16). Here, the relation between neighboring voxels is learned from the training data.

**Our example network.**

- **Input:** a square of 5 by 5 voxels, called a **patch**, from the 80 and 140 kVp images. This gives 50 CT numbers.
- **Hidden layers:** two layers with 48 ReLU neurons each. The network has 4,996 parameters.
- **Output:** the volume fractions of air, lipid, contrast, and calcium in the central voxel. Water is the remaining fraction, so the sum-to-one constraint is always fulfilled.
- **Training data:** patches from 200 simulated patients with random rods. Their true maps are known, and each patient was scanned in a simulation with noise.

### Animation 7.2: Supervised Training With 200 Simulated Patients

**How to read the animation.**

- **Step 1:** three of the training patients. Each color is a material, and a darker color means a smaller fraction.
- **Step 2:** the calculation for one voxel, from left to right: the patches from both gray CT images, the network, and the volume fractions of the central voxel.
- **Steps 3 and 4:** the maps of lipid (yellow), contrast (purple), and calcium (brown). The upper row is the output of the network during and after the training, and the lower row shows the true materials. The number in the corner of a map is the average in its rod: the top rod for lipid, the left rod for contrast, and the right rod for calcium. The number after ± is the standard deviation of the voxels in this rod.
"""

# ╔═╡ 6430fd29-b430-4948-9db5-6ef82b4c955f
md"""
**The focus paper.** [Zhang et al. (2019)](https://doi.org/10.1002/mp.13489) trained a network for the same task as Eq. (12): two CT images are the input, and two material maps are the output. Equation (12) is a fixed formula that solves each voxel alone, so the noise of the images is amplified in the maps. The network replaces this formula by a function that is learned from training data. For each voxel, it also uses the surrounding voxels, so it can reduce the noise.

The network is a **convolutional neural network (CNN)**, a common type of network for images. In each layer, the new value of a voxel is calculated from a small square of voxels around it. After many layers, the result for a voxel depends on a large region of the image. The authors call it the Butterfly network. It has 304,384 parameters, whereas our example network above has 4,996.

The training data were 130 pairs of bone and tissue maps of heads from a clinical program, corrected by radiologists. The CT images for the training were simulated from these maps. In the tissue maps of three pairs of clinical head images, the noise in soft tissue was 91% to 94% lower than after solving each voxel alone (Eq. 12) and 80% to 87% lower than with the iterative method of Niu et al. (Section 5.6).

[Gong et al. (2020)](https://doi.org/10.1002/mp.14523) trained a CNN with phantoms in place of patients, so the concentrations were known. The training data also included inserts with random shapes and measured noise, so that the network could not relate the shape of an object to its material. In a larger phantom, the average absolute iodine error was 0.66 mg/mL, compared with 1.57 mg/mL when each voxel was solved alone.

## 7.4 Materials That Are Missing From the Training Data

The ability of a network to work with data that were not part of the training is called **generalization**. It is usually good for data that resemble the training data and can be poor for data that differ from them.

To test this, we trained the same network a second time with one change: **no training patient had contrast agent.** We then applied it to the simplified patient, who has an iodine rod.

### Animation 7.3: Low Noise, but an Incorrect Material

**How to read the animation.** The three pictures show the same patient: the true materials (left), the map of the first network (middle), and the map of the second network, which was trained without contrast agent (right). The red circle marks the error. In step 2, a plot appears below each network. It shows the mismatch, the counted minus the predicted photons, for each detector cell. A mismatch near zero means that the map agrees with the scan.
"""

# ╔═╡ 5f355aa3-bc3a-487c-898b-e68b0c48393c
md"""
**Our example** uses these steps:

1. For each tube voltage, two CT images of the slice are reconstructed, one from the odd angles and one from the even angles.
2. The network is trained with patches. The input is a patch from one image, and the known output is the central voxel of the same patch in the other image. After the training, the network is applied to both images, and the two results are averaged.
3. The ordered list of Section 5.5 turns the averaged images into material maps. These are the learned maps ``f^{\text{learned}}``.
4. The one-step method is applied with a new regularization. In Eq. (18), the regularization compares each voxel with its neighbors. In Eq. (23), it compares each voxel with the learned map:

```math
\min_{f}\; \underbrace{\sum_i \sum_{k=1}^{K} \Big[\lambda_{ik}(f) - Y_{ik} \ln \lambda_{ik}(f)\Big]\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{data term: agree with the counts (Eq. 18)}} \; + \; \beta\, \underbrace{\sum_{j} \sum_m \left(f_{m,j} - f^{\text{learned}}_{m,j}\right)^2\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{learned prior: agree with the learned maps}} \qquad \text{(Eq. 23)}
```

The data term is unchanged, so the expected count ``\lambda_{ik}(f)`` still contains the whole spectrum.

### Animation 7.5: Self-Supervised Training With One Scan

**How to read the animation.** The rows are the maps of lipid (yellow), contrast (purple), and calcium (brown). Columns 1 and 2 are the maps of the same slice from the odd angles and from the even angles. Column 3 shows the learned maps, and column 4 is the one-step result with Eq. (23). The true value of each rod is written at the left of its row.
"""

# ╔═╡ 47d19a14-1d3f-418b-9bbf-d6d0db6c8f62
md"""
**What each term contributes.** The learned maps (column 3) have less noise than the maps in columns 1 and 2. An error that is in both images remains, such as the low contrast from beam hardening (0.25, true 0.30). The data term contains the full spectrum and reduces this error. In the combined result (column 4), the noise is low and the contrast is 0.29.

In this simple patient, the regularization of Section 6 is at least as accurate, because its assumption of uniform regions is correct here. The training also decreased the lipid fraction from 0.49 in columns 1 and 2 to 0.44 (true 0.50). The data term hardly corrects this error, because lipid changes the photon counts only a little.

**How our example differs from Fang et al.**

- **Spectrum:** they use one attenuation value per energy bin, which does not correct beam hardening. We use the full spectrum.
- **Network:** they apply the network to the material maps and train it further in every iteration, so the counts also change the learned maps. Our network works on the kVp images and is trained once, so its maps stay fixed.

**Their results.** The comparison method was total variation, a regularization that favors uniform regions. In the simulation, the learned prior had a smaller average error. In the measured scans, the true values were unknown, and the learned prior stayed closer to the average of a direct solution. Total variation had lower noise for iodine and, in the photon-counting scan, slightly lower noise for soft tissue. The authors also limited the size of the network, because a large network starts to reproduce the noise of its training data. This is called **overfitting**. Training with two images that have independent noise reduces this problem.

**Training all iterations together.** The iterations of a one-step method can also be written as the layers of one network and trained as a whole. This is called **unrolling**. [Lantz and Ongie (2023)](https://doi.org/10.1109/ISBI53787.2023.10230700) used supervised training for 8 such iterations, each with a network inside. The calculation begins with a first network that estimates the maps directly from the scan. In simulated breast scans at 50 and 80 kVp, the average error of this first network alone was 0.0216. It decreased to 0.0213 after 100 further iterations with total variation and to 0.0209 with the 8 trained iterations. The accuracy was therefore similar, but the 8 trained iterations took 0.8 seconds per image, and the 100 iterations took 9 seconds.

[Ge et al. (2023)](https://doi.org/10.1088/1361-6560/ad00fb) trained four iterations with clinical scans at 90 and 140 kVp. In one patient who was not part of the training, the average error of the 60 keV image was 1.9% compared with the complete iterative calculation, and the computing time was about 100 times shorter. Both methods need known maps or complete iterative results for the training.

**A prior from material maps alone.** [Jiang et al. (2025)](https://doi.org/10.1109/TBME.2025.3543747) trained a **diffusion model**, a network that turns random noise into realistic water and calcium maps in many steps. The training uses only material maps and no scans, so the network contains no information about a scanner. The scanner enters later: during the calculation, each step is followed by a correction that uses the measured photon counts and the spectrum. For another scanner, only this correction changes, and the same network can be used again.

## 7.6 Application to a Chest

Patients with known material maps are rarely available for training. An alternative is **synthetic training data**, which are generated by a computer with known maps. We follow the idea of Gong et al. and train a network only with synthetic images of random ellipses, **without any chest**.

[Su et al. (2022)](https://doi.org/10.1002/mp.15413) used a related approach. They turned photographs of animals, fruits, and buildings into maps of water and bone and scanned these maps in a simulation. In their tests, a network trained with photographs could also be applied to rod phantoms, whereas a network trained with rod phantoms was less accurate for anatomy. The authors gave a possible reason: the rod phantoms contain only simple circles, whereas photographs contain complex structures and fine details. They concluded that more general training data are needed.

Shape is only one part of this variety. The results in Section 7.4 show that the **materials**, their **concentrations**, and the **scanner settings** of the training data are also important. Our synthetic images therefore vary the position, size, and orientation of the ellipses, their materials and concentrations, and the strength of the noise. They do not contain the fine structures of real tissue, and they were simulated for only one simplified scanner.

### Animation 7.6: Synthetic Training Data, Applied to a Chest

**How to read the animation.** Step 1 shows three of the synthetic training images. In step 2, the upper row is the one-step result of Section 6, and the lower row is the output of the network, with the maps of lipid (yellow), contrast (purple), and calcium (brown). The white square marks the aorta. Step 3 enlarges this square, and the bars on the right compare both methods with the true values (green).
"""

# ╔═╡ 0a53e25c-8243-4295-b7bf-5915c892d101
md"""
## 7.7 Advantages and Requirements of Learning-Based Methods

| | Chosen Rules (Sections 4 to 6) | Supervised Network (7.2, 7.3, 7.6) | Network Inside One Step (7.5) |
| :--- | :--- | :--- | :--- |
| **Where the physics enters** | Equations | Training data, and in some methods also the loss function | Data term of Eq. (23) |
| **Needed in advance** | Spectrum or calibration, attenuation, list of materials | Training data with known maps | Spectrum and attenuation, and a list if there are more materials than readings. Known maps, unless the training is self-supervised |
| **Noise reduction** | Regularization chosen by hand | Learned from the training data, often strong | Learned from the same scan or from known maps |
| **Computing time for a new scan** | Short to long | Short | Long, shorter when a few iterations are trained together |
| **New scanner setting** | New spectrum or calibration | Usually new training, unless several settings were in the training data | New spectrum, and new training if the iterations were trained together |
| **Material that is missing from the list or the training data** | Assigned to other materials | Assigned to other materials | Assigned to other materials |
| **Comparison with the photon counts** | Part of one-step methods | Separate step, or part of the training | Part of the method |

**When can a network be advantageous?** The methods of Sections 4 to 6 need a model or a calibration of the scanner and a chosen rule for the noise. In real scans, both are approximations. A network can learn effects that are difficult to model from measurements (Section 7.2). It can also use a large region around each voxel to reduce the noise (Section 7.3). For example, the average absolute iodine error of Gong et al. in a larger phantom was 0.66 mg/mL, compared with 1.57 mg/mL for a direct solution. The networks that we trained for this section are small and serve as examples. Their errors do not represent the accuracy of networks in clinical use.

**Training data are also a constraint.** The list of Section 5.5 restricts the maps to expected materials. Training data have a similar effect, because the network favors maps that resemble them. The maps alone do not show whether a patient is well represented by the training data. The noise of a map without regularization shows a part of its uncertainty. A learned map can have low noise even if it is incorrect, and this is also true for other methods with a strong regularization. Additional steps can help. For example, Li et al. use a second network that marks possible errors (Section 8.4). Three questions are therefore useful for every learning-based method:

1. Which patients, materials, and scanner settings were in the training data?
2. How were the known maps obtained, and how accurate are they?
3. Do the estimated maps agree with the measured photon counts?

### The Papers of This Section

| Paper | What It Adds, in Our Symbols |
| :--- | :--- |
| **[Zimmerman et al. (2020)](https://doi.org/10.1002/mp.13946)**, focus paper for rays | Four counts ``Y_{ik}`` to three path lengths ``A_{im}``. Shows how simulated or pooled measurements reduce the number of plates that each detector cell needs |
| **[Zhang et al. (2019)](https://doi.org/10.1002/mp.13489)**, focus paper for images | Two kVp images to bone and tissue maps, trained with clinical heads. Uses both images and a large region around each voxel for each map |
| **[Gong et al. (2020)](https://doi.org/10.1002/mp.14523)** | Photon-counting images to several maps, trained with phantoms and random shapes with real noise. Tested in a larger phantom and in one pig |
| **[Fang et al. (2021)](https://doi.org/10.1088/1361-6560/ac0afd)**, focus paper for one step | Self-supervised training of the prior with two images of the same slice (Noise2Noise), inside the iterations of Section 6. Needs no training patients |
| **[Niu et al. (2023)](https://doi.org/10.1109/TMI.2022.3231428)** | Self-supervised noise reduction with neighboring slices (Noise2Sim), tested with low-dose and photon-counting CT images. Works on the CT images and does not estimate materials |
| **[Su et al. (2022)](https://doi.org/10.1002/mp.15413)** | One network from the raw data to the maps: a part for rays, a fixed reconstruction, and a part for images. Trained with simulated scans of photographs for water and bone, and of rods for water and iodine. In measured solutions, the iodine errors were below 4%, and 8 to 18% with a similar network for images alone. An image-domain method without a network was similarly accurate at higher concentrations, but it had first measured the attenuation of iodine in the same phantom |
| **[Lantz and Ongie (2023)](https://doi.org/10.1109/ISBI53787.2023.10230700)** | Unrolls 8 one-step iterations with a network inside each one and trains them as a whole with 800 simulated breasts. Tested only in simulations |
| **[Ge et al. (2023)](https://doi.org/10.1088/1361-6560/ad00fb)** | Four one-step iterations, trained with clinical scans of five patients and one phantom |
| **[Jiang et al. (2025)](https://doi.org/10.1109/TBME.2025.3543747)** | A diffusion model as a prior for material maps, with a correction by the photon counts in every step |
| **[Bousse et al. (2024)](https://doi.org/10.1109/trpms.2023.3314131)** | A review of learning methods for spectral CT |

!!! tip "Section 7 Checkpoint"
    - **A neural network is a function with parameters.** Each neuron calculates a weighted sum and applies an activation function (Eq. 21).
    - **Training minimizes a loss function.** Backpropagation gives the gradient, and gradient descent changes the parameters (Eq. 22).
    - **Networks can replace a step of every family** or the complete calculation. The size of the input, such as one ray, several rays, or a whole image, is a choice of the design.
    - **They can learn effects that are difficult to model, reduce noise strongly, and are fast for a new scan.** The accuracy depends on how well the training data represent the patient and the scanner.
    - **Low noise does not show that a map is correct.** A comparison with the photon counts can find some of the errors.
    - **Next:** What is left when the scanner measures only one energy?
"""

# ╔═╡ 4dee72dd-96f8-45bd-98c9-40287053c6dc
md"""
# 8. Single-Energy Material Decomposition

**Focus paper.** [Xue et al. (2021)](https://doi.org/10.1109/tmi.2021.3051416) estimate the fractions ``f_m`` of several materials from **one** CT image. The image comes from a scan with one tube voltage (kVp), but their equations are written for one photon energy. The method also needs the attenuation of every pure material as an input. The authors measured these values in regions of the same image that were marked by hand. Section 8.1 explains why this step is partly circular.

Many CT scans are still made with one tube voltage, also on scanners that can measure two energies. In a survey with 83 responses, 64% of the spectral scanners used spectral imaging in fewer than 10% of the weekly examinations ([Tsapaki et al., 2025](https://doi.org/10.1186/s13244-025-02109-z)). Material maps from one reading would therefore be useful. **Single energy is an input, not a fifth family.** Methods of all four families (projection domain, image domain, one step, and learning-based) have been adapted to one reading.

**Why are more constraints needed?** One reading gives one equation, but a voxel or a ray can contain two or more materials, each with an unknown amount. The problem is then **underdetermined**: many combinations of materials agree with the same reading. A voxel can also contain only one material, such as pure water, but the reading alone does not show this. For one ray, these combinations form the line in step 3 of Animation 4.1. A second reading would add a second equation. Without it, the methods add constraints to select one of the possible solutions. The constraints are assumptions about the patient, and the CT image alone cannot confirm them:

| Family | Constraint | Published Example | Here |
| :--- | :--- | :--- | :--- |
| **Projection domain** (Section 4) | The known thickness of the patient | [Kis et al. (2012)](https://doi.org/10.1097/RCT.0b013e318267ab96) | 8.1 |
| **Image domain** (Section 5) | Sum-to-one, few materials per voxel, and neighbors | [Xue et al. (2020)](https://doi.org/10.1088/1361-6560/ab7503), [Xue et al. (2021)](https://doi.org/10.1109/tmi.2021.3051416) | 8.1 and 8.2 |
| **One step** (Section 6) | Materials that follow from the density, or regions with known materials. Some methods also use the small change of the spectrum in the patient, which the counts do contain | [Elbakri and Fessler (2003)](https://doi.org/10.1088/0031-9155/48/15/314), [Chen et al. (2025)](https://doi.org/10.1088/1361-6560/add789), [Wu et al. (2026)](https://doi.org/10.48550/arXiv.2505.08123) | 8.3 |
| **Learning-based** (Section 7) | Training data, often from scans with two or more energies | [Cong et al. (2020)](https://doi.org/10.1016/j.patter.2020.100128), [Li et al. (2023)](https://doi.org/10.1002/mp.16352), [Liu et al. (2025)](https://doi.org/10.3390/s25195960) | 8.4 |

Such constraints are not specific to one energy. Sections 5 to 7 used the same kinds of constraints with two readings, to estimate three materials per voxel, and more than three in the whole image.

**Example.** The simplified patient again, but only the scan at 80 kVp. The scan at 140 kVp is not used.

## 8.1 One Number per Ray, One Number per Voxel (Eq. 24)

**One ray.** We go back to the central ray of Section 4.1, before the contrast injection. It is 10.15 cm long in the patient. If this length is known, for example from the outline of the patient, then ``A_{\mathrm{w}} + A_{\mathrm{Ca}} = 10.15`` cm. This constraint is a second line in the plot of Animation 4.1, and the two lines cross at 0.15 cm of calcium, the true value. The result is only as accurate as the constraint. A length that is 1 mm too large gives 0.136 cm, and a central ray through the iodine rod in place of the calcium rod gives 0.25 cm of calcium, because the two materials also have to be known. [Kis et al. (2012)](https://doi.org/10.1097/RCT.0b013e318267ab96) solved every ray of simulated phantoms in this way, with the lengths taken from the outline in the CT image.

**One voxel.** Each voxel now has one CT number, which we convert to one attenuation ``\mu`` as in Section 5.1. The linear mixing model (Eq. 11) still holds, but there is only one equation. If a voxel contains only two materials ``a`` and ``b``, and the fractions add up to 1, its attenuation lies between those of the two pure materials. Its position between them gives the fraction:

```math
\hat{f}_b = \frac{\mu - \mu_a}{\mu_b - \mu_a}, \qquad \hat{f}_a = 1 - \hat{f}_b \qquad \text{(Eq. 24)}
```

Here, ``\mu`` is the measured attenuation of the voxel, and ``\mu_a`` and ``\mu_b`` are those of the two pure materials. All three belong to the 80 kVp image, so ``\mu_a`` and ``\mu_b`` are averages over its spectrum, as in Eq. (11). There is only one image, so the index ``k`` is left out. Equation (24) is a **linear interpolation** between the two pure materials, also called the **lever rule**. For example, a voxel halfway between water and pure contrast has a contrast fraction of 0.5.

The calcium rod has 360 HU in this image, which is 0.3094 per cm. Water has 0.2276 per cm, and pure calcium has 1.939 per cm. The calcium fraction is therefore ``(0.3094 - 0.2276) / (1.939 - 0.2276) = 0.048``, close to the true 0.05. The lever rule gives the same fraction in HU, because it uses only differences: ``(360 - 0) / (7521 - 0) = 0.048``.

### Animation 8.1: Two Solutions for One Attenuation Value

**How to read the animation.** The gray picture on the left is the CT image at 80 kVp. The white circle marks the rod in question: the calcium rod on the right side in steps 1 to 3, and the fatty rod at the top in step 4. In steps 2 and 3, each horizontal line on the right goes from pure water to a second pure material, and the orange arrow marks the measured attenuation on it. The numbers below the line are the attenuation of the two pure materials, per cm. The box next to a line shows the content that follows. In step 4, the bars show how much the lipid (yellow) lowers the attenuation and the contrast (purple) raises it, compared with water.
"""

# ╔═╡ 96f841ba-53dd-45ad-abb8-051b2fde8a0f
md"""
**Without contrast agent, one energy is sufficient in this patient (step 1).** Calcium is the only material that raises the attenuation above that of water, so the pair is known. The result is 0.048, compared with a true value of 0.050.

**With contrast agent, each list suits one of the two rods (step 2).** If contrast is allowed (middle picture), the calcium rod is assigned to contrast (purple). If it is not allowed (right picture), the iodine rod is assigned to calcium (brown). The reason is the order of the attenuation at 80 kVp: water has 0.2276 per cm, pure contrast 0.7038 per cm, and pure calcium 1.939 per cm. Both rods lie between water and contrast, so contrast is the closest material above them. This order depends on how concentrated the listed contrast is. With more than about 145 mg/mL of iodine, pure contrast would lie above calcium, and both rods would be assigned to calcium. The yellow dots, the yellow ring, and the yellow band between the rods are false lipid from noise, from voxels that contain air, and from beam hardening. A shorter list helps only when it is correct for the patient.

Xue et al. (2021) measured how different two materials must be. In seven simulated phantoms, two solutions became more and more similar. These simulations used one photon energy of 110 keV, so they contained no beam hardening, and the result does not include the circular problem of Section 8.1. The volume fractions, averaged over all materials, were 95% correct when the attenuations of the two solutions differed by 7.1%, and less correct below. In their simulated tests with four and five materials at 75 kVp, the fractions were 98.8% and 97.1% correct. The beam was hardened with 12 mm of aluminum before it reached the phantom, which reduces further changes of the spectrum. In a measured phantom at 125 kVp, the fractions were 97.7% correct, but the projections had first been corrected with an estimated spectrum, so that they were close to those of a single photon energy. In the patient, the true fractions were unknown, and the result was compared by eye with a scan without contrast agent. The accuracy for kVp images of patients therefore remains uncertain. The authors state that one energy cannot replace two, and that two materials with the same attenuation cannot be separated.

## 8.3 Information in the Photon Counts

Sections 6 and 7 compared the predicted photon counts of a map with the measured counts. Can this comparison also distinguish the two solutions for the calcium rod? The counts contain slightly more information than the image, because calcium and iodine change the spectrum differently. In Animation 8.3, patient A has the true calcium fraction of 0.05. Patient B has the contrast fraction with the most similar photon counts at 80 kVp. This fraction is 0.18, slightly above the 0.17 from the CT image. A one-step method for one energy uses this information.

### Animation 8.3: Two Patients With Nearly the Same Photon Counts

**How to read the animation.** Patient A is at the upper left and patient B at the lower left. The plots on the right show the photons of A minus the photons of B for each detector cell, at 80 kVp (orange, top) and at 140 kVp (teal, bottom). The gray band covers up to twice the noise of a ray in each direction. A curve inside the band means that single rays do not distinguish the two patients.
"""

# ╔═╡ ad0ac4b4-5e47-40d5-821f-d774d678c2be
md"""
The difference is small, so one-step methods for one energy often add constraints. [Elbakri and Fessler (2003)](https://doi.org/10.1088/0031-9155/48/15/314) assume that the fractions of water and bone in a voxel follow from its density, so each voxel has one unknown. [Chen et al. (2025)](https://doi.org/10.1088/1361-6560/add789) divide the image into regions with at most two known materials and add the sum-to-one constraint. In a measured phantom, the average iodine errors were at most 0.74 mg/mL with one scan and at most 0.47 mg/mL with two. [Wu et al. (2026)](https://doi.org/10.48550/arXiv.2505.08123) use the small difference itself: they estimate the maps and the spectrum together from one scan, so far without contrast agents.

## 8.4 Learning-Based Methods for One Energy

A learning-based method takes its constraint from the training data. If two solutions agree with the same image, the training data determine which one the network favors. To show this, we trained the network of Section 7.3 with the 80 kVp image alone, three times. The three groups of training patients differ only in how often a bright rod was calcium.

### Animation 8.4: Influence of the Training Data

**How to read the animation.** Each column is read from top to bottom.

- **First column:** the true content of the patient. The upper map shows the contrast, and the lower map shows the calcium. The iodine rod on the left is bright only in the contrast map, and the calcium rod on the right is bright only in the calcium map. The faint circle at the top is the fatty rod, which contains a little contrast. The gray circle is the outline of the patient.
- **Other columns:** each step adds one network. The ten small circles at the top are **not** a result. They show what this network was trained with: of ten bright rods in its training patients, the brown ones contained calcium, and the purple ones contained contrast. The arrow leads to the output of this network, again with the contrast map above the calcium map.
- **Numbers:** the white number below each rod is the average volume fraction in this rod.
"""

# ╔═╡ d9a3ae32-a3e1-4103-b5b5-1f80557e3ebf
md"""
The patient and the 80 kVp image are the same for all three networks. Only the training patients differ.

- **Mostly calcium in the training (second column):** both rods are bright in the calcium map and nearly black in the contrast map. The result is close to the true content for the calcium rod, but the iodine rod is assigned to calcium.
- **Equal numbers of both (third column):** both rods appear in both maps. The network gives each rod **about half of each solution**, a mixture that is in neither rod.
- **Mostly contrast (last column):** both rods are bright in the contrast map. The result is close to the true content for the iodine rod, but the calcium rod is assigned to contrast.

The fatty rod at the top is not visible in the 80 kVp image (Animation 8.1), and none of the three networks finds it. The lipid map is therefore not shown.

The mixture in the third column follows from the loss function of our network (Eq. 22): when the same input has two possible outputs, their average has the smallest squared error.

!!! info "Math Reminder: Why the Average?"
    Suppose that the input is the same in all training examples, but the known output is 0 in one half of them and 1 in the other half. An output ``a`` then has the loss ``L(a) = a^2 + (1 - a)^2`` for each pair of examples. The derivative ``L'(a) = 2a - 2(1 - a)`` is zero at ``a = 1/2``, which is the average of 0 and 1.

**The surroundings of a voxel provide further information.** Our network receives only a patch of 5 by 5 voxels. Networks for clinical images use larger regions, so they can learn from everything that the training images show repeatedly. This includes the position, size, shape, edges, and texture of organs, vessels, bones, calcifications, and lesions, and also which tissues usually lie next to each other. For example, a bright, thin arc at the edge of the chest is most likely a rib, and a small, very bright spot in the wall of a vessel is most likely a calcification. Such patterns can help to choose between two solutions with the same attenuation. They remain expectations from the training data, so an unusual patient can be assigned incorrectly. The published methods use different approaches:

- [Cong et al. (2020)](https://doi.org/10.1016/j.patter.2020.100128) train a network that turns an image at 140 kVp into images at 80 and 110 keV and then solve three materials per voxel with the sum-to-one constraint (Eq. 13). The errors of the keV images were below 2% in the test with one patient. The authors do not expect the network to separate materials with nearly the same attenuation and structure.
- [Li et al. (2023)](https://doi.org/10.1002/mp.16352) train with dual-energy scans of the chest and also compare the maps with the measured projections. In 13 test patients, the median error of the iodine maps from 140 kVp images was 0.73 mg/mL compared with dual-energy CT. A second network marks possible errors.
- [Liu et al. (2025)](https://doi.org/10.3390/s25195960) replace the second reading of each ray. A network learned to turn single-energy projections of mice into iodine and bone projections. For the training, all photons above 10 keV in a photon-counting detector were used as the single-energy input, and two energy thresholds gave the known output. The network was also applied to projections from a conventional detector, for which no known output was available.

The output of these networks depends on the training data, and it is less certain for a patient who differs from them. A comparison with the measured projections can reduce this risk.

## 8.5 In a Chest

The closest pair of Sections 8.1 and 8.2 is now applied to the 80 kVp image of the chest.

### Animation 8.5: The Plaque at One Energy

**How to read the animation.** The gray picture on the left is the enlarged aorta at 80 kVp, with lines to the blood and to the plaque. On the right, the first column is the contrast map (purple), and the second column is the calcium map (brown). The first row uses all materials in the list. Its calcium map is black, because the method finds no calcium. The second row leaves contrast out of the list, so a contrast map does not exist, and its place is gray. The third row is the one-step result from two energies.
"""

# ╔═╡ ab0bb65e-e644-48a3-97a3-1333d2944df0
md"""
The lever rule gives the same fractions in HU (Section 8.1), so we use the CT numbers of the image here. At 80 kVp, the plaque has 354 HU and the blood 559 HU. Pure contrast has 1,930 HU here and 2,093 HU in the simplified patient, because the beam hardens more in the larger chest. Soft tissue replaces water (Section 5.7) and has 46 HU. With all materials in the list (first row), Eq. (24) uses soft tissue and contrast for both: the blood gets a contrast fraction of 0.27, and the plaque gets 0.16, as if it were blood with less contrast agent. The vertebra is also assigned to contrast, because its CT number is lower than that of pure contrast, so the calcium map is empty. A reader could still recognize the plaque from its place on the wall and from its sharp edge. The CT number alone does not identify it.

## 8.6 When Can One Energy Be Sufficient?

This table is our own assessment and not a guideline. It follows from Eq. (24), from the examples of this section, and from the studies of Section 9.5.

| Situation | One Energy | Reason |
| :--- | :--- | :--- |
| **Calcium, no contrast agent** | Often sufficient | Only calcium is bright if urate, fresh blood, and metal can be excluded, as in the usual coronary calcium score |
| **Lipid and soft tissue, no contrast agent** | Often sufficient for averages over a region | The two CT numbers differ, but the noise is large compared with the difference |
| **Iodine, when a scan without contrast agent also exists** | Often sufficient | The difference between the two scans is the iodine, if the patient did not move and both scans use the same tube voltage and reconstruction |
| **Calcium next to contrast agent** | Limited when the CT numbers overlap | Two solutions for one attenuation value (Animation 8.1) |
| **Lipid and contrast agent in the same voxel** | Limited | Both effects can cancel |
| **Two dense materials, such as urate and calcium or fresh blood and iodine** | Limited when the CT numbers overlap | Different amounts can give the same CT number |

### The Four Families, With Two Readings and With One

| | Projection Domain (Section 4) | Image Domain (Section 5) | One Step (Section 6) | Learning-Based (Section 7) |
| :--- | :--- | :--- | :--- | :--- |
| **Solves** | Each ray | Each voxel, or all voxels with their neighbors | All rays and voxels | Rays, voxels, or a whole scan, with a trained network |
| **Energy alone separates** | Two materials, and one more per K-edge with enough bins | The same | The same | The same |
| **Constraints for further materials** | Known thickness, if available | Sum-to-one and a list | Sum-to-one and a list | Training data |
| **Constraints with one reading** | Thickness | Sum-to-one and a short list | Density or regions | Training data |
| **Typical reasons for errors** | Rays that differ between the readings, noise | Beam hardening, unsuitable list | Inexact spectrum, inaccurate initial estimate | A patient who differs from the training data |

### The Papers of This Section

| Paper | What It Adds, in Our Symbols |
| :--- | :--- |
| **[Xue et al. (2021)](https://doi.org/10.1109/tmi.2021.3051416)**, focus paper | Estimates ``f_m`` from one image with Eq. (25). The equations assume one photon energy, and the attenuation of the pure materials is measured in marked regions of the image. Measures how different two materials must be |
| **[Xue et al. (2020)](https://doi.org/10.1088/1361-6560/ab7503)** | The earlier version, with at most two materials in every voxel, the same initial estimate, and a neighbor term in place of the last two terms of Eq. (25). The attenuation of the pure materials is measured in the same way, and the simulations use single photon energies from 51 to 85 keV. Removes contrast agent from the scans of one patient at 120 kVp |
| **[Kis et al. (2012)](https://doi.org/10.1097/RCT.0b013e318267ab96)** | Solves each ray for two materials from one reading and the length of the ray in the patient. In simulated phantoms, the maps had less noise than with two readings, except when the noise of the images was very low |
| **[Cong et al. (2020)](https://doi.org/10.1016/j.patter.2020.100128)** | Learns keV images from one kVp image, then solves three materials per voxel |
| **[Li et al. (2023)](https://doi.org/10.1002/mp.16352)** | Learns water and iodine maps of the chest from one kVp scan, with a second network that marks possible errors |
| **[Liu et al. (2025)](https://doi.org/10.3390/s25195960)** | Learns iodine and bone projections from single-energy projections of mice |
| **[Elbakri and Fessler (2003)](https://doi.org/10.1088/0031-9155/48/15/314)** | One step for one energy: the density of a voxel determines its fractions of water and bone |
| **[Chen et al. (2025)](https://doi.org/10.1088/1361-6560/add789)** | One step for one energy, with regions of at most two known materials and the sum-to-one constraint |
| **[Wu et al. (2026)](https://doi.org/10.48550/arXiv.2505.08123)**, preprint | One step for one energy: maps and spectrum together from the raw data |



!!! tip "Section 8 Checkpoint"
    - **One reading gives one equation.** The amounts of two or more materials are then underdetermined.
    - **Equation (24) gives the fraction if the two materials are known.** The measured attenuation does not identify them.
    - **The attenuation of the pure materials is also an input.** In a kVp image, it depends on the spectrum at the voxel and therefore on the unknown content of the patient.
    - **Constraints help to select one solution** in each of the four families: a known thickness, a material list, a known relation to the density, or training data. The CT image alone cannot confirm them.
    - **Without contrast agent, one energy is often sufficient.** With contrast agent next to calcium, two energies provide information that one energy lacks.
    - **Next:** Section 9 compares the methods and discusses which one suits which clinical question.
"""

# ╔═╡ 17c20fac-2ce8-4659-b319-05db94a75db1
md"""
# 9. Comparison, Clinical Use, and Discussion

Sections 4 to 7 solved the same equations with the four families: projection domain, image domain, one step, and learning-based. Section 8 used one reading in place of two. This section puts five methods side by side, one of each family and one for a single energy, first with the simplified patient and then with the plaque of the XCAT patient. It then discusses clinical use: **which method suits which clinical question, and what should be checked before a map is used?**

## 9.1 One Patient, Five Methods, Six Scans

All methods are prepared for the first scan. Then one thing changes at a time:

| Scan | What Changes | Included in the Methods? |
| :--- | :--- | :--- |
| **1. Usual** | Nothing | – |
| **2. Fewer photons** | 20 times fewer photons | Yes (``\beta`` is reduced in proportion), but the network is not trained again |
| **3. Harder beam** | 1 mm of extra aluminum in the beam | No |
| **4. Moved 1 mm** | The patient moves by 1 mm between the two readings | No |
| **5. More material** | The rods hold 0.75 contrast and 0.20 calcium, more than in the training patients | No |
| **6. New setting** | The 140 kVp beam has no tin filter | Yes, but the network is not trained again |

The five methods are "Projection domain" (Section 4), "Image domain" (Section 5), "One step" (Section 6), "Network" (Section 7), and "Single energy" (Section 8). "Projection domain" also uses the list of Section 5.6, applied to its keV images, and "Image domain" uses the same list directly on the kVp images. The results come first, and the details of the comparison follow after them.

### Animation 9.1: Six Scans of the Same Patient

**How to read the animation.** Each step is one scan, and the five pictures are the results of the five methods for this scan. In every picture, the iodine rod is on the left (purple), the calcium rod is on the right (brown), and the fatty rod is at the top (yellow). The numbers below a picture are the averages in the rods, and the last line gives the true values.
"""

# ╔═╡ b887b798-86a7-4069-bd80-655d331b6eb7
md"""
### How the Comparison Was Done

Both readings follow the same rays in these scans, so that all five methods can be used. Each method is one simple example of its family, so the results do not describe every method of this family. The network was trained only for the setting of scan 1. Scans 2, 5, and 6 therefore test its generalization, and a network that is trained with several settings could behave differently.

The list of Section 5 used keV images, which start in the projection domain. The method "Image domain" therefore uses the same list directly on the kVp images:

| Method | Family | Steps |
| :--- | :--- | :--- |
| **Projection domain** | Projection domain, then list (Sections 4 and 5) | Water and iodine of each ray, then 70 and 140 keV images, then the list with neighbors of Section 5.6 |
| **Image domain** | Image domain (Section 5) | 80 and 140 kVp images, then the same list with neighbors |
| **One step** | One step (Section 6) | All maps from the photon counts, starting from the list on the kVp images, with voxels of 0.6 mm that are averaged to 1.7 mm |
| **Network** | Learning-based (Section 7) | The image network of Section 7.3 on the kVp images |
| **Single energy** | Image domain with one reading (Section 8) | The two-material rule of Section 8.2 on the 80 kVp image, with contrast agent and calcium both in the list |

- **Scan 1:** the usual 140 kVp beam passes a tin filter, which attenuates mostly its low energies.
- **Scan 2:** in the first three methods, ``\beta`` is reduced in the same proportion as the photons, so the neighbors keep the same influence relative to the measurements.
- **Scan 6:** the equations of the first three methods receive the new spectrum or the new attenuation values. The network keeps the parameters of its training. The single-energy method uses only the 80 kVp image, which does not change.

## 9.2 The Plaque Again

The simplified patient has no anatomy. The chest of the XCAT patient (Section 6.5) has one small region that matters for disease: the calcified plaque on the wall of the aorta, next to blood with contrast agent. Two scans at 80 and 140 kVp are given to four methods. The projection domain is left out, because no ray is measured twice and the rays would first have to be interpolated (Section 4.6). "Image domain" is the same method as in Section 9.1: the list with neighbors on the kVp images.

### Animation 9.2: The Same Plaque, Compared With the Truth

**How to read the animation.** Every small picture shows the same enlarged part of the aorta. The upper row is the contrast map (purple), and the lower row is the calcium map (brown). The first column shows the truth, with lines to the blood and to the plaque. Each further column is one method. A correct result has the blood only in the upper row and the plaque only in the lower row.
"""

# ╔═╡ 48a2d101-0f34-48d6-b714-75782c472992
md"""
## 9.3 Which Method for Which Question?

The clinical question comes first. It determines whether a **difference** is enough (is there calcium in this vessel?) or whether an **accurate number** is needed (how much iodine is in this tumor?). The table follows from our examples and from the papers of Sections 4 to 8. It is a starting point, not a guideline.

| Situation | Reasonable First Choice | Reason in This Notebook | Check First |
| :--- | :--- | :--- | :--- |
| **Both readings on the same ray, accurate iodine** | Projection domain (Section 4) | The spectrum is in the equation, so beam hardening is part of the model | Spectrum, scatter, noise at low dose, and any calcium or lipid that is not in the list |
| **Only the reconstructed images are available, or three or more materials without a K-edge** | Image domain (Section 5) | Needs no raw data. The sum-to-one constraint allows three materials per voxel, and a list allows more than three in the whole image. If the readings share rays, keV images reduce the beam hardening | kVp or keV images, materials in the list, beam hardening, scatter, movement, noise |
| **Raw data, readings on different rays, small differences** | One step (Section 6) | Uses every photon and needs no shared rays | Spectrum, scatter, movement between readings, number of iterations |
| **Many similar scans on one scanner, little computing time** | Network (Section 7) | Fast once trained, with little noise. Can also learn effects that are difficult to model (Section 7.2) | Every setting and patient group that was not in the training data |
| **One energy, no contrast agent, one bright material** | Image domain with one reading (Section 8) | Only one material is unknown | Whether a second bright material can be present, and whether the attenuation of the pure materials suits this scan and patient (Section 8.1) |

**A finished map from the scanner** often does not say which method was used. The last column is then the most useful one, and the material list has to be looked up or requested. If calcium is not in the list, a part of it is assigned to iodine. Lipid has the opposite effect: in a map of only water and iodine, lipid lowers the iodine value. This matters in a fatty liver.

The families can also be combined. The one-step method of Section 6 started from the list of Section 5, and the network of Section 7.5 learned a prior inside the one-step method.

## 9.4 From the Simulation to the Clinic

The scanner of Sections 4 to 8 is ideal. A real scanner adds the following effects, and each one enters a term of Eq. (3) or Eq. (4).

| Effect | What It Changes in Our Equations | What Was Measured |
| :--- | :--- | :--- |
| **Patient size** | More centimeters ``A_{im}``, so fewer photons ``Y_{ik}`` and a harder beam | With photon-counting CT, the average iodine error was 0.47 mg/mL in a medium phantom and −2.04 mg/mL in an extra-large one. With dual-source CT, it was 0.50 and 2.63 mg/mL ([Vrbaski et al., 2023](https://doi.org/10.1002/mp.16583)) |
| **Small vessels** | A voxel holds vessel and surroundings, so ``f_{m,j}`` is a mixture | In vessels of 6 mm and larger, the iodine error stayed below 0.9 mg/mL in the small and medium phantoms. In the large phantom, it reached 2.1 mg/mL in these vessels and 4.0 mg/mL in vessels of 4 mm ([Rybertt et al., 2025](https://doi.org/10.1093/bjr/tqaf181)) |
| **Dose** | Fewer photons sent, ``S_k(E)`` | In both studies, less dose did not significantly change the average iodine error of photon-counting CT. In the dual-source scanner of Vrbaski et al., it did. Photon-counting detectors remove most of the electronic noise, which does not decrease with the number of photons and is most important at low dose |
| **Spectra** | ``S_1(E)`` and ``S_2(E)`` become more or less different | In one dual-source scanner, the pair with the largest difference had the smallest median iodine error: −0.5% for 70 and 150 kVp with tin. The other pairs had −2.3% to −4.0% ([Pelgrim et al., 2017](https://doi.org/10.1007/s00330-017-4752-9)) |
| **Detector and scatter** | Photons are counted at a wrong energy or come from another direction | See the test below. With energy bins, one bin can also contain photons of another |
| **Movement** | The two readings see different ``A_{im}`` | Scan 4 of Animation 9.1, and the test below |

We add three of these effects to our own scan, one at a time. No method includes them in its model or in its training data, and no correction is applied. Clinical scanners correct for a part of these effects, so the errors in practice can be smaller:

- **Scatter.** Every detector cell receives extra photons: 5% of the number behind the middle of the patient.
- **Lost counts.** The detector misses 5% of the photons where nothing is in the beam, and fewer where few photons arrive. In a real detector, two photons can also be counted as one with a higher energy, which this test leaves out. The scanner multiplies every ray by the factor that is right for the open beam. Behind the patient, this factor is too large, so the rays appear up to 5% brighter than they are.
- **Movement during the scan.** The patient moves 1 mm while the tube turns once.

### Animation 9.3: Nine Scans, One at a Time

**How to read the animation.** Each step is one scan, each row is one method, and each column is one error: contrast in the iodine rod, calcium in the calcium rod, lipid in the fatty rod, and false lipid in the water. The rods and the methods are those of Animation 9.1. The last three scans show the new effects. A bar to the right means that the method finds too much of a material, and a bar to the left means too little. The false lipid in water should be zero and is given in percent of the volume. All numbers are averages of six scans with different noise.
"""

# ╔═╡ 9ec459ef-1db2-4be8-b8ac-4f1fe28cf104
let
    t = COMPARISON_REPEATS.table
    names = ("Projection domain", "Image domain", "One step", "Network", "Single energy")
    block(title, field, digits, truth) = begin
        row(k) = join(
            [
                digits == 2 ?
                    @sprintf("%.2f", max(s[k][field][2], 0.0)) :
                    @sprintf("%.3f", max(s[k][field][2], 0.0))
                for s in (t.usual, t.scatter, t.count_loss, t.drift)
            ],
            " | ",
        )
        rows = ["| $(names[k]) | $(row(k)) | $truth |" for k in 1:5]
        join(["| **$title** | | | | | |"; rows], "\n")
    end
    Markdown.parse(
        """
    | | Usual Scan | Scatter | Lost Counts | Slow Movement | True |
    | :--- | :---: | :---: | :---: | :---: | :---: |
    """ *
            join(
                [
                    block("Contrast in the iodine rod", :contrast, 2, "0.30"),
                    block("Calcium in the calcium rod", :calcium, 3, "0.050"),
                    block("Lipid in the fatty rod", :fat, 2, "0.50"),
                    block("False lipid in water", :false_fat, 2, "0"),
                ],
                "\n",
            ),
    )
end

# ╔═╡ f0254568-62a2-4c66-bd19-5b8ae6649ed7
md"""

These choices keep every number in this notebook open to inspection. A reader can change the patient, the photons, or the list and see what happens.

## 9.7 Open Questions

1. **An estimate of the uncertainty of each map.** In scan 6, the map of our network had an error that its low noise did not show. Predicted photon counts (Eq. 3) can be compared with the measured ones, also after a network. A large difference would show that the map does not agree with the scan.
2. **Shared test data.** Most papers use their own phantoms and patients. Open raw data with known materials would allow a fair comparison of all methods.
3. **More than two readings.** Photon-counting scanners offer more energy bins. How well they separate a contrast agent with a K-edge at a clinical dose depends on the noise (Sections 4.4 and 4.5).
4. **Studies that end with the patient.** Agreement of two scores is a first step. The next steps are decisions and outcomes.

!!! tip "Section 9 Checkpoint"
    - **Each method depends on its assumptions:** shared rays, one attenuation value per material, an accurate scanner model, representative training data, or known materials.
    - **A method is suitable when its assumptions are fulfilled** for the scan and for the clinical question.
    - **Our comparison uses small examples and an ideal scanner.** It shows the sources of the errors and does not rank the published methods.
    - **Next:** Section 10 summarizes the review.
"""

# ╔═╡ f04fbced-a57b-4637-a2e7-84a993d0efb9
md"""
# 10. Conclusion

A CT number is one number, and a voxel can contain many materials. Basis material decomposition describes the voxel with a few chosen basis materials. It uses readings at different energies, and constraints where the readings are not enough, to estimate **how much of each basis material** is needed. Real tissue is more than its basis materials, so the choice of the basis set is a part of every result.

**The methods of this review start from the same two equations. The third equation is added when there are more materials than readings:**

```math
\underbrace{A_{im} = \sum_j a_{ij} f_{m,j}\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{centimeters of each material on a ray (Eq. 2)}}
\qquad
\underbrace{\lambda_{ik} = \sum_E S_k(E)\, e^{-\sum_m A_{im}\, \mu_m(E)}\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{photons that arrive (Eq. 3)}}
\qquad
\underbrace{\sum_m f_{m,j} = 1\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{the voxel is full (Eq. 13)}}
```

The four families differ in the order of the steps and in the constraints that they use when the readings are not enough:

| Family | In One Sentence | It Works Well When |
| :--- | :--- | :--- |
| **Projection domain** (Section 4) | Solve the photons of each ray, then reconstruct the maps | Both readings follow the same ray, as measured or after interpolation |
| **Image domain** (Section 5) | Reconstruct the images, then solve each voxel with the sum-to-one constraint and a list | The list is correct and beam hardening is small or corrected |
| **One step** (Section 6) | Update the maps until they agree with the measured photons | The model of the scanner is accurate |
| **Network** (Section 7) | Train a function that calculates maps from readings, or a part of this calculation | The training data represent the patient and the scanner |

Single-energy CT (Section 8) is a type of input and not a fifth family. It provides one reading in place of two, which is less information. Each of the four families can use it with more constraints, and the map is correct only when these constraints are true for the patient, for example when calcium is the only bright material. An image-domain method also needs the attenuation of the pure materials, which depends on the spectrum and on the patient (Section 8.1).

Energy generally separates two materials, and one more for each contrast agent with a K-edge inside the detected spectrum. Every further basis material needs a constraint, such as sum-to-one, a list, or training examples. Neighbors lower the noise, but they do not add a material. **Seven questions help to judge a material map:**

1. How many materials can the readings separate (Section 4.5)? For iodine in the trunk of an adult, too few photons remain below the K-edge, so three materials usually need a constraint even with photon-counting CT (Section 4.4).
2. Which constraints were used: sum-to-one, a list, a thickness, or training examples (Sections 5 to 8)? Are they true for this patient?
3. Which basis set was chosen, and which material could be missing from it (Sections 3.1 and 7.4)?
4. Which spectrum belongs to the reading: a kVp image or a keV image (Section 5.4)? The spectrum also differs between detector cells, and an error of one cell becomes a ring in the maps (Section 4.2).
5. Do the readings share the same rays, were they interpolated to the same rays, or do they only show the same voxels (Section 4.6)?
6. Does the map explain the measured photons (Section 7.4)? A large difference is a warning, but a small one does not confirm the map. Different maps can give nearly the same counts at one energy (Section 8.3), and at two energies with three or more materials (Sections 4.5 and 6.4). Without the photons, compare the map with the CT images, and check a region with known content inside the field of view of both readings. For example, muscle should contain no calcium, and a simple cyst should contain no iodine.
7. Was the map tested for its task: the body size, the size of the structure, and the decision (Section 9)? A measured region should lie inside the field of view of both readings and away from edges, metal, and any calcium or lipid that is not in the list. Its standard deviation should be read together with its average. Values from two scans can be compared only if the scanner, the spectra, the method with its materials, the reconstruction, and the contrast injection were similar.

A map becomes useful for a patient when three things are true: it is accurate for this body size and this scanner setting, it separates the disease from its surroundings, and it changes a decision. The first can be tested with a phantom, the second with images like those in this notebook, and the third only in clinical studies.
"""

# ╔═╡ d6983e12-2749-4d4f-ac4b-9c57eae97de0
md"""
# Appendix: Code of the Notebook

The packages, data, and functions behind every section are collected here. Pluto runs cells in the order in which they depend on each other, so their place in the notebook has no effect.
"""

# ╔═╡ 138db6e6-95d1-4daa-ad6c-cbe071148600
md"""
## Imports
"""

# ╔═╡ d98203cb-6ebc-49e3-8a31-3c2284a6de98
# The records of the literature search with their labels (scripts/sort_literature.jl). The family of a method is learning-based
# when the decomposition is trained, and otherwise the domain in which the materials are separated.
function load_literature_corpus(csv_path::AbstractString)
    function parse_csv_row(line::AbstractString)
        fields = String[]
        buf = IOBuffer()
        in_quotes = false
        i = firstindex(line)
        while i <= lastindex(line)
            c = line[i]
            if in_quotes
                if c == '"'
                    nxt = nextind(line, i)
                    if nxt <= lastindex(line) && line[nxt] == '"'
                        write(buf, '"')
                        i = nextind(line, nxt)
                        continue
                    else
                        in_quotes = false
                    end
                else
                    write(buf, c)
                end
            else
                if c == '"'
                    in_quotes = true
                elseif c == ','
                    push!(fields, String(take!(buf)))
                else
                    write(buf, c)
                end
            end
            i = nextind(line, i)
        end
        push!(fields, String(take!(buf)))
        return fields
    end

    lines = readlines(csv_path)
    header = parse_csv_row(lines[1])
    col = Dict(name => idx for (idx, name) in enumerate(header))
    words(text) = String.(split(text, "; "; keepempty = false))
    family(domain, learning) = learning == "yes" ?
        "Learning-Based" :
        domain == "projection" ?
            "Projection Domain" :
            domain == "image" ?
                "Image Domain" :
                domain == "one step" ? "One Step" : "Several or Not Stated"
    return map(lines[2:end]) do line
        f = parse_csv_row(line)
        (
            year = parse(Int, f[col["year"]]),
            title = f[col["title"]],
            doc_type = f[col["doc_type"]],
            kind = f[col["kind"]],
            reason = f[col["reason"]],
            family = family(f[col["domain"]], f[col["learning"]]),
            input = words(f[col["input"]]),
            tested_on = words(f[col["tested_on"]]),
            materials = words(f[col["materials"]]),
        )
    end
end

# ╔═╡ 4b583f40-4dd8-4d39-9d60-cb56a08cc48b
TableOfContents(title = "Outline", depth = 2)

# ╔═╡ 0c289ea0-892e-4fce-b7d1-955e83a721d3
md"""
## Notebook Setup
"""

# ╔═╡ 0bdcc5b7-7fba-4998-a480-982a966efa14
REPO_ROOT = @__DIR__

# ╔═╡ bb420070-bd40-4d2b-9661-f993534108e2
RESULTS_DIR = mkpath(joinpath(REPO_ROOT, "results"))

# ╔═╡ da4d5236-74ca-4d01-acb1-5e5e46088da7
# The included papers of the literature search, the counts of the search, and the counts and the agreement of the readers.
LITERATURE = let
    records = load_literature_corpus(joinpath(RESULTS_DIR, "literature_corpus.csv"))
    (
        papers = filter(x -> x.kind != "excluded", records),
        n_read = length(records),
        search = parsefile(joinpath(RESULTS_DIR, "literature_search_meta.json")),
        sorting = parsefile(joinpath(RESULTS_DIR, "literature_sorting.json")),
    )
end;

# ╔═╡ 22ac1095-1b3c-4f68-8b6c-b10ba8bcbbf5
let
    papers = LITERATURE.papers
    kind(k) = count(x -> x.kind == k, papers)

    md"""
    # 2. Scoping Review of the Literature

    Many methods can separate the materials in a computed tomography (CT) scan. Sections 4 to 8 explain one or two methods of each family in detail. This section first shows the whole field and answers three questions:

    1. **Which methods** exist, and how has each family grown?
    2. **Which data and materials** do these methods use?
    3. **How were they tested:** in a simulation, a phantom, an animal or specimen, or patients?

    To answer them, six databases were searched for papers from $(LITERATURE.search["year_start"]) or later that separate the materials in a CT scan. Two artificial intelligence (AI) models read the title and abstract of $(LITERATURE.n_read) records, and $(length(papers)) papers were included. Of these papers, $(kind("method")) describe **methods**, $(kind("evaluation")) are **evaluations** of a scanner or a known method, $(kind("use")) **use** the decomposition for a medical question, and $(kind("review")) are **reviews**.

    This type of overview is called a **scoping review**. It searches and sorts the literature with fixed rules, as a systematic review does. It describes which evidence exists and does not combine results into one number. Section 2.1 shows the results. Section 2.2 describes the search, the sorting, and the tests of the sorting, and Section 2.3 gives the limits.

    ## 2.1 What the Papers Show

    ### Animation 2.1: Five Decades of Material Decomposition

    How fast has the field grown, how do the methods separate the materials, and on what were they tested?

    **How to read the animation.** The plot on the left has one bar per year. The light bar is the number of all papers, and the dark bar is the number of papers on methods. The bars on the right count the papers on methods up to the year in the title: the upper group sorts them by family, and the lower group sorts them by the type of test. The year 2026 ends with the search date.
    """
end

# ╔═╡ 37cf59e8-3843-4df8-878f-6f1ab9e28239
let
    c, sorting, search = LITERATURE.search["counts"], LITERATURE.sorting, LITERATURE.search
    papers = LITERATURE.papers
    lists, agree, recall = sorting["reference_lists"],
        sorting["agreement"],
        sorting["recall"]
    human, families = sorting["human_studies"], sorting["human_families"]
    pct(a, b) = round(Int, 100 * a / b)
    excluded(k) = sorting["search"][k] + lists[k]
    terms(k) = join(search["terms"][k], ", ")

    md"""
    ## 2.2 How the Papers Were Found and Sorted

    The results above depend on which papers were found and how they were sorted. The report follows PRISMA-ScR, the reporting guideline for this type of review, and PRISMA-S, the guideline for literature searches.

    ### Search

    Six databases were searched on $(search["search_date_label"]): PubMed, Europe PMC, arXiv, medRxiv (through Europe PMC), OpenAlex, and Scopus. OpenAlex and Scopus also contain the conference papers of IEEE and SPIE. Scopus needs a license, so its results were exported from its website. A record had to have these words in its title or abstract:

    | Group | Terms |
    | :--- | :--- |
    | **CT** | $(terms("ct")) |
    | **Decomposition** | $(terms("core")) |
    | **Wider Terms** (only together with a spectral term) | $(terms("wide")) |
    | **Spectral** | $(terms("spectral")) |

    A search with terms misses papers that use other words. The reference lists of the $(sorting["key_papers"]) key papers and reviews in `scripts/fetch_references.jl` were therefore added from OpenAlex. A reference was added if it is an English paper with a CT term and a spectral or material term.

    Duplicates were merged by their DOI, PubMed number, and title, and a preprint was merged with its article. No review protocol was registered, no published search filter was used, the search was not peer reviewed, and no authors were contacted.

    ### Selection

    A record was included if it is an English journal article, conference paper, or preprint from $(search["year_start"]) or later, and if it separates X-ray CT data of a medical object into two or more materials or basis functions. Papers that evaluate, use, or review such a result are included. Papers with only monoenergetic images, effective atomic numbers, or CT numbers at two energies are not.

    | Step | Records |
    | :--- | ---: |
    | PubMed, Europe PMC, arXiv, medRxiv, OpenAlex, Scopus | $(c["pubmed_raw"]), $(c["europepmc_raw"]), $(c["arxiv_raw"]), $(c["medrxiv_raw"]), $(c["openalex_raw"]), $(c["scopus_raw"]) |
    | All databases | $(c["total_raw"]) |
    | Duplicates | −$(c["duplicates_removed"]) |
    | Other type or year of publication, not English, or terms absent | −$(c["excluded_type"] + c["excluded_language"] + c["excluded_terms"]) |
    | Added from reference lists | +$(sorting["listed_papers"]) |
    | Added because this review cites them | +$(sorting["known_papers"]) |
    | **Title and abstract read** | **$(LITERATURE.n_read)** |
    | No material decomposition | −$(excluded("no material decomposition")) |
    | Not CT | −$(excluded("not CT")) |
    | Not medical | −$(excluded("not medical")) |
    | Too little text | −$(excluded("too little text")) |
    | **Included** | **$(length(papers))** |

    ### Reading and Sorting

    The records were sorted with AI, using explicit [written rules](https://github.com/MolloiLab/review-material-decomposition/blob/main/results/literature_rules.md) that were refined with 75 records before the full reading. The joint statement of Cochrane, the Campbell Collaboration, JBI, and the Collaboration for Environmental Evidence ([doi:10.11124/JBIES-25-00480](https://doi.org/10.11124/JBIES-25-00480)) accepts AI if the authors remain responsible, justify and test the use, provide human oversight, and publish the inputs and outputs where possible. In this review, the authors are responsible for the rules, the labels, and the conclusions, AI models did the sorting, and the labels were tested against published decisions of human experts.

    **Two independent readers.** Two AI models (Claude Sonnet 5.6 and Claude Haiku 5.5, Anthropic) read the title and abstract of every record. They agreed on inclusion for $(round(Int, 100 * agree["included"]["agree"]))% of the records (Cohen's kappa $(round(agree["included"]["kappa"]; digits = 2)), where 1 is perfect agreement and 0 is agreement by chance) and on the domain of the method for $(round(Int, 100 * agree["domain"]["agree"]))% (kappa $(round(agree["domain"]["kappa"]; digits = 2))). A third model (Claude Opus 5.6) decided the $(pct(sorting["changed_or_decided"], LITERATURE.n_read))% of the records with a difference in any detail, with additional rules for difficult cases. It also sorted $(sorting["check"]["records"]) randomly chosen records on which the two readers agreed, without seeing their labels, and made the same decision on inclusion for $(sorting["check"]["same_inclusion"]) of them. For $(sorting["from_full_text"]) papers with a missing, wrong, or unclear abstract in the databases, the labels follow from the full text.

    **Two tests with human decisions.**

    | Decision of Human Experts | Same Decision by the AI Readers |
    | :--- | :--- |
    | $(human["wanted"]) studies selected for a result of material decomposition | $(human["wanted_included"][1]) and $(human["wanted_included"][2]) included |
    | $(human["others"]) studies selected for another topic | $(human["others_excluded"][1]) and $(human["others_excluded"][2]) excluded |
    | Domain of $(families["compared"]) methods, from the sections of the review of Bousse et al. | $(families["same"]) with the same domain |

    The studies come from $(human["reviews"]) published systematic reviews, and the readers did not know the source. The review of Bousse et al. cites $(families["cited"]) methods in its three sections. Methods that were excluded here, that are cited for two domains, or whose abstract does not state the domain were left out. For comparison, single human readers made a wrong decision for 10.8% of the abstracts in 25 systematic reviews ([doi:10.1371/journal.pone.0227742](https://doi.org/10.1371/journal.pone.0227742)).

    **Influence of the reader.** The main percentages of the results above change by at most $(round(sorting["largest_change"]; digits = 1)) percentage points if the labels of only one reader are used.

    ## 2.3 Limits of the Scoping Review

    The labels describe what the title and abstract state, so a test that is only described in the full text is missing. To measure how much the search misses, we compared it with the reference lists of the key papers. Of $(recall["methods"]["relevant"]) papers on methods in these lists, the terms alone found $(recall["methods"]["found"]), or $(pct(recall["methods"]["found"], recall["methods"]["relevant"]))%. The others were added from the lists. Papers that neither the terms nor these lists contain are still missing, so the true share may be lower. The search is not complete for clinical studies that only use the maps, because their abstracts often name the product, such as a virtual non-contrast image, and not the decomposition. Only $(human["wanted_in_map"]) of the $(human["wanted"]) clinical studies in the first test are among the included papers. The conclusions therefore concern only the methods. No person checked the labels of individual records, and the two tests cover only the inclusion and the domain. All three AI models come from one company, so their agreement shows that they are consistent, not that they are correct. The scoping review counts papers and does not judge their quality.

    Every record with its labels is in `results/literature_corpus.csv`, the labels of each reader are in `results/literature_labels.csv`, and the exact queries are in `results/literature_search_meta.json`.
    """
end

# ╔═╡ 1131e71c-91be-4736-ad12-e301ce68cbf0
# The table of Section 2: for every family of methods, the number of papers with each input and each kind of test.
FAMILY_COUNTS = let
    methods = filter(x -> x.kind == "method", LITERATURE.papers)
    families = (
        "Projection Domain",
        "Image Domain",
        "One Step",
        "Learning-Based",
        "Several or Not Stated",
    )
    summary(name, rows) = (
        name = name,
        papers = length(rows),
        recent = count(x -> x.year >= 2021, rows),
        single = count(x -> "single energy" in x.input, rows),
        dual = count(x -> "dual energy" in x.input, rows),
        more = count(x -> "three or more energies" in x.input, rows),
        simulation = count(x -> "simulation" in x.tested_on, rows),
        phantom = count(x -> "phantom" in x.tested_on, rows),
        specimen = count(x -> "animal or specimen" in x.tested_on, rows),
        patients = count(x -> "patients" in x.tested_on, rows),
    )
    [
        [summary(f, filter(x -> x.family == f, methods)) for f in families]
        summary("All Methods", methods)
    ]
end

# ╔═╡ cae1797c-c1f7-46b9-a437-f63b1d544360
let
    papers, all = LITERATURE.papers, FAMILY_COUNTS[end]
    pct(a, b) = round(Int, 100 * a / b)
    material(m) = count(x -> x.kind == "method" && m in x.materials, papers)
    family = Dict(f.name => f for f in FAMILY_COUNTS)
    image, learned = family["Image Domain"], family["Learning-Based"]
    raw = (family["Projection Domain"], family["One Step"])
    columns = (:name, :papers, :recent, :simulation, :phantom, :specimen, :patients)
    row(f) = "| " * join((getfield(f, k) for k in columns), " | ") * " |"
    count_table = Markdown.parse(join(
        [
            "| Family | Papers | Since 2021 | Simulation | Phantom | Animal or Specimen | Patients |"
            "| :--- | ---: | ---: | ---: | ---: | ---: | ---: |"
            row.(FAMILY_COUNTS)
        ],
        "\n",
    ))

    md"""
    The table gives the numbers behind the bars on the right side of Animation 2.1. Each row is one family. A method counts as learning-based if the decomposition is trained, and otherwise belongs to the domain in which the materials are separated. A method that was tested in two ways counts in two columns.

    $(count_table)

    **Which methods?** Most papers are recent, as the plot on the left side of the animation shows. Only $(count(x -> x.year < 2006, papers)) of the $(length(papers)) papers were published before 2006, and $(pct(count(x -> x.year >= 2016, papers), length(papers)))% were published in 2016 or later. Learning-based methods have grown the fastest. They are $(pct(learned.papers, all.papers))% of all methods and $(pct(learned.recent, all.recent))% of the methods published since 2021.

    **Which data and materials?** Two energies are the most common input, with $(all.dual) papers. Three or more energies follow with $(all.more) papers, and a single energy with $(all.single). A paper can use several inputs, and some abstracts do not state the number of energies. The materials named most often are calcium or bone in $(material("calcium or bone")) papers, water or soft tissue in $(material("water or soft tissue")), and iodine in $(material("iodine")). Fat in $(material("fat")) papers and gadolinium in $(material("gadolinium")) follow.

    **How were they tested?** Most methods were tested where the true materials are known. $(pct(all.simulation, all.papers))% of the methods were tested in a simulation and $(pct(all.phantom, all.papers))% in a phantom, but only $(pct(all.patients, all.papers))% in patients. The share is $(pct(learned.patients, learned.papers))% for learning-based methods, $(pct(image.patients, image.papers))% for the image domain, and $(pct(sum(f.patients for f in raw), sum(f.papers for f in raw)))% for the projection domain and one step together. One likely reason is that the raw data of clinical scanners are rarely available to researchers.
    """
end

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c01
# One color has one meaning in every animation and figure. Materials: water, lipid, calcium, and iodine. X-rays: `ray` for the low
# energy and `high` for the high energy. `answer` is a solution or a true value, and `danger` is an error. Black and gray are models and equipment.
const FIG_STYLE = (
    water = "#2f6fe0",
    fat = "#f2b705",
    calcium = "#74391c",
    iodine = "#8e3bd6",
    body = "#cfe0fb", # water of the patient
    rod = "#c3a79a",  # water with 5% calcium
    ray = "#f26a1b",
    high = "#0d8a8f",
    answer = "#1c9a50",
    danger = "#d4183d",
    tube = "#4a5568",
    cell = "#d9dfe7",
    muted = "#bcc4ce",
    gray_dark = "#52606d",
    gray_light = "#d8dee6",
    text = "#1f2933",
    subtitle = "#4b5563",
    spine = "#1f2937",
    base_fs = 22,
    label_fs = 23,
    tick_fs = 20,
    spine_lw = 1.6,
    tick_size = 7.0,
)

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c05
function standard_axis(pos; kwargs...)
    return Axis(
        pos;
        xlabelsize = FIG_STYLE.label_fs,
        ylabelsize = FIG_STYLE.label_fs,
        xticklabelsize = FIG_STYLE.tick_fs,
        yticklabelsize = FIG_STYLE.tick_fs,
        xticksize = FIG_STYLE.tick_size,
        yticksize = FIG_STYLE.tick_size,
        xtickwidth = FIG_STYLE.spine_lw,
        ytickwidth = FIG_STYLE.spine_lw,
        spinewidth = FIG_STYLE.spine_lw,
        bottomspinecolor = FIG_STYLE.spine,
        leftspinecolor = FIG_STYLE.spine,
        xgridvisible = false,
        ygridvisible = false,
        topspinevisible = false,
        rightspinevisible = false,
        kwargs...,
    )
end

# ╔═╡ f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c06
function b64_val(c::UInt8)::Int
    if c >= UInt8('A') && c <= UInt8('Z')
        return Int(c - UInt8('A'))
    elseif c >= UInt8('a') && c <= UInt8('z')
        return Int(c - UInt8('a')) + 26
    elseif c >= UInt8('0') && c <= UInt8('9')
        return Int(c - UInt8('0')) + 52
    elseif c == UInt8('+')
        return 62
    else
        return 63
    end
end

# ╔═╡ 4b8d515a-cb2f-452b-a77a-8ebe33048a40
function decode_vec(p)::Vector{Float64}
    s::String = p.s
    n::Int = p.n
    vmin::Float64 = p.vmin
    vmax::Float64 = p.vmax
    cu = codeunits(s)
    out = Vector{Float64}(undef, n)
    scale = (vmax - vmin) / 262143.0
    for i in 1:n
        b1 = b64_val(cu[3 * i - 2])
        b2 = b64_val(cu[3 * i - 1])
        b3 = b64_val(cu[3 * i])
        q = (b1 << 12) | (b2 << 6) | b3
        out[i] = vmin + Float64(q) * scale
    end
    return out
end

# ╔═╡ 4f5b2649-ecb4-43a4-b90d-a3217f90aa66
function decode_mat18(p)::Matrix{Float64}
    s::String = p.s
    nx::Int = p.nx
    ny::Int = p.ny
    vmin::Float64 = p.vmin
    vmax::Float64 = p.vmax
    cu = codeunits(s)
    out = Matrix{Float64}(undef, nx, ny)
    scale = (vmax - vmin) / 262143.0
    n = nx * ny
    for i in 1:n
        b1 = b64_val(cu[3 * i - 2])
        b2 = b64_val(cu[3 * i - 1])
        b3 = b64_val(cu[3 * i])
        q = (b1 << 12) | (b2 << 6) | b3
        out[i] = vmin + Float64(q) * scale
    end
    return out
end

# ╔═╡ e815c644-dbc7-4708-8ae0-26232fed5637
md"""
## Helper Functions

Each function, constant, and result has its own cell, so that a change runs only the cells that need it.

### Animations and Drawing
"""

# ╔═╡ 7769cb3b-9687-420e-9ab2-867d6eebe0d7
begin
    # A figure that plays as a loop: `base` is drawn once, and the `frames` (transparent figures of the same size)
    # are recorded by WasmMakie and replayed on a second canvas on top of it. `ticks` lists which frames to draw,
    # in order, at each tick, so that still parts and held frames are stored only once. A play button
    # and a timeline sit below the picture.
    struct LoopingFigure
        base::Figure
        frames::Vector{Figure}
        fps::Float64
        ticks::Vector{Vector{Int}}
    end

    LoopingFigure(base::Figure, frames::Vector{Figure}, fps::Float64) = LoopingFigure(
        base,
        frames,
        fps,
        [[i] for i in 1:length(frames)],
    )
end

# ╔═╡ 4f659826-ff7b-4955-bc18-1ededd487711
# The canvas commands that WasmMakie records for one figure.
function canvas_commands(f::Figure)
    r = WasmMakie.RecordingCtx(; canvas_w = f.width, canvas_h = f.height)
    WasmMakie.render!(f, r)
    return WasmMakie.to_json(r)
end

# ╔═╡ 8b12f599-3cb4-4783-9d55-85829cf9923d
function Base.show(io::IO, mime::MIME"text/html", lf::LoopingFigure)
    w = round(Int, lf.base.width)
    h = round(Int, lf.base.height)
    streams = [canvas_commands(f) for f in lf.frames]
    data = replace("[" * join(streams, ",") * "]", "</" => "<\\/")
    print(io, "<div class=\"looping-figure\" style=\"position:relative\">")
    show(io, mime, lf.base)
    print(
        io,
        """
        <script>
        {
        const me = (typeof currentScript !== "undefined" && currentScript) || document.currentScript;
        const box = me.closest(".looping-figure");
        $(WasmMakie.js_glue())
        $(WasmMakie.replay_js())
        // every recorded frame starts by clearing the canvas, which would erase the layer below it
        const frames = $(data).map((f) => f.filter((c) => c.op !== "clear_rect")), ticks = [$(join(["[" * join(k .- 1, ",") * "]" for k in lf.ticks], ","))], specs = $(WasmMakie.js_specs());
        const top = document.createElement("canvas");
        top.className = "looping-top";
        const token = {};
        box.loopToken = token; // a newer player in the same figure stops this one
        box.querySelectorAll("canvas.looping-top").forEach((old) => old.remove());
        top.style.position = "absolute";
        top.style.cursor = "pointer";
        let playing = !matchMedia("(prefers-reduced-motion: reduce)").matches;
        let visible = true, alive = true, last = -1, before = 0, pos = 0; // pos: the position in the loop, in ticks
        box.querySelectorAll(".looping-bar").forEach((old) => old.remove());
        const bar = document.createElement("div"), button = document.createElement("button"), line = document.createElement("input");
        bar.className = "looping-bar";
        bar.style.cssText = "display:flex;align-items:center;gap:12px;margin:4px 0 0";
        button.type = "button";
        button.style.cssText = "width:64px;padding:3px 0;border:1px solid #cbd5e1;border-radius:6px;background:#f8fafc;color:#1f2933;font:600 13px sans-serif;cursor:pointer";
        line.type = "range"; line.min = 0; line.max = ticks.length - 1; line.step = 1; line.value = 0;
        line.setAttribute("aria-label", "Position in the animation");
        line.style.cssText = "flex:1;height:10px;margin:0;padding:0;border:0;border-radius:5px;appearance:none;cursor:pointer";
        const play = (on) => { playing = on; button.textContent = on ? "Pause" : "Play"; };
        play(playing);
        button.onclick = () => play(!playing);
        line.oninput = (e) => { e.stopPropagation(); play(false); pos = Number(line.value); };
        bar.append(button, line);
        box.appendChild(bar);
        const place = () => {
          const c = box.querySelector(".wasmmakie-figure canvas:not(.looping-top)");
          if (!c || c.dataset.wasmmakieDone !== "1") return false;
          if (top.parentNode !== c.parentNode) {
            c.parentNode.style.position = "relative";
            c.parentNode.querySelectorAll("canvas.looping-top").forEach((old) => old.remove());
            c.parentNode.appendChild(top);
          }
          return c;
        };
        const draw = (k, c) => {
          canvas2d_setup_hidpi(top, $(w), $(h));
          top.style.left = c.offsetLeft + "px";
          top.style.top = c.offsetTop + "px";
          top.style.width = c.clientWidth + "px";
          top.style.height = c.clientHeight + "px";
          const g = top.getContext("2d");
          g.save(); g.setTransform(1, 0, 0, 1, 0, 0); g.clearRect(0, 0, top.width, top.height); g.restore();
          for (const i of k) replayCommands(frames[i], top, canvas2d_imports, specs);
        };
        const tick = (now) => {
          if (!alive || box.loopToken !== token) { top.remove(); return; }
          requestAnimationFrame(tick);
          const c = place();
          if (!c || !visible) return;
          if (playing) pos = (pos + Math.min(now - before, 250) * $(lf.fps) / 1000) % ticks.length;
          before = now;
          const k = Math.floor(pos);
          if (last < 0 || String(ticks[k]) !== String(ticks[last])) draw(ticks[k], c);
          line.value = k;
          const part = 100 * k / Math.max(ticks.length - 1, 1);
          line.style.background = "linear-gradient(to right, #1f2933 " + part + "%, #e2e8f0 " + part + "%)";
          last = k;
        };
        top.onclick = () => play(!playing);
        new IntersectionObserver((e) => { visible = e[e.length - 1].isIntersecting; }).observe(box);
        if (typeof invalidation !== "undefined") invalidation.then(() => { alive = false; });
        requestAnimationFrame((now) => { before = now; tick(now); });
        }
        </script></div>
        """,
    )
    return nothing
end

# ╔═╡ 0b9d475a-10d9-4950-ac6d-0eb449337d9b
# An axis at a fixed pixel rectangle (left, right, bottom, top), so that base and frames line up exactly.
function stage_axis(fig::Figure, l, r, b, t, xl, yl)
    ax = Axis(fig; bbox = BBox(l, r, b, t), backgroundcolor = :transparent)
    hidedecorations!(ax)
    hidespines!(ax)
    xlims!(ax, xl[1], xl[2])
    ylims!(ax, yl[1], yl[2])
    return ax
end

# ╔═╡ 6a475dfb-8eb3-4d97-a77d-eb5b67732205
circle_pts(cx, cy, r; n = 61) = [
    (cx + r * cos(t), cy + r * sin(t))
    for t in range(0.0, 2.0 * pi; length = n)
]

# ╔═╡ 812914c6-b191-4db1-8436-06890157bd24
# A color between two others: `t` = 0 gives `a`, and `t` = 1 gives `b`.
function blend(a::String, b::String, t::Float64)
    part(k) = parse(Int, a[k:(k + 1)]; base = 16) * (1.0 - t) +
        parse(Int, b[k:(k + 1)]; base = 16) * t
    return "#" * join(string(round(Int, part(k)); base = 16, pad = 2) for k in (2, 4, 6))
end

# ╔═╡ ca6f9042-9920-4900-aa95-3c161a4441f9
# A flat shape becomes a solid: its edges are drawn back by `depth`, and the light comes from the upper left. The front stays exact, so
# that rays and lengths can be read from it. `pts` is a convex polygon. With several solids side by side, all sides are drawn first.
function put_solid!(
    ax::Axis,
    pts,
    depth::Tuple{Float64, Float64},
    col::String;
    sides::Bool = true,
    front::Bool = true,
    width::Float64 = 2.0,
)
    m = length(pts)
    turn = sum(
        pts[i][1] * pts[mod1(i + 1, m)][2] - pts[mod1(i + 1, m)][1] * pts[i][2]
        for i in 1:m
    )
    ink = blend(col, "#000000", 0.5)
    round_ = m > 8 # many short sides: one smooth surface with one outline
    outline = Vector{Tuple{Float64, Float64}}[]
    seen = falses(m)
    for i in 1:(sides ? m : 0)
        p, q = pts[i], pts[mod1(i + 1, m)]
        long = hypot(q[1] - p[1], q[2] - p[2])
        long < 1.0e-9 && continue
        nx = sign(turn) * (q[2] - p[2]) / long
        ny = sign(turn) * (p[1] - q[1]) / long
        nx * depth[1] + ny * depth[2] > 0.0 || continue
        seen[i] = true
        light = 0.85 * ny - 0.5 * nx
        shade = light > 0.0 ?
            blend(col, "#ffffff", 0.35 * light) :
            blend(col, "#000000", (round_ ? 0.0 : 0.12) - 0.45 * light)
        poly!(
            ax,
            [p, q, q .+ depth, p .+ depth];
            color = shade,
            strokecolor = round_ ? shade : ink,
            strokewidth = round_ ? 1.5 : width,
        )
        round_ && push!(outline, [p .+ depth, q .+ depth])
    end
    if round_
        for i in 1:m
            # the two edges where the surface turns away
            seen[i] != seen[mod1(i - 1, m)] && push!(outline, [pts[i], pts[i] .+ depth])
        end
        for line in outline
            lines!(ax, first.(line), last.(line); color = ink, linewidth = width)
        end
    end
    front && poly!(ax, pts; color = col, strokecolor = ink, strokewidth = width)
    return nothing
end

# ╔═╡ 2d772906-33a9-4f45-a1c3-a613e0a58e04
# A box that lets light through, such as the front layer of a detector: the beam behind its front stays visible.
function put_clear!(ax::Axis, pts, depth::Tuple{Float64, Float64}, col::String)
    ink = blend(col, "#000000", 0.5)
    up, side = [pts[3], pts[4]], [pts[2], pts[3]]
    for (q, a) in (
            (vcat(up, [p .+ depth for p in reverse(up)]), 0.4),
            (vcat(side, [p .+ depth for p in reverse(side)]), 0.4),
            (pts, 0.3),
        )
        poly!(ax, q; color = (col, a), strokecolor = ink, strokewidth = 2)
    end
    return nothing
end

# ╔═╡ d3272db3-34d2-4d95-81db-cab063a07c62
# The depth of the tube, the slabs, and the detector in the side views, in pixels.
const DEPTH = (28.0, 18.0)

# ╔═╡ cb6f9ce4-5e4c-4427-b1a0-ae1d68663158
# The patient as a cylinder that lies along the table. The front is the slice of the scan, and `rods` holds (x, y, color) of each rod.
function put_patient!(
    ax::Axis,
    x::Float64,
    y::Float64,
    r::Float64,
    depth::Tuple{Float64, Float64};
    rods = (),
    r_rod::Float64 = 0.0,
)
    put_solid!(ax, circle_pts(x, y, r; n = 91)[1:90], depth, FIG_STYLE.body; width = 3.0)
    for (x_r, y_r, col) in rods
        poly!(
            ax,
            circle_pts(x_r, y_r, r_rod);
            color = col,
            strokecolor = blend(col, "#000000", 0.5),
            strokewidth = 3,
        )
    end
    return nothing
end

# ╔═╡ 24c48661-4b13-4772-bee8-814ba041cd17
# A mark on an image: a white line with a black edge. A mark in another color has a white edge.
function put_mark!(ax::Axis, pts, col::String = "#ffffff")
    edge = col == "#ffffff" ? "#000000" : "#ffffff"
    lines!(ax, first.(pts), last.(pts); color = edge, linewidth = 8)
    lines!(ax, first.(pts), last.(pts); color = col, linewidth = 4)
    return nothing
end

# ╔═╡ 5c0e7a52-6f0b-4d0e-9a35-2b1c8e4f7d10
# A thin white line with a dot at the place in an image that it names.
function put_pointer!(ax::Axis, x0::Float64, y0::Float64, x1::Float64, y1::Float64)
    lines!(ax, [x0, x1], [y0, y1]; color = "#000000", linewidth = 6)
    poly!(ax, circle_pts(x1, y1, 6.5); color = "#000000", strokewidth = 0)
    lines!(ax, [x0, x1], [y0, y1]; color = "#ffffff", linewidth = 2.5)
    poly!(ax, circle_pts(x1, y1, 4.5); color = "#ffffff", strokewidth = 0)
    return nothing
end

# ╔═╡ 42f01af2-8589-4951-ba51-c0ce2e460cc6
# The colors of a CT image: air is black.
const GRAY = ["#000000", "#ffffff"]

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d01
# The colors of a map: black is zero, and a brighter color is more. The key is the color of the material, or of the beam for photon counts.
const MAP_COLORS = Dict(
    FIG_STYLE.water => ["#000000", "#143f94", "#2f6fe0", "#a8caff"],
    FIG_STYLE.fat => ["#000000", "#7a5600", "#f2b705", "#fff0b4"],
    FIG_STYLE.iodine => ["#000000", "#55199a", "#a24ef0", "#ecd4ff"],
    FIG_STYLE.calcium => ["#000000", "#6e3416", "#cc7440", "#ffdfc6"],
    FIG_STYLE.ray => ["#000000", "#7d3006", "#f26a1b", "#ffd9bd"],
    FIG_STYLE.high => ["#000000", "#064f52", "#14a1a7", "#c2f3f4"],
)

# ╔═╡ 97a46395-1b10-4b95-83c0-8951a4efd918
# A small network: columns of nodes, and a line from every node to every node of the next column.
function put_network!(
    ax::Axis,
    l::Float64,
    r::Float64,
    b::Float64,
    t::Float64;
    outputs::Int = 2,
)
    sizes = (3, 5, 5, outputs)
    at(k, i) = (
        l + (r - l) * (k - 1) / 3.0,
        0.5 * (b + t) + (t - b) * (i - 0.5 * (sizes[k] + 1)) / 5.0,
    )
    for k in 1:3, i in 1:sizes[k], j in 1:sizes[k + 1]
        p, q = at(k, i), at(k + 1, j)
        lines!(ax, [p[1], q[1]], [p[2], q[2]]; color = FIG_STYLE.muted, linewidth = 2)
    end
    for k in 1:4, i in 1:sizes[k]
        x, y = at(k, i)
        s = 0.075 * (t - b)
        for (c, d, f) in (
                (0.0, 1.0, FIG_STYLE.gray_dark),
                (0.22, 0.62, "#7d8a98"),
                (0.35, 0.25, "#c8d0d9"),
            )
            poly!(ax, circle_pts(x - c * s, y + c * s, d * s); color = f, strokewidth = 0)
        end
    end
    return nothing
end

# ╔═╡ 3b73c678-b3da-47c2-afb4-d09c000cc3d7
# The colors of real tissue, by the label of the chest phantom: fluid, muscle, lung, spine, rib, fat, blood, heart, cartilage, and
# plaque. A picture in these colors is a patient. A picture in the colors of `MIX` is an estimate or a list of materials.
const TISSUE = (
    skin = "#dcae8e",
    colors = (
        "#dba79b",
        "#b9776a",
        "#e6cbc6",
        "#efe6d0",
        "#f5eedd",
        "#ecd3a4",
        "#8a3b41",
        "#a45a57",
        "#d3d6cb",
        "#b9ab93",
    ),
)

# ╔═╡ 2fc822eb-6b2f-4aad-a2c8-9c6d781af228
# A slice of the chest phantom in the colors of real tissue, drawn as a solid. `x`, `y` is the lower left corner of the image, and `w` its width.
function put_body!(
    fig::Figure,
    c,
    x::Int,
    y::Int,
    w::Int,
    stage::Tuple{Int, Int};
    depth::Tuple{Float64, Float64} = (30.0, 22.0),
)
    n_x, n_y = size(c.label)
    px = w / n_x
    # the outline of the body: the farthest voxel in each direction from the middle
    far = zeros(120)
    for I in findall(>(0), c.label)
        dx, dy = I[1] - 0.5 - n_x / 2, I[2] - 0.5 - n_y / 2
        q = mod(floor(Int, atan(dy, dx) / (2.0 * pi) * 120), 120) + 1
        far[q] = max(far[q], hypot(dx, dy))
    end
    # three neighbors averaged, for a smooth outline
    far = [(far[mod1(q - 1, 120)] + far[q] + far[mod1(q + 1, 120)]) / 3.0 for q in 1:120]
    skin = [
        (
            x + px * (n_x / 2 + (r + 1.5) * cos(2.0 * pi * (q - 0.5) / 120)),
            y + px * (n_y / 2 + (r + 1.5) * sin(2.0 * pi * (q - 0.5) / 120)),
        )
        for (q, r) in enumerate(far)
    ]
    full = (0.0, Float64(stage[1])), (0.0, Float64(stage[2]))
    back = stage_axis(fig, 0, stage[1], 0, stage[2], full...)
    put_solid!(back, skin, depth, TISSUE.skin)
    heatmap!(
        stage_axis(
            fig,
            x,
            x + w,
            y,
            y + round(Int, px * n_y),
            (0.5, n_x + 0.5),
            (0.5, n_y + 0.5),
        ),
        Float64.(1:n_x),
        Float64.(1:n_y),
        Float64.(c.label);
        colormap = ["#ffffff00", (t * "ff" for t in TISSUE.colors)...],
        colorrange = (0.0, 10.0),
    )
    return nothing
end

# ╔═╡ 1656ba05-7de9-4321-aadc-aa7a7e1c7beb
# Distances along a ray (from (x0, y0), direction (ux, uy)) at which it enters and leaves a circle.
function ray_chord(x0, y0, ux, uy, cx, cy, r)
    tm = (cx - x0) * ux + (cy - y0) * uy
    h2 = (cx - x0)^2 + (cy - y0)^2 - tm^2
    h2 >= r^2 && return (tm, tm)
    return (tm - sqrt(r^2 - h2), tm + sqrt(r^2 - h2))
end

# ╔═╡ 6f5dd6db-ff03-495a-a658-bc430ced74d6
# Spectra and attenuation used by the animations, decoded once: S1 and S2 are the photons per energy bin at 80 kVp
# and at 140 kVp with tin (0.5 keV steps, each summing to 1), mw and mc the attenuation of pure water and
# pure calcium mineral (1/cm).
function scan_tables(d)
    ix = 1:241
    S = decode_mat18(d.dect_S)
    s1 = Float64[S[1, i] for i in ix]
    s2 = Float64[S[2, i] for i in ix]
    w_all = decode_vec(d.mu_water)
    c_all = decode_vec(d.mu_ca_mass)
    return (
        S1 = s1 ./ sum(s1),
        S2 = s2 ./ sum(s2),
        mw = Float64[w_all[i] for i in ix],
        mc = Float64[d.rho_ca * c_all[i] for i in ix]
    )
end

# ╔═╡ f85afd3e-126a-4931-897a-7585ecb2b0aa
# Fraction of a spectrum that survives w cm of pure water and c cm of pure calcium mineral (Eq. 3 divided by the air ray).
function survive(
    S::Vector{Float64},
    mw::Vector{Float64},
    mc::Vector{Float64},
    w::Float64,
    c::Float64,
)::Float64
    a = 0.0
    for e in eachindex(S)
        a += S[e] * exp(-(w * mw[e] + c * mc[e]))
    end
    return a
end

# ╔═╡ 830f5c7f-3fd3-42ce-8b00-458161cd87c7
# The calcium amount that, together with w cm of water, gives the log-attenuation p (bisection).
function calcium_for(
    S::Vector{Float64},
    mw::Vector{Float64},
    mc::Vector{Float64},
    p::Float64,
    w::Float64,
)::Float64
    lo = -8.0
    hi = 30.0
    for _ in 1:36
        m = 0.5 * (lo + hi)
        if -log(survive(S, mw, mc, w, m)) < p
            lo = m
        else
            hi = m
        end
    end
    return 0.5 * (lo + hi)
end

# ╔═╡ e93ecba7-1cb2-4a5e-8725-8ad18bf64c8e
# A whole number with thousands separators.
function commas(x::Float64)::String
    n = round(Int, x)
    n < 1000 && return string(n)
    n < 1_000_000 && return string(div(n, 1000)) * "," * lpad(string(mod(n, 1000)), 3, '0')
    return string(div(n, 1_000_000)) *
        "," *
        lpad(string(div(mod(n, 1_000_000), 1000)), 3, '0') *
        "," *
        lpad(string(mod(n, 1000)), 3, '0')
end

# ╔═╡ 2047aa6c-dbf7-4164-8ea9-84e46b58af03
md"""
**Did we stop too early?** Both runs were continued from 40 to $(ONE_STEP_LONG.rounds[2]) iterations. The lipid in the fatty rod is still $(@sprintf("%.2f", ONE_STEP_LONG.water[2].fat[1])) after the start from water and $(@sprintf("%.2f", ONE_STEP_LONG.list[2].fat[1])) after the start from the list. The complete cost of Eq. (18) is $(commas(Float64(ONE_STEP_LONG.water[2].cost - ONE_STEP_LONG.list[2].cost))) higher for the start from water. The list therefore leads to the better maps, and more iterations do not repair a poor start.

As in Section 5, we chose ``\beta`` with the help of the true maps.

Long and Fessler tested their method on a simulated chest with fat, blood, contrast agent, bone, and air. Compared with the filtered maps of Mendonça's method, the errors of fat, blood, contrast agent, and bone were about 60% lower. For the same comparison, we take the root-mean-square error over the simplified patient, without its outer 3 mm. The error of the contrast map was 47% lower and that of the calcium map 20% lower than at the start. The errors of the lipid and water maps were 9% and 2% higher, because of small errors at the edges of the rods. With the outer edge of the disk, contrast was still 47% lower, but calcium did not improve, and lipid and water were 40% and 14% higher. The reason is again the partial volume effect, which is strongest at this edge between water and air.

## 6.5 The Same Step in a Chest

The chest of Section 5.7 is scanned again with the same number of photons, now with two tubes, so no ray is measured twice. Section 4 and the keV images of Section 5 are made for shared rays, so they would only be an approximation here. The start is the list on the two kVp images, filtered as in Section 6.4. From here on, the lipid of the chest has the attenuation of the fatty tissue of the XCAT patient, which differs from that of pure lipid by 8 HU at 70 keV.

### Animation 6.4: A Chest in One Step

**How to read the animation.** In step 1, the upper row is the start and the lower row is the result after 24 iterations. The columns are the maps of lipid (yellow), contrast (purple), and calcium (brown). The white square marks the aorta and its plaque. Step 2 enlarges this square, with the contrast map and the calcium map side by side. The bars on the right compare the start and one step with the true values (green).
"""

# ╔═╡ 5ed7450f-1503-4c28-8910-3e2362a100e5
# An axis with large labels at a fixed pixel rectangle.
big_axis(fig::Figure, l::Int, r::Int, b::Int, t::Int; kwargs...) = standard_axis(
    fig;
    bbox = BBox(l, r, b, t),
    xlabelsize = 27,
    ylabelsize = 27,
    xticklabelsize = 24,
    yticklabelsize = 24,
    titlesize = 29,
    kwargs...,
)

# ╔═╡ 9e6a5ac9-418f-4707-8165-1c495be66bd9
# A light frame for a picture that comes in a later step. (`x`, `y`) is the lower left corner.
function put_frame!(ax::Axis, x, y, w, h)
    xs, ys = Float64.([x, x + w, x + w, x, x]), Float64.([y, y, y + h, y + h, y])
    lines!(ax, xs, ys; color = FIG_STYLE.gray_light, linewidth = 3)
    return nothing
end

# ╔═╡ 215e14e6-3739-421f-b890-c3958caf10e5
# Text at a point of an axis.
function put_text!(
    ax::Axis,
    x::Float64,
    y::Float64,
    s,
    col::String,
    fs::Int;
    left::Bool = false,
    bold::Bool = true,
)
    text!(ax, x, y;
        text = s,
        align = (left ? :left : :center, :center),
        fontsize = fs,
        font = bold ? :bold : :regular,
        color = col == FIG_STYLE.fat ?
            blend(col, "#000000", 0.3) :
            col, # yellow is hard to read
    )
    return nothing
end

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d02
# A color bar from `l` to `r` with its lowest and highest number at the ends.
function put_scale!(
    ax::Axis,
    l::Float64,
    r::Float64,
    y::Float64,
    colors,
    low::String,
    high::String;
    fs::Int = 21,
)
    wide(s) = 0.56 * fs * length(s) + 8.0
    a, b = l + wide(low), r - wide(high)
    heatmap!(
        ax,
        collect(range(a, b; length = 33)),
        [y - 6.0, y + 6.0],
        Float64[k for k in 1:32, _ in 1:1];
        colormap = colors,
        colorrange = (1.0, 32.0),
        interpolate = true,
    )
    lines!(
        ax,
        [a, b, b, a, a],
        [y - 6.0, y - 6.0, y + 6.0, y + 6.0, y - 6.0];
        color = FIG_STYLE.gray_dark,
        linewidth = 1.5,
    )
    put_text!(ax, l, y, low, FIG_STYLE.text, fs; left = true, bold = false)
    text!(
        ax,
        r,
        y;
        text = high,
        align = (:right, :center),
        fontsize = fs,
        color = FIG_STYLE.text,
    )
    return nothing
end

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d03
# The line above a map: its name on the left, and its color bar on the right. `x` is the left edge of the map, and `w` its width.
function put_map_name!(
    ax::Axis,
    x::Real,
    y::Real,
    w::Real,
    name::String,
    col::String,
    low::String,
    high::String;
    fs::Int = 26,
)
    put_text!(ax, Float64(x), Float64(y), name, col, fs; left = true)
    l = max(x + 0.57 * fs * length(name) + 8.0, x + 0.42 * w)
    put_scale!(
        ax,
        Float64(l),
        Float64(x + w),
        Float64(y),
        MAP_COLORS[col],
        low,
        high;
        fs = min(fs - 3, 22),
    )
    return nothing
end

# ╔═╡ 351a2475-f485-4985-950b-57f95550b683
# Headline, one sentence, and progress dots at the top of a scene that is 1200 pixels wide and h pixels high.
function put_headline!(
    ax::Axis,
    h::Float64,
    title::String,
    line::String,
    step_no::Int,
    n_step::Int,
)
    put_text!(ax, 20.0, h - 32.0, title, FIG_STYLE.text, 40; left = true)
    put_text!(ax, 20.0, h - 78.0, line, FIG_STYLE.subtitle, 26; left = true, bold = false)
    for k in 1:(n_step > 1 ? n_step : 0)
        col = k == step_no ?
            FIG_STYLE.text :
            k < step_no ? FIG_STYLE.gray_dark : FIG_STYLE.gray_light
        poly!(
            ax,
            circle_pts(1180.0 - 32.0 * (n_step - k), h - 32.0, k == step_no ? 13.0 : 8.0);
            color = col,
            strokewidth = 0,
        )
    end
    return nothing
end

# ╔═╡ 5a1e2ede-bfb3-45c2-9160-bd9b7eff3d7b
box_pts(l::Float64, r::Float64, b::Float64, t::Float64) = [(l, b), (r, b), (r, t), (l, t)]

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d04
# White words on black in the lower right corner (`r`, `b`) of an image.
function put_tag!(ax::Axis, r::Real, b::Real, s::String; fs::Int = 23)
    w = 0.56 * fs * length(s) + 12.0
    poly!(
        ax,
        box_pts(Float64(r - w), Float64(r), Float64(b), Float64(b + fs + 8));
        color = "#000000",
        strokewidth = 0,
    )
    text!(
        ax,
        Float64(r - 7),
        Float64(b + 0.5 * fs + 5);
        text = s,
        align = (:right, :center),
        fontsize = fs,
        font = :bold,
        color = "#ffffff",
    )
    return nothing
end

# ╔═╡ 29cd86f4-5e43-44b5-9fbd-60cbd8223317
# A picture as a card with a little depth, on its own axes, so that cards can lie on top of each other.
function put_card!(
    fig::Figure,
    x::Int,
    y::Int,
    size::Int,
    M,
    map_,
    range;
    depth::Tuple{Float64, Float64} = (12.0, 9.0),
    stage::Tuple{Int, Int} = (1200, 850),
    tall::Int = size,
)
    W, H = stage
    pts = box_pts(Float64(x), Float64(x + size), Float64(y), Float64(y + tall))
    back = stage_axis(fig, 0, W, 0, H, (0.0, Float64(W)), (0.0, Float64(H)))
    put_solid!(back, pts, depth, FIG_STYLE.cell; width = 1.5)
    poly!(back, pts; color = "#ffffff", strokewidth = 0)
    nx, ny = Base.size(M)
    im_ax = stage_axis(fig, x, x + size, y, y + tall, (0.5, nx + 0.5), (0.5, ny + 0.5))
    heatmap!(
        im_ax,
        Float64.(1:nx),
        Float64.(1:ny),
        M;
        colormap = map_,
        colorrange = range,
        interpolate = true,
    )
    front = stage_axis(fig, 0, W, 0, H, (0.0, Float64(W)), (0.0, Float64(H)))
    lines!(
        front,
        first.(vcat(pts, pts[1:1])),
        last.(vcat(pts, pts[1:1]));
        color = FIG_STYLE.spine,
        linewidth = 2,
    )
    return im_ax
end

# ╔═╡ 46c0c820-df37-4bd9-98e8-f89dcf4795fe
# The exponent of Eq. (3) for water and calcium, in colors. `x` is the left edge, and the width is 11.6 times the font size.
function put_exponent!(
    ax::Axis,
    x::Float64,
    y::Float64,
    fs::Int,
    c_ink::String,
    c_w::String,
    c_ca::String,
)
    s = fs / 50.0
    put_text!(ax, x + 62.0 * s, y, L"\exp[-", c_ink, fs)
    put_text!(ax, x + 221.0 * s, y, L"A_{\mathrm{w}}\mu_{\mathrm{w}}(E)", c_w, fs)
    put_text!(ax, x + 334.0 * s, y, L"-", c_ink, fs)
    put_text!(ax, x + 460.0 * s, y, L"A_{\mathrm{Ca}}\mu_{\mathrm{Ca}}(E)", c_ca, fs)
    put_text!(ax, x + 572.0 * s, y, L"]", c_ink, fs)
    return nothing
end

# ╔═╡ 62a75596-c142-422e-91da-30da4489b35f
# Straight arrow with a solid head.
function put_arrow!(
    ax::Axis,
    x0::Float64,
    y0::Float64,
    x1::Float64,
    y1::Float64,
    col::String,
)
    n = hypot(x1 - x0, y1 - y0)
    ux = (x1 - x0) / n
    uy = (y1 - y0) / n
    bx = x1 - 20.0 * ux
    by = y1 - 20.0 * uy
    lines!(ax, [x0, bx], [y0, by]; color = col, linewidth = 6)
    poly!(
        ax,
        [(x1, y1), (bx - 13.0 * uy, by + 13.0 * ux), (bx + 13.0 * uy, by - 13.0 * ux)];
        color = col,
        strokewidth = 0,
    )
    return nothing
end

# ╔═╡ e6cee22e-8099-4382-aca4-3a265e944248
md"""
### Sections 3 and 4: The Beam, the Scanner, and the Path Lengths
"""

# ╔═╡ a16657d4-d685-40c7-a255-aecd2e8c09dd
# Photon scene. `t` in [0, 1) is the position in the loop. `layer` selects the fixed part (:base), the moving part
# (:moving). The ray ends at the center of detector cell `cell` (1 to 15, 8 is straight).
function photon_scene(d, cell::Int, tube::String, t::Float64, layer::Symbol)
    # The patient of every section: a 10.15 cm water disk with one 3 cm rod that holds 5% calcium mineral by volume. Path
    # lengths, spectra, and attenuation are exact for the drawn disk. The tube and detector are drawn closer than in a real scanner.
    E = decode_vec(d.E)
    mu_w = decode_vec(d.mu_water)
    mu_ca = Float64[d.rho_ca * x for x in decode_vec(d.mu_ca_mass)]
    S_all = decode_mat18(d.dect_S)
    k = tube == "low" ? 1 : 2
    nE = length(E)
    c_tube = k == 1 ? FIG_STYLE.ray : FIG_STYLE.high

    u = 2.3 # drawing units per cm
    xs, xp, xd, yb = 22.0, 79.0, 124.0, 22.5
    n_cell = 15
    fan = tan(13.0 * pi / 180.0) * (xd - xs)
    ch = 2.0 * fan / n_cell
    hit = yb + ch * (cell - 8)
    ang = atan((hit - yb) / (xd - xs))
    ux, uy = cos(ang), sin(ang)
    r_p, r_r = 5.075 * u, 1.5 * u
    c_ca = (xp + 0.5 * r_p, yb)
    w0, w1 = ray_chord(xs, yb, ux, uy, xp, yb, r_p)
    a0, a1 = ray_chord(xs, yb, ux, uy, c_ca[1], c_ca[2], r_r)
    f_ca = 0.05 # volume fraction of calcium in the rod
    Aca = f_ca * (a1 - a0) / u
    Aw = (w1 - w0) / u - Aca
    t_end = (xd - xs) / ux

    S_in = Float64[S_all[k, e] for e in 1:nE]
    t_w = Float64[exp(-Aw * mu_w[e]) for e in 1:nE]
    t_all = Float64[t_w[e] * exp(-Aca * mu_ca[e]) for e in 1:nE]
    S_out = S_in .* t_all
    n_in, n_out = sum(S_in), sum(S_out)

    W, H = 1200, 660
    scene(fig) = stage_axis(fig, 16, 1184, 150, 562, (0.0, 146.0), (-2.0, 49.5))
    fig = Figure(
        size = (W, H),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = 0,
        backgroundcolor = layer === :moving ? :transparent : :white,
    )

    if layer !== :moving
        # Top: the scanner.
        hx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 660.0))
        put_headline!(
            hx,
            660.0,
            "Follow the Photons of One Ray",
            "Orange dots are photons. A dot that fades was attenuated by water (blue) or calcium (brown).",
            1,
            1,
        )
        ax = scene(fig)
        cells = [
            box_pts(xd, xd + 3.0, yb - fan + (j - 1) * ch, yb - fan + j * ch)
            for j in 1:n_cell
        ]
        for front in (false, true), pts in cells
            put_solid!(
                ax,
                pts,
                (4.5, 3.0),
                FIG_STYLE.cell;
                front,
                sides = !front,
                width = 1.5,
            )
        end
        poly!(
            ax,
            [(xs, yb), (xd, yb + fan), (xd, yb - fan)];
            color = (c_tube, 0.13),
            strokewidth = 0,
        )
        put_patient!(
            ax,
            xp,
            yb,
            r_p,
            (6.0, 4.0);
            rods = ((c_ca..., FIG_STYLE.rod),),
            r_rod = r_r,
        )
        lines!(ax, [xs, xd], [yb, hit]; color = (c_tube, 0.45), linewidth = 2)
        put_solid!(
            ax,
            box_pts(
                xs - 12.7,
                xs - 1.7,
                yb - 6.1,
                yb + 3.9,
            ), # the ray leaves the middle of the side
            (3.4, 2.2),
            FIG_STYLE.tube,
        )
        poly!(ax, circle_pts(xs, yb, 1.1); color = c_tube, strokewidth = 0)
        put_text!(ax, xs - 5.0, yb + 10.4, "X-Ray Tube", FIG_STYLE.tube, 30)
        put_text!(ax, xs - 7.2, yb - 1.1, k == 1 ? "80 kVp" : "140 kVp", "#ffffff", 21)
        put_text!(ax, xp, yb - 16.6, "Simplified Patient", FIG_STYLE.water, 30)
        put_text!(ax, xd + 15.0, yb + 10.4, "Detector", FIG_STYLE.tube, 26)
        lines!(
            ax,
            [c_ca[1] + 1.4, 98.0],
            [yb + 2.6, yb + 18.6];
            color = FIG_STYLE.calcium,
            linewidth = 2.5,
        )
        put_text!(ax, 100.0, yb + 21.0, "Calcium Rod", FIG_STYLE.calcium, 28)

        # Bottom: the equation, each factor under its part and its live value under each factor.
        eq = stage_axis(fig, 16, 1184, 10, 140, (0.0, 146.0), (0.0, 13.5))
        top_y, low_y = 9.2, 3.4
        put_text!(eq, xs, top_y, L"S_k(E)", c_tube, 44; bold = false)
        put_text!(
            eq,
            xs,
            low_y,
            commas(n_in) * (k == 1 ? " in Total (k: 80 kVp)" : " in Total (k: 140 kVp)"),
            c_tube,
            23,
        )
        put_text!(eq, 34.0, top_y, L"\times", FIG_STYLE.text, 44; bold = false)
        put_text!(eq, 45.0, top_y, L"\exp\,[\,-", FIG_STYLE.text, 42; bold = false)
        put_text!(
            eq,
            63.4,
            top_y,
            L"A_{\mathrm{w}}\,\mu_{\mathrm{w}}(E)",
            FIG_STYLE.water,
            42;
            bold = false,
        )
        put_text!(eq, 76.2, top_y, L"-", FIG_STYLE.text, 42; bold = false)
        put_text!(
            eq,
            90.4,
            top_y,
            L"A_{\mathrm{Ca}}\,\mu_{\mathrm{Ca}}(E)",
            FIG_STYLE.calcium,
            42;
            bold = false,
        )
        put_text!(eq, 103.2, top_y, L"]", FIG_STYLE.text, 42; bold = false)
        put_text!(eq, 64.0, low_y, @sprintf("%.1f cm Water", Aw), FIG_STYLE.water, 24)
        put_text!(eq, 89.4, low_y, @sprintf("%.2f cm Calcium", Aca), FIG_STYLE.calcium, 24)
        put_text!(
            eq,
            113.2,
            top_y - 0.6,
            L"\longrightarrow",
            FIG_STYLE.text,
            44;
            bold = false,
        )
        put_text!(
            eq,
            113.2,
            top_y + 2.6,
            "Add Up All E",
            FIG_STYLE.subtitle,
            22;
            bold = false,
        )
        put_text!(eq, 126.0, top_y, L"\lambda_k", c_tube, 50; bold = false)
        put_text!(eq, 126.0, low_y, commas(n_out) * " Arrive", c_tube, 26)
    end
    layer === :base && return fig

    # Moving part: every dot is one simulated photon with an energy drawn from the tube spectrum. It is absorbed at a
    # random depth that follows the same attenuation curves, or it reaches the detector.
    st = UInt64(20261226)
    cdf = cumsum(S_in) ./ n_in
    n_ph = 90
    travel, flash = 0.55, 0.1 # fractions of the loop
    fx = scene(fig)
    px, py = Float64[], Float64[]
    lit = 0.0
    r4 = zeros(Float64, 4)
    for j in 1:n_ph
        for m in 1:4
            st = st * UInt64(6364136223846793005) + UInt64(1442695040888963407)
            r4[m] = Float64(st >> 11) / 9007199254740992.0
        end
        e = 1
        while e < nE && cdf[e] < r4[1]
            e += 1
        end
        need = -log(max(r4[2], 1.0e-12))
        depth, who = t_end, 0
        s, ds, acc = w0, 0.02 * u, 0.0
        while s < w1
            in_ca = s > a0 && s < a1
            m_w = mu_w[e] * (in_ca ? 1.0 - f_ca : 1.0)
            m_x = in_ca ? f_ca * mu_ca[e] : 0.0
            acc += (m_w + m_x) * ds / u
            if acc >= need
                depth = s
                who = r4[3] * (m_w + m_x) < m_w ? 1 : 2
                break
            end
            s += ds
        end
        off = 1.5 * (r4[4] - 0.5)
        age = mod(t - (j - 0.5) / n_ph, 1.0)
        z = age / travel * t_end
        if z < depth
            push!(px, xs + z * ux - off * uy)
            push!(py, yb + z * uy + off * ux)
        else
            q = (age - depth / t_end * travel) / flash
            if q < 1.0 && who == 0
                lit = max(lit, 1.0 - q)
            elseif q < 1.0
                col = who == 1 ? FIG_STYLE.water : FIG_STYLE.calcium
                scatter!(
                    fx,
                    [xs + depth * ux - off * uy],
                    [yb + depth * uy + off * ux];
                    color = (col, 1.0 - q),
                    strokecolor = (:white, 1.0 - q),
                    strokewidth = 3,
                    markersize = 14.0 + 18.0 * q,
                )
            end
        end
    end
    if !isempty(px)
        scatter!(fx, px, py; color = c_tube, markersize = 14)
        scatter!(
            fx,
            px .- 0.2,
            py .+ 0.2;
            color = blend(c_tube, "#ffffff", 0.7),
            markersize = 5,
        )
    end
    y0 = yb - fan + (cell - 1) * ch
    put_solid!(
        fx,
        box_pts(xd, xd + 3.0, y0, y0 + ch),
        (4.5, 3.0),
        blend(c_tube, "#ffffff", lit > 0.0 ? 0.0 : 0.55);
        sides = false,
        width = 1.5,
    )
    return fig
end

# ╔═╡ 41a9dd65-4fa7-4cbf-a6b9-4e34b466f9f7
let
    d = SEC3B_DATA
    LoopingFigure(
        photon_scene(d, 8, "low", 0.0, :base),
        [photon_scene(d, 8, "low", (f - 1) / 64, :moving) for f in 1:64],
        16.0,
    )
end

# ╔═╡ cb386624-16cf-472a-9720-64611b0cf3ca
# Tube, center ray, and detector of a scanner seen from above, turned by th radians (th = 0: tube on the left,
# detector on the right). R is the distance from the tube to the center and D to the detector, both in cm.
function put_scanner!(ax::Axis, th::Float64, R::Float64, D::Float64, half::Float64, col::String, fan::Bool, layers::Int;
    patient = () -> nothing,
    hit = FIG_STYLE.ray, # the color of the reading in the cell of the ray
)
    st = sin(th + 0.5 * pi)
    ct = cos(th + 0.5 * pi)
    at(r::Float64, a::Float64) = (
        -R * st + r * (sin(a) * ct + cos(a) * st),
        R * ct + r * (sin(a) * st - cos(a) * ct),
    )
    if fan
        pts = [at(0.0, 0.0)]
        for i in 0:14
            push!(pts, at(D, -half + 2.0 * half * i / 14.0))
        end
        poly!(ax, pts; color = (col, 0.16), strokewidth = 0)
    end
    patient() # on top of the fan, so that it keeps its color
    n_cell = 15
    depth = (1.3, 0.9)
    for front in (false, true), m in 1:layers, j in 1:n_cell
        a0 = -half + 2.0 * half * (j - 1) / n_cell
        a1 = -half + 2.0 * half * j / n_cell
        r0 = D + 1.2 * (m - 1)
        put_solid!(
            ax,
            [at(r0, a0), at(r0, a1), at(r0 + 1.2, a1), at(r0 + 1.2, a0)],
            depth,
            j != 8 ? FIG_STYLE.cell : m == 2 ? FIG_STYLE.high : hit;
            front,
            sides = !front,
            width = 1.2,
        )
    end
    p0 = at(0.0, 0.0)
    p1 = at(D, 0.0)
    # The tube is moved so that the ray leaves the middle of its window. When the window faces away, the tube hides it.
    facing = st * depth[1] - ct * depth[2]
    move = facing > 0.0 ? 0.5 * min(facing / 0.9, 1.0) : 0.0
    q(a::Float64, b::Float64) = (
        p0[1] + a * st + b * ct - move * depth[1],
        p0[2] - a * ct + b * st - move * depth[2],
    )
    put_solid!(
        ax,
        [q(-2.6, -1.7), q(0.0, -1.7), q(0.0, 1.7), q(-2.6, 1.7)],
        depth,
        FIG_STYLE.tube,
    )
    lines!(ax, [p0[1], p1[1]], [p0[2], p1[2]]; color = col, linewidth = 5)
    scatter!(ax, [p0[1]], [p0[2]]; color = col, markersize = 14)
    return nothing
end

# ╔═╡ e04b6f5a-2536-480d-8825-a9434bd731c4
# The beam of Animation 3.2, shared by the scenes of Section 4: a tube, slabs of material, and a detector. The height
# of the beam is the share of photons that is left. `parts` lists what the beam crosses, in order: (cm, material).
function put_tube!(ax::Axis, l::Float64, r::Float64, b::Float64, t::Float64, name::String)
    put_solid!(ax, box_pts(l, r, b, t), DEPTH, FIG_STYLE.tube)
    put_text!(ax, 0.5 * (l + r), 0.5 * (b + t), name, "#ffffff", 25)
    return nothing
end

# ╔═╡ 42b86819-9f8a-46c8-afb7-76d5547fa770
function put_detector!(ax::Axis, l::Float64, r::Float64, b::Float64, t::Float64)
    put_solid!(ax, box_pts(l, r, b, t), DEPTH, FIG_STYLE.cell)
    return nothing
end

# ╔═╡ 432a912c-6a0a-467d-b8ef-d5a727b58599
# What the beam crosses, as clear blocks. The beam runs inside them, so they are drawn in two parts: the inside before the beam
# (`glass` = false), and the clear front, the top, and the far face after it (`glass` = true).
function put_slabs!(
    ax::Axis,
    parts,
    x0::Float64,
    px::Float64,
    b::Float64,
    t::Float64,
    glass::Bool,
    tint::Float64 = 0.32,
)
    x = x0
    blocks = [(cm, what) for (cm, what) in parts if cm > 0.0]
    for (i, (cm, what)) in enumerate(blocks)
        col = what === :water ?
            FIG_STYLE.body :
            what === :rod ?
                FIG_STYLE.rod :
                what === :fat ?
                    FIG_STYLE.fat :
                    what === :contrast ?
                        FIG_STYLE.iodine :
                        what === :unknown ? FIG_STYLE.gray_light : FIG_STYLE.calcium
        x1 = x + px * cm
        ink = blend(col, "#000000", 0.5)
        if !glass
            poly!(ax, box_pts(x, x1, b, t); color = col, strokewidth = 0)
        else
            up, side = [(x, t), (x1, t)], [(x1, b), (x1, t)]
            for (pts, shade) in (
                    (up, blend(col, "#ffffff", 0.4)),
                    (side, blend(col, "#000000", 0.18)),
                )
                pts === side && i < length(blocks) && continue # hidden by the next block
                poly!(
                    ax,
                    vcat(pts, [q .+ DEPTH for q in reverse(pts)]);
                    color = shade,
                    strokecolor = ink,
                    strokewidth = 2,
                )
            end
            for j in 1:floor(Int, (x1 - x0) / px)
                a = x0 +
                    px * j # one line at every centimeter from the front, in the water only
                what === :water && x + 1.0 < a < x1 - 1.0 || continue
                lines!(
                    ax,
                    [a, a, a + DEPTH[1]],
                    [b, t, t + DEPTH[2]];
                    color = blend(FIG_STYLE.body, FIG_STYLE.water, 0.45),
                    linewidth = 1.5,
                )
            end
            poly!(
                ax,
                box_pts(x, x1, b, t);
                color = (col, what === :unknown ? 1.0 : tint),
                strokecolor = ink,
                strokewidth = 2,
            )
        end
        x = x1
    end
    return x
end

# ╔═╡ d71a0491-360f-4f16-8507-5f1c408d2889
# Centimeters of pure water and pure calcium crossed after `cm` centimeters of the slabs. The rod is 5% calcium mineral.
function crossed(parts, cm::Float64)
    w, c = 0.0, 0.0
    for (len, what) in parts
        s = clamp(cm, 0.0, len)
        w += what === :water ? s : what === :rod ? 0.95 * s : 0.0
        c += what === :calcium ? s : what === :rod ? 0.05 * s : 0.0
        cm -= len
    end
    return (w, c)
end

# ╔═╡ 7899c742-a0e4-4f9d-8b52-5677f337e1a3
# A piece of a beam between `x_a` and `x_b`. The beam runs through the middle of the blocks, so it is moved back by half of their depth.
# `half` gives half of its height at x, and the ellipse at each end is its cross-section, for a beam that has half the height `full` at the tube. A `plain` beam is one flat color.
function put_beam!(
    ax::Axis,
    half,
    x_a::Float64,
    x_b::Float64,
    yc::Float64,
    col::String;
    plain::Bool = false,
    full::Float64 = half(x_a),
)
    x_b > x_a + 0.5 || return nothing
    n = clamp(ceil(Int, (x_b - x_a) / 14.0), 2, 40)
    xs = [x_a + (x_b - x_a) * i / n for i in 0:n]
    hs = half.(xs)
    dx, dy = 0.5 .* DEPTH
    fill = plain ? col : blend(col, "#ffffff", 0.12)
    ink = blend(col, "#000000", 0.25)
    ring(x, h) = [
        (
            x + dx + 0.62 * dx * h / full * sin(a),
            yc + dy + h * cos(a) + 0.3 * dy * h / full * sin(a),
        )
        for a in range(0.0, 2.0 * pi; length = 41)
    ]
    edge(s) = [(x + dx, yc + dy + s * h) for (x, h) in zip(xs, hs)]
    poly!(
        ax,
        ring(x_a, hs[1]);
        color = fill,
        strokecolor = ink,
        strokewidth = plain ? 0 : 1.5,
    )
    poly!(ax, vcat(edge(1.0), reverse(edge(-1.0))); color = fill, strokewidth = 0)
    plain ||
        poly!(
            ax,
            vcat(edge(0.62), reverse(edge(0.12)));
            color = blend(col, "#ffffff", 0.35),
            strokewidth = 0,
        )
    if !plain
        for s in (1.0, -1.0)
            lines!(ax, first.(edge(s)), last.(edge(s)); color = ink, linewidth = 1.5)
        end
    end
    poly!(
        ax,
        ring(x_b, hs[end]);
        color = plain ? col : blend(col, "#ffffff", 0.55),
        strokecolor = ink,
        strokewidth = plain ? 0 : 1.5,
    )
    return nothing
end

# ╔═╡ 19fb2993-ecba-45e0-91a3-62d0f6571723
# The share of the photons of a spectrum that is left after `cm` centimeters of the blocks.
share_left(S, tb, parts, cm::Float64) = survive(S, tb.mw, tb.mc, crossed(parts, cm)...)

# ╔═╡ d683820b-708a-4c58-b38e-0c05d3b34283
# Beams on their way from the tube at `x_t` through the blocks to the detector at `x_d`, in the order in which they hide each other:
# the inside of the blocks, the beam in them, their clear front, the beam behind them, and the detector. Each beam is
# (share left after so many cm, position of its front, its height in the picture, half of its height at the tube, color).
function put_beams!(ax::Axis, beams, parts, x_t::Float64, x0::Float64, px::Float64, x_d::Float64, b::Float64, t::Float64;
    wall::Float64 = 40.0, # the width of the detector, and 0 for none
    plain::Bool = false,
)
    put_slabs!(ax, parts, x0, px, b, t, false)
    x_e = x0 + px * sum(first, parts)
    half(left, h) = x -> max(h * left(clamp((x - x0) / px, 0.0, (x_e - x0) / px)), 1.5)
    for (left, front, yc, h, col) in beams
        put_beam!(ax, half(left, h), x_t, min(front, x_e), yc, col; plain)
    end
    put_slabs!(ax, parts, x0, px, b, t, true, plain ? 0.15 : 0.32)
    # The last piece inside the blocks shines through their right face, up to the point where the beam leaves it.
    for (left, front, yc, h, col) in beams
        front > x_e + DEPTH[1] || continue
        y, q = yc + 0.5 * DEPTH[2], half(left, h)(x_e)
        poly!(
            ax,
            box_pts(x_e, x_e + 0.5 * DEPTH[1], y - q, y + q);
            color = (col, 0.6),
            strokewidth = 0,
        )
    end
    for (left, front, yc, h, col) in beams
        put_beam!(ax, half(left, h), x_e, front, yc, col; plain, full = h)
    end
    wall > 0.0 && put_detector!(ax, x_d, x_d + wall, b, t)
    return nothing
end

# ╔═╡ 7810caa2-f92b-4772-9378-b5038ab2f921
# The frame of a plot in the lower left corner, with its scale: returns the functions from values to pixels.
function put_plot!(
    ax::Axis,
    x_lim::Tuple{Float64, Float64},
    y_lim::Tuple{Float64, Float64},
    x_ticks,
    y_ticks,
    x_name::String,
    y_name::String,
    draw::Bool;
    x_color = FIG_STYLE.text,
)
    l, r, b, t = 135.0, 640.0, 95.0, 440.0
    fx(v::Float64) = l + (r - l) * (v - x_lim[1]) / (x_lim[2] - x_lim[1])
    fy(v::Float64) = b + (t - b) * (v - y_lim[1]) / (y_lim[2] - y_lim[1])
    if draw
        lines!(ax, [l, l, r], [t, b, b]; color = FIG_STYLE.spine, linewidth = 3)
        for (v, s) in x_ticks
            lines!(ax, [fx(v), fx(v)], [b, b - 8.0]; color = FIG_STYLE.spine, linewidth = 2)
            put_text!(ax, fx(v), b - 26.0, s, FIG_STYLE.text, 24; bold = false)
        end
        for (v, s) in y_ticks
            lines!(ax, [l, l - 8.0], [fy(v), fy(v)]; color = FIG_STYLE.spine, linewidth = 2)
            put_text!(ax, l - 34.0, fy(v), s, FIG_STYLE.text, 24; bold = false)
        end
        put_text!(ax, 0.5 * (l + r), 36.0, x_name, x_color, 27)
        text!(
            ax,
            38.0,
            0.5 * (b + t);
            text = y_name,
            align = (:center, :center),
            rotation = 0.5 * pi,
            fontsize = 27,
            font = :bold,
            color = FIG_STYLE.calcium,
        )
    end
    return (fx, fy)
end

# ╔═╡ 42ce4fda-1f3c-4cdf-9bfe-838fc9abee4b
function beam_figure(H::Int, layer::Symbol)
    fig = Figure(
        size = (1200, H),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = 0,
        backgroundcolor = layer === :base ? :white : :transparent,
    )
    return (fig, stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H))))
end

# ╔═╡ 0772ba7d-6729-47a1-a648-bb54230427dd
# Do both readings cross the same centimeters? kind: 1 dual-source, 2 fast voltage switching, 3 one line that the
# detector splits. `s` in [0, 1] moves both beams from the tube to the detector, in the scanner and in the slabs.
function scanner_scene(d_scan, kind::Int, s::Float64, layer::Symbol)
    H = 720
    R, D, half = 12.5, 23.0, 0.3
    r_p, r_rod = 5.075, 1.5
    x_rod = 0.5 * r_p
    c1, c2 = FIG_STYLE.ray, FIG_STYLE.high
    th2 = kind == 1 ? -0.5 * pi : kind == 2 ? -0.14 : 0.0
    fig, fx = beam_figure(H, layer)
    ax = stage_axis(fig, 0, 580, 10, 585, (-16.3, 14.536), (-13.9, 16.671))
    x_t, x0, px, x_d = 640.0, 674.0, 31.0, 1034.0
    rows = (450.0, 235.0)
    if layer === :base
        lines!(ax, circle_pts(0.0, 0.0, R); color = FIG_STYLE.gray_light, linewidth = 3)
        put_patient!(
            ax,
            0.0,
            0.0,
            r_p,
            (2.2, 1.5);
            rods = ((x_rod, 0.0, FIG_STYLE.rod),),
            r_rod,
        )
        put_text!(ax, -7.6, 4.6, "Patient", FIG_STYLE.water, 26)
        put_text!(ax, x_rod, 2.4, "Rod", FIG_STYLE.calcium, 26)
        put_text!(
            fx,
            600.0,
            592.0,
            "What Each Reading Crosses, Laid Flat",
            FIG_STYLE.text,
            29;
            left = true,
        )
        return fig
    end

    # What the line at angle th crosses, in order from the tube to the detector.
    function along(th::Float64)
        q0, q1 = ray_chord(-R * cos(th), -R * sin(th), cos(th), sin(th), x_rod, 0.0, r_rod)
        q1 > q0 + 0.01 || return [(2.0 * r_p, :water)]
        e0 = R - r_p
        return [(q0 - e0, :water), (q1 - q0, :rod), (2.0 * r_p + e0 - q1, :water)]
    end

    if layer === :still
        put_headline!(
            fx,
            Float64(H),
            (
                "Two Tubes: Two Different Lines",
                "One Tube That Switches: Almost the Same Line",
                "One Line, Split at the Detector",
            )[kind],
            (
                "Dual-source CT, as measured: beam A crosses the rod, and beam B misses it.",
                "Fast voltage switching. The step between the lines is drawn larger than it is.",
                "Dual-layer CT at 120 kVp: one beam, two readings. Photon-counting CT also uses one beam.",
            )[kind],
            kind,
            3,
        )
        if kind != 2
            put_scanner!(ax, 0.0, R, D, half, FIG_STYLE.muted, false, kind == 3 ? 2 : 1)
            kind == 1 &&
                put_scanner!(ax, th2, R, D, half, FIG_STYLE.muted, false, 1; hit = c2)
        end
        if kind == 1
            put_text!(ax, -13.9, 0.0, "A", "#ffffff", 32)
            put_text!(ax, 0.0, 13.9, "B", "#ffffff", 32)
            put_text!(ax, 10.3, 11.0, "Detector A", FIG_STYLE.gray_dark, 22)
            put_text!(ax, -11.2, -11.2, "Detector B", FIG_STYLE.gray_dark, 22)
        else
            put_text!(ax, 10.3, 11.0, "Detector", FIG_STYLE.gray_dark, 22)
        end
        for m in 1:2
            y, col = rows[m], m == 1 ? c1 : c2
            parts = along(m == 1 ? 0.0 : th2)
            name = m == 1 ?
                ("Beam A, 80 kVp", "80 kVp", "Front Layer")[kind] :
                ("Beam B, 140 kVp", "140 kVp", "Back Layer")[kind]
            put_text!(fx, 600.0, y + 84.0, name, col, 28; left = true)
            put_tube!(
                fx,
                600.0,
                x_t,
                y - 48.0,
                y + 48.0,
                kind == 1 ? (m == 1 ? "A" : "B") : "",
            )
            if length(parts) > 1
                put_text!(
                    fx,
                    x0 + px * (parts[1][1] + 1.5) + 0.5 * DEPTH[1],
                    y + 84.0,
                    "Rod",
                    FIG_STYLE.calcium,
                    25,
                )
            end
            w, c = crossed(parts, 2.0 * r_p)
            put_text!(fx, 690.0, y - 78.0, L"A_{\mathrm{w}}", FIG_STYLE.water, 36)
            put_text!(
                fx,
                722.0,
                y - 76.0,
                @sprintf("= %.2f cm", w),
                FIG_STYLE.water,
                27;
                left = true,
            )
            put_text!(fx, 905.0, y - 78.0, L"A_{\mathrm{Ca}}", FIG_STYLE.calcium, 36)
            put_text!(
                fx,
                942.0,
                y - 76.0,
                kind == 2 ? @sprintf("= %.3f cm", c) : @sprintf("= %.2f cm", c),
                FIG_STYLE.calcium,
                27;
                left = true,
            )
        end
        return fig
    end

    # The fast switching scanner measures one reading after the other. The others measure both together.
    now = kind == 2 ? (s < 0.5 ? (2.0 * s, 0.0) : (1.0, 2.0 * s - 1.0)) : (s, s)
    if kind == 2
        lines!(ax, [-R, D - R], [0.0, 0.0]; color = (c1, 0.4), linewidth = 2)
        lines!(
            ax,
            [-R * cos(th2), (D - R) * cos(th2)],
            [-R * sin(th2), (D - R) * sin(th2)];
            color = (c2, 0.4),
            linewidth = 2,
        )
        put_scanner!(
            ax,
            s < 0.5 ? 0.0 : th2,
            R,
            D,
            half,
            FIG_STYLE.muted,
            false,
            1;
            hit = s < 0.5 ? c1 : c2,
        )
    end
    tb = scan_tables(d_scan)
    dl = decode_mat18(d_scan.dl_S)
    for m in 1:2
        u = min(1.15 * now[m], 1.0)
        th = m == 1 ? 0.0 : th2
        col = m == 1 ? c1 : c2
        # The same distance from the tube, on the scanner and in the slabs.
        # In the dual-layer scanner, the second reading crosses the front layer and ends at the back layer.
        D_end, x_end = kind == 3 && m == 2 ? (D + 1.2, x_d + 24.0) : (D, x_d)
        r = u * D_end
        e0, e1 = R - r_p, R + r_p
        x = r < e0 ?
            x_t + (x0 - x_t) * r / e0 :
            r < e1 ?
                x0 + px * (r - e0) :
                x0 +
                    px * 2.0 * r_p +
                    (x_end - x0 - px * 2.0 * r_p) * (r - e1) / (D_end - e1)
        S = kind < 3 ?
            (m == 1 ? tb.S1 : tb.S2) :
            Float64[dl[m, i] for i in 1:241] ./ sum(dl[m, :])
        parts = along(th)
        left(cm) = share_left(S, tb, parts, cm)
        put_beams!(
            fx,
            [(left, x, rows[m], 36.0, col)],
            parts,
            x_t,
            x0,
            px,
            x_d,
            rows[m] - 48.0,
            rows[m] + 48.0;
            wall = kind == 3 ? 0.0 : 24.0,
        )
        if kind == 3
            # two detector layers. The low energies stop in the front layer, and the rest reaches the back layer.
            back = box_pts(x_d + 24.0, x_d + 34.0, rows[m] - 48.0, rows[m] + 48.0)
            front = box_pts(x_d, x_d + 10.0, rows[m] - 48.0, rows[m] + 48.0)
            put_solid!(fx, back, DEPTH, m == 2 ? col : FIG_STYLE.cell)
            if m == 1
                put_solid!(fx, front, DEPTH, col)
            else
                put_clear!(fx, front, DEPTH, FIG_STYLE.cell)
            end
        end
        u > 0.0 || continue
        share = left(2.0 * r_p)
        side = kind == 3 ? (m == 1 ? 0.45 : -0.45) : 0.0
        if kind != 2 || (m == 1) == (s < 0.5)
            lines!(
                ax,
                [-R * cos(th) - side * sin(th), (r - R) * cos(th) - side * sin(th)],
                [-R * sin(th) + side * cos(th), (r - R) * sin(th) + side * cos(th)];
                color = col,
                linewidth = 8,
            )
            u < 1.0 &&
                scatter!(
                    ax,
                    [(r - R) * cos(th) - side * sin(th)],
                    [(r - R) * sin(th) + side * cos(th)];
                    color = col,
                    strokecolor = :white,
                    strokewidth = 3,
                    markersize = kind == 3 ? 16 : 28,
                )
        end
        if u >= 1.0
            put_text!(
                fx,
                kind == 3 ? 1106.0 : 1092.0,
                rows[m] - 2.0,
                @sprintf("%.1f%%", 100.0 * share),
                col,
                29;
                left = true,
            )
            put_text!(fx, 1112.0, rows[m] + 84.0, "Transmission", col, 23)
        end
    end
    if s >= 0.99
        ok = kind >= 2
        poly!(
            fx,
            box_pts(600.0, 1184.0, 20.0, 95.0);
            color = ok ? "#dcfce7" : "#fee2e2",
            strokecolor = ok ? FIG_STYLE.answer : FIG_STYLE.danger,
            strokewidth = 3,
        )
        put_text!(
            fx,
            892.0,
            57.0,
            (
                "Different Centimeters: Not Directly Solvable",
                "Almost the Same Centimeters: Solve the Ray",
                "The Same Centimeters: Solve the Ray",
            )[kind],
            ok ? FIG_STYLE.answer : FIG_STYLE.danger,
            25,
        )
    end
    return fig
end

# ╔═╡ 87c26350-06d8-4fbc-9df6-f5e3ec534c96
let
    d = SEC3B_DATA
    frames = Figure[]
    ticks = Vector{Int}[]
    for kind in 1:3
        push!(frames, scanner_scene(d, kind, 0.0, :still))
        still = length(frames)
        n = kind == 2 ? 40 : 24
        for i in 1:n
            push!(frames, scanner_scene(d, kind, i / n, :live))
            push!(ticks, [still, length(frames)])
        end
        append!(ticks, fill([still, length(frames)], 42))
    end
    LoopingFigure(scanner_scene(d, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 1c3bfced-1971-4a3c-b708-5e5108f27b84
# How sure is the answer (Eq. 10)? Step 1: scan the same patient again and again, `n` counts the scans. Step 2: the
# answers of `n` scans. Step 3: the same with two similar beams. `u` in [0, 1] is the position of the beam in step 1.
function noise_scene(d, step_no::Int, n::Int, u::Float64, layer::Symbol)
    H = 800
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    c_lo, c_hi, ink = FIG_STYLE.ray, FIG_STYLE.high, FIG_STYLE.text
    tb = scan_tables(d)
    E = decode_vec(d.E)
    mw = decode_vec(d.mu_water)
    mc = Float64[d.rho_ca * x for x in decode_vec(d.mu_ca_mass)]

    # For two spectra: the expected counts, and how much p grows for each cm of water (a) and of calcium (b).
    function slopes(S)
        a, b, lam = zeros(2), zeros(2), zeros(2)
        for k in 1:2
            s = Float64[S[k, e] * exp(-(10.0 * mw[e] + 0.15 * mc[e])) for e in eachindex(E)]
            lam[k] = sum(s)
            a[k] = sum(s .* mw) / lam[k]
            b[k] = sum(s .* mc) / lam[k]
        end
        return (a, b, lam)
    end
    # Random errors of the two readings of scan j. The same patient, a slightly different count.
    function errors(j::Int, lam)
        st = UInt64(20261226) + UInt64(j) * UInt64(7919)
        for _ in 1:3
            st = st * UInt64(6364136223846793005) + UInt64(1442695040888963407)
        end
        u1 = max(Float64(st >> 11) / 9007199254740992.0, 1.0e-12)
        st = st * UInt64(6364136223846793005) + UInt64(1442695040888963407)
        u2 = Float64(st >> 11) / 9007199254740992.0
        r = sqrt(-2.0 * log(u1))
        return (
            r * cos(2.0 * pi * u2) / sqrt(lam[1]),
            r * sin(2.0 * pi * u2) / sqrt(lam[2]),
        )
    end
    function crossing(a, b, e)
        det = a[1] * b[2] - a[2] * b[1]
        return ((b[2] * e[1] - b[1] * e[2]) / det, (a[1] * e[2] - a[2] * e[1]) / det)
    end

    # The part of the window in which |a x + b y| <= w: the band around one line.
    function band(a, b, w, dw, dc)
        q = [(-dw, -dc), (dw, -dc), (dw, dc), (-dw, dc)]
        for side in (1.0, -1.0)
            inside(v) = w - side * (a * v[1] + b * v[2])
            cut = Tuple{Float64, Float64}[]
            for i in eachindex(q)
                v, next = q[i], q[mod1(i + 1, length(q))]
                f, g = inside(v), inside(next)
                f >= 0 && push!(cut, v)
                if f * g < 0
                    s = f / (f - g)
                    push!(cut, (v[1] + s * (next[1] - v[1]), v[2] + s * (next[2] - v[2])))
                end
            end
            q = cut
        end
        return q
    end

    # One plot of the crossing. The window is 2 dw wide and 2 dc high, both in cm. `e` shifts the two lines. In steps 2
    # and 3, a band of 2 standard deviations on each side shows where each line lands in 95% of the scans.
    function put_crossing!(l, r, b0, t, dw, dc, S, n_dot::Int, e, frame::Bool)
        a, b, lam = slopes(S)
        px(x) = 0.5 * (l + r) + 0.5 * (r - l) * x / dw
        py(y) = 0.5 * (b0 + t) + 0.5 * (t - b0) * y / dc
        if frame
            poly!(
                ax,
                box_pts(l, r, b0, t);
                color = "#ffffff",
                strokecolor = FIG_STYLE.spine,
                strokewidth = 2,
            )
            if step_no > 1
                for k in 1:2
                    q = band(a[k], b[k], 2.0 / sqrt(lam[k]), dw, dc)
                    poly!(
                        ax,
                        [(px(v[1]), py(v[2])) for v in q];
                        color = (k == 1 ? c_lo : c_hi, 0.28),
                    )
                end
            end
            for s in (-0.5, 0.0, 0.5)
                lines!(
                    ax,
                    [px(s * dw), px(s * dw)],
                    [b0 - 9.0, b0];
                    color = FIG_STYLE.spine,
                    linewidth = 2,
                )
                lines!(
                    ax,
                    [l - 9.0, l],
                    [py(s * dc), py(s * dc)];
                    color = FIG_STYLE.spine,
                    linewidth = 2,
                )
                put_text!(
                    ax,
                    px(s * dw),
                    b0 - 22.0,
                    @sprintf("%.2f", 10.0 + s * dw),
                    ink,
                    23;
                    bold = false,
                )
                put_text!(
                    ax,
                    l - 38.0,
                    py(s * dc),
                    @sprintf("%.2f", 0.15 + s * dc),
                    ink,
                    23;
                    bold = false,
                )
            end
            put_text!(ax, 0.5 * (l + r), b0 - 58.0, "Water Found (cm)", FIG_STYLE.water, 26)
            text!(
                ax,
                l - 88.0,
                0.5 * (b0 + t);
                text = "Calcium Found (cm)",
                align = (:center, :center),
                rotation = 0.5 * pi,
                fontsize = 26,
                font = :bold,
                color = FIG_STYLE.calcium,
            )
        end
        if e !== nothing
            for k in 1:2
                # a x + b y = e, cut at the top and bottom of the window or at its sides
                pts = Tuple{Float64, Float64}[]
                for y in (-dc, dc)
                    x = (e[k] - b[k] * y) / a[k]
                    abs(x) <= dw && push!(pts, (x, y))
                end
                for x in (-dw, dw)
                    y = (e[k] - a[k] * x) / b[k]
                    abs(y) < dc && push!(pts, (x, y))
                end
                length(pts) >= 2 &&
                    lines!(
                        ax,
                        [px(q[1]) for q in pts[1:2]],
                        [py(q[2]) for q in pts[1:2]];
                        color = k == 1 ? c_lo : c_hi,
                        linewidth = 6,
                    )
            end
        end
        xs, ys = Float64[], Float64[]
        for j in 1:n_dot
            x, y = crossing(a, b, errors(j, lam))
            if abs(x) < dw && abs(y) < dc
                push!(xs, px(x))
                push!(ys, py(y))
            end
        end
        isempty(xs) ||
            scatter!(
                ax,
                xs,
                ys;
                color = (FIG_STYLE.answer, n_dot > 20 ? 0.5 : 0.75),
                markersize = n_dot > 20 ? 13 : 20,
            )
        if e !== nothing && n_dot > 7 && e != (0.0, 0.0)
            # the crossing of the two lines that are shown now, on top of the cloud
            x, y = crossing(a, b, e)
            abs(x) < dw &&
                abs(y) < dc &&
                scatter!(
                    ax,
                    [px(x)],
                    [py(y)];
                    color = FIG_STYLE.answer,
                    strokecolor = :white,
                    strokewidth = 3,
                    markersize = 25,
                )
        end
        return nothing
    end

    S = decode_mat18(d.dect_S)
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Scan the Same Patient Again",
                "2. Three Hundred Scans Make a Cloud",
                "3. Similar Spectra Make a Bigger Cloud",
            )[step_no],
            (
                "Photon counts are random. Each scan shifts both lines a little and drops one green dot.",
                "Each line stays in its band in 95% of the scans. The dots lie where the bands overlap.",
                "Same number of photons. The bands are nearly parallel, so their overlap is long.",
            )[step_no],
            step_no,
            3,
        )
        if step_no <= 2
            put_crossing!(780.0, 1175.0, 110.0, 640.0, 0.1, 0.02, S, 0, nothing, true)
            put_text!(ax, 270.0, 668.0, "10 cm Water", FIG_STYLE.water, 24)
            put_text!(ax, 476.0, 668.0, "0.15 cm Calcium", FIG_STYLE.calcium, 24)
            for k in 1:2
                y = k == 1 ? 560.0 : 260.0
                col = k == 1 ? c_lo : c_hi
                put_text!(
                    ax,
                    20.0,
                    y + 106.0,
                    k == 1 ? "80 kVp" : "140 kVp",
                    col,
                    28;
                    left = true,
                )
                put_tube!(ax, 20.0, 100.0, y - 65.0, y + 65.0, "Tube")
                put_text!(
                    ax,
                    20.0,
                    y - 132.0,
                    k == 1 ? "Average: 107,826" : "Average: 230,969",
                    FIG_STYLE.subtitle,
                    25;
                    left = true,
                    bold = false,
                )
            end
        else
            put_crossing!(125.0, 575.0, 110.0, 540.0, 0.3, 0.08, S, 0, nothing, true)
            put_crossing!(
                725.0,
                1175.0,
                110.0,
                540.0,
                0.3,
                0.08,
                decode_mat18(d.dl_S) .* (sum(S) / sum(decode_mat18(d.dl_S))),
                0,
                nothing,
                true,
            )
            put_text!(ax, 350.0, 640.0, "80 kVp and 140 kVp", ink, 29)
            put_text!(ax, 350.0, 603.0, "Very Different Spectra", FIG_STYLE.answer, 26)
            put_text!(ax, 950.0, 640.0, "One Tube, Two Detector Layers", ink, 29)
            put_text!(ax, 950.0, 603.0, "Similar Spectra", FIG_STYLE.danger, 26)
            for (x, words) in (
                    (350.0, "Two beams from two tube voltages"),
                    (950.0, "The back layer gets what the front transmits"),
                )
                put_text!(ax, x, 568.0, words, ink, 21; bold = false)
            end
            for (x, low, high) in (
                    (565.0, "80 kVp", "140 kVp"),
                    (1165.0, "Front Layer", "Back Layer"),
                )
                # the names of the two lines, in the empty corner of the plot
                for (y, name, col) in ((518.0, low, c_lo), (486.0, high, c_hi))
                    text!(
                        ax,
                        x,
                        y;
                        text = name,
                        align = (:right, :center),
                        fontsize = 24,
                        font = :bold,
                        color = col,
                    )
                end
            end
        end
        return fig
    end

    if step_no == 3
        # the two lines of the latest scan, and the average lines at the end
        now(lam) = n < 300 ? errors(n, lam) : (0.0, 0.0)
        similar = decode_mat18(d.dl_S) .* (sum(S) / sum(decode_mat18(d.dl_S)))
        put_crossing!(125.0, 575.0, 110.0, 540.0, 0.3, 0.08, S, n, now(slopes(S)[3]), false)
        put_crossing!(
            725.0,
            1175.0,
            110.0,
            540.0,
            0.3,
            0.08,
            similar,
            n,
            now(slopes(similar)[3]),
            false,
        )
        return fig
    end
    _, _, lam = slopes(S)
    e = errors(n, lam)
    done = u > 0.99
    for k in 1:2
        y = k == 1 ? 560.0 : 260.0
        parts = [(10.0, :water), (0.15, :calcium)]
        left(cm) = share_left(k == 1 ? tb.S1 : tb.S2, tb, parts, cm)
        put_beams!(
            ax,
            [(left, 100.0 + 415.0 * u, y, 50.0, k == 1 ? c_lo : c_hi)],
            parts,
            100.0,
            142.0,
            33.0,
            515.0,
            y - 65.0,
            y + 65.0;
            wall = 30.0,
        )
        done &&
            put_text!(
                ax,
                20.0,
                y - 95.0,
                @sprintf("Scan %d: ", n) * commas(lam[k] * (1.0 - e[k])) * " Photons",
                ink,
                29;
                left = true,
            )
    end
    shown = done ? n : n - 1
    put_crossing!(
        780.0,
        1175.0,
        110.0,
        640.0,
        0.1,
        0.02,
        S,
        shown,
        shown > 0 ? (shown < 300 ? errors(shown, lam) : (0.0, 0.0)) : nothing,
        false,
    )
    return fig
end

# ╔═╡ 1e01de20-1496-4d36-901b-efea94627349
let
    d = SEC3B_DATA
    frames = [noise_scene(d, k, 1, 0.0, :still) for k in 1:3]
    ticks = Vector{Int}[]
    for scan in 1:7, u in (0.25, 0.5, 0.75, 1.0)
        push!(frames, noise_scene(d, 1, scan, u, :live))
        append!(ticks, fill([1, length(frames)], u < 1.0 ? 1 : 11))
    end
    for step_no in 2:3
        for n in (10, 20, 40, 70, 100, 150, 200, 250, 300)
            push!(frames, noise_scene(d, step_no, n, 1.0, :live))
            append!(ticks, fill([step_no, length(frames)], step_no == 2 ? 3 : 6))
        end
        append!(ticks, fill([step_no, length(frames)], step_no == 2 ? 28 : 55))
    end
    LoopingFigure(noise_scene(d, 1, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ bf825e91-1415-47e8-a0ba-ffa2d4eb1c33
# Where the two lines come from (Eq. 7). Step 1: two counts and an unknown patient. Step 2: guess a patient and send
# the beam through. Step 3: all patients that fit 80 kVp. Step 4: all that fit 140 kVp. Step 5: the one that fits both.
function fit_scene(d, step_no::Int, v::Float64, layer::Symbol)
    H = 900
    fig, ax = beam_figure(H, layer)
    x0, px, x_t, x_d = 190.0, 50.0, 130.0, 860.0
    ink, c_lo, c_hi = FIG_STYLE.text, FIG_STYLE.ray, FIG_STYLE.high
    fx, fy = put_plot!(
        ax,
        (0.0, 14.0),
        (0.0, 0.8),
        [(0.0, "0"), (5.0, "5"), (10.0, "10")],
        [(0.2, "0.2"), (0.4, "0.4"), (0.6, "0.6")],
        "Water in the Estimate (cm)",
        "Calcium in the Estimate (cm)",
        layer === :base;
        x_color = FIG_STYLE.water,
    )
    if layer === :base
        put_tube!(ax, 20.0, x_t, 550.0, 750.0, "Tube")
        put_detector!(ax, x_d, x_d + 40.0, 550.0, 750.0)
        put_text!(ax, x_d + 26.0, 786.0, "Detector", ink, 25)
        lines!(
            ax,
            [20.0, 1180.0],
            [492.0, 492.0];
            color = FIG_STYLE.gray_light,
            linewidth = 2,
        )
        return fig
    end
    tb = scan_tables(d)
    Ts = (
        survive(tb.S1, tb.mw, tb.mc, 10.0, 0.15),
        survive(tb.S2, tb.mw, tb.mc, 10.0, 0.15),
    )
    ps = (-log(Ts[1]), -log(Ts[2]))
    fit_c(k::Int, w::Float64) = max(
        calcium_for(k == 1 ? tb.S1 : tb.S2, tb.mw, tb.mc, ps[k], w),
        0.0,
    )
    still, live = layer === :still,
        layer === :live # what stays the same during a step, and what moves
    ends = ((11.23, 5.3), (10.62, 7.45)) # water in the first and last guess on each line
    still &&
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Two Counts, One Unknown Patient",
                "2. Try a Patient and Send the Beam Through",
                "3. Many Patients Fit One Count",
                "4. The Second Voltage Gives a Second Line",
                "5. Only One Patient Fits Both",
            )[step_no],
            (
                "We know what the tube sent and what arrived. We do not know what is in between.",
                "The right estimate has the same transmission as the real scan.",
                "Trade water for calcium, and the transmission stays the same. Every fit drops a dot.",
                "Calcium attenuates less at 140 kVp, so more of it is needed to replace the water.",
                "Where the lines cross, one patient has the right transmission at both voltages.",
            )[step_no],
            step_no,
            5,
        )

    # A line through the guesses between `w_a` and `w_b`, with a dot at every centimeter of water.
    function put_guesses!(k::Int, w_a::Float64, w_b::Float64)
        ws = [w_a + (w_b - w_a) * i / 30.0 for i in 0:30]
        col = k == 1 ? c_lo : c_hi
        lines!(ax, fx.(ws), [fy(fit_c(k, w)) for w in ws]; color = col, linewidth = 7)
        dots = vcat(w_a, [Float64(w) for w in 13:-1:1 if w_b <= w < w_a - 0.3])
        scatter!(
            ax,
            fx.(dots),
            [fy(fit_c(k, w)) for w in dots];
            color = col,
            markersize = 20,
        )
        return nothing
    end
    step_no >= 4 && still && put_guesses!(1, ends[1]...)
    step_no >= 5 && still && put_guesses!(2, ends[2]...)

    both = step_no == 1 || step_no == 5
    w, c, front = 10.0, 0.15, x_d
    guesses = (6.0, 8.0, 10.0, 11.23)
    n_try = 0
    if step_no == 2
        n_try = clamp(ceil(Int, 4.0 * v), 1, 4) # the pause after a guess shows its result
        w, c = guesses[n_try], 0.0
        front = x_t + (x_d - x_t) * min(1.7 * (4.0 * v - (n_try - 1)), 1.0)
    elseif step_no == 3 || step_no == 4
        k = step_no - 2
        w = ends[k][1] + (ends[k][2] - ends[k][1]) * v
        c = fit_c(k, w)
        live && put_guesses!(k, ends[k][1], w)
    else
        front = x_t + (x_d - x_t) * min(1.4 * v, 1.0)
    end
    arrived = front >= x_d - 0.5
    parts = [(w, :water), (c, :calcium)]
    if step_no > 1 && live
        x_e = x0 + px * (w + c)
        put_text!(
            ax,
            x0 + 0.5 * px * w,
            786.0,
            @sprintf("%.1f cm Water", w),
            FIG_STYLE.water,
            27,
        )
        c > 0.01 &&
            put_text!(
                ax,
                x_e - 0.5 * px * c,
                526.0,
                @sprintf("%.2f cm Calcium", c),
                FIG_STYLE.calcium,
                27,
            )
    end
    share = 1.0
    shown = both ? (1, 2) : step_no == 4 ? (2,) : (1,)
    live &&
        put_beams!(
            ax,
            [
                (
                    cm -> share_left(k == 1 ? tb.S1 : tb.S2, tb, parts, cm),
                    front,
                    both ? (k == 1 ? 695.0 : 600.0) : 650.0,
                    both ? 38.0 : 80.0,
                    k == 1 ? c_lo : c_hi,
                )
                for k in shown
            ],
            step_no == 1 ? [(w + c, :unknown)] : parts,
            x_t,
            x0,
            px,
            x_d,
            550.0,
            750.0,
        )
    for k in shown
        S = k == 1 ? tb.S1 : tb.S2
        yc = both ? (k == 1 ? 695.0 : 600.0) : 650.0
        share = share_left(S, tb, parts, w + c)
        still &&
            put_text!(
                ax,
                940.0,
                yc + 22.0,
                k == 1 ? "80 kVp" : "140 kVp",
                k == 1 ? c_lo : c_hi,
                26;
                left = true,
            )
        arrived &&
            live &&
            put_text!(
                ax,
                940.0,
                yc - 14.0,
                @sprintf("%.1f%% Transmitted", 100.0 * share),
                ink,
                27;
                left = true,
            )
    end
    if step_no == 1 && live
        put_text!(ax, 444.0, 672.0, "?", FIG_STYLE.gray_dark, 110)
        put_text!(ax, 444.0, 585.0, "Unknown Patient", FIG_STYLE.gray_dark, 28)
    end

    # Right of the plot: what the picture means.
    x = 700.0
    if step_no == 1
        live && return fig
        put_text!(ax, x, 420.0, "Known", ink, 31; left = true)
        for (y, name, count, col) in (
                (373.0, L"Y_1", "= 107,826 of 1,500,000 (7.2%)", c_lo),
                (325.0, L"Y_2", "= 230,969 of 1,500,000 (15.4%)", c_hi),
            )
            put_text!(ax, x + 20.0, y, name, col, 38)
            put_text!(ax, x + 48.0, y + 2.0, count, col, 27; left = true)
        end
        put_text!(ax, x, 250.0, "Unknown", ink, 31; left = true)
        put_text!(ax, x + 28.0, 203.0, L"A_{\mathrm{w}}", FIG_STYLE.water, 40)
        put_text!(ax, x + 75.0, 205.0, "cm of water", FIG_STYLE.water, 29; left = true)
        put_text!(ax, x + 28.0, 153.0, L"A_{\mathrm{Ca}}", FIG_STYLE.calcium, 40)
        put_text!(ax, x + 75.0, 155.0, "cm of calcium", FIG_STYLE.calcium, 29; left = true)
    elseif step_no <= 4
        k = step_no == 4 ? 2 : 1
        col = k == 1 ? c_lo : c_hi
        still &&
            put_text!(
                ax,
                x,
                420.0,
                @sprintf("Real Scan: %.1f%% Transmitted", 100.0 * Ts[k]),
                col,
                31;
                left = true,
            )
        if arrived && live
            fits = abs(share - Ts[k]) < 0.0015
            put_text!(
                ax,
                x,
                372.0,
                @sprintf("This Estimate: %.1f%% Transmitted", 100.0 * share),
                ink,
                31;
                left = true,
            )
            put_text!(
                ax,
                x,
                318.0,
                fits ? "It Fits" : "Too High: Add Water",
                fits ? FIG_STYLE.answer : FIG_STYLE.danger,
                33;
                left = true,
            )
        end
        step_no == 2 &&
            still &&
            put_text!(
                ax,
                x,
                225.0,
                "Gray dots: estimates that did not fit.",
                FIG_STYLE.subtitle,
                25;
                left = true,
                bold = false,
            )
        if step_no >= 3 && still
            put_text!(
                ax,
                x,
                225.0,
                "The Line Is Every Patient That Solves",
                ink,
                25;
                left = true,
            )
            put_text!(
                ax,
                x + 190.0,
                165.0,
                k == 1 ?
                    L"\lambda_1(A_{\mathrm{w}},\,A_{\mathrm{Ca}}) = Y_1" :
                    L"\lambda_2(A_{\mathrm{w}},\,A_{\mathrm{Ca}}) = Y_2",
                col,
                46,
            )
            put_text!(
                ax,
                x,
                108.0,
                "Predicted count = counted photons",
                FIG_STYLE.subtitle,
                25;
                left = true,
                bold = false,
            )
        end
    elseif arrived && live
        put_text!(ax, x, 420.0, "The Answer", FIG_STYLE.answer, 33; left = true)
        put_text!(ax, x + 30.0, 355.0, L"\hat{A}_{\mathrm{w}}", FIG_STYLE.water, 46)
        put_text!(ax, x + 75.0, 355.0, "= 10.0 cm Water", FIG_STYLE.water, 34; left = true)
        put_text!(ax, x + 30.0, 285.0, L"\hat{A}_{\mathrm{Ca}}", FIG_STYLE.calcium, 46)
        put_text!(
            ax,
            x + 75.0,
            285.0,
            "= 0.15 cm Calcium",
            FIG_STYLE.calcium,
            34;
            left = true,
        )
        put_text!(ax, x, 195.0, "Two counts gave two lengths.", ink, 27; left = true)
    end

    still && return fig

    # The dots of the guesses.
    if step_no == 2
        for j in 1:n_try
            (j < n_try || arrived) &&
                scatter!(
                    ax,
                    [fx(guesses[j])],
                    [fy(0.0)];
                    color = j == 4 ? c_lo : FIG_STYLE.gray_dark,
                    strokecolor = :white,
                    strokewidth = 3,
                    markersize = j == 4 ? 32 : 26,
                )
        end
    elseif step_no == 3 || step_no == 4
        scatter!(
            ax,
            [fx(w)],
            [fy(c)];
            color = step_no == 3 ? c_lo : c_hi,
            strokecolor = :white,
            strokewidth = 4,
            markersize = 34,
        )
    elseif step_no == 5 && arrived
        scatter!(
            ax,
            [fx(10.0)],
            [fy(0.15)];
            color = (FIG_STYLE.answer, 0.3),
            markersize = 62,
        )
        scatter!(ax, [fx(10.0)], [fy(0.15)]; color = FIG_STYLE.answer, markersize = 32)
    end
    return fig
end

# ╔═╡ b466045e-a107-4ccb-8538-61acb04d2127
let
    d = SEC3B_DATA
    frames = Figure[]
    ticks = Vector{Int}[]
    n_frame = (12, 40, 44, 34, 12)
    n_hold = (34, 16, 30, 26, 60)
    for stage in 1:5
        push!(frames, fit_scene(d, stage, 1.0, :still))
        still = length(frames)
        for i in 1:n_frame[stage]
            push!(frames, fit_scene(d, stage, i / n_frame[stage], :live))
            push!(ticks, [still, length(frames)])
            # in step 2, wait after every guess
            stage == 2 && i % 10 == 0 && append!(ticks, fill([still, length(frames)], 12))
        end
        append!(ticks, fill([still, length(frames)], n_hold[stage]))
    end
    LoopingFigure(fit_scene(d, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 652f9126-f003-4dbc-a635-0cabb07fc72a
# Filtered backprojection of an equiangular fan-beam scan (Kak and Slaney, Section 3.4) with the first `v` of the
# equally spaced angles in P (angles in rows, detector cells in columns). Source radius R and half width ext in cm.
# `start` is the first angle, in steps.
function fan_image(
    P::Matrix{Float64},
    v::Int,
    R::Float64,
    half::Float64,
    n_g::Int,
    ext::Float64,
    start::Float64 = 0.0,
)::Matrix{Float64}
    n_v, n_c = size(P)
    dg = 2.0 * half / n_c
    h = zeros(Float64, n_c)
    h[1] = 1.0 / (8.0 * dg^2)
    for n in 1:2:(n_c - 1)
        h[n + 1] = -0.5 / (pi * sin(n * dg))^2
    end
    im = zeros(Float64, n_g, n_g)
    Q = zeros(Float64, n_c)
    for i in 1:v
        for c in 1:n_c
            s = 0.0
            for k in 1:n_c
                s += P[i, k] * cos(-half + dg * (k - 0.5)) * h[abs(c - k) + 1]
            end
            Q[c] = s * R * dg
        end
        th = 2.0 * pi * (i - 1 + start) / n_v + 0.5 * pi
        st, ct = sin(th), cos(th)
        for b in 1:n_g, a in 1:n_g
            x0 = -ext + 2.0 * ext * (a - 0.5) / n_g
            y0 = -ext + 2.0 * ext * (b - 0.5) / n_g
            hypot(x0, y0) > 0.97 * R * sin(half) && continue # outside the scanned circle
            x = x0 + R * st
            y = y0 - R * ct
            along = x * st - y * ct
            side = x * ct + y * st
            f = (atan(side, along) + half) / dg + 0.5
            j = floor(Int, f)
            if j >= 1 && j < n_c
                w = f - j
                im[a, b] += ((1.0 - w) * Q[j] + w * Q[j + 1]) /
                    (along^2 + side^2) *
                    2.0 *
                    pi /
                    n_v
            end
        end
    end
    return im
end

# ╔═╡ 2146eefe-c3f5-4126-ac5e-477017c01a13
# Every ray: the patient of the one-ray scene in a turning scanner. `v` is the number of measured angles (1 to 72, every
# 5 degrees). At the first angle the tube is on the left, exactly as in the one-ray scene. The solved path lengths fill
# two maps, and fan-beam filtered backprojection of the columns measured so far gives the two images. No noise.
# `at` is the marked angle. After the last angle, the mark is only drawn if it lies inside the sinograms.
function turn_scene(v::Int, layer::Symbol; at::Int = v)
    W, H = 1200, 790
    n_v, n_c, n_g = 72, 61, 40
    R, D, half = 12.5, 23.0, 0.46 # cm, cm, radians
    r_p, r_rod = 5.075, 1.5
    x_rod = 0.5 * r_p
    f_ca = 0.05 # volume fraction of calcium in the rod
    dg = 2.0 * half / n_c

    # Path lengths of water and calcium for every ray (Eq. 2).
    Aw = zeros(Float64, n_v, n_c)
    Aca = zeros(Float64, n_v, n_c)
    for i in 1:n_v, c in 1:n_c
        th = 2.0 * pi * (i - 1) / n_v + 0.5 * pi
        g = -half + dg * (c - 0.5)
        sx, sy = -R * sin(th), R * cos(th)
        dx = sin(g) * cos(th) + cos(g) * sin(th)
        dy = sin(g) * sin(th) - cos(g) * cos(th)
        t0, t1 = ray_chord(sx, sy, dx, dy, 0.0, 0.0, r_p)
        q0, q1 = ray_chord(sx, sy, dx, dy, x_rod, 0.0, r_rod)
        Aca[i, c] = f_ca * (q1 - q0)
        Aw[i, c] = (t1 - t0) - Aca[i, c]
    end

    fig = Figure(
        size = (W, H),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = 0,
        backgroundcolor = layer === :moving ? :transparent : :white,
    )
    if layer !== :moving
        bx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 790.0))
        for m in 1:2
            y = m == 1 ? 485.0 : 175.0
            col = m == 1 ? FIG_STYLE.water : FIG_STYLE.calcium
            name = m == 1 ? "Water" : "Calcium"
            poly!(
                bx,
                box_pts(510.0, 830.0, y - 125.0, y + 125.0);
                color = "#000000",
                strokewidth = 0,
            )
            poly!(
                bx,
                box_pts(935.0, 1185.0, y - 125.0, y + 125.0);
                color = "#000000",
                strokewidth = 0,
            )
            high = m == 1 ? ("10.15 cm", "1") : ("0.15 cm", "0.06")
            put_map_name!(bx, 510, y + 146.0, 320, name, col, "0", high[1])
            put_map_name!(bx, 935, y + 146.0, 250, name, col, "0", high[2])
            put_arrow!(bx, 845.0, y, 922.0, y, col)
            put_text!(bx, 882.0, y + 34.0, "Reconstruct", col, 16)
            text!(
                bx,
                490.0,
                y;
                text = "Detector Cell",
                align = (:center, :center),
                rotation = 0.5 * pi,
                fontsize = 24,
                color = FIG_STYLE.subtitle,
            )
        end
        for (x, name) in (
                (240.0, "Scanner"),
                (670.0, "Path Lengths"),
                (1060.0, "Material Maps"),
            )
            put_text!(bx, x, 672.0, name, FIG_STYLE.text, 29)
        end
        ax = stage_axis(fig, 0, 480, 85, 575, (-16.3, 16.6), (-16.79, 16.79))
        lines!(ax, circle_pts(0.0, 0.0, R); color = FIG_STYLE.gray_light, linewidth = 3)
    end
    layer === :base && return fig

    fx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 790.0))
    done = v >= n_v
    put_text!(fx, 240.0, 27.0, "Orange: Center Ray", FIG_STYLE.subtitle, 21; bold = false)
    put_text!(
        fx,
        670.0,
        27.0,
        "Scanner Angle, 0° to 360°" * (at < n_v ? " (Orange Line: Now)" : ""),
        FIG_STYLE.subtitle,
        21;
        bold = false,
    )
    put_headline!(
        fx,
        790.0,
        done ? "Each Material Has Its Own Map" : "Now Solve Every Ray",
        done ?
            "Path lengths (middle) become volume fractions (right). Each map holds only one material." :
            "The solved rays of one angle fill one column (middle) and add one view to each map (right).",
        done ? 2 : 1,
        2,
    )

    # The scanner at this angle: tube, fan, center ray, and detector cells turn together.
    sx_ax = stage_axis(fig, 0, 480, 85, 575, (-16.3, 16.6), (-16.79, 16.79))
    put_scanner!(
        sx_ax,
        2.0 * pi * (at - 1) / n_v,
        R,
        D,
        half,
        FIG_STYLE.ray,
        true,
        1;
        patient = () -> put_patient!(
            sx_ax,
            0.0,
            0.0,
            r_p,
            (2.2, 1.5);
            rods = ((x_rod, 0.0, FIG_STYLE.rod),),
            r_rod,
        ),
    )

    # Solved path lengths up to this angle, and the images rebuilt from them.
    for m in 1:2
        P = m == 1 ? Aw : Aca
        y = m == 1 ? 485 : 175
        col = m == 1 ? FIG_STYLE.water : FIG_STYLE.calcium
        cm = MAP_COLORS[col]
        x_v = 510.0 + 320.0 * (at - 0.5) / n_v
        mx = stage_axis(fig, 510, 830, y - 125, y + 125, (510.0, 830.0), (0.5, n_c + 0.5))
        part = zeros(Float64, v, n_c)
        for c in 1:n_c, i in 1:v
            part[i, c] = P[i, c]
        end
        if v > 1
            heatmap!(
                mx,
                Float64[510.0 + 320.0 * (i - 0.5) / n_v for i in 1:v],
                Float64[c for c in 1:n_c],
                part;
                colormap = cm,
                colorrange = (0.0, m == 1 ? 10.15 : 0.15),
            )
        end
        at < n_v &&
            lines!(mx, [x_v, x_v], [0.5, n_c + 0.5]; color = FIG_STYLE.ray, linewidth = 3)
        at < n_v &&
            scatter!(
                stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 790.0)),
                [x_v],
                [Float64(y)];
                color = FIG_STYLE.ray,
                strokecolor = "#ffffff",
                strokewidth = 3,
                markersize = 24,
            )
        im = fan_image(P, v, R, half, n_g, 6.0)
        gx = stage_axis(fig, 935, 1185, y - 125, y + 125, (-6.0, 6.0), (-6.0, 6.0))
        gs = Float64[-6.0 + 12.0 * (i - 0.5) / n_g for i in 1:n_g]
        heatmap!(
            gx,
            gs,
            gs,
            im;
            colormap = cm,
            colorrange = (0.0, m == 1 ? 1.0 : 0.06),
            interpolate = true,
        )
    end
    return fig
end

# ╔═╡ eb7917b9-6f6d-4e1a-9b9e-3879edffb3d7
LoopingFigure(
    turn_scene(1, :base),
    [turn_scene(v, :moving) for v in 2:2:72],
    8.0,
    vcat([[i] for i in 1:36], fill([36], 20)),
)

# ╔═╡ 030687da-cdd9-48e5-8109-7ac5f2368bb4
# A calibration formula (Eq. 8) from start to end. Step 1: known plates give one dot each. Step 2: a straight line through
# the dots. Step 3: the line turns the reading of a patient into calcium. Step 4: more calcium than any plate. The water
# is always 10 cm, so the reading at 80 kVp alone is enough for the drawing.
function calibration_scene(d, step_no::Int, v::Float64, layer::Symbol; pointer::Bool = true)
    H = 900
    fig, ax = beam_figure(H, layer)
    x0, px, x_t, x_d = 190.0, 50.0, 130.0, 860.0
    ink, col = FIG_STYLE.text, FIG_STYLE.ray
    fx, fy = put_plot!(
        ax,
        (2.2, 4.0),
        (0.0, 0.9),
        [(2.5, "2.5"), (3.0, "3.0"), (3.5, "3.5"), (4.0, "4.0")],
        [(0.0, "0"), (0.2, "0.2"), (0.4, "0.4"), (0.6, "0.6"), (0.8, "0.8")],
        "Reading p at 80 kVp",
        "Calcium (cm)",
        layer === :base,
    )
    tb = scan_tables(d)
    reading(c::Float64) = -log(survive(tb.S1, tb.mw, tb.mc, 10.0, c))
    plates = (0.05, 0.1, 0.15, 0.2, 0.25)
    if layer === :base
        put_tube!(ax, 20.0, x_t, 550.0, 750.0, "Tube")
        put_detector!(ax, x_d, x_d + 40.0, 550.0, 750.0)
        put_text!(ax, x_d + 26.0, 786.0, "Detector", ink, 25)
        lines!(
            ax,
            [20.0, 1180.0],
            [492.0, 492.0];
            color = FIG_STYLE.gray_light,
            linewidth = 2,
        )
        return fig
    end
    # Least-squares line through the five plates.
    ps = [reading(c) for c in plates]
    mp, mc = sum(ps) / 5.0, sum(plates) / 5.0
    c1 = sum((ps .- mp) .* (plates .- mc)) / sum((ps .- mp).^2)
    formula(p::Float64) = mc + c1 * (p - mp)

    put_headline!(
        ax,
        Float64(H),
        (
            "1. Calibration: Scan Known Plates",
            "2. Draw a Line Through the Dots",
            "3. Use the Line on a Patient",
            "4. More Calcium Than Any Plate",
        )[step_no],
        (
            "We choose the calcium plate ourselves, so each reading gets a known answer: one dot.",
            "The line is the formula. It turns any reading into centimeters of calcium.",
            "Start at the patient's reading, go up to the line, and read off the calcium.",
            "The true curve bends, because low energies are attenuated more. The line does not know that.",
        )[step_no],
        step_no,
        4,
    )
    n = step_no == 1 ?
        clamp(ceil(Int, 5.0 * v), 1, 5) :
        5 # the pause after a plate shows its reading
    c = step_no <= 2 ? plates[n] : step_no == 3 ? 0.15 : 0.75
    front = step_no == 1 ?
        x_t + (x_d - x_t) * min(1.8 * (5.0 * v - (n - 1)), 1.0) :
        step_no == 2 ? x_d : x_t + (x_d - x_t) * min(2.5 * v, 1.0)
    arrived = front >= x_d - 0.5
    parts = [(10.0, :water), (c, :calcium)]
    x_e = x0 + px * (10.0 + c)
    put_text!(ax, x0 + 250.0, 786.0, "10 cm Water", FIG_STYLE.water, 27)
    put_text!(
        ax,
        x_e - 0.5 * px * c,
        526.0,
        step_no <= 2 ?
            @sprintf("Known Plate: %.2f cm Calcium", c) :
            step_no == 3 ? "Patient: ? cm Calcium" : "Patient With More Calcium: ? cm",
        FIG_STYLE.calcium,
        27,
    )
    left(cm) = share_left(tb.S1, tb, parts, cm)
    share = left(10.0 + c)
    put_beams!(ax, [(left, front, 650.0, 80.0, col)], parts, x_t, x0, px, x_d, 550.0, 750.0)
    p = reading(c)
    if arrived
        put_text!(
            ax,
            940.0,
            672.0,
            @sprintf("%.1f%% Transmitted", 100.0 * share),
            ink,
            27;
            left = true,
        )
        put_text!(ax, 940.0, 628.0, @sprintf("Reading p = %.2f", p), col, 29; left = true)
    end

    # The dots of the plates, the line, and the way from a reading to an answer.
    if step_no >= 2
        g = step_no == 2 ? min(1.6 * v, 1.0) : 1.0
        p_a = mp - mc / c1 # where the line gives no calcium
        p_b = p_a + (3.9 - p_a) * g
        lines!(
            ax,
            [fx(p_a), fx(p_b)],
            [fy(0.0), fy(formula(p_b))];
            color = FIG_STYLE.gray_dark,
            linewidth = 6,
            linestyle = :dash,
        )
    end
    if step_no == 4 && v > 0.6
        cs = [0.8 * i / 30.0 for i in 0:30]
        lines!(
            ax,
            [fx(reading(q)) for q in cs],
            fy.(cs);
            color = FIG_STYLE.text,
            linewidth = 6,
        )
        put_text!(ax, fx(3.25), fy(0.8), "Model (Eq. 3)", FIG_STYLE.text, 26)
    end
    m = step_no == 1 && !arrived ? n - 1 : n
    m > 0 &&
        scatter!(
            ax,
            [fx(ps[i]) for i in 1:m],
            [fy(plates[i]) for i in 1:m];
            color = FIG_STYLE.calcium,
            markersize = 24,
        )
    if step_no >= 3 && arrived
        g = clamp((v - 0.4) / 0.2, 0.0, 1.0)
        y1 = fy(formula(p))
        lines!(
            ax,
            [fx(p), fx(p)],
            [95.0, 95.0 + (y1 - 95.0) * min(2.0 * g, 1.0)];
            color = FIG_STYLE.muted,
            linewidth = 5,
        )
        g > 0.5 &&
            lines!(
                ax,
                [fx(p), fx(p) - (fx(p) - 135.0) * (2.0 * g - 1.0)],
                [y1, y1];
                color = FIG_STYLE.muted,
                linewidth = 5,
            )
        scatter!(ax, [fx(p)], [95.0]; color = col, markersize = 22)
        put_text!(ax, fx(p) + 62.0, 120.0, "Patient", col, 24)
        if step_no == 4 && g > 0.5
            # the error of the formula, from its line up to the truth
            lines!(ax, [fx(p), fx(p)], [y1, fy(c)]; color = FIG_STYLE.danger, linewidth = 7)
            scatter!(ax, [fx(p)], [y1]; color = FIG_STYLE.gray_dark, markersize = 12)
            pointer &&
                lines!(
                    ax,
                    [fx(p) + 5.0, fx(p) + 40.0],
                    [0.5 * (y1 + fy(c)), y1 - 26.0];
                    color = FIG_STYLE.danger,
                    linewidth = 3,
                )
            put_text!(
                ax,
                fx(p) + 44.0,
                y1 - 34.0,
                "Error",
                FIG_STYLE.danger,
                24;
                left = true,
            )
        end
        g > 0.5 &&
            scatter!(
                ax,
                [fx(p)],
                [fy(c)];
                color = FIG_STYLE.answer,
                markersize = step_no == 4 ? 14 : 20,
            )
    end

    x = 700.0
    if step_no == 1
        put_text!(
            ax,
            x,
            420.0,
            "Each Dot Is One Known Plate",
            FIG_STYLE.calcium,
            30;
            left = true,
        )
        for i in 1:m
            put_text!(
                ax,
                x,
                365.0 - 45.0 * (i - 1),
                @sprintf("p = %.2f  means  %.2f cm", ps[i], plates[i]),
                ink,
                29;
                left = true,
            )
        end
        put_text!(
            ax,
            x,
            125.0,
            "p = -ln(Transmission)",
            FIG_STYLE.subtitle,
            27;
            left = true,
        )
    elseif step_no == 2
        put_text!(
            ax,
            x,
            420.0,
            "The Formula Is This Line",
            FIG_STYLE.gray_dark,
            30;
            left = true,
        )
        put_text!(
            ax,
            x + 165.0,
            350.0,
            L"\hat{A}_{\mathrm{Ca}} = c_0 + c_1\,p",
            FIG_STYLE.gray_dark,
            48,
        )
        put_text!(ax, x, 270.0, "The dots end at 0.25 cm.", ink, 28; left = true)
        put_text!(ax, x, 230.0, "The line goes on without them.", ink, 28; left = true)
    elseif arrived && v > 0.6
        put_text!(ax, x, 420.0, "The Line Says", FIG_STYLE.gray_dark, 28; left = true)
        put_text!(
            ax,
            x,
            376.0,
            @sprintf("%.2f cm", formula(p)),
            FIG_STYLE.gray_dark,
            40;
            left = true,
        )
        put_text!(ax, x, 306.0, "The Truth", FIG_STYLE.answer, 28; left = true)
        put_text!(ax, x, 262.0, @sprintf("%.2f cm", c), FIG_STYLE.answer, 40; left = true)
        if step_no == 3
            put_text!(
                ax,
                x,
                185.0,
                "It works in the range of the plates.",
                FIG_STYLE.answer,
                29;
                left = true,
            )
        else
            put_text!(
                ax,
                x,
                192.0,
                "The Full-Spectrum Model (Eq. 3)",
                FIG_STYLE.text,
                28;
                left = true,
            )
            put_text!(ax, x, 148.0, @sprintf("%.2f cm", c), FIG_STYLE.text, 40; left = true)
        end
    end
    return fig
end

# ╔═╡ cda54c74-e255-4d8f-8b44-9c526f727cb4
let
    d = SEC3B_DATA
    frames = Figure[]
    ticks = Vector{Int}[]
    n_frame = (40, 12, 20, 20)
    n_hold = (16, 34, 34, 50)
    for stage in 1:4
        for i in 1:n_frame[stage]
            push!(frames, calibration_scene(d, stage, i / n_frame[stage], :moving))
            append!(ticks, fill([length(frames)], stage == 1 && i % 8 == 0 ? 8 : 1))
        end
        append!(ticks, fill([length(frames)], n_hold[stage]))
    end
    LoopingFigure(calibration_scene(d, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 6093cc7e-04b1-4b56-82a9-b6af73147d98
# Why iodine can be told apart: its attenuation jumps up at 33.2 keV. `io` is the iodine concentration (mg/mL) in the
# 3 cm iodine rod, behind 10 cm water and 0.15 cm calcium. The four energy bins start at 20, 33.2, 50, and 70 keV.
function kedge_scene(d, io::Float64, layer::Symbol)
    W, H = 1200, 620
    fig = Figure(
        size = (W, H),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = 0,
        backgroundcolor = layer === :base ? :white : :transparent,
    )
    E = decode_vec(d.E)
    mw = decode_vec(d.mu_water)
    mc = decode_vec(d.mu_ca_mass)
    mi = decode_vec(d.mu_i_mass)
    S = decode_mat18(d.pcct_S)
    p0 = zeros(Float64, 4)
    p1 = zeros(Float64, 4)
    for k in 1:4
        lo = k == 1 ? 20.0 : k == 2 ? 33.2 : k == 3 ? 50.0 : 70.0
        hi = k == 1 ? 33.2 : k == 2 ? 50.0 : k == 3 ? 70.0 : 141.0
        air, a, b = 0.0, 0.0, 0.0
        for e in eachindex(E)
            if E[e] >= lo && E[e] < hi
                s = S[1, e] + S[2, e] + S[3, e] + S[4, e]
                x = s * exp(-(10.0 * mw[e] + 0.15 * d.rho_ca * mc[e]))
                air += s
                a += x
                b += x * exp(-3.0 * 0.001 * io * mi[e])
            end
        end
        p0[k] = -log(a / air)
        p1[k] = -log(b / air)
    end
    if layer === :base
        bx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 620.0))
        put_text!(
            bx,
            300.0,
            498.0,
            "Attenuation of the Pure Materials (per cm)",
            FIG_STYLE.text,
            28,
        )
        put_text!(
            bx,
            905.0,
            498.0,
            "Log-Attenuation p = −ln(Transmission)",
            FIG_STYLE.text,
            28,
        )
        ax = big_axis(fig, 78, 575, 80, 470;
            xlabel = "Photon Energy (keV)",
            xticks = (
                [20.0, 33.2, 50.0, 70.0, 100.0, 140.0],
                ["20", "33.2", "50", "70", "100", "140"],
            ),
            yticks = ([-1.0, 0.0, 1.0, 2.0], ["0.1", "1", "10", "100"]), # powers of ten
        )
        for k in 1:4
            lo = k == 1 ? 20.0 : k == 2 ? 33.2 : k == 3 ? 50.0 : 70.0
            hi = k == 1 ? 33.2 : k == 2 ? 50.0 : k == 3 ? 70.0 : 140.0
            poly!(
                ax,
                box_pts(lo, hi, -1.0, 2.9);
                color = k == 2 ? "#f3e8ff" : isodd(k) ? "#f1f5f9" : "#e2e8f0",
                strokewidth = 0,
            )
            put_text!(
                ax,
                k == 1 ? 27.0 : 0.5 * (lo + hi),
                2.7,
                "Bin " * string(k),
                k == 2 ? FIG_STYLE.iodine : FIG_STYLE.subtitle,
                19,
            )
        end
        ix = 1:241
        xs = Float64[E[i] for i in ix]
        lines!(ax, xs, log10.(mw[ix]); color = FIG_STYLE.water, linewidth = 5)
        lines!(ax, xs, log10.(d.rho_ca .* mc[ix]); color = FIG_STYLE.calcium, linewidth = 5)
        lines!(ax, xs, log10.(4.93 .* mi[ix]); color = FIG_STYLE.iodine, linewidth = 6)
        xlims!(ax, 20.0, 140.0)
        ylims!(ax, -1.0, 2.9)
        put_text!(ax, 115.0, -0.55, "Water", FIG_STYLE.water, 28)
        put_text!(ax, 115.0, 0.05, "Calcium", FIG_STYLE.calcium, 28)
        put_text!(ax, 72.0, 2.1, "Iodine Jumps Up", FIG_STYLE.iodine, 28)
        for q in 0:2:4
            # the scale of p
            y = 95.0 + 60.0 * q
            lines!(bx, [632.0, 640.0], [y, y]; color = FIG_STYLE.spine, linewidth = 2)
            put_text!(bx, 618.0, y, string(q), FIG_STYLE.text, 24; bold = false)
        end
        lines!(bx, [640.0, 640.0], [95.0, 425.0]; color = FIG_STYLE.spine, linewidth = 2)
        lines!(bx, [640.0, 1185.0], [95.0, 95.0]; color = FIG_STYLE.spine, linewidth = 2)
        for k in 1:4
            x = 710.0 + 135.0 * (k - 1)
            poly!(
                bx,
                box_pts(x - 52.0, x + 52.0, 95.0, 95.0 + 60.0 * p0[k]);
                color = FIG_STYLE.muted,
                strokewidth = 0,
            )
            put_text!(
                bx,
                x,
                70.0,
                "Bin " * string(k),
                k == 2 ? FIG_STYLE.iodine : FIG_STYLE.subtitle,
                27,
            )
        end
        put_text!(
            bx,
            905.0,
            28.0,
            "Gray: 10 cm Water, 0.15 cm Calcium. Purple: Iodine.",
            FIG_STYLE.subtitle,
            21;
            bold = false,
        )
    end
    layer === :base && return fig

    fx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 620.0))
    put_headline!(
        fx,
        620.0,
        "Iodine Leaves a Fingerprint",
        "Only iodine jumps up, at 33.2 keV. The bin above the jump grows most.",
        1,
        1,
    )
    for k in 1:4
        x = 710.0 + 135.0 * (k - 1)
        y = 95.0 + 60.0 * p0[k]
        poly!(
            fx,
            box_pts(x - 52.0, x + 52.0, y, y + 60.0 * (p1[k] - p0[k]) + 0.5);
            color = FIG_STYLE.iodine,
            strokewidth = 0,
        )
        put_text!(
            fx,
            x,
            y + 60.0 * (p1[k] - p0[k]) + 24.0,
            @sprintf("+%.2f", p1[k] - p0[k]),
            FIG_STYLE.iodine,
            28,
        )
    end
    put_text!(
        fx,
        965.0,
        452.0,
        @sprintf("3 cm Iodine Rod: %.0f mg/mL", io),
        FIG_STYLE.iodine,
        27,
    )
    return fig
end

# ╔═╡ 051e071d-3c9b-478b-83d5-3aa57e4bd35b
let
    d = SEC3B_DATA
    LoopingFigure(
        kedge_scene(d, 0.0, :base),
        [kedge_scene(d, Float64(g), :moving) for g in 0:12],
        8.0,
        vcat(fill([1], 8), [[i] for i in 2:13 for _ in 1:2], fill([13], 24)),
    )
end

# ╔═╡ 5b0e1c7a-6d2f-4b38-9a41-c3f7d2e85a10
# Step 5 of the scene below: the photons sent at each energy, times the share that passes, are the photons at the detector.
# One bar is 1 keV. The bars are added up to the energy 20 + 60 `u` keV, and the last sum is the expected count.
function spectrum_step!(fx, d, u::Float64, w::Float64, c::Float64, shade, layer::Symbol)
    tb = scan_tables(d)
    ink = FIG_STYLE.text
    share = exp.(-(w .* tb.mw .+ c .* tb.mc))
    sent = [1.5e6 * (tb.S1[2 * j - 1] + tb.S1[2 * j]) for j in 1:60]
    seen = [
        1.5e6 * (tb.S1[2 * j - 1] * share[2 * j - 1] + tb.S1[2 * j] * share[2 * j])
        for j in 1:60
    ]
    b, t, wide = 325.0, 555.0, 255.0
    charts = (
        (
            l = 110.0,
            top = 50000.0,
            ticks = (0, 25000, 50000),
            name = "Photons Sent per keV",
        ),
        (l = 495.0, top = 15.0, ticks = (0, 5, 10, 15), name = "Transmission (%)"),
        (
            l = 905.0,
            top = 5000.0,
            ticks = (0, 2500, 5000),
            name = "Expected Photons per keV",
        ),
    )
    fe(q, e) = q.l + wide * (e - 20.0) / 60.0
    fy(q, v) = b + (t - b) * v / q.top
    label(x, y, s, align) = text!(
        fx,
        x,
        y;
        text = s,
        align = (align, :center),
        fontsize = 24,
        color = ink,
    )
    n = layer === :live ? round(Int, 60 * u) : 0
    if layer === :live && n > 0
        for (q, v) in ((charts[1], sent), (charts[3], seen))
            pts = [(fe(q, 20.0), b)]
            for j in 1:n
                push!(pts, (fe(q, 19.0 + j), fy(q, v[j])), (fe(q, 20.0 + j), fy(q, v[j])))
            end
            push!(pts, (fe(q, 20.0 + n), b))
            poly!(fx, pts; color = blend(FIG_STYLE.ray, "#ffffff", 0.3), strokewidth = 0)
        end
        i = 1:(2 * n + 1)
        lines!(
            fx,
            [fe(charts[2], 19.5 + 0.5 * k) for k in i],
            [fy(charts[2], 100.0 * share[k]) for k in i];
            color = ink,
            linewidth = 4,
        )
        for (e, col) in zip((60, 40, 30), shade)
            e <= 20 + n || continue
            k = 2 * (e - 20) + 1
            y = fy(charts[2], 100.0 * share[k])
            poly!(
                fx,
                circle_pts(fe(charts[2], e), y, 9.0);
                color = col,
                strokecolor = ink,
                strokewidth = 2,
            )
            label(
                fe(charts[2], e) - 6.0,
                y + 26.0,
                @sprintf("%.0f%%", 100.0 * share[k]),
                :right,
            )
        end
        put_text!(
            fx,
            600.0,
            50.0,
            string(
                "Sum from 20 to ",
                20 + n,
                " keV: ",
                commas(sum(sent[1:n])),
                " photons sent, ",
                commas(sum(seen[1:n])),
                " arrive",
            ),
            ink,
            27,
        )
    end
    layer === :live && return nothing
    put_headline!(
        fx,
        720.0,
        "5. Add Up All Energies",
        "The 80 kVp beam has every energy at once. The detector adds up all of the bars on the right.",
        5,
        5,
    )
    for q in charts
        lines!(
            fx,
            [q.l, q.l, q.l + wide],
            [t, b, b];
            color = FIG_STYLE.spine,
            linewidth = 2.5,
        )
        for e in 20:20:80
            lines!(
                fx,
                [fe(q, e), fe(q, e)],
                [b, b - 8.0];
                color = FIG_STYLE.spine,
                linewidth = 2.5,
            )
            label(fe(q, e), b - 24.0, string(e), :center)
        end
        for v in q.ticks
            lines!(
                fx,
                [q.l - 8.0, q.l],
                [fy(q, v), fy(q, v)];
                color = FIG_STYLE.spine,
                linewidth = 2.5,
            )
            label(q.l - 18.0, fy(q, v), commas(Float64(v)), :right)
        end
        label(q.l + 0.5 * wide, 264.0, "Photon Energy (keV)", :center)
        put_text!(fx, q.l + 0.5 * wide, 588.0, q.name, ink, 25)
    end
    put_text!(fx, 405.0, 440.0, L"\times", ink, 60)
    put_text!(fx, 790.0, 440.0, L"=", ink, 60)
    y = 160.0
    # the gray box marks the new part: the sum over all energies
    poly!(
        fx,
        box_pts(262.0, 346.0, 122.0, 208.0);
        color = FIG_STYLE.gray_light,
        strokewidth = 0,
    )
    put_text!(fx, 176.0, y, L"\lambda_k", FIG_STYLE.ray, 52)
    put_text!(fx, 236.0, y, L"=", ink, 52)
    put_text!(fx, 304.0, y, L"\Sigma_E", ink, 50)
    put_text!(fx, 456.0, y, L"S_k(E)", FIG_STYLE.ray, 50)
    put_exponent!(fx, 540.0, y, 50, ink, FIG_STYLE.water, FIG_STYLE.calcium)
    for (x, name) in (
            (172.0, "Arrive"),
            (304.0, "Sum of"),
            (460.0, "Sent (k: 80 kVp)"),
            (840.0, "Transmission"),
        )
        put_text!(fx, x, 106.0, name, FIG_STYLE.subtitle, 24)
    end
    return nothing
end

# ╔═╡ 844ab07f-1ca0-46c2-9c17-500a83611f5f
# Equation (3) built piece by piece: 1 one centimeter of water, 2 many centimeters, 3 a second material, 4 three
# energies of one beam, 5 the whole 80 kVp spectrum.
# The beam is a band whose height is the share of photons that is left. `w` and `c` are cm of pure water and calcium,
# and `u` in [0, 1] is the position of the beam front.
function build_scene(d, stage::Int, u::Float64, w::Int, c::Float64, kev::Int, layer::Symbol)
    W, H = 1200, 720
    ink, hl = FIG_STYLE.text, FIG_STYLE.gray_light
    x0, px = 190.0, 58.0
    x_c = x0 + px * w
    x_d = 900.0
    m_w = decode_vec(d.mu_water)
    m_c = decode_vec(d.mu_ca_mass)
    n_beam = stage == 4 ? 3 : 1
    shade = (
        "#ffb784",
        FIG_STYLE.ray,
        "#c44e08",
    ) # 60, 40, and 30 keV: three shades of one beam
    fig = Figure(
        size = (W, H),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = 0,
        backgroundcolor = layer === :base ? :white : :transparent,
    )
    if layer === :base
        bx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 720.0))
        poly!(
            bx,
            box_pts(10.0, 1190.0, 10.0, 230.0);
            color = "#ffffff",
            strokecolor = FIG_STYLE.gray_light,
            strokewidth = 2,
        )
    end
    layer === :base && return fig
    fx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (0.0, 720.0))
    if stage == 5
        spectrum_step!(fx, d, u, Float64(w), c, shade, layer)
        return fig
    end

    if layer !== :live
        put_tube!(fx, 20.0, 130.0, 320.0, 560.0, "")
        put_text!(fx, 75.0, 456.0, "X-Ray", "#ffffff", 25)
        put_text!(fx, 75.0, 426.0, "Tube", "#ffffff", 25)
        put_text!(fx, x_d + 34.0, 594.0, "Detector", ink, 25)
        put_headline!(
            fx,
            720.0,
            stage == 1 ?
                "1. One Centimeter Attenuates a Fixed Fraction" :
                stage == 2 ?
                    "2. Every Centimeter Does It Again" :
                    stage == 3 ?
                        "3. A Second Material Multiplies" :
                        "4. One Beam Holds Many Energies",
            stage == 1 ?
                @sprintf(
                    "At %d keV, 1 cm of water transmits %.0f%% of the photons and attenuates the rest.",
                    kev,
                    100.0 * exp(-m_w[2 * (kev - 20) + 1]),
                ) :
                stage == 2 ?
                    "Each centimeter transmits the same fraction. Repeating a multiplication gives an exponential." :
                    stage == 3 ?
                        "Calcium attenuates its own fraction of the photons that water transmits." :
                        "Layers are only a way to compare energies. In the real beam, they are mixed everywhere.",
            stage,
            5,
        )
        stage == 1 && put_text!(fx, x0 + 0.5 * px, 594.0, "1 cm Water", FIG_STYLE.water, 25)
        stage >= 2 &&
            put_text!(
                fx,
                x0 + 0.5 * px * w,
                594.0,
                @sprintf("%d cm Water", w),
                FIG_STYLE.water,
                25,
            )
        stage >= 3 &&
            c > 0.0 &&
            put_text!(
                fx,
                x_c + 0.5 * px * c,
                298.0,
                @sprintf("%.2f cm Calcium", c),
                FIG_STYLE.calcium,
                25,
            )
        stage == 4 && put_text!(fx, 130.0, 298.0, "100% of Each", ink, 25)
        # The equation so far. The new piece is highlighted.
        y_eq = 160.0
        if stage == 1
            poly!(fx, box_pts(410.0, 790.0, 112.0, 208.0); color = hl, strokewidth = 0)
            put_text!(
                fx,
                600.0,
                y_eq,
                L"\exp[-1\;\mathrm{cm}\times\mu_{\mathrm{w}}]",
                FIG_STYLE.water,
                52,
            )
            put_text!(
                fx,
                600.0,
                60.0,
                @sprintf(
                    "Linear attenuation coefficient of water: µ = %.2f per cm.",
                    m_w[2 * (kev - 20) + 1],
                ),
                ink,
                27,
            )
        elseif stage == 2
            poly!(fx, box_pts(597.0, 662.0, 112.0, 208.0); color = hl, strokewidth = 0)
            put_text!(
                fx,
                600.0,
                y_eq,
                L"\exp[-A_{\mathrm{w}}\,\mu_{\mathrm{w}}]",
                FIG_STYLE.water,
                52,
            )
            put_text!(
                fx,
                600.0,
                60.0,
                "A is the number of centimeters the ray crosses.",
                ink,
                27,
            )
        elseif stage == 3
            poly!(fx, box_pts(620.0, 802.0, 112.0, 208.0); color = hl, strokewidth = 0)
            put_text!(fx, 432.0, y_eq, L"\exp[-", ink, 50)
            put_text!(
                fx,
                554.0,
                y_eq,
                L"A_{\mathrm{w}}\mu_{\mathrm{w}}",
                FIG_STYLE.water,
                50,
            )
            put_text!(fx, 640.0, y_eq, L"-", ink, 50)
            put_text!(
                fx,
                730.0,
                y_eq,
                L"A_{\mathrm{Ca}}\mu_{\mathrm{Ca}}",
                FIG_STYLE.calcium,
                50,
            )
            put_text!(fx, 816.0, y_eq, L"]", ink, 50)
            put_text!(
                fx,
                600.0,
                60.0,
                "The two transmissions multiply, so the two exponents add.",
                ink,
                27,
            )
        else
            for x in (574.0, 844.0)
                poly!(
                    fx,
                    box_pts(x - 38.0, x + 38.0, 112.0, 208.0);
                    color = hl,
                    strokewidth = 0,
                )
            end
            put_text!(fx, 352.0, y_eq, L"\exp[-", ink, 50)
            put_text!(
                fx,
                476.0,
                y_eq,
                L"A_{\mathrm{w}}\mu_{\mathrm{w}}",
                FIG_STYLE.water,
                50,
            )
            put_text!(fx, 574.0, y_eq, L"(E)", FIG_STYLE.ray, 50)
            put_text!(fx, 640.0, y_eq, L"-", ink, 50)
            put_text!(
                fx,
                732.0,
                y_eq,
                L"A_{\mathrm{Ca}}\mu_{\mathrm{Ca}}",
                FIG_STYLE.calcium,
                50,
            )
            put_text!(fx, 844.0, y_eq, L"(E)", FIG_STYLE.ray, 50)
            put_text!(fx, 890.0, y_eq, L"]", ink, 50)
            put_text!(
                fx,
                600.0,
                60.0,
                "µ depends on the energy E, so each energy has its own exponential.",
                ink,
                27,
            )
        end
    end

    if layer !== :still
        x_t = 130.0
        front = x_t + u * (x_d - x_t)
        ww = stage == 1 ? 1.0 : Float64(w)
        cc = stage >= 3 ? c : 0.0
        energy(b::Int) = n_beam == 1 ? kev : (60, 40, 30)[b]
        # the share of one energy that is left after `cm` centimeters of the blocks
        left(e::Int, cm::Float64) = exp(
            -m_w[2 * (e - 20) + 1] * min(cm, ww) -
                d.rho_ca * m_c[2 * (e - 20) + 1] * clamp(cm - ww, 0.0, cc),
        )
        put_beams!(
            fx,
            [(cm -> left(energy(b), cm), front, 440.0, 102.0, shade[b]) for b in 1:n_beam],
            [(ww, :water), (cc, :calcium)],
            x_t,
            x0,
            px,
            x_d,
            320.0,
            560.0;
            plain = n_beam > 1,
        )
        for b in 1:n_beam
            e = energy(b)
            share = left(e, ww + cc)
            if stage == 2
                for j in 1:w
                    x = x0 + px * j
                    front >= x &&
                        put_text!(
                            fx,
                            x - 0.5 * px,
                            298.0,
                            @sprintf("%.0f%%", 100.0 * left(e, Float64(j))),
                            ink,
                            25,
                        )
                end
            end
            if u > 0.98
                if n_beam == 1
                    put_text!(
                        fx,
                        x_d + 82.0,
                        452.0,
                        @sprintf("%.0f%%", 100.0 * share),
                        ink,
                        42;
                        left = true,
                    )
                    put_text!(fx, x_d + 82.0, 412.0, "Transmitted", ink, 29; left = true)
                else
                    y = 530.0 - 75.0 * (b - 1)
                    poly!(
                        fx,
                        box_pts(x_d + 82.0, x_d + 104.0, y - 11.0, y + 11.0);
                        color = shade[b],
                        strokewidth = 0,
                    )
                    put_text!(
                        fx,
                        x_d + 116.0,
                        y,
                        @sprintf("%d keV", e),
                        ink,
                        26;
                        left = true,
                    )
                    put_text!(
                        fx,
                        x_d + 116.0,
                        y - 31.0,
                        @sprintf("%.0f%% Transmitted", 100.0 * share),
                        ink,
                        22;
                        left = true,
                        bold = false,
                    )
                end
            end
        end
    end
    return fig
end

# ╔═╡ 8ce719ad-89d2-4f4f-8061-d02b40e30a43
let
    d = SEC3B_DATA
    frames = Figure[]
    ticks = Vector{Int}[]
    n_frame = 16
    for stage in 1:5
        push!(frames, build_scene(d, stage, 1.0, 10, 0.15, 60, :still))
        still = length(frames)
        for i in 1:n_frame
            push!(frames, build_scene(d, stage, i / n_frame, 10, 0.15, 60, :live))
            push!(ticks, [still, length(frames)])
        end
        append!(ticks, fill([still, length(frames)], 44))
    end
    LoopingFigure(build_scene(d, 1, 0.0, 10, 0.15, 60, :base), frames, 12.0, ticks)
end

# ╔═╡ 1a2da799-c68d-41cd-809a-ab6212fb11b7
md"""
### Section 5: Methods in the Image Domain
"""

# ╔═╡ e4642280-1097-4dc3-a153-2271683ce9b6
# Section 5 in the image domain. Materials are numbered 1 air, 2 lipid, 3 water, 4 contrast, 5 calcium. "Contrast" is
# water that holds 40 mg/mL of iodine, because Mendonça et al. use the diluted contrast agent and not pure iodine.
const MIX = (
    names = ("Air", "Lipid", "Water", "Contrast", "Calcium"),
    colors = (
        "#94a3b8",
        FIG_STYLE.fat,
        FIG_STYLE.water,
        FIG_STYLE.iodine,
        FIG_STYLE.calcium,
    ),
)

# ╔═╡ eb3183a3-f0b4-4b43-b56d-6fd0894b8045
# Attenuation (1/cm) of the five materials at every energy.
function mix_tables(d)
    mw = decode_vec(d.mu_water)
    f_i = 0.04 / 4.93 # volume fraction of iodine in the contrast
    mk = (1.0 - f_i) .* mw .+ f_i .* 4.93 .* decode_vec(d.mu_i_mass)
    return [
        zeros(length(mw)),
        decode_vec(d.mu_fat),
        mw,
        mk,
        d.rho_ca .* decode_vec(d.mu_ca_mass),
    ]
end

# ╔═╡ 20e95679-19dc-4f2a-9fe3-0ce668b5da22
# One set of material maps gives an image at any energy (Eq. 5). The patient of every section after a
# contrast injection: the calcium rod on the right, and an iodine rod (12 mg/mL) on the left.
# step_no: 1 the patient and one CT image, 2 the maps, 3 other energies, 4 the sum without iodine (VNC).
# The layer `:maps` holds the three maps of steps 2 to 4.
function mix_scene(d, energy::Int, step_no::Int, layer::Symbol)
    W, H = 1200, 560
    iodine = step_no < 4
    fig = Figure(
        size = (W, H),
        fontsize = FIG_STYLE.base_fs,
        figure_padding = 0,
        backgroundcolor = layer === :base ? :white : :transparent,
    )
    # The maps on a grid of 0.1 cm: the share of each pixel inside each circle, times the content of that circle.
    n = 112
    grid = [0.1 * (i - 0.5) - 5.6 for i in 1:n]
    inside(cx, r) = [
        count(
            (x + a - cx)^2 + (y + b)^2 <= r^2
            for a in (-0.03, 0.0, 0.03), b in (-0.03, 0.0, 0.03)
        ) /
            9.0
        for x in grid, y in grid
    ]
    rod_ca, rod_io = inside(2.575, 1.5), inside(-2.575, 1.5)
    # the volume fractions of calcium, contrast (40 mg/mL of iodine in water), and water
    ca, io = 0.05 .* rod_ca, (iodine ? 0.3 : 0.0) .* rod_io
    fw = inside(0.0, 5.075) .- ca .- io
    gs = Float64[i for i in 1:n]
    lim = (0.5, n + 0.5)
    tile(l::Int, r::Int, b::Int, t::Int) = stage_axis(fig, l, r, b + 20, t + 20, lim, lim)

    # The centers of the two rods in pixels: calcium, iodine.
    rods = ((56.5 + 25.75, 56.5), (56.5 - 25.75, 56.5))
    layer === :base && return fig
    if layer === :maps
        bx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (-20.0, 540.0))
        heatmap!(
            tile(20, 250, 150, 380),
            gs,
            gs,
            fw;
            colormap = MAP_COLORS[FIG_STYLE.water],
            colorrange = (0.0, 1.0),
            interpolate = true,
        )
        heatmap!(
            tile(310, 540, 150, 380),
            gs,
            gs,
            ca;
            colormap = MAP_COLORS[FIG_STYLE.calcium],
            colorrange = (0.0, 0.05),
            interpolate = true,
        )
        heatmap!(
            tile(600, 830, 150, 380),
            gs,
            gs,
            io;
            colormap = MAP_COLORS[FIG_STYLE.iodine],
            colorrange = (0.0, 0.3),
            interpolate = true,
        )
        put_map_name!(bx, 20, 403, 230, "Water", FIG_STYLE.water, "0", "1"; fs = 24)
        put_map_name!(bx, 310, 403, 230, "Calcium", FIG_STYLE.calcium, "0", "0.05"; fs = 24)
        put_map_name!(bx, 600, 403, 230, "Contrast", FIG_STYLE.iodine, "0", "0.3"; fs = 24)
        put_text!(bx, 280.0, 270.0, "+", FIG_STYLE.text, 60)
        put_text!(bx, 570.0, 270.0, "+", FIG_STYLE.text, 60)
        put_text!(bx, 887.0, 270.0, "=", FIG_STYLE.text, 60)
        put_text!(bx, 135.0, 108.0, L"\times\;\mu_{\mathrm{w}}(E)", FIG_STYLE.water, 40)
        put_text!(bx, 425.0, 108.0, L"\times\;\mu_{\mathrm{Ca}}(E)", FIG_STYLE.calcium, 40)
        put_text!(bx, 715.0, 108.0, L"\times\;\mu_{\mathrm{con}}(E)", FIG_STYLE.iodine, 40)
        return fig
    end

    i = 2 * (clamp(energy, 40, 140) - 20) + 1
    m_w = decode_vec(d.mu_water)[i]
    m_ca = d.rho_ca * decode_vec(d.mu_ca_mass)[i]
    m_i = mix_tables(d)[4][i]
    fx = stage_axis(fig, 0, W, 0, H, (0.0, 1200.0), (-20.0, 540.0))
    put_headline!(
        fx,
        540.0,
        (
            "1. One CT Number, Two Materials",
            "2. The Maps Tell Them Apart",
            "3. The Maps Also Give Other Images",
            "4. Put Water in Place of the Contrast",
        )[step_no],
        (
            "A CT image is gray. At 100 keV, both rods have nearly the same CT number.",
            "Calcium and contrast each have their own map. Water fills the rest. The sum is the CT image.",
            "The maps never change. Only the three attenuation values change with energy.",
            "The rod is now full of water in the water map. The sum looks like a scan without contrast.",
        )[step_no],
        step_no,
        4,
    )
    hu = Matrix{Float64}(undef, n, n)
    for j in 1:n, k in 1:n
        mu = fw[k, j] * m_w + ca[k, j] * m_ca + io[k, j] * m_i
        hu[k, j] = 1000.0 * (mu / m_w - 1.0)
    end
    # The gray image: its left side, lower side, and size. The names stand below the rods and not in the image.
    l, b, size = step_no == 1 ? (760, 72, 320) : (945, 145, 240)
    heatmap!(
        tile(l, l + size, b, b + size),
        gs,
        gs,
        hu;
        colormap = GRAY,
        colorrange = (-150.0, 700.0),
        interpolate = true,
    )
    put_text!(
        fx,
        l + 0.5 * size,
        b + size + 24.0,
        (step_no == 1 ? "CT Image at " : "CT at ") * "$energy keV",
        FIG_STYLE.text,
        30,
    )
    for (q, name, col, amount) in (
            (rods[1], "Calcium", FIG_STYLE.calcium, "159 mg/mL"),
            (rods[2], "Iodine", FIG_STYLE.iodine, "12 mg/mL"),
        )
        number = hu[round(Int, q[1]), round(Int, q[2])]
        x = l + size * q[1] / n
        put_text!(fx, x, b - 25.0, name, col, 26)
        put_text!(
            fx,
            x,
            b - 57.0,
            @sprintf("%d HU", round(Int, number)),
            FIG_STYLE.text,
            step_no == 1 ? 32 : 27,
        )
        step_no == 1 || continue
        x += 290.0 - (l + 0.5 * size)
        put_text!(fx, x, b - 25.0, name, col, 26)
        put_text!(fx, x, b - 57.0, amount, FIG_STYLE.text, 26)
    end
    if step_no == 1
        cm = size / 11.2
        put_patient!(
            fx,
            290.0,
            b + 0.5 * size,
            5.075 * cm,
            (50.0, 12.0);
            rods = (
                (290.0 + 2.575 * cm, b + 0.5 * size, FIG_STYLE.rod),
                (
                    290.0 - 2.575 * cm,
                    b + 0.5 * size,
                    blend(FIG_STYLE.body, FIG_STYLE.iodine, 0.35),
                ),
            ),
            r_rod = 1.5 * cm,
        )
        put_text!(fx, 290.0, b + size + 24.0, "Patient With Two Rods", FIG_STYLE.text, 30)
        put_arrow!(fx, 510.0, b + 0.5 * size, 725.0, b + 0.5 * size, FIG_STYLE.gray_dark)
        return fig
    end
    put_text!(
        fx,
        20.0,
        0.0,
        "Calcium: 159 of 3,180 mg/mL is 0.05. Contrast: 12 of 40 mg/mL iodine is 0.30. HU = 1000 (μ − μ of water) / (μ of water).",
        FIG_STYLE.subtitle,
        20;
        left = true,
        bold = false,
    )
    put_text!(fx, 135.0, 48.0, @sprintf("%.3f per cm", m_w), FIG_STYLE.water, 28)
    put_text!(fx, 425.0, 48.0, @sprintf("%.3f per cm", m_ca), FIG_STYLE.calcium, 28)
    put_text!(fx, 715.0, 48.0, @sprintf("%.3f per cm", m_i), FIG_STYLE.iodine, 28)
    if !iodine
        # the map is zero, and the attenuation of the contrast is unchanged
        put_text!(fx, 715.0, 285.0, "0", "#ffffff", 40)
        put_text!(fx, 715.0, 240.0, "Replaced by Water", "#ffffff", 23)
    end
    return fig
end

# ╔═╡ c79431bf-64e2-4a10-95a6-14a813b04c40
let
    d = SEC3B_DATA
    frames = [mix_scene(d, 100, s, :moving) for s in 1:2]
    append!(frames, [mix_scene(d, e, 3, :moving) for e in 100:-5:40])
    push!(frames, mix_scene(d, 100, 4, :moving))
    push!(frames, mix_scene(d, 100, 2, :maps), mix_scene(d, 100, 4, :maps))
    maps, without = length(frames) - 1, length(frames)
    ticks = vcat(
        fill([1], 26),
        fill([maps, 2], 28),
        [[maps, i] for i in 3:15 for _ in 1:2],
        fill([maps, 15], 10),
        [[maps, i] for i in 14:-1:3],
        fill([without, 16], 28),
    )
    LoopingFigure(mix_scene(d, 100, 1, :base), frames, 6.0, ticks)
end

# ╔═╡ f88f17f7-653d-42bb-9562-e973ff8db731
# One attenuation value for each material and scan: the average over the photons behind 10 cm of water (Eq. 11).
# Given as CT numbers, so water is 0 and air is -1000.
function mix_corners(d)
    S, mu = decode_mat18(d.dect_S), mix_tables(d)
    hu(m, k) = begin
        s = S[k, :] .* exp.(-10.0 .* mu[3])
        1000.0 * (sum(s .* mu[m]) / sum(s .* mu[3]) - 1.0)
    end
    return [(hu(m, 1), hu(m, 2)) for m in 1:5]
end

# ╔═╡ e27b6b0e-f0fe-46fb-9a62-84ae7d6c66be
# The same corners at two photon energies (keV), as (corners, attenuation of water). No average is needed here, because
# each material has exactly one attenuation value at one energy.
const KEV = (70.0, 140.0)

# ╔═╡ 63b6b9eb-0095-4174-89e8-63ce0a24b973
function kev_corners(d)
    mu, E = mix_tables(d), decode_vec(d.E)
    e = map(x -> argmin(abs.(E .- x)), KEV)
    return (
        [map(k -> 1000.0 * (mu[m][k] / mu[3][k] - 1.0), e) for m in 1:5],
        map(k -> mu[3][k], e),
    )
end

# ╔═╡ 5c0de7a1-0b51-4c1e-8a01-31d5a0c4e101
# The attenuation of water in the two kVp images: the average over the photons behind 10 cm of water, as in Eq. (11).
function kvp_water(d)
    S, mu = decode_mat18(d.dect_S), mix_tables(d)
    behind = exp.(-10.0 .* mu[3])
    return map(k -> sum(S[k, :] .* behind .* mu[3]) / sum(S[k, :] .* behind), (1, 2))
end

# ╔═╡ 5c0de7a1-0b51-4c1e-8a01-31d5a0c4e102
# From the CT number of a voxel (HU) to its attenuation (per cm). `mu_w` is the attenuation of water in the same image. The
# images are in HU, and every plot and equation of Section 5 uses the attenuation. Both give the same volume fractions.
to_mu(hu, mu_w) = mu_w * (1.0 + hu / 1000.0)

# ╔═╡ 5c0de7a1-0b51-4c1e-8a01-31d5a0c4e103
# An attenuation (per cm) with four digits, as in the tables of Section 5.
mu_text(mu) = mu < 1.0 ? @sprintf("%.4f", mu) : @sprintf("%.3f", mu)

# ╔═╡ e8a8c75b-3c3b-4e45-862b-6f724dce8c91
# The rods of the patient (cm): calcium right, contrast left, fatty tissue on top. The last column is the content.
const RODS = (
    (x = 2.5375, y = 0.0, f = (0.0, 0.0, 0.95, 0.0, 0.05)),
    (x = -2.5375, y = 0.0, f = (0.0, 0.0, 0.7, 0.3, 0.0)),
    (x = 0.0, y = 3.0, f = (0.0, 0.5, 0.46, 0.04, 0.0)),
)

# ╔═╡ 0bfbd44f-923b-4638-9fe8-c4aa5c05f4ea
const N_G = 72 # voxels along each side of an image that is 12 cm wide

# ╔═╡ 68b3483c-8e76-4bb7-b451-ba3754c88a06
voxel_cm(i::Int) = -6.0 + 12.0 * (i - 0.5) / N_G

# ╔═╡ 9107d774-87b1-4a50-a43c-484b2981a06e
# Section 9 (scripts/generate_comparison.jl): five methods and six scans of the same patient. `table` holds the mean and the
# spread in the rods, `maps` the lipid, the contrast, and the calcium of every voxel.
COMPARE = let
    o = include(joinpath(@__DIR__, "data", "comparison.jl"))
    open_pair(s) = begin
        b = codeunits(s)
        F = zeros(N_G, N_G, 5)
        for (n, m) in enumerate((2, 4, 5)), j in 1:N_G, i in 1:N_G
            q = i + N_G * (j - 1 + N_G * (n - 1))
            F[i, j, m] = (64 * b64_val(b[2 * q - 1]) + b64_val(b[2 * q])) / 4095.0
        end
        for j in 1:N_G, i in 1:N_G
            in_disk = hypot(voxel_cm(i), voxel_cm(j)) < 5.075
            F[i, j, 1] = in_disk ? 0.0 : 1.0
        end
        F
    end
    (; o.table, maps = map(ms -> map(open_pair, ms), o.maps))
end;

# ╔═╡ 1714e21a-76ba-4920-83c0-414e588de976
let
    t = COMPARE.table
    names = (
        "Projection domain (4)",
        "Image domain (5)",
        "One step (6)",
        "Network (7)",
        "Single energy (8)",
    )
    scans = (:usual, :few_photons, :harder_beam, :moved, :more_material, :new_setting)
    head(what) = "| $what | " *
        join(
            (
                "Usual",
                "Fewer Photons",
                "Harder Beam",
                "Moved 1 mm",
                "More Material",
                "New Setting",
            ),
            " | ",
        ) *
        " |\n| :--- | :---: | :---: | :---: | :---: | :---: | :---: |\n"
    rows(f) = join(
        [
            "| **$(names[n])** | " * join([f(t[s][n]) for s in scans], " | ") * " |"
            for n in 1:5
        ],
        "\n",
    )
    two(v) = replace(@sprintf("%.2f ± %.2f", v...), "-0.00" => "0.00")
    three(v) = replace(@sprintf("%.3f ± %.3f", v...), "-0.000" => "0.000")
    lost = 100 * (1 - t.more_material[2].contrast[1] / 0.75)
    Markdown.parse(
        """
    $(head("Contrast in the iodine rod"))$(rows(r -> three(r.contrast)))
    | **True** | 0.300 | 0.300 | 0.300 | 0.300 | 0.750 | 0.300 |

    $(head("Calcium in the calcium rod"))$(rows(r -> three(r.calcium)))
    | **True** | 0.050 | 0.050 | 0.050 | 0.050 | 0.200 | 0.050 |

    $(head("Lipid in the fatty rod"))$(rows(r -> two(r.fat)))
    | **True** | 0.50 | 0.50 | 0.50 | 0.50 | 0.50 | 0.50 |

    The numbers are the mean and the standard deviation over the voxels of a rod in one scan with one set of noise.

    **No method has the smallest error in every column.** The errors of each method increase when its assumptions are not fulfilled:

    | Method | Smaller Errors | Larger Errors |
    | :--- | :--- | :--- |
    | **Projection domain** | Contrast, in all six scans | Calcium, which is too low in every scan |
    | **Image domain** | Lipid, and the rod averages after a movement | Much material, because beam hardening is not in its model |
    | **One step** | Calcium, in most scans | An unknown beam or a movement |
    | **Network** | Contrast, in scans that resemble its training | The new setting, for which it was not trained |
    | **Single energy** | A movement between the readings | Calcium, when contrast agent is present |

    The reasons, method by method:

    - **Projection domain** keeps the contrast within $(ceil(Int, 100 * maximum(abs(t[s][1].contrast[1] / (s === :more_material ? 0.75 : 0.3) - 1) for s in scans)))% in all six scans, also with much more material, because Eq. (3) contains the whole spectrum. Its calcium is too low in every scan, because the water and iodine maps of the first step cannot describe calcium exactly. The one-step method avoids this error, because it uses the attenuation curve of every material. The error also depends on the spectra. In a calculation without noise, the calcium fraction is 0.040 with the tin filter and 0.031 without it (true 0.050). Most of the difference comes from the few photons below the K-edge of iodine. There, iodine attenuates much less, whereas calcium attenuates more and more (Animation 4.5), so water and iodine describe calcium poorly. Without these photons, the fractions would be 0.044 and 0.041.
    - **Image domain** keeps nearly the same rod averages when the patient moves, but the edges of the rods and of the body have large errors. It has the largest error with more material ($(@sprintf("%.0f", lost))% of the contrast is missing), because Eq. (11) has one attenuation value per material and no beam hardening. Its lipid is the closest to the true value in five of the six scans. The size of the simplified patient helps this method: its attenuation values are averages behind 10 cm of water, and the patient is about 10 cm wide. In the larger chest of Section 9.2, its contrast error is larger. Its calcium is slightly too low here, although it was slightly too high in Section 6.4. The kVp images give this rod a small negative contrast fraction (-0.02 in Section 5.4). In Section 6.4, this fraction was set to 0 after the voxel was solved, and the calcium stayed too high. Here, the step with neighbors keeps all fractions at 0 or above while it solves, which lowers the calcium.
    - **One step** is closest to the calcium in most scans. It explains every photon with its model, so an error of the model goes into the maps. With 1 mm of unknown aluminum, or after a movement of 1 mm, it loses contrast and much of the lipid.
    - **The network** has the most accurate contrast in the scans that resemble its training. With more contrast and calcium than in the training, both fractions stay within 5% of the true values. With the new setting, for which it was not trained, its maps are incorrect. It assigns $(@sprintf("%.3f", t.new_setting[4].false_calcium[1])) calcium to the iodine rod, and its contrast fraction there is slightly negative ($(@sprintf("%.2f", t.new_setting[4].contrast[1]))), because the output of our network is not limited to values between 0 and 1. The low noise of the map does not show the error. Training data with both settings would be a direct way to address it. With fewer photons, its averages in the rods hardly change, but the noise of the lipid in the top rod grows from 0.04 to 0.19.
    - **Single energy** is not affected by a movement between the readings, because it has only one reading. It assigns the calcium rod to contrast, because contrast agent explains the same CT number. Its contrast in the iodine rod is $(@sprintf("%.2f", t.usual[5].contrast[1])) in the usual scan, closer to 0.30 than the $(@sprintf("%.2f", t.usual[2].contrast[1])) of "Image domain". This does not mean that one energy measures iodine better. Beam hardening lowers the CT number of the rod by a larger fraction at 80 kVp than at 140 kVp. "Image domain" explains this change with a little false calcium, which lowers its contrast further. The single-energy method assigns the whole rod to the contrast.

    **Fewer photons, or more smoothing?** With fewer photons, "Projection domain" and "Image domain" still find about the right lipid on average, but the values of single voxels vary by ± $(@sprintf("%.2f", t.few_photons[2].fat[2])). In a test, ``\\beta`` kept its value from the usual scan. Eq. (16) divides the squared difference from the images by the squared noise, which is 20 times larger, so the neighbors then have 20 times more influence. The variation in "Image domain" falls to ± $(@sprintf("%.2f", COMPARISON_REPEATS.stronger[2].fat[2])), but the lipid falls to $(@sprintf("%.2f", COMPARISON_REPEATS.stronger[2].fat[1])), because the faint edge of the fatty rod is lost in the noise and the rod is averaged with the water around it. **A smooth map is not always a more accurate map.**

    **What this comparison does not show.** The patient is a disk of known materials, the detector is ideal, and the network was trained with patients of the same shape. Other choices of the number of iterations, the neighbor weight, or the training would change the numbers. The averages of the rods also do not show errors at edges. After a movement of 1 mm, the root-mean-square lipid error over the whole body and its edge grows from $(@sprintf("%.2f", COMPARISON_REPEATS.table.usual[2].body_fat[2])) to $(@sprintf("%.2f", COMPARISON_REPEATS.table.moved[2].body_fat[2])) for "Image domain", and by a similar amount for "Projection domain" and "One step". The spatial resolution of the methods was not made equal, and "One step" used smaller voxels in its calculation. The standard deviations therefore do not rank the methods. The comparison shows where the errors of these examples come from, and not which method is best in clinical use.
    """,
    )
end

# ╔═╡ f2ca97a6-e047-4e83-9a5c-8cc503a82bb7
# The true volume fractions of the patient with the first `n_rod` rods, for every voxel.
function true_maps(n_rod::Int)
    F = zeros(N_G, N_G, 5)
    for j in 1:N_G, i in 1:N_G, a in -2:2, b in -2:2
        x, y = voxel_cm(i) + a / 30.0, voxel_cm(j) + b / 30.0
        f = hypot(x, y) > 5.075 ? (1.0, 0.0, 0.0, 0.0, 0.0) : (0.0, 0.0, 1.0, 0.0, 0.0)
        for q in 1:n_rod
            hypot(x - RODS[q].x, y - RODS[q].y) <= 1.5 && (f = RODS[q].f)
        end
        for m in 1:5
            F[i, j, m] += f[m] / 25.0
        end
    end
    return F
end

# ╔═╡ 16b63fee-d810-4c2e-993e-fe77d4dbb9fb
# Random numbers with average 0 and standard deviation 1, the same in every run.
function noise_source(seed::Int)
    st = UInt64(seed)
    function next()
        st = st * UInt64(6364136223846793005) + UInt64(1442695040888963407)
        u = max(Float64(st >> 11) / 9007199254740992.0, 1.0e-12)
        st = st * UInt64(6364136223846793005) + UInt64(1442695040888963407)
        return sqrt(-2.0 * log(u)) * cos(2.0 * pi * Float64(st >> 11) / 9007199254740992.0)
    end
    return next
end

# ╔═╡ d5326f7e-d6d3-42bc-8414-cea722486ab1
const FAN = (
    n_v = 180,
    n_c = 121,
    R = 12.5,
    half = 0.46,
) # angles, detector cells, tube distance (cm), half fan (rad)

# ╔═╡ 93d6ad0c-be01-41e9-8ae1-8764bb0d895b
# Photons counted by one detector cell without noise: the average of three thin rays. `S` holds one spectrum per row.
function cell_counts(S, mu, view::Float64, c::Int, n_rod::Int, rods = RODS[1:n_rod])
    (; n_v, n_c, R, half) = FAN
    dg = 2.0 * half / n_c
    th = 2.0 * pi * (view - 1.0) / n_v + 0.5 * pi
    lam = zeros(size(S, 1))
    for q in -1:1
        g = -half + dg * (c - 0.5 + q / 3.0)
        sx, sy = -R * sin(th), R * cos(th)
        dx = sin(g) * cos(th) + cos(g) * sin(th)
        dy = sin(g) * sin(th) - cos(g) * cos(th)
        t0, t1 = ray_chord(sx, sy, dx, dy, 0.0, 0.0, 5.075)
        cm = [0.0, 0.0, t1 - t0, 0.0, 0.0]
        for r in rods
            a0, a1 = ray_chord(sx, sy, dx, dy, r.x, r.y, 1.5)
            cm[3] -= a1 - a0
            cm .+= (a1 - a0) .* r.f
        end
        left = exp.(-(cm[2] .* mu[2] .+ cm[3] .* mu[3] .+ cm[4] .* mu[4] .+ cm[5] .* mu[5]))
        for k in axes(S, 1)
            lam[k] += sum(S[k, :] .* left) / 3.0
        end
    end
    return lam
end

# ╔═╡ fb96d827-915c-49c6-bdea-46a27ee21ee2
# Scan the patient twice (80 kVp, and 140 kVp with tin), with 1.5 million photons per ray and scan, and rebuild one CT
# image per scan. The tube of the second scan is half a step ahead, so the two scans share no ray. Each reading is
# corrected as if the ray had crossed only water, which is what a scanner does before it rebuilds an image.
function two_images(d, n_rod::Int; noise::Bool = true, rods = RODS[1:n_rod])
    S, mu = decode_mat18(d.dect_S), mix_tables(d)
    (; n_v, n_c, R, half) = FAN
    gauss = noise_source(20261226 + n_rod)
    images = Matrix{Float64}[]
    for k in 1:2
        s0 = S[k:k, :]
        sent = sum(s0)
        water = [-log(sum(s0[1, :] .* exp.(-0.05 * w .* mu[3])) / sent) for w in 0:260]
        P = zeros(n_v, n_c)
        for i in 1:n_v, c in 1:n_c
            lam = cell_counts(s0, mu, i + 0.5 * (k - 1), c, n_rod, rods)[1]
            p = -log((lam + (noise ? sqrt(lam) * gauss() : 0.0)) / sent)
            j = clamp(searchsortedlast(water, p), 1, 260)
            P[i, c] = 0.05 * (j - 1 + (p - water[j]) / (water[j + 1] - water[j]))
        end
        im = fan_image(P, n_v, R, half, N_G, 6.0, 0.5 * (k - 1))
        push!(images, 1000.0 .* (im .- 1.0))
    end
    return images
end

# ╔═╡ 6ded8806-d151-4531-945d-62705174b1fa
# The route of Mendonça et al. (Fig. 2 of the paper). Both readings follow the same ray. Each ray is solved for water
# and contrast with every energy (Eq. 6), the two maps are rebuilt, and Eq. (14) turns them into images at two energies.
# Returns the two maps and the two images.
function kev_images(d, n_rod::Int; noise::Bool = true)
    S, mu = decode_mat18(d.dect_S), mix_tables(d)
    (; n_v, n_c, R, half) = FAN
    sent = vec(sum(S; dims = 2))
    basis = (mu[3], mu[4]) # water and contrast (40 mg/mL of iodine)
    gauss = noise_source(20261326 + n_rod)
    P = [zeros(n_v, n_c) for _ in 1:2]
    for i in 1:n_v, c in 1:n_c
        lam = cell_counts(S, mu, Float64(i), c, n_rod)
        p = [-log((l + (noise ? sqrt(l) * gauss() : 0.0)) / s) for (l, s) in zip(lam, sent)]
        a = [sum(p) / 0.4, 0.0]
        for _ in 1:8
            # Newton steps: the slopes of the two readings say how to correct the two lengths
            left = exp.(-(a[1] .* basis[1] .+ a[2] .* basis[2]))
            l = S * left
            J = [sum(S[k, :] .* left .* basis[m]) / l[k] for k in 1:2, m in 1:2]
            r = [p[k] + log(l[k] / sent[k]) for k in 1:2]
            det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
            a[1] += (r[1] * J[2, 2] - J[1, 2] * r[2]) / det
            a[2] += (J[1, 1] * r[2] - r[1] * J[2, 1]) / det
        end
        P[1][i, c], P[2][i, c] = a
    end
    maps = [fan_image(p, n_v, R, half, N_G, 6.0) for p in P]
    at_energy(e) = 1000.0 .* (maps[1] .+ maps[2] .* (basis[2][e] / basis[1][e]) .- 1.0)
    images = map(keV -> at_energy(argmin(abs.(decode_vec(d.E) .- keV))), KEV)
    return (maps, images)
end

# ╔═╡ 9cc14fd2-4333-464c-82c7-ab6ba8d51523
# Two materials (Eq. 12): two equations, two fractions, no rule about their sum. `a` and `b` are the two materials.
function solve_two(p, V, a::Int, b::Int)
    a1, a2, b1, b2 = 1.0 + V[a][1] / 1000.0,
        1.0 + V[a][2] / 1000.0,
        1.0 + V[b][1] / 1000.0,
        1.0 + V[b][2] / 1000.0
    q1, q2 = 1.0 + p[1] / 1000.0, 1.0 + p[2] / 1000.0
    det = a1 * b2 - b1 * a2
    return ((q1 * b2 - b1 * q2) / det, (a1 * q2 - q1 * a2) / det)
end

# ╔═╡ 4542323a-30d0-4c19-ac5f-a3dfdefa60d4
# Three materials (Eq. 13): the fractions add up to 1. Each fraction is the area of the triangle between the dot and
# the opposite side, divided by the area of the whole triangle.
function solve_three(p, V, t::NTuple{3, Int})
    area(u, v, w) = (v[1] - u[1]) * (w[2] - u[2]) - (w[1] - u[1]) * (v[2] - u[2])
    a, b, c = V[t[1]], V[t[2]], V[t[3]]
    all_ = area(a, b, c)
    return (area(p, b, c) / all_, area(a, p, c) / all_, area(a, b, p) / all_)
end

# ╔═╡ 16b26f74-5d55-424f-bcf4-84c0e00f190c
# Distance in attenuation from a dot to a triangle that does not contain it. `mu_w`: attenuation of water in each image.
function triangle_gap(p, V, t::NTuple{3, Int}, mu_w)
    side(u, v) = begin
        e, q = (v .- u) .* mu_w, (p .- u) .* mu_w
        s = clamp(sum(q .* e) / sum(e.^2), 0.0, 1.0)
        hypot((q .- s .* e)...)
    end
    return min(side(V[t[1]], V[t[2]]), side(V[t[2]], V[t[3]]), side(V[t[3]], V[t[1]]))
end

# ╔═╡ 061660f2-8b1e-4150-a50a-eb9c0833026d
# Algorithm 1 of Mendonça et al. (2014). Go down the list: the first triangle that contains the dot wins. If none
# does, take the solution of the nearest triangle as it is, with its negative fraction. Returns the number of the
# triplet, the five fractions, and if a triangle contained the dot.
function mendonca(p, V, list, mu_w)
    best, gap, pick = (0.0, 0.0, 0.0), Inf, 0
    for (k, t) in enumerate(list)
        f = solve_three(p, V, t)
        if all(x -> 0.0 <= x <= 1.0, f)
            best, gap, pick = f, 0.0, k
            break
        end
        g = triangle_gap(p, V, t, mu_w)
        g < gap && ((best, gap, pick) = (f, g, k))
    end
    F = zeros(5)
    for m in 1:3
        F[list[pick][m]] = best[m]
    end
    return (pick, F, gap == 0.0)
end

# ╔═╡ e686ece2-d81f-4171-bd16-439992b85a25
# The list of this section: fatty tissue with contrast, bone or plaque with contrast, and the edge of the body.
const LIST = ((2, 3, 4), (3, 4, 5), (1, 2, 3))

# ╔═╡ e462b14c-fadf-4a73-a2af-8d78aa39485d
function list_maps(im, V, list, mu_w)
    F = zeros(size(im[1])..., 5)
    for j in axes(F, 2), i in axes(F, 1)
        F[i, j, :] .= mendonca((im[1][i, j], im[2][i, j]), V, list, mu_w)[2]
    end
    return F
end

# ╔═╡ e08b0821-548a-4986-ac36-63ea9461fb72
# Noise of the two images, measured inside the water at the bottom of the patient: a table with the variance of each image
# and, in the corner, how the two noises move together. Two separate scans share no photons, so there the corner is 0.
const FLAT = [
    CartesianIndex(i, j)
    for i in 1:N_G
    for j in 1:N_G
    if hypot(voxel_cm(i), voxel_cm(j) + 2.8) < 1.1
]

# ╔═╡ 6f68682c-5b06-4be8-801d-fba072edb7c7
function image_noise(im; linked::Bool, flat = FLAT)
    v = [(im[1][I], im[2][I]) for I in flat]
    m = map(k -> sum(x[k] for x in v) / length(v), (1, 2))
    C = [
        sum((x[k] - m[k]) * (x[n] - m[n]) for x in v) / (length(v) - 1)
        for k in 1:2, n in 1:2
    ]
    linked || (C[1, 2] = C[2, 1] = 0.0)
    return C
end

# ╔═╡ f27c412a-e399-43c5-bbe2-ea551077533b
# The inverse of such a table, which is the weight of the two misfits (Eqs. 16 and 17).
noise_weight(C) = [C[2, 2] -C[1, 2]; -C[2, 1] C[1, 1]] ./
    (C[1, 1] * C[2, 2] - C[1, 2] * C[2, 1])

# ╔═╡ 47e51081-5ea7-49c6-b1f9-e5ff8dac9854
# The weight between each voxel and its right (1) and upper (2) neighbor: 1 in flat regions, `low` across an edge.
# Edges are found in the two CT images before any decomposition: a step above 1.5 times the noise of one voxel, after
# averaging 3 by 3 voxels.
function neighbor_weights(im, C, low::Float64 = 0.002)
    n_x, n_y = size(im[1])
    s = (sqrt(C[1, 1]), sqrt(C[2, 2]))
    # average of 3 by 3 voxels, so that noise is not mistaken for an edge
    around(a, i, j) = sum(
        a[clamp(i + p, 1, n_x), clamp(j + q, 1, n_y)]
        for p in -1:1, q in -1:1
    ) /
        9.0
    soft = map(a -> [around(a, i, j) for i in 1:n_x, j in 1:n_y], im)
    E = fill(low, n_x, n_y, 2)
    for j in 1:n_y, i in 1:n_x, h in 1:2
        i2, j2 = i + (h == 1), j + (h == 2)
        (i2 > n_x || j2 > n_y) && (E[i, j, h] = 0.0; continue)
        flat = all(abs(soft[k][i, j] - soft[k][i2, j2]) < 1.5 * s[k] for k in 1:2)
        flat && (E[i, j, h] = 1.0)
    end
    return E
end

# ╔═╡ 4cf5a2ed-7498-46af-b2ba-4667b7a556d7
# Niu et al. (2014), Eq. (16): the maps of two materials that agree with the two CT images and with their neighbors.
# Conjugate gradient, as in the paper. Returns the maps of every iteration, starting with the direct solution.
# `low` is the weight across an edge.
function niu_two(im, V, a::Int, b::Int, beta::Float64, n_iter::Int; low::Float64 = 0.002)
    C = image_noise(im; linked = false)
    v = (C[1, 1], C[2, 2]) ./ 1.0e6
    A = [1.0 + V[m][k] / 1000.0 for k in 1:2, m in (a, b)]
    H = [sum(A[k, m] * A[k, n] / v[k] for k in 1:2) for m in 1:2, n in 1:2]
    E = neighbor_weights(im, C, low)
    function apply(X)
        Y = similar(X)
        for j in 1:N_G, i in 1:N_G, m in 1:2
            Y[i, j, m] = H[m, 1] * X[i, j, 1] + H[m, 2] * X[i, j, 2]
        end
        for j in 1:N_G, i in 1:N_G, h in 1:2
            w = beta * E[i, j, h]
            w == 0.0 && continue
            i2, j2 = i + (h == 1), j + (h == 2)
            for m in 1:2
                g = w * (X[i, j, m] - X[i2, j2, m])
                Y[i, j, m] += g
                Y[i2, j2, m] -= g
            end
        end
        return Y
    end
    X = zeros(N_G, N_G, 2)
    B = zeros(N_G, N_G, 2)
    for j in 1:N_G, i in 1:N_G
        p = (im[1][i, j], im[2][i, j])
        X[i, j, :] .= solve_two(p, V, a, b)
        for m in 1:2
            B[i, j, m] = sum(A[k, m] * (1.0 + p[k] / 1000.0) / v[k] for k in 1:2)
        end
    end
    maps = [copy(X)]
    r = B .- apply(X)
    q = copy(r)
    rr = sum(r.^2)
    for _ in 1:n_iter
        Aq = apply(q)
        s = rr / sum(q .* Aq)
        X .+= s .* q
        r .-= s .* Aq
        r2 = sum(r.^2)
        q .= r .+ (r2 / rr) .* q
        rr = r2
        push!(maps, copy(X))
    end
    return maps
end

# ╔═╡ a113bd27-71b7-4838-bba1-90e2d4120500
# The same balance for the triplets of a list, in the spirit of Xue et al. (2017). In every round, each voxel takes the
# triplet and the fractions (at least 0, sum 1) that agree best with its two CT numbers and with its four neighbors.
# The noise of the two images is linked, so the misfit is measured with Eq. (17).
function list_smooth(im, V, list, mu_w, beta::Float64, n_iter::Int; flat = FLAT)
    C = image_noise(im; linked = true, flat)
    n_x, n_y = size(im[1])
    W = noise_weight(C)
    E = neighbor_weights(im, C)
    product(u, w) = u[1] * (W[1, 1] * w[1] + W[1, 2] * w[2]) +
        u[2] * (W[2, 1] * w[1] + W[2, 2] * w[2])
    F = list_maps(im, V, list, mu_w)
    for j in 1:n_y, i in 1:n_x
        # start with fractions that are allowed
        f = clamp.(F[i, j, :], 0.0, 1.0)
        F[i, j, :] .= f ./ sum(f)
    end
    # The lowest cost on the line from u to w, for the misfit and the pull `n` of the neighbors toward `g`.
    function on_line(p, u, w, g, n)
        e = V[w] .- V[u]
        return clamp(
            (product(e, p .- V[u]) + n * (g[w] - g[u] + 1.0)) / (product(e, e) + 2.0 * n),
            0.0,
            1.0,
        )
    end
    function cost(p, f, g, n)
        q = map(k -> sum(f[m] * V[m][k] for m in 1:5) - p[k], (1, 2))
        return product(q, q) + n * sum((f .- g).^2)
    end
    rounds = [copy(F)]
    for _ in 1:n_iter
        for color in 0:1, j in 1:n_y, i in 1:n_x
            (i + j) % 2 == color || continue
            p = (im[1][i, j], im[2][i, j])
            n, g = 0.0, zeros(5)
            for (i2, j2, w) in (
                    (i + 1, j, E[i, j, 1]),
                    (i - 1, j, i > 1 ? E[i - 1, j, 1] : 0.0),
                    (i, j + 1, E[i, j, 2]),
                    (i, j - 1, j > 1 ? E[i, j - 1, 2] : 0.0),
                )
                w > 0.0 || continue
                n += beta * w
                g .+= beta * w .* F[i2, j2, :]
            end
            n > 0.0 && (g ./= n)
            best, low = F[i, j, :], Inf
            for (a, b, c) in list
                # inside the triangle: two unknowns, x and y, along two sides
                e1, e2, q = V[b] .- V[a], V[c] .- V[a], p .- V[a]
                h11, h22 = product(e1, e1) + 2.0 * n, product(e2, e2) + 2.0 * n
                h12 = product(e1, e2) + n
                r1 = product(e1, q) + n * (g[b] - g[a] + 1.0)
                r2 = product(e2, q) + n * (g[c] - g[a] + 1.0)
                det = h11 * h22 - h12^2
                x, y = (r1 * h22 - r2 * h12) / det, (h11 * r2 - h12 * r1) / det
                tries = if x >= 0.0 && y >= 0.0 && x + y <= 1.0
                    [((a, 1.0 - x - y), (b, x), (c, y))]
                else
                    # on a side of the triangle
                    on_side(u, w, z, s) = ((u, 1.0 - s), (w, s), (z, 0.0))
                    [
                        on_side(u, w, z, on_line(p, u, w, g, n))
                        for (u, w, z) in ((a, b, c), (b, c, a), (c, a, b))
                    ]
                end
                for t in tries
                    f = zeros(5)
                    for (m, x_m) in t
                        f[m] = x_m
                    end
                    z = cost(p, f, g, n)
                    z < low && ((best, low) = (f, z))
                end
            end
            F[i, j, :] .= best
        end
        push!(rounds, copy(F))
    end
    return rounds
end

# ╔═╡ 80ebdbc5-7506-4260-971d-6835fc9972e7
# The chest: one slice of the XCAT phantom, scanned like the disk (scripts/generate_chest.jl). The blood holds 12 mg/mL of
# iodine, and a calcified plaque lies on the wall of the aorta. The images are solved with the list of Section 5. The
# water corner is replaced by soft tissue, because most of a chest is soft tissue and not water.
CHEST = let
    c = include(joinpath(@__DIR__, "data", "chest.jl"))
    decode(t) = begin
        s = codeunits(t.s)
        [
            t.vmin +
                (t.vmax - t.vmin) *
                    (
                        64 * b64_val(s[2 * (i + t.nx * (j - 1)) - 1]) +
                            b64_val(s[2 * (i + t.nx * (j - 1))])
                    ) /
                    4095.0
            for i in 1:t.nx, j in 1:t.ny
        ]
    end
    kvp, kev = map(decode, c.kvp), map(decode, c.kev)
    n_x, n_y = size(kvp[1])
    label = reshape([b64_val(b) for b in codeunits(c.label)], n_x, n_y)
    x_cm(i) = c.h * (i - 0.5 - n_x / 2)
    y_cm(j) = c.h * (j - 0.5 - n_y / 2)
    # The voxels of one label whose neighbors, up to `m` voxels away, have the same label.
    inside(l, m) = [
        I
        for I in findall(==(l), label)
        if all(label[I + CartesianIndex(a, b)] == l for a in -m:m, b in -m:m)
    ]
    d, (V, mu_w) = SEC3B_DATA, kev_corners(SEC3B_DATA)
    e = map(k -> argmin(abs.(decode_vec(d.E) .- k)), KEV)
    f_i = 0.04 ./
        map(k -> decode_vec(d.mu_water)[k], e) .*
        map(k -> decode_vec(d.mu_i_mass)[k], e)
    soft = c.soft
    U = [V[1], V[2], soft, Tuple(soft .+ 1000.0 .* f_i), V[5]]
    flat = inside(8, 2)
    aorta = [
        I
        for I in inside(7, 2)
        if hypot(x_cm(I[1]) - c.aorta[1], y_cm(I[2]) - c.aorta[2]) < c.aorta[3]
    ]
    (;
        kvp,
        kev,
        label,
        h = c.h,
        x_cm,
        y_cm,
        place = c.aorta,
        aorta,
        plaque = inside(10, 2),
        U,
        list = list_maps(kev, U, LIST, mu_w),
        smooth = last(list_smooth(kev, U, LIST, mu_w, 30.0, 12; flat)),
    )
end;

# ╔═╡ 9c21a502-74c7-41f0-91c5-2c9b14693036
# All results of Section 5, computed once. Patient 1 has the calcium rod, patient 2 also the iodine rod, and patient 3
# also the fatty rod.
SEC5 = let
    V = mix_corners(SEC3B_DATA)       # corners in the kVp images
    U, mu_w = kev_corners(SEC3B_DATA) # corners in the keV images
    mu_kvp = kvp_water(SEC3B_DATA)    # attenuation of water in the kVp images
    maps, kev = kev_images(SEC3B_DATA, 3)
    im = [two_images(SEC3B_DATA, n) for n in 1:3]
    direct = [zeros(N_G, N_G, 2) for _ in 1:2] # two materials, patients 1 and 2
    three = zeros(N_G, N_G, 5)                 # three materials, patient 3
    for j in 1:N_G, i in 1:N_G
        for n in 1:2
            direct[n][i, j, :] .= solve_two((im[n][1][i, j], im[n][2][i, j]), V, 3, 5)
        end
        three[i, j, 3:5] .= solve_three((im[3][1][i, j], im[3][2][i, j]), V, (3, 4, 5))
    end
    in_rod(q) = [
        CartesianIndex(i, j)
        for j in 1:N_G
        for i in 1:N_G
        if hypot(voxel_cm(i) - RODS[q].x, voxel_cm(j) - RODS[q].y) < 1.1
    ]
    in_water = [
        CartesianIndex(i, j)
        for j in 1:N_G
        for i in 1:N_G
        if hypot(voxel_cm(i), voxel_cm(j) + 2.8) < 1.1
    ]
    rods = [in_rod(q) for q in 1:3]
    # The two CT numbers of rod q in patient n, averaged over the rod.
    dot(n, q) = Tuple(sum(im[n][k][I] for I in rods[q]) / length(rods[q]) for k in 1:2)
    kev_dot(q) = Tuple(sum(kev[k][I] for I in rods[q]) / length(rods[q]) for k in 1:2)
    voxel(I) = (kev[1][I], kev[2][I])
    # Voxels of the fatty rod that lie in the triangle with contrast and also in the triangle with calcium.
    is_in(I, t) = all(x -> 0.0 <= x <= 1.0, solve_three(voxel(I), U, t))
    both = [I for I in rods[3] if is_in(I, (2, 3, 4)) && is_in(I, (2, 3, 5))]
    middle = Tuple(sum(kev[k][I] for I in both) / length(both) for k in 1:2)
    (;
        V,
        mu_kvp,
        V_mu = [to_mu.(v, mu_kvp) for v in V], # the same corners as attenuation (per cm)
        U_mu = [to_mu.(u, mu_w) for u in U],
        im,
        direct,
        three,
        rods,
        in_water,
        dot,
        U,
        mu_w,
        maps,
        kev,
        kev_dot,
        voxel,
        typical = both[argmin([hypot((voxel(I) .- middle)...) for I in both])],
        list = list_maps(kev, U, LIST, mu_w),
        calcium_first = list_maps(kev, U, ((2, 3, 5), LIST...), mu_w),
        smooth = last(list_smooth(kev, U, LIST, mu_w, 30.0, 25)),
        niu = niu_two(im[1], V, 3, 5, 1.0e4, 24),
        truth = true_maps(3),
    )
end;

# ╔═╡ 1eff81fd-92f8-4102-b8a6-88d9b826c57a
md"""
### Section 5: Animations
"""

# ╔═╡ 93c80a94-fc84-4c18-b004-907b67e9a3af
# Drawing for Section 5. The part of a polygon that lies inside a box (left, right, bottom, top).
function clip_poly(pts, l::Float64, r::Float64, b::Float64, t::Float64)
    for (k, lim, s) in ((1, l, 1.0), (1, r, -1.0), (2, b, 1.0), (2, t, -1.0))
        out = Tuple{Float64, Float64}[]
        for i in eachindex(pts)
            p, q = pts[i], pts[mod1(i + 1, length(pts))]
            dp, dq = s * (p[k] - lim), s * (q[k] - lim)
            dp >= 0.0 && push!(out, p)
            if dp * dq < 0.0
                u = dp / (dp - dq)
                push!(out, (p[1] + u * (q[1] - p[1]), p[2] + u * (q[2] - p[2])))
            end
        end
        pts = out
        isempty(pts) && break
    end
    return pts
end

# ╔═╡ 11682ef7-dc92-476a-9511-ef5b71008f5f
# The plot with the attenuation in one image on each axis (per cm). `box` is its place in pixels (left, right, bottom, top).
# Returns the functions from attenuation to pixels.
function put_plane!(
    ax::Axis,
    box,
    x_lim,
    y_lim,
    x_ticks,
    y_ticks,
    draw::Bool;
    scans = ("80 kVp", "140 kVp"),
    title::Float64 = 98.0,
)
    l, r, b, t = box
    fx(v) = l + (r - l) * (v - x_lim[1]) / (x_lim[2] - x_lim[1])
    fy(v) = b + (t - b) * (v - y_lim[1]) / (y_lim[2] - y_lim[1])
    if draw
        # all numbers of an axis have the same number of digits, and a small plot has a short title
        name(v, ticks) = v == 0 ?
            "0" :
            all(w -> isinteger(round(10.0 * w; digits = 6)), ticks) ?
                @sprintf("%.1f", v) :
                @sprintf("%.2f", v)
        what = t - b < 350.0 ? "μ at " : "Attenuation μ at "
        poly!(
            ax,
            box_pts(l, r, b, t);
            color = "#ffffff",
            strokecolor = FIG_STYLE.gray_light,
            strokewidth = 2,
        )
        for v in x_ticks
            put_text!(
                ax,
                fx(v),
                b - 22.0,
                name(v, x_ticks),
                FIG_STYLE.text,
                23;
                bold = false,
            )
        end
        for v in y_ticks
            put_text!(
                ax,
                l - 36.0,
                fy(v),
                name(v, y_ticks),
                FIG_STYLE.text,
                23;
                bold = false,
            )
        end
        put_text!(
            ax,
            0.5 * (l + r),
            b - 58.0,
            what * scans[1] * " (per cm)",
            FIG_STYLE.ray,
            25,
        )
        text!(
            ax,
            l - title,
            0.5 * (b + t);
            text = what * scans[2] * " (per cm)",
            align = (:center, :center),
            rotation = 0.5 * pi,
            fontsize = 25,
            font = :bold,
            color = FIG_STYLE.high,
        )
    end
    return (fx, fy)
end

# ╔═╡ ea011b0a-e3a7-4d2f-809b-2df47a825fd5
# A triangle of three materials, cut at the edges of the plot.
function put_triangle!(ax::Axis, box, fx, fy, V, t, col::String, alpha::Float64, width::Int)
    pts = clip_poly([(fx(V[m][1]), fy(V[m][2])) for m in t], box...)
    length(pts) > 2 &&
        poly!(ax, pts; color = (col, alpha), strokecolor = col, strokewidth = width)
    return nothing
end

# ╔═╡ f94ff676-0cdf-4bdc-ae2c-a46896265513
# Fractions as bars, one row each. Negative fractions go left from the zero line, in red. `full` is the length of 1.
function put_bars!(
    ax::Axis,
    x::Float64,
    y::Float64,
    full::Float64,
    rows;
    gap::Float64 = 46.0,
)
    for (i, (name, f, col)) in enumerate(rows)
        y0 = y - gap * (i - 1)
        put_text!(ax, x, y0, name, col, 27; left = true)
        x0 = x + 175.0
        neg = f < -0.0051
        abs(f) > 0.002 &&
            poly!(
                ax,
                box_pts(
                    min(x0, x0 + full * f),
                    max(x0, x0 + full * f),
                    y0 - 14.0,
                    y0 + 14.0,
                );
                color = neg ? FIG_STYLE.danger : col,
                strokewidth = 0,
            )
        lines!(ax, [x0, x0], [y0 - 20.0, y0 + 20.0]; color = FIG_STYLE.spine, linewidth = 2)
        put_text!(
            ax,
            x0 + full + 22.0,
            y0,
            @sprintf("%.2f", abs(f) < 0.005 ? 0.0 : f),
            neg ? FIG_STYLE.danger : FIG_STYLE.text,
            28;
            left = true,
        )
    end
    return nothing
end

# ╔═╡ b2fa6fa0-377d-43a6-a424-9d6baefebc46
# An image of the patient at a fixed place.
function put_image!(fig::Figure, l::Int, b::Int, size::Int, M, map_, range)
    n = Base.size(M, 1)
    im_ax = stage_axis(fig, l, l + size, b, b + size, (0.5, n + 0.5), (0.5, n + 0.5))
    g = Float64.(1:n)
    heatmap!(im_ax, g, g, M; colormap = map_, colorrange = range, interpolate = true)
    return im_ax
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d101
# One voxel as a glass box. The materials are drawn as layers, as if they had settled, so each height is a volume fraction.
# `f` holds the fractions of air, lipid, water, contrast, and calcium. Air is the empty part of the box.
function put_voxel!(ax::Axis, x::Float64, y::Float64, w::Float64, f)
    d = (0.26 * w, 0.17 * w)
    line = w > 60.0 ? 3 : 2
    # a voxel cannot hold less than nothing: a fraction below zero turns the outline red
    edge = any(<(-0.0051), f) ? FIG_STYLE.danger : FIG_STYLE.text
    poly!(
        ax,
        [
            (x, y),
            (x + w, y),
            (x + w, y) .+ d,
            (x + w, y + w) .+ d,
            (x, y + w) .+ d,
            (x, y + w),
        ];
        color = "#f8fafc",
        strokewidth = 0,
    )
    for (p, q) in (
            ((x, y), (x, y) .+ d),
            ((x, y) .+ d, (x + w, y) .+ d),
            ((x, y) .+ d, (x, y + w) .+ d),
        )
        lines!(ax, [p[1], q[1]], [p[2], q[2]]; color = FIG_STYLE.gray_light, linewidth = 2)
    end
    b, top = y, ""
    for m in (5, 4, 3, 2)
        h = min(w * max(f[m], 0.0), y + w - b)
        h > 0.4 || continue
        top = MIX.colors[m]
        poly!(ax, box_pts(x, x + w, b, b + h); color = top, strokewidth = 0)
        poly!(
            ax,
            [(x + w, b), (x + w, b) .+ d, (x + w, b + h) .+ d, (x + w, b + h)];
            color = blend(top, "#000000", 0.25),
            strokewidth = 0,
        )
        b += h
    end
    top == "" ||
        poly!(
            ax,
            [(x, b), (x + w, b), (x + w, b) .+ d, (x, b) .+ d];
            color = blend(top, "#ffffff", 0.4),
            strokewidth = 0,
        )
    for path in (
            [(x, y + w), (x, y + w) .+ d, (x + w, y + w) .+ d, (x + w, y) .+ d, (x + w, y)],
            [(x + w, y + w), (x + w, y + w) .+ d],
            [(x, y), (x + w, y), (x + w, y + w), (x, y + w), (x, y)],
        )
        lines!(ax, first.(path), last.(path); color = edge, linewidth = line)
    end
    return nothing
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d102
# A voxel that holds only one material.
pure(m::Int) = ntuple(k -> k == m ? 1.0 : 0.0, 5)

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d103
# The names and volume fractions of the materials in a voxel, from top to bottom.
function put_shares!(
    ax::Axis,
    x::Float64,
    y::Float64,
    rows;
    gap = 46.0,
    width = 150.0,
    fs = 28,
)
    for (i, (name, f, col)) in enumerate(rows)
        y0 = y - gap * (i - 1)
        neg = f < -0.0051
        put_text!(ax, x, y0, name, col, fs; left = true)
        put_text!(
            ax,
            x + width,
            y0,
            @sprintf("%.2f", abs(f) < 0.005 ? 0.0 : f),
            neg ? FIG_STYLE.danger : FIG_STYLE.text,
            fs;
            left = true,
        )
    end
    return nothing
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d104
# A point of the attenuation plane that belongs to a pure material: the point, a small voxel full of this material, and its name.
function put_pure!(ax::Axis, x::Float64, y::Float64, m::Int, dx::Float64, dy::Float64;
    name::String = MIX.names[m],
    place::Symbol = :right, # where the name stands: :right, :left, :above, or :below the small voxel
)
    w = 34.0
    lines!(ax, [x, x + dx], [y, y + dy]; color = FIG_STYLE.gray_dark, linewidth = 2)
    scatter!(
        ax,
        [x],
        [y];
        color = MIX.colors[m],
        strokecolor = FIG_STYLE.text,
        strokewidth = 2,
        markersize = 17,
    )
    put_voxel!(ax, x + dx - 0.5 * w, y + dy - 0.5 * w, w, pure(m))
    col = m == 1 ? FIG_STYLE.subtitle : MIX.colors[m]
    x_name, y_name = if place === :right
        x + dx + 35.0, y + dy + 2.0
    elseif place === :left
        x + dx - 29.0 - 13.5 * length(name), y + dy + 2.0
    else
        x + dx - 6.0 * length(name) + 4.0, y + dy + (place === :above ? 42.0 : -35.0)
    end
    put_text!(ax, x_name, y_name, name, col, 25; left = true)
    return nothing
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d105
# The dot of a voxel in the attenuation plane. Two lines lead to the axes, where its two attenuations can be read.
function put_dot!(
    ax::Axis,
    box,
    fx,
    fy,
    p;
    guides::Bool = true,
    ticks = ((), ()),
    size::Int = 26,
)
    x, y = fx(p[1]), fy(p[2])
    if guides
        # the two numbers of the dot stand in place of an axis number that is too close
        for v in ticks[1]
            u = fx(v)
            abs(u - x) < 62.0 &&
                poly!(
                    ax,
                    box_pts(u - 32.0, u + 32.0, box[3] - 38.0, box[3] - 7.0);
                    color = "#ffffff",
                    strokewidth = 0,
                )
        end
        for v in ticks[2]
            u = fy(v)
            abs(u - y) < 33.0 &&
                poly!(
                    ax,
                    box_pts(box[1] - 74.0, box[1] - 7.0, u - 15.0, u + 15.0);
                    color = "#ffffff",
                    strokewidth = 0,
                )
        end
        lines!(ax, [x, x], [box[3], y]; color = FIG_STYLE.ray, linewidth = 4)
        lines!(ax, [box[1], x], [y, y]; color = FIG_STYLE.high, linewidth = 4)
        for (u, v, value, col) in (
                (x, box[3] - 22.0, p[1], FIG_STYLE.ray),
                (box[1] - 40.0, y, p[2], FIG_STYLE.high),
            )
            poly!(
                ax,
                box_pts(u - 34.0, u + 34.0, v - 17.0, v + 17.0);
                color = "#ffffff",
                strokecolor = col,
                strokewidth = 3,
            )
            put_text!(ax, u, v, @sprintf("%.3f", value), col, 24)
        end
    end
    scatter!(
        ax,
        [x],
        [y];
        color = "#ffffff",
        strokecolor = FIG_STYLE.text,
        strokewidth = size < 20 ? 4 : 6,
        markersize = size,
    )
    return nothing
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d106
# A square with the gray value that a CT image shows for this CT number.
function put_gray!(ax::Axis, x::Float64, y::Float64, w::Float64, hu::Float64)
    g = string(round(Int, 255 * clamp((hu + 300.0) / 750.0, 0.0, 1.0)); base = 16, pad = 2)
    poly!(
        ax,
        box_pts(x, x + w, y, y + w);
        color = "#" * g^3,
        strokecolor = FIG_STYLE.text,
        strokewidth = 3,
    )
    return nothing
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d107
# A CT image with a small square around the voxel (or rod) that is solved. `at` is the position in voxels.
function put_found!(fig::Figure, l::Int, b::Int, size::Int, M, at)
    im_ax = put_image!(fig, l, b, size, M, GRAY, (-300.0, 450.0))
    x, y = Float64.(at)
    r = 8.0 * N_G / size
    put_mark!(
        im_ax,
        [(x - r, y - r), (x + r, y - r), (x + r, y + r), (x - r, y + r), (x - r, y - r)],
    )
    return nothing
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d108
# The center of rod q, in voxels.
rod_at(q::Int) = (
    argmin(i -> abs(voxel_cm(i) - RODS[q].x), 1:N_G),
    argmin(j -> abs(voxel_cm(j) - RODS[q].y), 1:N_G),
)

# ╔═╡ c5a1f7d8-4e0b-4b6e-9d37-8a2f6b1c3e90
# The arrow of `put_far!` from the corner `from` toward the corner `to`, which lies outside the plot. Returns the place where it leaves the plot.
function put_far_arrow!(ax::Axis, box, from, to, m::Int)
    l, r, b, t = box
    ux, uy = to[1] - from[1], to[2] - from[2]
    s = min(
        ux > 0.0 ? (r - from[1]) / ux : (l - from[1]) / ux,
        uy > 0.0 ? (t - from[2]) / uy : (b - from[2]) / uy,
    )
    x, y = from[1] + s * ux, from[2] + s * uy
    n = hypot(ux, uy)
    put_arrow!(
        ax,
        x - 66.0 * ux / n,
        y - 66.0 * uy / n,
        x - 9.0 * ux / n,
        y - 9.0 * uy / n,
        MIX.colors[m],
    )
    return (x, y)
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d109
# A corner that lies outside of the plot. Its small voxel sits where the edge from `from` leaves the plot, with an arrow
# that says "further out".
function put_far!(
    ax::Axis,
    box,
    from,
    to,
    m::Int,
    dx::Float64,
    dy::Float64;
    place::Symbol = :right,
)
    x, y = put_far_arrow!(ax, box, from, to, m)
    w = 34.0
    put_voxel!(ax, x + dx - 0.5 * w, y + dy - 0.5 * w, w, pure(m))
    name = "To " * MIX.names[m]
    col = m == 1 ? FIG_STYLE.subtitle : MIX.colors[m]
    x_name, y_name = if place === :right
        x + dx + 35.0, y + dy + 2.0
    elseif place === :left
        x + dx - 29.0 - 13.5 * length(name), y + dy + 2.0
    else
        x + dx - 6.0 * length(name) + 4.0, y + dy + (place === :above ? 42.0 : -35.0)
    end
    put_text!(ax, x_name, y_name, name, col, 25; left = true)
    return nothing
end

# ╔═╡ a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d110
# The two attenuations of a voxel as two gauges at the edges of the plane. Each gauge starts at 0, an empty voxel, and
# stacks what every material adds: `parts` holds (change at 80 kVp, change at 140 kVp, color) in the order of the arrows.
function put_gauges!(ax::Axis, box, px::Float64, parts)
    l, r, b, t = box
    g, w, w_up = 10.0,
        54.0,
        74.0 # the space next to the plane, and the widths of the lower and the left gauge
    x, y = l, b
    for (m, col) in ((1, FIG_STYLE.ray), (2, FIG_STYLE.high))
        whole = m == 1 ?
            box_pts(l, r, b - g - w, b - g) :
            box_pts(l - g - w_up, l - g, b, t)
        poly!(ax, whole; color = "#f8fafc", strokecolor = col, strokewidth = 4)
    end
    for (dx, dy, col) in parts
        for (m, d) in ((1, dx), (2, dy))
            long = px * d
            long > 1.0 || continue
            pts = m == 1 ?
                box_pts(x, x + long, b - g - w + 2.0, b - g - 2.0) :
                box_pts(l - g - w_up + 2.0, l - g - 2.0, y, y + long)
            poly!(ax, pts; color = col, strokecolor = FIG_STYLE.text, strokewidth = 2)
            long > (m == 1 ? 100.0 : 24.0) &&
                put_text!(
                    ax,
                    m == 1 ? x + 0.5 * long : l - g - 0.5 * w_up,
                    m == 1 ? b - g - 0.5 * w : y + 0.5 * long,
                    @sprintf("+%.4f", d),
                    "#ffffff",
                    m == 1 ? 24 : 18,
                )
        end
        x += px * dx
        y += px * dy
        # from the tip of the arrow to the end of its part of each gauge
        lines!(ax, [x, x], [b - g, y]; color = (col, 0.6), linewidth = 3)
        lines!(ax, [l - g, x], [y, y]; color = (col, 0.6), linewidth = 3)
    end
    return nothing
end

# ╔═╡ 5c0de7a1-0b51-4c1e-8a01-31d5a0c4e105
# The five groups of dots in Animation 5.1, in pixels: the loose outline (center, half length, half width, angle), the
# lines of the label (left end, and height of the first line), and the arrow from the label to the outline.
const DOT_GROUPS = (
    (;
        oval = (641.0, 167.0, 25.0, 25.0, 0.0),
        label = ("Pure Air",),
        at = (752.0, 152.0),
        arrow = (742.0, 153.0, 674.0, 162.0),
        color = FIG_STYLE.text,
    ),
    (;
        oval = (995.0, 555.0, 33.0, 25.0, 0.85),
        label = ("Pure Water",),
        at = (745.0, 588.0),
        arrow = (900.0, 583.0, 960.0, 566.0),
        color = FIG_STYLE.water,
    ),
    (;
        oval = (1116.0, 609.0, 25.0, 20.0, 0.0),
        label = ("Inside the Rod:", "95% Water, 5% Calcium"),
        at = (790.0, 672.0),
        arrow = (1052.0, 652.0, 1092.0, 627.0),
        color = FIG_STYLE.calcium,
    ),
    (;
        oval = (820.0, 359.0, 224.0, 29.0, 0.842),
        label = ("Edge of the Body:", "Part Air, Part Water"),
        at = (925.0, 300.0),
        arrow = (915.0, 296.0, 852.0, 328.0),
        color = FIG_STYLE.subtitle,
    ),
    (;
        oval = (1058.0, 583.0, 39.0, 17.0, 0.45),
        label = ("Edge of the Rod:", "Part Water, Part Rod"),
        at = (948.0, 452.0),
        arrow = (1063.0, 472.0, 1066.0, 561.0),
        color = FIG_STYLE.subtitle,
    ),
)

# ╔═╡ 5c0de7a1-0b51-4c1e-8a01-31d5a0c4e106
# One group of dots: a loose outline, a label beside it, and a thin arrow from the label to the outline.
function put_group!(ax::Axis, g)
    x, y, a, b, turn = g.oval
    # a long outline has blunt ends, so that the last dots are inside
    round_(q) = a > 2.0 * b ? sign(q) * abs(q)^0.6 : q
    oval = [
        (
            x + a * round_(cos(q)) * cos(turn) - b * round_(sin(q)) * sin(turn),
            y + a * round_(cos(q)) * sin(turn) + b * round_(sin(q)) * cos(turn),
        )
        for q in range(0.0, 2.0 * pi; length = 73)
    ]
    lines!(ax, first.(oval), last.(oval); color = g.color, linewidth = 4)
    x0, y0, x1, y1 = g.arrow
    n = hypot(x1 - x0, y1 - y0)
    u, v = (x1 - x0) / n, (y1 - y0) / n
    lines!(ax, [x0, x1 - 12.0 * u], [y0, y1 - 12.0 * v]; color = g.color, linewidth = 4)
    head = [
        (x1, y1),
        (x1 - 16.0 * u - 8.0 * v, y1 - 16.0 * v + 8.0 * u),
        (x1 - 16.0 * u + 8.0 * v, y1 - 16.0 * v - 8.0 * u),
    ]
    poly!(ax, head; color = g.color, strokewidth = 0)
    for (k, line) in enumerate(g.label)
        put_text!(
            ax,
            g.at[1],
            g.at[2] - 31.0 * (k - 1),
            line,
            g.color,
            k == 1 ? 27 : 24;
            left = true,
            bold = k == 1,
        )
    end
    return nothing
end

# ╔═╡ 0de6379b-e5c4-4676-92d8-4c5b0c6bcdf9
# From two CT images to dots. Step 1: a voxel moves through the patient. Its two CT numbers are converted to attenuation and
# give one dot. Step 2: the dots of all voxels. Step 3: the five groups of dots, one after the other. `v` = 1/5 to 1 draws
# one group, and `spot` = 1 to 5 draws only the square that shows where the voxels of this group lie in the two images.
function dots_scene(s, step_no::Int, v::Float64, layer::Symbol; spot::Int = 0)
    H = 850
    fig, ax = beam_figure(H, layer)
    box = (590.0, 1180.0, 110.0, 700.0)
    w = s.mu_kvp
    x_mu, y_mu = put_plane!(
        ax,
        box,
        to_mu.((-1150.0, 550.0), w[1]),
        to_mu.((-1150.0, 400.0), w[2]),
        (0, 0.1, 0.2, 0.3),
        (0, 0.1, 0.2),
        layer === :base;
        title = 80.0,
    )
    # from the CT numbers of the two images to the place of the dot
    fx(hu) = x_mu(to_mu(hu, w[1]))
    fy(hu) = y_mu(to_mu(hu, w[2]))
    im = s.im[1]
    places = ((60, 410), (60, 45))
    names = ("CT Image at 80 kVp", "CT Image at 140 kVp")
    cols = (FIG_STYLE.ray, FIG_STYLE.high)
    if layer === :base
        for k in 1:2
            put_image!(fig, places[k][1], places[k][2], 290, im[k], GRAY, (-300.0, 450.0))
            put_text!(ax, 205.0, places[k][2] + 312.0, names[k], cols[k], 27)
        end
        return fig
    end
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. One Voxel in Two Images Is One Dot",
                "2. Every Voxel Is a Dot",
                "3. The Dots Form Five Groups",
            )[step_no],
            (
                "Each CT number is converted to attenuation: μ = μ of water × (1 + HU / 1000).",
                "Voxels with the same content land in the same place. Noise spreads them a little.",
                "The square shows where the voxels of each group lie. An edge voxel is a mixture of both sides.",
            )[step_no],
            step_no,
            3,
        )
        return fig
    end
    if spot > 0
        # air, water, the rod, the edge of the body, and the edge of the rod
        x_cm = (-4.9, -2.0, RODS[1].x, -5.07, RODS[1].x - 1.5)[spot]
        y_cm = (4.9, 0.0, RODS[1].y, 0.0, RODS[1].y)[spot]
        for (l, b) in places
            x, y = l + 290.0 * (0.5 + x_cm / 12.0), b + 290.0 * (0.5 + y_cm / 12.0)
            put_mark!(ax, [box_pts(x - 9, x + 9, y - 9, y + 9)..., (x - 9, y - 9)])
        end
        return fig
    end
    j = N_G ÷ 2
    if step_no == 3
        put_group!(ax, DOT_GROUPS[round(Int, 5 * v)])
    elseif step_no == 1
        i = clamp(round(Int, 2 + (N_G - 14) * v), 1, N_G)
        trail = [(-1.0e3, -1.0e3)] # one dot where several would lie on each other
        for q in 2:i
            p = (fx(im[1][q, j]), fy(im[2][q, j]))
            all(o -> hypot((o .- p)...) > 5.0, trail) && push!(trail, p)
        end
        length(trail) > 1 &&
            scatter!(
                ax,
                first.(trail[2:end]),
                last.(trail[2:end]);
                color = FIG_STYLE.muted,
                markersize = 13,
            )
        for k in 1:2
            x = places[k][1] + 290.0 * (i - 0.5) / N_G
            y = places[k][2] + 290.0 * (j - 0.5) / N_G
            put_mark!(
                ax,
                [
                    (x - 9, y - 9),
                    (x + 9, y - 9),
                    (x + 9, y + 9),
                    (x - 9, y + 9),
                    (x - 9, y - 9),
                ],
            )
            put_text!(
                ax,
                360.0,
                places[k][2] + 165.0,
                @sprintf("%d HU", round(Int, im[k][i, j])),
                cols[k],
                28;
                left = true,
            )
            put_text!(
                ax,
                360.0,
                places[k][2] + 125.0,
                @sprintf("μ = %.3f", max(to_mu(im[k][i, j], w[k]), 0.0)),
                cols[k],
                25;
                left = true,
            )
        end
        x, y = fx(im[1][i, j]), fy(im[2][i, j])
        lines!(ax, [x, x], [box[3], y]; color = cols[1], linewidth = 3)
        lines!(ax, [box[1], x], [y, y]; color = cols[2], linewidth = 3)
        scatter!(
            ax,
            [x],
            [y];
            color = "#ffffff",
            strokecolor = FIG_STYLE.text,
            strokewidth = 6,
            markersize = 26,
        )
    else
        n = round(Int, N_G * v)
        xs, ys = Float64[], Float64[]
        for q in (n - N_G ÷ 8 + 1):n, p in 1:N_G
            # only the new voxels: the animation keeps the earlier ones
            (p + (im[1][p, q] < -950.0 ? 3 * q : q)) % (im[1][p, q] < -950.0 ? 12 : 2) ==
                0 || continue
            push!(xs, fx(im[1][p, q]))
            push!(ys, fy(im[2][p, q]))
        end
        scatter!(ax, xs, ys; color = (FIG_STYLE.gray_dark, 0.45), markersize = 9)
    end
    return fig
end

# ╔═╡ cdcbd859-f235-4d78-993d-e65c913fcaae
let
    s = SEC5
    frames = [dots_scene(s, 1, 0.0, :still)]
    ticks = Vector{Int}[]
    for i in 1:44
        push!(frames, dots_scene(s, 1, i / 44, :moving))
        push!(ticks, [1, length(frames)])
    end
    append!(ticks, fill([1, length(frames)], 14))
    push!(frames, dots_scene(s, 2, 0.0, :still))
    still = length(frames)
    for i in 1:8
        push!(frames, dots_scene(s, 2, i / 8, :moving))
        append!(ticks, fill(collect(still:length(frames)), i < 8 ? 3 : 15))
    end
    push!(frames, dots_scene(s, 3, 0.0, :still))
    shown = [length(frames); (still + 1):(still + 8)]
    for g in 1:5
        push!(frames, dots_scene(s, 3, g / 5, :moving))
        push!(shown, length(frames))
        push!(frames, dots_scene(s, 3, 0.0, :moving; spot = g))
        append!(ticks, fill([shown; length(frames)], 18))
    end
    append!(ticks, fill(shown, 45))
    LoopingFigure(dots_scene(s, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ a94362ef-dc71-4ac1-96dd-d636f9bdde84
# Two materials (Eq. 12). Each arrow is what one material adds to the two attenuations: to the right for 80 kVp, up for
# 140 kVp. Step 1: the two attenuations of the calcium rod set a mark on each gauge. Steps 2 and 3: an empty
# voxel receives water and then calcium, until both gauges reach their marks. Step 4: the maps of all voxels. Step 5: the
# same two materials cannot fill the voxel of the iodine rod.
function walk_scene(s, step_no::Int, v::Float64, layer::Symbol)
    H = 850
    fig, ax = beam_figure(H, layer)
    box = (700.0, 1185.0, 190.0, 690.0)
    px = 1230.0 # pixels for an attenuation of 1 per cm, the same on both axes
    fx(mu) = box[1] + px * mu
    fy(mu) = box[3] + px * mu
    water, way = s.mu_kvp, s.V_mu[5] # a voxel full of water, and a voxel full of calcium
    if layer === :base
        poly!(
            ax,
            box_pts(box...);
            color = "#ffffff",
            strokecolor = FIG_STYLE.gray_light,
            strokewidth = 2,
        )
        for (mu, name) in ((0.0, "0"), (0.1, "0.1"), (0.2, "0.2"), (0.3, "0.3"))
            put_text!(ax, fx(mu), 106.0, name, FIG_STYLE.text, 24; bold = false)
            put_text!(ax, 594.0, fy(mu), name, FIG_STYLE.text, 24; bold = false)
        end
        put_text!(ax, 942.0, 62.0, "Attenuation μ at 80 kVp (per cm)", FIG_STYLE.ray, 26)
        text!(
            ax,
            508.0,
            440.0;
            text = "Attenuation μ at 140 kVp (per cm)",
            align = (:center, :center),
            rotation = 0.5 * pi,
            fontsize = 26,
            font = :bold,
            color = FIG_STYLE.high,
        )
        put_pure!(ax, fx(0.0), fy(0.0), 1, 62.0, 22.0; name = "Empty")
        put_pure!(
            ax,
            fx(water[1]),
            fy(water[2]),
            3,
            -60.0,
            85.0;
            name = "Full of Water",
            place = :left,
        )
        return fig
    end
    iodine = step_no == 5
    rod, n = iodine ? (2, 2) : (1, 1)
    measured = s.dot(n, rod) # HU
    target = to_mu.(measured, water)
    f_w, f_c = solve_two(measured, s.V, 3, 5)
    cols = (FIG_STYLE.ray, FIG_STYLE.high)
    names = ("80 kVp Image", "140 kVp Image")
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. The Scan Gives Two Numbers",
                "2. Water Adds 1.3 Times as Much at 80 kVp",
                "3. Calcium Adds 2.6 Times as Much at 80 kVp",
                "4. Do It for Every Voxel",
                "5. After the Injection, the Voxel Does Not Get Full",
            )[step_no],
            (
                "Each CT number is converted to μ, a mark on its gauge. What fills the voxel up to both marks?",
                "Water raises μ in both images. The blue arrow shows both changes at once: right and up.",
                "Calcium attenuates the low energies more, so its arrow points more to the right.",
                "Two CT images go in, and two material maps come out.",
                "Water and calcium reach both marks of the iodine rod, but a part of the voxel stays empty.",
            )[step_no],
            step_no,
            5,
        )
        if step_no == 4
            for k in 1:2
                put_image!(fig, (20, 265)[k], 430, 220, s.im[1][k], GRAY, (-300.0, 450.0))
                put_text!(ax, (130.0, 375.0)[k], 675.0, names[k], cols[k], 27)
                put_map_name!(
                    ax,
                    (20, 265)[k],
                    346,
                    220,
                    ("Water", "Calcium")[k],
                    (FIG_STYLE.water, FIG_STYLE.calcium)[k],
                    "0",
                    ("1", "0.055")[k];
                    fs = 23,
                )
            end
            put_arrow!(ax, 252.0, 424.0, 252.0, 366.0, FIG_STYLE.gray_dark)
            put_text!(
                ax,
                130.0,
                76.0,
                @sprintf("Rod: %.2f (True 0.95)", f_w),
                FIG_STYLE.water,
                22,
            )
            put_text!(
                ax,
                385.0,
                76.0,
                @sprintf("Rod: %.3f (True 0.050)", f_c),
                FIG_STYLE.calcium,
                22,
            )
        else
            put_text!(ax, 30.0, 700.0, "Our Voxel", FIG_STYLE.text, 31; left = true)
            put_text!(
                ax,
                30.0,
                372.0,
                iodine ? "Measured: The Iodine Rod" : "Measured: The Calcium Rod",
                FIG_STYLE.text,
                31;
                left = true,
            )
            for k in 1:2
                l = (30, 265)[k]
                put_found!(fig, l, 110, 190, s.im[n][k], rod_at(rod))
                put_text!(ax, l + 95.0, 327.0, names[k], cols[k], 27)
                put_text!(
                    ax,
                    l + 95.0,
                    78.0,
                    @sprintf("%d HU", round(Int, measured[k])),
                    cols[k],
                    29,
                )
                put_text!(ax, l + 95.0, 42.0, @sprintf("μ = %.4f", target[k]), cols[k], 29)
            end
        end
        return fig
    end

    # How much water (a) and calcium (c) the voxel holds.
    part(t0, t1) = clamp((v - t0) / (t1 - t0), 0.0, 1.0)
    a, c = if step_no == 1
        0.0, 0.0
    elseif step_no == 2
        f_w * part(0.0, 0.9), 0.0
    elseif step_no == 3
        f_w, f_c * part(0.0, 0.9)
    elseif step_no == 4
        f_w, f_c
    else
        f_w * part(0.0, 0.4), f_c * part(0.5, 0.9)
    end
    done = step_no >= 3 && v >= 0.9
    p1 = a .* water
    p2 = p1 .+ c .* way

    # The marks: one after the other in step 1, and then the place where both meet.
    marks = step_no > 1 ? 3 : v < 0.3 ? 0 : v < 0.6 ? 1 : v < 0.9 ? 2 : 3
    x, y = fx(target[1]), fy(target[2])
    parts = [(p1..., FIG_STYLE.water)]
    c > 0.0 && push!(parts, (p2[1] - p1[1], p2[2] - p1[2], FIG_STYLE.calcium))
    put_gauges!(ax, box, px, parts)
    if step_no == 3 || step_no == 5 && v > 0.5
        x0, y0 = fx(p1[1]), fy(p1[2])
        x1 = box[2] - 4.0
        y1 = y0 + (x1 - x0) * way[2] / way[1]
        lines!(ax, [x0, x1], [y0, y1]; color = (FIG_STYLE.calcium, 0.35), linewidth = 4)
        put_text!(ax, 1080.0, y1 + 22.0, "Adding Calcium", FIG_STYLE.calcium, 25)
    end
    marks >= 1 && put_mark!(ax, [(x, box[3] - 74.0), (x, box[3] - 2.0)], "#000000")
    marks >= 2 && put_mark!(ax, [(box[1] - 94.0, y), (box[1] - 2.0, y)], "#000000")
    for (k, u, w) in ((1, x, 102.0), (2, 566.0, y))
        marks >= k || continue
        # the measured value stands in place of a number of the axis that is too close
        poly!(
            ax,
            box_pts(u - 46.0, u + 46.0, w - 23.0, w + 19.0);
            color = "#ffffff",
            strokewidth = 0,
        )
        put_text!(ax, u, w, @sprintf("%.4f", target[k]), cols[k], 26)
    end
    if marks == 3
        scatter!(
            ax,
            [x],
            [y];
            color = "#ffffff",
            strokecolor = iodine ? FIG_STYLE.iodine : FIG_STYLE.calcium,
            strokewidth = 6,
            markersize = 38,
        )
        put_text!(
            ax,
            x + (iodine ? -8.0 : 48.0),
            y - 42.0,
            "Rod",
            iodine ? FIG_STYLE.iodine : FIG_STYLE.calcium,
            27,
        )
    end
    a > 0.08 && put_arrow!(ax, fx(0.0), fy(0.0), fx(p1[1]), fy(p1[2]), FIG_STYLE.water)
    hypot(fx(p2[1]) - fx(p1[1]), fy(p2[2]) - fy(p1[2])) > 24.0 &&
        put_arrow!(ax, fx(p1[1]), fy(p1[2]), fx(p2[1]), fy(p2[2]), FIG_STYLE.calcium)
    scatter!(ax, [fx(p2[1])], [fy(p2[2])]; color = FIG_STYLE.text, markersize = 20)
    if step_no == 3 && done
        # Eq. (11), one line per gauge, with the numbers of the two arrows
        put_text!(
            ax,
            712.0,
            672.0,
            "Eq. (11): one equation for each gauge",
            FIG_STYLE.subtitle,
            20;
            left = true,
            bold = false,
        )
        put_text!(
            ax,
            866.0,
            642.0,
            L"\rightarrow\; f_{\mathrm{w}}\,\mu_{\mathrm{w},1} + f_{\mathrm{Ca}}\,\mu_{\mathrm{Ca},1} = \mu_1",
            FIG_STYLE.ray,
            28,
        )
        put_text!(
            ax,
            866.0,
            576.0,
            L"\uparrow\; f_{\mathrm{w}}\,\mu_{\mathrm{w},2} + f_{\mathrm{Ca}}\,\mu_{\mathrm{Ca},2} = \mu_2",
            FIG_STYLE.high,
            28,
        )
        for k in 1:2
            put_text!(
                ax,
                881.0,
                (611.0, 545.0)[k],
                @sprintf("%.4f + %.4f = %.4f", p1[k], p2[k] - p1[k], p2[k]),
                cols[k],
                25,
            )
        end
    end
    if step_no == 4
        m = max(round(Int, N_G * v), 1)
        for (k, l, col, top) in (
                (1, 20, FIG_STYLE.water, 1.0),
                (2, 265, FIG_STYLE.calcium, 0.055),
            )
            M = [q > N_G - m ? s.direct[1][p, q, k] : 0.0 for p in 1:N_G, q in 1:N_G]
            put_image!(fig, l, 105, 220, M, MAP_COLORS[col], (0.0, top))
        end
        return fig
    end
    put_voxel!(ax, 30.0, 430.0, 200.0, (0.0, 0.0, a, 0.0, c))
    rows = [("Water", a, FIG_STYLE.water)]
    (step_no == 3 || step_no == 5) && push!(rows, ("Calcium", c, FIG_STYLE.calcium))
    done && push!(rows, ("Sum", a + c, FIG_STYLE.text))
    step_no > 1 && put_shares!(ax, 295.0, 640.0, rows; gap = 50.0, width = 128.0, fs = 29)
    if done
        put_text!(
            ax,
            295.0,
            484.0,
            iodine ? "12% is empty." : "Voxel is full.",
            iodine ? FIG_STYLE.danger : FIG_STYLE.answer,
            28;
            left = true,
        )
        iodine &&
            put_text!(ax, 295.0, 444.0, "False calcium.", FIG_STYLE.danger, 28; left = true)
    end
    return fig
end

# ╔═╡ 24464255-3759-40a3-b192-16af61b3a82a
let
    s = SEC5
    frames = Figure[]
    ticks = Vector{Int}[]
    # step, number of frames, ticks per frame, and ticks at the end
    for (step_no, n, slow, hold) in (
            (1, 4, 14, 10),
            (2, 30, 1, 22),
            (3, 30, 1, 40),
            (4, 6, 3, 34),
            (5, 40, 1, 60),
        )
        push!(frames, walk_scene(s, step_no, 0.0, :still))
        still = length(frames)
        for i in 0:n
            push!(frames, walk_scene(s, step_no, i / n, :moving))
            append!(ticks, fill([still, length(frames)], i == 0 ? 10 : slow))
        end
        append!(ticks, fill([still, length(frames)], hold))
    end
    LoopingFigure(walk_scene(s, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ c2cf2a82-bfe7-4f56-8131-287c1d0eb832
# Three materials (Eq. 13). Step 1: three pure voxels are scanned and give the corners of a triangle. Step 2: the thin
# triangle is stretched. Step 3: swaps inside a full voxel. Step 4: fractions as areas. Steps 5 and 6: two rods.
function area_scene(s, step_no::Int, v::Float64, layer::Symbol)
    H = 850
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    box = (690.0, 1185.0, 120.0, 690.0)
    mats = (3, 4, 5)
    cols = MIX.colors
    rod = step_no == 5 ? 2 : 3
    scan = step_no == 5 ? 2 : 3 # the iodine rod is that of Animation 5.2
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Scan Three Pure Voxels: Three Corners",
                "2. Stretch the Triangle to Look Inside",
                "3. A Full Voxel Stays Inside the Triangle",
                "4. Each Volume Fraction Is a Fraction of the Area",
                "5. The Iodine Rod, Solved",
                "6. The Fatty Rod Lies Outside",
            )[step_no],
            (
                "Each corner is a voxel that is full of one material. Its μ in the two images gives its place.",
                "The true triangle is thin. Stretching it does not change any fraction of its area.",
                "Swap some water for contrast, then some for calcium. The voxel stays full, and the dot moves.",
                "Each colored part belongs to the corner opposite. A larger part means more of that material.",
                "The dot lies between water and contrast. The false calcium of Animation 5.2 is almost gone.",
                "The rod is half lipid with 4% contrast. No mixture of these three materials has its two μ.",
            )[step_no],
            step_no,
            6,
        )
        put_text!(
            ax,
            20.0,
            705.0,
            step_no < 5 ? "What Is in the Voxel" : "What the Method Finds in the Rod",
            FIG_STYLE.text,
            29;
            left = true,
        )
        if step_no >= 5
            for k in 1:2
                l = (40, 310)[k]
                put_found!(fig, l, 100, 220, s.im[scan][k], rod_at(rod))
                put_text!(
                    ax,
                    l + 110.0,
                    345.0,
                    ("80 kVp Image", "140 kVp Image")[k],
                    (FIG_STYLE.ray, FIG_STYLE.high)[k],
                    27,
                )
                put_text!(
                    ax,
                    l + 110.0,
                    72.0,
                    @sprintf("%d HU", round(Int, s.dot(scan, rod)[k])),
                    (FIG_STYLE.ray, FIG_STYLE.high)[k],
                    27,
                )
                put_text!(
                    ax,
                    l + 110.0,
                    36.0,
                    @sprintf("μ = %.4f", to_mu(s.dot(scan, rod)[k], s.mu_kvp[k])),
                    (FIG_STYLE.ray, FIG_STYLE.high)[k],
                    27,
                )
            end
        end
        return fig
    end

    # Corners: from their true places in the plane (u = 0) to an easy triangle (u = 1).
    u = step_no == 1 ? 0.0 : step_no == 2 ? clamp((v - 0.2) / 0.6, 0.0, 1.0) : 1.0
    u = u * u * (3.0 - 2.0 * u)
    fx, fy = put_plane!(
        ax,
        box,
        (0.0, 2.05),
        (0.0, 0.81),
        (0, 0.5, 1.0, 1.5, 2.0),
        (0, 0.2, 0.4, 0.6, 0.8),
        u == 0.0,
    )
    easy = ((650.0, 200.0), (1130.0, 200.0), (890.0, 630.0))
    q = [
        (
            (1.0 - u) * fx(s.V_mu[mats[m]][1]) + u * easy[m][1],
            (1.0 - u) * fy(s.V_mu[mats[m]][2]) + u * easy[m][2],
        )
        for m in 1:3
    ]
    shown = step_no == 1 ? min(floor(Int, 3.6 * v) + 1, 4) : 4
    shown == 4 &&
        poly!(ax, q; color = "#eef1f5", strokecolor = FIG_STYLE.text, strokewidth = 3)

    # The mixture in the voxel.
    stops = ((0.5, 0.3, 0.2), (0.1, 0.1, 0.8), (0.1, 0.8, 0.1), (0.5, 0.3, 0.2))
    f = if step_no == 1
        ntuple(m -> m == min(shown, 3) ? 1.0 : 0.0, 3)
    elseif step_no == 2
        (1.0, 0.0, 0.0)
    elseif step_no == 3
        f_k = 0.3 * clamp((v - 0.05) / 0.35, 0.0, 1.0)
        f_c = 0.2 * clamp((v - 0.55) / 0.35, 0.0, 1.0)
        (1.0 - f_k - f_c, f_k, f_c)
    elseif step_no == 4
        k = min(floor(Int, 3.0 * v), 2) + 1
        w = clamp(1.5 * (3.0 * v - (k - 1)), 0.0, 1.0)
        Tuple((1.0 - w) * stops[k][m] + w * stops[k + 1][m] for m in 1:3)
    else
        solve_three(s.dot(scan, rod), s.V, mats)
    end
    at(g) = (sum(g[m] * q[m][1] for m in 1:3), sum(g[m] * q[m][2] for m in 1:3))
    p = at(f)
    if step_no >= 4
        for m in 1:3
            a, b = q[mod1(m + 1, 3)], q[mod1(m + 2, 3)]
            abs(f[m]) > 0.004 &&
                poly!(
                    ax,
                    [p, a, b];
                    color = f[m] < 0.0 ?
                        FIG_STYLE.danger :
                        blend(cols[mats[m]], "#ffffff", 0.45),
                    strokecolor = FIG_STYLE.text,
                    strokewidth = 2,
                )
            f[m] > 0.17 &&
                put_text!(
                    ax,
                    (p[1] + a[1] + b[1]) / 3.0,
                    (p[2] + a[2] + b[2]) / 3.0,
                    @sprintf("%.2f", f[m]),
                    FIG_STYLE.text,
                    28,
                )
        end
    end

    # The corners, each with its pure voxel. The small voxels move with the stretch.
    from = ((-4.0, -34.0), (58.0, -30.0), (-55.0, 24.0))
    to = ((-14.0, -48.0), (-24.0, -48.0), (0.0, 48.0))
    for m in 1:min(shown, 3)
        o = (1.0 - u) .* from[m] .+ u .* to[m]
        put_pure!(
            ax,
            q[m][1],
            q[m][2],
            mats[m],
            o[1],
            o[2];
            place = m == 3 && u < 0.5 || m == 2 && u >= 0.5 ? :left : :right,
        )
    end
    if step_no == 1 && shown < 4
        put_dot!(
            ax,
            box,
            fx,
            fy,
            s.V_mu[mats[shown]];
            ticks = ((0, 0.5, 1.0, 1.5, 2.0), (0, 0.2, 0.4, 0.6, 0.8)),
        )
    elseif step_no == 3
        turn = at((1.0 - f[2], f[2], 0.0))
        f[2] > 0.05 && put_arrow!(ax, q[1]..., turn..., cols[4])
        f[3] > 0.05 && put_arrow!(ax, turn..., p..., cols[5])
        f[3] > 0.19 && put_text!(ax, 818.0, 172.0, "Swap 0.30", cols[4], 25)
        f[3] > 0.19 &&
            put_text!(
                ax,
                turn[1] + 65.0,
                0.5 * (turn[2] + p[2]) + 8.0,
                "Swap 0.20",
                cols[5],
                25;
                left = true,
            )
    end
    step_no >= 3 && put_dot!(ax, box, identity, identity, p; guides = false)

    # The voxel and its content.
    F = ntuple(k -> k in mats ? f[k - 2] : 0.0, 5)
    put_voxel!(ax, 30.0, 450.0, 190.0, F)
    if step_no != 2
        list = [(MIX.names[m], F[m], cols[m]) for m in (3, 4, 5)]
        step_no >= 3 && push!(list, ("Sum", sum(f), FIG_STYLE.text))
        put_shares!(ax, 320.0, 640.0, list)
    end
    if step_no == 1
        m = mats[min(shown, 3)]
        for k in 1:2
            col = (FIG_STYLE.ray, FIG_STYLE.high)[k]
            put_text!(
                ax,
                30.0,
                280.0 - 60.0 * (k - 1),
                ("80 kVp: ", "140 kVp: ")[k] *
                    commas(s.V[m][k]) *
                    " HU → μ = " *
                    mu_text(s.V_mu[m][k]),
                col,
                30;
                left = true,
            )
        end
        put_text!(
            ax,
            30.0,
            350.0,
            "Voxel Full of " * MIX.names[m],
            cols[m],
            30;
            left = true,
        )
        put_text!(
            ax,
            30.0,
            155.0,
            "The two μ place the corner.",
            FIG_STYLE.text,
            27;
            left = true,
        )
    elseif step_no == 2
        put_text!(ax, 30.0, 340.0, "The Shape Changes.", FIG_STYLE.text, 30; left = true)
        put_text!(
            ax,
            30.0,
            295.0,
            "The Fractions of the Area Do Not.",
            FIG_STYLE.text,
            30;
            left = true,
        )
    elseif step_no == 3
        put_text!(
            ax,
            30.0,
            340.0,
            "Volume Out = Volume In",
            FIG_STYLE.text,
            30;
            left = true,
        )
        put_text!(
            ax,
            30.0,
            280.0,
            L"f_{\mathrm{w}} + f_{\mathrm{con}} + f_{\mathrm{Ca}} = 1",
            FIG_STYLE.text,
            42;
            left = true,
        )
        put_text!(ax, 30.0, 200.0, "Contrast (con) is water with", cols[4], 27; left = true)
        put_text!(ax, 30.0, 162.0, "40 mg/mL of iodine.", cols[4], 27; left = true)
    elseif step_no == 4
        put_text!(ax, 30.0, 340.0, "Volume Fraction", FIG_STYLE.text, 30; left = true)
        put_text!(
            ax,
            30.0,
            295.0,
            "= Fraction of the Area",
            FIG_STYLE.text,
            30;
            left = true,
        )
        for (i, m) in enumerate(mats)
            y = 230.0 - 52.0 * (i - 1)
            poly!(
                ax,
                box_pts(30.0, 62.0, y - 16.0, y + 16.0);
                color = blend(cols[m], "#ffffff", 0.45),
                strokecolor = FIG_STYLE.text,
                strokewidth = 2,
            )
            put_text!(
                ax,
                76.0,
                y,
                @sprintf("Part ÷ Whole Triangle = %.2f", f[i]),
                cols[m],
                27;
                left = true,
            )
        end
    end
    step_no == 6 &&
        put_text!(ax, 320.0, 450.0, "Not possible.", FIG_STYLE.danger, 27; left = true)
    return fig
end

# ╔═╡ 8eee916d-9e6f-4666-85ea-bce100929aaf
let
    s = SEC5
    frames = Figure[]
    ticks = Vector{Int}[]
    for (step_no, n, hold) in (
            (1, 18, 20),
            (2, 24, 25),
            (3, 36, 35),
            (4, 72, 20),
            (5, 1, 55),
            (6, 1, 65),
        )
        push!(frames, area_scene(s, step_no, 0.0, :still))
        still = length(frames)
        for i in 1:n
            push!(frames, area_scene(s, step_no, i / n, :moving))
            push!(ticks, [still, length(frames)])
        end
        append!(ticks, fill([still, length(frames)], hold))
    end
    LoopingFigure(area_scene(s, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 8a1efb6d-7785-48a8-815b-e274f99f45b8
# From kVp to keV (Eq. 14). Step 1: the attenuation of the contrast drifts in a beam with many energies, and stays fixed at
# one energy. Step 2: the water map and the iodine map of Section 4. Step 3: both maps together give an image at any energy.
# Step 4: three materials, solved from the kVp images and from the keV images.
function bridge_scene(s, d, step_no::Int, v::Float64, layer::Symbol)
    H = 850
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    c_lo, c_one = FIG_STYLE.ray, FIG_STYLE.gray_dark
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Many Energies: The Corner Moves",
                "2. Solve Each Ray for Water and Contrast",
                "3. Both Maps Together Make Every Image",
                "4. Did It Help?",
            )[step_no],
            (
                "Deeper in the patient, the same contrast has a lower μ in kVp images. The triangle changes its shape.",
                "This is Section 4. Every energy is part of its model, so the drift is taken into account.",
                "Choose any energy. Multiply each map by the μ of its material at this energy, and add (Eq. 14).",
                "Three materials (Eq. 13), solved once from the kVp images and once from the keV images.",
            )[step_no],
            step_no,
            4,
        )
    end

    if step_no == 1
        # A voxel full of contrast lies deeper and deeper in water. Each pair of images gives its corner of the triangle.
        tb = scan_tables(d)
        x0, px, cm = 190.0, 22.0, 20.0
        deep(z) = x0 + px * z
        S, mu = decode_mat18(d.dect_S), mix_tables(d)
        corners(z) = map(1:5) do m
            # Attenuation of pure material m for the photons that are left behind z cm of water. The water correction of
            # the images keeps water at the same value, so only the ratio to water changes.
            map((1, 2)) do k
                q = S[k, :] .* exp.(-z .* mu[3])
                s.mu_kvp[k] * sum(q .* mu[m]) / sum(q .* mu[3])
            end
        end
        z = cm * clamp(v / 0.85, 0.0, 1.0)
        if layer === :still
            put_tube!(ax, 20.0, 130.0, 645.0, 725.0, "Tube")
            put_solid!(ax, box_pts(20.0, 130.0, 545.0, 625.0), DEPTH, FIG_STYLE.cell)
            put_text!(ax, 75.0, 585.0, "Virtual", FIG_STYLE.text, 25)
            put_text!(ax, 700.0, 688.0, "80 kVp: Many Energies", c_lo, 28; left = true)
            put_text!(ax, 700.0, 600.0, "70 keV: One Energy", c_lo, 28; left = true)
            put_text!(
                ax,
                700.0,
                564.0,
                "Energy here: 70 keV, by calculation",
                FIG_STYLE.text,
                25;
                left = true,
                bold = false,
            )
        else
            keV = decode_vec(d.E)
            S_one = Float64[abs(x - 70.0) < 0.25 for x in keV] # photons of one energy
            # the photons that are left behind the water, and their average energy
            behind = tb.S1 .* exp.(-z .* mu[3])
            put_text!(
                ax,
                700.0,
                652.0,
                @sprintf("Average energy here: %.0f keV", sum(behind .* keV) / sum(behind)),
                FIG_STYLE.text,
                25;
                left = true,
                bold = false,
            )
            water = (
                (max(z, 0.1), :water),
            ) # the water grows with the depth of the contrast
            put_beams!(
                ax,
                [
                    (q -> share_left(tb.S1, tb, water, q), deep(z), 685.0, 36.0, c_lo),
                    (q -> share_left(S_one, tb, water, q), deep(z), 585.0, 36.0, c_lo),
                ],
                water,
                130.0,
                x0,
                px,
                deep(z),
                545.0,
                725.0;
                wall = 0.0,
            )
            put_solid!(
                ax,
                box_pts(deep(z), deep(z) + 30.0, 550.0, 720.0),
                DEPTH,
                MIX.colors[4],
            )
            put_text!(
                ax,
                410.0,
                518.0,
                @sprintf("Contrast Behind %d cm of Water", round(Int, z)),
                MIX.colors[4],
                27,
            )
        end
        for (n, box, scans, title, V) in (
                (
                    1,
                    (130.0, 570.0, 105.0, 415.0),
                    ("80 kVp", "140 kVp"),
                    "kVp Images: The Corner Moves",
                    corners(z),
                ),
                (
                    2,
                    (740.0, 1180.0, 105.0, 415.0),
                    ("70 keV", "140 keV"),
                    "keV Images: The Corner Stays",
                    s.U_mu,
                ),
            )
            fx, fy = put_plane!(
                ax,
                box,
                to_mu.((-200.0, 2600.0), (s.mu_kvp, s.mu_w)[n][1]),
                to_mu.((-150.0, 1000.0), (s.mu_kvp, s.mu_w)[n][2]),
                ((0.2, 0.4, 0.6, 0.8), (0.2, 0.4, 0.6))[n],
                (0.2, 0.3),
                layer === :still;
                scans,
            )
            if layer === :still
                put_text!(ax, 0.5 * (box[1] + box[2]), 448.0, title, FIG_STYLE.text, 28)
                continue
            end
            put_triangle!(ax, box, fx, fy, V, (3, 4, 5), FIG_STYLE.gray_dark, 0.15, 3)
            P = [(fx(p[1]), fy(p[2])) for p in V]
            put_far!(ax, box, P[3], P[5], 5, -100.0, -32.0; place = :left)
            if n == 1
                old = corners(0.0)
                a, b = (fx(old[4][1]), fy(old[4][2])), P[4]
                if z > 1.0
                    # the triangle without water in front of the contrast, up to the right border
                    far = (fx(old[5][1]), fy(old[5][2]))
                    g = (box[2] - a[1]) / (far[1] - a[1])
                    # from water toward calcium, up to the right or the upper border
                    q = P[3]
                    h = min(
                        (box[2] - q[1]) / (far[1] - q[1]),
                        (box[4] - q[2]) / (far[2] - q[2]),
                    )
                    lines!(
                        ax,
                        [q[1], q[1] + h * (far[1] - q[1])],
                        [q[2], q[2] + h * (far[2] - q[2])];
                        color = FIG_STYLE.muted,
                        linewidth = 3,
                        linestyle = :dash,
                    )
                    lines!(
                        ax,
                        [P[3][1], a[1], box[2]],
                        [P[3][2], a[2], a[2] + g * (far[2] - a[2])];
                        color = FIG_STYLE.muted,
                        linewidth = 3,
                        linestyle = :dash,
                    )
                end
                scatter!(
                    ax,
                    [a[1]],
                    [a[2]];
                    color = "#ffffff",
                    strokecolor = MIX.colors[4],
                    strokewidth = 3,
                    markersize = 17,
                )
                hypot((b .- a)...) > 26.0 && put_arrow!(ax, a..., b..., MIX.colors[4])
            end
            put_pure!(
                ax,
                P[4]...,
                4,
                n == 1 ? -30.0 : 46.0,
                n == 1 ? -56.0 : -20.0;
                place = n == 1 ? :below : :right,
            )
            put_pure!(ax, P[3]..., 3, 52.0, -10.0)
            put_text!(
                ax,
                n == 1 ? min(P[4][1] - 28.0, box[2] - 102.0) : P[4][1] + 122.0,
                P[4][2] - (n == 1 ? 122.0 : 52.0),
                scans[1] * ": μ = " * @sprintf("%.3f", V[4][1]),
                c_lo,
                23,
            )
        end
        return fig
    end

    if step_no == 3
        # One equation as a row of pictures: water map × μ + contrast map × μ = image. The energy runs from 40 to 140 keV.
        # The maps stay the same, and only the two numbers and the image change.
        keV = 40.0 + 100.0 * v
        E, mu = decode_vec(d.E), mix_tables(d)
        at(m, e) = mu[m][argmin(abs.(E .- e))]
        tile, y0 = 240, 430
        plot_x(e) = 130.0 + 10.2 * (e - 40.0)
        plot_y(u) = 90.0 + 195.0 * u / 1.2
        if layer === :still
            for (l, name, col, low, high, range_, m) in (
                    (30, "Water", FIG_STYLE.water, "0.7", "1", (0.7, 1.0), 1),
                    (480, "Contrast", FIG_STYLE.iodine, "0", "0.3", (0.0, 0.3), 2),
                )
                put_map_name!(ax, l, y0 + tile + 26, tile, name, col, low, high; fs = 28)
                put_image!(fig, l, y0, tile, s.maps[m], MAP_COLORS[col], range_)
            end
            put_text!(ax, 446.0, y0 + 120.0, "+", FIG_STYLE.text, 50)
            put_text!(ax, 898.0, y0 + 120.0, "=", FIG_STYLE.text, 50)
            for x in (350.0, 800.0)
                put_text!(ax, x, y0 + 82.0, "per cm", FIG_STYLE.text, 25; bold = false)
            end
            put_text!(
                ax,
                1050.0,
                y0 - 24.0,
                "Sum = μ, Shown in HU",
                FIG_STYLE.text,
                25;
                bold = false,
            )
            put_text!(
                ax,
                30.0,
                372.0,
                "Attenuation μ (per cm)",
                FIG_STYLE.text,
                27;
                left = true,
            )
            for u in (0.0, 0.5, 1.0)
                lines!(
                    ax,
                    [130.0, 1150.0],
                    [plot_y(u), plot_y(u)];
                    color = FIG_STYLE.gray_light,
                    linewidth = 2,
                )
                put_text!(
                    ax,
                    90.0,
                    plot_y(u),
                    u == 0.0 ? "0" : string(u),
                    FIG_STYLE.text,
                    24;
                    bold = false,
                )
            end
            for e in 40:20:140
                put_text!(ax, plot_x(e), 64.0, string(e), FIG_STYLE.text, 24; bold = false)
            end
            put_text!(ax, 640.0, 28.0, "Photon Energy (keV)", FIG_STYLE.text, 27)
            for (m, col) in ((3, FIG_STYLE.water), (4, FIG_STYLE.iodine))
                es = 40.0:2.0:140.0
                lines!(
                    ax,
                    plot_x.(es),
                    [plot_y(at(m, e)) for e in es];
                    color = col,
                    linewidth = 5,
                )
            end
            put_text!(ax, 340.0, plot_y(0.8), "Contrast", FIG_STYLE.iodine, 26)
            put_text!(ax, 230.0, plot_y(0.37), "Water", FIG_STYLE.water, 26)
        else
            col = keV == KEV[1] ?
                FIG_STYLE.ray :
                keV == KEV[2] ? FIG_STYLE.high : FIG_STYLE.text
            put_text!(
                ax,
                350.0,
                y0 + 122.0,
                @sprintf("× %.3f", at(3, keV)),
                FIG_STYLE.water,
                33,
            )
            put_text!(
                ax,
                800.0,
                y0 + 122.0,
                @sprintf("× %.3f", at(4, keV)),
                FIG_STYLE.iodine,
                33,
            )
            put_text!(
                ax,
                1050.0,
                y0 + tile + 26.0,
                @sprintf("%.0f keV Image", keV),
                col,
                30,
            )
            M = 1000.0 .* (s.maps[1] .+ s.maps[2] .* (at(4, keV) / at(3, keV)) .- 1.0)
            put_image!(fig, 930, y0, tile, M, GRAY, (-300.0, 800.0))
            lines!(
                ax,
                [plot_x(keV), plot_x(keV)],
                [90.0, 300.0];
                color = col,
                linewidth = 4,
            )
            put_text!(
                ax,
                clamp(plot_x(keV), 180.0, 1100.0),
                322.0,
                @sprintf("%.0f keV", keV),
                col,
                28,
            )
            for (m, c) in ((3, FIG_STYLE.water), (4, FIG_STYLE.iodine))
                scatter!(
                    ax,
                    [plot_x(keV)],
                    [plot_y(at(m, keV))];
                    color = c,
                    strokecolor = "#ffffff",
                    strokewidth = 2,
                    markersize = 20,
                )
            end
        end
        return fig
    end

    if step_no == 2
        iodine = FIG_STYLE.iodine
        tile, y_top, y_low = 270, 400, 60
        if layer === :still
            put_map_name!(
                ax,
                30,
                y_top + tile + 28,
                tile,
                "Water",
                FIG_STYLE.water,
                "0.7",
                "1";
                fs = 28,
            )
            put_map_name!(
                ax,
                30,
                y_low + tile + 28,
                tile,
                "Contrast",
                iodine,
                "0",
                "0.3";
                fs = 28,
            )
            put_text!(
                ax,
                400.0,
                610.0,
                "Both Readings Follow the Same Ray",
                FIG_STYLE.text,
                32;
                left = true,
            )
            put_text!(
                ax,
                400.0,
                550.0,
                L"p_{i1},\; p_{i2} \;\longrightarrow\; A_{i\mathrm{w}},\; A_{i\mathrm{con}}",
                FIG_STYLE.text,
                46;
                left = true,
            )
            put_text!(
                ax,
                400.0,
                480.0,
                "Two readings of ray i give its centimeters",
                FIG_STYLE.text,
                28;
                left = true,
                bold = false,
            )
            put_text!(
                ax,
                400.0,
                443.0,
                "of water and of contrast (Section 4.1).",
                FIG_STYLE.text,
                28;
                left = true,
                bold = false,
            )
            put_text!(
                ax,
                400.0,
                290.0,
                "Then Reconstruct One Map per Material",
                FIG_STYLE.text,
                32;
                left = true,
            )
            put_text!(
                ax,
                400.0,
                230.0,
                "The calcium rod (right) appears in both maps,",
                FIG_STYLE.calcium,
                28;
                left = true,
            )
            put_text!(
                ax,
                400.0,
                193.0,
                "because only water and contrast are allowed.",
                FIG_STYLE.calcium,
                28;
                left = true,
            )
            return fig
        end
        n = max(round(Int, N_G * v), 1)
        for (m, y, range_, col) in (
                (1, y_top, (0.7, 1.0), FIG_STYLE.water),
                (2, y_low, (0.0, 0.3), iodine),
            )
            M = [p <= n ? s.maps[m][p, q] : 0.0 for p in 1:N_G, q in 1:N_G]
            put_image!(fig, 30, y, tile, M, MAP_COLORS[col], range_)
        end
        return fig
    end

    # Step 4: true value, kVp, and keV for the two rods.
    layer === :still && return fig
    three(p, V) = solve_three(p, V, (3, 4, 5))
    for (y, title, m, full, q) in (
            (610.0, "Contrast in the Iodine Rod", 2, 0.3, 2),
            (290.0, "Calcium in the Calcium Rod", 3, 0.05, 1),
        )
        col = m == 2 ? FIG_STYLE.iodine : FIG_STYLE.calcium
        put_text!(ax, 60.0, y + 70.0, title, col, 32; left = true)
        lines!(
            ax,
            [258.0, 258.0],
            [y - 143.0, y + 27.0];
            color = FIG_STYLE.spine,
            linewidth = 2,
        )
        for (i, (name, f, c)) in enumerate((
                ("True", full, FIG_STYLE.answer),
                ("kVp Images", three(s.dot(3, q), s.V)[m], FIG_STYLE.gray_light),
                ("keV Images", three(s.kev_dot(q), s.U)[m], c_one),
            ))
            y0 = y - 58.0 * (i - 1)
            put_text!(ax, 60.0, y0, name, i == 1 ? c : FIG_STYLE.text, 29; left = true)
            poly!(
                ax,
                box_pts(260.0, 260.0 + 640.0 * v * f / full, y0 - 19.0, y0 + 19.0);
                color = c,
                strokewidth = 0,
            )
            v > 0.99 &&
                put_text!(
                    ax,
                    1010.0,
                    y0,
                    m == 2 ? @sprintf("%.2f", f) : @sprintf("%.3f", f),
                    FIG_STYLE.text,
                    32,
                )
        end
    end
    if v > 0.99
        put_text!(
            ax,
            1010.0,
            50.0,
            "Calcium bars: finer scale.",
            FIG_STYLE.subtitle,
            22;
            bold = false,
        )
        put_text!(
            ax,
            60.0,
            90.0,
            "The contrast is now right. The calcium is not,",
            FIG_STYLE.text,
            28;
            left = true,
        )
        put_text!(
            ax,
            60.0,
            50.0,
            "because water and contrast maps cannot fully describe it.",
            FIG_STYLE.text,
            28;
            left = true,
        )
    end
    return fig
end

# ╔═╡ e909f166-adb0-4abd-9c24-1045e79d50fc
let
    s, d = SEC5, SEC3B_DATA
    frames = Figure[]
    ticks = Vector{Int}[]
    for (step_no, n, slow, hold) in (
            (1, 40, 1, 36),
            (2, 6, 3, 50),
            (3, 20, 3, 45),
            (4, 10, 1, 55),
        )
        push!(frames, bridge_scene(s, d, step_no, 0.0, :still))
        still = length(frames)
        for i in (step_no == 3 ? 0 : 1):n
            push!(frames, bridge_scene(s, d, step_no, i / n, :moving))
            # step 3 also waits at 70 keV
            wait_ = step_no == 3 && i == 6 ? 30 : slow
            append!(ticks, fill([still, length(frames)], wait_))
        end
        append!(ticks, fill([still, length(frames)], hold))
    end
    LoopingFigure(bridge_scene(s, d, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ abf99667-e59b-4864-b210-f41509c3e646
# Average and standard deviation of a map over some voxels.
function spread(M, voxels)
    a = sum(M[I] for I in voxels) / length(voxels)
    return (a, sqrt(sum((M[I] - a)^2 for I in voxels) / (length(voxels) - 1)))
end

# ╔═╡ 29adf432-e1bb-49e9-9fd5-61add87e0b77
let
    a, p = spread(CHEST.smooth[:, :, 4], CHEST.aorta),
        spread(CHEST.smooth[:, :, 5], CHEST.plaque)
    Markdown.parse(
        """
    After the neighbor step (lower row of step 4), the contrast fraction in the aorta is $(@sprintf("%.2f", a[1])), or $(@sprintf("%.1f", 40 * a[1])) mg/mL of iodine, compared with a true value of 0.30 or 12 mg/mL. The calcium fraction of the plaque is $(@sprintf("%.3f", p[1])), compared with 0.05. The calcium rod of the simplified patient had the same error without any blood next to it, because the keV images were made from water and contrast only (Section 5.4). The bones also appear in the brown calcium map, although the basis set contains no bone, because bone is described as a mixture of soft tissue and calcium.

    Two errors remain. The plaque has a small false contrast fraction of $(@sprintf("%.2f", spread(CHEST.smooth[:, :, 4], CHEST.plaque)[1])), for the same reason, and blur from the nearby blood can add to it. The blood has a false calcium fraction of $(@sprintf("%.3f", spread(CHEST.smooth[:, :, 5], CHEST.aorta)[1])), because blood is slightly denser than soft tissue and the basis set has no separate material for blood. This error comes from the choice of the basis set (Section 3.1) and not from the noise. The false calcium explains a part of the attenuation, so the contrast fraction in the aorta is slightly too low.

    This is still a simulation. It has no scatter and no motion, and every tissue is uniform.
    """,
    )
end

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d06
# Place of the map in column `c` of `n` and row `r`, in a grid of square maps (`tile` pixels) below the height `top`.
grid_spot(c::Int, r::Int, n::Int, tile::Int, top::Int) = (
    1190 - (n - c + 1) * (tile + 8) + 8,
    top - r * (tile + 8) + 8,
)

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d07
# The names of a grid of maps. Every row is one material, with one color bar. Every column is one method with a name in two lines.
# `rows` holds (number of the material, highest value, its color bar, rod, words below the name).
function put_grid_names!(ax::Axis, titles, rows, tile::Int, top::Int)
    n = length(titles)
    for (c, (a, b)) in enumerate(titles)
        x = grid_spot(c, 1, n, tile, top)[1] + 0.5 * tile
        put_text!(ax, x, top + 52.0, a, FIG_STYLE.text, 25)
        put_text!(ax, x, top + 21.0, b, FIG_STYLE.subtitle, 22; bold = false)
    end
    for (r, (m, _, high, _, words)) in enumerate(rows)
        x, y = grid_spot(1, r, n, tile, top)
        mid = y + 0.5 * tile + 15.0 * length(words)
        put_text!(ax, 15.0, mid + 22.0, MIX.names[m], MIX.colors[m], 29; left = true)
        for (k, line) in enumerate(words)
            put_text!(
                ax,
                15.0,
                mid + 17.0 - 30.0 * k,
                line,
                FIG_STYLE.subtitle,
                22;
                left = true,
                bold = false,
            )
        end
        put_scale!(
            ax,
            15.0,
            min(x - 22.0, 235.0),
            mid - 18.0 - 30.0 * length(words),
            MAP_COLORS[MIX.colors[m]],
            "0",
            high;
            fs = 20,
        )
    end
    return nothing
end

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d09
# "average ± standard deviation" of a map over some voxels, without the second number if the map has no noise there.
function average_text(M, voxels, digits::Int)
    show_number(v) = digits == 2 ? @sprintf("%.2f", v) : @sprintf("%.3f", v)
    a, sd = spread(M, voxels)
    return show_number(a) * (sd < 1.0e-6 ? "" : " ± " * show_number(sd))
end

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d08
# One column of the grid: the maps `F` of one method, with the average ± standard deviation in the rod of each material.
function put_grid_column!(fig::Figure, s, F, c::Int, n::Int, rows, tile::Int, top::Int, stage::Tuple{
    Int,
    Int,
};
    missing_map::Int = 0, # a material that this method does not use
    digits = (2, 2, 2, 2, 3),
)
    for (r, (m, high, _, rod, _)) in enumerate(rows)
        put_image!(
            fig,
            grid_spot(c, r, n, tile, top)...,
            tile,
            F[:, :, m],
            MAP_COLORS[MIX.colors[m]],
            (0.0, high),
        )
    end
    W, H = stage
    ax = stage_axis(fig, 0, W, 0, H, (0.0, Float64(W)), (0.0, Float64(H)))
    for (r, (m, _, _, rod, _)) in enumerate(rows)
        x, y = grid_spot(c, r, n, tile, top)
        if m == missing_map
            put_text!(
                ax,
                x + 0.5 * tile,
                y + 0.5 * tile,
                "Not Included",
                "#c8d0d9",
                24;
                bold = false,
            )
            continue
        end
        rod == 0 && continue
        put_tag!(ax, x + tile, y, average_text(F[:, :, m], s.rods[rod], digits[m]))
    end
    return nothing
end

# ╔═╡ d4755d51-3f70-4f8f-8fdc-e092c1023bbc
# Niu et al. (Eq. 16) on the first patient: the water map and the calcium map after `n` iterations.
function niu_scene(s, step_no::Int, n::Int, layer::Symbol)
    H = 790
    fig, ax = beam_figure(H, layer)
    tile, y = 580, 48
    if layer === :base
        put_map_name!(ax, 10, 654, tile, "Water", FIG_STYLE.water, "0.92", "1.03"; fs = 30)
        put_map_name!(
            ax,
            610,
            654,
            tile,
            "Calcium",
            FIG_STYLE.calcium,
            "0",
            "0.06";
            fs = 30,
        )
        return fig
    end
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Solved Alone, Every Voxel Is Noisy",
                "2. Now Every Voxel Uses Its Neighbors",
            )[step_no],
            (
                "All voxels of the water hold the same material, but noise gives each one a different value.",
                "Each iteration moves a voxel toward its neighbors, but never far from its own two μ.",
            )[step_no],
            step_no,
            2,
        )
        return fig
    end
    M = s.niu[n + 1]
    for (m, x, col, range_) in (
            (1, 10, FIG_STYLE.water, (0.92, 1.03)),
            (2, 610, FIG_STYLE.calcium, (0.0, 0.06)),
        )
        put_image!(fig, x, y, tile, M[:, :, m], MAP_COLORS[col], range_)
    end
    top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
    for (m, x, digits) in ((1, 10, 2), (2, 610, 3))
        sd = spread(M[:, :, m], s.in_water)[2]
        put_tag!(top, x + tile, y, @sprintf("Noise in the Water: %.4f", sd); fs = 27)
        put_text!(
            top,
            x + 14.0,
            y + tile - 26.0,
            n == 0 ? "Direct Solution" : @sprintf("Iteration %d", n),
            "#ffffff",
            27;
            left = true,
        )
    end
    put_text!(
        ax,
        600.0,
        22.0,
        @sprintf(
            "The average in the calcium rod (right) stays at %.2f water and %.3f calcium.",
            spread(M[:, :, 1], s.rods[1])[1],
            spread(M[:, :, 2], s.rods[1])[1],
        ),
        FIG_STYLE.text,
        25;
        bold = false,
    )
    return fig
end

# ╔═╡ b9ecca60-7f3e-4ca6-b0ae-b3749480606a
let
    s = SEC5
    frames = [niu_scene(s, 1, 0, :still), niu_scene(s, 2, 0, :still)]
    ticks = Vector{Int}[]
    push!(frames, niu_scene(s, 1, 0, :moving))
    append!(ticks, fill([1, 3], 45))
    for n in (1, 2, 3, 4, 8, 24)
        push!(frames, niu_scene(s, 2, n, :moving))
        append!(ticks, fill([2, length(frames)], n == 24 ? 50 : 9))
    end
    LoopingFigure(niu_scene(s, 1, 0, :base), frames, 10.0, ticks)
end

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d0a
# The layout of Animation 5.8.
const FINAL_GRID = (
    H = 1130,
    tile = 225,
    top = 942,
    rows = (
        (3, 1.0, "1", 0, ()),
        (2, 0.6, "0.60", 3, ("Top Rod",)),
        (4, 0.35, "0.35", 2, ("Left Rod",)),
        (5, 0.06, "0.06", 1, ("Right Rod",)),
    ),
)

# ╔═╡ 7ffe2554-6ea9-4c09-b984-756ee6668d03
# All methods on the third patient, one column each. Column 1 is the truth.
function final_scene(s, col::Int, layer::Symbol)
    fig, ax = beam_figure(FINAL_GRID.H, layer)
    if layer === :base
        put_grid_names!(
            ax,
            (
                ("True Materials", "Simplified Patient"),
                ("Three Materials", "kVp Images"),
                ("The List", "keV Images"),
                ("List + Neighbors", "keV Images"),
            ),
            FINAL_GRID.rows,
            FINAL_GRID.tile,
            FINAL_GRID.top,
        )
        for r in 1:4, c in 1:4
            put_frame!(
                ax,
                grid_spot(c, r, 4, FINAL_GRID.tile, FINAL_GRID.top)...,
                FINAL_GRID.tile,
                FINAL_GRID.tile,
            )
        end
        return fig
    end
    put_headline!(
        ax,
        Float64(FINAL_GRID.H),
        (
            "1. The True Materials",
            "2. Three Materials: The Lipid Is Missing",
            "3. The List: The Lipid Appears, With Noise",
            "4. List With Neighbors: Less Noise",
        )[col],
        (
            "Three rods in water: fatty tissue with 4% contrast (top), iodine (left), and calcium (right).",
            "Lipid was not included. Even the air around the body is called contrast.",
            "From the keV images, each voxel uses its own triplet. Noise puts some false lipid into the water.",
            "Each voxel also has to agree with its neighbors. A little false contrast stays in the calcium rod.",
        )[col],
        col,
        4,
    )
    return fig
end

# ╔═╡ be6a1031-cf3f-4190-84c5-ba5b7b2d07e0
# The maps of one method, stored once and shown with every later step.
function final_column(s, c::Int)
    fig, _ = beam_figure(FINAL_GRID.H, :still)
    put_grid_column!(
        fig,
        s,
        (s.truth, s.three, s.list, s.smooth)[c],
        c,
        4,
        FINAL_GRID.rows,
        FINAL_GRID.tile,
        FINAL_GRID.top,
        (1200, FINAL_GRID.H);
        missing_map = c == 2 ? 2 : 0,
    )
    return fig
end

# ╔═╡ 6c2feee1-9935-4b35-a384-c994a5cb2b28
let
    s = SEC5
    frames = vcat(
        [final_column(s, r) for r in 1:4],
        [final_scene(s, r, :still) for r in 1:4],
    )
    ticks = [vcat(1:r, 4 + r) for r in 1:4 for _ in 1:(r == 4 ? 70 : 40)]
    LoopingFigure(final_scene(s, 1, :base), frames, 10.0, ticks)
end

# ╔═╡ 8707f327-2166-438e-bdc1-b5076454034f
# The colors of the triplets of the list: the material that a triplet has and the others do not.
const LIST_COLORS = (FIG_STYLE.iodine, FIG_STYLE.calcium, "#64748b")

# ╔═╡ 35058539-432b-4cbb-8087-366adcc94902
# The four voxels of the tour: name, two CT numbers (HU), place in the image, and whether the CT numbers are an average.
function list_cases(s)
    edge = argmin(
        I -> abs(s.kev[1][I] + 150.0) +
            500.0 * abs(s.list[I, 2]) +
            (s.list[I, 1] > 0.02 ? 0.0 : 1.0e4),
        [I for I in CartesianIndices((N_G, N_G)) if voxel_cm(I[2]) < -3.0],
    )
    noisy = argmin(
        I -> abs(hypot(s.voxel(I)...) - 30.0) +
            (mendonca(s.voxel(I), s.U, LIST, s.mu_w)[3] ? 1.0e4 : 0.0),
        s.in_water,
    )
    return (
        ("Fatty Rod", s.kev_dot(3), rod_at(3), true),
        ("Calcium Rod", s.kev_dot(1), rod_at(1), true),
        ("Edge of the Body", s.voxel(edge), Tuple(edge), false),
        ("Noisy Water Voxel", s.voxel(noisy), Tuple(noisy), false),
    )
end

# ╔═╡ 5c0de7a1-0b51-4c1e-8a01-31d5a0c4e104
# The numbers at the axes of the enlarged plot of the list (per cm).
const ZOOM_TICKS = ((0.15, 0.2, 0.25), (0.12, 0.14, 0.16, 0.18))

# ╔═╡ 3294bd0a-be53-4132-abc6-236567b735cd
# The attenuation plane of the keV images with the triangles of the list. `z` = 0 shows all five pure materials, and `z` = 1
# shows the part around water, where the voxels of the body lie.
function put_zoom!(ax::Axis, box, z::Float64, s)
    V = s.U_mu
    # the plane shrinks by the same factor in each step of the zoom
    w = (1.0 - (690.0 / 5700.0)^z) / (1.0 - 690.0 / 5700.0)
    lim(a, b) = a .+ w .* (b .- a)
    fx, fy = put_plane!(
        ax,
        box,
        to_mu.(lim((-1250.0, 4450.0), (-270.0, 420.0)), s.mu_w[1]),
        to_mu.(lim((-1250.0, 2550.0), (-240.0, 210.0)), s.mu_w[2]),
        z == 0.0 ? (0, 0.2, 0.4, 0.6, 0.8, 1.0) : z == 1.0 ? ZOOM_TICKS[1] : (),
        z == 0.0 ? (0, 0.1, 0.2, 0.3, 0.4, 0.5) : z == 1.0 ? ZOOM_TICKS[2] : (),
        true;
        scans = ("70 keV", "140 keV"),
    )
    for r in (3, 1, 2)
        put_triangle!(ax, box, fx, fy, V, LIST[r], LIST_COLORS[r], 0.15, 2)
    end
    P = [(fx(p[1]), fy(p[2])) for p in V]
    inside(p) = box[1] <= p[1] <= box[2] && box[3] <= p[2] <= box[4]
    for (m, near, far, place) in (
            (1, (56.0, 0.0), (92.0, 30.0), :above),
            (4, (56.0, -34.0), (-80.0, -122.0), :below),
            (5, (-56.0, 14.0), (-98.0, -36.0), :left),
        )
        if inside(P[m] .+ (m == 4 ? 180.0 : 0.0, 0.0))
            put_pure!(ax, P[m]..., m, near...; place = m == 5 ? :left : :right)
        elseif z == 1.0
            put_far!(ax, box, P[3], P[m], m, far...; place)
        end
    end
    put_pure!(
        ax,
        P[2]...,
        2,
        (z == 1.0 ? (-52.0, -8.0) : (52.0, -46.0))...;
        place = z == 1.0 ? :above : :right,
    )
    put_pure!(ax, P[3]..., 3, -52.0, 60.0; place = :above)
    return (fx, fy)
end

# ╔═╡ 48e4cc3c-30ae-4ba4-aa3c-b1cddb0a65a5
# The list of triplets (Eq. 15). Step 1: all pure materials and the three triangles, then a zoom to the tissue of the body.
# Steps 2 to 5: four voxels go down the list. `k` is the triplet that is tested, 4 shows the result.
function list_scene(s, case::Int, k::Int, z::Float64, layer::Symbol)
    H = 850
    fig, ax = beam_figure(H, layer)
    box = (130.0, 650.0, 110.0, 690.0)
    row_y(r) = 640.0 - 62.0 * (r - 1)
    if layer === :base
        put_text!(ax, 700.0, 705.0, "The List", FIG_STYLE.text, 30; left = true)
        return fig
    end
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Three Triplets, Three Triangles",
                "2. Fatty Rod: Which Triangle Holds the Dot?",
                "3. Calcium Rod: Which Triangle Holds the Dot?",
                "4. Edge of the Body: Which Triangle Holds the Dot?",
                "5. Noisy Water: Which Triangle Holds the Dot?",
            )[case + 1],
            (
                "Every corner is a voxel full of one material. The body lies close to water, so we zoom in there.",
                "Start at the top of the list. The first triangle that holds the dot is used.",
                "The dot lies outside the first triangle, so go one row down.",
                "Part of this voxel is air. Air is needed only here, so its triplet comes last.",
                "Noise pushed this dot out of all three triangles. Then the nearest triangle is used.",
            )[case + 1],
            case + 1,
            5,
        )
        case > 0 || return fig
    end
    name, p, at, average = list_cases(s)[max(case, 1)]
    if layer === :still
        put_zoom!(ax, box, 1.0, s)
        put_found!(fig, 700, 325, 150, s.kev[1], at)
        put_text!(ax, 870.0, 455.0, name, FIG_STYLE.text, 27; left = true)
        put_text!(
            ax,
            870.0,
            420.0,
            average ? "Average of the Rod" : "One Voxel",
            FIG_STYLE.subtitle,
            24;
            left = true,
            bold = false,
        )
        put_text!(
            ax,
            870.0,
            380.0,
            @sprintf("70 keV: %d HU → μ = %.3f", round(Int, p[1]), to_mu(p[1], s.mu_w[1])),
            FIG_STYLE.ray,
            22;
            left = true,
        )
        put_text!(
            ax,
            870.0,
            342.0,
            @sprintf("140 keV: %d HU → μ = %.3f", round(Int, p[2]), to_mu(p[2], s.mu_w[2])),
            FIG_STYLE.high,
            22;
            left = true,
        )
        return fig
    end
    pick, F, inside = mendonca(p, s.U, LIST, s.mu_w)
    if case == 0
        put_zoom!(ax, box, z, s)
        inside = false
    end
    # the enlarged plot of `put_zoom!`, from attenuation to pixels
    fx(x) = box[1] + (box[2] - box[1]) * (1000.0 * (x / s.mu_w[1] - 1.0) + 270.0) / 690.0
    fy(y) = box[3] + (box[4] - box[3]) * (1000.0 * (y / s.mu_w[2] - 1.0) + 240.0) / 450.0
    for r in 1:3
        f = solve_three(p, s.U, LIST[r])
        hit = all(x -> 0.0 <= x <= 1.0, f)
        tested = case > 0 && k >= r && (!inside || r <= pick)
        won = case > 0 && k == 4 && r == pick
        now = k == r && tested
        poly!(
            ax,
            box_pts(695.0, 1185.0, row_y(r) - 28.0, row_y(r) + 28.0);
            color = won || now ? "#eef1f5" : "#ffffff",
            strokecolor = won || now ? FIG_STYLE.text : FIG_STYLE.gray_light,
            strokewidth = won || now ? 4 : 2,
        )
        for (i, m) in enumerate(LIST[r])
            put_voxel!(ax, 708.0 + 36.0 * (i - 1), row_y(r) - 14.0, 24.0, pure(m))
        end
        put_text!(
            ax,
            826.0,
            row_y(r),
            join((MIX.names[m] for m in LIST[r]), ", "),
            LIST_COLORS[r],
            22;
            left = true,
        )
        tested &&
            put_text!(
                ax,
                1146.0,
                row_y(r),
                hit ? "In" : won ? "Near" : "Out",
                hit || won ? FIG_STYLE.answer : FIG_STYLE.danger,
                25,
            )
        (now || won) &&
            put_triangle!(ax, box, fx, fy, s.U_mu, LIST[r], LIST_COLORS[r], 0.4, 5)
    end
    case > 0 || return fig
    let P = [(fx(q[1]), fy(q[2])) for q in s.U_mu]
        # the arrow to contrast, above the border of the triangle
        put_far_arrow!(ax, box, P[3], P[4], 4)
    end
    put_dot!(ax, box, fx, fy, to_mu.(p, s.mu_w); ticks = ZOOM_TICKS, size = 17)
    if k == 4
        put_voxel!(ax, 700.0, 80.0, 150.0, F)
        put_shares!(
            ax,
            915.0,
            228.0,
            [
                (MIX.names[m], F[m], m == 1 ? FIG_STYLE.subtitle : MIX.colors[m])
                for m in LIST[pick]
            ];
            gap = 44.0,
            fs = 27,
        )
        put_text!(ax, 700.0, 292.0, "Solved Content", FIG_STYLE.text, 27; left = true)
    end
    return fig
end

# ╔═╡ 5d055d0b-2543-4ab3-9e60-0bcfa2433cd3
let
    s = SEC5
    frames = Figure[]
    ticks = Vector{Int}[]
    for case in 0:4
        push!(frames, list_scene(s, case, 0, 1.0, :still))
        still = length(frames)
        if case == 0
            for i in 0:24
                push!(frames, list_scene(s, 0, 0, i / 24, :moving))
                append!(ticks, fill([still, length(frames)], i == 0 ? 45 : i < 24 ? 1 : 25))
            end
            continue
        end
        pick, _, inside = mendonca(list_cases(s)[case][2], s.U, LIST, s.mu_w)
        for k in vcat(0:(inside ? pick : 3), 4)
            push!(frames, list_scene(s, case, k, 1.0, :moving))
            append!(ticks, fill([still, length(frames)], k == 4 ? 45 : 14))
        end
    end
    LoopingFigure(list_scene(s, 0, 0, 1.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 8ffda6c0-7e61-4c95-a374-283a73ecf441
# Two triangles contain the same dot. Step 1: the two different contents that both give the same two attenuations. Step 2: the
# average of the whole rod for each order of the list, next to the true content.
function order_scene(s, step_no::Int, layer::Symbol)
    H = 850
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    boxes = ((125.0, 575.0, 410.0, 670.0), (735.0, 1185.0, 410.0, 670.0))
    tri = ((2, 3, 4), (2, 3, 5))
    p = s.voxel(s.typical)
    ticks = ((0.17, 0.18, 0.19, 0.2, 0.21), (0.14, 0.15, 0.16))
    spot(q) = to_mu.(q, s.mu_w)
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. One Dot, Two Triangles, Two Answers",
                "2. The Order of the List Decides",
            )[step_no],
            (
                "Both voxels below have the same μ in both images. The scan cannot tell which one is in the rod.",
                "Each dot is a voxel of the fatty rod, in the color of the triangle that was used for it.",
            )[step_no],
            step_no,
            2,
        )
        return fig
    end
    for n in 1:2
        box = boxes[n]
        fx, fy = put_plane!(
            ax,
            box,
            to_mu.((-150.0, 110.0), s.mu_w[1]),
            to_mu.((-115.0, 80.0), s.mu_w[2]),
            ticks...,
            true;
            scans = ("70 keV", "140 keV"),
        )
        third = tri[n][3]
        # step 2: the triangle of the second triplet, which takes the voxels outside the first one
        step_no == 2 &&
            put_triangle!(
                ax,
                box,
                fx,
                fy,
                s.U_mu,
                tri[3 - n],
                MIX.colors[tri[3 - n][3]],
                0.05,
                2,
            )
        put_triangle!(
            ax,
            box,
            fx,
            fy,
            s.U_mu,
            tri[n],
            MIX.colors[third],
            step_no == 1 ? 0.3 : 0.12,
            4,
        )
        P = [(fx(q[1]), fy(q[2])) for q in s.U_mu]
        put_far!(
            ax,
            box,
            P[2],
            P[third],
            third,
            n == 1 ? -84.0 : -100.0,
            n == 1 ? -50.0 : 24.0;
            place = n == 1 ? :below : :left,
        )
        if step_no == 2
            # the corner of the second triangle
            q = tri[3 - n][3]
            put_far!(
                ax,
                box,
                P[2],
                P[q],
                q,
                n == 2 ? -84.0 : -100.0,
                n == 2 ? -50.0 : 24.0;
                place = n == 2 ? :below : :left,
            )
        end
        if step_no == 1
            put_dot!(ax, box, fx, fy, spot(p); ticks, size = 13)
        else
            # every voxel has the color of the triangle that is used for it, when this triangle comes first in the list
            cloud = s.voxel.(s.rods[3])
            place(q) = (fx(spot(q)[1]), fy(spot(q)[2]))
            used = [
                tri[mendonca(q, s.U, (tri[n], tri[3 - n]), s.mu_w)[1] == 1 ? n : 3 - n][3]
                for q in cloud
            ]
            for m in (4, 5)
                dots = [
                    place(q)
                    for (q, u) in zip(cloud, used)
                    if u == m &&
                        box[1] + 6.0 < place(q)[1] < box[2] - 6.0 &&
                        box[3] + 6.0 < place(q)[2] < box[4] - 6.0
                ]
                isempty(dots) && continue
                scatter!(
                    ax,
                    first.(dots),
                    last.(dots);
                    color = (MIX.colors[m], 0.7),
                    markersize = 10,
                )
            end
        end
        put_pure!(ax, P[2]..., 2, 68.0, -14.0)
        put_pure!(ax, P[3]..., 3, -76.0, 24.0; place = :left)
        put_text!(
            ax,
            0.5 * (box[1] + box[2]),
            696.0,
            step_no == 1 ?
                "Lipid, Water, and " * MIX.names[third] :
                "$(MIX.names[third]) First, Then $(MIX.names[tri[3 - n][3]])",
            MIX.colors[third],
            28,
        )
    end
    # Three places below: the answer of each triangle, and in the middle what was measured or what is true.
    average(F) = ntuple(m -> spread(F[:, :, m], s.rods[3])[1], 5)
    one(t) = begin
        f = solve_three(p, s.U, t)
        ntuple(m -> m in t ? f[findfirst(==(m), t)] : 0.0, 5)
    end
    answers = step_no == 1 ?
        (one(tri[1]), one(tri[2])) :
        (average(s.list), average(s.calcium_first))
    truth = (0.0, RODS[3].f[2:5]...)
    for (x, title, F, col) in (
            (20.0, step_no == 1 ? "Answer 1" : "Contrast First", answers[1], MIX.colors[4]),
            (415.0, step_no == 1 ? "" : "True Content", truth, FIG_STYLE.answer),
            (812.0, step_no == 1 ? "Answer 2" : "Calcium First", answers[2], MIX.colors[5]),
        )
        title == "" && continue
        put_text!(ax, x, step_no == 1 ? 285.0 : 246.0, title, col, 29; left = true)
        put_voxel!(ax, x, step_no == 1 ? 60.0 : 28.0, 135.0, F)
        put_shares!(
            ax,
            x + 180.0,
            step_no == 1 ? 222.0 : 190.0,
            [(MIX.names[m], F[m], MIX.colors[m]) for m in 2:5 if abs(F[m]) > 0.005];
            gap = 42.0,
            width = 112.0,
            fs = 23,
        )
    end
    step_no == 2 &&
        put_text!(
            ax,
            600.0,
            294.0,
            "Boxes: Average of All Voxels in the Rod",
            FIG_STYLE.text,
            26,
        )
    step_no == 2 &&
        for x in (393.0, 790.0)
            # between the three answers
            lines!(ax, [x, x], [25.0, 268.0]; color = FIG_STYLE.gray_light, linewidth = 2)
        end
    if step_no == 1
        put_text!(ax, 570.0, 285.0, "Both Look Like This", FIG_STYLE.text, 29)
        for (k, x) in ((1, 445.0), (2, 585.0))
            col = (FIG_STYLE.ray, FIG_STYLE.high)[k]
            put_gray!(ax, x, 130.0, 110.0, p[k])
            put_text!(ax, x + 55.0, 104.0, ("70 keV", "140 keV")[k], col, 25)
            put_text!(ax, x + 55.0, 72.0, @sprintf("%d HU", round(Int, p[k])), col, 25)
            put_text!(ax, x + 55.0, 40.0, @sprintf("μ = %.3f", spot(p)[k]), col, 25)
        end
    end
    return fig
end

# ╔═╡ bbc6a23e-b9f3-4d22-8bbb-af51ce3f5d62
let
    s = SEC5
    frames = [order_scene(s, k, l) for k in 1:2 for l in (:still, :moving)]
    LoopingFigure(
        order_scene(s, 1, :base),
        frames,
        10.0,
        vcat(fill([1, 2], 50), fill([3, 4], 70)),
    )
end

# ╔═╡ ccfe8524-6343-48c5-826e-7ed483dbb8af
md"""
### Section 6: One Step
"""

# ╔═╡ 8c251f5e-c020-4a9c-aaed-decee99b0d00
# The volume fractions of an image, stored as two characters per voxel (0 to 1 in 4095 steps) for lipid, water, contrast,
# and calcium. Air is what is missing to 1.
function decode_fractions(s::String, n_x::Int, n_y::Int)
    b = codeunits(s)
    F = zeros(n_x, n_y, 5)
    for m in 2:5, j in 1:n_y, i in 1:n_x
        q = i + n_x * (j - 1 + n_y * (m - 2))
        F[i, j, m] = (64 * b64_val(b[2 * q - 1]) + b64_val(b[2 * q])) / 4095.0
    end
    for j in 1:n_y, i in 1:n_x
        F[i, j, 1] = max(1.0 - sum(F[i, j, m] for m in 2:5), 0.0)
    end
    return F
end

# ╔═╡ 802f3767-b471-414e-9155-9518edf3cc33
# The disk in one step (scripts/generate_one_step.jl): the maps after some rounds, for two starts. `list` starts at the
# ordered list on the kVp images, and `water` starts at a body of plain water. `photons` holds the predicted photons of one
# angle, for both readings, and `measured` the counted ones.
ONE_STEP = let
    o = include(joinpath(@__DIR__, "data", "one_step.jl"))
    open_run(r) = (;
        maps = [decode_fractions(s, N_G, N_G) for s in r.maps],
        r.photons,
        r.costs,
    )
    (; o.rounds, o.measured, o.checks, list = open_run(o.list), water = open_run(o.water))
end;

# ╔═╡ f7692c3e-6f53-4ca6-aa7f-6efcb3ae233a
let
    s, q = ONE_STEP, SEC5
    pm(M, m, voxels, digits) = begin
        a, sd = spread(M[:, :, m], voxels)
        digits == 3 ? @sprintf("%.3f ± %.3f", a, sd) : @sprintf("%.2f ± %.2f", a, sd)
    end
    maps = (s.list.maps[1], q.smooth, s.list.maps[end])
    row(name, m, voxels, digits, truth) = "| **$name** | " *
        join([pm(M, m, voxels, digits) for M in maps], " | ") *
        " | $truth |"
    Markdown.parse(
        """
    | | Start: List on kVp Images | Section 5: List With Neighbors on keV Images | One Step | True |
    | :--- | :---: | :---: | :---: | :---: |
    | **Input** | 80 and 140 kVp images | 70 and 140 keV images | 80 and 140 kVp counts | |
    | **Both readings on the same ray** | Not needed | Needed | Not needed | |
    $(row("Calcium in the calcium rod", 5, q.rods[1], 3, "0.050"))
    $(row("False contrast in the calcium rod", 4, q.rods[1], 3, "0"))
    $(row("Contrast in the iodine rod", 4, q.rods[2], 3, "0.300"))
    $(row("False calcium in the iodine rod", 5, q.rods[2], 3, "0"))
    $(row("Lipid in the fatty rod", 2, q.rods[3], 2, "0.50"))
    $(row("False lipid in water", 2, q.in_water, 3, "0"))

    Numbers are the average ± standard deviation over the voxels of each region. The calcium is now correct to three digits, the contrast is within $(@sprintf("%.0f", 100 * (1 - spread(s.list.maps[end][:, :, 4], q.rods[2])[1] / 0.3)))% of its true value, and the false materials nearly disappear.

    **What is still wrong.** The lipid map in the first row of Animation 6.3 has less noise than at the start, but its average is now a little too low. The main reason is the **partial volume effect** (Section 6.1): voxels at an edge contain two materials, so the predicted counts of the rays through them are slightly wrong. To test this, we repeated the calculation for a patient without partial volume, in which every voxel contains only one mixture. The lipid is then $(@sprintf("%.2f", s.checks.square_patient)), compared with a true value of 0.50.

    The effect is known from other one-step studies. [Mory et al. (2018)](https://doi.org/10.1088/1361-6560/aaeaf2) found concentrations that were too low in the voxels at the border of a region, and left these voxels out of their measurements.

    Smaller voxels reduce the partial volume effect. The maps above were therefore calculated with voxels of 0.6 mm and then averaged to the 1.7 mm voxels that are shown. With voxels of 1.7 mm in the calculation, the lipid was only $(@sprintf("%.2f", s.checks.large_voxels)). The price of smaller voxels is more unknowns, here about nine times as many, and a longer calculation. Lipid is affected the most, because the same volume of lipid changes the photon counts less than contrast or calcium.

    **The start matters.** From plain water (second column), the lipid was $(@sprintf("%.2f", spread(s.water.maps[end][:, :, 2], q.rods[3])[1])) after $(s.rounds[end]) iterations, although contrast and calcium were nearly the same as in the other run. The cost of these maps is higher, so Eq. (18) shows that they are the worse answer, but the iterations did not leave them. Long and Fessler also report that a good start is important.
    """,
    )
end

# ╔═╡ 0af2bc14-ae5b-4f42-846b-ec9ee0a9ac0d
let
    truth, s, one = true_maps(3), SEC5, ONE_STEP.list.maps[end]
    inside = [
        I
        for I in CartesianIndices((N_G, N_G))
        if hypot(voxel_cm(I[1]), voxel_cm(I[2])) < 4.8
    ]
    err(F, m) = sqrt(sum(abs2, F[I, m] - truth[I, m] for I in inside) / length(inside))
    less = [
        round(Int, 100 * (1 - err(one, m) / err(ONE_STEP.list.maps[1], m)))
        for m in 2:5
    ]
    noise(M) = spread(M[:, :, 1], s.in_water)[2]
    quiet = round(Int, 100 * (1 - noise(last(s.niu)) / noise(first(s.niu))))
    change(m) = "$(abs(less[m]))% " * (less[m] > 0 ? "lower" : "higher")
    Markdown.parse(
        """
    | Test | Our Version | Published Result |
    | :--- | :--- | :--- |
    | **Neighbors, noise of the water map (Section 5.6)** | $quiet% lower than with the direct solution | 93% and 98% lower for the two maps of a physical phantom ([Niu et al., 2014](https://doi.org/10.1118/1.4866386)) |
    | **One step, errors of the maps** | Contrast $(change(3)) and calcium $(change(4)) than with the filtered ordered list, but lipid $(change(1)) and water $(change(2)), because of errors at the edges of the rods (without the outer 3 mm of the disk) | About 60% lower than with a filtered ordered list, for four of five materials ([Long and Fessler, 2014](https://doi.org/10.1109/TMI.2014.2320284)) |

    The objects, the materials, and the noise differ, so the numbers do not have to agree. For the noise with neighbors and for the contrast and calcium with one step, our small versions change the estimates in the same direction as the published methods.
    """,
    )
end

# ╔═╡ d4e170de-ac3e-4321-ae0b-dccbe0fd0f5c
# The chest in one step (scripts/generate_one_step_chest.jl): the start and the last round.
ONE_STEP_CHEST = let
    o = include(joinpath(@__DIR__, "data", "one_step_chest.jl"))
    open_maps(s) = decode_fractions(s, size(CHEST.label)...)
    (; o.rounds, start = open_maps(o.start), maps = open_maps(o.maps))
end;

# ╔═╡ 7b80beb0-bfca-48c6-a897-fc4eb2223fed
let
    c, o = CHEST, ONE_STEP_CHEST
    at(F, m, voxels) = spread(F[:, :, m], voxels)
    a0, a1 = at(o.start, 4, c.aorta), at(o.maps, 4, c.aorta)
    p0, p1 = at(o.start, 5, c.plaque), at(o.maps, 5, c.plaque)
    lung = findall(==(3), c.label)
    f0, f1 = at(o.start, 5, c.aorta)[1], at(o.maps, 5, c.aorta)[1]
    Markdown.parse(
        """
    | | Start: List on kVp Images | One Step | True |
    | :--- | :---: | :---: | :---: |
    | **Contrast in the aorta** | $(@sprintf("%.2f ± %.2f", a0...)) | $(@sprintf("%.2f ± %.2f", a1...)) | 0.30 |
    | **Iodine in the aorta** | $(@sprintf("%.1f", 40 * a0[1])) mg/mL | $(@sprintf("%.1f", 40 * a1[1])) mg/mL | 12 mg/mL |
    | **Calcium in the plaque** | $(@sprintf("%.3f ± %.3f", p0...)) | $(@sprintf("%.3f ± %.3f", p1...)) | 0.050 |
    | **False calcium in the aorta** | $(@sprintf("%.3f", f0)) | $(@sprintf("%.3f", f1)) | 0 |

    A plaque next to contrast is a common situation in patients, and here the two stay separate: in the lower row of step 2, the blood is in the purple map and the plaque is in the brown map. One false value remains in the lungs, where the yellow lipid map of step 1 shows $(@sprintf("%.2f", at(o.maps, 2, lung)[1])) in place of 0. Lung is mostly air, and the scan can hardly tell whether its small solid part is lipid or soft tissue. 

    The XCAT patient has smaller voxels than the maps (0.50 mm and 0.70 mm), so the model of the scan is not perfect here, as in a real scan.
    """,
    )
end

# ╔═╡ 5e0f3c1a-7b52-4d8e-9f46-2a8c61d7e934
# The list with neighbors on the two kVp images of the chest (scripts/generate_chest_neighbors.jl). Only the voxels around the
# aorta are stored, and all other voxels stay 0.
CHEST_NEIGHBORS = let
    o = include(joinpath(@__DIR__, "data", "chest_neighbors.jl"))
    F = zeros(size(CHEST.label)..., 5)
    F[o.columns, o.rows, :] = decode_fractions(o.maps, length(o.columns), length(o.rows))
    F
end;

# ╔═╡ b1108f78-628c-49f9-b5be-bba7740ed83a
# Section 7 for the disk (scripts/generate_learning.jl). `ray` is the small network of Section 7.1 after some steps,
# `rounds` holds the maps of the image network after `steps` training steps, `both` the maps at the end, and `no_contrast` the
# maps of a network that was trained without contrast agent. `one_scan` belongs to Section 8.
LEARNING = let
    o = include(joinpath(@__DIR__, "data", "learning.jl"))
    open_maps(s) = decode_fractions(s, N_G, N_G)
    (;
        o.ray,
        o.ray_test,
        o.steps,
        o.patients,
        o.examples,
        o.batch,
        o.numbers,
        o.numbers_self,
        rounds = map(open_maps, o.rounds),
        samples = map(open_maps, o.samples),
        both = open_maps(o.both),
        no_contrast = open_maps(o.no_contrast),
        one_scan = map(open_maps, o.one_scan),
        odd = open_maps(o.odd),
        even = open_maps(o.even),
        learned = open_maps(o.learned),
        step = open_maps(o.step),
    )
end;

# ╔═╡ 68da2352-e940-42a9-a472-74b10214cd55
let
    o = LEARNING.ray_test
    row(name, n, v) = "| **$name** | $n | " *
        join([@sprintf("%.4f", x) for x in v], " | ") *
        " |"
    Markdown.parse(
        """
    | Method | Training Combinations | Water, Within Range (cm) | Calcium, Within Range (cm) | Water, Outside Range (cm) | Calcium, Outside Range (cm) |
    | :--- | :---: | :---: | :---: | :---: | :---: |
    $(row("Calibration formula", o.n_few, o.formula))
    $(row("Network, same data", o.n_few, o.few))
    $(row("Network, more simulated data", commas(Float64(o.n_many)), o.many))

    The numbers are root-mean-square errors over 400 test rays. The range of the training data is 0 to 12 cm of water and 0 to 0.4 cm of calcium. The rays outside this range have 0.4 to 0.8 cm of calcium.

    **The calibration formula had the smaller errors in this test, but the test favors the formula.** The simulated detector is ideal, the readings have no noise, and there are only two materials. The relation between the readings and the materials is then a smooth function, and six coefficients per material describe it well. The network has many more parameters, so it needs more training data. The result does not show which method is better in a real scanner.

    **A real scanner is more complex, and a network can then have advantages:**

    - **Detector response.** Pulse pileup and the differences between detector cells are difficult to describe accurately with a formula that has few coefficients. A network can learn these effects from calibration measurements, without an explicit model of the spectrum or the detector.
    - **Limited calibration measurements.** Each further material needs more combinations of plates. A network can first be trained with simulated combinations and then adapted to the real detector.
    - **Neighboring cells.** Zimmerman et al. propose a network that also uses the counts of the neighboring cells, to compensate for photons whose charge is shared between two cells.
    - **Computing time.** A trained network needs few arithmetic operations, whereas a maximum likelihood solution (Section 4) is iterative.

    **The measured results of Zimmerman et al. were mixed.** They compared the network with a calibration method that uses look-up tables ([Alvarez, 2011](https://doi.org/10.1118/1.3570658)). The look-up tables were more accurate for the gadolinium rods. The network had fewer image artifacts and was more accurate for the acrylic and aluminum parts of a Teflon rod. In a rat leg, the network separated bone from gadolinium, and the look-up tables did not. The authors explain this by a better generalization of the network when the calibration measurements are limited. Transfer learning reduced the ring artifacts in the rat leg but did not improve the values in the rods.

    Which method is more accurate therefore depends on the detector, the materials, and the available calibration measurements.
    """,
    )
end

# ╔═╡ 8cd87233-2f5b-40c8-851f-6e8feef24350
let
    o, one, q = LEARNING, ONE_STEP, SEC5
    pm(M, m, voxels, digits) = begin
        a, sd = spread(M[:, :, m], voxels)
        digits == 3 ? @sprintf("%.3f ± %.3f", a, sd) : @sprintf("%.2f ± %.2f", a, sd)
    end
    maps = (one.list.maps[1], one.list.maps[end], o.both)
    row(name, m, voxels, digits, truth) = "| **$name** | " *
        join([pm(M, m, voxels, digits) for M in maps], " | ") *
        " | $truth |"
    Markdown.parse(
        """
    | | Start: List on kVp Images | Section 6: One Step | Section 7: Network | True |
    | :--- | :---: | :---: | :---: | :---: |
    $(row("Calcium in the calcium rod", 5, q.rods[1], 3, "0.050"))
    $(row("Contrast in the iodine rod", 4, q.rods[2], 3, "0.300"))
    $(row("False calcium in the iodine rod", 5, q.rods[2], 3, "0"))
    $(row("Lipid in the fatty rod", 2, q.rods[3], 2, "0.50"))
    $(row("False lipid in water", 2, q.in_water, 3, "0"))

    The first column is the filtered list of Section 6.4, the start of the one-step method. The lipid fraction of the network is 0.05 too high. The input of the network is the same two kVp images as in the first column. In this test, it reduced the error from beam hardening, because the training scans contained the same error, and it reduced the noise, because it also uses the neighboring voxels.

    **This comparison favors the network.** Its training patients had the same size and shape, the same materials, the same scanner, and the same noise as the simplified patient. The 5 by 5 voxels that the network receives are only 8 mm wide, so they contain no information about the size of the body, although beam hardening depends on this size. The correction of this network can therefore be expected to hold mainly for patients of similar size. Training patients of different sizes and a larger input region could extend it. The next section removes one of these similarities.
    """,
    )
end

# ╔═╡ 7fc2f316-9e84-46ba-9fca-1eb564c42d55
# Section 7 for the chest (scripts/generate_learning_chest.jl): three of the drawings used for training, and the maps of the
# chest. `corners` holds the CT numbers of the five materials at 80 kVp (first column) and 140 kVp.
LEARNING_CHEST = let
    o = include(joinpath(@__DIR__, "data", "learning_chest.jl"))
    (;
        o.numbers,
        o.drawings,
        o.examples,
        o.corners,
        samples = map(s -> decode_fractions(s, o.side, o.side), o.samples),
        maps = decode_fractions(o.maps, size(CHEST.label)...),
    )
end;

# ╔═╡ 766eab05-86c2-4c0f-975b-62c4161f5bc3
let
    c, one, o = CHEST, ONE_STEP_CHEST, LEARNING_CHEST
    lung = findall(==(3), c.label)
    at(F, m, v, two) = begin
        a, sd = spread(F[:, :, m], v)
        two ? @sprintf("%.2f ± %.2f", a, sd) : @sprintf("%.3f ± %.3f", a, sd)
    end
    row(name, m, v, two, truth) = "| **$name** | " *
        join([at(F, m, v, two) for F in (one.start, one.maps, o.maps)], " | ") *
        " | $truth |"
    Markdown.parse(
        """
    | | Start: List on kVp Images | Section 6: One Step | Section 7: Network | True |
    | :--- | :---: | :---: | :---: | :---: |
    $(row("Contrast in the aorta", 4, c.aorta, true, "0.30"))
    $(row("Calcium in the plaque", 5, c.plaque, false, "0.050"))
    $(row("False calcium in the aorta", 5, c.aorta, false, "0"))
    $(row("False lipid in the lungs", 2, lung, true, "0"))

    The first column is the filtered list of Section 6.5, the start of the one-step method. The network was trained with $(commas(Float64(o.examples))) patches from $(o.drawings) synthetic images, and it separates the plaque from the blood in a chest. The lungs contain almost no false lipid, in contrast to the one-step result, because every lung in the synthetic images was a mixture of air and soft tissue. The training data are a constraint, like the list of Section 5, and this constraint is correct here.

    The contrast is too low, about $(@sprintf("%.0f", 100 * (1 - spread(o.maps[:, :, 4], c.aorta)[1] / 0.3)))% below the true value. The synthetic images were calculated with Eq. (11), which has one attenuation value per material and image and no beam hardening. The network could therefore not learn to correct this error. Training data that include beam hardening can teach this correction, as in Section 7.3. **The accuracy of a network depends on the accuracy of its training data.**
    """,
    )
end

# ╔═╡ 375d7b50-706c-446d-a8d6-f52a8f8f5bf9
# The walk of Section 6.3 for one ray and one unknown: 10 cm of water, `c` cm of calcium, and 107,826 counted photons at
# 80 kVp. `cost` is one bracket of Eq. (18), `slope` its derivative, and `bend` the largest second derivative for c >= 0.
function bowl_walk(d; n_step::Int = 6)
    s = scan_tables(d)
    photons(c) = 1.5e6 * survive(s.S1, s.mw, s.mc, 10.0, c)
    counted = photons(0.15)
    cost(c) = photons(c) - counted * log(photons(c))
    slope(c) = (cost(c + 1.0e-4) - cost(c - 1.0e-4)) / 2.0e-4
    bend = maximum((slope(c + 1.0e-3) - slope(c)) / 1.0e-3 for c in 0.0:0.01:0.4)
    guess = [0.0]
    for _ in 1:n_step
        push!(guess, guess[end] - slope(guess[end]) / bend)
    end
    return (; photons, counted, cost, slope, bend, guess)
end

# ╔═╡ 6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d05
# The colors of the materials (numbers of `MIX`) in a picture of the whole patient. They are brighter than in `MIX`, because the background is black.
const MIX_COLORS = ("#000000", "#ffc81f", "#1c3f86", "#c07cff", "#e58a55")

# ╔═╡ 6791469b-2f43-400f-8f2c-190376ae79c0
# One color per voxel for a picture of the whole patient: 8 shades of each material, from black outside to the color of the strongest rod material.
const MIX_SHADES = vcat(
    [blend("#000000", MIX_COLORS[3], k / 7) for k in 0:7],
    [blend("#000000", MIX_COLORS[m], 0.3 + 0.1 * k) for m in (2, 4, 5) for k in 0:7],
)

# ╔═╡ e2109a5a-8d30-487e-8951-78aa9aa95649
# The shade number of every voxel. Full color: 60% lipid, 35% contrast, or 6% calcium.
function mix_picture(F)
    return [
        begin
            t, m = findmax((F[i, j, 2] / 0.6, F[i, j, 4] / 0.35, F[i, j, 5] / 0.06))
            t < 0.1 ?
                1.0 + round(7.0 * (1.0 - F[i, j, 1])) :
                8.0 * m + 1.0 + round(7.0 * min(t, 1.0))
        end
        for i in axes(F, 1), j in axes(F, 2)
    ]
end

# ╔═╡ 8d3f6b1e-27c4-4e59-b8a0-61f0c9d2e735
# The key to `mix_picture`: every swatch runs from a little of the material to its full color, which is named beside it.
function put_map_key!(
    ax::Axis,
    x::Float64,
    y::Float64;
    line::String = "Strongest material, full color at:",
    water::String = "Water",
    lung::Bool = false,
)
    if line != ""
        put_text!(ax, x, y, line, FIG_STYLE.text, 23; left = true, bold = false)
        x += 372.0
    end
    for (m, short) in (
            (3, water),
            (2, "Lipid"),
            (4, "Contrast"),
            (5, "Calcium"),
            (1, "Lung"),
        )
        m == 1 && !lung && continue
        name = short *
            (
                line == "" ?
                    ("", " 0–0.60", "", " 0–0.35", " 0–0.06") :
                    ("", " 0.60", "", " 0.35", " 0.06")
            )[m]
        w = line == "" ? 36.0 : 45.0
        for k in 1:5
            poly!(
                ax,
                box_pts(x + w * (k - 1) / 5, x + w, y - 13.0, y + 13.0);
                color = blend("#000000", MIX_COLORS[m], m == 3 ? 1.0 : 0.2 + 0.16 * k),
                strokewidth = 0,
            )
        end
        lines!(
            ax,
            [x, x + w, x + w, x, x],
            [y - 13.0, y - 13.0, y + 13.0, y + 13.0, y - 13.0];
            color = FIG_STYLE.spine,
            linewidth = 2,
        )
        put_text!(
            ax,
            x + w + 9.0,
            y,
            name,
            m == 1 ? FIG_STYLE.text : MIX.colors[m],
            line == "" ? 21 : 23;
            left = true,
        )
        x += w + 24.0 + (line == "" ? 10.5 : 12.4) * length(name)
    end
    return nothing
end

# ╔═╡ a81cc597-48dc-4e23-85f1-51bd4aaebe03
# The loop of Section 6, for one angle of the 80 kVp scan. The tube is on the left, and every row of the two plots belongs to
# the detector cell at the same height. Step 1: the guess. Step 2: the photons that it predicts. Step 3: the counted photons.
# Step 4: the mismatch goes back along the rays. Step 5: more rounds, where `r` is the position in `s.rounds`.
function loop_scene(s, step_no::Int, r::Int, u::Float64, layer::Symbol)
    H = 765
    fig, ax = beam_figure(H, layer)
    tube, y0, wall = (60.0, 355.0), 355.0, 564.0
    cells = [
        c
        for c in 1:(FAN.n_c)
        if abs(FAN.half * (2.0 * (c - 0.5) / FAN.n_c - 1.0)) < 0.43
    ]
    y_of(c) = y0 + (wall - tube[1]) * tan(FAN.half * (2.0 * (c - 0.5) / FAN.n_c - 1.0))
    fx(v) = 640.0 + 240.0 * v / 400000.0
    fm(v) = 940.0 + 230.0 * (v + 60.0) / 80.0
    b, t = 118.0, 592.0
    if layer === :base
        put_detector!(ax, wall, wall + 20.0, b, t)
        put_text!(ax, 385.0, 625.0, "Estimate of the Patient", FIG_STYLE.text, 28)
        # The true patient, in the same colors as the estimate. It stays in view, so every update can be compared with it.
        put_text!(ax, 101.0, 625.0, "True Patient", FIG_STYLE.text, 28)
        put_image!(fig, 13, 430, 176, mix_picture(true_maps(3)), MIX_SHADES, (1.0, 32.0))
        names = stage_axis(fig, 13, 189, 430, 606, (-6.0, 6.0), (-6.0, 6.0))
        for (x, y, name) in (
                (-2.95, 3.3, "Fatty"),
                (-2.6, -2.1, "Iodine"),
                (2.6, -2.1, "Calcium"),
            )
            put_text!(names, x, y, name, "#ffffff", 17)
        end
        put_text!(ax, 760.0, 625.0, "Photons per Cell, 80 kVp", FIG_STYLE.text, 22)
        put_text!(ax, wall - 26.0, b - 22.0, "Detector", FIG_STYLE.text, 23)
        put_text!(
            ax,
            1170.0 - 410.0,
            40.0,
            "The 140 kVp scan is used in the same way.",
            FIG_STYLE.subtitle,
            21;
            left = true,
            bold = false,
        )
        put_text!(ax, 1055.0, 625.0, "Mismatch", FIG_STYLE.text, 28)
        put_text!(
            ax,
            1055.0,
            69.0,
            "Counted Minus Predicted",
            FIG_STYLE.subtitle,
            20;
            bold = false,
        )
        put_text!(
            ax,
            760.0,
            t - 18.0,
            "Air: More Than 400,000",
            FIG_STYLE.subtitle,
            19;
            bold = false,
        )
        for (l, q) in ((640.0, 880.0), (940.0, 1170.0))
            lines!(
                ax,
                [l, l, q, q, l],
                [b, t, t, b, b];
                color = FIG_STYLE.spine,
                linewidth = 2,
            )
        end
        for v in (0.0, 200000.0, 400000.0)
            put_text!(
                ax,
                fx(v),
                b - 22.0,
                v == 0.0 ? "0" : commas(v),
                FIG_STYLE.text,
                22;
                bold = false,
            )
        end
        for v in (-50.0, -25.0, 0.0)
            put_text!(
                ax,
                fm(v),
                b - 22.0,
                @sprintf("%.0f%%", v),
                FIG_STYLE.text,
                22;
                bold = false,
            )
        end
        lines!(ax, [fm(0.0), fm(0.0)], [b, t]; color = FIG_STYLE.muted, linewidth = 2)
        put_map_key!(ax, 20.0, 40.0; line = "")
        return fig
    end
    run = s.water
    predicted = run.photons[r][1]
    miss = [100.0 * (s.measured[1][c] - predicted[c]) / predicted[c] for c in cells]
    if layer === :still
        put_image!(fig, 229, 199, 312, mix_picture(run.maps[r]), MIX_SHADES, (1.0, 32.0))
        put_solid!(
            ax,
            box_pts(tube[1] - 54.0, tube[1] + 6.0, tube[2] - 37.0, tube[2] + 19.0),
            DEPTH,
            FIG_STYLE.tube,
        )
        put_text!(ax, tube[1] - 10.0, tube[2] - 58.0, "Tube", FIG_STYLE.tube, 25)
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Start With an Estimate",
                "2. Predict the Photons",
                "3. Compare With the Scan",
                "4. Update Along the Same Rays",
                "5. Repeat",
            )[step_no],
            (
                "Every voxel gets volume fractions. This initial estimate knows nothing: the body is plain water.",
                "Each ray adds up the centimeters of its voxels. Equation (3) turns them into photons.",
                @sprintf(
                    "Behind the rods, up to %.0f%% fewer photons were counted than predicted.",
                    -minimum(miss),
                ),
                "Fewer photons than predicted: the voxels on each red ray must attenuate more. All angles add up.",
                s.rounds[r] == 1 ?
                    @sprintf(
                        "After iteration 1, the rods appear. The largest mismatch is %.1f%%.",
                        maximum(abs.(miss)),
                    ) :
                    @sprintf(
                        "After iteration %d, the largest mismatch is %.1f%%.",
                        s.rounds[r],
                        maximum(abs.(miss)),
                    ),
            )[step_no],
            step_no,
            5,
        )
        return fig
    end
    # Rays through every fourth cell.
    if step_no in (2, 4)
        for (q, c) in enumerate(cells)
            q % 4 == 3 || continue
            x1, y1 = wall, y_of(c)
            share = step_no == 2 ? u : 1.0 - u
            x, y = tube[1] + 20.0 + share * (x1 - tube[1] - 20.0),
                tube[2] + share * (y1 - tube[2])
            weak = clamp(-miss[q] / 50.0, 0.0, 1.0)
            xs, ys = step_no == 2 ? ([tube[1] + 20.0, x], [tube[2], y]) : ([x1, x], [y1, y])
            lines!(
                ax,
                xs,
                ys;
                color = step_no == 2 ?
                    (FIG_STYLE.gray_dark, 0.6) :
                    (FIG_STYLE.danger, 0.12 + 0.75 * weak),
                linewidth = step_no == 2 ? 3 : 2 + 4 * weak,
            )
        end
    end
    ys = [y_of(c) for c in cells]
    if step_no > 2 || (step_no == 2 && u >= 1.0)
        seen = [q for q in eachindex(cells) if predicted[cells[q]] <= 400000]
        lines!(
            ax,
            [fx(predicted[cells[q]]) for q in seen],
            ys[seen];
            color = FIG_STYLE.text,
            linewidth = 5,
        )
        put_text!(ax, 800.0, 375.0, "Predicted", FIG_STYLE.text, 25)
    end
    if step_no > 2
        seen = [q for q in eachindex(cells) if s.measured[1][cells[q]] <= 400000]
        scatter!(
            ax,
            [fx(s.measured[1][cells[q]]) for q in seen],
            ys[seen];
            color = FIG_STYLE.ray,
            markersize = 9,
        )
        put_text!(ax, 800.0, 335.0, "Counted", FIG_STYLE.ray, 25)
        grow = step_no == 3 ? u : 1.0
        for q in eachindex(cells)
            lines!(
                ax,
                [fm(0.0), fm(clamp(grow * miss[q], -60.0, 20.0))],
                [ys[q], ys[q]];
                color = FIG_STYLE.danger,
                linewidth = 3,
            )
        end
    end
    return fig
end

# ╔═╡ 6567f8b1-5e5b-4d5f-8b10-2c6b0e3623ed
let
    s = ONE_STEP
    frames = Figure[]
    ticks = Vector{Int}[]
    for (step_no, n, hold) in ((1, 1, 30), (2, 20, 25), (3, 10, 40), (4, 20, 15))
        push!(frames, loop_scene(s, step_no, 1, 0.0, :still))
        still = length(frames)
        for i in 1:n
            push!(frames, loop_scene(s, step_no, 1, i / n, :moving))
            push!(ticks, [still, length(frames)])
        end
        append!(ticks, fill([still, length(frames)], hold))
    end
    for r in 2:length(s.rounds)
        push!(frames, loop_scene(s, 5, r, 1.0, :still), loop_scene(s, 5, r, 1.0, :moving))
        n = length(frames)
        append!(ticks, fill([n - 1, n], r == 2 ? 40 : r == length(s.rounds) ? 50 : 14))
    end
    LoopingFigure(loop_scene(s, 1, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ f30ff59d-51e3-401d-8c09-3ab5fb217b12
# Downhill with bowls (Eqs. 19 and 20), for one ray and one unknown. Step 1: the cost of every amount of calcium. Step 2: the
# slope and the bowl at the first guess. Step 3: go to the lowest point of the bowl. Step 4: again. `k` is the number of the
# guess, and `u` in [0, 1] is the part of the way to the next one.
function bowl_scene(w, step_no::Int, k::Int, u::Float64, layer::Symbol)
    H = 760
    fig, ax = beam_figure(H, layer)
    l, r, b, t = 110.0, 700.0, 110.0, 620.0
    low = w.cost(0.15)
    fx(v) = l + (r - l) * v / 0.4
    fy(v) = b + (t - b) * (v - low + 400.0) / 9400.0
    if layer === :base
        lines!(ax, [l, l, r, r, l], [b, t, t, b, b]; color = FIG_STYLE.spine, linewidth = 2)
        for v in 0.0:0.1:0.4
            put_text!(
                ax,
                fx(v),
                b - 24.0,
                @sprintf("%.1f", v),
                FIG_STYLE.text,
                24;
                bold = false,
            )
        end
        put_text!(
            ax,
            0.5 * (l + r),
            40.0,
            "Estimate of the Calcium (cm)",
            FIG_STYLE.calcium,
            28,
        )
        text!(
            ax,
            60.0,
            0.5 * (b + t);
            text = "Cost (Eq. 18), Lower Is Better",
            align = (:center, :center),
            rotation = 0.5 * pi,
            fontsize = 28,
            font = :bold,
            color = FIG_STYLE.text,
        )
        x = collect(0.0:0.005:0.4)
        lines!(ax, fx.([0.15, 0.15]), [b, t]; color = FIG_STYLE.answer, linewidth = 5)
        put_text!(ax, fx(0.15), t + 20.0, "True", FIG_STYLE.answer, 26)
        lines!(ax, fx.(x), fy.(w.cost.(x)); color = FIG_STYLE.text, linewidth = 6)
        put_text!(ax, 965.0, 600.0, "Photons of This Ray", FIG_STYLE.text, 30)
        put_text!(
            ax,
            760.0,
            380.0,
            "Counted: " * commas(w.counted),
            FIG_STYLE.ray,
            28;
            left = true,
        )
        poly!(
            ax,
            box_pts(760.0, 760.0 + 400.0 * w.counted / 150000.0, 310.0, 355.0);
            color = FIG_STYLE.ray,
            strokewidth = 0,
        )
        return fig
    end
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Every Estimate Has a Cost",
                "2. Lay a Parabola on the Curve",
                "3. Go to the Minimum of the Parabola",
                "4. A New Parabola in Every Iteration",
            )[step_no],
            (
                "The water is known here (10 cm). The cost is lowest where predicted and counted agree.",
                "The parabola has the slope of the curve at the estimate and lies above the curve from 0 on.",
                "The step goes downhill: slope divided by curvature (Eq. 20). The curve is lower there, too.",
                "Every iteration brings the estimate closer to 0.15 cm, the true amount of calcium.",
            )[step_no],
            step_no,
            4,
        )
        return fig
    end
    a = w.guess[k]
    now = a + u * (w.guess[k + 1] - a)
    bowl(v) = w.cost(a) + w.slope(a) * (v - a) + 0.5 * w.bend * (v - a)^2
    if step_no > 1
        x = [v for v in 0.0:0.004:0.4 if fy(bowl(v)) <= t]
        lines!(
            ax,
            fx.(x),
            fy.(bowl.(x));
            color = FIG_STYLE.gray_dark,
            linewidth = 5,
            linestyle = :dash,
        )
        y_name = 0.5 * (b + t) + 150.0 # the name stands inside the dashed curve
        put_text!(
            ax,
            fx(maximum(v for v in x if fy(bowl(v)) <= y_name)) - 78.0,
            y_name,
            "Parabola",
            FIG_STYLE.gray_dark,
            28,
        )
    end
    if step_no == 3 && u >= 0.99
        # from the bottom of the bowl down to the curve
        lines!(
            ax,
            [fx(now), fx(now)],
            [fy(bowl(now)), fy(w.cost(now))];
            color = FIG_STYLE.gray_dark,
            linewidth = 4,
        )
        scatter!(ax, [fx(now)], [fy(w.cost(now))]; color = FIG_STYLE.text, markersize = 20)
    end
    scatter!(
        ax,
        [fx(now)],
        [fy(step_no > 1 ? bowl(now) : w.cost(now))];
        color = "#ffffff",
        strokecolor = FIG_STYLE.text,
        strokewidth = 6,
        markersize = 26,
    )
    photons = w.photons(now)
    put_text!(
        ax,
        760.0,
        530.0,
        "Predicted: " * commas(photons),
        FIG_STYLE.text,
        28;
        left = true,
    )
    poly!(
        ax,
        box_pts(760.0, 760.0 + 400.0 * photons / 150000.0, 460.0, 505.0);
        color = FIG_STYLE.gray_dark,
        strokewidth = 0,
    )
    put_text!(
        ax,
        760.0,
        220.0,
        @sprintf("Estimate: %.3f cm of Calcium", now),
        FIG_STYLE.calcium,
        28;
        left = true,
    )
    put_text!(
        ax,
        760.0,
        165.0,
        @sprintf("Mismatch: %.1f%%", 100.0 * (w.counted - photons) / photons),
        FIG_STYLE.danger,
        30;
        left = true,
    )
    return fig
end

# ╔═╡ ddcafaba-eed2-420d-bbb2-095339068e2d
let
    w = bowl_walk(SEC3B_DATA)
    frames = Figure[]
    ticks = Vector{Int}[]
    # step, guess, number of frames of the move, ticks to wait
    for (step_no, k, n, hold) in (
            (1, 1, 0, 45),
            (2, 1, 0, 50),
            (3, 1, 12, 35),
            (4, 2, 8, 12),
            (4, 3, 8, 12),
            (4, 4, 8, 12),
            (4, 5, 8, 45),
        )
        push!(frames, bowl_scene(w, step_no, k, 0.0, :still))
        still = length(frames)
        for i in 0:n
            push!(frames, bowl_scene(w, step_no, k, i / max(n, 1), :moving))
            append!(ticks, fill([still, length(frames)], i == 0 && n > 0 ? 8 : 1))
        end
        append!(ticks, fill([still, length(frames)], hold))
    end
    LoopingFigure(bowl_scene(w, 1, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 59e3760f-27df-4b17-80b3-bff9f2fc61f7
# The same photons, two starts. The maps after round `s.rounds[r]`, and the true maps in the last column.
function starts_scene(s, sec5, step_no::Int, r::Int, layer::Symbol)
    H, tile, top = 1085, 290, 896
    fig, ax = beam_figure(H, layer)
    rows = (
        (2, 0.6, "0.60", 3, ("Top Rod",)),
        (4, 0.35, "0.35", 2, ("Left Rod",)),
        (5, 0.06, "0.06", 1, ("Right Rod",)),
    )
    if layer === :base
        put_grid_names!(
            ax,
            (
                ("Start: List", "List of Section 5, kVp Images"),
                ("Start: Plain Water", "No Rods at All"),
                ("True Materials", "Simplified Patient"),
            ),
            rows,
            tile,
            top,
        )
        put_grid_column!(
            fig,
            sec5,
            sec5.truth,
            3,
            3,
            rows,
            tile,
            top,
            (1200, H);
            digits = (2, 2, 2, 3, 3),
        )
        return fig
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Two Starts for the Same Scan",
            @sprintf("2. Iteration %d", s.rounds[r]),
            @sprintf("3. After %d Iterations, the Lipid Differs", s.rounds[r]),
        )[step_no],
        (
            "One start is the list of Section 5 on the kVp images. The other start is a body of plain water.",
            "Contrast and calcium reach nearly the same values from both starts.",
            "Lipid changes the photons only a little, so a poor start can stay at a wrong lipid map.",
        )[step_no],
        step_no,
        3,
    )
    for (c, run) in enumerate((s.list, s.water))
        put_grid_column!(
            fig,
            sec5,
            run.maps[r],
            c,
            3,
            rows,
            tile,
            top,
            (1200, H);
            digits = (2, 2, 2, 3, 3),
        )
    end
    if step_no == 3
        # the fatty rod in the two lipid maps, which do not agree
        px = tile / 12.0
        over = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
        for c in 1:2
            x, y = grid_spot(c, 1, 3, tile, top)
            x, y = x + px * (RODS[3].x + 6.0), y + px * (RODS[3].y + 6.0)
            put_mark!(over, circle_pts(x, y, 1.9 * px))
        end
    end
    return fig
end

# ╔═╡ f70a20dc-9fe7-4a09-97ac-ae5d8a90cda3
let
    s = ONE_STEP
    n = length(s.rounds)
    frames = vcat(
        [starts_scene(s, SEC5, 1, 1, :still)],
        [starts_scene(s, SEC5, 2, r, :still) for r in 2:n],
        [starts_scene(s, SEC5, 3, n, :still)],
    )
    ticks = vcat(fill([1], 40), [[r] for r in 2:n for _ in 1:12], fill([n + 1], 60))
    LoopingFigure(starts_scene(s, SEC5, 1, 1, :base), frames, 10.0, ticks)
end

# ╔═╡ 20481f27-e2fa-4c8b-9c40-7ac77f5f3821
md"""
### Section 7: Learning
"""

# ╔═╡ 6223141d-2b09-48cc-bd39-b218567fbe63
# The network of Section 7.1 (Eq. 21): one input, three neurons, and one output. Returns the part of each neuron and the
# answer, in cm of calcium. `k` is the position in `ray.steps`.
function small_network(ray, k::Int, p::Float64)
    (W1, b1, W2, b2), s = ray.kept[k], ray.scale
    x = (p - s.p0) / s.p1
    parts = Tuple(s.c1 * W2[n] * max(W1[n] * x + b1[n], 0.0) for n in 1:3)
    return (parts, sum(parts) + s.c1 * b2 + s.c0)
end

# ╔═╡ 34e82ea1-8836-45a0-92bd-b9d7d5b467df
# The network of Section 7.1. Step 1: the known plates. Step 2: the three neurons before training. Step 3: training, where `k` is
# the position in `ray.steps`. Step 4: a rod with more calcium than all plates.
function calibration_network_scene(d, ray, step_no::Int, k::Int, layer::Symbol)
    H = 850
    fig, ax = beam_figure(H, layer)
    tb = scan_tables(d)
    reading(c) = -log(survive(tb.S1, tb.mw, tb.mc, 10.0, c))
    l, r, b, t = 120.0, 700.0, 110.0, 690.0
    x0, x1 = reading(0.0) - 0.1, reading(2.1)
    fx(p) = l + (r - l) * (p - x0) / (x1 - x0)
    fy(c) = b + (t - b) * (c + 0.35) / 2.6
    box!(l, r, b, t) = lines!(
        ax,
        [l, l, r, r, l],
        [b, t, t, b, b];
        color = FIG_STYLE.spine,
        linewidth = 2,
    )
    # the three small plots of the neurons
    low(n) = 520.0 - 205.0 * (n - 1)
    gx(p) = 800.0 + 370.0 * (p - x0) / (x1 - x0)
    gy(n, c) = low(n) + 170.0 * (c + 1.3) / 3.7
    if layer === :base
        box!(l, r, b, t)
        for v in 0.0:0.5:2.0
            put_text!(
                ax,
                l - 34.0,
                fy(v),
                @sprintf("%.1f", v),
                FIG_STYLE.text,
                24;
                bold = false,
            )
        end
        for v in 2.5:0.5:5.0
            put_text!(
                ax,
                fx(v),
                b - 24.0,
                @sprintf("%.1f", v),
                FIG_STYLE.text,
                24;
                bold = false,
            )
        end
        put_text!(ax, 0.5 * (l + r), 38.0, "Log-Attenuation p at 80 kVp", FIG_STYLE.ray, 27)
        text!(
            ax,
            34.0,
            0.5 * (b + t);
            text = "Calcium (cm)",
            align = (:center, :center),
            rotation = 0.5 * pi,
            fontsize = 27,
            font = :bold,
            color = FIG_STYLE.calcium,
        )
        return fig
    end
    grid = collect(range(x0, x1; length = 90))
    answer(p) = small_network(ray, k, p)[2]
    if layer === :moving
        for n in 1:3
            y = [gy(n, small_network(ray, k, p)[1][n]) for p in grid]
            lines!(ax, gx.(grid), y; color = FIG_STYLE.gray_dark, linewidth = 6)
        end
        shown = [p for p in grid if b < fy(answer(p)) < t]
        lines!(
            ax,
            fx.(shown),
            [fy(answer(p)) for p in shown];
            color = FIG_STYLE.text,
            linewidth = 7,
        )
        for c in ray.plates
            p = reading(c)
            lines!(
                ax,
                [fx(p), fx(p)],
                [fy(c), fy(answer(p))];
                color = FIG_STYLE.danger,
                linewidth = 5,
            )
        end
        step_no == 3 &&
            put_text!(
                ax,
                l + 24.0,
                t - 38.0,
                "Training step " * commas(Float64(ray.steps[k])),
                FIG_STYLE.text,
                28;
                left = true,
            )
    end
    if layer === :still && step_no == 1
        for n in 1:3
            put_frame!(ax, gx(x0), low(n), 370.0, 170.0)
        end
    end
    if layer === :still && step_no > 1
        for n in 1:3
            box!(gx(x0), gx(x1), low(n), low(n) + 170.0)
            lines!(
                ax,
                [gx(x0), gx(x1)],
                [gy(n, 0.0), gy(n, 0.0)];
                color = FIG_STYLE.muted,
                linewidth = 2,
            )
            step_no == 4 &&
                lines!( # the thickest known plate, as in the plot on the left
                ax,
                fill(gx(reading(maximum(ray.plates))), 2),
                [low(n), low(n) + 170.0];
                color = FIG_STYLE.gray_dark,
                linewidth = 3,
                linestyle = :dash,
            )
            for (v, name) in ((-1.0, "−1"), (0.0, "0"), (1.0, "1"), (2.0, "2"))
                put_text!(
                    ax,
                    gx(x0) - 16.0,
                    gy(n, v),
                    name,
                    FIG_STYLE.text,
                    20;
                    bold = false,
                )
            end
            put_text!(
                ax,
                gx(x0) + 12.0,
                low(n) + 24.0,
                "Neuron $n",
                FIG_STYLE.gray_dark,
                22;
                left = true,
            )
        end
        step_no < 4 && put_text!(ax, 600.0, 300.0, "Network", FIG_STYLE.text, 27)
        put_text!(ax, 985.0, 712.0, "Weighted Neuron Outputs (cm)", FIG_STYLE.gray_dark, 22)
        put_text!(
            ax,
            985.0,
            72.0,
            "Same horizontal axis. The sum plus a",
            FIG_STYLE.text,
            22;
            bold = false,
        )
        put_text!(
            ax,
            985.0,
            40.0,
            "constant is the black line on the left.",
            FIG_STYLE.text,
            22;
            bold = false,
        )
    end
    if layer === :still || step_no > 1
        for c in ray.plates
            poly!(
                ax,
                circle_pts(fx(reading(c)), fy(c), 11.0);
                color = FIG_STYLE.calcium,
                strokewidth = 0,
            )
        end
    end
    if layer === :still
        put_text!(
            ax,
            l + 24.0,
            t - 38.0,
            step_no < 3 ? "Dots: six calibration plates" : "",
            FIG_STYLE.calcium,
            28;
            left = true,
        )
        beyond = answer(reading(2.0))
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Training Data: Six Known Plates",
                "2. The Network Before the Training",
                "3. Training Reduces the Error",
                "4. Extrapolation Beyond the Plates",
            )[step_no],
            (
                "Each plate of calcium lies behind 10 cm of water. The scanner measures the attenuation.",
                "Three neurons with random weights. The red lines show the errors at the plates.",
                "Gradient descent changes the ten parameters in small steps, so that the squared errors decrease.",
                @sprintf(
                    "Without training data, the output continues as a straight line: %.2f cm for a plate of 2.00 cm.",
                    beyond,
                ),
            )[step_no],
            step_no,
            4,
        )
        if step_no == 4
            p = reading(2.0)
            q = reading(1.0)
            lines!(
                ax,
                [fx(q), fx(q)],
                [b, t];
                color = FIG_STYLE.gray_dark,
                linewidth = 3,
                linestyle = :dash,
            )
            put_text!(ax, fx(q) - 14.0 - 90.0, b + 32.0, "Plates", FIG_STYLE.gray_dark, 26)
            put_text!(ax, fx(q) + 105.0, b + 32.0, "No Plates", FIG_STYLE.gray_dark, 26)
            grid2 = [reading(c) for c in 1.0:0.05:2.1]
            lines!(
                ax,
                fx.(grid2),
                fy.(collect(1.0:0.05:2.1));
                color = FIG_STYLE.answer,
                linewidth = 5,
            )
            for (v, col) in ((2.0, FIG_STYLE.answer), (beyond, FIG_STYLE.text))
                poly!(ax, circle_pts(fx(p), fy(v), 8.0); color = col, strokewidth = 0)
            end
            put_text!(ax, fx(p) - 58.0, fy(2.0) + 8.0, "True", FIG_STYLE.answer, 27)
            put_text!(ax, fx(p) - 75.0, fy(1.2), "Network", FIG_STYLE.text, 27)
        end
    end
    return fig
end

# ╔═╡ 2a52f04a-c511-458f-b039-3fba397d489b
let
    d, ray = SEC3B_DATA, LEARNING.ray
    n = length(ray.steps)
    frames = [calibration_network_scene(d, ray, 1, 1, :still)]
    ticks = fill([1], 40)
    # step, positions in `ray.steps`, ticks for each of them
    for (step_no, ks, hold) in ((2, 1:1, 50), (3, 1:n, 10), (4, n:n, 60))
        push!(
            frames,
            calibration_network_scene(d, ray, step_no, 1 < step_no < 4 ? 1 : n, :still),
        )
        still = length(frames)
        for k in ks
            push!(frames, calibration_network_scene(d, ray, step_no, k, :moving))
            append!(ticks, fill([length(frames), still], hold))
        end
    end
    LoopingFigure(calibration_network_scene(d, ray, 1, 1, :base), frames, 10.0, ticks)
end

# ╔═╡ de0d41c7-f97a-404e-a1f3-882e43e08eaa
# Lipid, contrast, and calcium maps of the disk for two methods, one row each. `rows` holds (name, second line of the name, maps).
function put_map_rows!(fig::Figure, ax::Axis, s, rows, tile::Int, top::Int, H::Int)
    at(c, r) = grid_spot(c, r, 3, tile, top)
    for (c, (m, high)) in enumerate(((2, "0.60"), (4, "0.35"), (5, "0.06")))
        put_map_name!(
            ax,
            at(c, 1)[1],
            top + 24,
            tile - 16,
            MIX.names[m],
            MIX.colors[m],
            "0",
            high,
        )
    end
    for (r, (a, b, F)) in enumerate(rows)
        mid = at(1, r)[2] + 0.5 * tile
        put_text!(ax, 15.0, mid + 18.0, a, FIG_STYLE.text, 27; left = true)
        put_text!(
            ax,
            15.0,
            mid - 18.0,
            b,
            FIG_STYLE.subtitle,
            22;
            left = true,
            bold = false,
        )
        for (c, (m, high)) in enumerate(((2, 0.6), (4, 0.35), (5, 0.06)))
            put_image!(
                fig,
                at(c, r)...,
                tile,
                F[:, :, m],
                MAP_COLORS[MIX.colors[m]],
                (0.0, high),
            )
        end
        tags = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
        for (c, (m, rod)) in enumerate(((2, 3), (4, 2), (5, 1)))
            x, y = at(c, r)
            put_tag!(
                tags,
                x + tile,
                y,
                average_text(F[:, :, m], s.rods[rod], m == 2 ? 2 : 3);
                fs = 25,
            )
        end
    end
    return nothing
end

# ╔═╡ 1b5e2e27-e382-4e11-891b-9f633729b45b
# Training of the image network. Step 1: simulated patients with known maps. Step 2: one example. Step 3: the maps of our
# patient after `o.steps[k]` training steps. Step 4: the end of the training.
function learn_scene(s, o, step_no::Int, k::Int, layer::Symbol)
    H = 850
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    if step_no == 1
        for (n, F) in enumerate(o.samples)
            x = 20 + 397 * (n - 1)
            put_image!(fig, x, 260, 366, mix_picture(F), MIX_SHADES, (1.0, 32.0))
            put_text!(ax, x + 183.0, 225.0, "Simulated Patient $n", FIG_STYLE.text, 28)
        end
        put_map_key!(ax, 20.0, H - 118.0)
        put_text!(
            ax,
            600.0,
            160.0,
            "The rods have random places, sizes, and materials. Each patient is scanned in a simulation with noise.",
            FIG_STYLE.text,
            25;
            bold = false,
        )
    elseif step_no == 2
        I0 = CartesianIndex(
            findmin(
                i -> abs(voxel_cm(i) - 1.25),
                1:N_G,
            )[2], # inside the calcium rod, close to its edge
            findmin(j -> abs(voxel_cm(j)), 1:N_G)[2],
        )
        g = Float64.(1:5)
        for (n, name) in enumerate(("80 kVp", "140 kVp"))
            y = (400, 60)[n]
            M = s.im[3][n]
            im_ax = put_image!(fig, 20, y, 290, M, GRAY, (-300.0, 700.0))
            put_text!(
                ax,
                165.0,
                y + 312.0,
                "CT Image at " * name,
                (FIG_STYLE.ray, FIG_STYLE.high)[n],
                26,
            )
            x5, y5 = I0[1] .+ (-2.5, 2.5), I0[2] .+ (-2.5, 2.5)
            put_mark!(
                im_ax,
                [
                    (x5[1], y5[1]),
                    (x5[2], y5[1]),
                    (x5[2], y5[2]),
                    (x5[1], y5[2]),
                    (x5[1], y5[1]),
                ],
            )
            sq = stage_axis(fig, 400, 610, y + 40, y + 250, (0.5, 5.5), (0.5, 5.5))
            heatmap!(
                sq,
                g,
                g,
                M[(I0[1] - 2):(I0[1] + 2), (I0[2] - 2):(I0[2] + 2)];
                colormap = GRAY,
                colorrange = (-300.0, 700.0),
            )
            for q in 0:5
                lines!(sq, [q + 0.5, q + 0.5], [0.5, 5.5]; color = "#ffffff", linewidth = 3)
                lines!(sq, [0.5, 5.5], [q + 0.5, q + 0.5]; color = "#ffffff", linewidth = 3)
            end
            put_mark!(sq, [(2.5, 2.5), (3.5, 2.5), (3.5, 3.5), (2.5, 3.5), (2.5, 2.5)])
            put_arrow!(ax, 320.0, y + 145.0, 385.0, y + 145.0, FIG_STYLE.gray_dark)
            put_arrow!(
                ax,
                625.0,
                y + 145.0,
                700.0,
                n == 1 ? 420.0 : 330.0,
                FIG_STYLE.gray_dark,
            )
        end
        put_text!(ax, 505.0, 375.0, "25 + 25 CT Numbers", FIG_STYLE.text, 25)
        put_network!(ax, 725.0, 850.0, 300.0, 450.0; outputs = 4)
        put_text!(ax, 787.0, 492.0, "Network", FIG_STYLE.text, 28)
        put_text!(
            ax,
            787.0,
            256.0,
            commas(Float64(o.numbers)),
            FIG_STYLE.text,
            24;
            bold = false,
        )
        put_text!(ax, 787.0, 226.0, "Parameters", FIG_STYLE.text, 24; bold = false)
        put_arrow!(ax, 872.0, 375.0, 925.0, 375.0, FIG_STYLE.gray_dark)
        put_text!(ax, 1055.0, 520.0, "Central Voxel", FIG_STYLE.text, 27)
        for (q, m) in enumerate((2, 3, 4, 5))
            y = 462.0 - 58.0 * (q - 1)
            put_text!(ax, 940.0, y, MIX.names[m], MIX.colors[m], 27; left = true)
            put_text!(
                ax,
                1100.0,
                y,
                @sprintf("%.2f", s.truth[I0, m]),
                FIG_STYLE.text,
                28;
                left = true,
            )
        end
    else
        rows = (
            (
                "Network",
                step_no == 3 ?
                    "after step " * commas(Float64(o.steps[k])) :
                    "after training",
                step_no == 3 ? o.rounds[k] : o.both,
            ),
            ("True", "materials", s.truth),
        )
        put_map_rows!(fig, ax, s, rows, 322, 694, H)
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Simulated Patients With Known Maps",
            "2. Input and Output of the Network",
            "3. The Simplified Patient During Training",
            "4. After the Training",
        )[step_no],
        (
            "$(o.patients) patients like these give " *
                commas(Float64(o.examples)) *
                " training examples. The simplified patient is not one of them.",
            "Input: 5 by 5 voxels of both images, here at the edge of the calcium rod. Output: the central voxel.",
            "The input is the two CT images. The true maps of this patient were not used in the training.",
            "The training patients contained the same materials, and the network identifies all three rods.",
        )[step_no],
        step_no,
        4,
    )
    return fig
end

# ╔═╡ c0937f0b-aaca-42bb-8188-fc9fdfbaabdb
let
    s, o = SEC5, LEARNING
    n = length(o.steps)
    frames = vcat(
        [learn_scene(s, o, k, 1, :still) for k in 1:2],
        [
            learn_scene(s, o, 3, k, :still)
            for k in vcat(1, 3:n)
        ], # after 10 steps, the air is not learned yet
        [learn_scene(s, o, 4, n, :still)],
    )
    ticks = [
        [i]
        for (i, hold) in enumerate(vcat([5, 7], fill(2, n - 1), [7]))
        for _ in 1:hold
    ]
    LoopingFigure(learn_scene(s, o, 1, 1, :base), frames, 1.0, ticks)
end

# ╔═╡ 907c5903-625e-4ed2-bbc6-f69f80d11892
# How much the photon counts of a scan differ from a prediction, for the detector cells of one angle. The gray band is twice the noise.
# `high` is the upper end of the axis, and the lower end is always `-limit`.
function put_miss!(ax::Axis, box, miss, noise, limit::Float64, col::String; high = limit)
    l, r, b, t = box
    fx(q) = l + (r - l) * (q - 0.5) / length(miss)
    fy(v) = b + (t - b) * (clamp(v, -limit, high) + limit) / (limit + high)
    x = fx.(eachindex(miss))
    poly!(
        ax,
        vcat(
            collect(zip(x, fy.(2.0 .* noise))),
            reverse(collect(zip(x, fy.(-2.0 .* noise)))),
        );
        color = FIG_STYLE.gray_light,
        strokewidth = 0,
    )
    poly!(
        ax,
        vcat([(x[1], fy(0.0))], collect(zip(x, fy.(miss))), [(x[end], fy(0.0))]);
        color = blend(col, "#ffffff", 0.55),
        strokewidth = 0,
    )
    lines!(ax, x, fy.(miss); color = col, linewidth = 5)
    lines!(ax, [l, r], [fy(0.0), fy(0.0)]; color = FIG_STYLE.gray_dark, linewidth = 2)
    lines!(ax, [l, l, r, r, l], [b, t, t, b, b]; color = FIG_STYLE.spine, linewidth = 2)
    for v in (high == limit ? (-limit, 0.0, limit) : (-15.0, -10.0, -5.0, 0.0, high))
        put_text!(
            ax,
            l - 42.0,
            clamp(fy(v), b + 10.0, t - 10.0),
            replace(@sprintf("%.0f%%", v), "-" => "−"),
            FIG_STYLE.text,
            24;
            bold = false,
        )
    end
    return nothing
end

# ╔═╡ 1d0a6290-e5d5-4893-a202-3cbbb7913edf
# The scan of one angle, for the check of Sections 7.4 and 8.3: the tube is below the patient. `rods` are the rods that
# predict the scan, and `truth` those of the patient. The result is the mismatch and the noise of every cell behind the
# body, in %, at 80 kVp (k = 1) or 140 kVp (k = 2). With `seed`, the counted photons are random (Eq. 4).
function check_scan(d, truth, rods, k::Int; seed::Int = 0)
    S, mu = decode_mat18(d.dect_S), mix_tables(d)
    cells = [
        c
        for c in 1:(FAN.n_c)
        if abs(FAN.half * (2.0 * (c - 0.5) / FAN.n_c - 1.0)) < 0.4
    ]
    count_(r) = [cell_counts(S[k:k, :], mu, 91.0, c, 0, r)[1] for c in cells]
    counted, predicted = count_(truth), count_(rods)
    noise = 100.0 ./ sqrt.(counted)
    if seed > 0
        gauss = noise_source(seed)
        counted = [y + sqrt(y) * gauss() for y in counted]
    end
    return (; cells, counted, miss = 100.0 .* (counted .- predicted) ./ predicted, noise)
end

# ╔═╡ 368ced95-9513-4db0-a60c-defa9b58204d
# The same check for a complete map: the centimeters of every material are added up voxel by voxel along each ray.
function check_map(d, F, k::Int; seed::Int = 0)
    o = check_scan(d, RODS, RODS, k; seed)
    S, mu = decode_mat18(d.dect_S), mix_tables(d)
    (; n_c, R, half) = FAN
    step = 0.02 # cm
    predicted = map(o.cells) do c
        lam = 0.0
        for q in -1:1
            g = -half + 2.0 * half * (c - 0.5 + q / 3.0) / n_c
            # view 91: the tube is on the right, and the rays go to the left
            dx, dy = -cos(g), -sin(g)
            cm = zeros(5)
            for t in (R - 6.0):step:(R + 6.0)
                x, y = R + t * dx, t * dy
                i, j = floor.(Int, (x + 6.0, y + 6.0) .* (N_G / 12.0)) .+ 1
                (1 <= i <= N_G && 1 <= j <= N_G) || continue
                for m in 2:5
                    cm[m] += step * F[i, j, m]
                end
            end
            left = exp.(-sum(cm[m] .* mu[m] for m in 2:5))
            lam += sum(S[k, :] .* left) / 3.0
        end
        lam
    end
    return (; o.cells, miss = 100.0 .* (o.counted .- predicted) ./ predicted, o.noise)
end

# ╔═╡ 3f7c02d4-5e8b-4a16-9c70-b1d9a8e4f260
# The rods of the patient with the average fractions of some maps. Water is the rest.
rods_of(s, F) = [
    begin
        f = [max(spread(F[:, :, m], s.rods[q])[1], 0.0) for m in (2, 4, 5)]
        (; RODS[q].x, RODS[q].y, f = (0.0, f[1], 1.0 - sum(f), f[2], f[3]))
    end
    for q in 1:3
]

# ╔═╡ d3a77699-9a71-4916-a0b1-a9022f88aba9
# One patient, and the maps of two networks. Step 1: the maps. Step 2: the scan that each map predicts is compared with the counted photons.
function unseen_scene(s, d, o, step_no::Int, layer::Symbol)
    H, size, y = 990, 330, 470
    fig, ax = beam_figure(H, layer)
    if layer === :base
        put_map_key!(ax, 20.0, H - 118.0)
        for l in (100.0, 695.0)
            put_frame!(ax, l, 84.0, 485.0, 255.0)
        end
        return fig
    end
    items = (
        ("True Materials", s.truth),
        ("Trained With Contrast", o.both),
        ("Trained Without Contrast", o.no_contrast),
    )
    for (n, (name, F)) in enumerate(items)
        x = 30 + 400 * (n - 1)
        put_image!(fig, x, y, size, mix_picture(F), MIX_SHADES, (1.0, 32.0))
        put_text!(ax, x + 165.0, y + 358.0, name, FIG_STYLE.text, 28)
        for (q, title, cx) in (
                (2, "Left Rod", x + 54.0),
                (3, "Top Rod", x + 165.0),
                (1, "Right Rod", x + 276.0),
            )
            # the bright material of the left and right rods, and the lipid of the top rod
            m = q == 3 ?
                2 :
                argmax(
                    m -> spread(F[:, :, m], s.rods[q])[1] / (m == 4 ? 0.35 : 0.06),
                    (4, 5),
                )
            v = spread(F[:, :, m], s.rods[q])[1]
            put_text!(ax, cx, y - 20.0, title, FIG_STYLE.text, 21; bold = false)
            put_text!(ax, cx, y - 45.0, MIX.names[m], MIX.colors[m], 21)
            put_text!(
                ax,
                cx,
                y - 70.0,
                m == 5 ? @sprintf("%.3f", v) : @sprintf("%.2f", v),
                MIX.colors[m],
                21,
            )
        end
    end
    top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
    # the rod that got the wrong material
    k = size / N_G
    I = s.rods[2]
    cx, cy = (sum(i -> i[a], I) / length(I) for a in 1:2)
    ring = circle_pts(830.0 + k * (cx - 0.5), y + k * (cy - 0.5), 62.0)
    put_mark!(top, ring, FIG_STYLE.danger)
    put_text!(
        top,
        830.0 + k * (cx - 0.5),
        y + k * (cy - 0.5) - 82.0,
        "Wrong",
        "#ffffff",
        26,
    )
    if step_no == 2
        put_text!(
            ax,
            600.0,
            359.0,
            "Counted Minus Predicted Photons at 80 kVp, Tube on the Right. Gray Band: Up to 2× Noise",
            FIG_STYLE.text,
            24,
        )
        for (n, F) in ((1, o.both), (2, o.no_contrast))
            e = check_map(d, F, 1; seed = 7)
            l = 100.0 + 595.0 * (n - 1)
            put_miss!(
                ax,
                (l, l + 485.0, 84.0, 339.0),
                e.miss,
                e.noise,
                17.5,
                n == 1 ? FIG_STYLE.gray_dark : FIG_STYLE.danger;
                high = 5.0,
            )
            put_text!(
                ax,
                l + 242.0,
                58.0,
                "Detector Cells (Top to Bottom)",
                FIG_STYLE.text,
                22;
                bold = false,
            )
            put_text!(ax, l + 242.0, 24.0, items[n + 1][1], FIG_STYLE.text, 26)
            n == 1 &&
                put_text!(
                    ax,
                    l + 242.0,
                    130.0,
                    "Narrow Peaks: Partial Volume at the Edges",
                    FIG_STYLE.subtitle,
                    21,
                )
            n == 2 && put_text!(ax, l + 114.0, 210.0, "Fatty Rod", FIG_STYLE.danger, 23)
            n == 2 && put_text!(ax, l + 246.0, 101.0, "Iodine Rod", FIG_STYLE.danger, 23)
        end
    end
    put_headline!(
        ax,
        Float64(H),
        ("1. The Same Patient, Two Networks", "2. Compare With the Photon Counts")[step_no],
        (
            "The second network had no contrast agent in its training. It assigns the left rod to calcium.",
            "The fatty rod has 4% contrast. Behind it and the iodine rod, fewer photons arrive than predicted.",
        )[step_no],
        step_no,
        2,
    )
    return fig
end

# ╔═╡ 5b5dc7e5-c7ff-4b29-9789-9c8996fb053f
let
    frames = [unseen_scene(SEC5, SEC3B_DATA, LEARNING, k, :still) for k in 1:2]
    LoopingFigure(
        unseen_scene(SEC5, SEC3B_DATA, LEARNING, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:2 for _ in 1:8],
    )
end

# ╔═╡ 7c8cb23d-c809-4a77-9b4d-a3373e3202e5
# The CT image (HU) from the odd (`first` = 1) or the even (`first` = 2) angles among the first `v` angles. Before the scan is
# complete, the image is scaled to the number of angles that it contains.
function half_image(rays, first::Int, v::Int)
    used = length(first:2:v)
    used == 0 && return fill(-1000.0, N_G, N_G)
    P = rays[first:2:end, :]
    im = fan_image(P, used, FAN.R, FAN.half, N_G, 6.0, 0.5 * (first - 1))
    return 1000.0 .* (im .* (size(P, 1) / used) .- 1.0)
end

# ╔═╡ 19f5a055-952e-4e15-a352-61c07d1a8d6b
# Animation 7.4 (scripts/generate_two_images.jl). `rays` holds the readings at 80 kVp in cm of water (angles in rows), `odd` and
# `even` the CT images from every second angle, `output` the network applied to the odd image, and `learned` the average of its
# outputs for both images. `streaks` and `photons` are the standard deviations (HU) in the water of the odd image that come from the
# missing angles and from the photon noise.
TWO_IMAGES = let
    o = include(joinpath(@__DIR__, "data", "two_images.jl"))
    open_matrix(s, low, high, n) = begin
        b = codeunits(s)
        v = [64 * b64_val(b[2 * q - 1]) + b64_val(b[2 * q]) for q in 1:(length(b) ÷ 2)]
        reshape(low .+ (high - low) .* v ./ 4095.0, n, :)
    end
    rays = open_matrix(o.readings, -1.0, 15.0, FAN.n_v)
    (;
        rays,
        odd = half_image(rays, 1, FAN.n_v),
        even = half_image(rays, 2, FAN.n_v),
        output = open_matrix(o.output, -1500.0, 2500.0, N_G),
        learned = open_matrix(o.learned, -1500.0, 2500.0, N_G),
        o.streaks,
        o.photons,
    )
end;

# ╔═╡ afb01f62-d80c-4fe4-a86d-4111e909d382
md"""
In the right picture, the second network assigns the iodine rod to calcium, with a fraction of 0.055 and almost no noise. The low noise does not show that the material is incorrect. The training data of this network contained no contrast agent, so the network assigns the higher attenuation to a material from its training data. This error is not specific to networks. A material list without contrast agent leads to the same error (Section 8.2).

**A check with the photon counts.** The maps can be used in Eq. (3) to predict the photon counts, as in step 2 of Animation 6.1. The plots in step 2 show the mismatch for one angle, with the tube on the right side of the patient. Each point is one detector cell. The left end belongs to the rays through the top of the patient, and the rays in the middle cross both the calcium rod and the iodine rod. The gray band covers two standard deviations of the noise in each direction.

- **Left plot (first network):** the mismatch is small. The narrow peaks come mostly from the partial volume effect at the edges of the rods (Section 6.1), and even the true maps have them.
- **Right plot (second network):** the mismatch is far larger than the noise in the middle, because the map predicts too many photons behind the iodine rod. The smaller dip to the left lies behind the fatty rod at the top of the patient. This rod contains 4% contrast, which is also missing from the training data, so the lipid fraction decreases to 0.19 (true 0.50).

The check needs no known maps, so it can also be used for a real patient if the raw data and the spectrum are available. It finds only errors that change the counts by more than the errors of the scanner model. Section 8 shows a case in which the change is too small.

**The published studies report similar limits.** Zhang et al. applied their network, trained with heads, to an abdomen. Radiologists gave higher scores for noise suppression to its maps than to those of the other methods, but the borders of air cavities were too bright. Gong et al. noted that concentrations outside the training range can be estimated incorrectly. Zimmerman et al., Zhang et al., and Gong et al. all stated that their networks require new training for different scanner settings. Zimmerman et al. also proposed to study whether one network can be trained for many settings.

## 7.5 One Step With a Learned Prior (Eq. 23)

One-step methods usually need a regularization, because the photon counts alone give noisy maps. The regularization of Eq. (18) expects that neighboring voxels are similar. Such an expectation about the maps is called a **prior**. [Fang et al. (2021)](https://doi.org/10.1088/1361-6560/ac0afd) replace this prior by one that a network learns **from the scan itself**, so no training patients are needed.

**Noise2Noise: learning from two noisy images.** A network can learn to reduce noise without a noise-free image. It needs two images that show the same anatomy but have different random noise. One image is the input. The output is compared with the other image, which takes the place of the known output in Eq. (22). The anatomy is the same in both images, so the network can learn it. The noise of the second image is random and unrelated to the input, so the network cannot learn it. The output is therefore an image with less noise. This principle is called **Noise2Noise**. It is **self-supervised**, because both images come from the scan itself.

**Why is the output not noisy?** The network is compared only with noisy images, but its output has less noise. The reason is averaging. The training contains many patches that look alike but have different noise, so the known value of the central voxel is sometimes too high and sometimes too low. The squared error in Eq. (22) is smallest when the output is the average of these values. Random noise averages to zero, so the average is close to the value without noise.

**What does the trained network do?** It receives one noisy image and calculates the image with less noise directly, in a single step. A diffusion model, which is described at the end of this section, works differently. It starts from random noise and removes the noise in many small steps.

**Where do the two images come from?** There are several ways to obtain them:

- **Neighboring slices.** Two slices that lie close together show nearly the same anatomy, but their noise is different. [Niu et al. (2023)](https://doi.org/10.1109/TMI.2022.3231428) train with such pairs and leave out the regions in which the two slices differ.
- **One slice, reconstructed twice.** The scanner measures each slice from many angles. Fang et al. reconstruct one image from the odd angles (1st, 3rd, 5th, and so on) and a second image from the even angles (2nd, 4th, 6th, and so on). Both images show the same slice, but they come from different photons, so their noise is different. Each image also contains fine **streaks**, because it is reconstructed from only half of the angles. The streaks of the two images are different as well.

Our example uses the second way, because the simplified patient has only one slice.

### Animation 7.4: Two Images of the Same Slice

**How to read the animation.** The simplified patient is scanned at 80 kVp from 180 angles.

- **Step 1:** the scanner turns around the patient. Each angle adds one column to the measured rays in the middle and one view to the CT image on the right. The odd angles go to the upper row, and the even angles go to the lower row.
- **Step 2:** the even image is subtracted from the odd image. The rods cancel, because they are the same in both images. The noise and the streaks do not cancel, because they are different.
- **Step 3:** the odd image is the input of the network, and the output is compared with the even image. The two images are also used in the opposite order.
- **Step 4:** the average of the two images is compared with the output of the trained network. The standard deviation (SD) is measured in the water below the center and contains both the noise and the streaks.

The fatty rod at the top is hardly visible at 80 kVp, because its lipid decreases the CT number and its contrast agent increases it. In this small example with $(FAN.n_v) angles, the streaks are stronger than the noise. Calculated separately in the image of the odd angles, the SD is $(TWO_IMAGES.streaks) HU from the streaks and $(TWO_IMAGES.photons) HU from the photon noise. The streaks of the two images largely cancel in their average, which contains all angles.
"""

# ╔═╡ 5a2789e2-8cba-46e4-9664-871bb8dc62c4
# Two images for Noise2Noise. Step 1: the first `v` angles of the scan, sorted into odd and even angles. Step 2: the difference of
# the two images. Step 3: the training. Step 4: the result.
function pair_scene(o, step_no::Int, v::Int, layer::Symbol)
    H = 880
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    ink, soft = FIG_STYLE.text, FIG_STYLE.subtitle
    window = (-300.0, 700.0)
    image!(x, y, size, M, name) = begin
        put_image!(fig, x, y, size, M, GRAY, window)
        put_text!(ax, x + 0.5 * size, y + size + 24.0, name, ink, 28)
    end
    titles = (
        "1. One Scan Gives Two CT Images",
        "2. Same Anatomy, Different Noise",
        "3. Compare the Output With the Even Image",
        "4. Less Noise and Fewer Streaks",
    )
    lines = (
        "The odd angles go to the upper image, and the even angles go to the lower image.",
        "The rods cancel in the difference. The noise and the streaks remain.",
        "The even image takes the place of an image without noise.",
        "The average of the two images already has a lower SD. The network reduces it further.",
    )
    put_headline!(ax, Float64(H), titles[step_no], lines[step_no], step_no, 4)
    if step_no == 1
        put_text!(ax, 240.0, 765.0, "Scanner", ink, 29)
        put_text!(ax, 665.0, 765.0, "Measured Rays", ink, 29)
        put_text!(ax, 1035.0, 765.0, "CT Image", ink, 29)
        kind = isodd(v) ? "Odd" : "Even"
        put_text!(ax, 240.0, 118.0, "Angle $v of $(FAN.n_v): $kind", ink, 32)
        scanner = stage_axis(fig, 0, 480, 165, 655, (-16.3, 16.6), (-16.79, 16.79))
        lines!(
            scanner,
            circle_pts(0.0, 0.0, FAN.R);
            color = FIG_STYLE.gray_light,
            linewidth = 3,
        )
        put_scanner!(
            scanner,
            2.0 * pi * (v - 1) / FAN.n_v,
            FAN.R,
            23.0,
            FAN.half,
            FIG_STYLE.ray,
            true,
            1;
            patient = () -> put_patient!(
                scanner,
                0.0,
                0.0,
                5.075,
                (2.2, 1.5);
                rods = (
                    (RODS[1].x, RODS[1].y, FIG_STYLE.rod),
                    (RODS[2].x, RODS[2].y, blend(FIG_STYLE.body, FIG_STYLE.iodine, 0.35)),
                    (RODS[3].x, RODS[3].y, blend(FIG_STYLE.body, FIG_STYLE.fat, 0.5)),
                ),
                r_rod = 1.5,
            ),
        )
        for (first, y, name) in (
                (1, 435, "Odd Angles: 1st, 3rd, 5th, ..."),
                (2, 105, "Even Angles: 2nd, 4th, 6th, ..."),
            )
            now = isodd(first) == isodd(v)
            put_text!(ax, 850.0, y + 292.0, name, now ? ink : FIG_STYLE.gray_dark, 27)
            now && put_arrow!(ax, 474.0, y + 135.0, 522.0, y + 135.0, FIG_STYLE.ray)
            n = length(first:2:FAN.n_v)
            part = zeros(n, FAN.n_c)
            used = length(first:2:v)
            part[1:used, :] .= o.rays[first:2:v, :]
            rays = stage_axis(
                fig,
                530,
                800,
                y,
                y + 270,
                (0.5, n + 0.5),
                (0.5, FAN.n_c + 0.5),
            )
            heatmap!(
                rays,
                Float64.(1:n),
                Float64.(1:(FAN.n_c)),
                part;
                colormap = MAP_COLORS[FIG_STYLE.ray],
                colorrange = (0.0, 13.0),
            )
            if now && v < FAN.n_v - 1
                x = used + 2.0 # next to the newest column
                put_mark!(rays, [(x, 1.0), (x, Float64(FAN.n_c))])
            end
            put_arrow!(ax, 815.0, y + 135.0, 885.0, y + 135.0, FIG_STYLE.gray_dark)
            put_image!(fig, 900, y, 270, half_image(o.rays, first, v), GRAY, window)
        end
        put_text!(ax, 665.0, 80.0, "Scanner Angle", soft, 22; bold = false)
        put_text!(
            ax,
            600.0,
            30.0,
            "80 kVp. The 140 kVp scan is divided in the same way.",
            soft,
            23;
            bold = false,
        )
    elseif step_no == 2
        image!(20, 245, 340, o.odd, "Odd Angles")
        image!(430, 245, 340, o.even, "Even Angles")
        image!(840, 245, 340, o.odd .- o.even .+ 200.0, "Difference")
        put_text!(ax, 395.0, 415.0, "−", ink, 60)
        put_text!(ax, 805.0, 415.0, "=", ink, 60)
        put_text!(ax, 395.0, 200.0, "Both images show the same rods.", ink, 26)
        put_text!(ax, 1010.0, 200.0, "Only noise and streaks", ink, 26)
    elseif step_no == 3
        image!(40, 430, 290, o.odd, "Input: Odd Angles")
        put_arrow!(ax, 345.0, 575.0, 425.0, 575.0, FIG_STYLE.gray_dark)
        put_network!(ax, 460.0, 710.0, 440.0, 710.0)
        put_text!(ax, 585.0, 744.0, "Network", ink, 28)
        put_arrow!(ax, 745.0, 575.0, 825.0, 575.0, FIG_STYLE.gray_dark)
        image!(850, 430, 290, o.output, "Output")
        put_image!(fig, 850, 65, 290, o.even, GRAY, window)
        put_text!(ax, 995.0, 38.0, "Even Angles", ink, 28)
        put_arrow!(ax, 890.0, 393.0, 890.0, 425.0, FIG_STYLE.gray_dark)
        put_arrow!(ax, 890.0, 393.0, 890.0, 361.0, FIG_STYLE.gray_dark)
        put_text!(ax, 995.0, 395.0, "Compare", ink, 28)
        for (y, a, b) in (
                (270.0, "Same rods in both images", "The network can learn them."),
                (
                    150.0,
                    "Different random noise",
                    "The network cannot learn it from the input.",
                ),
            )
            put_text!(ax, 40.0, y, a, ink, 30; left = true)
            put_text!(ax, 40.0, y - 38.0, b, soft, 27; left = true, bold = false)
        end
    else
        water = [
            I
            for I in CartesianIndices((N_G, N_G))
            if hypot(voxel_cm(I[1]), voxel_cm(I[2]) + 2.8) < 1.1
        ]
        for (k, (M, name)) in enumerate((
                (o.odd, "Odd Angles"),
                (0.5 .* (o.odd .+ o.even), "Average of Both Images"),
                (o.learned, "Output of the Network"),
            ))
            x = 20 + 395 * (k - 1)
            image!(x, 235, 370, M, name)
            noise = round(Int, spread(M, water)[2])
            put_text!(ax, x + 185.0, 198.0, "SD: $noise HU", ink, 30)
        end
    end
    return fig
end

# ╔═╡ ce49d46f-37d2-47cf-8ff8-edc8e23aa5fc
let
    angles = [1:5; 12:7:180] # one by one, and then every seventh angle
    frames = [pair_scene(TWO_IMAGES, 1, v, :moving) for v in angles]
    for k in 2:4
        push!(frames, pair_scene(TWO_IMAGES, k, 180, :still))
    end
    n = length(angles)
    LoopingFigure(
        pair_scene(TWO_IMAGES, 1, 1, :base),
        frames,
        5.0,
        [
            [[i] for i in 1:5 for _ in 1:5]
            [[i] for i in 6:n]
            [[n] for _ in 1:12]
            [[n + k] for k in 1:3 for _ in 1:40]
        ],
    )
end

# ╔═╡ f187449e-569a-4899-b73f-f5cd8e22809e
# Section 8.1: the calcium fraction of the calcium rod (Eq. 24) for the same measured attenuation but other values of the pure
# materials. `at_` is the depth of water (cm) that the beam is assumed to have crossed, and `keV_` is an effective energy.
ONE_VALUE = let
    mu, S = mix_tables(SEC3B_DATA), decode_mat18(SEC3B_DATA.dect_S)[1, :]
    E = decode_vec(SEC3B_DATA.E)
    # The measured attenuation of the rod, relative to water. Water is corrected, so this ratio does not depend on the depth.
    rod = 1.0 + SEC5.dot(3, 1)[1] / 1000.0
    fraction(water, calcium) = round((rod - 1.0) / (calcium / water - 1.0); digits = 3)
    behind(cm) = begin
        s = S .* exp.(-cm .* mu[3])
        fraction(sum(s .* mu[3]), sum(s .* mu[5]))
    end
    single(keV) = (k = argmin(abs.(E .- keV)); fraction(mu[3][k], mu[5][k]))
    (;
        at_0 = behind(0.0),
        at_10 = behind(10.0),
        at_30 = behind(30.0),
        keV_45 = single(45.0),
        keV_60 = single(60.0),
    )
end;

# ╔═╡ 58800192-0403-48c0-a600-70050f5d4edb
md"""
Equation (24) requires that the **two materials are known**. The measured attenuation does not identify them. The two boxes of step 3 have different contents and the same attenuation: water and contrast in the upper box, water and calcium in the lower box. The value of 0.3094 per cm is slightly lower than the 0.3104 per cm of Section 5.2, because the iodine rod hardens the beam. It corresponds to 4.8% calcium or to 17% contrast, which is about 7 mg/mL of iodine. The fatty rod in step 4 shows a second limit. Its lipid lowers the attenuation and its contrast agent raises it by nearly the same amount, so the rod cannot be distinguished from water.

**Equation (24) also requires the attenuation of the two pure materials, and this leads to a circular problem.** A kVp image contains many photon energies, so a pure material has no fixed value in it (Section 5.4). Its value depends on the energies of the photons that reach the voxel. These energies depend on everything that the beam has crossed, which is the unknown content of the patient. The method therefore needs information about the content to calculate the content.

Our example shows the size of this effect. The value of 1.939 per cm for pure calcium assumes that the beam has crossed 10 cm of water. This suits the simplified patient, which is 10.15 cm wide, and the calcium fraction is 0.048 (true 0.050). With the same measured attenuation, an assumed depth of 0 cm gives $(ONE_VALUE.at_0), and a depth of 30 cm gives $(ONE_VALUE.at_30).

A common simplification is the **effective energy**, one photon energy that represents the whole spectrum. It has the same problem. With the attenuation values at 45 keV, the calcium fraction is $(ONE_VALUE.keV_45), and with those at 60 keV, it is $(ONE_VALUE.keV_60). In a phantom, the energy can be chosen so that a known rod has the correct fraction. In a patient, no fraction is known.

**How do the published methods obtain these values?**

- **Measured in the same image.** [Xue et al. (2020)](https://doi.org/10.1088/1361-6560/ab7503) and [Xue et al. (2021)](https://doi.org/10.1109/tmi.2021.3051416) mark a uniform region of each pure material and use its average. The value then belongs to the real spectrum. However, the user must already know where each material is pure, and the value is less suitable for voxels in which the beam is harder or softer than in this region.
- **Known spectrum in the model.** [Kis et al. (2012)](https://doi.org/10.1097/RCT.0b013e318267ab96), [Elbakri and Fessler (2003)](https://doi.org/10.1088/0031-9155/48/15/314), and [Chen et al. (2025)](https://doi.org/10.1088/1361-6560/add789) calculate with all photon energies, as in Eq. (3). They need no average value per material, but the spectrum of the scanner, or calibration measurements in its place, must be known. Elbakri and Fessler also tested a wrong spectrum: when the model assumed a lower tube voltage than the scan, the densities were too low, and with a higher one, they were too high. [Wu et al. (2026)](https://doi.org/10.48550/arXiv.2505.08123) estimate the spectrum together with the maps.
- **Learned from two energies.** [Cong et al. (2020)](https://doi.org/10.1016/j.patter.2020.100128) first turn the kVp image into keV images with a network, because a pure material has a fixed value at one photon energy. [Li et al. (2023)](https://doi.org/10.1002/mp.16352) calculate an effective energy for every ray of the training scans from the known amounts of water and iodine. In both cases, the training data come from dual-energy scans.

Section 5.4 solved this problem with keV images, but they were made from two readings. With one reading, this way is not available without training data or further assumptions.

## 8.2 Selection of the Two Materials (Eq. 25)

Methods for one energy select the two materials with constraints. [Xue et al. (2021)](https://doi.org/10.1109/tmi.2021.3051416) combine three of them:

1. **Few materials per voxel.** Mendonça's list allowed three (Section 5.5), but one attenuation value is enough for only two. The initial estimate therefore uses two.
2. **The closest pair.** The initial estimate uses the two materials whose attenuation lies directly below and above that of the voxel.
3. **Uniform regions.** Neighboring voxels usually contain the same materials.

```math
\min_{f}\; \underbrace{\frac{1}{2} \sum_j \Big(\sum_m \mu_m f_{m,j} - \mu_j\Big)^2\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{agree with the image (Eq. 11)}} \; + \; \delta\, \underbrace{\sum_m \text{TV}(f_m)\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{uniform regions}} \; + \; \gamma\, \underbrace{\sum_j \#\{m : f_{m,j} \neq 0\}\rule[-1.7em]{0pt}{1.7em}}_{\rule{0pt}{1.2em}\text{few materials per voxel}} \qquad \text{(Eq. 25)}
```

Here, ``\mu_j`` is the measured attenuation of voxel ``j``, ``\mu_m`` is the attenuation of pure material ``m`` in the same image, again an average over its spectrum, and ``f_{m,j}`` is the volume fraction of this material in the voxel. The fractions are at least 0 and add up to 1. **TV** is the **total variation**, the sum of the absolute differences between neighboring voxels. It is small for a map with uniform regions. The last sum counts the materials in each voxel. The constants ``\delta`` and ``\gamma`` set the strength of the two terms.

Our example uses the initial estimate of this method, the lever rule with the closest pair. We leave out the total variation. It would reduce the noise, but it does not identify the correct pair. The three terms of Eq. (25) for the calcium rod show why:

| Term of Eq. (25) | Water and Calcium | Water and Contrast |
| :--- | :---: | :---: |
| **Error of the image** | 0 | 0 |
| **Change of each fraction at the edge of the rod** (in TV) | 0.048 | 0.17 |
| **Materials in a voxel** | 2 | 2 |

The first and the last term are the same for both solutions. The change at the edge is smaller for calcium, because less calcium gives the same attenuation. The total variation therefore favors calcium, also in the iodine rod, where calcium is incorrect.

### Animation 8.2: Influence of the Material List

**How to read the animation.** Step 1 is a scan without contrast agent, with the true materials on the left and the result on the right. Step 2 is a scan with contrast agent. Its left picture shows the true materials, the middle picture is the result when all materials are in the list, and the right picture is the result when contrast is not in the list. The iodine rod is on the left of each patient, and the calcium rod is on the right.
"""

# ╔═╡ 8b8eca3e-6fe5-4ffa-94db-432706f5e0ff
# Learning from the scan itself. Step 1: maps from the odd and from the even angles. Step 2: the maps that the network learned.
# Step 3: one step with the learned maps in the cost (Eq. 23).
function self_scene(s, o, step_no::Int, layer::Symbol)
    H, tile, top = 935, 240, 746
    fig, ax = beam_figure(H, layer)
    rows = (
        (2, 0.6, "0.60", 3, ("Top Rod", "True: 0.50")),
        (4, 0.35, "0.35", 2, ("Left Rod", "True: 0.300")),
        (5, 0.06, "0.06", 1, ("Right Rod", "True: 0.050")),
    )
    if layer === :base
        put_grid_names!(
            ax,
            (
                ("Odd Angles", "List, kVp Images"),
                ("Even Angles", "List, kVp Images"),
                ("Learned", "From Both Images"),
                ("One Step", "With the Learned Maps"),
            ),
            rows,
            tile,
            top,
        )
        for c in 3:4, r in 1:3
            put_frame!(ax, grid_spot(c, r, 4, tile, top)..., tile, tile)
        end
        return fig
    end
    for (c, F) in enumerate((o.odd, o.even, o.learned, o.step)[1:(step_no + 1)])
        put_grid_column!(
            fig,
            s,
            F,
            c,
            4,
            rows,
            tile,
            top,
            (1200, H);
            digits = (2, 2, 2, 3, 3),
        )
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Two Images of the Same Slice",
            "2. Noise2Noise Training",
            "3. One Step With the Learned Prior",
        )[step_no],
        (
            "Their noise is different. The low contrast is in both, because it comes from beam hardening.",
            "The network learns what the two kVp images have in common. The same list then makes the maps.",
            "The data term compares the maps with the photon counts. The contrast rises, and the noise stays low.",
        )[step_no],
        step_no,
        3,
    )
    return fig
end

# ╔═╡ 294e0d05-9c75-40bb-8cf7-94d8715e95bd
let
    frames = [self_scene(SEC5, LEARNING, k, :still) for k in 1:3]
    LoopingFigure(
        self_scene(SEC5, LEARNING, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:3 for _ in 1:7],
    )
end

# ╔═╡ 0efbcd41-f980-4b13-bb30-1f5ec154019b
md"""
### Section 8: One Energy
"""

# ╔═╡ 13a93b6d-e29e-4922-9683-de8e46fe199d
# The lever rule (Eq. 24): the fractions of a voxel from one CT number `x`. CT numbers give the same fractions as the
# attenuation, because the two scales have a linear relation. `corners` holds the CT number of each material,
# and `allowed` the materials of the list. The voxel gets the two materials whose CT numbers are the closest on each side.
function lever(x::Float64, corners, allowed)
    order = sort(collect(allowed); by = m -> corners[m])
    f = zeros(5)
    n = searchsortedlast([corners[m] for m in order], x)
    if n == 0 || n == length(order)
        f[order[clamp(n, 1, length(order))]] = 1.0
    else
        a, b = order[n], order[n + 1]
        f[b] = (x - corners[a]) / (corners[b] - corners[a])
        f[a] = 1.0 - f[b]
    end
    return f
end

# ╔═╡ 588fbcb0-4fd6-4347-bf8c-0028fc57bf34
# The lever rule for every voxel of an image.
function lever_maps(M, corners, allowed)
    F = zeros(size(M)..., 5)
    for I in CartesianIndices(M)
        F[I, :] .= lever(M[I], corners, allowed)
    end
    return F
end

# ╔═╡ 588166c1-4fc5-4f0d-9998-e848fec4d931
# All maps of Section 8 that come from one image at 80 kVp and the lever rule: patient 1 (calcium rod only), patient 3 (all rods), and
# the chest. `any` allows all materials, and `plain` leaves the contrast agent out.
ONE_ENERGY = let
    low = map(first, SEC5.V)
    every, plain = (1, 2, 3, 4, 5), (1, 2, 3, 5)
    chest = LEARNING_CHEST.corners[:, 1]
    (;
        corners = low,
        first = lever_maps(SEC5.im[1][1], low, plain),
        any = lever_maps(SEC5.im[3][1], low, every),
        plain = lever_maps(SEC5.im[3][1], low, plain),
        chest_any = lever_maps(CHEST.kvp[1], chest, every),
        chest_plain = lever_maps(CHEST.kvp[1], chest, plain),
    )
end;

# ╔═╡ f5ef14f2-5ec7-4766-8b03-f9dfbf983c09
let
    c = CHEST
    runs = (
        ("Single energy (8)", ONE_ENERGY.chest_any),
        ("Image domain, with neighbors (5)", CHEST_NEIGHBORS),
        ("One step (6)", ONE_STEP_CHEST.maps),
        ("Network (7)", LEARNING_CHEST.maps),
    )
    row(name, F) = begin
        p, q = spread(F[:, :, 5], c.plaque), spread(F[:, :, 5], c.aorta)
        b = spread(F[:, :, 4], c.aorta)
        "| **$name** | " *
            @sprintf(
                "%.2f ± %.2f | %.3f ± %.3f | %.3f ± %.3f | %.3f |",
                b...,
                p...,
                q...,
                p[1] - q[1],
            )
    end
    Markdown.parse(
        """
    | | Contrast in the Blood | Calcium in the Plaque | False Calcium in the Blood | Plaque Minus Blood |
    | :--- | :---: | :---: | :---: | :---: |
    $(join([row(r...) for r in runs], "\n"))
    | **True** | 0.30 | 0.050 | 0 | 0.050 |

    The last column is the difference before rounding. It determines whether the calcium map separates the plaque from the blood. With one energy the difference is zero. With two energies, all three methods separate the plaque from the blood, and the remaining differences between them are smaller than the difference between one and two energies. **In this example, the second energy is more important than the method for the detection of the plaque. For the measurement of its calcium, the method is also important.**
    """,
    )
end

# ╔═╡ 8e80bb12-81de-48c6-9cb2-0265a52dff98
# The pictures of Animation 1.2 for the chest: the photon counts and the solved path lengths of every ray (scripts/generate_routes.jl),
# the CT images, and the maps that each family of this review computed. In the pictures of the rays, each column is a scanner
# angle, and each row is a detector cell.
ROUTE_PICTURES = let
    r, d = include(joinpath(@__DIR__, "data", "routes.jl")), SEC3B_DATA
    # The two images at one energy are sums of the water map and the iodine map (Eq. 14).
    e = map(k -> argmin(abs.(decode_vec(d.E) .- k)), KEV)
    q = 4.93 .* decode_vec(d.mu_i_mass)[[e...]] ./ decode_vec(d.mu_water)[[e...]]
    a, b = 1.0 .+ CHEST.kev[1] ./ 1000.0, 1.0 .+ CHEST.kev[2] ./ 1000.0
    iodine = (a .- b) ./ (q[1] - q[2])
    half(M) = M[1:2:end, 1:2:end] # the pictures are small, so every second voxel is enough
    halves(F) = F[1:2:end, 1:2:end, :]
    (;
        counts = map(decode_mat18, r.counts),
        lengths = map(decode_mat18, r.lengths),
        water = half(a .- q[1] .* iodine),
        iodine = half(iodine),
        images = map(half, CHEST.kvp),
        maps = (
            halves(ONE_STEP_CHEST.maps),
            nothing,
            halves(ONE_STEP_CHEST.start),
            halves(ONE_STEP_CHEST.maps),
            halves(LEARNING_CHEST.maps),
            halves(ONE_ENERGY.chest_any),
        ),
    )
end;

# ╔═╡ 2caf3e3f-9c6a-4ad6-a42c-88bdcc826359
# One reading and a known thickness (Section 8.1). The count of the central ray at 80 kVp leaves a line of water and calcium. The
# known length of the ray in the patient (cm) picks one point on it. `more` uses a length that is 1 mm too large, `iodine` is the ray
# through the iodine rod, solved for water and calcium, and `sd` is the noise of the calcium (cm) for 1.5 million photons.
KNOWN_THICKNESS = let
    d = SEC3B_DATA
    tb, mu = scan_tables(d), mix_tables(d)
    left(w, c) = survive(tb.S1, tb.mw, tb.mc, w, c)
    # More calcium in the same thickness lets fewer photons through, so the search halves the interval in every step.
    solve(share, cm) = begin
        lo, hi = 0.0, 2.0
        for _ in 1:50
            c = 0.5 * (lo + hi)
            left(cm - c, c) > share ? (lo = c) : (hi = c)
        end
        0.5 * (lo + hi)
    end
    share = left(10.0, 0.15)
    ix = eachindex(tb.S1)
    contrast = sum(tb.S1 .* exp.(-(9.25 .* mu[3][ix] .+ 0.9 .* mu[4][ix])))
    slope = (left(10.0 - 1.0e-4, 0.15 + 1.0e-4) - left(10.0 + 1.0e-4, 0.15 - 1.0e-4)) /
        2.0e-4
    (;
        calcium = solve(share, 10.15),
        more = solve(share, 10.25),
        iodine = solve(contrast, 10.15),
        sd = sqrt(share / 1.5e6) / abs(slope),
    )
end

# ╔═╡ e558ade3-d82a-456a-882c-f149cea278b8
# One attenuation between two materials. The CT number of the image is converted first. Step 1: the voxel. Step 2: water and contrast. Step 3: water and calcium. Step 4: the fatty
# rod, where lipid and contrast cancel.
function lever_scene(s, o, step_no::Int, u::Float64, layer::Symbol)
    H = 740
    fig, ax = beam_figure(H, layer)
    M = s.im[3][1]
    rod = step_no == 4 ? 3 : 1
    x_rod = spread(M, s.rods[rod])[1]
    l, r = 650.0, 1100.0
    mu_w = s.mu_kvp[1] # attenuation of water in this image
    mu_rod = to_mu(x_rod, mu_w)
    if layer === :base
        put_text!(ax, 210.0, 592.0, "CT Image at 80 kVp", FIG_STYLE.text, 28)
        return fig
    end
    if layer === :still
        im_ax = put_image!(fig, 20, 190, 380, M, GRAY, (-300.0, 700.0))
        px = N_G / 12.0
        c = circle_pts(
            0.5 + px * (RODS[rod].x + 6.0),
            0.5 + px * (RODS[rod].y + 6.0),
            1.1 * px,
        )
        put_mark!(im_ax, c)
        put_text!(ax, 210.0, 150.0, "Average in the Circle:", FIG_STYLE.text, 27)
        put_text!(ax, 210.0, 108.0, @sprintf("%.0f HU", x_rod), FIG_STYLE.ray, 32)
        put_text!(ax, 210.0, 64.0, @sprintf("μ = %.4f per cm", mu_rod), FIG_STYLE.ray, 32)
        put_headline!(
            ax,
            Float64(H),
            (
                "1. One Number per Voxel",
                "2. Water and Contrast",
                "3. Water and Calcium",
                "4. Two Effects That Cancel",
            )[step_no],
            (
                "The CT number of the rod is converted to μ. Which mixture of materials has this μ?",
                "The voxel lies between water and pure contrast. Its position on the line gives the fraction.",
                "The same μ also lies between water and calcium. Both solutions agree with the image.",
                "Lipid lowers μ and contrast raises it. Here, the sum is nearly the same as water.",
            )[step_no],
            step_no,
            4,
        )
    end
    if step_no == 1 && layer === :still
        put_voxel!(ax, 640.0, 250.0, 230.0, pure(1))
        put_text!(ax, 755.0, 365.0, "?", FIG_STYLE.text, 96)
        put_text!(ax, 785.0, 560.0, "What Is in a Voxel of the Rod?", FIG_STYLE.text, 28)
    elseif step_no in (2, 3)
        for (n, m) in enumerate((4, 5))
            n > step_no - 1 && continue
            layer === :still && n == step_no - 1 && continue
            layer === :moving && n < step_no - 1 && continue
            y = (470.0, 225.0)[n]
            v = o.corners[m]
            f = x_rod / v
            w = layer === :moving ? u : 1.0
            # the same mixture as a voxel: water is replaced by the second material
            put_voxel!(
                ax,
                444.0,
                y - 84.0,
                116.0,
                ntuple(k -> k == m ? f * w : k == 3 ? 1.0 - f * w : 0.0, 5),
            )
            # the scale from water to the pure material, with its first part marked in the color of the material
            lines!(ax, [l, r], [y, y]; color = FIG_STYLE.spine, linewidth = 4)
            for x in (l, r)
                lines!(
                    ax,
                    [x, x],
                    [y - 18.0, y + 18.0];
                    color = FIG_STYLE.spine,
                    linewidth = 4,
                )
            end
            lines!(
                ax,
                [l, l + (r - l) * f * w],
                [y, y];
                color = MIX.colors[m],
                linewidth = 14,
            )
            put_text!(ax, l, y - 52.0, "Water", MIX.colors[3], 26)
            put_text!(ax, l, y - 84.0, mu_text(mu_w), FIG_STYLE.text, 25; bold = false)
            put_text!(ax, r, y - 52.0, MIX.names[m], MIX.colors[m], 26)
            put_text!(
                ax,
                r,
                y - 84.0,
                mu_text(to_mu(v, mu_w)),
                FIG_STYLE.text,
                25;
                bold = false,
            )
            if w == 1.0
                xf = l + (r - l) * f
                put_arrow!(ax, xf, y + 78.0, xf, y + 28.0, FIG_STYLE.ray)
                put_text!(
                    ax,
                    xf + 14.0,
                    y + 64.0,
                    "μ = " * mu_text(mu_rod),
                    FIG_STYLE.ray,
                    27;
                    left = true,
                )
                put_text!(
                    ax,
                    0.5 * (l + r),
                    y - 68.0,
                    @sprintf("Fraction %.3f", f),
                    MIX.colors[m],
                    28,
                )
            end
        end
    elseif step_no == 4 && layer === :moving
        parts = ((2, RODS[3].f[2] * o.corners[2]), (4, RODS[3].f[4] * o.corners[4]))
        zero_, scale = 0.5 * (l + r), 2.4
        put_voxel!(ax, 424.0, 280.0, 150.0, u .* Tuple(RODS[3].f) .+ (1.0 - u) .* pure(3))
        lines!(ax, [zero_, zero_], [150.0, 540.0]; color = FIG_STYLE.spine, linewidth = 3)
        put_text!(ax, zero_, 568.0, "Water: μ = " * mu_text(mu_w), MIX.colors[3], 27)
        u == 1.0 &&
            put_text!(
                ax,
                499.0,
                248.0,
                @sprintf("%.2f Water", RODS[3].f[3]),
                MIX.colors[3],
                25,
            )
        for (n, (m, v)) in enumerate(parts)
            y = (470.0, 350.0)[n]
            poly!(
                ax,
                box_pts(
                    min(zero_, zero_ + scale * v * u),
                    max(zero_, zero_ + scale * v * u),
                    y - 26.0,
                    y + 26.0,
                );
                color = MIX.colors[m],
                strokewidth = 0,
            )
            if u == 1.0
                left = m == 2
                put_text!(
                    ax,
                    zero_ + (left ? 20.0 : -190.0),
                    y + 14.0,
                    @sprintf("%.2f %s", RODS[3].f[m], MIX.names[m]),
                    MIX.colors[m],
                    27;
                    left = true,
                )
                put_text!(
                    ax,
                    zero_ + (left ? 20.0 : -190.0),
                    y - 20.0,
                    replace(@sprintf("%+.4f", v * mu_w / 1000.0), "-" => "−"),
                    FIG_STYLE.text,
                    26;
                    left = true,
                )
            end
        end
        if u == 1.0
            total = sum(last, parts)
            poly!(
                ax,
                box_pts(zero_, zero_ + scale * total, 204.0, 256.0);
                color = FIG_STYLE.gray_dark,
                strokewidth = 0,
            )
            put_text!(
                ax,
                zero_ + 24.0,
                230.0,
                @sprintf("Sum: %+.4f", total * mu_w / 1000.0),
                FIG_STYLE.text,
                28;
                left = true,
            )
        end
    end
    return fig
end

# ╔═╡ 8b8e208a-fa1b-4f87-849d-a2bc06364e63
let
    s, o = SEC5, ONE_ENERGY
    frames = Figure[]
    ticks = Vector{Int}[]
    for (step_no, n, hold) in ((1, 0, 40), (2, 12, 40), (3, 12, 50), (4, 12, 60))
        push!(frames, lever_scene(s, o, step_no, 1.0, :still))
        still = length(frames)
        for i in 1:n
            push!(frames, lever_scene(s, o, step_no, i / n, :moving))
            push!(ticks, [still, length(frames)])
        end
        append!(ticks, fill(n == 0 ? [still] : [still, length(frames)], hold))
    end
    LoopingFigure(lever_scene(s, o, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 8c398028-249a-4f02-8357-1bfdff58dc74
# Three pictures of the disk in one row. `items` holds (title, maps), and the text below each picture gives the contrast and the
# calcium in the rods `shown` (1 calcium, 2 iodine).
function put_disks!(fig::Figure, ax::Axis, s, items, y::Int, shown)
    for (n, (title, F)) in enumerate(items)
        x = 30 + 400 * (n - 1) + 200 * (3 - length(items)) * (length(shown) == 1)
        put_image!(fig, x, y, 340, mix_picture(F), MIX_SHADES, (1.0, 32.0))
        put_text!(ax, x + 170.0, y + 366.0, title, FIG_STYLE.text, 27)
        for (i, q) in enumerate(shown)
            v = [spread(F[:, :, m], s.rods[q])[1] for m in (4, 5)]
            yy = y - 32.0 - 72.0 * (i - 1)
            put_text!(
                ax,
                x + 170.0,
                yy,
                ("Right Rod (Calcium)", "Left Rod (Iodine)")[q],
                FIG_STYLE.text,
                25,
            )
            put_text!(
                ax,
                x + 85.0,
                yy - 32.0,
                @sprintf("Contrast %.2f", v[1]),
                MIX.colors[4],
                25,
            )
            put_text!(
                ax,
                x + 260.0,
                yy - 32.0,
                @sprintf("Calcium %.3f", v[2]),
                MIX.colors[5],
                25,
            )
        end
    end
    return nothing
end

# ╔═╡ b97e726d-c949-4c20-89db-f67c94ff2110
# The maps from one energy. Step 1: a patient without contrast agent. Step 2: a patient with contrast agent.
function one_energy_scene(s, o, step_no::Int, layer::Symbol)
    H = 800
    fig, ax = beam_figure(H, layer)
    if layer === :base
        put_map_key!(ax, 20.0, H - 118.0)
        return fig
    end
    put_text!(
        ax,
        600.0,
        32.0,
        step_no == 1 ?
            "Yellow dots and the yellow rim are false lipid, from noise and from air at the edge." :
            "False lipid (yellow) comes from noise, air at the edge, and beam hardening between the rods.",
        FIG_STYLE.text,
        22,
    )
    if step_no == 1
        truth = true_maps(1)
        put_disks!(
            fig,
            ax,
            s,
            (("True Materials", truth), ("Contrast Not Listed", o.first)),
            220,
            (1,),
        )
    else
        put_disks!(
            fig,
            ax,
            s,
            (
                ("True Materials", s.truth),
                ("All Materials Listed", o.any),
                ("Contrast Not Listed", o.plain),
            ),
            220,
            (2, 1),
        )
        put_text!(
            ax,
            20.0,
            640.0,
            "μ at 80 kVp: " *
                join(
                    (
                        lowercase(MIX.names[m]) * " " * mu_text(s.V_mu[m][1])
                        for m in (2, 3, 4, 5)
                    ),
                    ", ",
                ) *
                @sprintf(
                    ". Rods: left %.4f, right %.4f, top %.4f.",
                    (
                        to_mu(spread(s.im[3][1], s.rods[q])[1], s.mu_kvp[1])
                        for q in (2, 1, 3)
                    )...
                ),
            FIG_STYLE.text,
            23;
            left = true,
            bold = false,
        )
    end
    put_headline!(
        ax,
        Float64(H),
        ("1. A Scan Without Contrast Agent", "2. A Scan With Contrast Agent")[step_no],
        (
            "Without contrast in the list, only calcium lies above water, and the rod is identified.",
            "Each voxel mixes the listed materials just below and above its μ. No list is correct for all rods.",
        )[step_no],
        step_no,
        2,
    )
    return fig
end

# ╔═╡ 8a36e172-465b-4a46-9cee-df8d4365ed73
let
    frames = [one_energy_scene(SEC5, ONE_ENERGY, k, :still) for k in 1:2]
    LoopingFigure(
        one_energy_scene(SEC5, ONE_ENERGY, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:2 for _ in 1:8],
    )
end

# ╔═╡ ae00f235-b0a4-4e98-acff-a83cd31b8da3
# The two answers for the calcium rod: 5% calcium, or water with the contrast fraction that gives the closest photon counts at 80 kVp.
# `largest` is the largest difference of a ray over 45 angles in %, `together` the difference of all rays together, as a multiple
# of the noise, and `shift` the same for a scanner whose photon number is wrong by 0.1%.
TWO_ANSWERS = let
    truth = RODS[1:1]
    other(f) = [(; truth[1].x, truth[1].y, f = (0.0, 0.0, 1.0 - f, f, 0.0))]
    S, mu = decode_mat18(SEC3B_DATA.dect_S), mix_tables(SEC3B_DATA)
    counts(r, k) = [
        cell_counts(S[k:k, :], mu, Float64(v), c, 0, r)[1]
        for v in 1:4:(FAN.n_v), c in 1:(FAN.n_c)
    ]
    Y = [counts(truth, k) for k in 1:2]
    # The difference of all rays together, as a multiple of the noise. Every fourth angle is computed.
    together(L, k) = sqrt(4.0 * sum((Y[k] .- L).^2 ./ Y[k]))
    tested = 0.179:0.0002:0.181
    f = tested[argmin([together(counts(other(f), 1), 1) for f in tested])]
    L = [counts(other(f), k) for k in 1:2]
    (;
        fraction = f,
        scans = [check_scan(SEC3B_DATA, truth, other(f), k) for k in 1:2],
        largest = [100.0 * maximum(abs.(Y[k] .- L[k]) ./ Y[k]) for k in 1:2],
        together = [together(L[k], k) for k in 1:2],
        shift = together(1.001 .* Y[1], 1),
    )
end

# ╔═╡ 6bd4bd79-dfa1-437d-a2e9-56bb46ee3e65
let
    o = TWO_ANSWERS
    Markdown.parse(
        """
    At 80 kVp (upper plot), the two patients send nearly the same number of photons to every detector cell, and the curve stays inside the gray band. Over all angles, the largest difference is $(@sprintf("%.2f", o.largest[1]))%, about as large as the noise of a single ray (0.1 to 0.3%). At 140 kVp (lower plot), it is $(@sprintf("%.1f", o.largest[2]))%.

    **Is the answer completely lost?** Not in theory. The spectrum hardens a little differently behind calcium and iodine, and a one-step method can add up this small difference over thousands of rays. For our simulated scan, all rays together differ by about $(@sprintf("%.0f", o.together[1])) times their noise. This compares two known patients that differ only in the material of one rod. In a real scan, the place and the size of the rod are unknown, too. The difference also only helps if the model of the scanner is nearly perfect. The image at 80 kVp hardly shows the difference, because both rods have nearly the same CT number. At 140 kVp, the difference is more than ten times larger, and no perfect model is needed.
    """,
    )
end

# ╔═╡ 062ed4d4-9bae-4681-934d-7c56b5ec8393
# The maps of a patient whose rod holds the contrast fraction `f` in place of calcium.
function other_patient(f::Float64)
    F = true_maps(1)
    for j in 1:N_G, i in 1:N_G
        share = F[i, j, 5] / 0.05
        F[i, j, 3] += F[i, j, 5] - share * f
        F[i, j, 4] = share * f
        F[i, j, 5] = 0.0
    end
    return F
end

# ╔═╡ 7b2f50a1-d2df-43cb-ab59-3d0fc832cf86
# Two patients and one scan. The plots show how much the photon counts of the two patients differ. Step 1: 80 kVp. Step 2: also 140 kVp.
function two_answers_scene(o, step_no::Int, layer::Symbol)
    H, size = 880, 270
    fig, ax = beam_figure(H, layer)
    if layer === :base
        put_map_key!(ax, 20.0, H - 118.0)
        return fig
    end
    for (F, y, name, line, m) in (
            (true_maps(1), 425, "Patient A", "Rod: Calcium 0.05", 5),
            (
                other_patient(o.fraction),
                50,
                "Patient B",
                @sprintf("Rod: Contrast %.2f", o.fraction),
                4,
            ),
        )
        put_image!(fig, 30, y, size, mix_picture(F), MIX_SHADES, (1.0, 32.0))
        put_text!(ax, 30.0, y + size + 24.0, name, FIG_STYLE.text, 28; left = true)
        put_text!(ax, 165.0, y - 26.0, line, MIX.colors[m], 27)
    end
    put_text!(
        ax,
        810.0,
        step_no == 1 ? 399.0 : 24.0,
        "Detector Cells (Tube on the Right). Gray Band: Up to 2× Noise",
        FIG_STYLE.text,
        24;
        bold = false,
    )
    step_no == 1 && put_frame!(ax, 440.0, 50.0, 740.0, size) # the place of the second plot
    for k in 1:step_no
        e = o.scans[k]
        col = (FIG_STYLE.ray, FIG_STYLE.high)[k]
        b = (425.0, 50.0)[k]
        put_text!(
            ax,
            440.0,
            b + size + 24.0,
            ("80 kVp", "140 kVp")[k] * ": Photons of A Minus Photons of B",
            col,
            28;
            left = true,
        )
        put_miss!(ax, (440.0, 1180.0, b, b + size), e.miss, e.noise, 3.0, col)
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Two Patients, Nearly the Same Photons",
            "2. A Second Energy Separates Them",
        )[step_no],
        (
            @sprintf(
                "From this angle at 80 kVp, the photon counts differ by at most %.2f%%, less than the noise.",
                maximum(abs, o.scans[1].miss),
            ),
            @sprintf(
                "From this angle at 140 kVp, they differ by up to %.1f%%, about %.0f times the noise.",
                maximum(abs, o.scans[2].miss),
                maximum(abs.(o.scans[2].miss) ./ o.scans[2].noise),
            ),
        )[step_no],
        step_no,
        2,
    )
    return fig
end

# ╔═╡ e1b4bf93-6830-4ea4-8116-d57ce6d42963
let
    frames = [two_answers_scene(TWO_ANSWERS, k, :still) for k in 1:2]
    LoopingFigure(
        two_answers_scene(TWO_ANSWERS, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:2 for _ in 1:8],
    )
end

# ╔═╡ 4de9497c-7a1a-435c-bdef-1130a1ad3dba
# Three networks for one energy. They differ only in the patients that they were trained with. The first column is the true
# content, and every step adds the column of one network: ten bright rods of its training patients, and its two maps.
function population_scene(s, o, step_no::Int, layer::Symbol)
    H, tile, bottom = 830, 235, 44
    fig, ax = beam_figure(H, layer)
    left(c) = 225 + 245 * (c - 1)
    low(r) = bottom + (2 - r) * (tile + 10)
    rows = ((4, 0.35, "0.35"), (5, 0.08, "0.08")) # material, highest value, and its text
    rod_x(c, q) = left(c) +
        tile *
            (RODS[q].x - voxel_cm(1) + 0.5 * (voxel_cm(2) - voxel_cm(1))) /
            (N_G * (voxel_cm(2) - voxel_cm(1)))
    function put_column!(c, F)
        for (r, (m, high, _)) in enumerate(rows)
            put_image!(
                fig,
                left(c),
                low(r),
                tile,
                F[:, :, m],
                MAP_COLORS[MIX.colors[m]],
                (0.0, high),
            )
        end
        top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
        px = tile / (N_G * (voxel_cm(2) - voxel_cm(1)))
        for r in 1:2
            # the outline of the patient
            lines!(
                top,
                circle_pts(left(c) + 0.5 * tile, low(r) + 0.5 * tile, 5.075 * px);
                color = "#5b6672",
                linewidth = 2,
            )
        end
        for (r, (m, _, _)) in enumerate(rows), q in (2, 1)
            v = spread(F[:, :, m], s.rods[q])[1]
            words = m == 4 ? @sprintf("%.2f", v) : @sprintf("%.3f", v)
            put_text!(top, rod_x(c, q), low(r) + 0.27 * tile, words, "#ffffff", 25)
        end
        for q in (2, 1)
            put_text!(
                top,
                rod_x(c, q),
                bottom - 22.0,
                q == 2 ? "Iodine" : "Calcium",
                FIG_STYLE.text,
                22,
            )
        end
        return nothing
    end
    if layer === :base
        put_text!(ax, 15.0, 680.0, "Training:", FIG_STYLE.text, 27; left = true)
        for (k, words) in enumerate(("10 bright rods", "of the patients"))
            put_text!(
                ax,
                15.0,
                680.0 - 32.0 * k,
                words,
                FIG_STYLE.subtitle,
                24;
                left = true,
                bold = false,
            )
        end
        for (r, (m, _, high)) in enumerate(rows)
            y = low(r) + 0.5 * tile
            put_text!(ax, 15.0, y + 32.0, MIX.names[m], MIX.colors[m], 29; left = true)
            put_text!(
                ax,
                15.0,
                y,
                "Map of fractions",
                FIG_STYLE.subtitle,
                24;
                left = true,
                bold = false,
            )
            put_scale!(
                ax,
                15.0,
                205.0,
                y - 34.0,
                MAP_COLORS[MIX.colors[m]],
                "0",
                high;
                fs = 20,
            )
        end
        put_text!(ax, 15.0, bottom - 22.0, "True rod:", FIG_STYLE.text, 24; left = true)
        put_text!(ax, left(1) + 0.5 * tile, 575.0, "True Content", FIG_STYLE.text, 27)
        put_column!(1, true_maps(3))
        return fig
    end
    for c in (step_no + 2):4, r in 1:2
        put_frame!(ax, left(c) + 2, low(r) + 2, tile - 4, tile - 4)
    end
    for (n, q) in enumerate((2, 1, 3)[1:step_no])
        # mostly calcium, equal numbers, mostly contrast
        c, calcium = n + 1, (9, 5, 1)[n]
        mid = left(c) + 0.5 * tile
        for k in 1:10
            x, y = mid + 42.0 * ((k - 1) % 5 - 2), 690.0 - 42.0 * ((k - 1) ÷ 5)
            poly!(
                ax,
                circle_pts(x, y, 17.0);
                color = MIX_COLORS[k <= calcium ? 5 : 4],
                strokecolor = FIG_STYLE.text,
                strokewidth = 1.5,
            )
        end
        put_text!(ax, mid, 608.0, "$calcium of 10 Calcium", FIG_STYLE.text, 22)
        put_arrow!(ax, mid, 590.0, mid, bottom + 2.0 * tile + 14.0, FIG_STYLE.gray_dark)
        put_text!(ax, mid + 62.0, 563.0, "Network", FIG_STYLE.subtitle, 22; bold = false)
        put_column!(c, o.one_scan[q])
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Trained Mostly With Calcium",
            "2. Trained With Both Equally Often",
            "3. Trained Mostly With Contrast",
        )[step_no],
        (
            "The input is one 80 kVp image. The network assigns both rods mainly to calcium.",
            "The input is the same image. Both rods now receive about half of each solution.",
            "The input is the same image. The network assigns both rods mainly to contrast.",
        )[step_no],
        step_no,
        3,
    )
    return fig
end

# ╔═╡ a484eabd-4c25-40d8-9715-506637d836cc
let
    frames = [population_scene(SEC5, LEARNING, k, :still) for k in 1:3]
    LoopingFigure(
        population_scene(SEC5, LEARNING, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:3 for _ in 1:6],
    )
end

# ╔═╡ bd5ceb78-ae39-42a3-a748-8602f2633ddd
# The largest difference between two repetitions, over the five methods and the averages of the three rods and the water.
REPEAT_SPREAD = let
    spread(rows) = maximum(
        r[x][3] - r[x][1]
        for r in rows
        for x in (:contrast, :calcium, :fat, :false_fat)
    )
    t = COMPARISON_REPEATS.table
    (;
        usual = round(spread(t.usual); digits = 3),
                few = round(spread(t.few_photons); digits = 3),
        contrast = round(
            maximum(r.contrast[3] - r.contrast[1] for r in t.few_photons);
            digits = 3,
        ),
        calcium = round(
            maximum(r.calcium[3] - r.calcium[1] for r in t.few_photons);
            digits = 3,
        ),
    )
end;

# ╔═╡ 6f3515aa-9d59-4517-bb2a-b02b3a5e32a4
md"""
**Scatter and lost counts act in the same direction.** With both, more photons seem to come through the patient than expected. The methods with two energies explain these photons with less calcium and with lipid that is not there. A few percent of extra photons lower the CT number of water by only 20 to 27 HU, but the triangle of lipid, water, and contrast is narrow, so this small shift becomes about 40% false lipid in the water. The lipid in the fatty rod is also more than half too high. This happens to all four of them, so a better algorithm does not replace the correction of the raw data. The contrast in the iodine rod changes by less than 15%. The three methods with the sum-to-one constraint find more contrast, and the network finds slightly less. For "Image domain", the contrast even comes closer to the true value, but only because two errors cancel: beam hardening lowers it, and scatter raises it. The slow movement hardly changes the averages, because both readings move together, but it blurs the edges.

**Is this only one lucky scan?** All nine scans were repeated with $(COMPARISON_REPEATS.repeats) sets of random noise. In the usual scan, the averages of one method differ by at most $(REPEAT_SPREAD.usual). With 20 times fewer photons, single repetitions differ by up to $(REPEAT_SPREAD.few) in the lipid, by up to $(REPEAT_SPREAD.contrast) in the contrast, and by up to $(REPEAT_SPREAD.calcium) in the calcium. The animation shows averages over all repetitions, which are more certain than one scan.

**Two numbers should not be confused.** The *average* error can be small while the *noise* in a voxel is large. A region of many voxels can then give a good iodine value in a scan in which a small lesion cannot be seen.

**Quality control.** A phantom with known iodine and calcium inserts, scanned with the clinical protocol, tests the whole chain from the tube to the map. Phantom tests should vary the body size, insert size, concentration, and position, because the studies above found that these conditions change the error. A map should be compared only with maps of the same scanner and protocol unless such a test shows that they agree. For example, the iodine threshold that separated two types of kidney cancer was 0.9 mg/mL in a study with a dual-source scanner and 1.28 mg/mL in a study with fast voltage switching ([McCollough et al., 2020](https://doi.org/10.1002/mp.14157)). Two reports of the American Association of Physicists in Medicine cover this topic: [Task Group 291](https://doi.org/10.1002/mp.14157) on the principles and [Task Group 299](https://doi.org/10.1002/mp.17322) on quality control. Task Group 299 accepts an iodine error of up to 20% or 0.5 mg/mL, whichever is larger, and a calcium error of up to 10%. It also notes that a phantom is a simplified patient, so its accuracy does not always apply to patient images.

## 9.5 What the Maps Mean for Disease

A correct map is not yet a better diagnosis. Three examples show three different outcomes.

**Calcium in the coronary arteries.** This is our plaque in a real patient. If the contrast agent could be replaced in a contrast scan, the separate calcium scan and its dose would not be needed.
- [Sharma et al. (2024)](https://doi.org/10.1007/s00330-023-10402-y) compared both in 88 patients with photon-counting CT. A virtual non-contrast image, made from a water and iodine decomposition, gave calcium scores that were too low, as expected: calcium is not one of the two materials, so a part of it is assigned to iodine and is removed with it (Sections 4.5 and 5.4). It placed 55% of the patients in a different risk group. A second method, made to keep the calcium ("virtual non-iodine"), gave scores that were too high and placed 32% in a different group.
- [Engel et al. (2026)](https://doi.org/10.1016/j.ejro.2026.100795) used a newer version in 239 patients. The scores agreed very well (intraclass correlation 0.97, where 1 is perfect agreement), but only 67% of the patients stayed in the same plaque group. **Good average agreement did not mean the same decision for each patient.** Small scores near zero caused most of the changes. After a reading by radiologists, 86% stayed in the same group.

**Fat in the liver.** [Kramer et al. (2017)](https://doi.org/10.2214/AJR.16.16565) measured liver fat without contrast agent in 50 adults, with MR spectroscopy as the reference. The CT number of one energy had a stronger linear relation with the reference (``R^2 = 0.856``) than a water–fat map from two energies (``R^2 = 0.423``). A value of 1 is a perfect straight line. Section 8.6 gives the reason: without contrast agent there are mainly two materials, and one number can be enough. Fat and water also change with energy in nearly the same way, so small errors have a large effect on the fat map. This is the result of one study and one type of map, and other spectral maps can perform differently.

**The composition of plaque.** [Ding et al. (2021)](https://doi.org/10.1007/s10554-020-01961-y) simulated plaques of 2 to 5 mm with two energies and separated water, lipid, protein, and calcium. The fourth material needed one more rule, a relation between water and protein. The errors grew as the plaques became smaller. The simulation contained no scatter or beam hardening, so the next step is a measurement.

**Other uses.** The results of a meta-analysis and of single studies show how much the benefit depends on the task:

| Use | Result | Limit |
| :--- | :--- | :--- |
| **Gout** | Sensitivity 83% and specificity 88% per joint in a meta-analysis ([Gamala et al., 2019](https://doi.org/10.1093/rheumatology/kez180)) | Sensitivity 55% in the first six weeks |
| **Renal masses** | Iodine of 2.1 mg/mL in enhancing masses and 0.06 mg/mL in simple cysts ([Chandarana et al., 2011](https://doi.org/10.2214/AJR.10.5541)) | 15 patients |
| **Lung perfusion** | Reduced iodine in 60% of COVID-19 and 27% of other pneumonias without visible embolism ([Le Berre et al., 2021](https://doi.org/10.1186/s13244-021-00972-0)) | Does not identify the cause |

Every use needs the same three questions: was the map accurate, did it change the decision, and did the decision help the patient?

## 9.6 How the Examples Were Kept Simple

Three choices keep this review short and every step visible.

| Choice | Why | What Was Done | Next Step |
| :--- | :--- | :--- | :--- |
| **One example per family** | Each step can be followed by hand | Sections 4 to 8 each describe further papers and how they differ | Compute more methods of each family on the same patients |
| **Our own small versions** | They are short enough to read, so they show how a method works and do not rank the published ones | Two results are compared with published ones (next table) | Test the original programs on shared data |
| **An ideal scanner** | Each effect can be shown alone | Scatter, lost counts, and movement were added (Section 9.4) | Use a detailed scanner model, then phantoms and real patients |
"""

# ╔═╡ a01c3b0e-628a-4a42-bb3f-d6c8243d6e83
# Animation 9.1. One step per scan, one picture per method: contrast and calcium, with the numbers of the two bright rods.
function six_scans_scene(o, step_no::Int, layer::Symbol)
    H = 635
    fig, ax = beam_figure(H, layer)
    names = ("Projection Domain", "Image Domain", "One Step", "Network", "Single Energy")
    if layer === :base
        put_map_key!(ax, 20.0, H - 118.0)
        for (n, name) in enumerate(names)
            x = 130.0 + 235.0 * (n - 1)
            put_text!(ax, x, 460.0, name, FIG_STYLE.text, 25)
            put_text!(
                ax,
                x,
                428.0,
                "Section $(n + 3)",
                FIG_STYLE.subtitle,
                22;
                bold = false,
            )
        end
        return fig
    end
    scan = keys(o.maps)[step_no]
    true_values = step_no == 5 ? (0.75, 0.2) : (0.3, 0.05)
    for (n, (F, r)) in enumerate(zip(o.maps[scan], o.table[scan]))
        l = 20 + 235 * (n - 1)
        put_image!(fig, l, 183, 220, mix_picture(F), MIX_SHADES, (1.0, 32.0))
        x = l + 110.0
        put_text!(
            ax,
            x,
            143.0,
            replace(@sprintf("Contrast %.2f", r.contrast[1]), "-" => "−"),
            MIX.colors[4],
            25,
        )
        put_text!(ax, x, 110.0, @sprintf("Calcium %.3f", r.calcium[1]), MIX.colors[5], 25)
        put_text!(ax, x, 77.0, @sprintf("Lipid %.2f", r.fat[1]), MIX.colors[2], 25)
    end
    put_text!(
        ax,
        600.0,
        32.0,
        @sprintf(
            "True: Contrast %.2f in the Left Rod, Calcium %.3f in the Right Rod, Lipid 0.50 in the Top Rod",
            true_values...,
        ),
        FIG_STYLE.text,
        24,
    )
    put_headline!(
        ax,
        Float64(H),
        (
            "1. The Usual Scan",
            "2. Twenty Times Fewer Photons",
            "3. A Harder Beam Than Expected",
            "4. The Patient Moved 1 mm",
            "5. More Contrast and Calcium",
            "6. A Different Scanner Setting",
        )[step_no],
        (
            "80 kVp and 140 kVp with a tin filter. Single energy assigns calcium to contrast and misses the lipid.",
            @sprintf(
                "Noise makes false lipid, most of all in the first two methods. One step finds %.2f lipid, not 0.50.",
                o.table.few_photons[3].fat[1],
            ),
            @sprintf(
                "1 mm of aluminum that is in no model. The contrast of one step falls from %.2f to %.2f.",
                o.table.usual[3].contrast[1],
                o.table.harder_beam[3].contrast[1],
            ),
            "The patient moved between the readings. Rod edges are incorrect, and one step loses most of the lipid.",
            "Beam hardening grows. The image domain finds 0.50, not 0.75. Both rods are above full color.",
            "140 kVp without tin. The equations use the new spectrum. The network was not trained for it.",
        )[step_no],
        step_no,
        6,
    )
    return fig
end

# ╔═╡ f3ceebd1-3408-4bc5-8f43-81b58b6a26d0
let
    frames = [six_scans_scene(COMPARE, k, :still) for k in 1:6]
    LoopingFigure(
        six_scans_scene(COMPARE, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:6 for _ in 1:6],
    )
end

# ╔═╡ 7eb0c336-73f8-4f78-a767-7b1075d531fc
# The true contrast and calcium of the chest: contrast in the blood (label 7) and calcium in the plaque (label 10).
function true_chest(c)
    F = zeros(size(c.label)..., 5)
    F[:, :, 4] .= 0.3 .* (c.label .== 7)
    F[:, :, 5] .= 0.05 .* (c.label .== 10) .+
        1.0 .* in.(c.label, Ref((4, 5))) # bone is darker than the color scale shows
    return F
end

# ╔═╡ c37c745b-38e2-47ed-a5cc-c01ced2826f1
# Tests with one ray through the middle of the patient (Section 4.5). `limits` is the matrix form of Eq. (10): the lowest
# standard deviation of each path length (cm), and the covariance. `B` holds the attenuation of each material at every energy.
function limits(S, B, x)
    left = exp.(-(B * x))
    lam = S * left
    J = [-sum(S[k, :] .* B[:, m] .* left) for k in axes(S, 1), m in axes(B, 2)]
    F = J' * (J ./ lam)
    C = F \ [Float64(i == j) for i in axes(F, 1), j in axes(F, 2)]
    return (sd = [sqrt(C[m, m]) for m in axes(C, 1)], C)
end

# ╔═╡ 93ee1f1d-28e2-44bf-9722-6d5aba1ac24a
# The path lengths that explain the counts `Y` best (Eq. 9), found with Newton steps from the start `x`.
function solve_counts(S, B, Y, x; rounds::Int = 60)
    for _ in 1:rounds
        left = exp.(-(B * x))
        lam = S * left
        J = [-sum(S[k, :] .* B[:, m] .* left) for k in axes(S, 1), m in axes(B, 2)]
        x = x .- (J' * (J ./ lam)) \ (J' * (1.0 .- Y ./ lam))
    end
    return x
end

# ╔═╡ 99a90894-ca0f-453e-bdc8-2d6cd7e36b7b
# How many materials can energy separate? The four energy bins of Section 4.4 (3 million photons in total) and the 80 and 140 kVp scans.
# Materials: 2 lipid, 3 water, 4 contrast, 5 calcium.
RAY_TESTS = let
    d = SEC3B_DATA
    E, mu = decode_vec(d.E), mix_tables(d)
    P, two = vec(sum(decode_mat18(d.pcct_S); dims = 1)), decode_mat18(d.dect_S)
    starts(second) = (20.0, second, 50.0, 70.0, 141.0)
    bins(edges) = (3.0e6 / sum(P)) .*
        reduce(vcat, [permutedims(P .* (edges[k] .<= E .< edges[k + 1])) for k in 1:4])
    four = bins(starts(33.2))
    table(ms) = reduce(hcat, [mu[m] for m in ms])
    # Water and calcium in the amounts that copy a third material as well as possible at all energies.
    copy_of(m) = begin
        A = table((3, 5)) ./ mu[m]
        w = A \ ones(length(E))
        (; amounts = w, curve = (A * w) .* mu[m] ./ mu[3], miss = 100.0 *
            maximum(abs, A * w .- 1.0))
    end
    # A ray through two rods: calcium and contrast, or calcium and lipid.
    with_contrast = limits(four, table((3, 5, 4)), [9.1, 0.15, 0.9])
    with_fat = limits(four, table((3, 5, 2)), [8.5, 0.15, 1.5])
    # The ray through both rods, scanned 1,000 times with four bins and random noise. Every scan is solved with Eq. (9).
    scans = begin
        real, B = [9.1, 0.15, 0.9], table((3, 5, 4))
        Y, gauss = four * exp.(-(B * real)), noise_source(11)
        x = reduce(
            hcat,
            [
                solve_counts(four, B, [y + sqrt(y) * gauss() for y in Y], real; rounds = 6)
                for _ in 1:1000
            ],
        )
        average = vec(sum(x; dims = 2)) ./ 1000
        (;
            counts = Y,
            exact = solve_counts(four, B, Y, [10.0, 0.1, 0.1]),
            average,
            sd = sqrt.(vec(sum(abs2, x .- average; dims = 2)) ./ 999),
        )
    end
    # The swap of Animation 4.6: the third material is taken out, and water and calcium are set so that bins 3 and 4 count the same.
    swap = map(((:fat, 2, [8.5, 0.15, 1.5]), (:contrast, 4, [9.1, 0.15, 0.9]))) do (
        name,
        m,
        cm,
    )
        Y = four * exp.(-(table((3, 5, m)) * cm))
        w = solve_counts(four[3:4, :], table((3, 5)), Y[3:4], [10.0, 0.15])
        (;
            name,
            with = [(cm[1], :water), (cm[3], name), (cm[2], :calcium)],
            without = [(w[1], :water), (w[2], :calcium)],
            photons = (Y, four * exp.(-(table((3, 5)) * w))),
        )
    end
    # The same with a detector that measures the energy of every photon exactly: one reading for each energy.
    sent = findall(>(0.0), P)
    exact = [
        sent[k] == j ? 3.0e6 * P[j] / sum(P) : 0.0
        for k in eachindex(sent), j in eachindex(E)
    ]
    perfect = limits(exact, table((3, 5, 2)), [8.5, 0.15, 1.5])
    # Iodine noise (mg/mL in the 3 cm rod) for other starts of the second bin.
    iodine = 0.003 .* decode_vec(d.mu_i_mass)
    with_iodine = hcat(mu[3], mu[5], iodine)
    ray = [10.0, 0.15, 12.0]
    start_of_bin = [
        (keV, limits(bins(starts(keV)), with_iodine, ray).sd[3])
        for keV in (28.0, 33.2, 38.0, 45.0)
    ]
    # A detector that counts 10% of the photons of bins 2 to 4 one bin too low, solved with ideal bins and with the true response.
    move = [k == j ? (k == 1 ? 1.0 : 0.9) : k == j - 1 ? 0.1 : 0.0 for k in 1:4, j in 1:4]
    real = move * four
    counted = real * exp.(-(with_iodine * ray))
    scaled = counted ./ vec(sum(real; dims = 2)) .* vec(sum(four; dims = 2))
    response = (;
        moved = move * scans.counts,
        ideal = solve_counts(four, with_iodine, scaled, ray),
        known = solve_counts(real, with_iodine, counted, ray),
        sd_ideal = limits(four, with_iodine, ray).sd,
        sd_known = limits(real, with_iodine, ray).sd,
    )
    # Which two materials describe the rods? CT numbers at 70 and 140 keV of a rod (3 cm), from the path lengths of two materials.
    a = E ./ 511.0
    compton = @. (1 + a) / a^2 * (2 * (1 + a) / (1 + 2 * a) - log(1 + 2 * a) / a) +
        log(1 + 2 * a) / (2 * a) -
        (1 + 3 * a) / (1 + 2 * a)^2
    pairs_ = (
        water_iodine = hcat(mu[3], 4.93 .* decode_vec(d.mu_i_mass)),
        water_calcium = table((3, 5)),
        effects = hcat(3.0e4 ./ E.^3, compton),
    )
    at_keV = [argmin(abs.(E .- keV)) for keV in KEV]
    hu(B, rod) = begin
        solved(cm) = solve_counts(two, B, two * exp.(-cm), B \ cm)
        change = solved(7.15 .* mu[3] .+ 3.0 .* rod) .- solved(10.15 .* mu[3])
        [1000.0 * sum(B[e, :] .* change) / 3.0 / mu[3][e] for e in at_keV]
    end
    rods = [sum(RODS[q].f[m] .* mu[m] for m in 2:5) for q in 1:3]
    basis = map(B -> [hu(B, rod) for rod in rods], pairs_)
    true_hu = [[1000.0 * (rod[e] / mu[3][e] - 1.0) for e in at_keV] for rod in rods]
    # Noise of the keV image of one ray through 10 cm of water and 0.15 cm of calcium, in percent of its log-attenuation.
    pair = table((3, 5))
    low = limits(two .* (3.0e6 / sum(two)), pair, [10.0, 0.15])
    kev_noise = [
        100.0 *
            sqrt(sum(pair[e, m] * low.C[m, n] * pair[e, n] for m in 1:2, n in 1:2)) /
            sum(pair[e, :] .* [10.0, 0.15])
        for e in eachindex(E)
    ]
    linked(C) = C[1, 2] / sqrt(C[1, 1] * C[2, 2])
    layers = decode_mat18(d.dl_S)
    # The ray through both rods, read at 80 and 140 kVp and solved with only two basis materials. `miss` is the largest error of
    # its log-attenuation from 40 to 140 keV, in percent.
    through = table((3, 5, 4)) * [9.1, 0.15, 0.9]
    stand_in(m) = begin
        cm = solve_counts(two, table((3, m)), two * exp.(-through), [10.0, 0.15])
        error = 100.0 .* abs.((table((3, m)) * cm) ./ through .- 1.0)
        (; cm, miss = maximum(error[E .>= 40.0]))
    end
    (;
        E,
        swap,
        beam = P ./ sum(P),
        mu = (water = mu[3], fat = mu[2], contrast = mu[4], calcium = mu[5]),
        relative = [mu[m] ./ mu[3] for m in 2:5],
        fat = copy_of(2),
        contrast = copy_of(4),
        with_contrast = with_contrast.sd,
        scans,
        with_fat = with_fat.sd,
        perfect = perfect.sd,
        start_of_bin,
        response,
        basis,
        true_hu,
        kev_noise,
        two_for_three = (calcium = stand_in(5), contrast = stand_in(4)),
        map_noise = 100.0 .* low.sd ./ [10.0, 0.15],
        linked = (
            two_scans = linked(low.C),
            layers = linked(limits(layers .* (3.0e6 / sum(layers)), pair, [10.0, 0.15]).C),
        ),
    )
end;

# ╔═╡ 3c7d21f0-94be-4a6b-b1d5-08e2f6a7c951
let
    t = RAY_TESTS
    Markdown.parse(
        """
    The detector was ideal so far, and its second bin started exactly at the jump of iodine. Two tests now change one of these at a time.

    **Test 1: What if the second bin starts at another energy?**

    | Start of Bin 2 | $(join([@sprintf("%.1f keV", keV) for (keV, _) in t.start_of_bin], " | ")) |
    | :--- | :---: | :---: | :---: | :---: |
    | **Iodine noise (mg/mL)** | $(join([@sprintf("%.1f", v) for (_, v) in t.start_of_bin], " | ")) |

    The start at the jump, 33.2 keV, is the best of the four. Otherwise, one bin contains photons from both sides of the jump, and the jump is partly hidden.

    **Test 2: What if some photons are counted in the wrong bin?** A real detector only estimates the energy of a photon. If the estimate is too low, the photon can be counted one bin too low. We let this happen to 1 of every 10 photons in bins 2, 3, and 4. These are the photons behind the patient:

    | Bin | All Photons in the Right Bin | 1 of 10 Counted One Bin Too Low |
    | :--- | ---: | ---: |
    $(join(["| **$k** ($(("20 to 33.2", "33.2 to 50", "50 to 70", "70 to 140")[k]) keV) | $(commas(round(t.scans.counts[k]))) | $(commas(round(t.response.moved[k]))) |" for k in 1:4], "\n"))

    Bin 1 changes the most. The patient stops nearly all of its low-energy photons, so only $(commas(round(t.scans.counts[1]))) should be counted there. Now $(commas(round(0.1 * t.scans.counts[2]))) photons of bin 2 are added to them.

    We solve these counts twice, and the only difference is what the computer knows about the detector:

    | | Calcium (cm) | Iodine (mg/mL) | Iodine Noise (mg/mL) |
    | :--- | :---: | :---: | :---: |
    | **What the ray really crosses** | 0.15 | 12.0 | |
    | **The computer believes that every photon is in the right bin** | $(@sprintf("%.2f", t.response.ideal[2])) | $(@sprintf("%.1f", t.response.ideal[3])) | |
    | **The computer knows that 1 of 10 is one bin too low** | $(@sprintf("%.2f", t.response.known[2])) | $(@sprintf("%.1f", t.response.known[3])) | $(@sprintf("%.1f", t.response.sd_known[3])) |

    **If the wrong bins are ignored, the answer is wrong.** The calcium even becomes negative. The scan was corrected in the usual way, so that every bin is right when no patient is in the beam. This correction does not help enough, because the patient changes the spectrum.

    **If the wrong bins are known, the answer is right on average.** The spectrum ``S_k(E)`` in Eq. (3) then describes which photons are really counted in bin ``k``. The iodine noise still grows from $(@sprintf("%.1f", t.response.sd_ideal[3])) to $(@sprintf("%.1f", t.response.sd_known[3])) mg/mL, because neighboring bins now share some of their photons and are more alike.
    """,
    )
end

# ╔═╡ 74fe9ecf-b350-4b12-bd28-64d18c284917
let
    t = RAY_TESTS
    hu(b, q) = round(Int, b[q][1])
    found(b, q) = begin
        error = hu(b, q) - hu(t.true_hu, q)
        "$(hu(b, q)) HU (" *
            (error == 0 ? "right" : "$(abs(error)) too $(error > 0 ? "high" : "low")") *
            ")"
    end
    row(
        name,
        q,
    ) = "| **$name** | $(hu(t.true_hu, q)) HU | $(found(t.basis.water_iodine, q)) | $(found(t.basis.water_calcium, q)) |"
    Markdown.parse(
        """
    **What the bars show.** In step 2, the dark and the white bar have the same height in all four bins, so the detector cannot tell that patient A has lipid. In step 4, the bars of bins 1 and 2 differ by more than the noise, so the detector can tell that patient A has contrast.

    **How the swap was made.** In both patients, 3 million photons leave the tube. The lipid is `1.50 cm`, as in a rod of 3 cm that is half lipid. It takes the place of water, so `8.50 cm` of the `10 cm` of water are left. The contrast is `0.90 cm`, as in the iodine rod: 30% of 3 cm. In this case, `9.10 cm` of water are left. The water and calcium of patient B were chosen so that two of the four bins count the same photons. The other two bins are the test.

    **Why?** Without a K-edge in the diagnostic energy range, the attenuation of every material is nearly a sum of the same two curves, one for the photoelectric effect and one for Compton scatter ([Alvarez and Macovski, 1976](https://doi.org/10.1088/0031-9155/21/5/002)). The attenuation of lipid therefore changes with energy almost exactly like that of water with slightly less calcium, so the swap goes unnoticed. In numbers, solving one ray for lipid gives a standard deviation of `$(@sprintf("%.0f", t.with_fat[3])) cm`, although the ray contains only `1.5 cm` of lipid. For contrast, the error is `$(@sprintf("%.2f", t.with_contrast[3])) cm` for `0.90 cm`.

    **The rule.** Without a jump in the diagnostic energy range, energy generally separates **two** materials. Each K-edge inside the detected spectrum adds one more, if there are enough readings. [Taguchi and Iwanczyk (2013)](https://doi.org/10.1118/1.4820371) gave a related rule: the number of physical effects plus the number of heavy elements in the patient. More bins lower the noise, but they do not add a third material: the error of the lipid is still `$(@sprintf("%.0f", t.perfect[3])) cm` if the detector measures every photon energy exactly. Lipid therefore needs the constraint of Section 5.

    **Which two should we choose?** Two readings allow only two basis materials without a constraint. The patient contains more, so some materials are left out. What happens to a rod whose material is left out?

    We test this with the three rods of the patient. The third one is the fatty rod of Section 5.3, a mixture of lipid, water, and a little contrast. We scan each rod at 80 and 140 kVp and solve for two basis materials. From the two answers we calculate the CT number of the rod at 70 keV (Section 3.4), and we compare it with the true CT number:

    | Rod | True CT Number | If We Choose Water and Iodine | If We Choose Water and Calcium |
    | :--- | :---: | :---: | :---: |
    $(row("Calcium rod", 1))
    $(row("Iodine rod", 2))
    $(row("Fatty rod", 3))

    **Read one row at a time.** The calcium rod is right if calcium is one of the two basis materials. If we choose iodine instead, the CT number is $(hu(t.basis.water_iodine, 1) - hu(t.true_hu, 1)) HU too high. The iodine rod is right if iodine is one of the two. If we choose calcium instead, the CT number is $(hu(t.true_hu, 2) - hu(t.basis.water_calcium, 2)) HU too low. The fatty rod contains lipid, which is in neither pair, so both answers are slightly wrong.

    **The choice of the two materials decides which tissue is right.** The errors are small here, but they return later. Section 5.4 uses water and contrast, and its calcium is then too low.

    The original pair of Alvarez and Macovski is not two materials but two effects, the photoelectric effect and Compton scatter. It gives the same CT numbers as water and calcium, to the nearest HU.

    !!! info "Optional: How the CT Numbers Were Calculated"
        The scans have no noise. For each pair, two rays of the same length are solved: one through a 3 cm rod and one through water. The two path lengths of each ray are multiplied by the attenuation of their materials at 70 keV and added. The difference between the two rays is divided by 3 cm and by the attenuation of water, and multiplied by 1000.
    """,
    )
end

# ╔═╡ 38d6f727-cc35-4f8e-b6b3-04980166994a
# Can water and calcium replace a third material? Patient A contains it, and patient B does not. Steps 1 and 2: lipid. Steps 3 and 4: contrast.
# In steps 1 and 3, the beam crosses both patients (`u` from 0 to 1), and bins 3 and 4 agree. In steps 2 and 4, bins 1 and 2 are added.
function copy_scene(t, step_no::Int, u::Float64, layer::Symbol)
    H = 800
    fig, ax = beam_figure(H, layer)
    bins = (340.0, 580.0, 820.0, 1060.0)
    x_t, x0, px, x_d = 110.0, 150.0, 62.0, 850.0
    ground, high = 158.0, 150.0
    if layer === :base
        put_text!(ax, 20.0, 130.0, "Photons", FIG_STYLE.text, 27; left = true)
        put_text!(
            ax,
            176.0,
            ground + high,
            "A = 100%",
            FIG_STYLE.subtitle,
            23;
            bold = false,
        )
        put_text!(ax, 200.0, ground, "0%", FIG_STYLE.subtitle, 23; bold = false)
        put_text!(
            ax,
            600.0,
            16.0,
            "Each bin is drawn relative to patient A. Counts are the same if they differ by less than their noise (√count).",
            FIG_STYLE.subtitle,
            21;
            bold = false,
        )
        lines!(
            ax,
            [235.0, 1170.0],
            [ground + high, ground + high];
            color = FIG_STYLE.muted,
            linewidth = 2,
        )
        lines!(
            ax,
            [235.0, 1170.0],
            [ground, ground];
            color = FIG_STYLE.spine,
            linewidth = 3,
        )
        for (x, name, range) in zip(
                bins,
                ("Bin 1", "Bin 2", "Bin 3", "Bin 4"),
                ("20–33", "33–50", "50–70", "70–140"),
            )
            put_text!(ax, x, 134.0, "$name: $range keV", FIG_STYLE.subtitle, 23)
        end
        put_text!(ax, 20.0, 92.0, "Patient A", FIG_STYLE.text, 26; left = true)
        put_text!(ax, 20.0, 54.0, "Patient B", FIG_STYLE.text, 26; left = true)
        return fig
    end
    s = t.swap[step_no < 3 ? 1 : 2]
    what = s.name === :fat ? "Lipid" : "Contrast"
    col = s.name === :fat ? blend(FIG_STYLE.fat, "#000000", 0.35) : FIG_STYLE.iodine
    if layer === :still
        put_headline!(
            ax,
            Float64(H),
            (
                "1. Swap the Lipid for Water and Calcium",
                "2. The Detector Cannot Tell",
                "3. Swap the Contrast in the Same Way",
                "4. Now the Detector Can Tell",
            )[step_no],
            (
                "Patient B has no lipid. Its water and calcium are set so that bins 3 and 4 agree.",
                "Bins 1 and 2 agree as well. Nothing in the four counts says that patient A has lipid.",
                "Patient B has no contrast. Its water and calcium are set so that bins 3 and 4 agree.",
                "The iodine in the contrast jumps at 33.2 keV. No path of water and calcium agrees in all four bins.",
            )[step_no],
            step_no,
            4,
        )
        return fig
    end
    # the share of all photons that is left after `cm` centimeters of the blocks
    left_after(parts) = cm -> begin
        path = zeros(length(t.beam))
        for (len, m) in parts
            path .+= clamp(cm, 0.0, len) .* getfield(t.mu, m)
            cm -= len
        end
        sum(t.beam .* exp.(-path))
    end
    go = isodd(step_no) ? u : 1.0
    for (y, parts, name, line) in (
            (612.0, s.with, "Patient A", "With " * what),
            (448.0, s.without, "Patient B", "Without " * what),
        )
        put_tube!(ax, 20.0, x_t, y - 42.0, y + 42.0, "")
        put_text!(ax, 65.0, y + 13.0, "Tube", "#ffffff", 23)
        put_text!(ax, 65.0, y - 15.0, "140 kVp", "#ffffff", 20)
        put_beams!(
            ax,
            [(left_after(parts), x_t + go * (x_d - x_t), y, 32.0, FIG_STYLE.gray_dark)],
            parts,
            x_t,
            x0,
            px,
            x_d,
            y - 42.0,
            y + 42.0;
            wall = 30.0,
        )
        x = x0
        for (cm, m) in parts
            mid = x + 0.5 * px * cm
            x += px * cm
            label = @sprintf("%.2f cm ", cm)
            if m === :calcium
                put_text!(ax, x - 58.0, y - 62.0, label * "Calcium", FIG_STYLE.calcium, 25)
            else
                put_text!(
                    ax,
                    mid + 14.0,
                    y + 77.0,
                    label * (m === :water ? "Water" : what),
                    m === :water ? FIG_STYLE.water : col,
                    25,
                )
            end
        end
        put_text!(ax, 930.0, y + 22.0, name, FIG_STYLE.text, 29; left = true)
        put_text!(ax, 930.0, y - 14.0, line, FIG_STYLE.text, 26; left = true, bold = false)
    end
    grow = isodd(step_no) ? 0.0 : u
    for k in 1:4
        share = k > 2 ? (go < 1.0 ? 0.0 : 1.0) : grow
        share > 0.0 || continue
        a, b = s.photons[1][k], s.photons[2][k]
        for (side, v, fill) in ((-1, 1.0, FIG_STYLE.gray_dark), (1, b / a, "#ffffff"))
            x = bins[k] + 36.0 * side
            poly!(
                ax,
                box_pts(x - 32.0, x + 32.0, ground, ground + high * v * share);
                color = fill,
                strokecolor = FIG_STYLE.gray_dark,
                strokewidth = 4,
            )
            share < 1.0 && continue
            put_text!(
                ax,
                x,
                ground + (high * v < 50.0 ? high * v + 20.0 : 24.0),
                side < 0 ? "A" : "B",
                side < 0 ? "#ffffff" : FIG_STYLE.text,
                26,
            )
        end
        share < 1.0 && continue
        put_text!(ax, bins[k], 92.0, commas(round(a)), FIG_STYLE.text, 27)
        put_text!(ax, bins[k], 54.0, commas(round(b)), FIG_STYLE.text, 27)
        # the same: closer than the noise of the count
        same = abs(b - a) < sqrt(a)
        put_text!(
            ax,
            bins[k],
            ground + high + (same ? 20.0 : 44.0),
            same ? "Same" : "Different",
            same ? FIG_STYLE.text : FIG_STYLE.iodine,
            26,
        )
        same ||
            put_text!(
                ax,
                bins[k],
                ground + high + 18.0,
                @sprintf("%.0f× the Noise", abs(b - a) / sqrt(a)),
                FIG_STYLE.iodine,
                22,
            )
    end
    return fig
end

# ╔═╡ f7e9fe50-aa15-44a9-94ab-778bd975a1f9
let
    t = RAY_TESTS
    frames = Figure[]
    ticks = Vector{Int}[]
    for (step_no, n, hold) in ((1, 14, 34), (2, 7, 50), (3, 14, 34), (4, 7, 60))
        push!(frames, copy_scene(t, step_no, 1.0, :still))
        still = length(frames)
        for i in 1:n
            push!(frames, copy_scene(t, step_no, i / n, :moving))
            push!(ticks, [still, length(frames)])
        end
        append!(ticks, fill([still, length(frames)], hold))
    end
    LoopingFigure(copy_scene(t, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 38528273-42ef-4125-a754-2033727caf5d
# The error of every method, in percent of the true value. One step per scan.
function errors_scene(t, step_no::Int, layer::Symbol)
    H = 800
    fig, ax = beam_figure(H, layer)
    scans = (
        (
            :usual,
            "The Usual Scan",
            "With two energies, most errors are small. Single energy assigns the calcium to contrast.",
        ),
        (
            :few_photons,
            "Twenty Times Fewer Photons",
            "The noise becomes false lipid, most of all in the first two rows.",
        ),
        (
            :harder_beam,
            "A Harder Beam",
            "1 mm of aluminum that is not in the models. The lipid of one step is then too low.",
        ),
        (
            :moved,
            "The Patient Moved 1 mm",
            "Between the two readings. One step explains every photon, so the movement appears as a lipid error.",
        ),
        (
            :more_material,
            "More Contrast and Calcium",
            "Without the full spectrum, a third of the contrast is missing.",
        ),
        (
            :new_setting,
            "A New Scanner Setting",
            "140 kVp without tin. The equations use the new spectrum. The network was not trained for it.",
        ),
        (
            :scatter,
            "Scattered Photons",
            "5% extra photons. The patient seems to attenuate less, so calcium falls and false lipid rises.",
        ),
        (
            :count_loss,
            "Lost Counts",
            "The open beam loses 5% of its photons. Dividing by it makes rays behind the patient too bright.",
        ),
        (
            :drift,
            "A Slow Movement",
            "The patient moves 1 mm during one rotation. Both readings move together, so the averages stay.",
        ),
    )
    groups = (
        ("Contrast", :contrast, 0.3, 4),
        ("Calcium", :calcium, 0.05, 5),
        ("Lipid", :fat, 0.5, 2),
        ("False Lipid in Water", :false_fat, 1.0, 2),
    )
    names = ("Projection Domain", "Image Domain", "One Step", "Network", "Single Energy")
    mid(g) = (292.0, 540.0, 788.0, 1008.0)[g] # the zero line of each plot
    row(n) = 540.0 - 92.0 * (n - 1)
    half = 90.0 # pixels for an error of 100%
    center(g) = g < 4 ? mid(g) : mid(g) + 0.5 * half
    if layer === :base
        for (g, (title, _, _, m)) in enumerate(groups)
            put_text!(ax, center(g), 645.0, title, MIX.colors[m], 27)
            put_text!(
                ax,
                center(g),
                610.0,
                g < 4 ? "Error in % of the True Value" : "in % of the Volume",
                FIG_STYLE.text,
                18;
                bold = false,
            )
            for x in (g < 4 ? (-1.0, 0.0, 1.0) : (0.0, 1.0))
                lines!(
                    ax,
                    [mid(g) + half * x, mid(g) + half * x],
                    [120.0, 590.0];
                    color = x == 0.0 ? FIG_STYLE.text : FIG_STYLE.gray_light,
                    linewidth = x == 0.0 ? 3 : 2,
                )
                put_text!(
                    ax,
                    mid(g) + half * x,
                    98.0,
                    ("−100", "0", "+100")[Int(x) + 2],
                    FIG_STYLE.text,
                    19;
                    bold = false,
                )
            end
        end
        for (n, name) in enumerate(names)
            words = split(name)
            for (k, word) in enumerate(words)
                y = row(n) + 15.0 * (length(words) - 1) - 30.0 * (k - 1)
                put_text!(ax, 15.0, y, word, FIG_STYLE.text, 25; left = true)
            end
        end
        put_text!(
            ax,
            600.0,
            40.0,
            "Average of six scans with different noise. No bar means no error.",
            FIG_STYLE.text,
            24;
            bold = false,
        )
        return fig
    end
    (scan, title, line) = scans[step_no]
    for (g, (_, what, truth, m)) in enumerate(groups), n in 1:5
        v = getfield(getfield(t, scan)[n], what)[2]
        true_ = what === :false_fat ?
            0.0 :
            step_no == 5 && m == 4 ? 0.75 : step_no == 5 && m == 5 ? 0.2 : truth
        error_ = 100.0 * (v - true_) / (what === :false_fat ? 1.0 : true_)
        whole = round(Int, error_)
        x = mid(g) + half * clamp(error_, -100.0, 100.0) / 100.0
        poly!(
            ax,
            box_pts(min(x, mid(g)), max(x, mid(g)), row(n) - 21.0, row(n) + 21.0);
            color = MIX.colors[m],
            strokewidth = 0,
        )
        # a bar that is longer than the scale ends in a point
        error_ < -100.0 &&
            poly!(
                ax,
                [(x + 1.0, row(n) - 21.0), (x - 14.0, row(n)), (x + 1.0, row(n) + 21.0)];
                color = MIX.colors[m],
                strokewidth = 0,
            )
        # the number stands at the end of a short bar and inside a long one
        inside = abs(error_) > 45.0
        put_text!(
            ax,
            inside ? 0.5 * (x + mid(g)) : x + (whole < 0 ? -25.0 : 25.0),
            row(n),
            whole == 0 ? "0" : (whole > 0 ? "+" : "−") * string(abs(whole)),
            inside && m != 2 ? "#ffffff" : FIG_STYLE.text,
            21,
        )
    end
    put_headline!(ax, Float64(H), string(step_no) * ". " * title, line, step_no, 9)
    return fig
end

# ╔═╡ 70f7f3ec-35e4-44dc-9e87-876fa2a82ca6
let
    frames = [errors_scene(COMPARISON_REPEATS.table, k, :still) for k in 1:9]
    LoopingFigure(
        errors_scene(COMPARISON_REPEATS.table, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:9 for _ in 1:5],
    )
end

# ╔═╡ 1c2ff9d2-b1c5-48b1-93e6-0dee2463644c
# How sharp is the edge of the calcium rod before and after the rule of the neighbors (Eq. 16)? The width is the distance over which the calcium
# rises from 10% to 90%, from the best-fitting blurred edge. A plain blur with the same noise is the comparison. The test is repeated with a faint
# rod of 0.3% calcium, and with the edge weight of the paper (0.1).
EDGE_TEST = let
    s = SEC5
    distance(I) = hypot(voxel_cm(I[1]) - RODS[1].x, voxel_cm(I[2]) - RODS[1].y)
    ring = [
        I
        for I in CartesianIndices((N_G, N_G))
        if 0.7 < distance(I) < 2.2 && hypot(voxel_cm(I[1]), voxel_cm(I[2])) < 4.7
    ]
    # The rising part of a blurred edge (a logistic curve, whose 10% to 90% width is 4.394 times `w`).
    function width(M)
        best, low = 0.0, Inf
        for w in 0.01:0.002:0.8, r in 1.4:0.02:1.6
            g = [1.0 / (1.0 + exp((distance(I) - r) / w)) for I in ring]
            A = hcat(g, ones(length(g)))
            v = [M[I] for I in ring]
            z = sum(abs2, A * (A \ v) .- v)
            z < low && ((best, low) = (w, z))
        end
        return 10.0 * 4.394 * best # mm
    end
    noise(M) = spread(M, s.in_water)[2]
    function blur(M, w)
        k = [exp(-0.5 * (a^2 + b^2) / w^2) for a in -4:4, b in -4:4]
        k ./= sum(k)
        return [
            sum(
                k[a + 5, b + 5] * M[clamp(i + a, 1, N_G), clamp(j + b, 1, N_G)]
                for a in -4:4, b in -4:4
            )
            for i in 1:N_G, j in 1:N_G
        ]
    end
    # The widths and the noise of one calcium map: solved directly, with neighbors, and with a plain blur.
    function compare(niu)
        direct, last_ = first(niu)[:, :, 2], last(niu)[:, :, 2]
        w = argmin(w -> abs(noise(blur(direct, w)) - noise(last_)), 0.3:0.02:2.5)
        plain = blur(direct, w)
        return (;
            direct = (width = width(direct), noise = noise(direct)),
            neighbors = (width = width(last_), noise = noise(last_)),
            blur = (width = width(plain), noise = noise(plain)),
        )
    end
    rounds = length(s.niu) - 1
    faint_rod = (x = RODS[1].x, y = RODS[1].y, f = (0.0, 0.0, 0.997, 0.0, 0.003))
    faint = two_images(SEC3B_DATA, 1; rods = (faint_rod,))
    hu(im) = spread(im[1], s.rods[1])[1] -
        spread(im[1], s.in_water)[1] # rod minus water at 80 kVp
    (;
        compare(s.niu)...,
        faint = compare(niu_two(faint, s.V, 3, 5, 1.0e4, rounds)),
        hu = (hu(s.im[1]), hu(faint)),
        limit = 4.5 *
            sqrt(image_noise(
                s.im[1];
                linked = false,
            )[1, 1]), # faintest edge that is detected, in HU
        paper_weight = width(last(niu_two(
            s.im[1],
            s.V,
            3,
            5,
            1.0e4,
            rounds;
            low = 0.1,
        ))[:, :, 2]),
    )
end;

# ╔═╡ 323485ff-8e9b-413f-a31d-996d19c1c9fc
let
    e = EDGE_TEST
    mm(x) = @sprintf("%.1f mm", x.width)
    row(name, x) = "| **$name** | $(mm(x.direct)) | $(mm(x.neighbors)) | $(mm(x.blur)) |"
    Markdown.parse(
        """
    **How much sharpness is lost?** A map with little noise is not useful if a small plaque disappears in the blur. We measure over which distance the calcium rises at the edge of the rod (from 10% to 90%). A larger distance means more blur. The test uses the calcium rod of the patient, and then the same rod with much less calcium:

    | Width of the Edge | Direct Solution | With Neighbors (Eq. 16) | Plain Blur With the Same Noise |
    | :--- | :---: | :---: | :---: |
    $(row(@sprintf("Calcium rod, 5%% calcium (%.0f HU at 80 kVp)", e.hu[1]), e))
    $(row(@sprintf("Faint rod, 0.3%% calcium (%.0f HU at 80 kVp)", e.hu[2]), e.faint))

    In the patient with the calcium rod, the calcium noise in water falls from $(@sprintf("%.4f", e.direct.noise)) to $(@sprintf("%.4f", e.neighbors.noise)), both with neighbors and with the plain blur.

    **The strong edge stays, and the faint edge is blurred.** The calcium rod differs from water by much more than the noise, so its edge is detected and the neighbors across it hardly count. Most of the edge of the faint rod is not detected, so its voxels are mixed with the water around them. It is still sharper than after a plain blur.

    **Where is the limit?** To keep noise from looking like an edge, the program first averages 3 by 3 voxels. It marks an edge when two neighboring averages differ by more than 1.5 times the noise of one voxel. The averaging spreads a sharp step over three voxels, so two neighboring averages differ by only a third of the step. The step itself must therefore be larger than about 4.5 times the noise of one voxel, which is about $(@sprintf("%.0f", e.limit)) HU at 80 kVp here. A small structure with less contrast than this can become wider and fainter, or disappear. This is important for small plaques and faint lesions, so a noise value alone does not show that a map is good.
    """,
    )
end

# ╔═╡ ffc05890-129f-4194-a1dd-533730d89cce
# Animation 1.2: from the patient to the photon counts, and the routes from the photon counts to an estimate of the patient. Each step
# has three pictures (`:still`) and two arrows that grow with `u` (`:moving`).
function routes_scene(p, c, step_no::Int, u::Float64, layer::Symbol; columns = 1:3)
    H, mid_y = 560, 290.0
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    kinds = (
        (:patient, :counts, :maps),
        (:counts, :lengths, :two_maps),
        (:counts, :images, :maps),
        (:counts, :loop, :maps),
        (:images, :network, :maps),
        (:count, :image, :maps),
    )[step_no]
    mids = kinds[1] === :patient ? (148.0, 598.0, 1040.0) : (130.0, 580.0, 1040.0)
    # the space of a picture to the left and to the right of its middle
    room = Dict(
        :patient => (135.0, 163.0),
        :counts => (100.0, 140.0),
        :count => (100.0, 112.0),
        :lengths => (100.0, 140.0),
        :images => (110.0, 150.0),
        :image => (110.0, 122.0),
        :loop => (125.0, 125.0),
        :network => (122.0, 122.0),
        :maps => (152.0, 156.0),
        :two_maps => (92.0, 98.0),
    )
    if layer === :moving
        words = (
            (("Scan at", "Two Energies"), ("Estimate", "")),
            (("Solve", "Each Ray"), ("Reconstruct", "")),
            (("Reconstruct", ""), ("Solve", "Each Voxel")),
            (("Start", ""), ("Stop", "")),
            (("Input", ""), ("Solve", "Each Voxel")),
            (("Reconstruct", ""), ("Solve With", "Assumptions")),
        )[step_no]
        for k in 1:2
            v = clamp(2.0 * u - (k - 1), 0.0, 1.0)
            v < 0.25 && continue
            xa = mids[k] + room[kinds[k]][2] + 12.0
            xb = mids[k + 1] - room[kinds[k + 1]][1] - 12.0
            put_arrow!(ax, xa, mid_y, xa + v * (xb - xa), mid_y, FIG_STYLE.gray_dark)
            v < 1.0 && continue
            for (line, word) in enumerate(words[k])
                put_text!(
                    ax,
                    0.5 * (xa + xb),
                    mid_y + (words[k][2] == "" ? 32.0 : 98.0 - 33.0 * line),
                    word,
                    FIG_STYLE.text,
                    24,
                )
            end
        end
        return fig
    end
    1 in columns &&
        put_headline!(
            ax,
            Float64(H),
            (
                "1. The Patient and the Estimated Maps",
                "2. Projection Domain: Solve, Then Reconstruct",
                "3. Image Domain: Reconstruct, Then Solve",
                "4. One Step: Both at the Same Time",
                "5. Learning-Based: A Network Replaces a Step",
                "6. Single Energy: One Reading and Constraints",
            )[step_no],
            (
                "Real tissue is complex. The maps describe it with only a few basis materials.",
                "Two counts of a ray give two path lengths, and each one gets its own map (Section 4).",
                "The counts of each reading give one CT image. Each voxel is then solved (Section 5).",
                "The maps are corrected until they explain all photon counts (Section 6).",
                "A network can solve rays, solve voxels, or join one step. Here, it solves the voxels (Section 7).",
                "One reading is less information, so constraints must choose. Here, they miss the calcium (Section 8).",
            )[step_no],
            step_no,
            6,
        )
    stage = (1200, H)
    # one card behind the other, the first one in front
    function cards(mid, w, tall, pictures)
        for (q, (M, map_, range)) in reverse(collect(enumerate(pictures)))
            put_card!(
                fig,
                round(Int, mid - 0.5 * w) + 28 * (q - 1),
                round(Int, mid_y - 0.5 * tall) + 22 * (q - 1),
                w,
                M,
                map_,
                range;
                stage,
                tall,
            )
        end
    end
    # small maps, each with the name of its material above it
    function small_maps(mid, w, columns, pictures)
        tall = round(Int, w * 340 / 512)
        rows = cld(length(pictures), columns)
        for (q, (name, M, col, range)) in enumerate(pictures)
            x = round(Int, mid - 0.5 * columns * (w + 12)) +
                6 +
                (w + 12) * ((q - 1) % columns)
            y = round(Int, mid_y + 0.5 * rows * (tall + 42)) - (tall + 42) * cld(q, columns)
            put_card!(
                fig,
                x,
                y,
                w,
                M,
                MAP_COLORS[col],
                range;
                stage,
                tall,
                depth = (6.0, 4.0),
            )
            top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
            put_text!(
                top,
                x + 0.5 * w,
                y + tall + 18.0,
                name,
                col == FIG_STYLE.fat ? blend(col, "#000000", 0.35) : col,
                21,
            )
        end
    end
    lows, highs = MAP_COLORS[FIG_STYLE.ray], MAP_COLORS[FIG_STYLE.high]
    names = Dict(
        :patient => ("Patient", "Real Tissue"),
        :counts => ("Photon Counts", "Two Readings"),
        :count => ("Photon Counts", "One Reading"),
        :lengths => ("Path Lengths", "Water and Iodine"),
        :images => ("CT Images", "80 and 140 kVp"),
        :image => ("CT Image", "80 kVp Only"),
        :loop => ("Repeat", "Many Times"),
        :network => ("Network", "Trained With Examples"),
        :maps => ("Material Maps", "An Estimate"),
        :two_maps => ("Material Maps", "An Estimate"),
    )
    for (mid, kind) in zip(mids[columns], kinds[columns])
        if kind === :patient
            put_body!(fig, c, round(Int, mid) - 135, round(Int, mid_y) - 90, 270, stage)
        elseif kind in (:counts, :count)
            # a logarithmic scale, so that the shadow of the patient is visible
            both = ((p.counts[1], lows, (3.0, 6.8)), (p.counts[2], highs, (3.0, 6.8)))
            cards(mid, 200, 200, both[1:(kind === :counts ? 2 : 1)])
        elseif kind === :lengths
            cards(
                mid,
                200,
                200,
                (
                    (p.lengths[1], MAP_COLORS[FIG_STYLE.water], (0.0, 36.0)),
                    (p.lengths[2], MAP_COLORS[FIG_STYLE.iodine], (0.0, 0.025)),
                ),
            )
        elseif kind in (:images, :image)
            both = map(M -> (M, GRAY, (-200.0, 600.0)), p.images)
            cards(mid, 220, 146, both[1:(kind === :images ? 2 : 1)])
        elseif kind === :two_maps
            small_maps(
                mid,
                160,
                1,
                (
                    ("Water", p.water, FIG_STYLE.water, (0.0, 1.1)),
                    ("Iodine", p.iodine, FIG_STYLE.iodine, (0.0, 0.003)),
                ),
            )
        elseif kind === :maps
            F = p.maps[step_no]
            small_maps(
                mid,
                146,
                2,
                (
                    ("Soft Tissue", F[:, :, 3], MIX.colors[3], (0.0, 1.0)),
                    ("Lipid", F[:, :, 2], MIX.colors[2], (0.0, 1.0)),
                    ("Contrast", F[:, :, 4], MIX.colors[4], (0.0, 0.3)),
                    ("Calcium", F[:, :, 5], MIX.colors[5], (0.0, 0.12)),
                ),
            )
            if step_no == 6
                # one reading gave all bright voxels to the contrast agent
                top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
                put_text!(top, mid + 79.0, mid_y - 90.5, "None Found", "#ffffff", 22)
            end
        elseif kind === :network
            put_network!(ax, mid - 105.0, mid + 105.0, mid_y - 105.0, mid_y + 105.0)
        else
            for (a0, a1) in ((160.0, 20.0), (-20.0, -160.0))
                # two arrows around the three words
                arc = [
                    (mid + 112.0 * cosd(a), mid_y + 112.0 * sind(a))
                    for a in range(a0, a1; length = 31)
                ]
                lines!(
                    ax,
                    first.(arc),
                    last.(arc);
                    color = FIG_STYLE.gray_dark,
                    linewidth = 7,
                )
                tip, d = arc[end], sign(a1 - a0)
                fwd = (-d * sind(a1), d * cosd(a1))
                side = (cosd(a1), sind(a1))
                poly!(
                    ax,
                    [tip .+ 26.0 .* fwd, tip .+ 14.0 .* side, tip .- 14.0 .* side];
                    color = FIG_STYLE.gray_dark,
                    strokewidth = 0,
                )
            end
            for (q, word) in enumerate(("Predict", "Compare", "Correct"))
                put_text!(ax, mid, mid_y + 42.0 - 42.0 * (q - 1), word, FIG_STYLE.text, 28)
            end
        end
        put_text!(ax, mid, 108.0, names[kind][1], FIG_STYLE.text, 30)
        put_text!(ax, mid, 73.0, names[kind][2], FIG_STYLE.subtitle, 25)
    end
    return fig
end

# ╔═╡ 84da319f-d1b0-4983-930b-7adc0da87e5c
let
    p, frames, ticks = ROUTE_PICTURES, Figure[], Vector{Int}[]
    for k in 1:6
        # each picture appears when its arrow arrives
        for q in 1:3
            push!(frames, routes_scene(p, CHEST, k, 1.0, :still; columns = q:q))
        end
        still = length(frames) - 2
        for u in 0.1:0.1:1.0
            push!(frames, routes_scene(p, CHEST, k, u, :moving))
            seen = u < 0.45 ? 0 : u < 0.95 ? 1 : 2
            push!(ticks, [still:(still + seen); length(frames)])
        end
        append!(ticks, [last(ticks) for _ in 1:20])
    end
    LoopingFigure(routes_scene(p, CHEST, 1, 0.0, :base), frames, 10.0, ticks)
end

# ╔═╡ 58321a68-3f73-4688-8f87-128b60164728
md"""
### The Chest and the Literature Search
"""

# ╔═╡ c22efec4-87c7-4b83-b788-542b7879ed01
# The chest slice, or a part of it (columns rx, rows ry), at a fixed place.
function put_slice!(fig::Figure, l, b, w, M, rx, ry, map_, range)
    im_ax = stage_axis(
        fig,
        l,
        l + w,
        b,
        round(Int, b + w * length(ry) / length(rx)),
        (first(rx) - 0.5, last(rx) + 0.5),
        (first(ry) - 0.5, last(ry) + 0.5),
    )
    heatmap!(
        im_ax,
        Float64.(rx),
        Float64.(ry),
        M[rx, ry];
        colormap = map_,
        colorrange = range,
        interpolate = true,
    )
    return nothing
end

# ╔═╡ e9c1d824-0127-4b68-9318-4b64e6129103
# Lipid, contrast, and calcium maps of the chest for two methods. `runs` holds (maps, name) of each.
function put_chest_rows!(fig::Figure, ax::Axis, c, runs)
    w = 376
    rx, ry = axes(c.label, 1), axes(c.label, 2)
    z = w / length(rx)
    # the part that `put_aorta!` enlarges
    i0 = argmin(abs.(c.x_cm.(rx) .- c.place[1])) - 0.5
    j0 = argmin(abs.(c.y_cm.(ry) .- c.place[2])) - 0.5
    for (row, (F, name)) in enumerate(runs), (q, (m, top)) in enumerate((
            (2, 1.0),
            (4, 0.3),
            (5, 0.12),
        ))
        x, y = 15 + 397 * (q - 1), (405, 65)[row]
        put_slice!(fig, x, y, w, F[:, :, m], rx, ry, MAP_COLORS[MIX.colors[m]], (0.0, top))
        put_map_name!(
            ax,
            x,
            y + 270,
            w,
            "$name: $(MIX.names[m])",
            MIX.colors[m],
            "0",
            top == 1.0 ? "1" : string(top);
            fs = 24,
        )
        l, r, b, t = x + z * (i0 - 21),
            x + z * (i0 + 22),
            y + z * (j0 - 21),
            y + z * (j0 + 22)
        m == 2 && continue # only the contrast and calcium maps are enlarged
        top = stage_axis(fig, 0, 1200, 0, 800, (0.0, 1200.0), (0.0, 800.0))
        put_mark!(top, [(l, b), (r, b), (r, t), (l, t), (l, b)])
    end
    return nothing
end

# ╔═╡ e6b2d9c4-1a7f-43f8-8c56-0d9e5b3a2f71
# The words "Blood" and "Plaque" in an enlarged image of the aorta, each with a thin line to its place. The words stand on the lung, which is
# black in a CT image and in a map. `spot` is the lower left corner of the image.
function put_vessel_names!(
    ax::Axis,
    c,
    spot,
    tile,
    rx,
    ry;
    only = ("Blood", "Plaque"),
    fontsize::Int = 23,
)
    z = tile / length(rx)
    for (name, v, tx, ty, sx, sy) in (
            ("Blood", c.aorta, 0.76, 0.87, -0.1, -0.06),
            ("Plaque", c.plaque, 0.77, 0.13, -0.05, 0.07),
        )
        name in only || continue
        x = spot[1] + z * (sum(I[1] for I in v) / length(v) - first(rx) + 0.5)
        y = spot[2] + z * (sum(I[2] for I in v) / length(v) - first(ry) + 0.5)
        a, b = spot[1] + tx * tile, spot[2] + ty * tile
        put_pointer!(ax, a + sx * tile, b + sy * tile, x, y)
        put_text!(ax, a, b, name, "#ffffff", fontsize)
    end
    return nothing
end

# ╔═╡ fb64cce0-0151-40ca-833d-e5022d425970
# The aorta and its plaque, enlarged, for two methods, and the average values as bars.
function put_aorta!(fig::Figure, ax::Axis, c, runs)
    half = 21
    i0 = argmin(abs.(c.x_cm.(axes(c.label, 1)) .- c.place[1]))
    j0 = argmin(abs.(c.y_cm.(axes(c.label, 2)) .- c.place[2]))
    for (row, (F, name)) in enumerate(runs), (q, (m, top)) in enumerate((
            (4, 0.3),
            (5, 0.06),
        ))
        x, y = 15 + 318 * (q - 1), (353, 35)[row]
        cols, rows = (i0 - half):(i0 + half), (j0 - half):(j0 + half)
        colors = MAP_COLORS[MIX.colors[m]]
        put_slice!(fig, x, y, 310, F[:, :, m], cols, rows, colors, (0.0, top))
        row == 1 &&
            put_map_name!(
                ax,
                x,
                y + 332,
                296,
                MIX.names[m],
                MIX.colors[m],
                "0",
                string(top),
            )
        over = stage_axis(fig, 0, 1200, 0, 800, (0.0, 1200.0), (0.0, 800.0))
        put_text!(over, x + 12.0, y + 288.0, name, "#ffffff", 25; left = true)
        put_vessel_names!(over, c, (x, y), 310, cols, rows)
        if m == 5
            put_pointer!(over, x + 66.0, y + 28.0, x + 125.0, y + 45.0)
            put_text!(over, x + 38.0, y + 24.0, "Bone", "#ffffff", 22)
        end
    end
    for (g, (title, m, voxels, truth, top)) in enumerate((
            ("Contrast in the Blood", 4, c.aorta, 0.3, 0.35),
            ("Calcium in the Plaque", 5, c.plaque, 0.05, 0.06),
            ("False Calcium in the Blood", 5, c.aorta, 0.0, 0.06),
        ))
        y = 668.0 - 226.0 * (g - 1)
        put_text!(ax, 680.0, y, title, MIX.colors[m], 28; left = true)
        lines!(
            ax,
            [835.0, 835.0],
            [y - 158.0, y - 26.0];
            color = FIG_STYLE.spine,
            linewidth = 2,
        )
        for (row, (name, v)) in enumerate((
                (runs[1][2], spread(runs[1][1][:, :, m], voxels)[1]),
                (runs[2][2], spread(runs[2][1][:, :, m], voxels)[1]),
                ("True", truth),
            ))
            yy = y - 46.0 * row
            put_text!(ax, 680.0, yy, name, FIG_STYLE.text, 25; left = true, bold = false)
            v > 0.0 &&
                poly!(
                    ax,
                    box_pts(836.0, 838.0 + 250.0 * v / top, yy - 15.0, yy + 15.0);
                    color = row == 3 ? FIG_STYLE.answer : MIX.colors[m],
                    strokewidth = 0,
                )
            put_text!(
                ax,
                848.0 + 250.0 * v / top,
                yy,
                m == 4 ? @sprintf("%.2f", v) : @sprintf("%.3f", v),
                FIG_STYLE.text,
                25;
                left = true,
            )
        end
    end
    return nothing
end

# ╔═╡ d3387571-b8ef-4c2c-9827-14c2522030eb
# The chest in one step. Step 1: the start and the last round. Step 2: the aorta, enlarged, with the values.
function one_step_chest_scene(c, o, step_no::Int, layer::Symbol)
    H = 800
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    runs = ((o.start, "Start"), (o.maps, "One Step"))
    if step_no == 1
        put_chest_rows!(fig, ax, c, runs)
    else
        put_aorta!(fig, ax, c, runs)
    end
    put_headline!(
        ax,
        Float64(H),
        ("1. A Chest Scan, Before and After", "2. The Aorta and Its Plaque")[step_no],
        (
            @sprintf(
                "Top: the list of Section 5 on the kVp images. Bottom: after %d iterations. The square is enlarged next.",
                o.rounds,
            ),
            "The contrast is close to its true value, and the plaque stays separate from it.",
        )[step_no],
        step_no,
        2,
    )
    return fig
end

# ╔═╡ c2d163ee-11be-4740-a0cb-bdbf6e51cb5b
let
    frames = [one_step_chest_scene(CHEST, ONE_STEP_CHEST, k, :still) for k in 1:2]
    LoopingFigure(
        one_step_chest_scene(CHEST, ONE_STEP_CHEST, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:2 for _ in 1:7],
    )
end

# ╔═╡ 009b01d3-536b-4473-87d7-4f85cc3bfcb7
# The chest. Step 1: the drawings used for the training. Step 2: the maps of the network and those of Section 6. Step 3: the
# aorta, enlarged.
function learn_chest_scene(c, one, o, step_no::Int, layer::Symbol)
    H = 800
    fig, ax = beam_figure(H, layer)
    layer === :base && return fig
    runs = ((one.maps, "One Step"), (o.maps, "Network"))
    if step_no == 1
        for (n, F) in enumerate(o.samples)
            x = 20 + 397 * (n - 1)
            put_image!(fig, x, 200, 366, mix_picture(F), MIX_SHADES, (1.0, 32.0))
            put_text!(ax, x + 183.0, 165.0, "Synthetic Image $n", FIG_STYLE.text, 28)
        end
        put_map_key!(ax, 20.0, H - 118.0; line = "", water = "Soft Tissue", lung = true)
        put_text!(
            ax,
            600.0,
            105.0,
            "A darker color means less of the material. None of the images shows a patient.",
            FIG_STYLE.text,
            26;
            bold = false,
        )
    elseif step_no == 2
        put_chest_rows!(fig, ax, c, runs)
    else
        put_aorta!(fig, ax, c, runs)
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Synthetic Training Data",
            "2. Application to a Chest",
            "3. The Aorta and Its Plaque",
        )[step_no],
        (
            "$(o.drawings) synthetic images of random ellipses, with calculated CT numbers and the noise of the scanner.",
            "Top: one step (Section 6). Bottom: the network. The square is enlarged next.",
            "The plaque stays separate. The contrast is too low, because the training had no beam hardening.",
        )[step_no],
        step_no,
        3,
    )
    return fig
end

# ╔═╡ 18c55696-d890-45b2-b40e-c53f52192209
let
    frames = [
        learn_chest_scene(CHEST, ONE_STEP_CHEST, LEARNING_CHEST, k, :still)
        for k in 1:3
    ]
    LoopingFigure(
        learn_chest_scene(CHEST, ONE_STEP_CHEST, LEARNING_CHEST, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:3 for _ in 1:7],
    )
end

# ╔═╡ 18d6efff-2542-4937-be07-89f8031e27d9
# The aorta at one energy. Step 1: the image at 80 kVp. Steps 2 to 4: the maps with all materials, without contrast, and from
# two energies (Section 6).
function one_energy_chest_scene(c, o, one, step_no::Int, layer::Symbol)
    H = 1000
    fig, ax = beam_figure(H, layer)
    half = 21
    i0 = argmin(abs.(c.x_cm.(axes(c.label, 1)) .- c.place[1]))
    j0 = argmin(abs.(c.y_cm.(axes(c.label, 2)) .- c.place[2]))
    rx, ry = (i0 - half):(i0 + half), (j0 - half):(j0 + half)
    if layer === :base
        put_text!(ax, 215.0, 836.0, "CT Image at 80 kVp", FIG_STYLE.text, 28)
        put_slice!(fig, 20, 425, 390, c.kvp[1], rx, ry, GRAY, (-200.0, 650.0))
        top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
        put_vessel_names!(top, c, (20, 425), 390, rx, ry)
        put_text!(top, 84.0, 453.0, "Vertebra", "#ffffff", 23)
        for (n, (name, v, col)) in enumerate((
                ("Blood", c.aorta, FIG_STYLE.text),
                ("Plaque", c.plaque, FIG_STYLE.text),
            ))
            put_text!(ax, 20.0, 380.0 - 42.0 * (n - 1), name, col, 28; left = true)
            put_text!(
                ax,
                170.0,
                380.0 - 42.0 * (n - 1),
                @sprintf("%.0f ± %.0f HU", spread(c.kvp[1], v)...),
                FIG_STYLE.text,
                28;
                left = true,
            )
        end
        return fig
    end
    put_map_name!(ax, 670, 836, 250, "Contrast", MIX.colors[4], "0", "0.35"; fs = 25)
    put_map_name!(ax, 940, 836, 250, "Calcium", MIX.colors[5], "0", "0.10"; fs = 25)
    for n in step_no:3, x in (670.0, 940.0)
        y = 560.0 - 270.0 * (n - 1)
        put_frame!(ax, x, y, 250.0, 250.0)
    end
    put_text!(ax, 20.0, 270.0, "True Fractions", FIG_STYLE.text, 26; left = true)
    put_text!(ax, 20.0, 232.0, "Blood: Contrast 0.30", MIX.colors[4], 25; left = true)
    put_text!(ax, 20.0, 196.0, "Plaque: Calcium 0.050", MIX.colors[5], 25; left = true)
    rows = (
        ("All Materials", o.chest_any),
        ("Without Contrast", o.chest_plain),
        ("Two Energies", one.maps),
    )
    for (n, (name, F)) in enumerate(rows[1:(step_no - 1)])
        y = 560 - 270 * (n - 1)
        put_text!(ax, 440.0, y + 225.0, name, FIG_STYLE.text, 24; left = true)
        for (i, (label, voxels, m)) in enumerate((
                ("Blood", c.aorta, 4),
                ("", c.aorta, 5),
                ("Plaque", c.plaque, 4),
                ("", c.plaque, 5),
            ))
            yy = y + 180.0 - 34.0 * (i - 1) - 14.0 * div(i - 1, 2)
            put_text!(ax, 440.0, yy, label, FIG_STYLE.text, 24; left = true)
            v = spread(F[:, :, m], voxels)[1]
            put_text!(
                ax,
                530.0,
                yy,
                n == 2 && m == 4 ? "—" : m == 4 ? @sprintf("%.2f", v) : @sprintf("%.3f", v),
                MIX.colors[m],
                25;
                left = true,
            )
        end
        for (q, (m, top)) in enumerate(((4, 0.35), (5, 0.1)))
            n == 2 && m == 4 && continue # this list has no contrast, so there is no map
            put_slice!(
                fig,
                670 + 270 * (q - 1),
                y,
                250,
                F[:, :, m],
                rx,
                ry,
                MAP_COLORS[MIX.colors[m]],
                (0.0, top),
            )
        end
        if n == 1
            # a map without any calcium is black
            note = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
            for (k, line) in enumerate(("No calcium", "found"))
                put_text!(
                    note,
                    1065.0,
                    y + 156.0 - 31.0 * k,
                    line,
                    "#ffffff",
                    24;
                    bold = false,
                )
            end
        elseif n == 2
            # no map at all, so the place is gray and not black
            poly!(
                ax,
                box_pts(670.0, 920.0, y + 0.0, y + 250.0);
                color = "#eceff3",
                strokecolor = FIG_STYLE.gray_light,
                strokewidth = 2,
            )
            for (k, line) in enumerate((
                    "No contrast map,",
                    "because contrast",
                    "is not in the list",
                ))
                put_text!(
                    ax,
                    795.0,
                    y + 187.0 - 31.0 * k,
                    line,
                    FIG_STYLE.text,
                    24;
                    bold = false,
                )
            end
        end
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. One Image of the Chest",
            "2. All Materials in the List",
            "3. No Contrast in the List",
            "4. Two Energies",
        )[step_no],
        (
            "The plaque is less bright than the blood around it.",
            "The plaque and the vertebra are assigned to contrast, so the calcium map is empty.",
            "The blood is assigned to calcium. This list is only correct for a scan without contrast agent.",
            "The one-step maps from 80 and 140 kVp separate the plaque from the blood.",
        )[step_no],
        step_no,
        4,
    )
    return fig
end

# ╔═╡ 9ed4497a-29b8-4e09-85be-d4cc92bb65bc
let
    frames = [
        one_energy_chest_scene(CHEST, ONE_ENERGY, ONE_STEP_CHEST, k, :still)
        for k in 1:4
    ]
    LoopingFigure(
        one_energy_chest_scene(CHEST, ONE_ENERGY, ONE_STEP_CHEST, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:4 for _ in 1:6],
    )
end

# ╔═╡ b28421a9-74b9-4285-94ae-c1b3369ef524
# Animation 9.2. The aorta and its plaque for every family, with the contrast in the blood and the calcium in the plaque.
function five_plaques_scene(c, runs, step_no::Int, layer::Symbol)
    H = 790
    fig, ax = beam_figure(H, layer)
    half = 21
    i0 = argmin(abs.(c.x_cm.(axes(c.label, 1)) .- c.place[1]))
    j0 = argmin(abs.(c.y_cm.(axes(c.label, 2)) .- c.place[2]))
    rx, ry = (i0 - half):(i0 + half), (j0 - half):(j0 + half)
    if layer === :base
        for (y, m, high) in ((500.0, 4, "0.35"), (210.0, 5, "0.06"))
            put_text!(ax, 15.0, y, MIX.names[m], MIX.colors[m], 28; left = true)
            colors = MAP_COLORS[MIX.colors[m]]
            put_scale!(ax, 15.0, 152.0, y - 38.0, colors, "0", high; fs = 20)
        end
        for (n, (name, from, _)) in enumerate(runs)
            l = 165.0 + 208.0 * (n - 1)
            put_text!(ax, l + 98.0, 664.0, name, FIG_STYLE.text, 27)
            put_text!(ax, l + 98.0, 632.0, from, FIG_STYLE.subtitle, 22; bold = false)
            for b in (382.0, 92.0)
                put_frame!(ax, l, b, 196.0, 196.0)
            end
        end
        return fig
    end
    for (n, (_, _, F)) in enumerate(runs[1:(step_no + 1)])
        l = 165 + 208 * (n - 1)
        for (m, b, top, voxels) in ((4, 382, 0.35, c.aorta), (5, 92, 0.06, c.plaque))
            put_slice!(
                fig,
                l,
                b,
                196,
                F[:, :, m],
                rx,
                ry,
                MAP_COLORS[MIX.colors[m]],
                (0.0, top),
            )
            v = spread(F[:, :, m], voxels)[1]
            put_text!(
                ax,
                l + 98.0,
                b - 26.0,
                m == 4 ? @sprintf("Blood %.2f", v) : @sprintf("Plaque %.3f", v),
                MIX.colors[m],
                25,
            )
            w = spread(F[:, :, m], m == 4 ? c.plaque : c.aorta)[1]
            put_text!(
                ax,
                l + 98.0,
                b - 58.0,
                m == 4 ? @sprintf("Plaque %.2f", w) : @sprintf("Blood %.3f", w),
                MIX.colors[m],
                25,
            )
        end
    end
    # the names of the parts in the true maps
    top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
    put_vessel_names!(top, c, (165, 382), 196, rx, ry; only = ("Blood",), fontsize = 20)
    put_vessel_names!(top, c, (165, 92), 196, rx, ry; only = ("Plaque",), fontsize = 20)
    put_pointer!(top, 226.0, 113.0, 244.0, 120.5)
    put_text!(top, 200.0, 108.0, "Bone", "#ffffff", 20)
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Single Energy",
            "2. Two Energies, Image Domain",
            "3. Two Energies, One Step",
            "4. Two Energies, Network",
        )[step_no],
        (
            "The blood is nearly correct, but plaque and bone are assigned to contrast. The calcium map is empty.",
            "The plaque appears. Beam hardening makes the contrast too low and adds false calcium.",
            "Contrast and calcium are both close to the true values, after many iterations of computing.",
            "The plaque is correct. The contrast is too low, because the training had no beam hardening.",
        )[step_no],
        step_no,
        4,
    )
    return fig
end

# ╔═╡ a5c623bc-443c-4290-a9fe-542f7a92277c
let
    c = CHEST
    runs = (
        ("True", "Chest", true_chest(c)),
        ("Single Energy", "Section 8", ONE_ENERGY.chest_any),
        ("Image Domain", "Section 5", CHEST_NEIGHBORS),
        ("One Step", "Section 6", ONE_STEP_CHEST.maps),
        ("Network", "Section 7", LEARNING_CHEST.maps),
    )
    frames = [five_plaques_scene(c, runs, k, :still) for k in 1:4]
    LoopingFigure(
        five_plaques_scene(c, runs, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:4 for _ in 1:6],
    )
end

# ╔═╡ 24a12cd0-ad0f-4b08-9f74-9675f28a671b
# Why one CT image is not enough. Step 1: in the 140 kVp image, plaque and contrast have nearly the same CT number.
# Step 2: the 80 kVp image differs. Step 3: the two maps separate them.
function why_scene(c, step_no::Int, layer::Symbol; zoom::Bool = true)
    H = 775
    fig, ax = beam_figure(H, layer)
    rx, ry = axes(c.label, 1), axes(c.label, 2)
    l, w = 15, 600
    px = w / length(rx)
    b = 630 - round(Int, px * length(ry))
    i0 = round(Int, c.place[1] / c.h + 0.5 + length(rx) / 2)
    j0 = round(Int, c.place[2] / c.h + 0.5 + length(ry) / 2)
    n_z = 21 # the enlarged region is 3 cm wide, as in all later sections
    zx, zy = (i0 - n_z):(i0 + n_z), (j0 - n_z):(j0 + n_z)
    tile = 266
    # 80 kVp, 140 kVp, contrast map, and calcium map
    spots = ((919, 364), (640, 364), (640, 52), (919, 52))
    if layer === :base
        put_slice!(fig, l, b, w, c.kvp[2], rx, ry, GRAY, (-200.0, 650.0))
        put_text!(
            ax,
            Float64(l),
            651.0,
            "Chest CT After Contrast Injection, 140 kVp",
            FIG_STYLE.text,
            27;
            left = true,
        )
        x0, y0 = l + px * (first(zx) - 1), b + px * (first(zy) - 1)
        top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
        s = length(zx) * px
        for (y, y1) in (zoom ? ((y0 + s, 630.0), (y0, 364.0)) : ())
            lines!(
                top,
                [x0 + s, Float64(spots[2][1])],
                [y, y1];
                color = "#9aa5b1",
                linewidth = 3,
            )
        end
        put_mark!(top, [(x0, y0), (x0 + s, y0), (x0 + s, y0 + s), (x0, y0 + s), (x0, y0)])
        return fig
    end
    shown = step_no == 1 ? (2,) : step_no == 2 ? (1, 2) : (1, 2, 3, 4)
    for q in shown
        x, y = spots[q]
        M, colors, range, name, col, high = (
            (c.kvp[1], GRAY, (-200.0, 650.0), "Aorta, 80 kVp", FIG_STYLE.ray, ""),
            (c.kvp[2], GRAY, (-200.0, 650.0), "Aorta, 140 kVp", FIG_STYLE.high, ""),
            (
                c.smooth[:, :, 4],
                MAP_COLORS[MIX.colors[4]],
                (0.0, 0.3),
                "Contrast Map",
                MIX.colors[4],
                "0.30",
            ),
            (
                c.smooth[:, :, 5],
                MAP_COLORS[MIX.colors[5]],
                (0.0, 0.06),
                "Calcium Map",
                MIX.colors[5],
                "0.06",
            ),
        )[q]
        put_slice!(fig, x, y, tile, M, zx, zy, colors, range)
        put_text!(ax, Float64(x), y + tile + 21.0, name, col, 27; left = true)
        q > 2 && put_scale!(ax, Float64(x), Float64(x + tile), y - 20.0, colors, "0", high)
    end
    # the names of the two places inside the vessel
    top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
    for q in shown
        only = q == 3 ? ("Blood",) : q == 4 ? ("Plaque",) : ("Blood", "Plaque")
        put_vessel_names!(top, c, spots[q], tile, zx, zy; only)
    end
    hu(n, v) = @sprintf("%d HU", round(Int, spread(c.kvp[n], v)[1]))
    put_text!(ax, 15.0, 180.0, "Average CT Number", FIG_STYLE.text, 26; left = true)
    put_text!(ax, 400.0, 180.0, "140 kVp", FIG_STYLE.high, 26)
    step_no > 1 && put_text!(ax, 555.0, 180.0, "80 kVp", FIG_STYLE.ray, 26)
    lines!(ax, [15.0, 615.0], [156.0, 156.0]; color = FIG_STYLE.spine, linewidth = 2)
    for (v, name, col, y) in (
            (c.aorta, "Blood With Contrast", MIX.colors[4], 128.0),
            (c.plaque, "Calcified Plaque", MIX.colors[5], 86.0),
        )
        put_text!(ax, 15.0, y, name, col, 26; left = true)
        put_text!(ax, 400.0, y, hu(2, v), FIG_STYLE.text, 27)
        step_no > 1 && put_text!(ax, 555.0, y, hu(1, v), FIG_STYLE.text, 27)
    end
    put_text!(
        ax,
        15.0,
        32.0,
        step_no == 3 ?
            "A map shows the volume fraction of one material." :
            "HU: 0 is water and −1000 is air.",
        FIG_STYLE.subtitle,
        23;
        left = true,
        bold = false,
    )
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Which One Is the Plaque?",
            "2. A Second Voltage Adds Information",
            "3. Two Images Become Material Maps",
        )[step_no],
        (
            "Inside the aorta, blood with contrast and calcified plaque have nearly the same gray.",
            "At 80 kVp, the two materials change by different amounts.",
            "The contrast map shows the blood. The calcium map shows the plaque and the bone.",
        )[step_no],
        step_no,
        3,
    )
    return fig
end

# ╔═╡ 63d6b75e-f2c2-4757-b756-37929678f272
let
    frames = [why_scene(CHEST, k, :still) for k in 1:3]
    LoopingFigure(why_scene(CHEST, 1, :base), frames, 1.0, [[k] for k in 1:3 for _ in 1:5])
end

# ╔═╡ fe5a7757-5ee0-40c6-862c-61f417962cd6
# Colors of what a ray crosses: 1 lung, 2 lipid, 3 soft tissue, 4 blood with contrast, 5 bone and plaque.
const CROSSED = (
    names = ("Lung", "Lipid", "Soft Tissue", "Blood With Contrast", "Bone and Plaque"),
    colors = (
        FIG_STYLE.gray_light,
        blend(FIG_STYLE.fat, "#ffffff", 0.35),
        blend(FIG_STYLE.body, FIG_STYLE.water, 0.4),
        FIG_STYLE.iodine,
        FIG_STYLE.calcium,
    ),
)

# ╔═╡ 78a10f9b-0f52-431f-ab9e-722bad2f8393
crossed_kind(l::Int) = l == 0 ? 0 : (3, 3, 1, 5, 5, 2, 4, 3, 3, 5)[l]

# ╔═╡ 4012d0c6-faff-424a-a052-b645e73e5fee
# What the ray of a scene crosses, in order: (cm, kind). Case 1 is the chest, case 2 the disk.
function ray_pieces(c, case::Int)
    case == 2 && return (0, [(1.0375 + 5.075, 3, 0), (3.0, 5, 0), (5.075 - 4.0375, 3, 0)])
    # the row that crosses most of the plaque and also blood in the aorta
    lane = round(Int, c.place[1] / c.h + size(c.label, 1) / 2) .+
        (-round(Int, 0.9 / c.h):round(Int, 0.9 / c.h))
    j = argmax([
        min(count(==(10), c.label[lane, j]), count(==(7), c.label[lane, j]))
        for j in axes(c.label, 2)
    ])
    row = c.label[:, j]
    a, b = findfirst(>(0), row), findlast(>(0), row)
    pieces = Tuple{Float64, Int, Int}[] # centimeters, kind of material, and tissue
    for l in row[a:b]
        if !isempty(pieces) && pieces[end][3] == l
            pieces[end] = (pieces[end][1] + c.h, crossed_kind(l), l)
        else
            push!(pieces, (c.h, crossed_kind(l), l))
        end
    end
    return (j, pieces)
end

# ╔═╡ 039baad1-0523-467b-a1f2-efcbaeb252d1
# From a ray to path lengths (Eq. 2). `case` 1: the chest, 2: the disk. Step 1: the ray crosses the patient, and what it
# crosses is laid flat below. Step 2: the pieces are sorted by material. `v` runs from 0 to 1 in each step.
function path_scene(c, case::Int, step_no::Int, v::Float64, layer::Symbol)
    H = 900
    fig, ax = beam_figure(H, layer)
    j, pieces = ray_pieces(c, case)
    n_x = size(c.label, 1)
    chest = case == 1
    px = chest ? 20.5 : 50.0 # pixels per centimeter
    b = 262.0
    total = sum(first, pieces)
    x0 = 0.5 * 1200.0 - 0.5 * px * total # where the ray enters
    yc = chest ? b + px * c.h * (j - 0.5) : 508.0
    kinds = chest ? CROSSED.colors : ("", "", FIG_STYLE.body, "", FIG_STYLE.rod)
    skin(kind, l) = chest ?
        TISSUE.colors[l] :
        kinds[kind] # the color of a piece in the patient
    if layer === :base
        return fig
    end
    if layer === :still
        if chest
            a = findfirst(>(0), c.label[:, j])
            xl = x0 - px * c.h * (a - 1)
            put_body!(
                fig,
                c,
                round(Int, xl),
                round(Int, b),
                round(Int, px * c.h * n_x),
                (1200, H);
                depth = (34.0, 25.0),
            )
        else
            put_patient!(
                ax,
                600.0,
                yc,
                px * 5.075,
                (34.0, 23.0);
                rods = ((600.0 + px * 2.5375, yc, FIG_STYLE.rod),),
                r_rod = px * 1.5,
            )
            put_text!(ax, 600.0 - 110.0, yc + 120.0, "Water", FIG_STYLE.water, 30)
            put_text!(ax, 600.0 - 110.0, yc - 120.0, "10.15 cm Wide", FIG_STYLE.water, 25)
            put_text!(
                ax,
                600.0 + px * 2.5375 - 18.0,
                yc + 98.0,
                "Rod: 5% Calcium",
                FIG_STYLE.calcium,
                25,
            )
            put_text!(
                ax,
                600.0 + px * 2.5375 - 18.0,
                yc - 98.0,
                "3 cm Wide",
                FIG_STYLE.calcium,
                25,
            )
        end
        top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
        dx, dy = 0.5 .* DEPTH # the ray leaves the middle of the side of the tube
        put_tube!(top, 24.0 - dx, 115.0 - dx, yc - 45.0 - dy, yc + 45.0 - dy, "Tube")
        put_detector!(top, 1110.0, 1140.0, yc - 45.0, yc + 45.0)
        put_text!(top, 1134.0, yc + 82.0, "Detector", FIG_STYLE.text, 25)
        put_text!(
            ax,
            15.0,
            226.0,
            "What the Ray Crosses, in Order",
            FIG_STYLE.text,
            26;
            left = true,
        )
        step_no == 2 &&
            put_text!(
                ax,
                15.0,
                116.0,
                chest ? "Sorted by Material" : "Sorted by Pure Material: the Path Lengths",
                FIG_STYLE.text,
                26;
                left = true,
            )
        put_headline!(
            ax,
            Float64(H),
            chest ?
                ("1. One Ray Through a Chest", "2. Sort the Pieces")[step_no] :
                (
                    "3. The Simplified Patient",
                    "4. Split the Rod Into Pure Materials",
                )[step_no],
            chest ?
                (
                    "Real tissue is complex. The ray passes fat, muscle, bone, lung, and the aorta.",
                    "Each tissue is assigned to a basis material. One total per material is enough.",
                )[step_no] :
                (
                    "A disk of water with one calcium rod keeps the idea and makes every number easy to check.",
                    "The rod is a mixture. Its 3 cm count as 2.85 cm of water and 0.15 cm of calcium.",
                )[step_no],
            2 * (case - 1) + step_no,
            4,
        )
        return fig
    end
    # the moving part: the ray and the flat pieces
    front = step_no == 1 ? v * total : total
    put_ray(xa, xb) = begin
        lines!(ax, [xa, xb], [yc, yc]; color = "#ffffff", linewidth = 11)
        lines!(ax, [xa, xb], [yc, yc]; color = FIG_STYLE.ray, linewidth = 6)
    end
    put_ray(115.0, front >= total ? 1110.0 : x0 + px * front)
    x = 0.0
    for (cm, kind, l) in pieces
        s = clamp(front - x, 0.0, cm)
        s > 0.0 &&
            poly!(
                ax,
                box_pts(x0 + px * x, x0 + px * (x + s), 160.0, 205.0);
                color = skin(kind, l),
                strokewidth = 0,
            )
        x += cm
    end
    step_no == 1 && return fig
    # sorted: every piece slides to the block of its material
    if chest
        order = (2, 3, 1, 5, 4)
        sums = [sum(p[1] for p in pieces if p[2] == q; init = 0.0) for q in 1:5]
        starts = Dict(
            q => sum(sums[r] for r in order[1:(findfirst(==(q), order) - 1)]; init = 0.0)
            for q in order
        )
        used = zeros(5)
        x = 0.0
        for (cm, kind, l) in pieces
            to = starts[kind] + used[kind]
            at = x + (to - x) * v
            y = 160.0 - 110.0 * min(1.0, 2.0 * v)
            poly!(
                ax,
                box_pts(x0 + px * at, x0 + px * (at + cm), y, y + 45.0);
                color = blend(skin(kind, l), kinds[kind], min(1.0, 2.0 * v)),
                strokewidth = 0,
            )
            used[kind] += cm
            x += cm
        end
        if v >= 1.0
            for q in order
                poly!(
                    ax,
                    box_pts(
                        x0 + px * starts[q],
                        x0 + px * (starts[q] + sums[q]),
                        50.0,
                        95.0,
                    );
                    color = kinds[q],
                    strokewidth = 0,
                )
            end
            for q in order
                mid = x0 + px * (starts[q] + 0.5 * sums[q])
                wide = px * sums[q] > 95.0
                text_ = @sprintf("%.1f cm", sums[q])
                wide && put_text!(ax, mid, 72.0, text_, FIG_STYLE.text, 25)
                q in (4, 5) ||
                    put_text!(
                        ax,
                        mid,
                        25.0,
                        CROSSED.names[q],
                        q == 1 ?
                            FIG_STYLE.gray_dark :
                            q == 2 ?
                                blend(FIG_STYLE.fat, "#000000", 0.35) :
                                FIG_STYLE.water,
                        25,
                    )
            end
            put_text!(
                ax,
                x0 + px * (starts[5] + 0.5 * sums[5]),
                25.0,
                @sprintf("Bone, Plaque %.1f cm", sums[5]),
                CROSSED.colors[5],
                25,
            )
            put_text!(
                ax,
                x0 + px * (starts[4] + sums[4]) + 14.0,
                86.0,
                "Blood With",
                CROSSED.colors[4],
                23;
                left = true,
            )
            put_text!(
                ax,
                x0 + px * (starts[4] + sums[4]) + 14.0,
                58.0,
                @sprintf("Contrast %.1f cm", sums[4]),
                CROSSED.colors[4],
                23;
                left = true,
            )
        end
    else
        u = min(1.0, 2.0 * v)
        y = 160.0 - 110.0 * u
        poly!(
            ax,
            box_pts(x0, x0 + px * 10.0, y, y + 45.0);
            color = blend(FIG_STYLE.body, FIG_STYLE.water, 0.4),
            strokewidth = 0,
        )
        poly!(
            ax,
            box_pts(x0 + px * 10.0, x0 + px * 10.15, y, y + 45.0);
            color = FIG_STYLE.calcium,
            strokewidth = 0,
        )
        if v >= 1.0
            put_text!(
                ax,
                x0 + px * 5.0,
                72.0,
                L"A_{\mathrm{w}} = 10.0\ \mathrm{cm}",
                FIG_STYLE.text,
                32,
            )
            put_text!(ax, x0 + px * 5.0, 25.0, "Water", FIG_STYLE.water, 25)
            put_text!(
                ax,
                x0 + px * 10.15 + 125.0,
                72.0,
                L"A_{\mathrm{Ca}} = 0.15\ \mathrm{cm}",
                FIG_STYLE.calcium,
                32,
            )
            put_text!(ax, x0 + px * 10.15 + 125.0, 25.0, "Calcium", FIG_STYLE.calcium, 25)
        end
    end
    return fig
end

# ╔═╡ 4644771b-9347-4517-96f6-a5dbef64156d
let
    frames = Figure[]
    ticks = Vector{Int}[]
    for case in 1:2, step_no in 1:2
        push!(frames, path_scene(CHEST, case, step_no, 1.0, :still))
        still = length(frames)
        for i in 1:24
            push!(frames, path_scene(CHEST, case, step_no, i / 24, :moving))
            push!(ticks, [still, length(frames)])
        end
        append!(ticks, fill([still, length(frames)], 40))
    end
    LoopingFigure(path_scene(CHEST, 1, 1, 0.0, :base), frames, 12.0, ticks)
end

# ╔═╡ 29432f63-e2a1-4f2a-983e-f7e080d1b25d
# The list of Section 5 on the chest. Step 1: the two images. Step 2: the maps of the list. Step 3: with neighbors.
function chest_scene(c, step_no::Int, layer::Symbol)
    H = 800
    fig, ax = beam_figure(H, layer)
    rx, ry = axes(c.label, 1), axes(c.label, 2)
    w = 376
    at(q) = (15 + 397 * ((q - 1) % 3), q <= 3 ? 405 : 55)
    name(q, s, col) = put_text!(
        ax,
        Float64(at(q)[1]),
        at(q)[2] + 272.0,
        s,
        col,
        28;
        left = true,
    )
    if layer === :base
        for (q, k) in ((1, 1), (4, 2))
            put_slice!(fig, at(q)..., w, c.kev[k], rx, ry, GRAY, (-200.0, 500.0))
            name(
                q,
                ("Input: 70 keV Image", "Input: 140 keV Image")[k],
                (FIG_STYLE.ray, FIG_STYLE.high)[k],
            )
        end
        return fig
    end
    if step_no == 4
        # hides the two images of the first three steps
        poly!(ax, box_pts(0.0, 1200.0, 0.0, 700.0); color = "#ffffff", strokewidth = 0)
        put_aorta!(fig, ax, c, ((c.list, "List"), (c.smooth, "Neighbors")))
    elseif step_no > 1
        F = step_no == 2 ? c.list : c.smooth
        for (q, m, top) in ((2, 3, 1.0), (3, 2, 1.0), (5, 4, 0.3), (6, 5, 0.12))
            put_slice!(
                fig,
                at(q)...,
                w,
                F[:, :, m],
                rx,
                ry,
                MAP_COLORS[MIX.colors[m]],
                (0.0, top),
            )
            put_map_name!(
                ax,
                at(q)[1],
                at(q)[2] + 272,
                w,
                m == 3 ? "Soft Tissue" : MIX.names[m],
                MIX.colors[m],
                "0",
                ("", "1", "1", "0.3", "0.12")[m];
                fs = 28,
            )
        end
        a, p = spread(F[:, :, 4], c.aorta), spread(F[:, :, 5], c.plaque)
        put_text!(
            ax,
            at(5)[1] + 0.5 * w,
            28.0,
            @sprintf("Aorta: %.2f ± %.2f (True 0.30)", a...),
            MIX.colors[4],
            21,
        )
        put_text!(
            ax,
            at(6)[1] + 0.5 * w,
            28.0,
            @sprintf("Plaque: %.3f ± %.3f (True 0.050)", p...),
            MIX.colors[5],
            21,
        )
        top = stage_axis(fig, 0, 1200, 0, H, (0.0, 1200.0), (0.0, Float64(H)))
        if step_no == 3
            # the part that the next step enlarges
            z = w / length(rx)
            i0 = argmin(abs.(c.x_cm.(rx) .- c.place[1])) - 0.5
            j0 = argmin(abs.(c.y_cm.(ry) .- c.place[2])) - 0.5
            for q in (5, 6)
                l, r = at(q)[1] + z * (i0 - 21), at(q)[1] + z * (i0 + 22)
                b, t = at(q)[2] + z * (j0 - 21), at(q)[2] + z * (j0 + 22)
                put_mark!(top, [(l, b), (r, b), (r, t), (l, t), (l, b)])
            end
        end
        for (q, vox, dx, dy) in ((5, c.aorta, -80.0, -34.0), (6, c.plaque, 58.0, 62.0))
            step_no == 3 && break # the square takes the place of the arrows
            z = w / length(rx)
            x = at(q)[1] + z * (sum(I[1] for I in vox) / length(vox) - first(rx) + 0.5)
            y = at(q)[2] + z * (sum(I[2] for I in vox) / length(vox) - first(ry) + 0.5)
            put_pointer!(
                top,
                x + dx,
                y + dy,
                x + (q == 5 ? -8.0 : 8.0),
                y + (q == 5 ? -3.0 : 7.0),
            )
            put_text!(
                top,
                x + dx - 6.0,
                y + dy + (q == 5 ? -14.0 : 16.0),
                q == 5 ? "Aorta" : "Plaque",
                "#ffffff",
                22,
            )
        end
    else
        put_text!(
            ax,
            440.0,
            640.0,
            "Next: Solve Every Voxel",
            FIG_STYLE.text,
            32;
            left = true,
        )
        for (i, line) in enumerate((
                "Each voxel has two values of μ, one per image.",
                "The first triangle that holds its dot gives its content:",
            ))
            put_text!(
                ax,
                440.0,
                590.0 - 40.0 * (i - 1),
                line,
                FIG_STYLE.text,
                27;
                left = true,
                bold = false,
            )
        end
        for (r, t) in enumerate(LIST)
            y = 465.0 - 92.0 * (r - 1)
            for (i, m) in enumerate(t)
                put_voxel!(ax, 444.0 + 74.0 * (i - 1), y - 27.0, 50.0, pure(m))
            end
            put_text!(
                ax,
                690.0,
                y,
                join((m == 3 ? "Soft Tissue" : MIX.names[m] for m in t), ", "),
                LIST_COLORS[r],
                29;
                left = true,
            )
        end
        for (i, line) in enumerate((
                "Soft tissue replaces water, also in the diluted contrast.",
                "Both images share one gray scale (−200 to 500 HU).",
            ))
            put_text!(
                ax,
                440.0,
                180.0 - 40.0 * (i - 1),
                line,
                FIG_STYLE.subtitle,
                25;
                left = true,
                bold = false,
            )
        end
    end
    put_headline!(
        ax,
        Float64(H),
        (
            "1. Two Images of a Chest",
            "2. The List Gives Every Voxel Its Materials",
            "3. The Neighbors Reduce the Noise",
            "4. The Aorta and Its Plaque",
        )[step_no],
        (
            "Each ray was solved first, as in Section 4, and combined into images at 70 and 140 keV.",
            "Lipid, soft tissue, contrast, and calcium come from only two images. The maps are noisy.",
            "Noise drops in all four maps. The square around the aorta and its plaque is enlarged next.",
            "The plaque appears mainly in the calcium map. A little false calcium appears in the blood.",
        )[step_no],
        step_no,
        4,
    )
    return fig
end

# ╔═╡ dd37a013-5b69-45e0-a643-d1b8bc476ff9
let
    frames = [chest_scene(CHEST, k, :still) for k in 1:4]
    LoopingFigure(
        chest_scene(CHEST, 1, :base),
        frames,
        1.0,
        [[k] for k in 1:4 for _ in 1:5],
    )
end

# ╔═╡ 45003344-0169-4506-98a4-94b359f0908c
# The literature in three charts, with the papers up to `last_year`: papers per year, and for the papers on methods the family
# and the kind of test. The bars on the right have one scale.
function literature_scene(lit, last_year::Int, layer::Symbol)
    H = 760
    fig, ax = beam_figure(H, layer)
    l, r, b, t = 110.0, 590.0, 95.0, 575.0
    first_year, end_year, y_max = 1976, 2026, 240.0
    step_ = (r - l) / (end_year - first_year + 1)
    fx(y) = l + step_ * (y - first_year + 0.5)
    fy(n) = b + (t - b) * n / y_max
    x0, x1, n_max = 905.0, 1115.0, 460.0 # the bars on the right
    dark, light = FIG_STYLE.gray_dark, FIG_STYLE.muted
    families = (
        "Projection Domain",
        "Image Domain",
        "One Step",
        "Learning-Based",
        "Several or Not Stated",
    )
    tests = ("Simulation", "Phantom", "Animal or Specimen", "Patients")
    label(x, y, s, align) = text!(
        ax,
        x,
        y;
        text = s,
        align = (align, :center),
        fontsize = 25,
        color = FIG_STYLE.text,
    )
    if layer === :base
        lines!(ax, [l, l, r], [t, b, b]; color = FIG_STYLE.spine, linewidth = 2.5)
        for y in 1976:10:2026
            lines!(
                ax,
                [fx(y), fx(y)],
                [b, b - 8.0];
                color = FIG_STYLE.spine,
                linewidth = 2.5,
            )
            label(fx(y), b - 26.0, string(y), :center)
        end
        for n in 0:80:Int(y_max)
            lines!(
                ax,
                [l - 8.0, l],
                [fy(n), fy(n)];
                color = FIG_STYLE.spine,
                linewidth = 2.5,
            )
            label(l - 16.0, fy(n), string(n), :right)
        end
        label(0.5 * (l + r), 28.0, "Year of Publication", :center)
        put_text!(
            ax,
            920.0,
            16.0,
            "A method can have several tests, or none.",
            FIG_STYLE.subtitle,
            22;
            bold = false,
        )
        text!(
            ax,
            28.0,
            0.5 * (b + t);
            text = "Papers per Year",
            align = (:center, :center),
            rotation = 0.5 * pi,
            fontsize = 25,
            color = FIG_STYLE.text,
        )
        put_text!(ax, 0.5 * (l + r), 605.0, "Papers per Year", FIG_STYLE.text, 28)
        put_text!(
            ax,
            905.0,
            605.0,
            "How Do the Methods Separate Materials?",
            FIG_STYLE.text,
            28,
        )
        put_text!(ax, 905.0, 335.0, "On What Were the Methods Tested?", FIG_STYLE.text, 28)
        return fig
    end
    shown = [x for x in lit.papers if x.year <= last_year]
    methods = [x for x in shown if x.kind == "method"]
    for (rows, color) in ((shown, light), (methods, dark)), y in first_year:last_year
        n = count(x -> x.year == y, rows)
        n > 0 &&
            poly!(
                ax,
                box_pts(fx(y) - 0.4 * step_, fx(y) + 0.4 * step_, fy(0), fy(n));
                color,
                strokewidth = 0,
            )
    end
    groups = (
        (605.0, families, (x, name) -> x.family == name),
        (335.0, tests, (x, name) -> lowercase(name) in x.tested_on),
    )
    for (top, names, test) in groups, (k, name) in enumerate(names)
        n = count(x -> test(x, name), methods)
        y = top - 5.0 - 39.0 * k
        x = x0 + (x1 - x0) * n / n_max
        label(x0 - 12.0, y, name, :right)
        n > 0 &&
            poly!(
                ax,
                box_pts(x0, max(x, x0 + 1.5), y - 13.0, y + 13.0);
                color = dark,
                strokewidth = 0,
            )
        label(x + 10.0, y, string(n), :left)
    end
    put_headline!(
        ax,
        Float64(H),
        string(
            "1976–",
            last_year,
            ": ",
            length(shown),
            " Papers, ",
            length(methods),
            " on Methods",
        ),
        "Left: all papers (light) and papers on methods (dark). Right: papers on methods up to that year.",
        1,
        1,
    )
    return fig
end

# ╔═╡ d71c5e10-33b9-4b23-951c-298061fc31ee
let
    years = [1976; 1986; 1996; 2006:2026]
    LoopingFigure(
        literature_scene(LITERATURE, 1976, :base),
        [literature_scene(LITERATURE, y, :moving) for y in years],
        3.0,
        vcat([[i] for i in eachindex(years)], fill([length(years)], 9)),
    )
end

# ╔═╡ Cell order:
# ╟─d2d3eabc-131a-4dc8-9f88-36a4bd622729
# ╟─63d6b75e-f2c2-4757-b756-37929678f272
# ╟─9efc28ac-a120-49f4-b6f7-1b0d0e266b5c
# ╟─0d3a8c9a-a9a8-4823-abf6-9ebd75b2b9b2
# ╟─84da319f-d1b0-4983-930b-7adc0da87e5c
# ╟─22ac1095-1b3c-4f68-8b6c-b10ba8bcbbf5
# ╟─d71c5e10-33b9-4b23-951c-298061fc31ee
# ╟─cae1797c-c1f7-46b9-a437-f63b1d544360
# ╟─37cf59e8-3843-4df8-878f-6f1ab9e28239
# ╟─b26e4797-6c1b-4a8d-9f89-31d0735ad23a
# ╟─d0c1e1d2-8d26-4540-98d2-9129a66d5d9d
# ╟─4644771b-9347-4517-96f6-a5dbef64156d
# ╟─fa9f42ab-fc51-4ee3-bc15-943380437e68
# ╟─993c4369-7707-4cb1-85a8-4572954f3e77
# ╟─956e5ed8-5093-4bd4-94dc-c2f589cf1b68
# ╟─8ce719ad-89d2-4f4f-8061-d02b40e30a43
# ╟─6de69738-ef22-4764-b78e-1d595827b598
# ╟─41a9dd65-4fa7-4cbf-a6b9-4e34b466f9f7
# ╟─521629c4-fbd6-436f-bccf-dc06f8c40f3a
# ╟─c79431bf-64e2-4a10-95a6-14a813b04c40
# ╟─5bd724c7-80f2-4f3f-9db6-f4abf38c812e
# ╟─104f7520-2406-4a13-8dd7-c870dd917961
# ╟─5ec39947-5012-4750-beb3-5fa7ecf283fc
# ╟─c84255be-08c3-400e-9013-b49dab048a8d
# ╟─b466045e-a107-4ccb-8538-61acb04d2127
# ╟─d1de58c9-c26b-469b-a337-db460d31d697
# ╟─c811ad4e-8dbd-4b12-add8-5ed708e4dd4f
# ╟─eb7917b9-6f6d-4e1a-9b9e-3879edffb3d7
# ╟─a239435a-3ed6-4727-80d8-78e98f117739
# ╟─e939fa0f-36b1-4c80-bf9d-8b7178b15e43
# ╟─cda54c74-e255-4d8f-8b44-9c526f727cb4
# ╟─5d8679a7-0e9a-48df-81bf-d59677ddd7e1
# ╟─1e01de20-1496-4d36-901b-efea94627349
# ╟─a722b34a-434d-4764-b4a9-8e643bfd2e1e
# ╟─051e071d-3c9b-478b-83d5-3aa57e4bd35b
# ╟─e7cf2087-f981-415b-a6a5-5841f738f906
# ╟─3c7d21f0-94be-4a6b-b1d5-08e2f6a7c951
# ╟─a94e6b13-2f58-4c07-8d3a-71b5c0e9d842
# ╟─f7e9fe50-aa15-44a9-94ab-778bd975a1f9
# ╟─74fe9ecf-b350-4b12-bd28-64d18c284917
# ╟─27e27478-2e16-4842-a2a0-9438f992d941
# ╟─87c26350-06d8-4fbc-9df6-f5e3ec534c96
# ╟─55716d23-6bf4-4c04-a812-beee099a40f9
# ╟─13806cb2-7a9e-4526-a4a2-edda20330d5d
# ╟─cdcbd859-f235-4d78-993d-e65c913fcaae
# ╟─8ccc779e-6b15-4920-a723-dde072adda85
# ╟─24464255-3759-40a3-b192-16af61b3a82a
# ╟─6d6d9407-d1d0-42e0-89e8-8b1c0ab0685e
# ╟─8eee916d-9e6f-4666-85ea-bce100929aaf
# ╟─243a5eb5-8f73-47e4-bee0-bfd70c52996e
# ╟─e909f166-adb0-4abd-9c24-1045e79d50fc
# ╟─f3e882a8-b7fc-4416-b780-ccb8228ab515
# ╟─5d055d0b-2543-4ab3-9e60-0bcfa2433cd3
# ╟─bb5695c2-9200-44f5-afbb-055841e4ef6d
# ╟─bbc6a23e-b9f3-4d22-8bbb-af51ce3f5d62
# ╟─4a1d2309-c106-489d-8ad9-b9562a6ae238
# ╟─b9ecca60-7f3e-4ca6-b0ae-b3749480606a
# ╟─2d69b886-7941-4025-99ba-9eeb60162c57
# ╟─323485ff-8e9b-413f-a31d-996d19c1c9fc
# ╟─7a4e1c52-93b6-4d0f-8e27-5c1b60d9f3a8
# ╟─6c2feee1-9935-4b35-a384-c994a5cb2b28
# ╟─4ba10ebb-eec8-4047-a311-fe78b2f942c9
# ╟─dd37a013-5b69-45e0-a643-d1b8bc476ff9
# ╟─29adf432-e1bb-49e9-9fd5-61add87e0b77
# ╟─9bfe7fed-f630-4538-b959-28164ef8e45f
# ╟─97c6c540-aa65-4331-a1d5-341d7957017c
# ╟─6567f8b1-5e5b-4d5f-8b10-2c6b0e3623ed
# ╟─3db3fe57-8f5c-4a84-8785-95b6262fe4bf
# ╟─ddcafaba-eed2-420d-bbb2-095339068e2d
# ╟─3d583690-33a0-4711-b36e-ed1122ebe9f5
# ╟─f70a20dc-9fe7-4a09-97ac-ae5d8a90cda3
# ╟─f7692c3e-6f53-4ca6-aa7f-6efcb3ae233a
# ╟─2047aa6c-dbf7-4164-8ea9-84e46b58af03
# ╟─c2d163ee-11be-4740-a0cb-bdbf6e51cb5b
# ╟─7b80beb0-bfca-48c6-a897-fc4eb2223fed
# ╟─6750caf2-dde9-46d1-8a9d-ea2b46384710
# ╟─e842e42b-044a-4e8c-bb1b-1f89fab58969
# ╟─2a52f04a-c511-458f-b039-3fba397d489b
# ╟─61c8975e-8fba-4a5a-91ed-d813233d6d9b
# ╟─68da2352-e940-42a9-a472-74b10214cd55
# ╟─b8214576-37de-4780-85f0-339b0e23dea9
# ╟─c0937f0b-aaca-42bb-8188-fc9fdfbaabdb
# ╟─8cd87233-2f5b-40c8-851f-6e8feef24350
# ╟─6430fd29-b430-4948-9db5-6ef82b4c955f
# ╟─5b5dc7e5-c7ff-4b29-9789-9c8996fb053f
# ╟─afb01f62-d80c-4fe4-a86d-4111e909d382
# ╟─ce49d46f-37d2-47cf-8ff8-edc8e23aa5fc
# ╟─5f355aa3-bc3a-487c-898b-e68b0c48393c
# ╟─294e0d05-9c75-40bb-8cf7-94d8715e95bd
# ╟─47d19a14-1d3f-418b-9bbf-d6d0db6c8f62
# ╟─18c55696-d890-45b2-b40e-c53f52192209
# ╟─766eab05-86c2-4c0f-975b-62c4161f5bc3
# ╟─0a53e25c-8243-4295-b7bf-5915c892d101
# ╟─4dee72dd-96f8-45bd-98c9-40287053c6dc
# ╟─8b8e208a-fa1b-4f87-849d-a2bc06364e63
# ╟─58800192-0403-48c0-a600-70050f5d4edb
# ╟─8a36e172-465b-4a46-9cee-df8d4365ed73
# ╟─96f841ba-53dd-45ad-abb8-051b2fde8a0f
# ╟─e1b4bf93-6830-4ea4-8116-d57ce6d42963
# ╟─6bd4bd79-dfa1-437d-a2e9-56bb46ee3e65
# ╟─ad0ac4b4-5e47-40d5-821f-d774d678c2be
# ╟─a484eabd-4c25-40d8-9715-506637d836cc
# ╟─d9a3ae32-a3e1-4103-b5b5-1f80557e3ebf
# ╟─9ed4497a-29b8-4e09-85be-d4cc92bb65bc
# ╟─ab0bb65e-e644-48a3-97a3-1333d2944df0
# ╟─17c20fac-2ce8-4659-b319-05db94a75db1
# ╟─f3ceebd1-3408-4bc5-8f43-81b58b6a26d0
# ╟─1714e21a-76ba-4920-83c0-414e588de976
# ╟─b887b798-86a7-4069-bd80-655d331b6eb7
# ╟─a5c623bc-443c-4290-a9fe-542f7a92277c
# ╟─f5ef14f2-5ec7-4766-8b03-f9dfbf983c09
# ╟─48a2d101-0f34-48d6-b714-75782c472992
# ╟─70f7f3ec-35e4-44dc-9e87-876fa2a82ca6
# ╟─9ec459ef-1db2-4be8-b8ac-4f1fe28cf104
# ╟─6f3515aa-9d59-4517-bb2a-b02b3a5e32a4
# ╟─0af2bc14-ae5b-4f42-846b-ec9ee0a9ac0d
# ╟─f0254568-62a2-4c66-bd19-5b8ae6649ed7
# ╟─f04fbced-a57b-4637-a2e7-84a993d0efb9
# ╟─d6983e12-2749-4d4f-ac4b-9c57eae97de0
# ╟─138db6e6-95d1-4daa-ad6c-cbe071148600
# ╠═9d7b0e9b-4ca1-4ac5-a58e-363f6b56aa18
# ╠═8875e317-f725-44ce-ad84-d060d6c5fe20
# ╠═c3e69b43-1c0f-402b-b8ca-8ee53effe9ad
# ╠═1b2c3d4e-0003-4000-8000-000000000003
# ╠═ce2de7b7-733c-44d1-a421-0f4625a4fe7f
# ╠═d98203cb-6ebc-49e3-8a31-3c2284a6de98
# ╠═da4d5236-74ca-4d01-acb1-5e5e46088da7
# ╠═1131e71c-91be-4736-ad12-e301ce68cbf0
# ╠═4b583f40-4dd8-4d39-9d60-cb56a08cc48b
# ╟─0c289ea0-892e-4fce-b7d1-955e83a721d3
# ╠═0bdcc5b7-7fba-4998-a480-982a966efa14
# ╠═bb420070-bd40-4d2b-9661-f993534108e2
# ╠═3b010000-3000-4000-8000-000000000001
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c01
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c05
# ╠═f1a9c2d4-3b7e-48a1-9c2f-1d5e8a7b4c06
# ╠═4b8d515a-cb2f-452b-a77a-8ebe33048a40
# ╠═4f5b2649-ecb4-43a4-b90d-a3217f90aa66
# ╟─e815c644-dbc7-4708-8ae0-26232fed5637
# ╠═7769cb3b-9687-420e-9ab2-867d6eebe0d7
# ╠═4f659826-ff7b-4955-bc18-1ededd487711
# ╠═8b12f599-3cb4-4783-9d55-85829cf9923d
# ╠═0b9d475a-10d9-4950-ac6d-0eb449337d9b
# ╠═6a475dfb-8eb3-4d97-a77d-eb5b67732205
# ╠═812914c6-b191-4db1-8436-06890157bd24
# ╠═ca6f9042-9920-4900-aa95-3c161a4441f9
# ╠═2d772906-33a9-4f45-a1c3-a613e0a58e04
# ╠═d3272db3-34d2-4d95-81db-cab063a07c62
# ╠═cb6f9ce4-5e4c-4427-b1a0-ae1d68663158
# ╠═24c48661-4b13-4772-bee8-814ba041cd17
# ╠═5c0e7a52-6f0b-4d0e-9a35-2b1c8e4f7d10
# ╠═42f01af2-8589-4951-ba51-c0ce2e460cc6
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d01
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d02
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d03
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d04
# ╠═97a46395-1b10-4b95-83c0-8951a4efd918
# ╠═29cd86f4-5e43-44b5-9fbd-60cbd8223317
# ╠═3b73c678-b3da-47c2-afb4-d09c000cc3d7
# ╠═2fc822eb-6b2f-4aad-a2c8-9c6d781af228
# ╠═1656ba05-7de9-4321-aadc-aa7a7e1c7beb
# ╠═6f5dd6db-ff03-495a-a658-bc430ced74d6
# ╠═f85afd3e-126a-4931-897a-7585ecb2b0aa
# ╠═830f5c7f-3fd3-42ce-8b00-458161cd87c7
# ╠═e93ecba7-1cb2-4a5e-8725-8ad18bf64c8e
# ╠═351a2475-f485-4985-950b-57f95550b683
# ╠═5ed7450f-1503-4c28-8910-3e2362a100e5
# ╠═9e6a5ac9-418f-4707-8165-1c495be66bd9
# ╠═215e14e6-3739-421f-b890-c3958caf10e5
# ╠═5a1e2ede-bfb3-45c2-9160-bd9b7eff3d7b
# ╠═46c0c820-df37-4bd9-98e8-f89dcf4795fe
# ╠═62a75596-c142-422e-91da-30da4489b35f
# ╟─e6cee22e-8099-4382-aca4-3a265e944248
# ╠═a16657d4-d685-40c7-a255-aecd2e8c09dd
# ╠═cb386624-16cf-472a-9720-64611b0cf3ca
# ╠═0772ba7d-6729-47a1-a648-bb54230427dd
# ╠═20e95679-19dc-4f2a-9fe3-0ce668b5da22
# ╠═1c3bfced-1971-4a3c-b708-5e5108f27b84
# ╠═e04b6f5a-2536-480d-8825-a9434bd731c4
# ╠═42b86819-9f8a-46c8-afb7-76d5547fa770
# ╠═432a912c-6a0a-467d-b8ef-d5a727b58599
# ╠═d71a0491-360f-4f16-8507-5f1c408d2889
# ╠═7899c742-a0e4-4f9d-8b52-5677f337e1a3
# ╠═19fb2993-ecba-45e0-91a3-62d0f6571723
# ╠═d683820b-708a-4c58-b38e-0c05d3b34283
# ╠═7810caa2-f92b-4772-9378-b5038ab2f921
# ╠═42ce4fda-1f3c-4cdf-9bfe-838fc9abee4b
# ╠═bf825e91-1415-47e8-a0ba-ffa2d4eb1c33
# ╠═652f9126-f003-4dbc-a635-0cabb07fc72a
# ╠═2146eefe-c3f5-4126-ac5e-477017c01a13
# ╠═030687da-cdd9-48e5-8109-7ac5f2368bb4
# ╠═6093cc7e-04b1-4b56-82a9-b6af73147d98
# ╠═5b0e1c7a-6d2f-4b38-9a41-c3f7d2e85a10
# ╠═844ab07f-1ca0-46c2-9c17-500a83611f5f
# ╟─1a2da799-c68d-41cd-809a-ab6212fb11b7
# ╠═e4642280-1097-4dc3-a153-2271683ce9b6
# ╠═eb3183a3-f0b4-4b43-b56d-6fd0894b8045
# ╠═f88f17f7-653d-42bb-9562-e973ff8db731
# ╠═e27b6b0e-f0fe-46fb-9a62-84ae7d6c66be
# ╠═63b6b9eb-0095-4174-89e8-63ce0a24b973
# ╠═5c0de7a1-0b51-4c1e-8a01-31d5a0c4e101
# ╠═5c0de7a1-0b51-4c1e-8a01-31d5a0c4e102
# ╠═5c0de7a1-0b51-4c1e-8a01-31d5a0c4e103
# ╠═e8a8c75b-3c3b-4e45-862b-6f724dce8c91
# ╠═0bfbd44f-923b-4638-9fe8-c4aa5c05f4ea
# ╠═68b3483c-8e76-4bb7-b451-ba3754c88a06
# ╠═f2ca97a6-e047-4e83-9a5c-8cc503a82bb7
# ╠═16b63fee-d810-4c2e-993e-fe77d4dbb9fb
# ╠═d5326f7e-d6d3-42bc-8414-cea722486ab1
# ╠═93d6ad0c-be01-41e9-8ae1-8764bb0d895b
# ╠═fb96d827-915c-49c6-bdea-46a27ee21ee2
# ╠═6ded8806-d151-4531-945d-62705174b1fa
# ╠═9cc14fd2-4333-464c-82c7-ab6ba8d51523
# ╠═4542323a-30d0-4c19-ac5f-a3dfdefa60d4
# ╠═16b26f74-5d55-424f-bcf4-84c0e00f190c
# ╠═061660f2-8b1e-4150-a50a-eb9c0833026d
# ╠═e686ece2-d81f-4171-bd16-439992b85a25
# ╠═e462b14c-fadf-4a73-a2af-8d78aa39485d
# ╠═e08b0821-548a-4986-ac36-63ea9461fb72
# ╠═6f68682c-5b06-4be8-801d-fba072edb7c7
# ╠═f27c412a-e399-43c5-bbe2-ea551077533b
# ╠═47e51081-5ea7-49c6-b1f9-e5ff8dac9854
# ╠═4cf5a2ed-7498-46af-b2ba-4667b7a556d7
# ╠═a113bd27-71b7-4838-bba1-90e2d4120500
# ╠═80ebdbc5-7506-4260-971d-6835fc9972e7
# ╠═9c21a502-74c7-41f0-91c5-2c9b14693036
# ╟─1eff81fd-92f8-4102-b8a6-88d9b826c57a
# ╠═93c80a94-fc84-4c18-b004-907b67e9a3af
# ╠═11682ef7-dc92-476a-9511-ef5b71008f5f
# ╠═ea011b0a-e3a7-4d2f-809b-2df47a825fd5
# ╠═f94ff676-0cdf-4bdc-ae2c-a46896265513
# ╠═b2fa6fa0-377d-43a6-a424-9d6baefebc46
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d101
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d102
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d103
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d104
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d105
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d106
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d107
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d108
# ╠═c5a1f7d8-4e0b-4b6e-9d37-8a2f6b1c3e90
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d109
# ╠═a1d0c7e2-51b4-4f0e-9a63-2c7be0f4d110
# ╠═5c0de7a1-0b51-4c1e-8a01-31d5a0c4e105
# ╠═5c0de7a1-0b51-4c1e-8a01-31d5a0c4e106
# ╠═0de6379b-e5c4-4676-92d8-4c5b0c6bcdf9
# ╠═a94362ef-dc71-4ac1-96dd-d636f9bdde84
# ╠═c2cf2a82-bfe7-4f56-8131-287c1d0eb832
# ╠═8a1efb6d-7785-48a8-815b-e274f99f45b8
# ╠═abf99667-e59b-4864-b210-f41509c3e646
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d06
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d07
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d08
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d09
# ╠═d4755d51-3f70-4f8f-8fdc-e092c1023bbc
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d0a
# ╠═7ffe2554-6ea9-4c09-b984-756ee6668d03
# ╠═be6a1031-cf3f-4190-84c5-ba5b7b2d07e0
# ╠═8707f327-2166-438e-bdc1-b5076454034f
# ╠═35058539-432b-4cbb-8087-366adcc94902
# ╠═5c0de7a1-0b51-4c1e-8a01-31d5a0c4e104
# ╠═3294bd0a-be53-4132-abc6-236567b735cd
# ╠═48e4cc3c-30ae-4ba4-aa3c-b1cddb0a65a5
# ╠═8ffda6c0-7e61-4c95-a374-283a73ecf441
# ╟─ccfe8524-6343-48c5-826e-7ed483dbb8af
# ╠═8c251f5e-c020-4a9c-aaed-decee99b0d00
# ╠═802f3767-b471-414e-9155-9518edf3cc33
# ╠═d530fa6d-f62b-4802-a4ac-53f2a65da749
# ╠═d4e170de-ac3e-4321-ae0b-dccbe0fd0f5c
# ╠═375d7b50-706c-446d-a8d6-f52a8f8f5bf9
# ╠═6f2d8b14-95c7-4e0a-b3d1-7a4c2e9f5d05
# ╠═6791469b-2f43-400f-8f2c-190376ae79c0
# ╠═e2109a5a-8d30-487e-8951-78aa9aa95649
# ╠═8d3f6b1e-27c4-4e59-b8a0-61f0c9d2e735
# ╠═a81cc597-48dc-4e23-85f1-51bd4aaebe03
# ╠═f30ff59d-51e3-401d-8c09-3ab5fb217b12
# ╠═59e3760f-27df-4b17-80b3-bff9f2fc61f7
# ╠═e9c1d824-0127-4b68-9318-4b64e6129103
# ╠═fb64cce0-0151-40ca-833d-e5022d425970
# ╠═d3387571-b8ef-4c2c-9827-14c2522030eb
# ╟─20481f27-e2fa-4c8b-9c40-7ac77f5f3821
# ╠═5e0f3c1a-7b52-4d8e-9f46-2a8c61d7e934
# ╠═b1108f78-628c-49f9-b5be-bba7740ed83a
# ╠═7fc2f316-9e84-46ba-9fca-1eb564c42d55
# ╠═6223141d-2b09-48cc-bd39-b218567fbe63
# ╠═34e82ea1-8836-45a0-92bd-b9d7d5b467df
# ╠═de0d41c7-f97a-404e-a1f3-882e43e08eaa
# ╠═1b5e2e27-e382-4e11-891b-9f633729b45b
# ╠═907c5903-625e-4ed2-bbc6-f69f80d11892
# ╠═1d0a6290-e5d5-4893-a202-3cbbb7913edf
# ╠═368ced95-9513-4db0-a60c-defa9b58204d
# ╠═3f7c02d4-5e8b-4a16-9c70-b1d9a8e4f260
# ╠═d3a77699-9a71-4916-a0b1-a9022f88aba9
# ╠═19f5a055-952e-4e15-a352-61c07d1a8d6b
# ╠═7c8cb23d-c809-4a77-9b4d-a3373e3202e5
# ╠═5a2789e2-8cba-46e4-9664-871bb8dc62c4
# ╠═f187449e-569a-4899-b73f-f5cd8e22809e
# ╠═8b8eca3e-6fe5-4ffa-94db-432706f5e0ff
# ╠═009b01d3-536b-4473-87d7-4f85cc3bfcb7
# ╟─0efbcd41-f980-4b13-bb30-1f5ec154019b
# ╠═13a93b6d-e29e-4922-9683-de8e46fe199d
# ╠═588fbcb0-4fd6-4347-bf8c-0028fc57bf34
# ╠═588166c1-4fc5-4f0d-9998-e848fec4d931
# ╠═2caf3e3f-9c6a-4ad6-a42c-88bdcc826359
# ╠═e558ade3-d82a-456a-882c-f149cea278b8
# ╠═8c398028-249a-4f02-8357-1bfdff58dc74
# ╠═b97e726d-c949-4c20-89db-f67c94ff2110
# ╠═ae00f235-b0a4-4e98-acff-a83cd31b8da3
# ╠═062ed4d4-9bae-4681-934d-7c56b5ec8393
# ╠═7b2f50a1-d2df-43cb-ab59-3d0fc832cf86
# ╠═4de9497c-7a1a-435c-bdef-1130a1ad3dba
# ╠═18d6efff-2542-4937-be07-89f8031e27d9
# ╠═9107d774-87b1-4a50-a43c-484b2981a06e
# ╠═6d42dd8f-5635-47b7-92a3-32e981b3a2d9
# ╠═2b108ce7-a43c-4778-9dc6-c4cc4baf6762
# ╠═bd5ceb78-ae39-42a3-a748-8602f2633ddd
# ╠═a01c3b0e-628a-4a42-bb3f-d6c8243d6e83
# ╠═7eb0c336-73f8-4f78-a767-7b1075d531fc
# ╠═b28421a9-74b9-4285-94ae-c1b3369ef524
# ╠═8e80bb12-81de-48c6-9cb2-0265a52dff98
# ╠═c37c745b-38e2-47ed-a5cc-c01ced2826f1
# ╠═93ee1f1d-28e2-44bf-9722-6d5aba1ac24a
# ╠═99a90894-ca0f-453e-bdc8-2d6cd7e36b7b
# ╠═38d6f727-cc35-4f8e-b6b3-04980166994a
# ╠═38528273-42ef-4125-a754-2033727caf5d
# ╠═1c2ff9d2-b1c5-48b1-93e6-0dee2463644c
# ╠═ffc05890-129f-4194-a1dd-533730d89cce
# ╟─58321a68-3f73-4688-8f87-128b60164728
# ╠═c22efec4-87c7-4b83-b788-542b7879ed01
# ╠═e6b2d9c4-1a7f-43f8-8c56-0d9e5b3a2f71
# ╠═24a12cd0-ad0f-4b08-9f74-9675f28a671b
# ╠═fe5a7757-5ee0-40c6-862c-61f417962cd6
# ╠═78a10f9b-0f52-431f-ab9e-722bad2f8393
# ╠═4012d0c6-faff-424a-a052-b645e73e5fee
# ╠═039baad1-0523-467b-a1f2-efcbaeb252d1
# ╠═29432f63-e2a1-4f2a-983e-f7e080d1b25d
# ╠═45003344-0169-4506-98a4-94b359f0908c
