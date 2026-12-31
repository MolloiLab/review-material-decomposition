# Rules for reading and sorting the records

Each record is a paper about X-ray computed tomography (CT). You get the title, year, journal, and abstract. Read each record and
write one line for it. Judge only from the text of the record. Do not guess from what you remember about a paper. If the text
does not say something, write `?` (or leave the list empty, as stated below).

**Material decomposition** means: CT data are turned into the amounts of two or more materials or basis functions (path
lengths, volume or mass fractions, densities, or basis images such as water/iodine or photoelectric/Compton). It includes the images made from
such a result (iodine map, virtual non-contrast image, virtual non-calcium image, material density image, K-edge image of a contrast agent, uric acid map).
Not enough by itself: only virtual monoenergetic images, only effective atomic number or electron density, only CT numbers at two energies, or
only denoising/reconstruction of energy channels without separating materials.

## Field `k`: the kind of paper (exactly one)

| Code | Meaning |
|---|---|
| `M` | **Method.** The paper proposes, extends, or technically compares a way to compute the material decomposition itself: an algorithm, a calibration, a statistical estimator, a noise reduction built into or applied to the decomposition, a network, or a correction whose purpose is a better decomposition. |
| `E` | **Evaluation.** The paper measures how accurate or precise the material decomposition of an existing scanner or existing method is (phantom, simulation, or known truth), or studies a scanner, detector, spectrum, dose, or contrast agent with material decomposition as the main measured result. It proposes no new decomposition method. |
| `U` | **Use.** The paper uses decomposed images or values to answer a medical or biological question (diagnosis, treatment, tissue composition). |
| `R` | **Review**, tutorial, guideline, or editorial in which material decomposition is a subject. |
| `X` | **Excluded.** See field `x`. |

If a paper proposes a method and also tests it or uses it in patients, it is `M`. If the main point is the diagnostic value in patients, it is `U`,
also when accuracy against a clinical reference is reported.

## Field `x`: the reason for exclusion (only for `X`, else `-`)

| Code | Meaning |
|---|---|
| `ct` | Not X-ray CT (planar radiography, mammography or breast tomosynthesis without CT, DXA, MRI, PET alone, neutron imaging) |
| `md` | No material decomposition: it is absent, or only mentioned as background or as a possible future use |
| `med` | Object is not medical or biological (luggage, cargo, rocks, batteries, industrial parts, food, art) |
| `other` | Not a scientific paper, or the text is too short to judge |

A general method that is not tied to an object, or that uses standard phantoms, counts as medical.

## The next fields only for `M` and `E`. For `U`, `R`, and `X` write `-` in each.

**Field `d`: the domain in which the materials are separated.** One or more letters. Decide from what the method does, also when the words "image domain" or "projection domain" are absent.

| Code | Meaning |
|---|---|
| `P` | **Projection domain.** Raw data, photon counts, sinograms, or line integrals are separated ray by ray, before the image is reconstructed. Basis sinograms or basis path lengths are estimated first. |
| `I` | **Image domain.** Reconstructed CT images (CT numbers, attenuation values, energy-bin images, virtual monoenergetic images) are separated voxel by voxel or region by region, also with regularization, clustering, or a network that receives images. |
| `O` | **One step (joint).** Material images are found directly from raw data in one calculation: model-based or statistical iterative reconstruction of material images, joint reconstruction and decomposition, or a trained network that goes directly from raw data to material images. |
| `?` | The text does not allow a decision (common for papers that use the software of a commercial scanner). |

Give the domain of the method that the paper proposes. Methods that serve only as the comparison do not count. Write two letters, for example `PI`, only if the paper proposes methods in both, or if comparing the domains is its main purpose. A method that first separates sinograms and then
improves the material images in a second step is `P`. A material reconstruction that only takes basis sinograms as input is `P`. A
network that uses both sinograms and images is `O` if it is trained as one unit, otherwise `PI`.

**Field `l`: learning.** `1` if the decomposition uses machine learning (neural network, deep learning, dictionary learning, support vector machine, random forest), else `0`.

**Field `i`: the input to the decomposition.** One or more letters: `S` one spectrum with one reading (single-energy CT, also when a network creates the second energy), `D` two
spectra or two energy readings (dual-energy: dual-source, voltage switching, dual-layer, split filter, two scans, two bins), `B` three or more readings (photon-counting with
three or more bins, multibin, multi-energy, triple-energy), `?` not stated. "Photon-counting" or "spectral CT" without a number of bins is `?`.

**Field `t`: on what it was tested.** All letters that apply: `S` computer simulation or digital phantom, `P` physical phantom or
known samples, `A` animals, specimens, or tissue samples, `H` scans of living humans or patient images (also patient images used as a basis for simulated data: then `S` and `H`
only if real two-energy or real raw patient data were decomposed, otherwise only `S`). `?` if not stated.

## Field `m`: the materials that are separated or measured. For `M`, `E`, and `U`; `-` for `R` and `X`.

Letters, all that apply: `i` iodine or iodinated contrast, `c` calcium, bone, hydroxyapatite, or calcified plaque, `w` water or soft tissue, `f` fat or adipose tissue, `g` gadolinium, `a` gold, `u`
uric acid or urate, `o` any other material (iron, bismuth, plastic, photoelectric/Compton basis, other contrast agents). `?` if no material is named, or only "contrast agent" or "basis materials". List only the materials that are separated or measured, not the water that fills a phantom or a material that stands for another one (aluminum used as bone is `c`).

## Cases that need care

- **Title without abstract:** sort from the title if it is clear enough (`?` for what it does not say). Use `X|other` only if the title does not allow a decision about `k`.
- **CT or not:** if neither title nor abstract mentions CT, tomography, or reconstruction of slices, it is `X|ct`.
- **Reconstruction or denoising of energy channels:** `M` if material maps or basis images are also a reported result, with `d` for the step that separates the materials. Otherwise `X|md`.
- **Electron density, effective atomic number, stopping power:** included only if the amounts of two materials or basis functions are computed on the way or reported. Otherwise `X|md`.
- **New scan protocols, spectra, energy thresholds, contrast agents, or detectors:** `E`, unless the decomposition calculation itself is new.
- **`M` or `E`:** a paper that gives the calculation for a new kind of decomposition (for example K-edge imaging from energy bins) is `M`, also when it is called a feasibility study. A paper that applies a known calculation to a new detector is `E`.
- **Abstract does not fit the title** (wrong abstract in the database): sort from the title.
- **`d` not stated:** use `?`. Do not infer it from words such as "iterative" or "least squares" alone. But "applied to CT images", "voxel", "pixel-wise", "Hounsfield units", or "volume conservation in each voxel" indicate `I`, and "sinogram", "projection data", "line integrals", or "detector counts" indicate `P` or `O`.
- **`t`:** a phantom or "experimental data" without further detail is `P`. "Simulated", "numerical", "digital", or "virtual" is `S`.
- **`i`:** list the input of the main method. Do not list inputs that are only mentioned as background.

## Output

One line per record, in the order of the file, with eight fields separated by `|` and no spaces:

    id|k|x|d|l|i|t|m

Examples:

    r0001|M|-|I|1|D|SH|wc
    r0002|U|-|-|-|-|-|i
    r0003|X|md|-|-|-|-|-
    r0004|E|-|?|0|D|P|i
    r0005|R|-|-|-|-|-|-

In `literature_labels.csv`, reader A is Claude Sonnet 5.6, reader B is Claude Haiku 5.5, and the final label was decided by Claude Opus 5.6 where A and B differ.

## Additions for the third reader, who decided the records on which the two readers differ

- **`R` or `X|md`:** a review is `R` if the abstract names material decomposition, or one of its products (such as iodine maps or virtual non-contrast images), as a topic or as a capability that the review describes. It is `X|md` if the abstract has only words such as "spectral CT" or "dual-energy CT" without materials or decomposition.
- **K-edge imaging and K-edge subtraction:** included if the result is an image or an amount of the contrast agent or element. Two images at energies around the K-edge that are subtracted count as an image-domain decomposition of dual-energy data.
- **Stone, plaque, or urate typing:** included if material images or a material classification from two or more energies is used (`U` in patients or for diagnosis, `E` for specimens or phantoms).
- **CT number ratios, spectral curves, effective atomic number, monoenergetic images alone:** `X|md`. Together with iodine concentration or another material amount: included.
- **`U` or `E`:** patients and a clinical question is `U`. Accuracy of a decomposed quantity against a known truth, or in a phantom or specimen, is `E`.
- **`M` or `E`:** is the calculation that separates the materials, or a step added to improve it, the contribution of the paper? Then `M`. Otherwise `E`.
- **`M` or `U`:** a detection, segmentation, or prediction algorithm that takes finished material images as its input is `U`.
- **`X|med`:** only if the abstract is about objects outside medicine and biology. A general method shown on rock or metal samples is `X|med`. A general method without a named object, or with solutions of medical contrast agents, is not.
- **Splitting of the domain:** separate each energy-bin image after reconstruction is `I`, also when the reconstruction itself is new. Iterative reconstruction that uses the polychromatic model and returns material images is `O`.

## Tests with human decisions

Human experts have already sorted a part of this literature for published reviews. Their decisions test the labels of the two readers.

**Studies of systematic reviews** (`literature_human_studies.csv`). The studies come from the tables of included studies in ten systematic reviews in PubMed Central. All studies with a PubMed record were used, except that studies on deep-learning reconstruction were drawn at random until both groups had the same size. The two readers sorted the mixed list with the rules above and without knowing the source.

| Selected for | Reviews |
|---|---|
| A result of material decomposition (iodine quantification, virtual non-contrast, virtual non-calcium, hemorrhage or contrast agent) | PMC7602017, PMC9705483, PMC12957155, PMC13164143, PMC10621111 |
| Another topic (contrast-enhanced mammography, deep-learning reconstruction) | PMC13858765, PMC13369599, PMC11043676, PMC11781595, PMC9038933 |

**Families of methods** (`literature_human_families.csv`). The review of Bousse et al. (doi:10.1109/trpms.2023.3314131) describes methods in the sections image-based, projection-based, and one-step material decomposition. The table lists every method that is cited in these sections with the family for which it is cited. A method that is cited for two families has both. Two methods in the one-step section (Xu 2014 and Liu 2015) are cited there as examples of the reconstruction of decomposed projections, so their family is projection. The test uses methods with one family that the readers included and whose abstract states the domain.
