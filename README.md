<div align="center">

<h1 align="center">Basis Material Decomposition Methods in Computed Tomography</h1>

<p><strong>A tutorial review and systematic map, as an animated notebook.</strong></p>

<p>
<a href="https://github.com/MolloiLab/review-material-decomposition/actions/workflows/CI.yml"><img src="https://github.com/MolloiLab/review-material-decomposition/actions/workflows/CI.yml/badge.svg" alt="CI"></a>
<a href="https://molloilab.github.io/review-material-decomposition/"><img src="https://img.shields.io/badge/notebook-live-blue.svg" alt="Live notebook"></a>
<a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-green.svg" alt="License: MIT"></a>
</p>

</div>

Calcium and contrast agent can have the same CT number. Basis material decomposition describes tissue with a few chosen materials and estimates how much of each one is present. This notebook explains the four families of methods (projection domain, image domain, one step, and learning-based) with the same simulated patients, one notation, and first-year calculus.

**[Read it in the browser](https://molloilab.github.io/review-material-decomposition/)**

| | |
| :---: | :---: |
| <img src="docs/assets/examples/patient.png" alt="A patient, the photon counts, and four material maps" width="440"><br>From a patient to material maps | <img src="docs/assets/examples/one_ray.png" alt="Photons of one ray from the tube to the detector" width="440"><br>One ray and its equation |
| <img src="docs/assets/examples/every_ray.png" alt="Water and calcium on each ray, and the two maps" width="440"><br>Every ray, then one map per material | <img src="docs/assets/examples/chest_maps.png" alt="Soft tissue, lipid, contrast agent, and calcium maps of a chest" width="440"><br>Four material maps of a chest from two images |

Every picture is one moment of an animation in the notebook. CT images are gray. Each material has its own color: blue for water or soft tissue, yellow for lipid, purple for contrast agent, and copper for calcium. In a map, black means none of the material, and a brighter color means more of it.

## What is inside

| Section | Question |
| :--- | :--- |
| [1. Introduction](https://molloilab.github.io/review-material-decomposition/introduction/) | Why is one CT image not enough? |
| [2. Literature](https://molloilab.github.io/review-material-decomposition/literature/) | Which methods exist, and how were they tested? |
| [3. Physical model](https://molloilab.github.io/review-material-decomposition/model/) | What does the scanner measure? |
| [4. Projection domain](https://molloilab.github.io/review-material-decomposition/projection-domain/) | What if each ray is solved first? |
| [5. Image domain](https://molloilab.github.io/review-material-decomposition/image-domain/) | What if the images are reconstructed first? |
| [6. One step](https://molloilab.github.io/review-material-decomposition/one-step/) | What if both are done together? |
| [7. Learning](https://molloilab.github.io/review-material-decomposition/learning/) | What can a network learn from examples? |
| [8. Single energy](https://molloilab.github.io/review-material-decomposition/single-energy/) | What must be assumed when there is only one reading? |
| [9. Comparison](https://molloilab.github.io/review-material-decomposition/comparison/) | Which method fits which question? |
| [10. Conclusion](https://molloilab.github.io/review-material-decomposition/conclusion/) | What does the whole path look like in three equations? |

## Run it yourself

The notebook needs Julia 1.13 and [Pluto](https://plutojl.org/).

```bash
git clone https://github.com/MolloiLab/review-material-decomposition
cd review-material-decomposition
julia -e 'using Pkg; Pkg.add("Pluto"); using Pluto; Pluto.run(notebook="material_decomposition.jl")'
```

The longer simulations are saved in `data/`. Each `scripts/generate_*.jl` file makes them again.
The literature search and its labels are in `results/`. The scripts `fetch_literature.jl`, `fetch_references.jl`, and `sort_literature.jl` made them.

## Build the website

[Snapshot.jl](https://github.com/GroupTherapyOrg/Snapshot.jl) runs and exports the notebook, and [Therapy.jl](https://github.com/GroupTherapyOrg/Therapy.jl) builds the pages. GitHub does this after every change on `main`. To preview the website on your computer:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=snapshot-build -e 'using Pkg; Pkg.instantiate()'
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=snapshot-build snapshot-build/build_notebook.jl
julia --project=docs docs/app.jl dev
```

## Credits

- The chest is a slice of the XCAT phantom by W. P. Segars et al. ([Med. Phys. 37, 4902, 2010](https://doi.org/10.1118/1.3480985)), published by [XCIST](https://github.com/xcist/phantoms-voxelized) under the BSD-3-Clause license.
- The X-ray spectra and attenuation data come from [BasisSimulator.jl](https://github.com/MolloiLab/BasisSimulator.jl), and the figures are drawn with [WasmMakie.jl](https://github.com/GroupTherapyOrg/WasmMakie.jl).
- [MIT license](LICENSE)
