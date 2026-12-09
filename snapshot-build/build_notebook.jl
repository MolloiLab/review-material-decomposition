# Export material_decomposition.jl as a native Therapy.jl fragment + WasmGC islands.
#
# Run from repo root:
#   julia --project=snapshot-build snapshot-build/build_notebook.jl [out_dir]

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
push!(LOAD_PATH, REPO_ROOT)

using Snapshot

const NB_PATH = joinpath(REPO_ROOT, "material_decomposition.jl")
const OUT_DIR = length(ARGS) >= 1 ? abspath(ARGS[1]) : joinpath(REPO_ROOT, "docs", "notebooks-static")

mkpath(OUT_DIR)
println("Exporting $(NB_PATH) -> $(OUT_DIR) ...")

out = Snapshot.export_notebook(
    NB_PATH;
    output_dir = OUT_DIR,
    islands = true,
    verify = true,
    oracle_samples = 4,
    theme_picker = false,
    fragment = true,
    fragment_dependencies = :host,
    assets_base = "__MD_ASSETS_BASE__",
    max_wasm_size_per_group = 6_000_000,
)

println("Export complete: $(out)")
