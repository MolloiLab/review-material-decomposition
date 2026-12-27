# Runs cells of the notebook in a script, so that no function is defined twice: `take(:name)` runs the cell that defines `name`,
# after the cells that it needs.

const ROOT = normpath(joinpath(@__DIR__, ".."))
const NOTEBOOK = joinpath(ROOT, "material_decomposition.jl")
const CELLS = map(split(read(NOTEBOOK, String), "# ╔═╡ ")[2:(end - 1)]) do text
    join(split(text, "\n")[2:end], "\n")
end

# The name that a cell defines.
function defined(code)
    m = match(
        r"^(?:#.*\n|\s*\n)*(?:const |function |struct )?([A-Za-z_]\w*)\s*(?:\(|=[^=]|\n)",
        code,
    )
    return isnothing(m) ? nothing : Symbol(m[1])
end
const HOME = Dict(defined(c) => c for c in CELLS if !isnothing(defined(c)))

names_in(x) = x isa Symbol ?
    [x] :
    x isa Expr ? reduce(vcat, map(names_in, x.args); init = Symbol[]) : Symbol[]

# Run the cell of `name` after the cells that it needs.
const DONE = Set{Symbol}()
function take(name::Symbol)
    (name in DONE || !haskey(HOME, name)) && return nothing
    push!(DONE, name)
    code = HOME[name]
    foreach(take, names_in(Meta.parseall(code)))
    include_string(Main, code, NOTEBOOK)
    return nothing
end
