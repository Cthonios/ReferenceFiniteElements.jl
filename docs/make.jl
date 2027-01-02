# draw figures without a display
ENV["GKSwstype"] = "100"

using Documenter
using Plots
using ReferenceFiniteElements

default(; dpi = 130, left_margin = 4Plots.mm, bottom_margin = 4Plots.mm, top_margin = 2Plots.mm)

DocMeta.setdocmeta!(ReferenceFiniteElements, :DocTestSetup, :(using ReferenceFiniteElements); recursive=true)

makedocs(;
    modules=[ReferenceFiniteElements],
    authors="Craig M. Hamel <cmhamel32@gmail.com> and contributors",
    repo="https://github.com/Cthonios/ReferenceFiniteElements.jl/blob/{commit}{path}#{line}",
    sitename="ReferenceFiniteElements.jl",
    format=Documenter.HTML(;
        repolink="https://github.com/Cthonios/ReferenceFiniteElements.jl",
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://cthonios.github.io/ReferenceFiniteElements.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "Quick start" => "quick_start.md",
        "Learn finite elements" => [
            "learn/shape_functions.md",
            "learn/quadrature.md",
            "learn/mapping.md",
            "learn/poisson.md",
            "learn/vector_elements.md",
        ],
        "Manual" => [
            "element_types.md",
            "quadrature_rules.md",
            "interpolation.md",
            "plotting.md",
            "storage_types.md",
        ],
        "Adding an element" => "developer.md",
        "API reference" => "api.md",
    ],
)

deploydocs(;
    repo="github.com/Cthonios/ReferenceFiniteElements.jl",
    devbranch="main",
)
