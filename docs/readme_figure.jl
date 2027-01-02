# Draws the figure of the README: julia --project=docs docs/readme_figure.jl
ENV["GKSwstype"] = "100"
using Plots, ReferenceFiniteElements

rule = GaussLegendre(2)
quad = ReferenceFE(Quad{Lagrange, 2}(), rule)
plot(
    plot(quad),
    plot(quad, 9; seriestype = :surface),
    plot(ReferenceFE(Tri{Lagrange, 2}(), rule), 4),
    plot(ReferenceFE(Edge{Lagrange, 3}(), rule), :; legend = :outertop, legend_columns = -1),
    plot(ReferenceFE(Hex{Serendipity, 2}(), rule); quadrature_points = false),
    plot(ReferenceFE(Tri{RaviartThomas, 0}(), rule), 2);
    layout = (2, 3), size = (1200, 750), dpi = 110,
    left_margin = 4Plots.mm, bottom_margin = 4Plots.mm, top_margin = 2Plots.mm
)
savefig(joinpath(@__DIR__, "src", "assets", "readme.png"))
