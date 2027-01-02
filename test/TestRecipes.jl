# Plots defines this, which is not loaded here
RecipesBase.is_key_supported(::Symbol) = true

_series(args...; kwargs...) = RecipesBase.apply_recipe(Dict{Symbol, Any}(kwargs...), args...)
# the recipes for shape functions return another object with a recipe
_shape_function_series(args...; kwargs...) = _series(only(only(_series(args...)).args); kwargs...)

@testset "Dof coordinates" begin
  els = [
    [Quad{Lagrange, p}() for p in 0:4]; [Tri{Lagrange, p}() for p in 0:4]; [Tet{Lagrange, p}() for p in 0:2];
    Tri{EnrichedLagrange, 2}(); Tet{EnrichedLagrange, 2}()
  ]
  for el in els
    X = dof_coordinates(el)
    @test size(X) == (dimension(el), num_cell_dofs(el))
    N = H1OrL2Interpolants(el, X, zeros(size(X, 2))).N
    @test N ≈ I atol = 1e-12
  end
end

@testset "Plot recipes" begin
  q_rule = GaussLegendre(2)
  for el in (
    Edge{Lagrange, 3}(), Quad{Lagrange, 2}(), Quad{Serendipity, 2}(), Tri{Lagrange, 3}(), Tri{EnrichedLagrange, 2}(),
    Hex{Lagrange, 2}(), Tet{Lagrange, 2}(), Quad{RaviartThomas, 0}(), Tri{NedelecFirstKind, 0}(), Tet{RaviartThomas, 0}()
  )
    re = ReferenceFE(el, q_rule)
    # edges, dofs and quadrature points
    series = _series(re)
    @test length(series) == 3
    @test length(series[2].args) == max(dimension(re), 2)
    @test length(series[2].args[1]) == num_cell_dofs(re)
    @test length(series[3].args[1]) == num_cell_quadrature_points(re)
    @test length(_series(re; quadrature_points = false)) == 2
  end
  # one of the weights is negative
  @test length(_series(ReferenceFE(Tri{Lagrange, 1}(), GaussLegendre(3)))) == 4

  re = ReferenceFE(Edge{Lagrange, 2}(), q_rule)
  for ds in ((), (1,), (1, 1))
    series = _shape_function_series(re, :, ds...)
    @test length(series) == 4
    ξs, Ns = series[3].args
    @test extrema(ξs) == (-1., 1.)
    # N = 1 - ξ^2
    exact = (1 .- ξs.^2, -2 .* ξs, fill(-2., length(ξs)))[length(ds) + 1]
    @test Ns ≈ exact
  end

  for el in (Quad{Lagrange, 2}(), Tri{Lagrange, 2}()), ds in ((), (1,), (1, 2))
    re = ReferenceFE(el, q_rule)
    @test length(_shape_function_series(re, :, ds...)) == 2 * num_cell_dofs(re)
    # the field and the edges of the element, with one value per polygon
    attributes, args = let s = first(_shape_function_series(re, 2, ds...; resolution = 4)); s.plotattributes, s.args end
    @test count(isnan, args[1]) == length(attributes[:fill_z]) == 16
    surface = first(_shape_function_series(re, 2, ds...; seriestype = :surface, resolution = 4))
    @test length(surface.plotattributes[:connections]) == 16
  end

  re = ReferenceFE(Tri{RaviartThomas, 0}(), q_rule)
  @test first(_shape_function_series(re, 1)).plotattributes[:seriestype] == :quiver
  @test_throws ArgumentError _series(re, 1, 1)
  @test_throws ArgumentError _series(re, 4)
  @test_throws ArgumentError _series(ReferenceFE(Hex{Lagrange, 1}(), q_rule), 1)
  @test_throws ArgumentError _series(ReferenceFE(Edge{Lagrange, 1}(), q_rule), 1, 2)
end
