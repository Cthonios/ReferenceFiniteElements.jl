# uses _nodes_matrix and _physical_nodes from TestJLArrays.jl and hdiv_test_coords from TestHdiv.jl

function _test_all_forms(f, re, X, U, q, expected)
  NF = size(U, 1)
  interps = map_interpolants(re, X, q)
  u_static = SMatrix{NF, size(U, 2), Float64, length(U)}(U)
  @test (@inferred f(interps, u_static)) ≈ expected
  @test (@inferred f(interps, vec(u_static))) ≈ expected
  @test (@inferred f(re, X, u_static, q)) ≈ expected
  # any other array needs the number of components
  for u_el in (U, vec(U), view(hcat(U, U), :, axes(U, 2)))
    @test (@inferred f(interps, u_el, Val(NF))) ≈ expected
    @test (@inferred f(re, Matrix(X), u_el, q, Val(NF))) ≈ expected
  end
  @test_throws DimensionMismatch f(interps, zeros(length(U) + 1), Val(NF))
end

function test_h1_or_l2_interpolation(re, X, nodes)
  ND = dimension(re)
  for NF in (1, 2, 3)
    a = collect(1.:NF)
    B = [0.3 * i - 0.2 * j for i in 1:NF, j in 1:ND]
    U = a .+ B * nodes
    for q in 1:num_cell_quadrature_points(re)
      X_q = map_interpolants(re, X, q).X_q
      _test_all_forms(interpolate_field_values, re, X, U, q, a + B * X_q)
      _test_all_forms(interpolate_field_gradients, re, X, U, q, B)
      u_q, ∇u_q = @inferred interpolate_field_values_and_gradients(re, X, U, q, Val(NF))
      @test u_q ≈ a + B * X_q && ∇u_q ≈ B
      @test u_q isa SVector{NF, Float64} && ∇u_q isa SMatrix{NF, ND, Float64, NF * ND}
      # the values do not need the geometry
      @test interpolate_field_values(cell_interpolants(re, q), U, Val(NF)) ≈ u_q
    end
  end
end

# sum of the gradients over a mesh in global arrays
function _sum_of_gradients(re, X, U, conns, NF)
  total = zero(SMatrix{2, 2, Float64, 4})
  for e in axes(conns, 2), q in 1:num_cell_quadrature_points(re)
    total += interpolate_field_gradients(re, X, U, conns, e, q, NF)
  end
  return total
end

@testset "Interpolation - H1 - $el" for el in H1_ELEMENTS
  X, _ = _physical_nodes(_nodes_matrix(el))
  test_h1_or_l2_interpolation(TypedReferenceFE(el, GaussLegendre(2)), X, X)
  test_h1_or_l2_interpolation(TypedReferenceFE(el, GaussLegendre(2), H1OrL2InterpolantsWithHessians), X, X)
end

@testset "Interpolation - L2 - $el" for el in (Quad{Lagrange, 1}(), Tri{Lagrange, 1}(), Hex{Lagrange, 1}(), Tet{Lagrange, 1}())
  X, _ = _physical_nodes(_vertex_nodes(el))
  test_h1_or_l2_interpolation(TypedReferenceFE(el, GaussLegendre(2), L2Interpolants), X, X)
end

@testset "Interpolation - H(div) and H(curl) - $el" for el in (
  Quad{RaviartThomas, 0}(), Tri{RaviartThomas, 0}(), Hex{RaviartThomas, 0}(), Tet{RaviartThomas, 0}(),
  Quad{NedelecFirstKind, 0}(), Tri{NedelecFirstKind, 0}()
)
  re = TypedReferenceFE(el, GaussLegendre(2))
  X = hdiv_test_coords(el)
  U = [0.3 * i - 0.2 * j for i in 1:2, j in 1:num_cell_dofs(re)]
  for q in 1:num_cell_quadrature_points(re)
    interps = map_interpolants(re, X, q)
    _test_all_forms(interpolate_field_values, re, X, U, q, U * Matrix(interps.N))
    if el isa Union{Quad{NedelecFirstKind, 0}, Tri{NedelecFirstKind, 0}}
      _test_all_forms(interpolate_field_curls, re, X, U, q, U * Vector(interps.curlN_X))
    else
      _test_all_forms(interpolate_field_divergences, re, X, U, q, U * Vector(interps.divN_X))
    end
  end
end

@testset "Interpolation on a mesh" begin
  re = TypedReferenceFE(Quad{Lagrange, 1}(), GaussLegendre(2))
  X = [0. 1. 2. 0. 1.1 2.; 0. 0. 0. 1. 1. 1.2]
  conns = [1 2; 2 3; 5 6; 4 5]
  B = [1. 2.; 3. 4.]
  U = B * X
  @test element_coordinates(re, X, conns, 2) == X[:, conns[:, 2]]
  @test (@inferred element_field(re, U, conns, 2, Val(2))) == U[:, conns[:, 2]]
  @test element_field(re, vec(U), conns, 2, Val(2)) == U[:, conns[:, 2]]
  @test _sum_of_gradients(re, X, U, conns, Val(2)) ≈ 8 * B
  @test (@allocated _sum_of_gradients(re, X, U, conns, Val(2))) == 0
end

@testset "Quadrature point accessors" begin
  re = TypedReferenceFE(Quad{Lagrange, 2}(), GaussLegendre(2), H1OrL2InterpolantsWithHessians)
  NQ, NQ_S = num_cell_quadrature_points(re), num_surface_quadrature_points(re)
  @test re.cell_interps isa H1OrL2InterpolantsWithHessians
  @test re.cell_interps isa CellH1OrL2InterpolantsWithHessians
  @test re.surf_interps isa SurfaceH1OrL2InterpolantsWithHessians
  @test re.cell_interps.w isa Vector{Float64} && re.surf_interps.w isa Matrix{Float64}
  @test (@inferred cell_interpolants(re, 2)).N == re.cell_interps.N[:, 2]
  @test surface_interpolants(re, 2, 3).∇N_ξ == re.surf_interps.∇N_ξ[:, :, 2, 3]
  @test surface_interpolants(re, 2, 3).∇∇N_ξ == re.surf_interps.∇∇N_ξ[:, :, :, 2, 3]
  @test propertynames(cell_interpolants(re, 1)) == (:w, :ξ, :N, :∇N_ξ, :∇∇N_ξ)
  @test_throws BoundsError cell_interpolants(re, NQ + 1)
  @test_throws BoundsError surface_interpolants(re, NQ_S + 1, 1)
  @test_throws BoundsError boundary_dofs(re, 5)
  @test (@inferred boundary_dofs(re, 2)) === SVector{3, Int}(2, 3, 6)
end

_integrate_ones(re, X) = sum(q -> map_interpolants(re, X, q).JxW, 1:num_cell_quadrature_points(re))
_integrate_ones(re, X, elements) = with_typed_reference_fe(re -> _integrate_ones(re, X), re, elements)

# in a function, since the result is otherwise boxed
function _integrate_ones_allocations(re, X, elements)
  _integrate_ones(re, X, elements)
  return @allocated _integrate_ones(re, X, elements)
end

@testset "ReferenceFEs of different elements" begin
  for type in (H1OrL2Interpolants, H1OrL2InterpolantsWithHessians, L2Interpolants)
    els = type == L2Interpolants ? (Quad{Lagrange, 1}(), Tet{Lagrange, 2}()) : H1_ELEMENTS
    res = [ReferenceFE(el, rule, type) for el in els for rule in (GaussLegendre(2), GaussLobattoLegendre(1))]
    @test isconcretetype(eltype(res))
    @test map(element, res) == [el for el in els for _ in 1:2]
  end

  elements = (Tri{Lagrange, 1}(), Quad{Lagrange, 2}(), Hex{Lagrange, 1}())
  for el in elements
    re = ReferenceFE(el, GaussLegendre(2))
    typed = @inferred TypedReferenceFE(el, re)
    @test typed === TypedReferenceFE(re)
    static = cell_reference_fe(typed)
    nq = num_cell_quadrature_points(re)
    @test num_cell_quadrature_points(typed) == nq
    @test (@inferred (re -> Val(num_cell_quadrature_points(re)))(static)) === Val(nq)
    @test cell_shape_function_value(static, nq) == cell_shape_function_value(typed, nq)
    @test (dimension(re), num_cell_dofs(re)) == (dimension(typed), num_cell_dofs(typed)) == (dimension(el), num_cell_dofs(el))
    @test boundary_dofs(re, 2) == boundary_dofs(typed, 2)
    X, detA = _physical_nodes(_nodes_matrix(el))
    X = Matrix(X)
    @test (@inferred _integrate_ones(re, X, elements)) ≈ _integrate_ones(re, X) ≈ q_weight_sum(el) * detA
    @test _integrate_ones_allocations(re, X, elements) == 0
    @test_throws ArgumentError _integrate_ones(re, X, (Tet{Lagrange, 1}(),))
  end
end
