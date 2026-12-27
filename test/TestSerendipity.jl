serendipity_monomials(x) = [1., x[1], x[2], x[1]^2, x[1] * x[2], x[2]^2, x[1]^2 * x[2], x[1] * x[2]^2]

function test_serendipity_dof_interface(el)
  re = ReferenceFE(el, GaussLegendre(3))
  @test re.cell_interps isa Vector{<:StaticH1OrL2Interpolants}
  @test polynomial_type(el) == Serendipity
  @test polynomial_degree(el) == 2
  @test num_cell_dofs(el) == num_cell_dofs(re) == 8
  @test num_interior_dofs(el) == 0
  @test interior_dofs(el) == Int[]
  @test boundary_dofs(el) == [1 2 3 4; 2 3 4 1; 5 6 7 8]
  @test boundary_dofs(re) == [SVector{3, Int}(c) for c in eachcol(boundary_dofs(el))]
  @test all(f -> num_dofs_on_boundary(el, f) == 3, 1:4)

  Xs = dof_coordinates(el)
  @test Xs[:, 1:4] == vertex_coordinates(el)[1:2, :]
  for (f, (a, b)) in enumerate(eachcol(edge_vertices(el)))
    @test Xs[:, boundary_dofs(el)[3, f]] ≈ (Xs[:, a] + Xs[:, b]) / 2
  end
end

function test_serendipity_shape_functions(el)
  N(ξ) = ReferenceFiniteElements.shape_function_value(el, ξ)
  ∇N(ξ) = ReferenceFiniteElements.shape_function_gradient(el, ξ)
  ∇∇N(ξ) = ReferenceFiniteElements.shape_function_hessian(el, ξ)
  Xs = dof_coordinates(el)

  @test reduce(hcat, N.(eachcol(Xs))) ≈ I atol = 1e-14

  coeffs = reduce(hcat, serendipity_monomials.(eachcol(Xs)))
  for ξ in ([0.2, 0.3], [-0.7, 0.1], [0.9, -0.8], [-0.4, -0.6], [0., 0.])
    @test coeffs * N(ξ) ≈ serendipity_monomials(ξ) atol = 1e-14
    @test sum(∇N(ξ); dims = 1) ≈ zeros(1, 2) atol = 1e-14
    @test sum(∇∇N(ξ); dims = 1) ≈ zeros(1, 2, 2) atol = 1e-14
    @test ∇N(ξ) ≈ _fd_gradient(el, ξ) atol = 1e-8
    @test ∇∇N(ξ) ≈ _fd_hessian(el, ξ) atol = 1e-8
  end

  # x^2 y^2 is in the space of the nine node quad but not in this one
  ξ = [0.2, 0.3]
  @test !isapprox(dot(Xs[1, :].^2 .* Xs[2, :].^2, N(ξ)), ξ[1]^2 * ξ[2]^2; atol = 1e-2)
end

# On an edge the trace is that of the three node edge, so the element conforms
# with other quadratic elements
function test_serendipity_edge_trace(el)
  Xs = dof_coordinates(el)
  for f in 1:num_boundaries(el)
    bd = boundary_dofs(el)[:, f]
    for s in (-1., -0.35, 0., 0.6, 1.)
      ξ = (1 - s) / 2 * Xs[:, bd[1]] + (1 + s) / 2 * Xs[:, bd[2]]
      N = ReferenceFiniteElements.shape_function_value(el, ξ)
      @test N[bd] ≈ ReferenceFiniteElements.shape_function_value(boundary_element(el, f), s) atol = 1e-14
      @test N[setdiff(1:8, bd)] ≈ zeros(5) atol = 1e-14
    end
  end
end

function test_serendipity_mapped(el)
  re = ReferenceFE(el, GaussLegendre(3))
  A = SMatrix{2, 2, Float64, 4}(1.3, 0.1, 0.2, 0.9)
  X = A * SMatrix{2, 8, Float64, 16}(dof_coordinates(el))

  u(x) = 1 + 2 * x[1] - x[2] + x[1]^2 - 3 * x[1] * x[2] + 0.5 * x[2]^2
  ∇u(x) = [2 + 2 * x[1] - 3 * x[2], -1 - 3 * x[1] + x[2]]
  u_el = u.(eachcol(X))
  area = 0.
  for q in 1:num_cell_quadrature_points(re)
    interps = @inferred MappedH1OrL2Interpolants(re, X, q)
    @test dot(u_el, interps.N) ≈ u(interps.X_q)
    @test interps.∇N_X' * u_el ≈ ∇u(interps.X_q)
    area += interps.JxW
  end
  @test area ≈ 4 * det(A)

  for (f, (a, b)) in enumerate(eachcol(edge_vertices(el)))
    len = 0.
    for q in 1:num_surface_quadrature_points(re)
      interps = MappedH1OrL2SurfaceInterpolants(re, X, q, f)
      @test sum(interps.N_reduced) ≈ 1.
      @test dot(u_el[boundary_dofs(re, f)], interps.N_reduced) ≈ u(interps.X_q)
      len += interps.JxW
    end
    @test len ≈ norm(X[:, b] - X[:, a])
  end
end

# two rigid translations and a rotation, plus one hourglass mode for the 2 x 2 rule
function test_serendipity_stiffness_rank(el)
  X = SMatrix{2, 8, Float64, 16}(dof_coordinates(el))
  for (degree, n_zero) in ((2, 4), (3, 3))
    re = ReferenceFE(el, GaussLegendre(degree))
    K = zeros(16, 16)
    for q in 1:num_cell_quadrature_points(re)
      interps = MappedH1OrL2Interpolants(re, X, q)
      B = zeros(3, 16)
      B[1, 1:2:end] = interps.∇N_X[:, 1]
      B[2, 2:2:end] = interps.∇N_X[:, 2]
      B[3, 1:2:end] = interps.∇N_X[:, 2]
      B[3, 2:2:end] = interps.∇N_X[:, 1]
      K += interps.JxW * B' * B
    end
    λs = eigvals(Symmetric(K))
    @test count(<(1e-12 * λs[end]), λs) == n_zero
  end
end

@testset "Serendipity - Quad8" begin
  el = Quad{Serendipity, 2}()
  test_topology_interface_quad(Serendipity, 2; edge_interp_type = Lagrange)
  test_serendipity_dof_interface(el)
  test_serendipity_shape_functions(el)
  test_serendipity_edge_trace(el)
  test_serendipity_mapped(el)
  test_serendipity_stiffness_rank(el)
  test_l2_element(el)
  for type in (StaticH1OrL2Interpolants, StaticH1OrL2InterpolantsWithHessians)
    for q_rule in (GaussLegendre(2), GaussLegendre(3), GaussLobattoLegendre(2), GaussLobattoLegendre(3))
      test_ref_fe(Quad, Serendipity, 2, q_rule; interpolants_type = type)
    end
  end
end

hex20_monomials(x) = [
  1., x[1], x[2], x[3],
  x[1]^2, x[2]^2, x[3]^2, x[1] * x[2], x[2] * x[3], x[3] * x[1],
  x[1]^2 * x[2], x[1]^2 * x[3], x[2]^2 * x[1], x[2]^2 * x[3], x[3]^2 * x[1], x[3]^2 * x[2],
  x[1] * x[2] * x[3], x[1]^2 * x[2] * x[3], x[1] * x[2]^2 * x[3], x[1] * x[2] * x[3]^2
]

function test_hex20_dof_interface(el)
  re = ReferenceFE(el, GaussLegendre(3))
  @test re.cell_interps isa Vector{<:StaticH1OrL2Interpolants}
  @test num_cell_dofs(el) == num_cell_dofs(re) == 20
  @test num_interior_dofs(el) == 0
  @test interior_dofs(el) == Int[]
  @test all(f -> num_dofs_on_boundary(el, f) == 8, 1:6)
  # side node table of HEX20 in the Exodus manual
  @test boundary_dofs(re) == [
    [1, 2, 6, 5, 9, 14, 17, 13], [2, 3, 7, 6, 10, 15, 18, 14],
    [3, 4, 8, 7, 11, 16, 19, 15], [1, 5, 8, 4, 13, 20, 16, 12],
    [1, 4, 3, 2, 12, 11, 10, 9], [5, 6, 7, 8, 17, 18, 19, 20]
  ]

  Xs = dof_coordinates(el)
  @test Xs[:, 1:8] == vertex_coordinates(el)
  edges = [(1, 2), (2, 3), (3, 4), (4, 1), (1, 5), (2, 6), (3, 7), (4, 8), (5, 6), (6, 7), (7, 8), (8, 5)]
  for (n, (a, b)) in enumerate(edges)
    @test Xs[:, 8 + n] == (Xs[:, a] + Xs[:, b]) / 2
  end
end

function test_hex20_shape_functions(el)
  N(ξ) = ReferenceFiniteElements.shape_function_value(el, ξ)
  ∇N(ξ) = ReferenceFiniteElements.shape_function_gradient(el, ξ)
  ∇∇N(ξ) = ReferenceFiniteElements.shape_function_hessian(el, ξ)
  Xs = dof_coordinates(el)

  @test reduce(hcat, N.(eachcol(Xs))) ≈ I atol = 1e-14

  coeffs = reduce(hcat, hex20_monomials.(eachcol(Xs)))
  @test rank(coeffs) == 20
  for ξ in ([0.2, 0.3, -0.5], [-0.7, 0.1, 0.4], [0.9, -0.8, 0.6], [-0.4, -0.6, -0.9], [0., 0., 0.])
    @test coeffs * N(ξ) ≈ hex20_monomials(ξ) atol = 1e-14
    @test sum(∇N(ξ); dims = 1) ≈ zeros(1, 3) atol = 1e-14
    @test sum(∇∇N(ξ); dims = 1) ≈ zeros(1, 3, 3) atol = 1e-14
    @test ∇N(ξ) ≈ _fd_gradient(el, ξ) atol = 1e-8
    @test ∇∇N(ξ) ≈ _fd_hessian(el, ξ) atol = 1e-8
  end
end

# On a face the trace is that of the eight node quad, with the nodes in the same order
function test_hex20_face_trace(el)
  Xs = dof_coordinates(el)
  for f in 1:num_boundaries(el)
    bd = boundary_dofs(el)[:, f]
    for s in ([0.3, -0.6], [-0.8, 0.5], [1., 0.2], [0., 0.])
      N_quad = ReferenceFiniteElements.shape_function_value(boundary_element(el, f), s)
      N = ReferenceFiniteElements.shape_function_value(el, Xs[:, bd] * N_quad)
      @test N[bd] ≈ N_quad atol = 1e-14
      @test N[setdiff(1:20, bd)] ≈ zeros(12) atol = 1e-14
    end
  end
end

function test_hex20_mapped(el)
  re = ReferenceFE(el, GaussLegendre(3))
  A = SMatrix{3, 3, Float64, 9}(1.3, 0.1, -0.2, 0.2, 0.9, 0.5, -0.4, 0.3, 1.7)
  X = A * SMatrix{3, 20, Float64, 60}(dof_coordinates(el))

  u(x) = 1 + 2 * x[1] - x[2] + 0.5 * x[3] + x[1]^2 - 3 * x[1] * x[2] + 0.5 * x[3]^2 + x[2] * x[3]
  ∇u(x) = [2 + 2 * x[1] - 3 * x[2], -1 - 3 * x[1] + x[3], 0.5 + x[3] + x[2]]
  u_el = u.(eachcol(X))
  volume = 0.
  for q in 1:num_cell_quadrature_points(re)
    interps = @inferred MappedH1OrL2Interpolants(re, X, q)
    @test dot(u_el, interps.N) ≈ u(interps.X_q)
    @test interps.∇N_X' * u_el ≈ ∇u(interps.X_q)
    volume += interps.JxW
  end
  @test volume ≈ 8 * det(A)

  for f in 1:num_boundaries(el), q in 1:num_surface_quadrature_points(re)
    interps = MappedH1OrL2SurfaceInterpolants(re, X, q, f)
    @test sum(interps.N_reduced) ≈ 1.
    @test dot(u_el[boundary_dofs(re, f)], interps.N_reduced) ≈ u(interps.X_q)
  end
end

# six rigid body modes, plus six spurious modes for the 2 x 2 x 2 rule
function test_hex20_stiffness_rank(el)
  X = SMatrix{3, 20, Float64, 60}(dof_coordinates(el))
  for (degree, n_zero) in ((2, 12), (3, 6))
    re = ReferenceFE(el, GaussLegendre(degree))
    K = zeros(60, 60)
    for q in 1:num_cell_quadrature_points(re)
      interps = MappedH1OrL2Interpolants(re, X, q)
      B = zeros(6, 60)
      for i in 1:3
        B[i, i:3:end] = interps.∇N_X[:, i]
      end
      for (row, (i, j)) in enumerate(((1, 2), (2, 3), (3, 1)))
        B[3 + row, i:3:end] = interps.∇N_X[:, j]
        B[3 + row, j:3:end] = interps.∇N_X[:, i]
      end
      K += interps.JxW * B' * B
    end
    λs = eigvals(Symmetric(K))
    @test count(<(1e-12 * λs[end]), λs) == n_zero
  end
end

@testset "Serendipity - Hex20" begin
  el = Hex{Serendipity, 2}()
  test_topology_interface_hex(Serendipity, 2)
  test_hex20_dof_interface(el)
  test_hex20_shape_functions(el)
  test_hex20_face_trace(el)
  test_hex20_mapped(el)
  test_hex20_stiffness_rank(el)
  for type in (StaticH1OrL2Interpolants, StaticH1OrL2InterpolantsWithHessians)
    for q_rule in (GaussLegendre(2), GaussLegendre(3), GaussLobattoLegendre(2), GaussLobattoLegendre(3))
      test_ref_fe(Hex, Serendipity, 2, q_rule; interpolants_type = type)
    end
  end
end

@testset "Serendipity - degree 1 is Lagrange" begin
  for type in (Quad, Hex)
    el = type{Serendipity, 1}()
    @test el === type{Lagrange, 1}()
    @test ReferenceFE(el, GaussLegendre(2)) isa ReferenceFE{type{Lagrange, 1}}
  end
end
