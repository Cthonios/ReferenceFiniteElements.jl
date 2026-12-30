function test_hex_dof_interface(el)
  p = polynomial_degree(el)
  Xs = dof_coordinates(el)
  bd = boundary_dofs(el)
  @test size(Xs) == (3, num_cell_dofs(el))
  @test Xs[:, 1:8] == vertex_coordinates(el)
  @test allunique(eachcol(Xs))
  @test size(bd) == (num_dofs_on_boundary(el, 1), 6)
  @test bd[1:4, :] == face_vertices(el)
  for f in 1:6
    on_face = [dot(boundary_normals(el)[:, f], X) ≈ 1 for X in eachcol(Xs)]
    @test sort(bd[:, f]) == findall(on_face)
  end
  @test interior_dofs(el) == findall(X -> maximum(abs, X) < 1 - 1e-12, collect(eachcol(Xs)))
  @test length(interior_dofs(el)) == num_interior_dofs(el) == (p - 1)^3
end

function test_hex_shape_functions(el)
  N(ξ) = ReferenceFiniteElements.shape_function_value(el, ξ)
  ∇N(ξ) = ReferenceFiniteElements.shape_function_gradient(el, ξ)
  ∇∇N(ξ) = ReferenceFiniteElements.shape_function_hessian(el, ξ)
  p = polynomial_degree(el)
  Xs = dof_coordinates(el)
  monomials(x) = vec([x[1]^a * x[2]^b * x[3]^c for a in 0:p, b in 0:p, c in 0:p])
  coeffs = reduce(hcat, monomials.(eachcol(Xs)))

  @test reduce(hcat, N.(eachcol(Xs))) ≈ I atol = 1e-12
  for ξ in ([0.2, 0.3, 0.4], [-0.7, 0.1, -0.5], [0.9, -0.8, 0.6])
    @test coeffs * N(ξ) ≈ monomials(ξ) atol = 1e-12
    @test ∇N(ξ) ≈ _fd_gradient(el, ξ) atol = 1e-7
    @test ∇∇N(ξ) ≈ _fd_hessian(el, ξ) atol = 1e-7
  end
end

# On a face the trace is that of the boundary element, with the nodes in the same order
function test_hex_face_trace(el)
  Xs = dof_coordinates(el)
  for f in 1:num_boundaries(el)
    bd = boundary_dofs(el)[:, f]
    for s in ([0.3, -0.6], [-0.8, 0.5])
      N_quad = ReferenceFiniteElements.shape_function_value(boundary_element(el, f), s)
      N = ReferenceFiniteElements.shape_function_value(el, Xs[:, bd] * N_quad)
      @test N[bd] ≈ N_quad atol = 1e-12
      @test N[setdiff(eachindex(N), bd)] ≈ zeros(length(N) - length(bd)) atol = 1e-12
    end
  end
end

@testset "Hex{Lagrange, $p}" for p in 1:4
  el = Hex{Lagrange, p}()
  test_hex_dof_interface(el)
  test_hex_shape_functions(el)
  test_hex_face_trace(el)
end

@testset "Hex{Lagrange, 2} - HEX27" begin
  el = Hex{Lagrange, 2}()
  re = ReferenceFE(el, GaussLegendre(3))
  # node list of each side from ex_get_side_set_node_list in the Exodus library
  @test collect(eachcol(boundary_dofs(re))) == [
    [1, 2, 6, 5, 9, 14, 17, 13, 26], [2, 3, 7, 6, 10, 15, 18, 14, 25],
    [3, 4, 8, 7, 11, 16, 19, 15, 27], [1, 5, 8, 4, 13, 20, 16, 12, 24],
    [1, 4, 3, 2, 12, 11, 10, 9, 22], [5, 6, 7, 8, 17, 18, 19, 20, 23]
  ]
  @test interior_dofs(el) == [21]
  @test dof_coordinates(el)[:, 1:20] == dof_coordinates(Hex{Serendipity, 2}())

  A = SMatrix{3, 3, Float64, 9}(1.3, 0.1, -0.2, 0.2, 0.9, 0.5, -0.4, 0.3, 1.7)
  X = A * SMatrix{3, 27, Float64, 81}(dof_coordinates(el))
  volume = sum(q -> MappedH1OrL2Interpolants(re, X, q).JxW, 1:num_cell_quadrature_points(re))
  @test volume ≈ 8 * det(A)
end
