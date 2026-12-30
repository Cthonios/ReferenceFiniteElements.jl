# parallelograms and triangles are affine images of the reference elements, so
# Lagrange polynomials of degree k still contain all polynomials of degree k
l2_test_coords(::Tri) = SMatrix{2, 3, Float64, 6}(0.1, 0.2, 1.4, 0.3, 0.5, 1.1)
l2_test_coords(::Quad) = SMatrix{2, 4, Float64, 8}(0., 0., 2., 0.5, 2.5, 1.6, 0.5, 1.1)

function test_l2_element(el)
  PD = polynomial_degree(el)
  re = TypedReferenceFE(el, GaussLobattoLegendre(2 * PD + 2), L2Interpolants)
  X = l2_test_coords(el)
  @test geometry_element(re) == linear_element(el)
  @test geometry_element(TypedReferenceFE(el, GaussLegendre(2))) == el

  # the L2 projection of u = a + b x + c y^k, or of a constant for k = 0, is u itself
  b_x = PD == 0 ? 0. : 0.7
  u(x) = 0.3 + b_x * x[1] - 1.1 * x[2]^PD
  ∇u(x) = SVector{2, Float64}(b_x, -1.1 * PD * x[2]^max(PD - 1, 0))
  NN = num_cell_dofs(el)
  M, b = zeros(NN, NN), zeros(NN)
  area = 0.
  for q in 1:num_cell_quadrature_points(re)
    interps = @inferred MappedH1OrL2Interpolants(re, X, q)
    @test interps.X_q ≈ X * cell_interpolants(re, q).geometry_N
    M += interps.JxW * interps.N * interps.N'
    b += interps.JxW * u(interps.X_q) * interps.N
    area += interps.JxW
  end
  u_el = M \ b
  for q in 1:num_cell_quadrature_points(re)
    interps = MappedH1OrL2Interpolants(cell_interpolants(re, q), X)
    @test dot(u_el, interps.N) ≈ u(interps.X_q)
    @test interps.∇N_X' * u_el ≈ ∇u(interps.X_q) atol = 1e-12
  end
  e1, e2 = X[:, 2] - X[:, 1], X[:, end] - X[:, 1]
  @test area ≈ abs(e1[1] * e2[2] - e1[2] * e2[1]) / (el isa Tri ? 2 : 1)
end

@testset "L2 interpolants" begin
  for el in (Tri{Lagrange, 0}(), Tri{Lagrange, 1}(), Tri{Lagrange, 2}(),
             Quad{Lagrange, 0}(), Quad{Lagrange, 1}(), Quad{Lagrange, 2}())
    test_l2_element(el)
  end
end
