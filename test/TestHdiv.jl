# an element with no parallel sides where possible
hdiv_test_coords(::Tri) = SMatrix{2, 3, Float64, 6}(0.1, 0.2, 1.4, 0.3, 0.5, 1.1)
hdiv_test_coords(::Quad) = SMatrix{2, 4, Float64, 8}(0., 0., 2., 0.1, 1.7, 1.5, -0.2, 1.1)

function test_hdiv_element(el)
  re = ReferenceFE(el, GaussLobattoLegendre(3))
  NB = num_boundaries(el)
  X = hdiv_test_coords(el)
  orientations = SVector{NB, Int}(ntuple(i -> isodd(i) ? 1 : -1, NB))

  @test boundary_dofs(re) == [SVector{1, Int}(f) for f in 1:NB]
  @test num_cell_dofs(re) == NB
  @test interior_dofs(re) == Int[]
  @test size(dof_coordinates(re)) == (2, NB)

  # unit flux out of one side and none through the others
  fluxes = zeros(NB, NB)
  normals = zeros(2)
  for f in 1:NB
    for q in 1:num_surface_quadrature_points(re)
      interps = @inferred MappedHdivSurfaceInterpolants(re, X, q, f)
      fluxes[:, f] += interps.JxW * interps.N * interps.n
      normals += interps.JxW * interps.n
      @test interps.N_reduced ≈ (interps.N * interps.n)[SVector{1, Int}(f)]
    end
  end
  @test fluxes ≈ I
  @test normals ≈ zeros(2) atol = 1e-14

  # divergence theorem
  div_integral = zeros(NB)
  area = 0.
  for q in 1:num_cell_quadrature_points(re)
    interps = @inferred MappedHdivInterpolants(re, X, q)
    signed = @inferred MappedHdivInterpolants(re.cell_interps[q], X, orientations)
    div_integral += interps.JxW * interps.divN_X
    area += interps.JxW
    @test signed.N ≈ orientations .* interps.N
    @test signed.divN_X ≈ orientations .* interps.divN_X
  end
  x, y = X[1, :], X[2, :]
  @test area ≈ sum(x[i] * y[mod1(i + 1, NB)] - x[mod1(i + 1, NB)] * y[i] for i in 1:NB) / 2
  @test div_integral ≈ ones(NB)

  # divergence against finite differences
  for ξ in ([0.2, 0.3], [0.5, 0.1])
    N(ξ) = ReferenceFiniteElements.shape_function_value(el, ξ)
    h = 1e-6
    fd = (N(ξ + [h, 0.])[:, 1] - N(ξ - [h, 0.])[:, 1] + N(ξ + [0., h])[:, 2] - N(ξ - [0., h])[:, 2]) / 2h
    @test ReferenceFiniteElements.shape_function_divergence(el, ξ) ≈ fd atol = 1e-8
  end

  # constant fields are in the space on affine elements
  el isa Tri || return nothing
  u = [0.7, -1.3]
  dofs = [sum(1:num_surface_quadrature_points(re)) do q
    interps = MappedHdivSurfaceInterpolants(re, X, q, f)
    interps.JxW * dot(u, interps.n)
  end for f in 1:NB]
  for q in 1:num_cell_quadrature_points(re)
    interps = MappedHdivInterpolants(re, X, q)
    @test interps.N' * dofs ≈ u
    @test dot(interps.divN_X, dofs) ≈ 0. atol = 1e-14
  end
  return nothing
end

@testset "Raviart-Thomas - $el" for el in (Quad{RaviartThomas, 0}(), Tri{RaviartThomas, 0}())
  test_hdiv_element(el)
end
