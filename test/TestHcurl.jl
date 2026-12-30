# uses hdiv_test_coords from TestHdiv.jl
function test_hcurl_element(el)
  re = TypedReferenceFE(el, GaussLobattoLegendre(3))
  NB = num_boundaries(el)
  X = hdiv_test_coords(el)
  orientations = SVector{NB, Int}(ntuple(i -> isodd(i) ? 1 : -1, NB))

  @test boundary_dofs(re) == reshape(1:NB, 1, NB)
  @test num_cell_dofs(re) == NB
  @test interior_dofs(re) == Int[]
  @test size(dof_coordinates(re)) == (2, NB)

  # unit circulation along one side and none along the others
  circulations = zeros(NB, NB)
  for f in 1:NB
    edge = X[:, mod1(f + 1, NB)] - X[:, f]
    for q in 1:num_surface_quadrature_points(re)
      interps = @inferred MappedHcurlSurfaceInterpolants(re, X, q, f)
      circulations[:, f] += interps.JxW * interps.N * interps.t
      @test interps.t ≈ edge / norm(edge)
      @test interps.N_reduced ≈ (interps.N * interps.t)[SVector{1, Int}(f)]
    end
  end
  @test circulations ≈ I

  # Stokes' theorem
  curl_integral = zeros(NB)
  for q in 1:num_cell_quadrature_points(re)
    interps = @inferred MappedHcurlInterpolants(re, X, q)
    signed = @inferred MappedHcurlInterpolants(cell_interpolants(re, q), X, orientations)
    curl_integral += interps.JxW * interps.curlN_X
    @test signed.N ≈ orientations .* interps.N
    @test signed.curlN_X ≈ orientations .* interps.curlN_X
  end
  @test curl_integral ≈ ones(NB)

  # reference and physical curls against finite differences
  h = 1e-6
  fd_curl(N, x) = (N(x + [h, 0.])[:, 2] - N(x - [h, 0.])[:, 2] - N(x + [0., h])[:, 1] + N(x - [0., h])[:, 1]) / 2h
  for ξ in ([0.2, 0.3], [0.5, 0.1])
    curlN = ReferenceFiniteElements.shape_function_curl(el, ξ)
    @test curlN ≈ fd_curl(ξ -> ReferenceFiniteElements.shape_function_value(el, ξ), ξ) atol = 1e-8

    mapped(ξ) = MappedHcurlInterpolants(_interpolants_at(HcurlInterpolants, el, ξ), X)
    function N_X(x)
      ξ_x = ξ
      for _ in 1:20
        F = X * _interpolants_at(HcurlInterpolants, el, ξ_x).geometry_∇N_ξ
        ξ_x = ξ_x - F \ (mapped(ξ_x).X_q - x)
      end
      return mapped(ξ_x).N
    end
    @test mapped(ξ).curlN_X ≈ fd_curl(N_X, Vector(mapped(ξ).X_q)) atol = 1e-7
  end

  # gradients of the vertex functions are in the space on any element, with the
  # differences between the vertices as dofs
  g_el = geometry_element(re)
  for ξ in ([0.2, 0.3], [0.5, 0.1]), n in 1:NB
    interps = MappedHcurlInterpolants(_interpolants_at(HcurlInterpolants, el, ξ), X)
    nodal = MappedH1OrL2Interpolants(_interpolants_at(H1OrL2Interpolants, g_el, ξ), X)
    dofs = [(mod1(f + 1, NB) == n) - (f == n) for f in 1:NB]
    @test interps.N' * dofs ≈ nodal.∇N_X[n, :]
    @test dot(interps.curlN_X, dofs) ≈ 0. atol = 1e-14
  end
  return nothing
end

@testset "Nedelec first kind - $el" for el in (Quad{NedelecFirstKind, 0}(), Tri{NedelecFirstKind, 0}())
  test_hcurl_element(el)
end
