_vertex_nodes(el) = SMatrix{dimension(el), num_vertices_per_cell(el), Float64}(
  vertex_coordinates(el)[1:dimension(el), :]
)
_with_edge_midpoints(el) = hcat(
  _vertex_nodes(el),
  reduce(hcat, [(_vertex_nodes(el)[:, a] + _vertex_nodes(el)[:, b]) / 2 for (a, b) in eachcol(edge_vertices(el))])
)
_nodes_matrix(el) = dof_coordinates(el)
_nodes_matrix(el::Union{Tri{Lagrange, 1}, Tet{Lagrange, 1}}) = _vertex_nodes(el)
_nodes_matrix(el::Union{Tri{Lagrange, 2}, Tet{Lagrange, 2}}) = _with_edge_midpoints(el)
_nodes_matrix(el::Union{Tri{EnrichedLagrange, 2}, Tet{EnrichedLagrange, 2}}) = Float64.(reduce(hcat, RFE._nodes(el)))
function _nodes_matrix(el::Quad{Lagrange, PD}) where PD
  x = dof_coordinates(Edge{Lagrange, PD}())
  return [x[node[d]] for d in 1:2, node in RFE._node_indices(el)]
end

# affine image of the nodes, with all entries of the Jacobian nonzero
function _physical_nodes(nodes)
  ND, NN = size(nodes)
  A = [i == j ? 1. + 0.1 * i : 0.05 * (i + 2 * j) for i in 1:ND, j in 1:ND]
  return SMatrix{ND, NN, Float64, ND * NN}(A * nodes), det(A)
end

# columns of the outputs are quadrature points, so that they are all plain matrices
@inline function _store!(out, x, q)
  for i in eachindex(x)
    @inbounds out[i, q] = x[i]
  end
end

@kernel function _cell_ref_fe_kernel!(JxW, X_q, N, dN, re, X)
  q = @index(Global)
  mapped = MappedH1OrL2Interpolants(re, X, q)
  JxW[q] = mapped.JxW
  _store!(X_q, mapped.X_q, q)
  _store!(N, mapped.N, q)
  _store!(dN, mapped.∇N_X, q)
end

@kernel function _hessian_kernel!(H, re)
  q = @index(Global)
  _store!(H, cell_shape_function_hessian(re, q), q)
end

@kernel function _surface_kernel!(JxW, X_q, N, n, re, X, NQ)
  I = @index(Global)
  q, f = mod1(I, NQ), (I - 1) ÷ NQ + 1
  mapped = MappedH1OrL2SurfaceInterpolants(re, X, q, f)
  JxW[I] = mapped.JxW
  _store!(X_q, mapped.X_q, I)
  _store!(N, mapped.N_reduced, I)
  _store!(n, mapped.n, I)
end

@kernel function _hdiv_kernel!(JxW, X_q, N, divN, re, X)
  q = @index(Global)
  mapped = MappedHdivInterpolants(re, X, q)
  JxW[q] = mapped.JxW
  _store!(X_q, mapped.X_q, q)
  _store!(N, mapped.N, q)
  _store!(divN, mapped.divN_X, q)
end

@kernel function _hdiv_surface_kernel!(JxW, X_q, N, n, re, X, NQ)
  I = @index(Global)
  q, f = mod1(I, NQ), (I - 1) ÷ NQ + 1
  mapped = MappedHdivSurfaceInterpolants(re, X, q, f)
  JxW[I] = mapped.JxW
  _store!(X_q, mapped.X_q, I)
  _store!(N, mapped.N_reduced, I)
  _store!(n, mapped.n, I)
end

@kernel function _hcurl_kernel!(JxW, X_q, N, curlN, re, X)
  q = @index(Global)
  mapped = MappedHcurlInterpolants(re, X, q)
  JxW[q] = mapped.JxW
  _store!(X_q, mapped.X_q, q)
  _store!(N, mapped.N, q)
  _store!(curlN, mapped.curlN_X, q)
end

@kernel function _hcurl_surface_kernel!(JxW, X_q, N, t, re, X, NQ)
  I = @index(Global)
  q, f = mod1(I, NQ), (I - 1) ÷ NQ + 1
  mapped = MappedHcurlSurfaceInterpolants(re, X, q, f)
  JxW[I] = mapped.JxW
  _store!(X_q, mapped.X_q, I)
  _store!(N, mapped.N_reduced, I)
  _store!(t, mapped.t, I)
end

@kernel function _interpolation_kernel!(JxW, u, du, re, X, U, conns)
  q = @index(Global)
  x_el = element_coordinates(re, X, conns, 1)
  JxW[q] = map_interpolants(re, x_el, q).JxW
  u_q, ∇u_q = interpolate_field_values_and_gradients(re, X, U, conns, 1, q, Val(2))
  _store!(u, u_q, q)
  _store!(du, ∇u_q, q)
end

# runs the kernel on n work items with outputs of the given numbers of rows
function _run_kernel(ArrayType, kernel, n, rows, args...)
  JxW = ArrayType(zeros(n))
  outs = map(m -> ArrayType(fill(NaN, m, n)), rows)
  backend = KA.get_backend(JxW)
  kernel(backend)(JxW, outs..., args...; ndrange = n)
  KA.synchronize(backend)
  return Array(JxW), map(Array, outs)
end

_columns(f, items) = reduce(hcat, map(x -> vec(collect(f(x))), items))

function _adapted(ArrayType, re)
  re_dev = adapt(ArrayType, re)
  for interps in (:cell_interps, :surf_interps)
    host, dev = getfield(re, interps), getfield(re_dev, interps)
    for name in fieldnames(typeof(host))
      @test getfield(host, name) isa Array{Float64}
      @test getfield(dev, name) isa ArrayType{Float64}
      @test Array(getfield(dev, name)) == getfield(host, name)
    end
  end
  @test re_dev.boundary_normals isa ArrayType
  @test re_dev.boundary_dofs isa ArrayType
  @test element(re_dev) == element(re)
  return re_dev
end

function test_cell_kernels(ArrayType, re, nodes, volume)
  re_dev = _adapted(ArrayType, re)
  X, detA = _physical_nodes(nodes)
  ND, NN, NQ = dimension(re), num_cell_dofs(re), num_cell_quadrature_points(re)
  host = [MappedH1OrL2Interpolants(re, X, q) for q in 1:NQ]
  rows = (ND, NN, NN * ND)
  JxW, (X_q, N, dN) = _run_kernel(ArrayType, _cell_ref_fe_kernel!, NQ, rows, re_dev, X)
  @test JxW ≈ map(m -> m.JxW, host)
  @test sum(JxW) ≈ volume * detA
  @test X_q ≈ _columns(m -> m.X_q, host)
  @test N ≈ _columns(m -> m.N, host)
  @test dN ≈ _columns(m -> m.∇N_X, host)
  return re_dev
end

# all inputs are plain device arrays, with an element of a larger mesh in reverse order
function test_interpolation_kernel(ArrayType, re, re_dev, nodes)
  X, _ = _physical_nodes(nodes)
  ND, NN, NQ = dimension(re), num_cell_dofs(re), num_cell_quadrature_points(re)
  X_mesh = hcat(zeros(ND, 3), reverse(Matrix(X); dims = 2))
  conns = reshape(collect(NN + 3:-1:4), NN, 1)
  a = [1.; -2.]
  B = [0.3 * i - 0.2 * j for i in 1:2, j in 1:ND]
  U = a .+ B * X_mesh
  JxW, (u, du) = _run_kernel(
    ArrayType, _interpolation_kernel!, NQ, (2, 2 * ND), re_dev, map(ArrayType, (X_mesh, U, conns))...
  )
  host = [map_interpolants(re, X, q) for q in 1:NQ]
  @test JxW ≈ map(m -> m.JxW, host)
  @test u ≈ _columns(m -> a + B * m.X_q, host)
  @test du ≈ _columns(_ -> B, host)
end

function test_surface_kernel(ArrayType, re, re_dev, nodes)
  X, _ = _physical_nodes(nodes)
  NQ, NB = num_surface_quadrature_points(re), num_boundaries(re)
  host = vec([MappedH1OrL2SurfaceInterpolants(re, X, q, f) for q in 1:NQ, f in 1:NB])
  # faces of an element may not differ in their number of dofs
  rows = (dimension(re), length(first(host).N_reduced), length(first(host).n))
  JxW, (X_q, N, n) = _run_kernel(ArrayType, _surface_kernel!, NQ * NB, rows, re_dev, X, NQ)
  @test JxW ≈ map(m -> m.JxW, host)
  @test X_q ≈ _columns(m -> m.X_q, host)
  @test N ≈ _columns(m -> m.N_reduced, host)
  @test n ≈ _columns(m -> m.n, host)
end

function test_hessian_kernel(ArrayType, el, nodes)
  re = TypedReferenceFE(el, GaussLegendre(2), H1OrL2InterpolantsWithHessians)
  re_dev = test_cell_kernels(ArrayType, re, nodes, q_weight_sum(el))
  NQ = num_cell_quadrature_points(re)
  H = ArrayType(fill(NaN, num_cell_dofs(re) * dimension(re)^2, NQ))
  _hessian_kernel!(KA.get_backend(H))(H, re_dev; ndrange = NQ)
  KA.synchronize(KA.get_backend(H))
  @test Array(H) ≈ _columns(q -> cell_shape_function_hessian(re, q), 1:NQ)
end

function test_hdiv_kernels(ArrayType, el)
  re = TypedReferenceFE(el, GaussLegendre(2))
  re_dev = _adapted(ArrayType, re)
  X, detA = _physical_nodes(_vertex_nodes(el))
  ND, NN, NQ = dimension(re), num_cell_dofs(re), num_cell_quadrature_points(re)
  host = [MappedHdivInterpolants(re, X, q) for q in 1:NQ]
  JxW, (X_q, N, divN) = _run_kernel(ArrayType, _hdiv_kernel!, NQ, (ND, ND * NN, NN), re_dev, X)
  @test JxW ≈ map(m -> m.JxW, host)
  @test sum(JxW) ≈ q_weight_sum(el) * detA
  @test X_q ≈ _columns(m -> m.X_q, host)
  @test N ≈ _columns(m -> m.N, host)
  @test divN ≈ _columns(m -> m.divN_X, host)

  NQ, NB = num_surface_quadrature_points(re), num_boundaries(re)
  host = vec([MappedHdivSurfaceInterpolants(re, X, q, f) for q in 1:NQ, f in 1:NB])
  JxW, (X_q, N, n) = _run_kernel(ArrayType, _hdiv_surface_kernel!, NQ * NB, (ND, 1, ND), re_dev, X, NQ)
  @test JxW ≈ map(m -> m.JxW, host)
  @test X_q ≈ _columns(m -> m.X_q, host)
  @test N ≈ _columns(m -> m.N_reduced, host)
  @test n ≈ _columns(m -> m.n, host)
end

function test_hcurl_kernels(ArrayType, el)
  re = TypedReferenceFE(el, GaussLegendre(2))
  re_dev = _adapted(ArrayType, re)
  X, _ = _physical_nodes(_vertex_nodes(el))
  NN, NQ = num_cell_dofs(re), num_cell_quadrature_points(re)
  host = [MappedHcurlInterpolants(re, X, q) for q in 1:NQ]
  JxW, (X_q, N, curlN) = _run_kernel(ArrayType, _hcurl_kernel!, NQ, (2, 2 * NN, NN), re_dev, X)
  @test JxW ≈ map(m -> m.JxW, host)
  @test X_q ≈ _columns(m -> m.X_q, host)
  @test N ≈ _columns(m -> m.N, host)
  @test curlN ≈ _columns(m -> m.curlN_X, host)

  NQ, NB = num_surface_quadrature_points(re), num_boundaries(re)
  host = vec([MappedHcurlSurfaceInterpolants(re, X, q, f) for q in 1:NQ, f in 1:NB])
  JxW, (X_q, N, t) = _run_kernel(ArrayType, _hcurl_surface_kernel!, NQ * NB, (2, 1, 2), re_dev, X, NQ)
  @test JxW ≈ map(m -> m.JxW, host)
  @test X_q ≈ _columns(m -> m.X_q, host)
  @test N ≈ _columns(m -> m.N_reduced, host)
  @test t ≈ _columns(m -> m.t, host)
end

const H1_ELEMENTS = (
  Edge{Lagrange, 1}(),
  Edge{Lagrange, 2}(),
  Quad{Lagrange, 1}(),
  Quad{Lagrange, 2}(),
  Quad{Serendipity, 2}(),
  Tri{Lagrange, 1}(),
  Tri{Lagrange, 2}(),
  Tri{EnrichedLagrange, 2}(),
  Hex{Lagrange, 1}(),
  Hex{Lagrange, 2}(),
  Hex{Serendipity, 2}(),
  Tet{Lagrange, 1}(),
  Tet{Lagrange, 2}(),
  Tet{EnrichedLagrange, 2}()
)

JLArrays.allowscalar(false)

@testset "JLArrays - H1 - $el" for el in H1_ELEMENTS
  nodes = _nodes_matrix(el)
  re = TypedReferenceFE(el, GaussLegendre(2))
  re_dev = test_cell_kernels(JLArray, re, nodes, q_weight_sum(el))
  test_interpolation_kernel(JLArray, re, re_dev, nodes)
  static = adapt(JLArray, cell_reference_fe(re))
  @test static.cell_interps.w isa JLArray
  @test static === cell_reference_fe(static)
  test_interpolation_kernel(JLArray, re, static, nodes)
  # the surface interpolants of an edge are not evaluated at its ends
  el isa Edge || test_surface_kernel(JLArray, re, re_dev, nodes)
end

@testset "JLArrays - hessians - $el" for el in H1_ELEMENTS
  test_hessian_kernel(JLArray, el, _nodes_matrix(el))
end

@testset "JLArrays - L2 - $el" for el in (
  Quad{Lagrange, 0}(), Quad{Lagrange, 1}(), Quad{Lagrange, 2}(), Quad{Serendipity, 2}(),
  Tri{Lagrange, 0}(), Tri{Lagrange, 1}(), Tri{Lagrange, 2}(),
  Hex{Lagrange, 0}(), Hex{Lagrange, 1}(), Hex{Lagrange, 2}(), Hex{Serendipity, 2}(),
  Tet{Lagrange, 0}(), Tet{Lagrange, 1}(), Tet{Lagrange, 2}()
)
  re = TypedReferenceFE(el, GaussLegendre(2), L2Interpolants)
  test_cell_kernels(JLArray, re, _vertex_nodes(el), q_weight_sum(el))
end

@testset "JLArrays - H(div) - $el" for el in (
  Quad{RaviartThomas, 0}(), Tri{RaviartThomas, 0}(), Hex{RaviartThomas, 0}(), Tet{RaviartThomas, 0}()
)
  test_hdiv_kernels(JLArray, el)
end

@testset "JLArrays - H(curl) - $el" for el in (Quad{NedelecFirstKind, 0}(), Tri{NedelecFirstKind, 0}())
  test_hcurl_kernels(JLArray, el)
end
