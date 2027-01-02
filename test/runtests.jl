import KernelAbstractions as KA
import ReferenceFiniteElements as RFE
using Adapt
# using AMDGPU
using Aqua
# using CUDA
using Distributions
using JLArrays
using KernelAbstractions
using LinearAlgebra
using RecipesBase
using ReferenceFiniteElements
using StaticArrays
# using Symbolics
using Test

function is_inside_element(::ReferenceFiniteElements.AbstractEdge, point)
  return (point[1] >= -1.) && (point[1] <= 1.)
end

function is_inside_surface_element(::ReferenceFiniteElements.AbstractEdge, point)
  return (point[1] >= 0.) && (point[1] <= 1.)
end

function is_inside_element(::ReferenceFiniteElements.AbstractHex, point)
  return (point[1] >= -1.) && (point[1] <= 1.) &&
         (point[2] >= -1.) && (point[2] <= 1.) &&
         (point[3] >= -1.) && (point[3] <= 1.)
end

function is_inside_element(::ReferenceFiniteElements.AbstractQuad, point)
  return (point[1] >= -1.) && (point[1] <= 1.) &&
         (point[2] >= -1.) && (point[2] <= 1.)
end

function is_inside_element(::ReferenceFiniteElements.AbstractTri, point)
  return (point[1] >= 0.) && (point[1] <= 1.) &&
         (point[2] >= 0.) && (point[2] <= 1. - point[1])
end

function is_inside_element(::ReferenceFiniteElements.AbstractTet, point)
  return (point[1] >= 0.) && (point[1] <= 1.) &&
         (point[2] >= 0.) && (point[2] <= 1. - point[1]) && 
         (point[3] >= 0.) && (point[3] <= 1. - point[2])
end

q_weight_sum(::ReferenceFiniteElements.AbstractVertex) = 1.
q_weight_sum(e::ReferenceFiniteElements.AbstractEdge) = ReferenceFiniteElements._is_shifted(e) ? 1. : 2. 
q_weight_sum(::ReferenceFiniteElements.AbstractHex) = 8.
q_weight_sum(::ReferenceFiniteElements.AbstractQuad) = 4.
q_weight_sum(::ReferenceFiniteElements.AbstractTet) = 1. / 6.
q_weight_sum(::ReferenceFiniteElements.AbstractTri) = 0.5

function test_q_points_inside_element(re::ReferenceFE) 
  for n in 1:num_cell_quadrature_points(re)
    @test is_inside_element(element(re), cell_quadrature_point(re, n))
  end

  # TODO re-enable
  # @test all(is_inside_element.((re.element,), surface_quadrature_points(re)))
  # for f in 1:num_faces_per_cell(re.element)
  #   for n in 1:num_quadrature_points(surface_element(re.element))
  #     if typeof(re.element) <: ReferenceFiniteElements.AbstractTri
  #       @test is_inside_element(ReferenceFiniteElements.surface_element(re.element), 2. * surface_quadrature_point(re, n, f) .- 1.)
  #     else
  #       @test is_inside_element(ReferenceFiniteElements.surface_element(re.element), surface_quadrature_point(re, n, f))
  #     end
  #   end
  # end
end

function test_q_weight_positivity(re::ReferenceFE) 
  for n in 1:num_cell_quadrature_points(re)
    @test cell_quadrature_weight(re, n) > 0.
  end
  for f in 1:num_boundaries(re)
    for n in 1:num_surface_quadrature_points(re)
      @test surface_quadrature_weight(re, n, f) > 0.
    end
  end
end

function test_q_weight_sum(re::ReferenceFE) 
  qwt_sum = 0.
  for q in 1:num_cell_quadrature_points(re)
    qwt_sum += cell_quadrature_weight(re, q)
  end
  @test q_weight_sum(element(re)) ≈ qwt_sum
  for f in 1:num_boundaries(re)
    qwt_sum = 0.
    for q in 1:num_surface_quadrature_points(re)
      qwt_sum += surface_quadrature_weight(re, q, f)
    end

    for n in 1:num_boundaries(re)
      @test q_weight_sum(boundary_element(re, n)) ≈ qwt_sum
    end
  end
end 

# TODO need a test on exact integration for quadrature rules
function test_partition_of_unity_on_values(re::ReferenceFE) 
  for n in 1:num_cell_quadrature_points(re)
    N = cell_shape_function_value(re, n)
    @test sum(N) ≈ one(eltype(N))
  end

  # TODO re-enable 
  # for f in 1:num_facets(re)
  #   for n in 1:num_surface_quadrature_points(re)
  #     N = surface_shape_function_value(re, n, f)
  #     @test sum(N) ≈ one(eltype(N))
  #   end
  # end
end

function test_partition_of_unity_on_gradients(re::ReferenceFE) 
  for n in 1:num_cell_quadrature_points(re)
    ∇N = cell_shape_function_gradient(re, n)
    @test isapprox(sum(∇N), 0, atol=5e-12)
  end

  for f in 1:num_boundaries(re)
    for n in 1:num_surface_quadrature_points(re)
      ∇N = surface_shape_function_gradient(re, n, f)
      @test isapprox(sum(∇N), 0, atol=5e-11)
    end
  end
end

function test_partition_of_unity_on_hessians(re::ReferenceFE)
  for n in 1:num_cell_quadrature_points(re)
    ∇∇N = cell_shape_function_hessian(re, n)
    @test isapprox(sum(∇∇N), 0, atol=5e-10)
  end

  for f in 1:num_boundaries(re.element)
    for n in 1:num_surface_quadrature_points(re)
      ∇∇N = surface_shape_function_hessian(re, n, f)
      @test isapprox(sum(∇∇N), 0, atol=5e-10)
    end
  end
end

function test_kronecker_delta_property(re::ReferenceFE) 
  Xs = dof_coordinates(re)
  if polynomial_degree(re) == 0
    @test isapprox(hcat(map(x -> 
      ReferenceFiniteElements.shape_function_value(re.element, Xs, x), eachcol(Xs))...), 
      fill(1., (size(Xs, 2), length(Xs))), 
      atol=5e-14
    )
  else
    if dimension(re) == 1
      @test isapprox(hcat(map(x -> 
        ReferenceFiniteElements.shape_function_value(re.element, Xs, x[1]), eachcol(Xs))...), 
        I, 
        atol=5e-12
      )
    else
      @test isapprox(hcat(map(x -> 
        ReferenceFiniteElements.shape_function_value(re.element, Xs, x), eachcol(Xs))...), 
        I, 
        atol=5e-12
      )
    end
  end
  # TODO add test on surface shape functions
  # will need to first calculate shape function then 
  # index based on the edges, since non-edge dofs will be zero 
end

# shape functions of el at a single point
function _interpolants_at(type, el, ξ)
  interps = type(el, reshape(Vector{Float64}(ξ), :, 1), ones(1))
  sizes = dimension(el), num_cell_dofs(el), num_cell_dofs(geometry_element(el))
  return PointInterpolants{sizes...}(interps, 1)
end

function test_topology_interface_vertex()
  re = Vertex()
  @test boundary_element(re, 0) === nothing
  @test boundary_normals(re) ≈ Matrix{Float64}(undef, 3, 0)
  @test cell_vertices(re) == [1]
  @test dimension(re) == 0
  @test edge_vertices(re) == Matrix{Int}(undef, 0, 0)
  @test face_vertices(re) == Matrix{Int}(undef, 0, 0)
  @test num_boundaries(re) == 0
  @test num_edges_per_cell(re) == 0
  @test num_faces_per_cell(re) == 0
  @test num_vertices_per_cell(re) == 1
  # @test num_vertices_per_edge(re) == 0
  # @test num_vertices_per_face(re) == 0
  @test vertex_coordinates(re) ≈ [0. 0. 0.]' |> collect
end

function test_topology_interface_edge(interp_type, p, shifted)
  re = Edge{interp_type, p}(; shifted = shifted)
  @test boundary_element(re, 1) == Vertex()
  @test boundary_element(re, 2) == Vertex()
  @test boundary_normals(re) == [-1. 0. 0.; 1. 0. 0.]' |> collect
  @test cell_vertices(re) == [1, 2]
  @test dimension(re) == 1
  @test edge_vertices(re) == [1 2]' |> collect
  @test face_vertices(re) == Matrix{Int}(undef, 0, 0)
  @test num_boundaries(re) == 2
  @test num_edges_per_cell(re) == 1
  @test num_faces_per_cell(re) == 0
  @test num_vertices_per_cell(re) == 2
  # @test num_vertices_per_edge(re) == 2
  # @test num_vertices_per_face(re) == 0

  # if re.shifted
  if ReferenceFiniteElements._is_shifted(re)
    @test vertex_coordinates(re) ≈ [0. 0. 0; 1. 0. 0.]'
  else
    @test vertex_coordinates(re) ≈ [-1. 0. 0.; 1. 0. 0.]' |> collect
  end
end

function test_topology_interface_quad(interp_type, p; edge_interp_type = interp_type)
  re = Quad{interp_type, p}()
  for n in 1:4
    @test boundary_element(re, n) == Edge{edge_interp_type, p}()
  end
  @test boundary_normals(re) ≈ [
     0. 1. 0. -1.;
    -1. 0. 1.  0.;
     0. 0. 0.  0.
  ]
  @test cell_vertices(re) == 1:4 |> collect
  @test dimension(re) == 2
  @test edge_vertices(re) == [
    1 2 3 4;
    2 3 4 1
  ]
  @test face_vertices(re) == 1:4 |> collect
  @test num_boundaries(re) == 4
  @test num_edges_per_cell(re) == 4
  @test num_faces_per_cell(re) == 1
  @test num_vertices_per_cell(re) == 4
  # @test num_vertices_per_edge(re) == 2
  # @test num_vertices_per_face(re) == 4
  @test vertex_coordinates(re) ≈ [
    -1.  1. 1. -1.;
    -1. -1. 1.  1.;
     0.  0. 0.  0.
  ]
end

function test_topology_interface_tri(interp_type, p)
  re = Tri{interp_type, p}()
  for n in 1:3
    @test boundary_element(re, n) == Edge{interp_type, p}(; shifted = true)
  end
  @test boundary_normals(re) ≈ [
     0. 1. / sqrt(2.) -1.;
    -1. 1. / sqrt(2.)  0.;
     0. 0.             0.
  ]
  @test cell_vertices(re) == 1:3 |> collect
  @test dimension(re) == 2
  @test edge_vertices(re) == [
    1 2 3;
    2 3 1
  ]
  @test face_vertices(re) == 1:3 |> collect
  @test num_boundaries(re) == 3
  @test num_edges_per_cell(re) == 3
  @test num_faces_per_cell(re) == 1
  @test num_vertices_per_cell(re) == 3
  # @test num_vertices_per_edge(re) == 2
  # @test num_vertices_per_face(re) == 3
  @test vertex_coordinates(re) ≈ [
    0. 1. 0.;
    0. 0. 1.;
    0. 0. 0.
  ]
end

function test_topology_interface_hex(interp_type, p)
  re = Hex{interp_type, p}()
  for n in 1:6
    @test boundary_element(re, n) == Quad{interp_type, p}()
  end
  # outward normals of the faces of face_vertices (Exodus side order)
  @test boundary_normals(re) ≈ [
    0. 1. 0. -1.  0. 0.
   -1. 0. 1.  0.  0. 0.
    0. 0. 0.  0. -1. 1.
  ]
  @test cell_vertices(re) == 1:8 |> collect
  @test dimension(re) == 3
  @test edge_vertices(re) == [
    1 2 3 4 5 6 7 8 1 2 3 4
    2 3 4 1 6 7 8 5 5 6 7 8
  ]
  @test face_vertices(re) == [
    1 2 3 1 1 5
    2 3 4 5 4 6
    6 7 8 8 3 7
    5 6 7 4 2 8
  ]
  @test num_boundaries(re) == 6
  @test num_edges_per_cell(re) == 12
  @test num_faces_per_cell(re) == 6
  @test num_vertices_per_cell(re) == 8
  # @test num_vertices_per_edge(re) == 2
  # @test num_vertices_per_face(re) == 4
  @test vertex_coordinates(re) ≈ [
    -1.  1.  1. -1. -1.  1. 1. -1.
    -1. -1.  1.  1. -1. -1. 1.  1.
    -1. -1. -1. -1.  1.  1. 1.  1.
  ]
end

function test_topology_interface_tet(interp_type, p)
  re = Tet{interp_type, p}()
  for n in 1:4
    @test boundary_element(re, n) == Tri{interp_type, p}()
  end
  @test boundary_normals(re) ≈ [
    0. 1. / sqrt(3.) -1.  0.
   -1. 1. / sqrt(3.)  0.  0.
    0. 1. / sqrt(3.)  0. -1.
 ]
  @test cell_vertices(re) == 1:4 |> collect
  @test dimension(re) == 3
  @test edge_vertices(re) == [
    1 2 3 1 2 3
    2 3 1 4 4 4
  ]
  @test face_vertices(re) == [
    1 2 1 1
    2 3 4 3
    4 4 3 2
  ]
  @test num_boundaries(re) == 4
  @test num_edges_per_cell(re) == 6
  @test num_faces_per_cell(re) == 4
  @test num_vertices_per_cell(re) == 4
  # @test num_vertices_per_edge(re) == 2
  # @test num_vertices_per_face(re) == 3
  @test vertex_coordinates(re) ≈ [
    0. 1. 0. 0.
    0. 0. 1. 0.
    0. 0. 0. 1.
  ]
end

function test_dof_interface_vertex()
  re = Vertex()
  @test boundary_dofs(re) == Matrix{Int}(undef, 0, 0)
  # @test dof_coordinates(re) ≈ [0. 0. 0.]' |> collect
  @test num_cell_dofs(re) == 1
  @test num_dofs_on_boundary(re, 0) == 0
  for n in 1:num_boundaries(re)
    @test num_dofs_on_boundary(re, n)
  end
  @test num_interior_dofs(re) == 0
end

function test_dof_interface_edge(interp_type::Type{Lagrange}, p, shifted)
  re = Edge{interp_type, p}(; shifted = shifted)
  # if re.shifted
  if ReferenceFiniteElements._is_shifted(re)
    x_min = 0.
  else
    x_min = -1.
  end

  @test boundary_dofs(re) == [1;; 2]
  coords = dof_coordinates(re)
  if p == 0
    @test coords ≈ zeros(1, 1)
  elseif p == 1
    @test coords ≈ [x_min 1.]
  else
    @test coords[1] ≈ x_min
    @test coords[2] ≈ 1.
    coords_rng = LinRange(x_min, 1., p + 1)
    for n in 1:p - 2
      @test coords[n + 2] ≈ coords_rng[n + 1]
    end
  end
  if p < 2
    @test interior_dofs(re) == Int[]
  else
    @test interior_dofs(re) == 3:p + 1
  end
  @test num_cell_dofs(re) == p + 1
  if p < 2
    @test num_interior_dofs(re) == 0
  else
    @test num_interior_dofs(re) == p - 1
  end
end

function test_dof_interface_quad(interp_type::Type{Lagrange}, p)
  re = Quad{interp_type, p}()
  bd = boundary_dofs(re)
  @test bd[1:2, 1] == [1, 2]
  @test bd[1:2, 2] == [2, 3]
  @test bd[1:2, 3] == [3, 4]
  @test bd[1:2, 4] == [4, 1]
  if p > 2
    offset = 5
    for n in 1:4
      @test bd[3:end, n] == offset:offset + p - 2
      offset += p - 1
    end
  end
  # coords = dof_coordinates(re)
  # if p == 0
  #   @test coords ≈ [
  #     -1.  1. 1. -1.
  #     -1. -1. 1.  1.
  #   ]
  # elseif p == 1
  #   @test coords ≈ [
  #     -1.  1. 1. -1.
  #     -1. -1. 1.  1.
  #   ]
  # else
  #   edge_coords = dof_coordinates(boundary_element(re, 0))
  #   # test faces
  #   offset = 5
  #   # face 1
  #   for n in 1:p - 1
  #     @test coords[:, offset + n - 1] ≈ [edge_coords[1, n + 2], -1.]
  #   end
  #   offset += p - 1
  #   # face 2
  #   for n in 1:p - 1
  #     @test coords[:, offset + n - 1] ≈ [1., edge_coords[1, n + 2]]
  #   end
  #   offset += p - 1
  #   # face 3
  #   for n in 1:p - 1
  #     @test coords[:, offset + n - 1] ≈ [edge_coords[1, n + 2], 1.]
  #   end
  #   offset += p - 1
  #   # face 4
  #   for n in 1:p - 1
  #     @test coords[:, offset + n - 1] ≈ [-1., edge_coords[1, n + 2]]
  #   end
  #   offset += p - 1

  #   # test interiors
  #   offset = 4 + 4 * (p - 1) + 1
  #   carry = 1
  #   # for n in 1:p - 1
  #   #   for m in 1:p - 1
  #   #     @test coords[:, offset + carry - 1] ≈ [edge_coords[1, m + 2], edge_coords[1, n + 2]]
  #   #     carry += 1
  #   #   end
  #   # end
  # end
  if p < 2
    @test interior_dofs(re) == Int[]
  else
    @test interior_dofs(re) == 4 + 4 * (p - 1) + 1:4 + 4 * (p - 1) + (p - 1) * (p - 1) |> collect
  end
  @test num_cell_dofs(re) == (p + 1) * (p + 1)
  @test num_interior_dofs(re) == (p - 1) * (p - 1)
end

# TODO finish this up by testing boundary_dofs and interior_dofs
function test_dof_interface_tri(interp_type::Type{Lagrange}, p)
  re = Tri{interp_type, p}()
  # coords = dof_coordinates(re)
  # if p == 0
  #   @test coords ≈ zeros(2, 1)
  # elseif p == 1
  #   @test coords ≈ [
  #     0. 1. 0.;
  #     0. 0. 1.
  #   ]
  # else
  #   edge_coords = dof_coordinates(boundary_element(re, 0))
  #   # test faces
  #   offset = 4
  #   # face 1
  #   for n in 1:p - 1
  #     @test coords[:, offset + n - 1] ≈ [edge_coords[1, n + 2], -1.]
  #   end
  #   offset += p - 1
  #   # face 2
  #   for n in 1:p - 1
  #     @test coords[:, offset + n - 1] ≈ [edge_coords[1, n + 2], 1. - edge_coords[1, n + 2]]
  #   end
  #   offset += p - 1
  #   # face 3
  #   for n in 1:p - 1
  #     @test coords[:, offset + n - 1] ≈ [-1., edge_coords[1, n + 2]]
  #   end
  #   offset += p - 1

  #   # TODO fix this up
  #   # test interiors
  #   offset = 3 + 3 * (p - 1) + 1
  #   carry = 1
  #   for n in 1:p - 1
  #     for m in 1:p - 1 - n
  #       @test coords[:, offset + carry - 1] ≈ [edge_coords[1, m + 2], edge_coords[1, n + 2]]
  #       carry += 1
  #     end
  #   end
  # end
  @test num_cell_dofs(re) == (p + 1) * (p + 2) ÷ 2
  if p < 3
    @test num_interior_dofs(re) == 0
  else
    @test num_interior_dofs(re) == (p - 1) * (p - 2) ÷ 2
  end
end

function test_ref_fe(
  el_type, interp_type, p, q_rule; 
  nodal_locations = ReferenceFiniteElements.EQUALLY_SPACED,
  shifted = false, 
  interpolants_type = H1OrL2Interpolants
)
  if el_type == Edge
    el = el_type{interp_type, p}(; 
      nodal_locations = nodal_locations,
      shifted = shifted
    )
  else
    el = el_type{interp_type, p}()
  end
  @testset "$el - $q_rule Tests" begin
    @show re = ReferenceFE(el, q_rule, interpolants_type)
    test_q_points_inside_element(re)
    # TODO eventually disable this for tets
    if el_type <: ReferenceFiniteElements.AbstractTet
      # do nothing here
    elseif el_type <: ReferenceFiniteElements.AbstractTri &&
           typeof(q_rule) <: GaussLegendre
      # do nothing here
    else
      test_q_weight_positivity(re)
    end
    test_q_weight_sum(re)
    test_partition_of_unity_on_values(re)
    test_partition_of_unity_on_gradients(re)

    if interpolants_type <: H1OrL2InterpolantsWithHessians
      test_partition_of_unity_on_hessians(re)
    end
    # test_kronecker_delta_property(re)
  end
end

# Topology interface tests
@testset "Topology interface - Vertex" begin
  test_topology_interface_vertex()
end

@testset "Topology interface - Edge" begin
  test_topology_interface_edge(Lagrange, 0, false)
  test_topology_interface_edge(Lagrange, 0, true)
end

@testset "Topology interface - Quad" begin
  test_topology_interface_quad(Lagrange, 0)
end

@testset "Topology interface - Tri" begin
  test_topology_interface_tri(Lagrange, 0)
end

@testset "Topology interface - Hex" begin
  test_topology_interface_hex(Lagrange, 0)
end

@testset "Topology interface - Tet" begin
  test_topology_interface_tet(Lagrange, 0)
end

# Dof interface tests
@testset "Dof Interface - Vertex" begin
  test_dof_interface_vertex()
end

@testset "Dof Interface - Edge" begin
  for p in 0:5
    test_dof_interface_edge(Lagrange, p, false)
    test_dof_interface_edge(Lagrange, p, true)
  end
end

@testset "Dof Interface - Quad" begin
  for p in 0:5
    test_dof_interface_quad(Lagrange, p)
  end
end

@testset "Dof Interface - Tri" begin
  for p in 0:5
    test_dof_interface_tri(Lagrange, p)
  end
end

@testset "Edge shape functions follow dof_coordinates" begin
  for p in 1:5, shifted in (false, true)
    el = Edge{Lagrange, p}(; shifted = shifted)
    N(ξ) = ReferenceFiniteElements.shape_function_value(el, ξ)
    ∇N(ξ) = ReferenceFiniteElements.shape_function_gradient(el, ξ)
    @test reduce(hcat, N.(vec(dof_coordinates(el)))) ≈ I atol = 1e-12
    h = 1e-5
    for ξ in (0.2, 0.7)
      @test vec(∇N(ξ)) ≈ (N(ξ + h) - N(ξ - h)) / 2h atol = 1e-7
      ∇∇N = ReferenceFiniteElements.shape_function_hessian(el, ξ)
      @test vec(∇∇N) ≈ vec(∇N(ξ + h) - ∇N(ξ - h)) / 2h atol = 1e-6
    end
  end
end

@testset "Quadratic simplices are nodal - $el" for el in (Tri{Lagrange, 2}(), Tet{Lagrange, 2}())
  N(ξ) = ReferenceFiniteElements.shape_function_value(el, ξ)
  ∇N(ξ) = ReferenceFiniteElements.shape_function_gradient(el, ξ)
  D = dimension(el)
  vertices = vertex_coordinates(el)[1:D, :]
  midpoints = reduce(hcat, (vertices[:, i] + vertices[:, j]) / 2 for (i, j) in eachcol(edge_vertices(el)))
  @test reduce(hcat, N.(eachcol([vertices midpoints]))) ≈ I atol = 1e-14
  h = 1e-5
  ξ = [0.2, 0.3, 0.1][1:D]
  ∇∇N = ReferenceFiniteElements.shape_function_hessian(el, ξ)
  for d in 1:D
    δ = h * (1:D .== d)
    @test ∇N(ξ)[:, d] ≈ (N(ξ + δ) - N(ξ - δ)) / 2h atol = 1e-8
    @test ∇∇N[:, :, d] ≈ (∇N(ξ + δ) - ∇N(ξ - δ)) / 2h atol = 1e-8
  end
end

@testset "Tri shape functions are nodal - p = $p" for p in 1:6
  el = Tri{Lagrange, p}()
  N(ξ) = ReferenceFiniteElements.shape_function_value(el, ξ)
  ∇N(ξ) = ReferenceFiniteElements.shape_function_gradient(el, ξ)
  ∇∇N(ξ) = ReferenceFiniteElements.shape_function_hessian(el, ξ)

  # equally spaced, on the edges in the direction of edge_vertices
  vertices = vertex_coordinates(el)[1:2, :]
  nodes = Vector{Float64}[eachcol(vertices)...]
  for (i, j) in eachcol(edge_vertices(el)), n in 1:p - 1
    push!(nodes, ((p - n) * vertices[:, i] + n * vertices[:, j]) / p)
  end
  append!(nodes, [[j, p - i - j] / p for i in 1:p - 2 for j in 1:p - 1 - i])
  @test length(nodes) == num_cell_dofs(el)
  @test reduce(hcat, N.(nodes)) ≈ I atol = 1e-11

  # all polynomials up to degree p and their derivatives are reproduced
  ξ = [0.2, 0.3]
  for a in 0:p, b in 0:p - a
    u = [x[1]^a * x[2]^b for x in nodes]
    d(n, x, k) = n < k ? 0. : prod(n - k + 1:n; init = 1) * x^(n - k)
    D(k, l) = d(a, ξ[1], k) * d(b, ξ[2], l)
    @test dot(u, N(ξ)) ≈ D(0, 0) atol = 1e-11
    @test ∇N(ξ)' * u ≈ [D(1, 0), D(0, 1)] atol = 1e-10
    @test [dot(u, ∇∇N(ξ)[:, i, j]) for i in 1:2, j in 1:2] ≈ [D(2, 0) D(1, 1); D(1, 1) D(0, 2)] atol = 1e-9
  end

  # neighbors agree on a side, where only its own nodes are not zero
  for (side, (i, j)) in enumerate(eachcol(edge_vertices(el))), s in (0.15, 0.6)
    values = N((1 - s) * vertices[:, i] + s * vertices[:, j])
    dofs = boundary_dofs(el)[:, side]
    edge = boundary_element(el, side)
    @test values[dofs] ≈ vec(ReferenceFiniteElements.shape_function_value(edge, s)) atol = 1e-11
    @test all(n -> n in dofs || abs(values[n]) < 1e-11, eachindex(values))
  end
end

# ReferenceFE tests

# TODO add Vertex tests
# types = [H1OrL2Interpolants, SH1OrL2Interpolants]
types = [H1OrL2Interpolants, H1OrL2InterpolantsWithHessians]
q_types = [GaussLegendre, GaussLobattoLegendre]
max_degrees = [3, 5]
for type in types
  for (q_type, max_degree) in zip(q_types, max_degrees)
    for p in 1:max_degree
      if p == 0
        q_degree = 1
      else
        q_degree = p
      end
      # q_rule = GaussLobattoLegendre(q_degree)
      q_rule = q_type(q_degree)
      # test_ref_fe(
      #   Edge, Lagrange, p, q_rule; 
      #   shifted = false,
      #   interpolants_type = type,
      #   nodal_locations   = ReferenceFiniteElements.EQUALLY_SPACED
      # )
      # test_ref_fe(
      #   Edge, Lagrange, p, q_rule; 
      #   shifted = true,
      #   interpolants_type = type,
      #   nodal_locations   = ReferenceFiniteElements.EQUALLY_SPACED
      # )
      # # test_ref_fe(
      # #   Edge, Lagrange, p, q_rule; 
      # #   shifted = false,
      # #   interpolants_type = type,
      # #   nodal_locations   = ReferenceFiniteElements.GLL
      # # )
      # # test_ref_fe(
      # #   Edge, Lagrange, p, q_rule; 
      # #   shifted = true,
      # #   interpolants_type = type,
      # #   nodal_locations   = ReferenceFiniteElements.GLL
      # # )
    end

    for p in 0:max_degree
      if p == 0
        q_degree = 1
      else
        q_degree = p
      end
      # q_rule = GaussLobattoLegendre(q_degree)
      q_rule = q_type(q_degree)
      test_ref_fe(Quad, Lagrange, p, q_rule; interpolants_type = type)
    end

    for p in 1:max_degree
      if p == 0
        q_degree = 1
      else
        q_degree = p
      end
      # q_rule = GaussLobattoLegendre(q_degree)
      q_rule = q_type(q_degree)
      test_ref_fe(Tri, Lagrange, p, q_rule; interpolants_type = type)
    end

    for p in 1:3
      if p == 0
        q_degree = 1
      else
        q_degree = p
      end
      # q_rule = GaussLobattoLegendre(q_degree)
      q_rule = q_type(q_degree)
      test_ref_fe(Hex, Lagrange, p, q_rule; interpolants_type = type)
    end

    for p in 0:2
      if p == 0
        q_degree = 1
      else
        q_degree = p
      end
      # q_rule = GaussLobattoLegendre(q_degree)
      q_rule = q_type(q_degree)
      test_ref_fe(Tet, Lagrange, p, q_rule; interpolants_type = type)
    end
  end
end

# end

# @testset "ReferenceFEs" begin
#   test_ref_fes()
# end

# extension tests
# include("TestAdaptExt.jl")
# include("TestSymbolicsExt.jl")


# @testset "SymbolicExt" begin
#   test_symbolic_fe_fes()
# end

include("TestEnriched.jl")
include("TestSurfaceJacobian.jl")
include("TestHdiv.jl")
include("TestHcurl.jl")
include("TestL2.jl")
include("TestSerendipity.jl")
include("TestHex.jl")
include("TestJLArrays.jl")
include("TestInterpolation.jl")
include("TestRecipes.jl")

@testset "Face dofs follow face_vertices" begin
  for el in (Tet{Lagrange, 1}(), Tet{Lagrange, 2}(), Tet{EnrichedLagrange, 2}())
    test_face_dofs_follow_face_vertices(el)
  end
end

@testset "Triangle hessians" begin
  test_tri_hessian_against_finite_differences()
end

@testset "Enriched elements" begin
  test_enriched_tri()
  test_enriched_tet()
  test_topology_interface_tet(EnrichedLagrange, 2)
  for type in (H1OrL2Interpolants, H1OrL2InterpolantsWithHessians)
    test_ref_fe(Tri, EnrichedLagrange, 2, GaussLegendre(3); interpolants_type = type)
    test_ref_fe(Tet, EnrichedLagrange, 2, GaussLegendre(5); interpolants_type = type)
    test_ref_fe(Tet, EnrichedLagrange, 2, GaussLegendre(6); interpolants_type = type)
    test_ref_fe(Tet, EnrichedLagrange, 2, GaussLobattoLegendre(2); interpolants_type = type)
  end
end

@testset "Aqua Tests" begin
  Aqua.test_all(ReferenceFiniteElements)
end
