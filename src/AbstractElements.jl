"""
$(TYPEDEF)
Base type for the package that all element types
are subtyped off of. The parameters have the following
general meaning.

``D`` - Dimension

``PT`` - Polynomial type

``PD`` - Cell polynomial degree

"""
abstract type AbstractElementType{
  D, # dimension number
  PT <: AbstractPolynomialType, 
  PD
} end

dimension(::AbstractElementType{D, PT, PD}) where {D, PT, PD} = D

"""
$(TYPEDSIGNATURES)
Element whose shape functions map the geometry of an element.
"""
geometry_element(e::AbstractElementType) = e

"""
$(TYPEDSIGNATURES)
Returns the polynomial type ``PT``.
"""
polynomial_type(::AbstractElementType{D, PT, PD}) where {D, PT, PD} = PT

"""
$(TYPEDSIGNATURES)
Linear Lagrange element of the same shape.
"""
linear_element(e::AbstractElementType) = Base.typename(typeof(e)).wrapper{Lagrange, 1}()
"""
$(TYPEDSIGNATURES)
Returns the polynomial degree ``PD``.
"""
polynomial_degree(::AbstractElementType{D, PT, PD}) where {D, PT, PD} = PD

# methods to define for elements for compile time info

# topology methods
"""
    boundary_element(e, side)

Element of a side: a vertex of an edge, an edge in 2D and a face in 3D.
"""
function boundary_element end
"""
    boundary_normals(e)

Outward normals of the sides of the reference element, always a matrix with three rows and one
column per side.
"""
function boundary_normals end # always returns 3 x num boundaries
"""
    edge_vertices(e)

Vertices of each edge, one column per edge.
"""
function edge_vertices end
"""
    face_vertices(e)

Vertices of each face, one column per face in 3D. For a 2D element they are a vector.
"""
function face_vertices end
"""
    num_boundaries(e)

Number of sides.
"""
function num_boundaries end
"""
    num_edges_per_cell(e)

Number of edges.
"""
function num_edges_per_cell end
"""
    num_faces_per_cell(e)

Number of faces, which is one for a 2D element.
"""
function num_faces_per_cell end
"""
    num_vertices_per_cell(e)

Number of vertices.
"""
function num_vertices_per_cell end
"""
    vertex_coordinates(e)

Coordinates of the vertices, always a matrix with three rows and one column per vertex.
"""
function vertex_coordinates end # always returns 3 x num_vertices_per_cell

# derived topology methods
cell_vertices(e::AbstractElementType) = 1:num_vertices_per_cell(e) |> collect

# dof related methods
# TODO should seperate dofs into
# 1. vertex dofs
# 2. edge dofs
# 3. face dofs
# 4. cell dofs (what we're calling interior dofs right now)
# this is how defelement defines things
"""
    boundary_dofs(e)

Dofs on each side, one column per side. Those of the vertices come first.
"""
function boundary_dofs end
"""
    dof_coordinates(e)

Reference coordinates of the dofs, one column per dof. For elements with one dof per side they are
the centers of the sides.
"""
function dof_coordinates end
"""
    interior_dofs(e)

Dofs in the interior of the element.
"""
function interior_dofs end
"""
    num_cell_dofs(e)

Number of dofs, including those on the boundary.
"""
function num_cell_dofs end
"""
    num_dofs_on_boundary(e, side)

Number of dofs on a side, including those of its vertices.
"""
function num_dofs_on_boundary end
"""
    num_interior_dofs(e)

Number of dofs in the interior of the element.
"""
function num_interior_dofs end

# 0d elements
"""
$(TYPEDEF)
"""
abstract type AbstractVertex <: AbstractElementType{0, NoInterpolation, 0} end

boundary_element(::AbstractVertex, ::Int) = nothing
boundary_normals(::AbstractVertex) = Matrix{Float64}(undef, 3, 0)
edge_vertices(::AbstractVertex) = Matrix{Int}(undef, 0, 0)
face_vertices(::AbstractVertex) = Matrix{Int}(undef, 0, 0)
num_boundaries(::AbstractVertex) = 0
num_edges_per_cell(::AbstractVertex) = 0
num_faces_per_cell(::AbstractVertex) = 0
num_vertices_per_cell(::AbstractVertex) = 1
vertex_coordinates(::AbstractVertex) = [0. 0. 0.]' |> collect

# this one is an oddity
boundary_dofs(::AbstractVertex) = Matrix{Int}(undef, 0, 0)
# dof_coordinates(::AbstractVertex) = [0. 0. 0.]' |> collect
interior_dofs(::AbstractVertex) = Vector{Int}(undef, 0)
num_cell_dofs(::AbstractVertex) = 1
num_dofs_on_boundary(::AbstractVertex, ::Int) = 0
num_interior_dofs(::AbstractVertex) = 0

# 1d elements
"""
$(TYPEDEF)
"""
abstract type AbstractEdge{PT, PD} <: AbstractElementType{1, PT, PD} end
boundary_element(::AbstractEdge, ::Int) = Vertex()
boundary_normals(::AbstractEdge) = [-1. 0. 0.; 1. 0. 0.]' |> collect
edge_vertices(::AbstractEdge) = [1 2]' |> collect
face_vertices(::AbstractEdge) = Matrix{Int}(undef, 0, 0)
num_boundaries(::AbstractEdge) = 2
num_edges_per_cell(::AbstractEdge) = 1
num_faces_per_cell(::AbstractEdge) = 0
num_vertices_per_cell(::AbstractEdge) = 2
function vertex_coordinates(e::AbstractEdge) 
  # if e.shifted
  if _is_shifted(e)
    return [
      0. 1.;
      0. 0.;
      0. 0.
    ]
  else
    return [
      -1. 1.;
       0. 0.;
       0. 0.
    ]
  end
end

# 2d elements
"""
$(TYPEDEF)
"""
abstract type AbstractFace{PT, PD} <: AbstractElementType{2, PT, PD} end
face_vertices(e::AbstractFace) = 1:num_vertices_per_cell(e) |> collect
num_boundaries(e::AbstractFace) = num_edges_per_cell(e)
num_faces_per_cell(::AbstractFace) = 1

"""
$(TYPEDEF)
"""
abstract type AbstractQuad{PT, PD} <: AbstractFace{PT, PD} end
boundary_element(::AbstractQuad{PT, PD}, ::Int) where {PT, PD} = Edge{PT, PD}()
# The edge trace of a serendipity space is the Lagrange space of the same degree.
boundary_element(::AbstractQuad{Serendipity, PD}, ::Int) where PD = Edge{Lagrange, PD}()
boundary_normals(::AbstractQuad) = [
  0. 1. 0. -1.;
 -1. 0. 1.  0.;
  0. 0. 0.  0.
]
edge_vertices(::AbstractQuad) = [
  1 2 3 4;
  2 3 4 1
]
num_edges_per_cell(::AbstractQuad) = 4
num_vertices_per_cell(::AbstractQuad) = 4
vertex_coordinates(::AbstractQuad) = [
  -1.  1. 1. -1.;
  -1. -1. 1.  1.;
   0.  0. 0.  0.
]

"""
$(TYPEDEF)
"""
abstract type AbstractTri{PT, PD} <: AbstractFace{PT, PD} end
boundary_element(::AbstractTri{PT, PD}, ::Int) where {PT, PD} = Edge{PT, PD}(; shifted = true)
# The bubbles of the enriched space vanish on the edges, so the edge trace is
# the Lagrange space of the same degree.
boundary_element(::AbstractTri{EnrichedLagrange, PD}, ::Int) where PD = Edge{Lagrange, PD}(; shifted = true)
boundary_normals(::AbstractTri) = [
  0. 1. / sqrt(2.) -1.;
 -1. 1. / sqrt(2.)  0.;
  0. 0.             0.
]
edge_vertices(::AbstractTri) = [
  1 2 3;
  2 3 1
]
num_edges_per_cell(::AbstractTri) = 3
num_vertices_per_cell(::AbstractTri) = 3
vertex_coordinates(::AbstractTri) = [
  0. 1. 0.;
  0. 0. 1.;
  0. 0. 0.
]

# TODO finish this abstract interface
# 3d elements
"""
$(TYPEDEF)
"""
abstract type AbstractVolume{PT, PD} <: AbstractElementType{3, PT, PD} end
num_boundaries(e::AbstractVolume) = num_faces_per_cell(e)

"""
$(TYPEDEF)
"""
abstract type AbstractHex{PT, PD} <: AbstractVolume{PT, PD} end
boundary_element(::AbstractHex{PT, PD}, ::Int) where {PT, PD} = Quad{PT, PD}()
# outward normals of the faces of face_vertices (the Exodus side order)
boundary_normals(::AbstractHex) = [
   0. 1. 0. -1.  0. 0.
  -1. 0. 1.  0.  0. 0.
   0. 0. 0.  0. -1. 1.
]
edge_vertices(::AbstractHex) = [
  1 2 3 4 5 6 7 8 1 2 3 4
  2 3 4 1 6 7 8 5 5 6 7 8
]
face_vertices(::AbstractHex) = [
  1 2 3 1 1 5
  2 3 4 5 4 6
  6 7 8 8 3 7
  5 6 7 4 2 8
]
num_dofs_on_boundary(::AbstractHex{Lagrange, PD}, ::Int) where PD = PD == 0 ? 4 : (PD + 1) * (PD + 1)
num_edges_per_cell(::AbstractHex) = 12
num_faces_per_cell(::AbstractHex) = 6
num_vertices_per_cell(::AbstractHex) = 8
vertex_coordinates(::AbstractHex) = [
  -1.  1.  1. -1. -1.  1. 1. -1.
  -1. -1.  1.  1. -1. -1. 1.  1.
  -1. -1. -1. -1.  1.  1. 1.  1.
]

"""
$(TYPEDEF)
"""
abstract type AbstractPyramid{PT, PD} <: AbstractVolume{PT, PD} end
# TODO finish me

"""
$(TYPEDEF)
"""
abstract type AbstractTet{PT, PD} <: AbstractVolume{PT, PD} end
boundary_element(::AbstractTet{PT, PD}, ::Int) where {PT, PD} = Tri{PT, PD}()
boundary_normals(::AbstractTet) = [
   0. 1. / sqrt(3.) -1.  0.
  -1. 1. / sqrt(3.)  0.  0.
   0. 1. / sqrt(3.)  0. -1.
]
edge_vertices(::AbstractTet) = [
  1 2 3 1 2 3
  2 3 1 4 4 4
]
face_vertices(::AbstractTet) = [
  1 2 1 1
  2 3 4 3
  4 4 3 2
]
num_dofs_on_boundary(::AbstractTet{Lagrange, PD}, ::Int) where PD = PD == 0 ? 3 : (PD + 1) * (PD + 2) ÷ 2
# a face of the enriched tetrahedron carries the P2 face dofs and its own face node
num_dofs_on_boundary(::AbstractTet{EnrichedLagrange, 2}, ::Int) = 7
num_edges_per_cell(::AbstractTet) = 6
num_faces_per_cell(::AbstractTet) = 4
num_vertices_per_cell(::AbstractTet) = 4
vertex_coordinates(::AbstractTet) = [
  0. 1. 0. 0.
  0. 0. 1. 0.
  0. 0. 0. 1.
]

"""
$(TYPEDEF)
"""
abstract type AbstractWedge{PT, PD} <: AbstractVolume{PT, PD} end
# TODO finish out