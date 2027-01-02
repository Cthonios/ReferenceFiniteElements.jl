"""
$(TYPEDEF)
"""
abstract type AbstractPolynomialType end
"""
$(TYPEDEF)
Lagrange functions of degree ``PD`` enriched with bubble functions, carried by
a nodal basis (unit value at one node, zero at the others). Implemented at
degree 2 for the triangle, the six ``P_2`` functions and the cubic interior
bubble on seven nodes, and for the tetrahedron, the ten ``P_2`` functions, one
cubic bubble per face and the quartic interior bubble on fifteen nodes, which
is the conforming three-dimensional Crouzeix--Raviart displacement space.
"""
struct EnrichedLagrange <: AbstractPolynomialType
end
"""
$(TYPEDEF)
Functions with values and derivatives as dofs. Not finished, so it cannot be used yet.
"""
struct Hermite <: AbstractPolynomialType
end
"""
$(TYPEDEF)
Polynomials with their values at the nodes as dofs. Each function is one at its own node and zero at
the others.
"""
struct Lagrange <: AbstractPolynomialType
end
"""
$(TYPEDEF)
H(curl) conforming vector valued functions. Only the lowest order is implemented,
on `Tri` and `Quad`. The dof of an edge is the circulation along that edge in the
direction of `edge_vertices`, i.e. counterclockwise around the element.
"""
struct NedelecFirstKind <: AbstractPolynomialType
end
"""
$(TYPEDEF)
Planned
"""
struct NedelecSecondKind <: AbstractPolynomialType
end
"""
$(TYPEDEF)
special type for ``Vertex``
"""
struct NoInterpolation <: AbstractPolynomialType
end
"""
$(TYPEDEF)
H(div) conforming vector valued functions. Only the lowest order is implemented,
on `Tri`, `Quad`, `Tet` and `Hex`. The dof of a side, i.e. an edge in 2D and a face
in 3D, is the total flux out of the element through that side.
"""
struct RaviartThomas <: AbstractPolynomialType
end
"""
$(TYPEDEF)
Functions with nodes only on the vertices and edges. Only implemented at degree 2,
on `Quad` with eight nodes and on `Hex` with twenty nodes. At degree 1 the
constructors return the `Lagrange` element, which is the same space.
"""
struct Serendipity <: AbstractPolynomialType
end
