# Elements

An element is a shape with two type parameters, the polynomial type and the degree, e.g.
`Tri{Lagrange, 2}()`.

| | [`Lagrange`](@ref) | [`Serendipity`](@ref) | [`EnrichedLagrange`](@ref) | [`RaviartThomas`](@ref) | [`NedelecFirstKind`](@ref) |
|:--|:--|:--|:--|:--|:--|
| [`Edge`](@ref) | any degree | | | | |
| [`Quad`](@ref) | any degree | 2 | | 0 | 0 |
| [`Tri`](@ref)  | any degree | | 2 | 0 | 0 |
| [`Hex`](@ref)  | any degree | 2 | | 0 | |
| [`Tet`](@ref)  | 0 to 2 | | 2 | 0 | |

[`Vertex`](@ref) is the boundary of an edge. `Hermite` edges are not finished and cannot be
used in a `ReferenceFE` yet. `interior_dofs` is not implemented for `Tri{Lagrange, p}` with
``p ≥ 3``. If you need another element, [add it](developer.md) or open an issue.

## Reference shapes

| Shape | Reference element | Size |
|:--|:--|:--|
| `Edge` | ``[-1, 1]``, or ``[0, 1]`` with `shifted = true` | 2, or 1 |
| `Quad` | ``[-1, 1]^2`` | 4 |
| `Hex`  | ``[-1, 1]^3`` | 8 |
| `Tri`  | ``ξ_1, ξ_2 ≥ 0``, ``ξ_1 + ξ_2 ≤ 1`` | 1/2 |
| `Tet`  | ``ξ_1, ξ_2, ξ_3 ≥ 0``, ``ξ_1 + ξ_2 + ξ_3 ≤ 1`` | 1/6 |

The edges of a triangle are shifted.

## Node numbering

The numbering follows [Exodus II](https://sandialabs.github.io/seacas-docs/): vertices first,
then the nodes inside the edges. [`dof_coordinates`](@ref) gives the coordinates and
[`boundary_dofs`](@ref) the dofs on each side.

```@example numbering
using ReferenceFiniteElements, Plots

show_nodes(el) = plot(ReferenceFE(el, GaussLegendre(1)); quadrature_points = false, legend = false, title = string(typeof(el)), titlefontsize = 10)
els = (
    Quad{Lagrange, 1}(), Quad{Lagrange, 2}(), Quad{Lagrange, 3}(),
    Tri{Lagrange, 1}(), Tri{Lagrange, 2}(), Tri{Lagrange, 3}(),
    Quad{Serendipity, 2}(), Tri{EnrichedLagrange, 2}(), Edge{Lagrange, 3}()
)
plot(show_nodes.(els)...; layout = (3, 3), size = (1000, 1000))
savefig("nodes_2d.png"); nothing # hide
```

![Node numbers of 1D and 2D elements](nodes_2d.png)

```@example numbering
els = (Hex{Lagrange, 1}(), Hex{Serendipity, 2}(), Tet{Lagrange, 1}(), Tet{Lagrange, 2}())
plot(show_nodes.(els)...; layout = (2, 2), size = (1000, 1000))
savefig("nodes_3d.png"); nothing # hide
```

![Node numbers of 3D elements](nodes_3d.png)

`Hex{Lagrange, p}` uses the order of the Exodus HEX27 for every degree: vertices, the nodes inside
the bottom, vertical and top edges, the interior, and the faces ``-ξ_3``, ``+ξ_3``, ``-ξ_1``,
``+ξ_1``, ``-ξ_2``, ``+ξ_2``. `Hex{Serendipity, 2}` has the first twenty of these nodes. This
is not the order of `edge_vertices`.

## Sides

The sides of a 2D element are its edges and those of a 3D element its faces, in the Exodus side
order. Each has an element of its own, see [`boundary_element`](@ref).

```jldoctest
julia> using ReferenceFiniteElements

julia> boundary_element(Hex{Serendipity, 2}(), 1)
Quad{Serendipity, 2}()

julia> edge_vertices(Tri{Lagrange, 1}()) # one column per side
2×3 Matrix{Int64}:
 1  2  3
 2  3  1
```

## Families

### Lagrange, serendipity and enriched elements

These have scalar shape functions, which are 1 at their own node and 0 at the others. They form
continuous fields. See [Shape functions](learn/shape_functions.md).

`Serendipity` leaves out the nodes in the interior of the element and its faces.
`EnrichedLagrange` adds bubbles to the quadratic triangle (7 nodes) and tetrahedron (15 nodes).

### H(div) and H(curl) elements

`RaviartThomas` and `NedelecFirstKind` elements have vector valued shape functions with one dof
per side, for fields with a continuous normal or tangential component. See
[Vector valued elements](learn/vector_elements.md). Their geometry is mapped by the
[`geometry_element`](@ref).

### Discontinuous elements

Pass [`L2Interpolants`](@ref) for a field which is discontinuous between elements, such as a
pressure. The degree can be 0. The geometry is mapped by the [`linear_element`](@ref), so the
sides have to be straight.

```jldoctest
julia> using ReferenceFiniteElements

julia> re = ReferenceFE(Quad{Lagrange, 0}(), GaussLegendre(2), L2Interpolants);

julia> num_cell_dofs(re), num_cell_dofs(geometry_element(re))
(1, 4)
```
