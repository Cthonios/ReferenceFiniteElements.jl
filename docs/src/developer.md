# Adding an element

An element is a type and a few methods. They can be written outside of this package, which is
handy for research or a class. We add the triangle of the *MINI* element, popular for
incompressible flow: the linear triangle with a cubic bubble in the center.

```@example developer
using LinearAlgebra, Plots, ReferenceFiniteElements
import ReferenceFiniteElements as RFE
```

## The type

The shape already exists, so we only need a new polynomial type. `Tri{P1Bubble, 1}` then has the
vertices, edges, normals and quadrature rules of a triangle.

```@example developer
struct P1Bubble <: RFE.AbstractPolynomialType end

const Mini = Tri{P1Bubble, 1}
nothing # hide
```

## The dofs

There is one dof per vertex and one in the center. The bubble vanishes on the edges, so each edge is a
linear edge.

```@example developer
RFE.boundary_element(::Mini, ::Int) = Edge{Lagrange, 1}(; shifted = true)

RFE.num_cell_dofs(::Mini) = 4
RFE.num_interior_dofs(::Mini) = 1
RFE.num_dofs_on_boundary(::Mini, ::Int) = 2

RFE.interior_dofs(::Mini) = [4]
RFE.boundary_dofs(e::Mini) = edge_vertices(e)
RFE.dof_coordinates(::Mini) = [0. 1. 0. 1/3; 0. 0. 1. 1/3]
nothing # hide
```

## The shape functions

The bubble is ``N_4 = 27 λ_1 λ_2 λ_3``. To vanish at the center, the other functions are
``N_n = λ_n - N_4 / 3``. Return the values as a vector and the gradients as a matrix with one row per
dof.

```@example developer
const ∇λ = [-1. -1.; 1. 0.; 0. 1.]

barycentric(ξ) = [1 - ξ[1] - ξ[2], ξ[1], ξ[2]]

function RFE.shape_function_value(::Mini, ξ)
    λ = barycentric(ξ)
    bubble = 27 * prod(λ)
    return [λ .- bubble / 3; bubble]
end

function RFE.shape_function_gradient(::Mini, ξ)
    λ = barycentric(ξ)
    ∇bubble = 27 .* [λ[2] * λ[3] λ[1] * λ[3] λ[1] * λ[2]] * ∇λ
    return [∇λ .- ∇bubble ./ 3; ∇bubble]
end
nothing # hide
```

Add `shape_function_hessian` if you need
[`H1OrL2InterpolantsWithHessians`](@ref).

## Try it

Everything else works now, including the plots.

```@example developer
re = ReferenceFE(Mini(), GaussLegendre(3))
plot(plot(re), plot(re, 1; seriestype = :surface), plot(re, 4; seriestype = :surface); layout = (1, 3), size = (1200, 380))
savefig("mini.png"); nothing # hide
```

![The new element, a vertex function and the bubble](mini.png)

## Test it

Three checks find nearly all mistakes: the Kronecker delta at the dofs, the partition of unity, and
the gradients against finite differences.

```@example developer
N(ξ) = RFE.shape_function_value(Mini(), ξ)
∇N(ξ) = RFE.shape_function_gradient(Mini(), ξ)
ξ, h = [0.2, 0.3], 1e-6

(
    kronecker = reduce(hcat, N.(eachcol(dof_coordinates(Mini())))) ≈ I,
    partition_of_unity = sum(N(ξ)) ≈ 1 && norm(sum(∇N(ξ); dims = 1)) < 1e-12,
    gradients = all(d -> isapprox(∇N(ξ)[:, d], (N(ξ + h * I[1:2, d]) - N(ξ - h * I[1:2, d])) / 2h; atol = 1e-8), 1:2)
)
```

## Checklist

| Interface | Functions | Needed for |
|:--|:--|:--|
| Dofs | `num_cell_dofs`, `num_interior_dofs`, `num_dofs_on_boundary`, `interior_dofs`, `boundary_dofs`, `dof_coordinates` | every element |
| Shape functions | `shape_function_value`, `shape_function_gradient`, optionally `shape_function_hessian` | scalar elements |
| | `shape_function_value` and `shape_function_divergence` or `shape_function_curl`, `geometry_element` | H(div) or H(curl) elements |
| Topology | `boundary_element`, `boundary_normals`, `edge_vertices`, `face_vertices`, `vertex_coordinates`, `num_edges_per_cell`, `num_vertices_per_cell` | new shapes |
| Quadrature | `cell_quadrature_points_and_weights`, `surface_quadrature_points_and_weights` | new shapes |

For a new shape subtype [`AbstractFace`](@ref ReferenceFiniteElements.AbstractFace) or
[`AbstractVolume`](@ref ReferenceFiniteElements.AbstractVolume). Each dof coordinate and normal is a column, and
normals always have three components. The dofs on a side start with its vertices.

## Contributing

Run the tests with `julia --project -e 'using Pkg; Pkg.test()'` and build this site with
`julia --project=docs docs/make.jl`. An element in this package should come with tests like
the ones above, and a row in the table of [Elements](element_types.md).
