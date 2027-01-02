# Quick start

## Pick an element and a quadrature rule

A [`ReferenceFE`](@ref) is made from an element and a quadrature rule. The element has a shape,
a polynomial type and a polynomial degree. `Hex{Lagrange, 1}` is the eight node hexahedron.

```jldoctest quickstart
julia> using ReferenceFiniteElements

julia> re = ReferenceFE(Hex{Lagrange, 1}(), GaussLegendre(2))
ReferenceFE
  Element type      = Hex{Lagrange, 1}()
  Polynomial type   = Lagrange
  Polynomial degree = 1

julia> dimension(re), num_cell_dofs(re), num_cell_quadrature_points(re)
(3, 8, 8)
```

## Look up the tabulated values

Each accessor takes the index of a quadrature point and returns a `StaticArray`.

```jldoctest quickstart
julia> cell_quadrature_point(re, 1)
3-element StaticArraysCore.SVector{3, Float64} with indices SOneTo(3):
 -0.5773502691896258
 -0.5773502691896258
 -0.5773502691896258

julia> cell_quadrature_weight(re, 1)
1.0

julia> sum(cell_shape_function_value(re, 1)) ≈ 1
true

julia> size(cell_shape_function_gradient(re, 1)) # dofs × dimensions
(8, 3)
```

The sides of an element have their own points. Pass the side as a second index.

```jldoctest quickstart
julia> num_boundaries(re), num_surface_quadrature_points(re)
(6, 4)

julia> surface_quadrature_point(re, 1, 6) # first point of the sixth side, the top
3-element StaticArraysCore.SVector{3, Float64} with indices SOneTo(3):
 -0.5773502691896258
 -0.5773502691896258
  1.0

julia> boundary_dofs(re, 6)
4-element StaticArraysCore.SVector{4, Int64} with indices SOneTo(4):
 5
 6
 7
 8
```

## Get second derivatives

Hessians are not stored by default. Ask for them with the type of the interpolants.

```jldoctest quickstart
julia> re_h = ReferenceFE(Quad{Lagrange, 2}(), GaussLegendre(2), H1OrL2InterpolantsWithHessians);

julia> size(cell_shape_function_hessian(re_h, 1)) # dofs × dimensions × dimensions
(9, 2, 2)
```

## Map to a physical element

[`map_interpolants`](@ref) takes the coordinates of the nodes, one column per node. It returns
the shape functions, their physical gradients and the integration weight `JxW`. Here the
reference cube, of side 2, is scaled to a box of volume ``1 × 2 × 3``.

```jldoctest quickstart
julia> X = [1, 2, 3] .* dof_coordinates(re) ./ 2;

julia> sum(map_interpolants(re, X, q).JxW for q in 1:num_cell_quadrature_points(re)) ≈ 1 * 2 * 3
true
```

## Plot it

```@example quickstart
using ReferenceFiniteElements, Plots

re = ReferenceFE(Tri{Lagrange, 2}(), GaussLegendre(2))
plot(re, :; layout = (2, 3), size = (1000, 600))
savefig("quick_start.png"); nothing # hide
```

![The six shape functions of the quadratic triangle](quick_start.png)

[Plotting](plotting.md) lists everything that can be drawn.
