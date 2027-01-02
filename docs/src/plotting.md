# Plotting

Load [Plots.jl](https://docs.juliaplots.org) next to this package and call `plot` with a
[`ReferenceFE`](@ref). The recipes are in a package extension that only needs `RecipesBase`, so they
cost nothing if they are not used.

| Call | Shows |
|:--|:--|
| `plot(re)` | the element with its dofs and quadrature points |
| `plot(re, n)` | shape function `n` |
| `plot(re, n, d)` | its derivative ``∂N_n/∂ξ_d`` |
| `plot(re, n, d1, d2)` | its second derivative ``∂^2N_n/∂ξ_{d1}∂ξ_{d2}`` |

`n` can also be a vector such as `[1, 5]`, or `:` for all shape functions. `plot(re)` works in one to
three dimensions, and the others in one and two. Derivatives are only available for scalar shape
functions.

```@example plotting
using ReferenceFiniteElements, Plots

re = ReferenceFE(Quad{Lagrange, 2}(), GaussLegendre(3))
plot(plot(re), plot(re, 5), plot(re, 5, 1), plot(re, 5, 1, 2); layout = (2, 2), size = (1000, 800))
savefig("calls.png"); nothing # hide
```

![The four kinds of plots for the nine node quadrilateral](calls.png)

## The element

Dofs are numbered circles. Quadrature points are diamonds with an area proportional to their weight,
in red if the weight is negative.

| Keyword | Default | |
|:--|:--|:--|
| `dof_labels` | `true` | number the dofs |
| `quadrature_points` | `true` | draw the quadrature points |

```@example plotting
plot(
    plot(ReferenceFE(Tet{Lagrange, 2}(), GaussLegendre(2))),
    plot(ReferenceFE(Hex{Lagrange, 2}(), GaussLegendre(1)); dof_labels = false, quadrature_points = false, camera = (20, 20));
    size = (1000, 480)
)
savefig("volumes.png"); nothing # hide
```

![A quadratic tetrahedron and a quadratic hexahedron](volumes.png)

## Shape functions

In 1D they are curves in a single plot. In 2D each one gets its own subplot, where color
shows the value and zero is always white. Use `seriestype = :surface` to show it as a height instead.
Vector valued functions are drawn as arrows, scaled to the longest one.

`resolution` sets the number of cells along a side, 40 by default.

```@example plotting
tri = ReferenceFE(Tri{EnrichedLagrange, 2}(), GaussLegendre(2))
rt = ReferenceFE(Quad{RaviartThomas, 0}(), GaussLegendre(2))
plot(plot(tri, 7), plot(tri, 7; seriestype = :surface), plot(rt, 2); layout = (1, 3), size = (1200, 360))
savefig("styles.png"); nothing # hide
```

![A bubble as colors and as a height, and a Raviart-Thomas function as arrows](styles.png)

The usual attributes of Plots work too, e.g. `title`, `size`, `layout` and `seriescolor`.

!!! note
    The figures here use GR, the default backend of Plots. Other backends may not support all of the
    features, in particular `seriestype = :surface`.

## Other extensions

- `Adapt`: moves an element to a GPU, see [Storage and performance](storage_types.md).
- `Symbolics`: evaluates the shape functions of an `Edge{Lagrange}` at a symbolic coordinate. The
  functions are not exported, and here the coordinates of the nodes are passed too.

```julia
using ReferenceFiniteElements, Symbolics
import ReferenceFiniteElements: shape_function_value
@variables ξ
el = Edge{Lagrange, 2}()
shape_function_value(el, dof_coordinates(el), ξ)
```
