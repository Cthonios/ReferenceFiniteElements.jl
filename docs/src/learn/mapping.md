# Mapping to physical elements

Real elements are not unit squares. An *isoparametric* element uses its shape functions twice:
for the field and for the geometry,

```math
x(ξ) = \sum_n N_n(ξ) \, x_n , \qquad F = \frac{∂x}{∂ξ} = \sum_n x_n ⊗ ∇_ξ N_n .
```

Shape functions are then computed once on the reference element and mapped to each
physical element.

```@example mapping
using ReferenceFiniteElements, Plots
```

## What the map looks like

We place the nodes of an element on a quarter of an annulus with radii 1 and 2. The function
`annulus` takes points of the reference square. Moving the nodes moves everything in between.

```@example mapping
function annulus(ξ)
    r, θ = 1.5 + ξ[1] / 2, (1 + ξ[2]) * π / 4
    return [r * cos(θ), r * sin(θ)]
end
nodes(el) = mapreduce(annulus, hcat, eachcol(dof_coordinates(el)))

function plot_mapped(el; lines = 9)
    X = nodes(el)
    plt = plot(; aspect_ratio = :equal, legend = false, title = string(typeof(el)), titlefontsize = 10)
    s = range(-1, 1; length = 41)
    for c in range(-1, 1; length = lines)
        for ξs in ([fill(c, 41) s]', [s fill(c, 41)]')
            x = X * H1OrL2Interpolants(el, Matrix(ξs), zeros(41)).N
            plot!(plt, x[1, :], x[2, :]; color = :steelblue, linewidth = abs(c) == 1 ? 2 : 0.5)
        end
    end
    arc = range(0, π / 2; length = 50)
    for r in (1, 2)
        plot!(plt, r .* cos.(arc), r .* sin.(arc); color = :black, linestyle = :dash)
    end
    return scatter!(plt, X[1, :], X[2, :]; color = :darkorange, markersize = 4)
end

plot(plot_mapped(Quad{Lagrange, 1}()), plot_mapped(Quad{Lagrange, 2}()); size = (900, 450))
savefig("annulus.png"); nothing # hide
```

![A quarter annulus represented by one linear and one quadratic quadrilateral](annulus.png)

The dashed lines are the exact arcs. The linear element cuts the corner, the quadratic one almost
follows it.

## Integrals

An area element changes with the map, ``dx = \det F \, dξ``. The product ``\det F \, w_q``
is the field `JxW` of [`map_interpolants`](@ref). Adding it up gives the area, which should be
``3π/4``.

```@example mapping
function area(el, X)
    re = ReferenceFE(el, GaussLegendre(6))
    return sum(map_interpolants(re, X, q).JxW for q in 1:num_cell_quadrature_points(re))
end

[(p = p, error = abs(area(Quad{Lagrange, p}(), nodes(Quad{Lagrange, p}())) - 3π / 4)) for p in 1:4]
```

`JxW` has to be positive. If nodes are numbered clockwise, or an element is badly distorted, it
becomes negative and the element is *inverted*. Here two nodes are swapped.

```@example mapping
area(Quad{Lagrange, 1}(), nodes(Quad{Lagrange, 1}())[:, [2, 1, 4, 3]])
```

## Gradients

Physics needs derivatives with respect to ``x``, not ``ξ``. By the chain rule
``∇_x N = F^{-T} ∇_ξ N``, which is the field `∇N_X`. Any affine field has to be reproduced exactly, on
any element shape. This is the *patch test*.

```@example mapping
el = Quad{Lagrange, 2}()
re = ReferenceFE(el, GaussLegendre(3))
X = nodes(el)
A = [1. 2.; 3. 4.]
u = A * X

maximum(1:num_cell_quadrature_points(re)) do q
    ∇u = interpolate_field_gradients(map_interpolants(re, X, q), u, Val(2))
    maximum(abs, ∇u - A)
end
```

[`interpolate_field_gradients`](@ref) is one of several functions described in
[Interpolating fields](../interpolation.md).

## Exercises

- Move the center node of `Quad{Lagrange, 2}` towards a corner. When does `JxW` become
  negative at one of the quadrature points?
- Repeat the patch test with a quadratic field. Does it still pass on the annulus? And on a
  parallelogram?
