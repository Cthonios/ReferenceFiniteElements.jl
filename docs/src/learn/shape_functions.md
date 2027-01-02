# Shape functions

A finite element approximates a field inside an element from a few numbers, the values at its
*nodes*. The shape functions ``N_n`` are the weights of that average,

```math
u(ξ) ≈ \sum_n N_n(ξ) \, u_n .
```

This page builds them up from one dimension.

```@example shapes
using ReferenceFiniteElements, Plots
```

## One dimension

The reference edge is the interval ``[-1, 1]``. `Edge{Lagrange, p}` has ``p + 1`` nodes and
polynomials of degree ``p``. The black dots are the nodes.

```@example shapes
rule = GaussLegendre(2)
plots = map(1:3) do p
    plot(ReferenceFE(Edge{Lagrange, p}(), rule), :; title = "p = $p", legend = :outertop, legend_columns = -1)
end
plot(plots...; layout = (1, 3), size = (1100, 380))
savefig("edges.png"); nothing # hide
```

![Lagrange shape functions of degrees one to three on an edge](edges.png)

Two properties can be read from the figure:

1. **Kronecker delta.** Each function is 1 at its own node and 0 at the others, so the
   coefficient ``u_n`` *is* the value of the field at node ``n``.
2. **Partition of unity.** The functions add up to 1 everywhere, so a constant field is
   represented exactly.

Both are easy to check. A [`ReferenceFE`](@ref) only stores values at quadrature points. To
evaluate shape functions anywhere else, pass your own points, one per column, to
[`H1OrL2Interpolants`](@ref). The weights are not used here.

```@example shapes
evaluate(el, ξs) = H1OrL2Interpolants(el, ξs, zeros(size(ξs, 2))).N # dofs × points

el = Edge{Lagrange, 3}()
round.(evaluate(el, dof_coordinates(el)); digits = 12)
```

```@example shapes
ξs = reshape(collect(range(-1, 1; length = 7)), 1, :)
sum(evaluate(el, ξs); dims = 1)
```

The cubic functions also go below 0. Quadratic and higher Lagrange elements can therefore
overshoot, even if all nodal values are positive.

## Interpolating a function

With nodal values in hand, interpolation is one product. Raising the degree of a single element
brings it closer to a smooth function.

```@example shapes
f(x) = sin(2x) + cos(3x) / 2
ξs = reshape(collect(range(-1, 1; length = 201)), 1, :)

plt = plot(ξs[1, :], f.(ξs[1, :]); color = :black, linewidth = 3, label = "f", size = (700, 380), xlabel = "ξ₁")
for p in 1:3
    edge = Edge{Lagrange, p}()
    u = f.(dof_coordinates(edge))
    plot!(plt, ξs[1, :], vec(u * evaluate(edge, ξs)); linewidth = 2, linestyle = :dash, label = "p = $p")
end
plt
savefig("interpolation.png"); nothing # hide
```

![A function and its interpolants of degrees one to three](interpolation.png)

## Two dimensions

On a quadrilateral the shape functions are products of those of the edge,
``N(ξ_1, ξ_2) = N_i(ξ_1) N_j(ξ_2)``. There are three kinds of nodes, each with its own kind of
function: at a vertex, on an edge and in the interior.

```@example shapes
re = ReferenceFE(Quad{Lagrange, 2}(), rule)
plot(re, [1, 5, 9]; seriestype = :surface, layout = (1, 3), size = (1100, 380))
savefig("quad9.png"); nothing # hide
```

![A vertex, an edge and an interior shape function of the nine node quadrilateral](quad9.png)

The interior function is zero on the whole boundary. It is called a *bubble*, and it does not
connect to neighbors. The edge function is zero on the three other edges, so only the two
elements sharing an edge see it. This is what makes the assembled matrices sparse and the
field continuous.

On a triangle the building blocks are the barycentric coordinates
``λ_1 = 1 - ξ_1 - ξ_2``, ``λ_2 = ξ_1`` and ``λ_3 = ξ_2``. The linear functions are the ``λ_n``
themselves. The quadratic ones are ``λ_n (2λ_n - 1)`` at the vertices and ``4 λ_m λ_n`` on the
edges. Red is positive, blue negative and white zero.

```@example shapes
re = ReferenceFE(Tri{Lagrange, 2}(), rule)
plot(re, :; layout = (2, 3), size = (1000, 600))
savefig("tri6.png"); nothing # hide
```

![The six shape functions of the quadratic triangle](tri6.png)

## Choosing a space: nodes versus functions

Not every element uses every product. The *serendipity* quadrilateral drops the interior node.
The *enriched* triangle adds one.

```@example shapes
els = (Quad{Lagrange, 2}(), Quad{Serendipity, 2}(), Tri{Lagrange, 2}(), Tri{EnrichedLagrange, 2}())
plots = [plot(ReferenceFE(el, rule); quadrature_points = false, title = string(typeof(el)), titlefontsize = 9, legend = false) for el in els]
plot(plots...; layout = (1, 4), size = (1200, 330))
savefig("nodes.png"); nothing # hide
```

![Nodes of four quadratic elements](nodes.png)

Fewer nodes mean a smaller system but also fewer polynomials. The eight node quadrilateral
cannot represent ``ξ_1^2 ξ_2^2``, the nine node one can.

```@example shapes
g(x) = x[1]^2 * x[2]^2
points = [0.3 -0.6; 0.5 0.2]
map((Quad{Lagrange, 2}(), Quad{Serendipity, 2}())) do el
    u = [g(x) for x in eachcol(dof_coordinates(el))]
    maximum(abs, u' * evaluate(el, points) .- [g(x) for x in eachcol(points)]')
end
```

## Derivatives

Gradients turn nodal values into strains or fluxes. Since the functions add up to a constant,
their derivatives add up to zero. Here is ``∂N_n/∂ξ_1`` on the edge and for one function of the
quadrilateral.

```@example shapes
re_edge = ReferenceFE(Edge{Lagrange, 2}(), rule)
re_quad = ReferenceFE(Quad{Lagrange, 2}(), rule)
plot(plot(re_edge, :, 1), plot(re_quad, 5, 1), plot(re_quad, 5, 2); layout = (1, 3), size = (1200, 340))
savefig("gradients.png"); nothing # hide
```

![Derivatives of shape functions of an edge and a quadrilateral](gradients.png)

Inside an element the derivatives are smooth, but they jump from one element to the next. Strains
and stresses of a standard finite element solution are discontinuous for this reason.

## Exercises

- Plot all functions of `Edge{Lagrange, 8}`. What happens to the functions near the ends, and
  what does that say about interpolation at equally spaced nodes?
- Show that the functions of `Tri{Lagrange, 1}` have constant gradients, and those of
  `Quad{Lagrange, 1}` do not.
- Compare `plot(re, 1)` for `Quad{Lagrange, 2}` and `Quad{Serendipity, 2}`. What is the
  value of each at the center?
