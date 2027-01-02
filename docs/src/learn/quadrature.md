# Quadrature

Stiffness matrices and load vectors are integrals over elements. They are computed with a
weighted sum over *quadrature points*,

```math
\int f(ξ) \, dξ ≈ \sum_q w_q \, f(ξ_q) .
```

A rule is chosen by what it integrates *exactly*, usually all polynomials up to some degree.

```@example quadrature
using ReferenceFiniteElements, Plots
```

## Points and weights

In the plots the area of a marker is proportional to the weight of the point.

```@example quadrature
plots = [plot(ReferenceFE(Quad{Lagrange, 1}(), GaussLegendre(n)); title = "GaussLegendre($n)", legend = false) for n in 1:3]
plot(plots...; layout = (1, 3), size = (1000, 360))
savefig("quad_points.png"); nothing # hide
```

![Gauss points of a quadrilateral with one, two and three points per direction](quad_points.png)

The weights always add up to the size of the reference element, 4 for the square
``[-1, 1]^2``, because a constant has to be integrated exactly.

```@example quadrature
re = ReferenceFE(Quad{Lagrange, 1}(), GaussLegendre(3))
sum(cell_quadrature_weight(re, q) for q in 1:num_cell_quadrature_points(re))
```

## Gauss rules are very accurate

With ``n`` points, a Gauss-Legendre rule integrates polynomials of degree ``2n - 1``. This
beats the ``n - 1`` one might expect from interpolation, as the location of the points is used too.

```@example quadrature
function integrate(f, re)
    return sum(1:num_cell_quadrature_points(re)) do q
        f(cell_quadrature_point(re, q)) * cell_quadrature_weight(re, q)
    end
end

exact(k) = isodd(k) ? 0. : 2. / (k + 1) # integral of ξ^k over [-1, 1]
quadrature_error(n, k) = abs(integrate(ξ -> ξ[1]^k, ReferenceFE(Edge{Lagrange, 1}(), GaussLegendre(n))) - exact(k))

[quadrature_error(n, k) < 1e-12 for n in 1:4, k in 0:8] # rows: points, columns: degree k
```

Odd degrees are free by symmetry, so look at the even ones: each row gains exactly one more.

For functions that are not polynomials, the error falls exponentially if they are smooth and much
more slowly if they have a kink.

```@example quadrature
rules = [ReferenceFE(Edge{Lagrange, 1}(), GaussLegendre(n)) for n in 1:12]
smooth = [abs(integrate(ξ -> exp(ξ[1]), re) - (exp(1) - exp(-1))) for re in rules]
kink = [abs(integrate(ξ -> abs(ξ[1] - 0.2), re) - 1.04) for re in rules]
plot(1:12, max.(smooth, 1e-16); yscale = :log10, marker = :circle, label = "exp(ξ)", xlabel = "points", xticks = 2:2:12, ylabel = "error")
plot!(1:12, kink; marker = :diamond, label = "|ξ - 0.2|", legend = :right, size = (650, 380))
savefig("convergence.png"); nothing # hide
```

![Quadrature error of a smooth function and of one with a kink](convergence.png)

This is one reason why meshes should follow material interfaces: inside an element the integrand
is then smooth.

## Triangles

A triangle is not a product of intervals, so it has its own rules. There the argument of a rule is
the polynomial degree and not the number of points per direction.

```@example quadrature
plots = [
    plot(ReferenceFE(Tri{Lagrange, 1}(), rule); title = string(nameof(typeof(rule)), "($(ReferenceFiniteElements.cell_quadrature_degree(rule)))"), titlefontsize = 11, legend = :topright, legend_columns = 1, dof_labels = false)
    for rule in (GaussLegendre(2), GaussLegendre(3), GaussLobattoLegendre(4))
]
plot(plots...; layout = (1, 3), size = (1100, 380))
savefig("tri_points.png"); nothing # hide
```

![Quadrature points of three rules on a triangle](tri_points.png)

The four point rule in the middle has a **negative weight** at the center. It is exact for cubics,
but the integral of a positive function can come out negative. Mass matrices may lose positive
definiteness, so rules with positive weights are often preferred, such as the six point rule on the
right. [Quadrature rules](../quadrature_rules.md) lists which is which.

## How many points does a stiffness matrix need?

Too few points are not just inaccurate. The stiffness matrix of the Laplacian should have one
zero eigenvalue, for the constant field. Underintegration adds others, known as *hourglass modes*.

```@example quadrature
using LinearAlgebra

function stiffness(re)
    return sum(1:num_cell_quadrature_points(re)) do q
        ∇N = cell_shape_function_gradient(re, q)
        ∇N * ∇N' * cell_quadrature_weight(re, q)
    end
end

num_zero_modes(el, n) = count(<(1e-10), eigvals(Symmetric(Matrix(stiffness(ReferenceFE(el, GaussLegendre(n)))))))

(one_point = num_zero_modes(Quad{Lagrange, 1}(), 1), two_points = num_zero_modes(Quad{Lagrange, 1}(), 2))
```

The extra mode is the checkerboard ``(1, -1, 1, -1)``, whose gradient vanishes at the
center, the only place where the one point rule looks.

```@example quadrature
re = ReferenceFE(Quad{Lagrange, 1}(), GaussLegendre(1))
[1 -1 1 -1] * cell_shape_function_gradient(re, 1)
```

## Exercises

- How many zero modes has `Quad{Lagrange, 2}` with `GaussLegendre(2)`? And
  `Quad{Serendipity, 2}`?
- What is the smallest rule that integrates the mass matrix of `Edge{Lagrange, 2}` exactly?
