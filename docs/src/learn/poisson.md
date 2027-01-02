# Solving a Poisson problem

This page puts the pieces together into a small finite element code. We solve

```math
-Δu = f \quad \text{in } Ω = (0, 1)^2 , \qquad u = 0 \quad \text{on } ∂Ω ,
```

with ``f = 2π^2 \sin(πx) \sin(πy)``, so the solution is ``u = \sin(πx) \sin(πy)``. The
weak form asks for ``\int ∇v ⋅ ∇u \, dx = \int v f \, dx`` for all test functions ``v``.

```@example poisson
using LinearAlgebra, Plots, ReferenceFiniteElements

u_exact(x) = sinpi(x[1]) * sinpi(x[2])
f(x) = 2 * π^2 * u_exact(x)
nothing # hide
```

## A mesh

A mesh is an array of node coordinates and a *connectivity* with the nodes of each element as
columns. For the unit square with ``m × m`` elements we scale the nodes of the reference element
into every cell and give nodes at the same place the same number. This works for any degree.

```@example poisson
function square_mesh(re, m)
    ξ = dof_coordinates(re)
    ids = Dict{NTuple{2, Int}, Int}()
    X = NTuple{2, Float64}[]
    conns = zeros(Int, num_cell_dofs(re), m^2)
    for e in 1:m^2, n in 1:num_cell_dofs(re)
        j, i = divrem(e - 1, m)
        x = ((i + (1 + ξ[1, n]) / 2) / m, (j + (1 + ξ[2, n]) / 2) / m)
        conns[n, e] = get!(ids, round.(Int, x .* 1e8)) do
            push!(X, x)
            length(X)
        end
    end
    return [x[d] for d in 1:2, x in X], conns
end

re = ReferenceFE(Quad{Lagrange, 2}(), GaussLegendre(3))
X, conns = square_mesh(re, 4)
size(X, 2), size(conns)
```

Real meshes come from a mesh generator.
[FiniteElementContainers.jl](https://github.com/Cthonios/FiniteElementContainers.jl) reads them.

## Assembly

For each element and quadrature point, map the shape functions and add up. This is the core of
every finite element code.

```@example poisson
function assemble(re, X, conns)
    num_nodes = size(X, 2)
    K, F = zeros(num_nodes, num_nodes), zeros(num_nodes)
    for e in axes(conns, 2)
        nodes = conns[:, e]
        x_el = element_coordinates(re, X, conns, e)
        for q in 1:num_cell_quadrature_points(re)
            (; X_q, N, ∇N_X, JxW) = map_interpolants(re, x_el, q)
            K[nodes, nodes] += ∇N_X * ∇N_X' * JxW
            F[nodes] += N * f(X_q) * JxW
        end
    end
    return K, F
end
nothing # hide
```

The matrix has an entry for each pair of nodes that share an element. Almost all others are zero,
so codes for larger problems use sparse matrices.

```@example poisson
K, F = assemble(re, X, conns)
spy(abs.(K) .> 1e-12; size = (420, 400), legend = false, markersize = 2)
savefig("sparsity.png"); nothing # hide
```

![Sparsity pattern of the stiffness matrix](sparsity.png)

## Boundary conditions and solution

The values on the boundary are known, so only the equations of the other nodes are solved.

```@example poisson
function solve(re, m)
    X, conns = square_mesh(re, m)
    K, F = assemble(re, X, conns)
    free = [all(x -> 1e-8 < x < 1 - 1e-8, X[:, n]) for n in axes(X, 2)]
    u = zeros(size(X, 2))
    u[free] = Symmetric(K[free, free]) \ F[free]
    return X, conns, u
end

X, conns, u = solve(re, 4)
maximum(abs, u .- u_exact.(eachcol(X)))
```

To draw the solution inside the elements, evaluate the shape functions on a fine grid.

```@example poisson
s = range(-1, 1; length = 9)
N = H1OrL2Interpolants(element(re), reduce(hcat, [[a, b] for b in s for a in s]), zeros(81)).N

plt = plot(; zlims = (0, 1.1), legend = false, size = (600, 450), xlabel = "x", ylabel = "y")
for e in axes(conns, 2)
    x, u_e = X[:, conns[:, e]] * N, N' * u[conns[:, e]]
    grid = reshape(1:81, 9, 9)
    for line in [collect(eachcol(grid)); collect(eachrow(grid))]
        plot!(plt, x[1, line], x[2, line], u_e[line]; color = :steelblue, linewidth = 0.5)
    end
end
plt
savefig("solution.png"); nothing # hide
```

![Finite element solution of the Poisson problem](solution.png)

## Convergence

The error in the ``L^2`` norm should fall like ``h^{p + 1}`` for elements of size ``h`` and
degree ``p``. Changing the element is a change of one type parameter.

```@example poisson
function l2_error(re, m)
    X, conns, u = solve(re, m)
    return sqrt(sum(Iterators.product(1:num_cell_quadrature_points(re), axes(conns, 2))) do (q, e)
        interps = map_interpolants(re, element_coordinates(re, X, conns, e), q)
        (dot(interps.N, u[conns[:, e]]) - u_exact(interps.X_q))^2 * interps.JxW
    end)
end

ms = [2, 4, 8]
plt = plot(; xscale = :log10, yscale = :log10, xlabel = "h", ylabel = "L² error", xticks = (1 ./ ms, ["1/$m" for m in ms]), legend = :bottomright, size = (650, 420))
orders = map(1:3) do p
    re = ReferenceFE(Quad{Lagrange, p}(), GaussLegendre(p + 2))
    errors = [l2_error(re, m) for m in ms]
    plot!(plt, 1 ./ ms, errors; marker = :circle, linewidth = 2, label = "p = $p")
    log2(errors[end - 1] / errors[end])
end
savefig(plt, "poisson_convergence.png") # hide
round.(orders; digits = 2) # observed orders for p = 1, 2, 3
```

![Convergence of the error for degrees one to three](poisson_convergence.png)

## Exercises

- Replace the element by `Quad{Serendipity, 2}()`. Is the order still 3?
- Use `GaussLegendre(1)` with `Quad{Lagrange, 1}()`. What happens to the smallest eigenvalues of
  `K[free, free]`? See [hourglass modes](quadrature.md#How-many-points-does-a-stiffness-matrix-need?).
- Change `square_mesh` to split every square into two triangles.
