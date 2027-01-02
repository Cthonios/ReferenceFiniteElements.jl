# ReferenceFiniteElements.jl

ReferenceFiniteElements.jl tabulates the shape functions and quadrature rules of finite
elements on their reference element. It has two uses:

- **Learning and teaching.** Every element can be plotted and evaluated anywhere. Finite
  element ideas can be tried in a few lines without a mesh reader or a solver.
- **Building codes.** The same objects run in assembly loops without allocating, on the CPU and
  in GPU kernels. [FiniteElementContainers.jl](https://github.com/Cthonios/FiniteElementContainers.jl)
  and [Cthonios.jl](https://github.com/Cthonios/Cthonios.jl) are built on them.

```@example home
using ReferenceFiniteElements, Plots

re = ReferenceFE(Quad{Lagrange, 2}(), GaussLegendre(2))
plot(plot(re), plot(re, 9; seriestype = :surface); size = (900, 420))
savefig("home.png"); nothing # hide
```

![The nine node quadrilateral with its dofs and quadrature points, and its interior shape function](home.png)

## Installation

```julia
using Pkg
Pkg.add("ReferenceFiniteElements")
```

Julia 1.10 or later is required. Add `Plots` as well to draw the figures of this site.

## Where to go next

| I want to | Page |
|:--|:--|
| see what the package does in five minutes | [Quick start](quick_start.md) |
| learn what shape functions are | [Shape functions](learn/shape_functions.md) |
| learn how integrals are computed | [Quadrature](learn/quadrature.md) |
| learn how a reference element becomes a real one | [Mapping to physical elements](learn/mapping.md) |
| learn how to solve a boundary value problem | [Solving a Poisson problem](learn/poisson.md) |
| learn about H(div) and H(curl) elements | [Vector valued elements](learn/vector_elements.md) |
| know which elements exist and how nodes are numbered | [Elements](element_types.md) |
| know which quadrature rules exist | [Quadrature rules](quadrature_rules.md) |
| make a figure for a lecture | [Plotting](plotting.md) |
| write a fast assembly loop or a GPU kernel | [Storage and performance](storage_types.md) |
| add an element | [Adding an element](developer.md) |
