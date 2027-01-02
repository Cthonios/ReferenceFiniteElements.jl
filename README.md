# ReferenceFiniteElements.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://cthonios.github.io/ReferenceFiniteElements.jl/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://cthonios.github.io/ReferenceFiniteElements.jl/dev/)
[![Build Status](https://github.com/Cthonios/ReferenceFiniteElements.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/Cthonios/ReferenceFiniteElements.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/Cthonios/ReferenceFiniteElements.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/Cthonios/ReferenceFiniteElements.jl)

Shape functions and quadrature rules of finite elements on their reference element. The package is
small enough to learn from and fast enough to build on.

![Nodes, shape functions and quadrature points of several elements](docs/src/assets/readme.png)

- **See it.** Plot any element, and its shape functions and their derivatives in 1D and 2D.
- **Learn from it.** The [documentation](https://cthonios.github.io/ReferenceFiniteElements.jl/dev/)
  goes from shape functions to a working Poisson solver.
- **Build on it.** Allocation-free lookups of `StaticArray`s in assembly loops and GPU kernels.
- **Extend it.** A new element is a type and a few short methods.

## Installation

```julia
using Pkg
Pkg.add("ReferenceFiniteElements")
```

## Quick start

```julia
using ReferenceFiniteElements

# eight node hexahedron with 2 × 2 × 2 Gauss points
re = ReferenceFE(Hex{Lagrange, 1}(), GaussLegendre(2))

q = 1
cell_quadrature_point(re, q)        # SVector{3}
cell_quadrature_weight(re, q)       # 1.0
cell_shape_function_value(re, q)    # SVector{8}
cell_shape_function_gradient(re, q) # SMatrix{8, 3}
```

Map it to a physical element to integrate. This is the stiffness matrix of the Laplacian:

```julia
function stiffness(re, X)
    return sum(1:num_cell_quadrature_points(re)) do q
        (; ∇N_X, JxW) = map_interpolants(re, X, q)
        ∇N_X * ∇N_X' * JxW
    end
end

X = 0.5 .* dof_coordinates(re) # one column per node
K = stiffness(TypedReferenceFE(re), X)
```

And plot it:

```julia
using Plots

re = ReferenceFE(Quad{Lagrange, 2}(), GaussLegendre(2))
plot(re)                           # nodes and quadrature points
plot(re, :)                        # all shape functions
plot(re, 9; seriestype = :surface) # one of them as a surface
plot(re, 5, 1)                     # ∂N₅/∂ξ₁
```

## Elements

| | Lagrange | Serendipity | Bubble enriched | Raviart-Thomas, H(div) | Nédélec, H(curl) |
|:--|:--|:--|:--|:--|:--|
| `Edge` | any degree | | | | |
| `Quad` | any degree | 2 | | 0 | 0 |
| `Tri`  | any degree | | 2 | 0 | 0 |
| `Hex`  | any degree | 2 | | 0 | |
| `Tet`  | 0 to 2 | | 2 | 0 | |

Lagrange elements can also be used for discontinuous fields. Nodes are numbered as in Exodus II.

## Extensions

| Load | To |
|:--|:--|
| `Plots` | draw elements and shape functions |
| `Adapt` | move elements to a GPU |
| `Symbolics` | evaluate the shape functions of edges symbolically |

## Related packages

[FiniteElementContainers.jl](https://github.com/Cthonios/FiniteElementContainers.jl) adds meshes, dofs,
assembly and solvers, and [Cthonios.jl](https://github.com/Cthonios/Cthonios.jl) uses both for
solid mechanics.

## Contributing

Issues and pull requests are welcome. To add an element, start with the
[guide](https://cthonios.github.io/ReferenceFiniteElements.jl/dev/developer/).
