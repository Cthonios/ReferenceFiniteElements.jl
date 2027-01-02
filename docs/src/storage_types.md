# Storage and performance

There are two types with the same methods.

| | [`ReferenceFE`](@ref) | [`TypedReferenceFE`](@ref) |
|:--|:--|:--|
| Element | only known at run time | part of the type |
| Use | setup, storage, exploration | assembly loops, GPU kernels |
| Different elements in one concrete `Vector` | yes | no |
| Accessors are type stable and do not allocate | no | yes |

A `ReferenceFE` keeps one plain array per quantity, such as the gradients at all quadrature points
of the cell. A `TypedReferenceFE` shares these arrays, so it is cheap to make one.

## Pass it through a function

Making a `TypedReferenceFE` from a `ReferenceFE` is not type stable. Julia compiles fast code for it
once it is the argument of a function.

```julia
kernel(re::TypedReferenceFE, X) = ... # compiled for the element
kernel(TypedReferenceFE(re), X)
```

If the possible elements are known, [`with_typed_reference_fe`](@ref) avoids the dynamic
dispatch too. It also works with `juliac --trim`.

```jldoctest storage
julia> using ReferenceFiniteElements

julia> res = [
           ReferenceFE(Quad{Lagrange, 1}(), GaussLegendre(2)),
           ReferenceFE(Tri{Lagrange, 1}(), GaussLegendre(1))
       ];

julia> isconcretetype(eltype(res))
true

julia> volume(re) = sum(q -> cell_quadrature_weight(re, q), 1:num_cell_quadrature_points(re));

julia> elements = (Quad{Lagrange, 1}(), Tri{Lagrange, 1}());

julia> [with_typed_reference_fe(volume, re, elements) for re in res] ≈ [4, 1 / 2]
true
```

## GPUs

Load `Adapt` and move the arrays to the backend. [`cell_reference_fe`](@ref) makes a small
object for kernels over cells, with the number of quadrature points in its type.

```julia
using Adapt, CUDA, ReferenceFiniteElements

re = adapt(CuArray, ReferenceFE(Hex{Lagrange, 1}(), GaussLegendre(2)))
re_kernel = cell_reference_fe(TypedReferenceFE(re))
```

## Layout of the arrays

The interpolants of the cell and those of its sides are in the fields `cell_interps` and
`surf_interps`. The last dimension of an array is the quadrature point, and for the sides there is one more
for the side.

```jldoctest storage
julia> re = ReferenceFE(Hex{Lagrange, 1}(), GaussLegendre(2));

julia> size(re.cell_interps.∇N_ξ) # dofs × dimensions × points
(8, 3, 8)

julia> size(re.surf_interps.∇N_ξ) # dofs × dimensions × points × sides
(8, 3, 4, 6)
```

The type of the interpolants depends on the element, or on the third argument of `ReferenceFE`.

| Interpolants | Used for |
|:--|:--|
| [`H1OrL2Interpolants`](@ref) | scalar shape functions, the default |
| [`H1OrL2InterpolantsWithHessians`](@ref) | the same with second derivatives |
| [`L2Interpolants`](@ref) | [discontinuous elements](element_types.md#Discontinuous-elements) |
| [`HdivInterpolants`](@ref) | `RaviartThomas` elements, their default |
| [`HcurlInterpolants`](@ref) | `NedelecFirstKind` elements, their default |

To get everything at one quadrature point use [`cell_interpolants`](@ref) or
[`surface_interpolants`](@ref).

```jldoctest storage
julia> (; ξ, w, N, ∇N_ξ) = cell_interpolants(TypedReferenceFE(re), 1);

julia> typeof(N)
SVector{8, Float64} (alias for StaticArraysCore.SArray{Tuple{8}, Float64, 1, 8})
```
