# Storage Types
```ReferenceFE``` keeps everything in plain arrays. There is one array per quantity, e.g. one
for the shape function gradients at all quadrature points of the cell. Its type does not depend
on the element or the quadrature rule, so different elements fit in one ```Vector```.
```@docs
AbstractReferenceFE
ReferenceFE
```

## Interpolants
The cell and its sides have different types of interpolants. For the cell the last dimension of
each array is the quadrature point, e.g. the weights are a vector. For the sides there is one
more for the side.
```@docs
H1OrL2Interpolants
CellH1OrL2Interpolants
SurfaceH1OrL2Interpolants
H1OrL2InterpolantsWithHessians
CellH1OrL2InterpolantsWithHessians
SurfaceH1OrL2InterpolantsWithHessians
```

## Elements of known size
The compiler does not know the number of dofs of a ```ReferenceFE```. A ```TypedReferenceFE```
shares its arrays but has the element in its type. Its methods for a single quadrature point
return ```StaticArrays``` and do not allocate, so use it in kernels.
```@docs
TypedReferenceFE
cell_reference_fe
with_typed_reference_fe
```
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

On a GPU the arrays are those of its backend. Load ```Adapt``` and move the element with it
```julia
using Adapt, CUDA
re = adapt(CuArray, ReferenceFE(Hex{Lagrange, 1}(), GaussLobattoLegendre(2)))
```
and pass its ```TypedReferenceFE``` to kernels.

```@docs
PointInterpolants
cell_interpolants
surface_interpolants
boundary_dofs(::AbstractReferenceFE)
boundary_dofs(::AbstractReferenceFE, ::Integer)
```
