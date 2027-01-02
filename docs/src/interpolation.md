# Interpolating fields

These functions give the values and derivatives of a field at a quadrature point of a physical
element. They accept any `AbstractArray` and return `StaticArray`s, without allocating.

## From global arrays

Here are two quadrilaterals and a field with two components.

```jldoctest interpolation
julia> using ReferenceFiniteElements

julia> re = TypedReferenceFE(Quad{Lagrange, 1}(), GaussLegendre(2));

julia> X = [0. 1. 2. 0. 1. 2.; 0. 0. 0. 1. 1. 1.]; # one column per node

julia> conns = [1 2; 2 3; 5 6; 4 5]; # one column per element

julia> U = [2 0; 0 4] * X;

julia> e, q = 2, 1;

julia> ∇u_q = interpolate_field_gradients(re, X, U, conns, e, q, Val(2));

julia> ∇u_q ≈ [2 0; 0 4]
true
```

The number of components has to be passed as a `Val`, since the type of an array does not
contain it.

## From element arrays

It is simpler to gather the values of an element once if they are used at several quadrature
points. The results are `StaticArray`s, so the `Val` is not needed afterwards.

```jldoctest interpolation
julia> x_el = element_coordinates(re, X, conns, e);

julia> u_el = element_field(re, U, conns, e, Val(2));

julia> area = 0.;

julia> for q in 1:num_cell_quadrature_points(re)
           interps = map_interpolants(re, x_el, q)
           u_q, ∇u_q = interpolate_field_values_and_gradients(interps, u_el)
           global area += interps.JxW
       end

julia> area ≈ 1
true
```

## Which function for which element

| Function | Lagrange, serendipity, enriched, L2 | H(div) | H(curl) |
|:--|:--|:--|:--|
| [`interpolate_field_values`](@ref) | ✓ | ✓ | ✓ |
| [`interpolate_field_gradients`](@ref) | ✓ | | |
| [`interpolate_field_values_and_gradients`](@ref) | ✓ | | |
| [`interpolate_field_divergences`](@ref) | | ✓ | |
| [`interpolate_field_curls`](@ref) | | | ✓ |

## Sides

`MappedH1OrL2SurfaceInterpolants(re, x_el, q, side)` maps a quadrature point of a side, for boundary
integrals such as tractions. Its field `N_reduced` has the shape functions of the dofs on that side.

```jldoctest interpolation
julia> sum(MappedH1OrL2SurfaceInterpolants(re, x_el, q, 1).JxW for q in 1:2) ≈ 1 # length of the side
true
```

!!! warning
    For 2D elements the field `n` is the normal of the *reference* element. It is only the physical
    normal if the side was not rotated by the map. The length of a side is that of the straight line between its
    vertices. In 3D `n` is the physical normal of the plane through the first three
    nodes of the side.
