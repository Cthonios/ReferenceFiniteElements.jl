# Interpolation
The methods below give the values and derivatives of a field at a quadrature point of an
element in the physical configuration. They accept any ```AbstractArray``` and return
```StaticArrays```. Here for two quadrilaterals and a field with two components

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

The number of components has to be passed as a ```Val``` since the type of an array does not
contain it. It is not needed for ```StaticArrays```, so gathering the values of an element
once is simpler if they are used at several quadrature points.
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

```@docs
element_coordinates
element_field
map_interpolants
MappedH1OrL2Interpolants
interpolate_field_values
interpolate_field_gradients
interpolate_field_values_and_gradients
interpolate_field_curls
interpolate_field_divergences
```
