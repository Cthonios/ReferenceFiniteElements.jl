"""
    map_interpolants(interps, x_el)
    map_interpolants(re, x_el, q)

Map the shape functions at a quadrature point to the physical element with nodal
coordinates `x_el`, any array with the coordinates ordered node by node. `interps` are the
[`cell_interpolants`](@ref) of `re` at `q`. The result has the fields

- `X_q`: coordinates of the quadrature point
- `N`: shape function values, one per dof
- `∇N_X`: shape function gradients with respect to `X`, one row per dof
- `JxW`: Jacobian determinant times the quadrature weight

For Hdiv elements `N` has the vector valued shape functions as rows, one per dof, and
`divN_X` with their divergences takes the place of `∇N_X`. For Hcurl elements it is
`curlN_X` with their scalar curls.
"""
function map_interpolants end

@inline map_interpolants(interps::PointInterpolants, x_el::AbstractArray) =
    _map_interpolants(getfield(interps, :interps), interps, x_el)
@inline map_interpolants(re::AbstractReferenceFE, x_el::AbstractArray, q::Integer) =
    map_interpolants(cell_interpolants(re, q), x_el)

@inline _map_interpolants(::AbstractH1OrL2Interpolants, interps, x_el) = MappedH1OrL2Interpolants(interps, x_el)
@inline _map_interpolants(::HcurlInterpolants, interps, x_el) = MappedHcurlInterpolants(interps, x_el)
@inline _map_interpolants(::HdivInterpolants, interps, x_el) = MappedHdivInterpolants(interps, x_el)

"""
    element_coordinates(re, X, conns, e)

Coordinates of the nodes of element `e` as an `SMatrix` with one column per node. Column `n`
of `X` has the coordinates of node `n` and column `e` of `conns` the nodes that map the
geometry of element `e`, see [`geometry_element`](@ref).
"""
@inline function element_coordinates(re::AbstractReferenceFE, X::AbstractArray, conns::AbstractMatrix{<:Integer}, e::Integer)
    return _gather(X, conns, e, Val(dimension(re)), Val(num_cell_dofs(geometry_element(re))))
end

"""
    element_field(re, U, conns, e, Val(NF))

Values of a field with `NF` components at the dofs of element `e` as an `SMatrix` with one
column per dof. `U` is an array with `NF` rows, or a vector with the same entries in column
major order. Column `e` of `conns` has the columns of `U` that belong to element `e`.
"""
@inline function element_field(
    re::AbstractReferenceFE, U::AbstractArray, conns::AbstractMatrix{<:Integer}, e::Integer, ::Val{NF}
) where NF
    return _gather(U, conns, e, Val(NF), Val(num_cell_dofs(re)))
end

@inline function _gather(
    U::AbstractArray{T}, conns, e, ::Val{NF}, ::Val{NN}
) where {T, NF, NN}
    ids = SVector{NN, Int}(ntuple(n -> conns[n, e], Val(NN)))
    return SMatrix{NF, NN, T, NF * NN}(
        ntuple(i -> U[NF * (ids[(i - 1) ÷ NF + 1] - 1) + (i - 1) % NF + 1], Val(NF * NN))
    )
end

const _H1OrL2ValueInterpolants = Union{
    MappedH1OrL2Interpolants, PointInterpolants{<:Any, <:Any, <:Any, <:AbstractH1OrL2Interpolants}
}
const _ValueInterpolants = Union{_H1OrL2ValueInterpolants, MappedHcurlInterpolants, MappedHdivInterpolants}

"""
    interpolate_field_values(interps, u_el)
    interpolate_field_values(interps, u_el, Val(NF))
    interpolate_field_values(re, x_el, u_el, q)
    interpolate_field_values(re, x_el, u_el, q, Val(NF))
    interpolate_field_values(re, X, U, conns, e, q, Val(NF))

Values of a field with `NF` components at a quadrature point.

- `interps` are the [`cell_interpolants`](@ref) of H1 or L2 elements or the result of
  [`map_interpolants`](@ref)
- `u_el` is an array with the values at the dofs of an element, ordered dof by dof, e.g.
  the result of [`element_field`](@ref)
- `Val(NF)` is only needed if `u_el` is not a `StaticArray`
- the last form reads the values of element `e` from the global arrays `X` and `U`, see
  [`element_coordinates`](@ref) and [`element_field`](@ref). It requires that the dofs are
  the nodes of the geometry.

Returns an `SVector` with one entry per component. For Hcurl and Hdiv elements each component
is a vector, and the result is an `NF × ND` `SMatrix` with one row per component.
"""
@inline function interpolate_field_values(interps::_ValueInterpolants, u_el::AbstractArray, NF::Val)
    N = interps.N
    return _element_matrix(u_el, NF, Val(size(N, 1))) * N
end

"""
    interpolate_field_gradients(interps, u_el)

Gradients of a field at a quadrature point, an `NF × ND` `SMatrix` with one row per component.
`interps` has to come from [`map_interpolants`](@ref). See [`interpolate_field_values`](@ref)
for the arguments and the other forms.
"""
@inline function interpolate_field_gradients(interps::MappedH1OrL2Interpolants, u_el::AbstractArray, NF::Val)
    return _element_matrix(u_el, NF, Val(size(interps.N, 1))) * interps.∇N_X
end

"""
    interpolate_field_values_and_gradients(interps, u_el)

The results of [`interpolate_field_values`](@ref) and [`interpolate_field_gradients`](@ref)
as a tuple, with the same forms.
"""
@inline function interpolate_field_values_and_gradients(
    interps::MappedH1OrL2Interpolants, u_el::AbstractArray, NF::Val
)
    u_el = _element_matrix(u_el, NF, Val(size(interps.N, 1)))
    return u_el * interps.N, u_el * interps.∇N_X
end

"""
    interpolate_field_curls(interps, u_el)

Scalar curls ``∂u_2/∂X_1 - ∂u_1/∂X_2`` of a field of an Hcurl element at a quadrature point, an
`SVector` with one entry per component. See [`interpolate_field_values`](@ref) for the
arguments and the forms with a [`ReferenceFE`](@ref) and an element.
"""
@inline function interpolate_field_curls(interps::MappedHcurlInterpolants, u_el::AbstractArray, NF::Val)
    return _element_matrix(u_el, NF, Val(size(interps.N, 1))) * interps.curlN_X
end

"""
    interpolate_field_divergences(interps, u_el)

Divergences of a field of an Hdiv element at a quadrature point, an `SVector` with one entry
per component. See [`interpolate_field_values`](@ref) for the arguments and the forms with a
[`ReferenceFE`](@ref) and an element.
"""
@inline function interpolate_field_divergences(interps::MappedHdivInterpolants, u_el::AbstractArray, NF::Val)
    return _element_matrix(u_el, NF, Val(size(interps.N, 1))) * interps.divN_X
end

for (f, I) in (
    (:interpolate_field_values, :_ValueInterpolants),
    (:interpolate_field_gradients, :MappedH1OrL2Interpolants),
    (:interpolate_field_values_and_gradients, :MappedH1OrL2Interpolants),
    (:interpolate_field_curls, :MappedHcurlInterpolants),
    (:interpolate_field_divergences, :MappedHdivInterpolants)
)
    @eval begin
        # the number of components is known from the type of a StaticArray
        @inline $f(interps::$I, u_el::StaticArray) = $f(interps, u_el, Val(length(u_el) ÷ size(interps.N, 1)))
        @inline $f(re::AbstractReferenceFE, x_el::AbstractArray, u_el::AbstractArray, q::Integer, NF::Vararg{Val, N}) where N =
            $f(map_interpolants(re, x_el, q), u_el, NF...)
    end
end

for f in (:interpolate_field_values, :interpolate_field_gradients, :interpolate_field_values_and_gradients)
    @eval @inline function $f(
        re::AbstractReferenceFE{<:_IsoparametricInterpolants},
        X::AbstractArray, U::AbstractArray, conns::AbstractMatrix{<:Integer}, e::Integer, q::Integer, NF::Val
    )
        return $f(re, element_coordinates(re, X, conns, e), element_field(re, U, conns, e, NF), q)
    end
end
