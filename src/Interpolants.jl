"""
$(TYPEDEF)
Shape functions tabulated at quadrature points. Every family has a type for the points of the
cell, e.g. `CellH1OrL2Interpolants`, and one for those of its sides, e.g.
`SurfaceH1OrL2Interpolants`. The last dimension of the arrays of a cell is the quadrature
point, so the weights `w` are a vector. Those of the sides have the side as an additional last
dimension, so the weights are a matrix.
"""
abstract type AbstractInterpolants end
abstract type AbstractH1OrL2Interpolants <: AbstractInterpolants end

"""
$(TYPEDEF)
Values `N` and gradients `∇N_ξ` of scalar shape functions.
"""
abstract type H1OrL2Interpolants <: AbstractH1OrL2Interpolants end

"""
$(TYPEDEF)
[`H1OrL2Interpolants`](@ref) with the hessians `∇∇N_ξ`.
"""
abstract type H1OrL2InterpolantsWithHessians <: AbstractH1OrL2Interpolants end

"""
$(TYPEDEF)
Shape functions of a discontinuous space on an element whose geometry is mapped by
the linear element of the same shape, see `linear_element`.
"""
abstract type L2Interpolants <: AbstractH1OrL2Interpolants end

"""
$(TYPEDEF)
Vector valued shape functions `N` with one row per dof and their divergences `divN_ξ`. The
geometry is mapped by `geometry_element`.
"""
abstract type HdivInterpolants <: AbstractInterpolants end

"""
$(TYPEDEF)
Vector valued shape functions `N` with one row per dof and their scalar curls `curlN_ξ`,
``∂N_2/∂ξ_1 - ∂N_1/∂ξ_2``, so only for 2D elements. The geometry is mapped by
`geometry_element`.
"""
abstract type HcurlInterpolants <: AbstractInterpolants end

# D is the number of dimensions of the weights, and A1 to A3 have one to three more. The
# constructors of a family select its type by the dimensions of the points and weights.
for (location, D) in ((:Cell, 1), (:Surface, 2))
    H1OrL2 = Symbol(location, :H1OrL2Interpolants)
    Hessians = Symbol(location, :H1OrL2InterpolantsWithHessians)
    L2 = Symbol(location, :L2Interpolants)
    Hdiv = Symbol(location, :HdivInterpolants)
    Hcurl = Symbol(location, :HcurlInterpolants)
    W = :(AbstractArray{<:Number, $D})
    A1 = :(AbstractArray{<:Number, $(D + 1)})
    A2 = :(AbstractArray{<:Number, $(D + 2)})
    A3 = :(AbstractArray{<:Number, $(D + 3)})

    @eval begin
        """
        $(TYPEDEF)
        $(TYPEDFIELDS)
        See [`H1OrL2Interpolants`](@ref).
        """
        struct $H1OrL2{W <: $W, A1 <: $A1, A2 <: $A2} <: H1OrL2Interpolants
            w::W
            ξ::A1
            N::A1
            ∇N_ξ::A2
        end

        function H1OrL2Interpolants(el::AbstractElementType, ξs::$A1, ws::$W)
            return $H1OrL2(ws, ξs, _tabulate_values(el, ξs), _tabulate_gradients(el, ξs))
        end

        """
        $(TYPEDEF)
        $(TYPEDFIELDS)
        See [`H1OrL2InterpolantsWithHessians`](@ref).
        """
        struct $Hessians{W <: $W, A1 <: $A1, A2 <: $A2, A3 <: $A3} <: H1OrL2InterpolantsWithHessians
            w::W
            ξ::A1
            N::A1
            ∇N_ξ::A2
            ∇∇N_ξ::A3
        end

        function H1OrL2InterpolantsWithHessians(el::AbstractElementType, ξs::$A1, ws::$W)
            NN, ND = num_cell_dofs(el), dimension(el)
            return $Hessians(
                ws, ξs, _tabulate_values(el, ξs), _tabulate_gradients(el, ξs),
                _tabulate(shape_function_hessian, el, ξs, (NN, ND, ND))
            )
        end

        """
        $(TYPEDEF)
        $(TYPEDFIELDS)
        See [`L2Interpolants`](@ref).
        """
        struct $L2{W <: $W, A1 <: $A1, A2 <: $A2} <: L2Interpolants
            w::W
            ξ::A1
            N::A1
            ∇N_ξ::A2
            geometry_N::A1
            geometry_∇N_ξ::A2
        end

        function L2Interpolants(el::AbstractElementType, ξs::$A1, ws::$W)
            geometry = linear_element(el)
            return $L2(
                ws, ξs, _tabulate_values(el, ξs), _tabulate_gradients(el, ξs),
                _tabulate_values(geometry, ξs), _tabulate_gradients(geometry, ξs)
            )
        end

        """
        $(TYPEDEF)
        $(TYPEDFIELDS)
        See [`HdivInterpolants`](@ref).
        """
        struct $Hdiv{W <: $W, A1 <: $A1, A2 <: $A2} <: HdivInterpolants
            w::W
            ξ::A1
            N::A2
            divN_ξ::A1
            geometry_N::A1
            geometry_∇N_ξ::A2
        end

        function HdivInterpolants(el::AbstractElementType, ξs::$A1, ws::$W)
            NN, ND = num_cell_dofs(el), dimension(el)
            geometry = geometry_element(el)
            return $Hdiv(
                ws, ξs,
                _tabulate(shape_function_value, el, ξs, (NN, ND)),
                _tabulate(shape_function_divergence, el, ξs, (NN,)),
                _tabulate_values(geometry, ξs), _tabulate_gradients(geometry, ξs)
            )
        end

        """
        $(TYPEDEF)
        $(TYPEDFIELDS)
        See [`HcurlInterpolants`](@ref).
        """
        struct $Hcurl{W <: $W, A1 <: $A1, A2 <: $A2} <: HcurlInterpolants
            w::W
            ξ::A1
            N::A2
            curlN_ξ::A1
            geometry_N::A1
            geometry_∇N_ξ::A2
        end

        function HcurlInterpolants(el::AbstractElementType, ξs::$A1, ws::$W)
            NN, ND = num_cell_dofs(el), dimension(el)
            geometry = geometry_element(el)
            return $Hcurl(
                ws, ξs,
                _tabulate(shape_function_value, el, ξs, (NN, ND)),
                _tabulate(shape_function_curl, el, ξs, (NN,)),
                _tabulate_values(geometry, ξs), _tabulate_gradients(geometry, ξs)
            )
        end
    end
end

_default_interpolants_type(::AbstractElementType) = H1OrL2Interpolants
_default_interpolants_type(::AbstractElementType{D, NedelecFirstKind, PD}) where {D, PD} = HcurlInterpolants
_default_interpolants_type(::AbstractElementType{D, RaviartThomas, PD}) where {D, PD} = HdivInterpolants

num_quadrature_points(interps::AbstractInterpolants) = size(interps.w, 1)

_tabulate_values(el, ξs) = _tabulate(shape_function_value, el, ξs, (num_cell_dofs(el),))
_tabulate_gradients(el, ξs) = _tabulate(shape_function_gradient, el, ξs, (num_cell_dofs(el), dimension(el)))

# f(el, ξ) has size dims at each point
function _tabulate(f::F, el::AbstractElementType, ξs::Array{T, N}, dims::Dims{M}) where {F, T, N, M}
    points = Base.tail(size(ξs))
    out = Array{T, M + N - 1}(undef, dims..., points...)
    n = prod(dims)
    for (p, point) in enumerate(CartesianIndices(points))
        vals = f(el, _evaluation_point(el, ξs, point))
        length(vals) == n || throw(DimensionMismatch("Unexpected number of shape function values"))
        for (i, val) in enumerate(vals)
            out[(p - 1) * n + i] = val
        end
    end
    return out
end

_evaluation_point(::AbstractElementType, ξs, point) = ξs[:, point]
_evaluation_point(::AbstractEdge, ξs, point) = ξs[1, point]

"""
$(TYPEDEF)
The entries of `AbstractInterpolants` at one quadrature point, for an element of dimension
`ND` with `NN` dofs whose geometry has `NG` nodes. The properties have the names of the
fields of the interpolants and are read from their arrays as `StaticArray`s when accessed.

See [`cell_interpolants`](@ref) and [`surface_interpolants`](@ref).
"""
struct PointInterpolants{ND, NN, NG, I <: AbstractInterpolants}
    interps::I
    index::Int

    function PointInterpolants{ND, NN, NG}(interps::I, index::Int) where {ND, NN, NG, I <: AbstractInterpolants}
        return new{ND, NN, NG, I}(interps, index)
    end
end

@inline dimension(::PointInterpolants{ND}) where ND = ND
Base.propertynames(p::PointInterpolants) = fieldnames(typeof(getfield(p, :interps)))
@inline Base.getproperty(p::PointInterpolants, name::Symbol) = _point_property(p, getfield(p, :interps), Val(name))

const _IsoparametricInterpolants = Union{H1OrL2Interpolants, H1OrL2InterpolantsWithHessians}
const _SubparametricInterpolants = Union{L2Interpolants, HcurlInterpolants, HdivInterpolants}

@inline _point_index(p::PointInterpolants) = getfield(p, :index)

@inline _point_property(p, interps, ::Val{:w}) = @inbounds interps.w[_point_index(p)]
@inline function _point_property(p::PointInterpolants{ND}, interps, ::Val{:ξ}) where ND
    return _load_vector(interps.ξ, Val(ND), _point_index(p))
end
@inline function _point_property(p::PointInterpolants{ND, NN}, interps::AbstractH1OrL2Interpolants, ::Val{:N}) where {ND, NN}
    return _load_vector(interps.N, Val(NN), _point_index(p))
end
@inline function _point_property(
    p::PointInterpolants{ND, NN}, interps::Union{HcurlInterpolants, HdivInterpolants}, ::Val{:N}
) where {ND, NN}
    return _load_matrix(interps.N, Val(NN), Val(ND), _point_index(p))
end
@inline function _point_property(p::PointInterpolants{ND, NN}, interps::AbstractH1OrL2Interpolants, ::Val{:∇N_ξ}) where {ND, NN}
    return _load_matrix(interps.∇N_ξ, Val(NN), Val(ND), _point_index(p))
end
@inline function _point_property(
    p::PointInterpolants{ND, NN}, interps::H1OrL2InterpolantsWithHessians, ::Val{:∇∇N_ξ}
) where {ND, NN}
    T, L = eltype(interps.∇∇N_ξ), NN * ND * ND
    return SArray{Tuple{NN, ND, ND}, T, 3, L}(_load_tuple(interps.∇∇N_ξ, Val(L), _point_index(p)))
end
@inline function _point_property(p::PointInterpolants{ND, NN}, interps::HdivInterpolants, ::Val{:divN_ξ}) where {ND, NN}
    return _load_vector(interps.divN_ξ, Val(NN), _point_index(p))
end
@inline function _point_property(p::PointInterpolants{ND, NN}, interps::HcurlInterpolants, ::Val{:curlN_ξ}) where {ND, NN}
    return _load_vector(interps.curlN_ξ, Val(NN), _point_index(p))
end
@inline function _point_property(p::PointInterpolants{ND, NN, NG}, interps::_SubparametricInterpolants, ::Val{:geometry_N}) where {ND, NN, NG}
    return _load_vector(interps.geometry_N, Val(NG), _point_index(p))
end
@inline function _point_property(p::PointInterpolants{ND, NN, NG}, interps::_SubparametricInterpolants, ::Val{:geometry_∇N_ξ}) where {ND, NN, NG}
    return _load_matrix(interps.geometry_∇N_ξ, Val(NG), Val(ND), _point_index(p))
end

# the shape functions of an isoparametric element also map its geometry
@inline _point_property(p, interps::_IsoparametricInterpolants, ::Val{:geometry_N}) = _point_property(p, interps, Val(:N))
@inline _point_property(p, interps::_IsoparametricInterpolants, ::Val{:geometry_∇N_ξ}) = _point_property(p, interps, Val(:∇N_ξ))

# entries of the i-th chunk of L entries of an array
@inline function _load_tuple(a::AbstractArray, ::Val{L}, i::Integer) where L
    offset = L * (i - 1)
    return ntuple(k -> @inbounds(a[offset + k]), Val(L))
end
@inline function _load_vector(a::AbstractArray{T}, ::Val{N}, i::Integer) where {T, N}
    return SVector{N, T}(_load_tuple(a, Val(N), i))
end
@inline function _load_matrix(a::AbstractArray{T}, ::Val{M}, ::Val{N}, i::Integer) where {T, M, N}
    return SMatrix{M, N, T, M * N}(_load_tuple(a, Val(M * N), i))
end

# M × N matrix with the entries of an element level array in column major order
@inline _element_matrix(a::SMatrix{M, N, T, L}, ::Val{M}, ::Val{N}) where {M, N, T, L} = a
@inline function _element_matrix(a::StaticArray{S, T}, ::Val{M}, ::Val{N}) where {S, T, M, N}
    length(a) == M * N || throw(DimensionMismatch("Unexpected number of entries for an element"))
    return SMatrix{M, N, T, M * N}(Tuple(a))
end
@inline function _element_matrix(a::AbstractArray, ::Val{M}, ::Val{N}) where {M, N}
    length(a) == M * N || throw(DimensionMismatch("Unexpected number of entries for an element"))
    return _load_matrix(a, Val(M), Val(N), 1)
end
