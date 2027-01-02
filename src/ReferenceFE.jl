"""
$(TYPEDEF)
Shape functions and quadrature rules of an element, with `C` the type of the interpolants of
the cell. See [`ReferenceFE`](@ref) and [`TypedReferenceFE`](@ref).
"""
abstract type AbstractReferenceFE{C <: AbstractInterpolants} end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
All data is in plain arrays, `Array`s by default, which `Adapt.adapt` moves to other backends.
The type depends on the kind of interpolants but not on the element or the quadrature rule, so
different elements can be stored in one `Vector` with a concrete element type.

The size of the element is therefore not known to the compiler. Use a
[`TypedReferenceFE`](@ref) in kernels and wherever performance matters.
"""
struct ReferenceFE{
    BDofs         <: AbstractMatrix{<:Integer},
    BNorms        <: AbstractMatrix{<:Number},
    CellInterps   <: AbstractInterpolants,
    SurfInterps   <: AbstractInterpolants
} <: AbstractReferenceFE{CellInterps}
    element::AbstractElementType
    boundary_dofs::BDofs
    boundary_normals::BNorms
    cell_interps::CellInterps
    surf_interps::SurfInterps
end

function ReferenceFE(
    el::AbstractElementType, q_rule::AbstractQuadratureType, interps_type::Type{IT} = _default_interpolants_type(el)
) where IT <: AbstractInterpolants
    bdofs = Matrix{Int}(boundary_dofs(el))
    if num_boundaries(el) > 0 && size(bdofs, 1) != num_dofs_on_boundary(el, 1)
        throw(DimensionMismatch("boundary_dofs and num_dofs_on_boundary do not agree"))
    end
    return ReferenceFE(
        el, bdofs, Matrix{Float64}(boundary_normals(el)),
        IT(el, cell_quadrature_points_and_weights(el, q_rule)...),
        IT(el, surface_quadrature_points_and_weights(el, q_rule)...)
    )
end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
A [`ReferenceFE`](@ref) with the element in its type, which shares its arrays. The dimension
and the number of dofs are known to the compiler, so methods for a single quadrature point
return `StaticArray`s without allocating. It can be passed to GPU kernels.

`NQ` is the number of quadrature points of the cell, or `nothing` if it is only known at run
time. See [`cell_reference_fe`](@ref), which sets it and leaves out the data of the sides.
"""
struct TypedReferenceFE{
    E             <: AbstractElementType,
    BDofs         <: Union{Nothing, AbstractMatrix{<:Integer}},
    BNorms        <: Union{Nothing, AbstractMatrix{<:Number}},
    CellInterps   <: AbstractInterpolants,
    SurfInterps   <: Union{Nothing, AbstractInterpolants},
    NQ
} <: AbstractReferenceFE{CellInterps}
    element::E
    boundary_dofs::BDofs
    boundary_normals::BNorms
    cell_interps::CellInterps
    surf_interps::SurfInterps

    @inline function TypedReferenceFE(
        el::E, bdofs::BD, bnorms::BN, cell_interps::C, surf_interps::S, ::Val{NQ} = Val(nothing)
    ) where {NQ, E, BD, BN, C, S}
        return new{E, BD, BN, C, S, NQ}(el, bdofs, bnorms, cell_interps, surf_interps)
    end
end

@inline _static_num_points(::TypedReferenceFE{E, BD, BN, C, S, NQ}) where {E, BD, BN, C, S, NQ} = NQ

"""
$(TYPEDSIGNATURES)
Type stable if `el` is, but `el` has to be the element of `re`.
"""
@inline function TypedReferenceFE(el::AbstractElementType, re::ReferenceFE)
    return TypedReferenceFE(el, re.boundary_dofs, re.boundary_normals, re.cell_interps, re.surf_interps)
end

"""
$(TYPEDSIGNATURES)
A `TypedReferenceFE` for GPU kernels over cells. The number of quadrature points is in its type,
which gives faster code, and it has no data of the sides, which makes kernels faster to launch.
Not type stable, so pass the result to a function.
"""
function cell_reference_fe(re::TypedReferenceFE)
    return TypedReferenceFE(
        re.element, nothing, nothing, re.cell_interps, nothing, Val(num_cell_quadrature_points(re))
    )
end

"""
$(TYPEDSIGNATURES)
Not type stable, so pass the result to a function.
"""
TypedReferenceFE(re::ReferenceFE) = TypedReferenceFE(re.element, re)

"""
$(TYPEDSIGNATURES)
"""
function TypedReferenceFE(el::AbstractElementType, q_rule::AbstractQuadratureType, interps_type::Type...)
    return TypedReferenceFE(el, ReferenceFE(el, q_rule, interps_type...))
end

"""
    with_typed_reference_fe(f, re, elements::Tuple)

Call `f` with the [`TypedReferenceFE`](@ref) of `re`, whose element has to be one of
`elements`. `f` is compiled for each of them and called without a dynamic dispatch, so this
does not allocate and is safe for `juliac --trim`.
"""
@inline function with_typed_reference_fe(f::F, re::ReferenceFE, elements::Tuple) where F
    el = re.element
    el isa typeof(first(elements)) && return f(TypedReferenceFE(el, re))
    return with_typed_reference_fe(f, re, Base.tail(elements))
end
with_typed_reference_fe(f::F, ::ReferenceFE, ::Tuple{}) where F =
    throw(ArgumentError("The element of the ReferenceFE is not one of the given elements"))

# f may call with_typed_reference_fe for another element. This tells inference that the
# recursion ends, otherwise it gives up on types which grow with each level.
for m in methods(with_typed_reference_fe)
    m.recursion_relation = Returns(true)
end

function Base.show(io::IO, re::AbstractReferenceFE)
    println(io, nameof(typeof(re)))
    println(io, "  Element type      = $(element(re))")
    println(io, "  Polynomial type   = $(polynomial_type(element(re)))")
    println(io, "  Polynomial degree = $(polynomial_degree(element(re)))")
end

# topology interface
boundary_element(re::AbstractReferenceFE, i::Int) = boundary_element(element(re), i)
"""
    boundary_normal(re, f)

Outward normal of side `f` of the reference element, always with three components.
"""
@inline boundary_normal(re::AbstractReferenceFE, f::Integer) = _load_vector(re.boundary_normals, Val(3), f)
dimension(re::ReferenceFE) = size(re.cell_interps.ξ, 1)
@inline dimension(re::TypedReferenceFE) = dimension(element(re))
element(re::AbstractReferenceFE) = re.element
num_boundaries(re::AbstractReferenceFE) = num_boundaries(element(re))
num_edges(re::AbstractReferenceFE) = num_edges(element(re))
num_faces(re::AbstractReferenceFE) = num_faces(element(re))
polynomial_degree(re::AbstractReferenceFE) = polynomial_degree(element(re))
vertex_coordinates(re::AbstractReferenceFE) = vertex_coordinates(element(re))

# dof interface
@inline geometry_element(re::AbstractReferenceFE) = _geometry_element(element(re), re.cell_interps)
@inline _geometry_element(e::AbstractElementType, ::AbstractInterpolants) = geometry_element(e)
@inline _geometry_element(e::AbstractElementType, ::L2Interpolants) = linear_element(e)
"""
$(TYPEDSIGNATURES)
Dofs on each side, one column per side.
"""
boundary_dofs(re::AbstractReferenceFE) = re.boundary_dofs
"""
$(TYPEDSIGNATURES)
Dofs on side `f` as an `SVector`.
"""
@inline function boundary_dofs(re::AbstractReferenceFE, f::Integer)
    @boundscheck checkbounds(re.boundary_dofs, :, f)
    return _load_vector(re.boundary_dofs, Val(num_dofs_on_boundary(element(re), 1)), f)
end
dof_coordinates(re::AbstractReferenceFE) = dof_coordinates(element(re))
interior_dofs(re::AbstractReferenceFE) = interior_dofs(element(re))
num_cell_dofs(re::ReferenceFE) = size(re.cell_interps.N, 1)
@inline num_cell_dofs(re::TypedReferenceFE) = num_cell_dofs(element(re))

"""
$(TYPEDSIGNATURES)
Shape functions of the cell at quadrature point `q`, see [`PointInterpolants`](@ref).
"""
Base.@propagate_inbounds function cell_interpolants(re::AbstractReferenceFE, q::Integer)
    return _point_interpolants(re, re.cell_interps, q)
end

"""
$(TYPEDSIGNATURES)
Shape functions at quadrature point `q` of side `f`, see [`PointInterpolants`](@ref).
"""
Base.@propagate_inbounds function surface_interpolants(re::AbstractReferenceFE, q::Integer, f::Integer)
    return _point_interpolants(re, re.surf_interps, q, f)
end

@inline function _point_interpolants(re::AbstractReferenceFE, interps, I::Vararg{Integer, N}) where N
    @boundscheck checkbounds(interps.w, I...)
    ND, NN, NG = dimension(re), num_cell_dofs(re), num_cell_dofs(geometry_element(re))
    return PointInterpolants{ND, NN, NG}(interps, _linear_index(interps.w, I...))
end

@inline _linear_index(w, q) = Int(q)
@inline _linear_index(w, q, f) = Int(q + (f - 1) * size(w, 1))

# quadrature interface
"""
    cell_quadrature_point(re, q)

Reference coordinates of quadrature point `q` of the cell.
"""
cell_quadrature_point(re::AbstractReferenceFE, q::Int) = cell_interpolants(re, q).ξ
"""
    cell_quadrature_weight(re, q)

Weight of quadrature point `q` of the cell.
"""
cell_quadrature_weight(re::AbstractReferenceFE, q::Int) = cell_interpolants(re, q).w
"""
    num_cell_quadrature_points(re)

Number of quadrature points of the cell.
"""
num_cell_quadrature_points(re::AbstractReferenceFE) = num_quadrature_points(re.cell_interps)
@inline function num_cell_quadrature_points(re::TypedReferenceFE)
    NQ = _static_num_points(re)
    return NQ === nothing ? num_quadrature_points(re.cell_interps) : NQ
end
"""
    num_surface_quadrature_points(re)

Number of quadrature points of each side.
"""
num_surface_quadrature_points(re::AbstractReferenceFE) = num_quadrature_points(re.surf_interps)
"""
    surface_quadrature_point(re, q, f)

Reference coordinates, in the cell, of quadrature point `q` of side `f`.
"""
surface_quadrature_point(re::AbstractReferenceFE, q::Int, f::Int) = surface_interpolants(re, q, f).ξ
"""
    surface_quadrature_weight(re, q, f)

Weight of quadrature point `q` of side `f`.
"""
surface_quadrature_weight(re::AbstractReferenceFE, q::Int, f::Int) = surface_interpolants(re, q, f).w

# interpolation interface
"""
    cell_shape_function_curl(re, q)

Scalar curls of the shape functions of an H(curl) element
at quadrature point `q` of the cell.
"""
cell_shape_function_curl(re::AbstractReferenceFE, q::Int) = cell_interpolants(re, q).curlN_ξ
"""
    surface_shape_function_curl(re, q, f)

Scalar curls of the shape functions of an H(curl) element
at quadrature point `q` of side `f`.
"""
surface_shape_function_curl(re::AbstractReferenceFE, q::Int, f::Int) = surface_interpolants(re, q, f).curlN_ξ
"""
    cell_shape_function_divergence(re, q)

Divergences of the shape functions of an H(div) element
at quadrature point `q` of the cell.
"""
cell_shape_function_divergence(re::AbstractReferenceFE, q::Int) = cell_interpolants(re, q).divN_ξ
"""
    surface_shape_function_divergence(re, q, f)

Divergences of the shape functions of an H(div) element
at quadrature point `q` of side `f`.
"""
surface_shape_function_divergence(re::AbstractReferenceFE, q::Int, f::Int) = surface_interpolants(re, q, f).divN_ξ
"""
    cell_shape_function_gradient(re, q)

Gradients of the shape functions with respect to the reference coordinates, one row per dof,
at quadrature point `q` of the cell.
"""
cell_shape_function_gradient(re::AbstractReferenceFE, q::Int) = cell_interpolants(re, q).∇N_ξ
"""
    surface_shape_function_gradient(re, q, f)

Gradients of the shape functions with respect to the reference coordinates, one row per dof,
at quadrature point `q` of side `f`.
"""
surface_shape_function_gradient(re::AbstractReferenceFE, q::Int, f::Int) = surface_interpolants(re, q, f).∇N_ξ
"""
    cell_shape_function_hessian(re, q)

Second derivatives of the shape functions, for elements with [`H1OrL2InterpolantsWithHessians`](@ref),
at quadrature point `q` of the cell.
"""
cell_shape_function_hessian(re::AbstractReferenceFE, q::Int) = cell_interpolants(re, q).∇∇N_ξ
"""
    surface_shape_function_hessian(re, q, f)

Second derivatives of the shape functions, for elements with [`H1OrL2InterpolantsWithHessians`](@ref),
at quadrature point `q` of side `f`.
"""
surface_shape_function_hessian(re::AbstractReferenceFE, q::Int, f::Int) = surface_interpolants(re, q, f).∇∇N_ξ
"""
    cell_shape_function_value(re, q)

Values of the shape functions, one per dof, or one row per dof if they are vectors,
at quadrature point `q` of the cell.
"""
cell_shape_function_value(re::AbstractReferenceFE, q::Int) = cell_interpolants(re, q).N
"""
    surface_shape_function_value(re, q, f)

Values of the shape functions, one per dof, or one row per dof if they are vectors,
at quadrature point `q` of side `f`.
"""
surface_shape_function_value(re::AbstractReferenceFE, q::Int, f::Int) = surface_interpolants(re, q, f).N
