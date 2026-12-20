@enum ElementTopology::Int32 begin
    EdgeTopology
    HexTopology
    QuadTopology
    TetTopology
    TriTopology
    VertexTopology
end

@enum InterpolationKind::Int32 begin
    EnrichedLagrangeInterpolation
    HermiteInterpolation
    LagrangeInterpolation
    SerendipityInterpolation
end

@enum QuadratureKind::Int32 begin
    GaussLegendreQuadrature
    GaussLobattoLegendreQuadrature
end

_element_topology(::AbstractVertex) = VertexTopology
_element_topology(::AbstractEdge) = EdgeTopology
_element_topology(::AbstractTri) = TriTopology
_element_topology(::AbstractQuad) = QuadTopology
_element_topology(::AbstractTet) = TetTopology
_element_topology(::AbstractHex) = HexTopology

_interpolation_kind(::Type{Lagrange}) = LagrangeInterpolation
_interpolation_kind(::Type{EnrichedLagrange}) = EnrichedLagrangeInterpolation
_interpolation_kind(::Type{Hermite}) = HermiteInterpolation
_interpolation_kind(::Type{Serendipity}) = SerendipityInterpolation
_interpolation_kind(::Type{PT}) where PT = throw(ArgumentError(
    "ArrayReferenceFE supports H1/L2 spaces only, got $PT"
))

_quadrature_kind(::GaussLegendre) = GaussLegendreQuadrature
_quadrature_kind(::GaussLobattoLegendre) = GaussLobattoLegendreQuadrature

"""
$(TYPEDEF)
Element and quadrature metadata held as runtime values so that
``ArrayReferenceFE`` types do not depend on the element. It is isbits and is
read on the host without touching device arrays. The per-boundary counts are
`-1` when boundaries differ.
$(TYPEDFIELDS)
"""
struct ElementInfo
    topology::ElementTopology
    interpolation::InterpolationKind
    polynomial_degree::Int32
    quadrature::QuadratureKind
    cell_quadrature_degree::Int32
    surface_quadrature_degree::Int32
    num_cell_dofs::Int32
    num_boundaries::Int32
    num_dofs_per_boundary::Int32
    num_surface_quadrature_points::Int32
    has_hessians::Bool
end

"""
$(TYPEDEF)
Reference element tabulated into plain arrays. The type depends only on the
scalar type ``T``, the dimension ``ND`` and the array types, so reference
elements of different topology, interpolation, polynomial degree and
quadrature rule share one concrete type and can be stored in a
type-stable `Vector` or adapted to device arrays.

Layouts, with the quadrature point last:

- `w`: `(NQ,)`, `ξ`: `(ND, NQ)`, `N`: `(NN, NQ)`
- `∇N_ξ`: `(ND, NN, NQ)`, `∇∇N_ξ`: `(ND, ND, NN, NQ)` (size zero without hessians)

Surface arrays use the same layouts with the points of all faces
concatenated; face `f` owns columns `surf_offsets[f]:surf_offsets[f + 1] - 1`.
Boundary dofs are stored in the same compressed fashion.

$(TYPEDFIELDS)
"""
struct ArrayReferenceFE{
    T, ND,
    V  <: AbstractVector{T},
    M  <: AbstractMatrix{T},
    A3 <: AbstractArray{T, 3},
    A4 <: AbstractArray{T, 4},
    VI <: AbstractVector{Int32}
}
    info::ElementInfo
    w::V
    ξ::M
    N::M
    ∇N_ξ::A3
    ∇∇N_ξ::A4
    surf_offsets::VI
    surf_w::V
    surf_ξ::M
    surf_N::M
    surf_∇N_ξ::A3
    surf_∇∇N_ξ::A4
    boundary_dof_offsets::VI
    boundary_dofs::VI
    boundary_normals::M
    surf_measure_scale::V
end

function ArrayReferenceFE{T, ND}(
    info, w, ξ, N, ∇N_ξ, ∇∇N_ξ,
    surf_offsets, surf_w, surf_ξ, surf_N, surf_∇N_ξ, surf_∇∇N_ξ,
    boundary_dof_offsets, boundary_dofs, boundary_normals, surf_measure_scale
) where {T, ND}
    return ArrayReferenceFE{
        T, ND,
        typeof(w), typeof(ξ), typeof(∇N_ξ), typeof(∇∇N_ξ), typeof(surf_offsets)
    }(
        info, w, ξ, N, ∇N_ξ, ∇∇N_ξ,
        surf_offsets, surf_w, surf_ξ, surf_N, surf_∇N_ξ, surf_∇∇N_ξ,
        boundary_dof_offsets, boundary_dofs, boundary_normals, surf_measure_scale
    )
end

_evaluation_point(::AbstractEdge, ξ) = ξ[1]
_evaluation_point(::AbstractElementType, ξ) = ξ

function _copy_hessian!(dest, H, NN, ND)
    if size(H) == (NN, ND, ND)
        dest .= permutedims(H, (2, 3, 1))
    elseif size(H) == (ND, ND, NN)
        dest .= H
    else
        throw(DimensionMismatch("unexpected shape function hessian size $(size(H))"))
    end
    return dest
end

function _tabulate(el::AbstractElementType, ξs::AbstractMatrix, hessians::Bool)
    ND, NQ = size(ξs)
    NN = num_cell_dofs(el)
    N = zeros(Float64, NN, NQ)
    ∇N = zeros(Float64, ND, NN, NQ)
    ∇∇N = hessians ? zeros(Float64, ND, ND, NN, NQ) : zeros(Float64, 0, 0, 0, 0)
    for q in 1:NQ
        ξ = _evaluation_point(el, ξs[:, q])
        N[:, q] .= vec(shape_function_value(el, ξ))
        ∇N[:, :, q] .= transpose(reshape(shape_function_gradient(el, ξ), NN, ND))
        if hessians
            _copy_hessian!(view(∇∇N, :, :, :, q), shape_function_hessian(el, ξ), NN, ND)
        end
    end
    return N, ∇N, ∇∇N
end

_reference_boundary_measure(::AbstractEdge, ::Int) = 1.

function _reference_boundary_measure(e::AbstractFace, f::Int)
    V = vertex_coordinates(e)
    E = edge_vertices(e)
    return norm(V[:, E[2, f]] - V[:, E[1, f]])
end

function _reference_boundary_measure(e::AbstractVolume, f::Int)
    V = vertex_coordinates(e)
    ids = face_vertices(e)[:, f]
    a = zeros(3)
    for k in eachindex(ids)
        a .+= cross(V[:, ids[k]], V[:, ids[mod1(k + 1, length(ids))]])
    end
    return norm(a) / 2
end

"""
$(TYPEDSIGNATURES)
Tabulates the cell and surface interpolants of `el` at the points of
`q_rule` using the existing shape function and quadrature routines.
Hessians are tabulated when `hessians = true`; otherwise the hessian
arrays are empty and the type is unchanged.
"""
function ArrayReferenceFE(
    el::AbstractElementType, q_rule::AbstractQuadratureType;
    hessians::Bool = false
)
    ND = dimension(el)
    ND > 0 || throw(ArgumentError("ArrayReferenceFE requires an element of dimension ≥ 1"))
    interpolation = _interpolation_kind(polynomial_type(el))
    NN = num_cell_dofs(el)
    NB = num_boundaries(el)

    ξs, ws = cell_quadrature_points_and_weights(el, q_rule)
    ξs = reshape(Float64.(ξs), ND, :)
    N, ∇N, ∇∇N = _tabulate(el, ξs, hessians)

    sξs, sws = surface_quadrature_points_and_weights(el, q_rule)
    NQS = size(sws, 1)
    surf_ξ = reshape(Float64.(sξs), ND, NQS * NB)
    surf_w = vec(Float64.(sws))
    surf_N, surf_∇N, surf_∇∇N = _tabulate(el, surf_ξ, hessians)
    surf_offsets = Int32.(1 .+ NQS .* (0:NB))

    surf_measure_scale = map(1:NB) do f
        _reference_boundary_measure(el, f) / sum(@view surf_w[surf_offsets[f]:surf_offsets[f + 1] - 1])
    end

    bd = boundary_dofs(el)
    bdof_lists = [Int32.(bd[1:num_dofs_on_boundary(el, f), f]) for f in 1:NB]
    bdof_offsets = Int32.(cumsum([1; length.(bdof_lists)]))

    CD = cell_quadrature_degree(q_rule)
    SD = surface_quadrature_degree(q_rule)
    _uniform(counts) = isempty(counts) ? 0 : (allequal(counts) ? first(counts) : -1)
    info = ElementInfo(
        _element_topology(el), interpolation, polynomial_degree(el),
        _quadrature_kind(q_rule), CD, SD, NN, NB,
        _uniform(length.(bdof_lists)), _uniform(diff(surf_offsets)), hessians
    )
    return ArrayReferenceFE{Float64, ND}(
        info, Float64.(ws), ξs, N, ∇N, ∇∇N,
        surf_offsets, surf_w, surf_ξ, surf_N, surf_∇N, surf_∇∇N,
        bdof_offsets, reduce(vcat, bdof_lists; init = Int32[]),
        Float64.(boundary_normals(el)[1:ND, :]), surf_measure_scale
    )
end

"""
$(TYPEDSIGNATURES)
Converts a static ``ReferenceFE`` into an ``ArrayReferenceFE`` with the same
element and quadrature rule.
"""
ArrayReferenceFE(re::ReferenceFE; hessians::Bool = false) =
    ArrayReferenceFE(element(re), quadrature_rule(re)(); hessians = hessians)

function Base.show(io::IO, re::ArrayReferenceFE{T, ND}) where {T, ND}
    info = re.info
    println(io, "ArrayReferenceFE{$T, $ND}")
    println(io, "  Topology          = $(info.topology)")
    println(io, "  Interpolation     = $(info.interpolation)")
    println(io, "  Polynomial degree = $(info.polynomial_degree)")
    println(io, "  Quadrature        = $(info.quadrature)($(info.cell_quadrature_degree), $(info.surface_quadrature_degree))")
    print(io,   "  Hessians          = $(info.has_hessians)")
end

element_info(re::ArrayReferenceFE) = re.info
dimension(::ArrayReferenceFE{T, ND}) where {T, ND} = ND
has_hessians(re::ArrayReferenceFE) = re.info.has_hessians
num_boundaries(re::ArrayReferenceFE) = Int(re.info.num_boundaries)
@inline num_cell_dofs(re::ArrayReferenceFE) = Int(re.info.num_cell_dofs)
polynomial_degree(re::ArrayReferenceFE) = Int(re.info.polynomial_degree)

@inline num_cell_quadrature_points(re::ArrayReferenceFE) = length(re.w)
@inline num_surface_quadrature_points(re::ArrayReferenceFE, f::Int) =
    Int(@inbounds re.surf_offsets[f + 1] - re.surf_offsets[f])
"""
$(TYPEDSIGNATURES)
Number of quadrature points per face, which all faces share for the elements
currently implemented. Read from `ElementInfo`, so it is safe on the host for
device-backed reference elements.
"""
@inline num_surface_quadrature_points(re::ArrayReferenceFE) = Int(re.info.num_surface_quadrature_points)

@inline boundary_dofs(re::ArrayReferenceFE, f::Int) =
    @inbounds view(re.boundary_dofs, re.boundary_dof_offsets[f]:re.boundary_dof_offsets[f + 1] - 1)
@inline boundary_normal(re::ArrayReferenceFE{T, ND}, f::Int) where {T, ND} =
    @inbounds SVector{ND, T}(ntuple(d -> re.boundary_normals[d, f], Val(ND)))

"""
$(TYPEDEF)
Interpolants of a single quadrature point of an ``ArrayReferenceFE``. Holds
the parent arrays and the point's column index, so constructing one is free
and the struct is isbits once its arrays are device arrays.
$(TYPEDFIELDS)
"""
struct ArrayInterpolants{T, ND, V, M, A3, A4} <: AbstractDynamicInterpolants
    w::V
    ξ::M
    N::M
    ∇N_ξ::A3
    ∇∇N_ξ::A4
    index::Int
end

function ArrayInterpolants{T, ND}(w, ξ, N, ∇N_ξ, ∇∇N_ξ, index) where {T, ND}
    return ArrayInterpolants{T, ND, typeof(w), typeof(ξ), typeof(∇N_ξ), typeof(∇∇N_ξ)}(
        w, ξ, N, ∇N_ξ, ∇∇N_ξ, index
    )
end

"""
$(TYPEDSIGNATURES)
"""
@inline cell_interpolants(re::ArrayReferenceFE{T, ND}, q::Int) where {T, ND} =
    ArrayInterpolants{T, ND}(re.w, re.ξ, re.N, re.∇N_ξ, re.∇∇N_ξ, q)

"""
$(TYPEDSIGNATURES)
"""
@inline surface_interpolants(re::ArrayReferenceFE{T, ND}, q::Int, f::Int) where {T, ND} =
    ArrayInterpolants{T, ND}(
        re.surf_w, re.surf_ξ, re.surf_N, re.surf_∇N_ξ, re.surf_∇∇N_ξ,
        Int(@inbounds re.surf_offsets[f]) + q - 1
    )

dimension(::ArrayInterpolants{T, ND}) where {T, ND} = ND
has_hessians(interps::ArrayInterpolants) = size(interps.∇∇N_ξ, 4) > 0
@inline num_cell_dofs(interps::ArrayInterpolants) = size(interps.N, 1)

@inline quadrature_weight(interps::ArrayInterpolants) = @inbounds interps.w[interps.index]
@inline quadrature_point(interps::ArrayInterpolants{T, ND}) where {T, ND} =
    @inbounds SVector{ND, T}(ntuple(d -> interps.ξ[d, interps.index], Val(ND)))

# whole point, NN, NN × ND and NN × ND × ND as in the static interpolants
@inline shape_function_value(interps::ArrayInterpolants) =
    view(interps.N, :, interps.index)
@inline shape_function_gradient(interps::ArrayInterpolants) =
    transpose(view(interps.∇N_ξ, :, :, interps.index))
@inline shape_function_hessian(interps::ArrayInterpolants) =
    PermutedDimsArray(view(interps.∇∇N_ξ, :, :, :, interps.index), (3, 1, 2))

# single node
@inline shape_function_value(interps::ArrayInterpolants, a::Int) =
    @inbounds interps.N[a, interps.index]
@inline shape_function_gradient(interps::ArrayInterpolants{T, ND}, a::Int) where {T, ND} =
    @inbounds SVector{ND, T}(ntuple(d -> interps.∇N_ξ[d, a, interps.index], Val(ND)))
@inline shape_function_hessian(interps::ArrayInterpolants{T, ND}, a::Int) where {T, ND} =
    SMatrix{ND, ND, T, ND * ND}(ntuple(
        k -> interps.∇∇N_ξ[mod1(k, ND), cld(k, ND), a, interps.index], Val(ND * ND)
    ))

cell_quadrature_point(re::ArrayReferenceFE, q::Int) = quadrature_point(cell_interpolants(re, q))
cell_quadrature_weight(re::ArrayReferenceFE, q::Int) = quadrature_weight(cell_interpolants(re, q))
cell_shape_function_value(re::ArrayReferenceFE, q::Int) = shape_function_value(cell_interpolants(re, q))
cell_shape_function_gradient(re::ArrayReferenceFE, q::Int) = shape_function_gradient(cell_interpolants(re, q))
cell_shape_function_hessian(re::ArrayReferenceFE, q::Int) = shape_function_hessian(cell_interpolants(re, q))
surface_quadrature_point(re::ArrayReferenceFE, q::Int, f::Int) = quadrature_point(surface_interpolants(re, q, f))
surface_quadrature_weight(re::ArrayReferenceFE, q::Int, f::Int) = quadrature_weight(surface_interpolants(re, q, f))
surface_shape_function_value(re::ArrayReferenceFE, q::Int, f::Int) = shape_function_value(surface_interpolants(re, q, f))
surface_shape_function_gradient(re::ArrayReferenceFE, q::Int, f::Int) = shape_function_gradient(surface_interpolants(re, q, f))
surface_shape_function_hessian(re::ArrayReferenceFE, q::Int, f::Int) = shape_function_hessian(surface_interpolants(re, q, f))

@inline _node_coordinates(X::AbstractMatrix, a::Int, ::Val{ND}) where ND =
    @inbounds SVector{ND, eltype(X)}(ntuple(d -> X[d, a], Val(ND)))
@inline _node_coordinates(X::AbstractVector, a::Int, ::Val{ND}) where ND =
    @inbounds SVector{ND, eltype(X)}(ntuple(d -> X[(a - 1) * ND + d], Val(ND)))

# Isoparametric map X(ξ) = Σ_a X_a N_a(ξ): returns X_q, J = ∂X/∂ξ and ∂²X_k/∂ξ∂ξ.
@inline function _map_geometry(interps::ArrayInterpolants{T, ND}, X) where {T, ND}
    R = promote_type(T, eltype(X))
    X_q = zero(SVector{ND, R})
    J = zero(SMatrix{ND, ND, R, ND * ND})
    ∇∇X = SVector{ND}(ntuple(_ -> zero(SMatrix{ND, ND, R, ND * ND}), Val(ND)))
    hess = has_hessians(interps)
    for a in 1:num_cell_dofs(interps)
        X_a = _node_coordinates(X, a, Val(ND))
        X_q += shape_function_value(interps, a) * X_a
        J += X_a * shape_function_gradient(interps, a)'
        if hess
            H_a = shape_function_hessian(interps, a)
            ∇∇X += SVector{ND}(ntuple(k -> X_a[k] * H_a, Val(ND)))
        end
    end
    return X_q, J, ∇∇X
end

"""
$(TYPEDEF)
Physical interpolants at one cell quadrature point. Gradients and hessians
are mapped per node when requested rather than stored, so the struct size
depends only on ``ND``. `X` may be an `ND × NN` matrix or a flat vector of
length `ND * NN`; its element type may differ from the reference data
(e.g. dual numbers).
$(TYPEDFIELDS)
"""
struct MappedArrayInterpolants{T, ND, I <: ArrayInterpolants, NDND}
    interps::I
    X_q::SVector{ND, T}
    J_inv::SMatrix{ND, ND, T, NDND}
    JxW::T
    ∇∇X::SVector{ND, SMatrix{ND, ND, T, NDND}}
end

@inline function MappedArrayInterpolants(interps::ArrayInterpolants, X)
    X_q, J, ∇∇X = _map_geometry(interps, X)
    return MappedArrayInterpolants(interps, X_q, inv(J), det(J) * quadrature_weight(interps), ∇∇X)
end

@inline MappedArrayInterpolants(re::ArrayReferenceFE, X, q::Int) =
    MappedArrayInterpolants(cell_interpolants(re, q), X)

"""
$(TYPEDEF)
Physical interpolants at one surface quadrature point. The area element and
outward unit normal follow from Nanson's formula, so curved faces of
higher-order elements are handled exactly.
$(TYPEDFIELDS)
"""
struct MappedArraySurfaceInterpolants{T, ND, I <: ArrayInterpolants, NDND}
    interps::I
    X_q::SVector{ND, T}
    J_inv::SMatrix{ND, ND, T, NDND}
    JxW::T
    n::SVector{ND, T}
    ∇∇X::SVector{ND, SMatrix{ND, ND, T, NDND}}
end

@inline function MappedArraySurfaceInterpolants(re::ArrayReferenceFE, X, q::Int, f::Int)
    interps = surface_interpolants(re, q, f)
    X_q, J, ∇∇X = _map_geometry(interps, X)
    J_inv = inv(J)
    # Nanson: n da = det(J) J⁻ᵀ N dA
    v = det(J) * (J_inv' * boundary_normal(re, f))
    da = norm(v)
    JxW = da * (@inbounds re.surf_measure_scale[f]) * quadrature_weight(interps)
    return MappedArraySurfaceInterpolants(interps, X_q, J_inv, JxW, v / da, ∇∇X)
end

const _MappedArrayInterpolants = Union{MappedArrayInterpolants, MappedArraySurfaceInterpolants}

dimension(m::_MappedArrayInterpolants) = dimension(m.interps)
@inline num_cell_dofs(m::_MappedArrayInterpolants) = num_cell_dofs(m.interps)
@inline shape_function_value(m::_MappedArrayInterpolants) = shape_function_value(m.interps)
@inline shape_function_value(m::_MappedArrayInterpolants, a::Int) = shape_function_value(m.interps, a)
@inline shape_function_gradient(m::_MappedArrayInterpolants, a::Int) =
    m.J_inv' * shape_function_gradient(m.interps, a)

# ∇_X∇_X N_a = J⁻ᵀ (∇_ξ∇_ξ N_a − Σ_k (∇_X N_a)_k ∇_ξ∇_ξ X_k) J⁻¹
@inline function shape_function_hessian(m::_MappedArrayInterpolants, a::Int)
    g = shape_function_gradient(m, a)
    H = shape_function_hessian(m.interps, a)
    for k in eachindex(g)
        H -= g[k] * m.∇∇X[k]
    end
    return m.J_inv' * H * m.J_inv
end
