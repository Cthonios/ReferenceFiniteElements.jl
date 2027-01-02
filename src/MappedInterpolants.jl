"""
$(TYPEDEF)
$(TYPEDFIELDS)
See [`map_interpolants`](@ref).
"""
struct MappedH1OrL2Interpolants{A, B, C, D}
    X_q::A
    N::B
    ∇N_X::C
    JxW::D
end

"""
$(TYPEDSIGNATURES)
`X` has the coordinates of the nodes that map the geometry as columns, which are the
vertices for `L2Interpolants`. It can also be any array with the same entries in that order.
"""
@inline function MappedH1OrL2Interpolants(
    interps::PointInterpolants{ND, NN, NG, <:AbstractH1OrL2Interpolants}, X::AbstractArray
) where {ND, NN, NG}
    X = _element_matrix(X, Val(ND), Val(NG))
    N, ∇N_ξ = interps.N, interps.∇N_ξ
    geometry_N, geometry_∇N_ξ = _geometry_shape_functions(getfield(interps, :interps), interps, N, ∇N_ξ)
    F = X * geometry_∇N_ξ
    return MappedH1OrL2Interpolants(X * geometry_N, N, _map_gradients(∇N_ξ, inv(F)), det(F) * interps.w)
end

# avoids reading the same arrays twice
@inline _geometry_shape_functions(::_IsoparametricInterpolants, interps, N, ∇N_ξ) = N, ∇N_ξ
@inline _geometry_shape_functions(::L2Interpolants, interps, N, ∇N_ξ) = interps.geometry_N, interps.geometry_∇N_ξ

# ∇N_ξ * F⁻¹. The product of StaticArrays is slow for elements with many nodes
@inline function _map_gradients(∇N_ξ::SMatrix{NN, ND, T, L}, F_inv::SMatrix{ND, ND, U, NF}) where {NN, ND, T, L, U, NF}
    NN <= 8 && return ∇N_ξ * F_inv
    return SMatrix{NN, ND, promote_type(T, U), L}(ntuple(Val(L)) do i
        n, d = (i - 1) % NN + 1, (i - 1) ÷ NN + 1
        _row_dot_column(∇N_ξ, F_inv, n, d, Val(ND))
    end)
end

# sum of the first K terms of row n of A times column d of B
@inline _row_dot_column(A, B, n, d, ::Val{1}) = @inbounds A[n, 1] * B[1, d]
@inline function _row_dot_column(A, B, n, d, ::Val{K}) where K
    return @inbounds muladd(A[n, K], B[K, d], _row_dot_column(A, B, n, d, Val(K - 1)))
end

@inline function MappedH1OrL2Interpolants(e::AbstractReferenceFE, X, q)
    return MappedH1OrL2Interpolants(cell_interpolants(e, q), X)
end

dimension(interps::MappedH1OrL2Interpolants) = size(interps.∇N_X, 1)

"""
$(TYPEDEF)
$(TYPEDFIELDS)
`N_reduced` has the shape functions of the dofs on the side. In 3D `n` is the normal of the physical
side, in 2D it is the one of the reference element.
"""
struct MappedH1OrL2SurfaceInterpolants{
    A <: AbstractArray, 
    B <: AbstractArray, 
    C <: AbstractArray,
    D <: Number,
    E <: AbstractArray
  }
    X_q::A
    N::B
    N_reduced::C
    JxW::D
    n::E
end

# specialize for surface shape functions
@inline function MappedH1OrL2SurfaceInterpolants(e::AbstractReferenceFE, X::AbstractArray, q::Integer, f::Integer)
    (; w, N) = interps = surface_interpolants(e, q, f)
    X = _element_matrix(X, Val(dimension(interps)), Val(num_cell_dofs(geometry_element(e))))
    NNPS = num_cell_dofs(boundary_element(e, f))
    edge_nodes = SVector{NNPS, Int}(boundary_dofs(e, f))
    N_reduced = @inbounds N[edge_nodes]

    # Physical coordinates of the face nodes (columns of X indexed by local face-node ids)
    X_face = @inbounds X[:, edge_nodes]

    # Jacobian and outward unit normal, dispatched on boundary element dimension.
    # The quadrature weights w come from the reference element (e.g. Gauss-Legendre
    # on [-1,1] for unshifted edges, or on [0,1] for shifted edges).  The physical
    # Jacobian must map from reference measure to physical measure, so
    #   det_J = physical_length_or_area / reference_length_or_area.
    # For shifted edges ([0,1], ref_length=1) det_J = physical_length.
    # For unshifted edges ([-1,1], ref_length=2) det_J = physical_length / 2.
    # Analogously for 2D faces (shifted Tri on [0,1]², area=1/2; unshifted Quad
    # on [-1,1]², area=4).
    be = boundary_element(e.element, f)
    if dimension(be) == 1
        X_diff = X_face[:, 2] - X_face[:, 1]
        # ref_len = be.shifted ? 1.0 : 2.0
        ref_len = _is_shifted(be) ? 1.0 : 2.0
        det_J  = norm(X_diff) / ref_len
        n      = boundary_normal(e, f)
    else
        t1    = X_face[:, 2] - X_face[:, 1]
        t2    = X_face[:, 3] - X_face[:, 1]
        n_raw = cross(t1, t2)
        # det_J is the ratio of the physical face area to the reference face
        # area.  For a triangle t1 and t2 are two edges, so |t1 × t2| is twice
        # the physical area, and the reference triangle on [0,1]² has area 1/2:
        # the ratio is |t1 × t2|.  For a quadrilateral t2 is the diagonal from
        # node 1 to node 3, so |t1 × t2| is the area of the parallelogram
        # spanned by the first two edges (the physical area for a
        # parallelogram face), and the reference square on [-1,1]² has area 4.
        det_J = isa(be, AbstractTri) ? norm(n_raw) : norm(n_raw) / 4.0
        n     = n_raw / norm(n_raw)
    end

    # Physical coordinates at the quadrature point
    X_q = X_face * N_reduced

    JxW = det_J * w
    return MappedH1OrL2SurfaceInterpolants(X_q, N, N_reduced, JxW, n)
end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
"""
struct MappedHdivInterpolants{A, B, C, D}
    X_q::A
    N::B
    divN_X::C
    JxW::D
end

"""
$(TYPEDSIGNATURES)
Maps shape functions with the contravariant Piola transform, which preserves
fluxes through the sides of the element. With `F = ∂X/∂ξ`

``N_X = F N_ξ / det F`` and ``∇_X ⋅ N_X = ∇_ξ ⋅ N_ξ / det F``

`X` has the coordinates of the vertices as columns. `orientations` is `1` for dofs
with a positive direction out of the element and `-1` for the others.
"""
@inline function MappedHdivInterpolants(
    interps::PointInterpolants{ND, NN, NG, <:HdivInterpolants}, X::AbstractArray
) where {ND, NN, NG}
    X = _element_matrix(X, Val(ND), Val(NG))
    F = X * interps.geometry_∇N_ξ
    detF = det(F)
    return MappedHdivInterpolants(
        X * interps.geometry_N,
        interps.N * F' / detF,
        interps.divN_ξ / detF,
        detF * interps.w
    )
end

@inline function MappedHdivInterpolants(interps::PointInterpolants, X, orientations)
    mapped = MappedHdivInterpolants(interps, X)
    return MappedHdivInterpolants(
        mapped.X_q, orientations .* mapped.N, orientations .* mapped.divN_X, mapped.JxW
    )
end

@inline function MappedHdivInterpolants(e::AbstractReferenceFE, X, q)
    return MappedHdivInterpolants(cell_interpolants(e, q), X)
end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
`N_reduced` has the outward normal components of the shape functions of the side.
"""
struct MappedHdivSurfaceInterpolants{A, B, C, D, E}
    X_q::A
    N::B
    N_reduced::C
    JxW::D
    n::E
end

"""
$(TYPEDSIGNATURES)
"""
function MappedHdivSurfaceInterpolants(e::AbstractReferenceFE, X::AbstractArray, q::Integer, f::Integer)
    X = _element_matrix(X, Val(dimension(e)), Val(num_cell_dofs(geometry_element(e))))
    return MappedHdivSurfaceInterpolants(e, X, q, f)
end

function MappedHdivSurfaceInterpolants(
    e::AbstractReferenceFE, X::SMatrix{2, NG, T, NX}, q::Integer, f::Integer
) where {NG, T <: Number, NX}
    interps = surface_interpolants(e, q, f)
    mapped = MappedHdivInterpolants(interps, X)
    t, det_J = _side_tangent(e, X, f)
    n = SVector{2, T}(t[2], -t[1])

    N_reduced = (mapped.N * n)[boundary_dofs(e, f)]
    return MappedHdivSurfaceInterpolants(
        mapped.X_q, mapped.N, N_reduced, det_J * interps.w, n
    )
end

# With F = ∂X/∂ξ, Nanson's formula n da = det(F) F^{-T} n_ξ da_ξ gives the normal and
# the area at each point, also on faces of a hexahedron that are not planar
function MappedHdivSurfaceInterpolants(
    e::AbstractReferenceFE, X::SMatrix{3, NG, T, NX}, q::Integer, f::Integer
) where {NG, T <: Number, NX}
    interps = surface_interpolants(e, q, f)
    mapped = MappedHdivInterpolants(interps, X)
    F = X * interps.geometry_∇N_ξ
    n_ξ = boundary_normal(e, f)
    n_da = det(F) * (inv(F)' * n_ξ) * _face_area_ratio(element(e), f)
    da = norm(n_da)
    n = n_da / da

    N_reduced = (mapped.N * n)[boundary_dofs(e, f)]
    return MappedHdivSurfaceInterpolants(mapped.X_q, mapped.N, N_reduced, da * interps.w, n)
end

# area of a face of the reference element over that of the element of its quadrature rule
_face_area_ratio(::AbstractHex, f::Integer) = 1.0
_face_area_ratio(::AbstractTet, f::Integer) = f == 2 ? sqrt(3.0) : 1.0

# unit tangent of side f of a 2D element, which goes from vertex f to the next one,
# and the ratio of its physical to its reference length
function _side_tangent(e::AbstractReferenceFE, X::SMatrix{2, NG, T, NX}, f::Integer) where {NG, T <: Number, NX}
    g = mod1(f + 1, NG)
    t = SVector{2, T}(X[1, g] - X[1, f], X[2, g] - X[2, f])
    len = norm(t)
    ref_len = _is_shifted(boundary_element(e, f)) ? 1.0 : 2.0
    return t / len, len / ref_len
end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
"""
struct MappedHcurlInterpolants{A, B, C, D}
    X_q::A
    N::B
    curlN_X::C
    JxW::D
end

"""
$(TYPEDSIGNATURES)
Maps shape functions with the covariant Piola transform, which preserves
circulations along the edges of the element. With `F = ∂X/∂ξ`

``N_X = F^{-T} N_ξ`` and ``∇_X × N_X = ∇_ξ × N_ξ / det F``

where the curl is the scalar curl in 2D. `X` has the coordinates of the vertices as
columns. `orientations` is `1` for dofs with a positive direction counterclockwise
around the element and `-1` for the others.
"""
@inline function MappedHcurlInterpolants(
    interps::PointInterpolants{ND, NN, NG, <:HcurlInterpolants}, X::AbstractArray
) where {ND, NN, NG}
    X = _element_matrix(X, Val(ND), Val(NG))
    F = X * interps.geometry_∇N_ξ
    detF = det(F)
    return MappedHcurlInterpolants(
        X * interps.geometry_N,
        interps.N * inv(F),
        interps.curlN_ξ / detF,
        detF * interps.w
    )
end

@inline function MappedHcurlInterpolants(interps::PointInterpolants, X, orientations)
    mapped = MappedHcurlInterpolants(interps, X)
    return MappedHcurlInterpolants(
        mapped.X_q, orientations .* mapped.N, orientations .* mapped.curlN_X, mapped.JxW
    )
end

@inline function MappedHcurlInterpolants(e::AbstractReferenceFE, X, q)
    return MappedHcurlInterpolants(cell_interpolants(e, q), X)
end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
`N_reduced` has the components of the shape functions of the side along its unit
tangent `t`, which points counterclockwise around the element.
"""
struct MappedHcurlSurfaceInterpolants{A, B, C, D, E}
    X_q::A
    N::B
    N_reduced::C
    JxW::D
    t::E
end

"""
$(TYPEDSIGNATURES)
Only for 2D elements.
"""
function MappedHcurlSurfaceInterpolants(e::AbstractReferenceFE, X::AbstractArray, q::Integer, f::Integer)
    X = _element_matrix(X, Val(dimension(e)), Val(num_cell_dofs(geometry_element(e))))
    return MappedHcurlSurfaceInterpolants(e, X, q, f)
end

function MappedHcurlSurfaceInterpolants(
    e::AbstractReferenceFE, X::SMatrix{2, NG, T, NX}, q::Integer, f::Integer
) where {NG, T <: Number, NX}
    interps = surface_interpolants(e, q, f)
    mapped = MappedHcurlInterpolants(interps, X)
    t, det_J = _side_tangent(e, X, f)
    N_reduced = (mapped.N * t)[boundary_dofs(e, f)]
    return MappedHcurlSurfaceInterpolants(
        mapped.X_q, mapped.N, N_reduced, det_J * interps.w, t
    )
end
