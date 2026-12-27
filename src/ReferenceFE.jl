"""
$(TYPEDEF)
"""
abstract type AbstractInterpolants end
abstract type AbstractDynamicInterpolants <: AbstractInterpolants end # TODO implment
abstract type AbstractStaticInterpolants <: AbstractInterpolants end
dimension(interps::AbstractStaticInterpolants) = size(interps.ξ, 1)
num_quadrature_points(interps::AbstractVector{T}) where T <: AbstractStaticInterpolants = length(interps)
num_quadrature_points(interps::AbstractMatrix{T}) where T <: AbstractStaticInterpolants = size(interps, 1)
quadrature_point(interps::AbstractVector{T}, q::Int) where T <: AbstractStaticInterpolants = interps[q].ξ
quadrature_point(interps::AbstractMatrix{T}, q::Int, f::Int) where T <: AbstractStaticInterpolants = interps[q, f].ξ
quadrature_weight(interps::AbstractVector{T}, q::Int) where T <: AbstractStaticInterpolants = interps[q].w
quadrature_weight(interps::AbstractMatrix{T}, q::Int, f::Int) where T <: AbstractStaticInterpolants = interps[q, f].w
shape_function_value(interps::AbstractVector{T}, q::Int) where T <: AbstractStaticInterpolants = interps[q].N
shape_function_value(interps::AbstractMatrix{T}, q::Int, f::Int) where T <: AbstractStaticInterpolants = interps[q, f].N

abstract type AbstractStaticH1OrL2Interpolants <: AbstractStaticInterpolants end
shape_function_gradient(interps::AbstractVector{T}, q::Int) where T <: AbstractStaticH1OrL2Interpolants = interps[q].∇N_ξ
shape_function_gradient(interps::AbstractMatrix{T}, q::Int, f::Int) where T <: AbstractStaticH1OrL2Interpolants = interps[q, f].∇N_ξ

struct StaticH1OrL2Interpolants{
    RT <: Number,
    ND, NN, NDNN
} <: AbstractStaticH1OrL2Interpolants
    w::RT
    ξ::SVector{ND, RT}
    N::SVector{NN, RT}
    ∇N_ξ::SMatrix{NN, ND, RT, NDNN}
end

function StaticH1OrL2Interpolants(el_type::AbstractElementType, ξ, w)
    ND = dimension(el_type)
    NN = num_cell_dofs(el_type)
    return StaticH1OrL2Interpolants(
        w, SVector{ND, Float64}(ξ),
        SVector{NN, Float64}(shape_function_value(el_type, ξ)),
        SMatrix{NN, ND, Float64, ND * NN}(shape_function_gradient(el_type, ξ))
    )
end

struct StaticH1OrL2InterpolantsWithHessians{
    RT <: Number,
    ND, NN, NDNN, NDNDNN
} <: AbstractStaticH1OrL2Interpolants
    w::RT
    ξ::SVector{ND, RT}
    N::SVector{NN, RT}
    ∇N_ξ::SMatrix{NN, ND, RT, NDNN}
    ∇∇N_ξ::SArray{Tuple{NN, ND, ND}, RT, 3, NDNDNN}
end

function StaticH1OrL2InterpolantsWithHessians(el_type::AbstractElementType, ξ, w)
    ND = dimension(el_type)
    NN = num_cell_dofs(el_type)
    return StaticH1OrL2InterpolantsWithHessians(
        w, SVector{ND, Float64}(ξ),
        SVector{NN, Float64}(shape_function_value(el_type, ξ)),
        SMatrix{NN, ND, Float64, ND * NN}(shape_function_gradient(el_type, ξ)),
        SArray{Tuple{NN, ND, ND}, Float64, 3, ND * ND * NN}(shape_function_hessian(el_type, ξ))
    )
end

shape_function_hessian(interps::AbstractVector{T}, q::Int) where T <: StaticH1OrL2InterpolantsWithHessians = interps[q].∇∇N_ξ
shape_function_hessian(interps::AbstractMatrix{T}, q::Int, f::Int) where T <: StaticH1OrL2InterpolantsWithHessians = interps[q, f].∇∇N_ξ

"""
$(TYPEDEF)
$(TYPEDFIELDS)
Shape functions of a discontinuous space on an element whose geometry is mapped by
the linear element of the same shape, see `linear_element`. `NG` is its number of nodes.
"""
struct StaticL2Interpolants{
    RT <: Number,
    ND, NN, NDNN, NG, NDNG
} <: AbstractStaticH1OrL2Interpolants
    w::RT
    ξ::SVector{ND, RT}
    N::SVector{NN, RT}
    ∇N_ξ::SMatrix{NN, ND, RT, NDNN}
    geometry_N::SVector{NG, RT}
    geometry_∇N_ξ::SMatrix{NG, ND, RT, NDNG}
end

function StaticL2Interpolants(el_type::AbstractElementType, ξ, w)
    ND = dimension(el_type)
    NN = num_cell_dofs(el_type)
    g_type = linear_element(el_type)
    NG = num_cell_dofs(g_type)
    return StaticL2Interpolants(
        w, SVector{ND, Float64}(ξ),
        SVector{NN, Float64}(shape_function_value(el_type, ξ)),
        SMatrix{NN, ND, Float64, ND * NN}(shape_function_gradient(el_type, ξ)),
        SVector{NG, Float64}(shape_function_value(g_type, ξ)),
        SMatrix{NG, ND, Float64, ND * NG}(shape_function_gradient(g_type, ξ))
    )
end

abstract type AbstractStaticHdivInterpolants <: AbstractStaticInterpolants end

"""
$(TYPEDEF)
$(TYPEDFIELDS)
Vector valued shape functions with one row per dof. `NG` is the number of nodes
of the element that maps the geometry, see `geometry_element`.
"""
struct StaticHdivInterpolants{
    RT <: Number,
    ND, NN, NDNN, NG, NDNG
} <: AbstractStaticHdivInterpolants
    w::RT
    ξ::SVector{ND, RT}
    N::SMatrix{NN, ND, RT, NDNN}
    divN_ξ::SVector{NN, RT}
    geometry_N::SVector{NG, RT}
    geometry_∇N_ξ::SMatrix{NG, ND, RT, NDNG}
end

function StaticHdivInterpolants(el_type::AbstractElementType, ξ, w)
    ND = dimension(el_type)
    NN = num_cell_dofs(el_type)
    g_type = geometry_element(el_type)
    NG = num_cell_dofs(g_type)
    return StaticHdivInterpolants(
        w, SVector{ND, Float64}(ξ),
        SMatrix{NN, ND, Float64, ND * NN}(shape_function_value(el_type, ξ)),
        SVector{NN, Float64}(shape_function_divergence(el_type, ξ)),
        SVector{NG, Float64}(shape_function_value(g_type, ξ)),
        SMatrix{NG, ND, Float64, ND * NG}(shape_function_gradient(g_type, ξ))
    )
end

shape_function_divergence(interps::AbstractVector{T}, q::Int) where T <: StaticHdivInterpolants = interps[q].divN_ξ
shape_function_divergence(interps::AbstractMatrix{T}, q::Int, f::Int) where T <: StaticHdivInterpolants = interps[q, f].divN_ξ

"""
$(TYPEDEF)
$(TYPEDFIELDS)
Vector valued shape functions with one row per dof and their scalar curls,
``∂N_2/∂ξ_1 - ∂N_1/∂ξ_2``, so only for 2D elements. `NG` is the number of nodes
of the element that maps the geometry, see `geometry_element`.
"""
struct StaticHcurlInterpolants{
    RT <: Number,
    ND, NN, NDNN, NG, NDNG
} <: AbstractStaticInterpolants
    w::RT
    ξ::SVector{ND, RT}
    N::SMatrix{NN, ND, RT, NDNN}
    curlN_ξ::SVector{NN, RT}
    geometry_N::SVector{NG, RT}
    geometry_∇N_ξ::SMatrix{NG, ND, RT, NDNG}
end

function StaticHcurlInterpolants(el_type::AbstractElementType, ξ, w)
    ND = dimension(el_type)
    NN = num_cell_dofs(el_type)
    g_type = geometry_element(el_type)
    NG = num_cell_dofs(g_type)
    return StaticHcurlInterpolants(
        w, SVector{ND, Float64}(ξ),
        SMatrix{NN, ND, Float64, ND * NN}(shape_function_value(el_type, ξ)),
        SVector{NN, Float64}(shape_function_curl(el_type, ξ)),
        SVector{NG, Float64}(shape_function_value(g_type, ξ)),
        SMatrix{NG, ND, Float64, ND * NG}(shape_function_gradient(g_type, ξ))
    )
end

shape_function_curl(interps::AbstractVector{T}, q::Int) where T <: StaticHcurlInterpolants = interps[q].curlN_ξ
shape_function_curl(interps::AbstractMatrix{T}, q::Int, f::Int) where T <: StaticHcurlInterpolants = interps[q, f].curlN_ξ

function _setup_cell_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    ::Type{<:StaticH1OrL2Interpolants}
)
    ξs, ws = cell_quadrature_points_and_weights(el_type, q_rule)
    NN = num_cell_dofs(el_type)
    ND = dimension(el_type)
    interps = Vector{StaticH1OrL2Interpolants{Float64, ND, NN, ND * NN}}(undef, length(ws))

    for (q, (w, ξ)) in enumerate(zip(ws, eachcol(ξs)))
        if typeof(el_type) <: Edge
            ξ = ξ[1]
        end
        interps[q] = StaticH1OrL2Interpolants(el_type, ξ, w)
    end
    return interps
end

function _setup_cell_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    ::Type{<:StaticH1OrL2InterpolantsWithHessians}
)
    ξs, ws = cell_quadrature_points_and_weights(el_type, q_rule)
    NN = num_cell_dofs(el_type)
    ND = dimension(el_type)
    interps = Vector{StaticH1OrL2InterpolantsWithHessians{Float64, ND, NN, ND * NN, ND * ND * NN}}(undef, length(ws))

    for (q, (w, ξ)) in enumerate(zip(ws, eachcol(ξs)))
        if typeof(el_type) <: Edge
            ξ = ξ[1]
        end
        interps[q] = StaticH1OrL2InterpolantsWithHessians(el_type, ξ, w)
    end
    return interps
end

function _setup_cell_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    type::Type{<:Union{StaticHcurlInterpolants, StaticHdivInterpolants}}
)
    ξs, ws = cell_quadrature_points_and_weights(el_type, q_rule)
    return [type(el_type, ξ, w) for (w, ξ) in zip(ws, eachcol(ξs))]
end

function _setup_cell_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    ::Type{<:StaticL2Interpolants}
)
    ξs, ws = cell_quadrature_points_and_weights(el_type, q_rule)
    return [StaticL2Interpolants(el_type, ξ, w) for (w, ξ) in zip(ws, eachcol(ξs))]
end

function _setup_surface_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    type::Type{<:StaticL2Interpolants}
)
    ξs, ws = surface_quadrature_points_and_weights(el_type, q_rule)
    return [type(el_type, ξs[:, q, f], ws[q, f]) for q in axes(ξs, 2), f in axes(ξs, 3)]
end

function _setup_surface_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    type::Type{<:StaticH1OrL2Interpolants}
)
    ξs, ws = surface_quadrature_points_and_weights(el_type, q_rule)

    NN = num_cell_dofs(el_type)
    ND = dimension(el_type)
    NB = num_boundaries(el_type)
    interps = Matrix{StaticH1OrL2Interpolants{Float64, ND, NN, ND * NN}}(undef, size(ws, 1), NB)

    # special annoying case that may be Lagrange specific
    if dimension(el_type) == 1
        interps[1, 1] = StaticH1OrL2Interpolants(
            1., SVector{ND, Float64}(ξs[1, 1, 1]),
            zero(SVector{NN, Float64}),
            zero(SMatrix{NN, ND, Float64, ND * NN})
        )
        interps[1, 2] = StaticH1OrL2Interpolants(
            1., SVector{ND, Float64}(ξs[1, 1, 2]),
            zero(SVector{NN, Float64}),
            zero(SMatrix{NN, ND, Float64, ND * NN})
        )
    else
        for f in axes(ξs, 3)
            for q in axes(ξs, 2)
                if typeof(el_type) <: Edge
                    ξ = ξs[1, q, f]
                else
                    ξ = ξs[:, q, f]
                end
                interps[q, f] = type(el_type, ξ, ws[q, f])
            end
        end
    end
    return interps
end

function _setup_surface_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    type::Type{<:StaticH1OrL2InterpolantsWithHessians}
)
    ξs, ws = surface_quadrature_points_and_weights(el_type, q_rule)

    NN = num_cell_dofs(el_type)
    ND = dimension(el_type)
    NB = num_boundaries(el_type)
    interps = Matrix{StaticH1OrL2InterpolantsWithHessians{Float64, ND, NN, ND * NN, ND * ND * NN}}(undef, size(ws, 1), NB)

    # special annoying case that may be Lagrange specific
    if dimension(el_type) == 1
        interps[1, 1] = StaticH1OrL2InterpolantsWithHessians(
            1., SVector{ND, Float64}(ξs[1, 1, 1]),
            zero(SVector{NN, Float64}),
            zero(SMatrix{NN, ND, Float64, ND * NN}),
            zero(SArray{Tuple{NN, ND, ND}, Float64, 3, ND * ND * NN})
        )
        interps[1, 2] = StaticH1OrL2InterpolantsWithHessians(
            1., SVector{ND, Float64}(ξs[1, 1, 2]),
            zero(SVector{NN, Float64}),
            zero(SMatrix{NN, ND, Float64, ND * NN}),
            zero(SArray{Tuple{NN, ND, ND}, Float64, 3, ND * ND * NN})
        )
    else
        for f in axes(ξs, 3)
            for q in axes(ξs, 2)
                if typeof(el_type) <: Edge
                    ξ = ξs[1, q, f]
                else
                    ξ = ξs[:, q, f]
                end
                interps[q, f] = type(el_type, ξ, ws[q, f])
            end
        end
    end
    return interps
end

function _setup_surface_interpolants(
    el_type::AbstractElementType,
    q_rule::AbstractQuadratureType,
    type::Type{<:Union{StaticHcurlInterpolants, StaticHdivInterpolants}}
)
    ξs, ws = surface_quadrature_points_and_weights(el_type, q_rule)
    return [type(el_type, ξs[:, q, f], ws[q, f]) for q in axes(ξs, 2), f in axes(ξs, 3)]
end

_default_interpolants_type(::AbstractElementType{D, Lagrange, PD}) where {D, PD} = StaticH1OrL2Interpolants
_default_interpolants_type(::AbstractElementType{D, EnrichedLagrange, PD}) where {D, PD} = StaticH1OrL2Interpolants
_default_interpolants_type(::AbstractElementType{D, NedelecFirstKind, PD}) where {D, PD} = StaticHcurlInterpolants
_default_interpolants_type(::AbstractElementType{D, RaviartThomas, PD}) where {D, PD} = StaticHdivInterpolants
_default_interpolants_type(::AbstractElementType{D, Serendipity, PD}) where {D, PD} = StaticH1OrL2Interpolants

struct ReferenceFE{E, Q, BDofs, BNorms, CellInterps, SurfInterps, NEPE}
    element::E
    boundary_dofs::BDofs
    boundary_normals::BNorms
    cell_interps::CellInterps
    surf_interps::SurfInterps

    function ReferenceFE(el::E, ::Q) where {E, Q}
        interps_type = _default_interpolants_type(el)
        return ReferenceFE{E, Q, interps_type}()
    end

    function ReferenceFE(::E, ::Q, ::Type{IT}) where {E, Q, IT}
        return ReferenceFE{E, Q, IT}()
    end

    function ReferenceFE{E, Q, IT}() where {E, Q, IT}
        el_type = E()
        q_rule = Q()
        bdofs = boundary_dofs(el_type)
        bdofs = map(
            (i, x) -> SVector{num_dofs_on_boundary(el_type, i), Int}(x),
            1:num_boundaries(el_type),
            eachcol(bdofs)
        )
        bnorms = boundary_normals(el_type)
        cell_interps = _setup_cell_interpolants(el_type, q_rule, IT)
        surf_interps = _setup_surface_interpolants(el_type, q_rule, IT)
        return ReferenceFE{E, Q}(el_type, bdofs, bnorms, cell_interps, surf_interps)
    end

    # constructor used by adapt method below
    function ReferenceFE{E, Q}(element, bdofs, bnorms, cell_interps, surf_interps) where {E, Q}
        new{
            E, Q,
            typeof(bdofs), typeof(bnorms),
            typeof(cell_interps), typeof(surf_interps),
            num_cell_dofs(element)
        }(element, bdofs, bnorms, cell_interps, surf_interps)
    end
end

function Base.show(io::IO, re::ReferenceFE)
    println(io, "ReferenceFE")
    println(io, "  Element type      = $(element(re))")
    println(io, "  Polynomial type   = $(polynomial_type(element(re)))")
    println(io, "  Polynomial degree = $(polynomial_degree(element(re)))")
end

# topology interface
boundary_element(re::ReferenceFE, i::Int) = boundary_element(element(re), i)
boundary_normal(re::ReferenceFE, f::Int) = view(re.boundary_normals, :, f)
dimension(re::ReferenceFE) = dimension(element(re))
element(re::ReferenceFE) = re.element
num_boundaries(re::ReferenceFE) = num_boundaries(element(re))
num_edges(re::ReferenceFE) = num_edges(element(re))
num_faces(re::ReferenceFE) = num_faces(element(re))
polynomial_degree(re::ReferenceFE) = polynomial_degree(element(re))
vertex_coordinates(re::ReferenceFE) = vertex_coordinates(element(re))

# dof interface
geometry_element(re::ReferenceFE) = _geometry_element(element(re), eltype(re.cell_interps))
_geometry_element(e::AbstractElementType, ::Type) = geometry_element(e)
_geometry_element(e::AbstractElementType, ::Type{<:StaticL2Interpolants}) = linear_element(e)
boundary_dofs(re::ReferenceFE) = re.boundary_dofs
boundary_dofs(re::ReferenceFE, f::Int) = re.boundary_dofs[f]
dof_coordinates(re::ReferenceFE) = dof_coordinates(element(re))
interior_dofs(re::ReferenceFE) = interior_dofs(element(re))
# num_cell_dofs(re::ReferenceFE) = num_cell_dofs(re.element)
@inline num_cell_dofs(::ReferenceFE{A, B, C, D, E, F, NEPE}) where {A, B, C, D, E, F, NEPE} = NEPE

# quadrature interface
cell_quadrature_point(re::ReferenceFE, q::Int) = quadrature_point(re.cell_interps, q)
cell_quadrature_weight(re::ReferenceFE, q::Int) = quadrature_weight(re.cell_interps, q)
num_cell_quadrature_points(re::ReferenceFE) = num_cell_quadrature_points(element(re), quadrature_rule(re))
num_surface_quadrature_points(re::ReferenceFE) = num_quadrature_points(re.surf_interps)
quadrature_rule(::ReferenceFE{E, Q, BD, BN, CI, SI, NEPE}) where {E, Q, BD, BN, CI, SI, NEPE} = Q
surface_quadrature_point(re::ReferenceFE, q::Int, f::Int) = quadrature_point(re.surf_interps, q, f)
surface_quadrature_weight(re::ReferenceFE, q::Int, f::Int) = quadrature_weight(re.surf_interps, q, f)

# interpolation interface
cell_shape_function_curl(re::ReferenceFE, q::Int) = shape_function_curl(re.cell_interps, q)
surface_shape_function_curl(re::ReferenceFE, q::Int, f::Int) = shape_function_curl(re.surf_interps, q, f)
cell_shape_function_divergence(re::ReferenceFE, q::Int) = shape_function_divergence(re.cell_interps, q)
surface_shape_function_divergence(re::ReferenceFE, q::Int, f::Int) = shape_function_divergence(re.surf_interps, q, f)
cell_shape_function_gradient(re::ReferenceFE, q::Int) = shape_function_gradient(re.cell_interps, q)
surface_shape_function_gradient(re::ReferenceFE, q::Int, f::Int) = shape_function_gradient(re.surf_interps, q, f)
cell_shape_function_hessian(re::ReferenceFE, q::Int) = shape_function_hessian(re.cell_interps, q)
surface_shape_function_hessian(re::ReferenceFE, q::Int, f::Int) = shape_function_hessian(re.surf_interps, q, f)
cell_shape_function_value(re::ReferenceFE, q::Int) = shape_function_value(re.cell_interps, q)
surface_shape_function_value(re::ReferenceFE, q::Int, f::Int) = shape_function_value(re.surf_interps, q, f)

struct MappedH1OrL2Interpolants{A, B, C, D}
    X_q::A
    N::B
    ∇N_X::C
    JxW::D
end

function MappedH1OrL2Interpolants(e::ReferenceFE, X, q)
    # unpacks
    w = cell_quadrature_weight(e, q)
    N = cell_shape_function_value(e, q)
    ∇N_ξ = cell_shape_function_gradient(e, q)
  
    # for N x D x D behavior
    # interpolate coordinates
    X_q = X * N

    # map shape function gradients
    J = (X * ∇N_ξ)'
    J_inv = inv(J)
    ∇N_X = (J_inv * ∇N_ξ')'

    # JxW
    JxW = det(J) * w
  
    return MappedH1OrL2Interpolants(X_q, N, ∇N_X, JxW)
end

function MappedH1OrL2Interpolants(interps::StaticH1OrL2Interpolants, X)
    w, N, ∇N_ξ = interps.w, interps.N, interps.∇N_ξ
  
    # interpolate coordinates
    X_q = X * N
    
    # N x D x D behavior
    # map shape function gradients
    J = (X * ∇N_ξ)'
    J_inv = inv(J)
    ∇N_X = (J_inv * ∇N_ξ')'

    # JxW
    JxW = det(J) * w
  
    return MappedH1OrL2Interpolants(X_q, N, ∇N_X, JxW)
end

"""
$(TYPEDSIGNATURES)
The geometry is mapped with the linear element, so `X` has the coordinates of the
vertices as columns.
"""
function MappedH1OrL2Interpolants(interps::StaticL2Interpolants, X)
    J = (X * interps.geometry_∇N_ξ)'
    ∇N_X = (inv(J) * interps.∇N_ξ')'
    return MappedH1OrL2Interpolants(X * interps.geometry_N, interps.N, ∇N_X, det(J) * interps.w)
end

function MappedH1OrL2Interpolants(
    e::ReferenceFE{E, Q, BD, BN, <:AbstractVector{<:StaticL2Interpolants}}, X, q
) where {E, Q, BD, BN}
    return MappedH1OrL2Interpolants(e.cell_interps[q], X)
end

dimension(interps::MappedH1OrL2Interpolants) = size(interps.∇N_X, 1)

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
function MappedH1OrL2SurfaceInterpolants(e::ReferenceFE, X, q::Integer, f::Integer)
    w = surface_quadrature_weight(e, q, f)
    N = surface_shape_function_value(e, q, f)
    NNPS = num_cell_dofs(boundary_element(e, f))
    edge_nodes = SVector{NNPS, Int}(boundary_dofs(e, f))
    N_reduced = SVector{NNPS, eltype(N)}(@views N[edge_nodes])

    # Physical coordinates of the face nodes (columns of X indexed by local face-node ids)
    X_face = X[:, edge_nodes]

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
function MappedHdivInterpolants(interps::StaticHdivInterpolants, X)
    F = X * interps.geometry_∇N_ξ
    detF = det(F)
    return MappedHdivInterpolants(
        X * interps.geometry_N,
        interps.N * F' / detF,
        interps.divN_ξ / detF,
        detF * interps.w
    )
end

function MappedHdivInterpolants(interps::StaticHdivInterpolants, X, orientations)
    mapped = MappedHdivInterpolants(interps, X)
    return MappedHdivInterpolants(
        mapped.X_q, orientations .* mapped.N, orientations .* mapped.divN_X, mapped.JxW
    )
end

function MappedHdivInterpolants(e::ReferenceFE, X, q)
    return MappedHdivInterpolants(e.cell_interps[q], X)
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
function MappedHdivSurfaceInterpolants(
    e::ReferenceFE, X::SMatrix{2, NG, T, NX}, q::Integer, f::Integer
) where {NG, T <: Number, NX}
    interps = e.surf_interps[q, f]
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
    e::ReferenceFE, X::SMatrix{3, NG, T, NX}, q::Integer, f::Integer
) where {NG, T <: Number, NX}
    interps = e.surf_interps[q, f]
    mapped = MappedHdivInterpolants(interps, X)
    F = X * interps.geometry_∇N_ξ
    n_ξ = SVector{3, Float64}(e.boundary_normals[1, f], e.boundary_normals[2, f], e.boundary_normals[3, f])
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
function _side_tangent(e::ReferenceFE, X::SMatrix{2, NG, T, NX}, f::Integer) where {NG, T <: Number, NX}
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
function MappedHcurlInterpolants(interps::StaticHcurlInterpolants, X)
    F = X * interps.geometry_∇N_ξ
    detF = det(F)
    return MappedHcurlInterpolants(
        X * interps.geometry_N,
        interps.N * inv(F),
        interps.curlN_ξ / detF,
        detF * interps.w
    )
end

function MappedHcurlInterpolants(interps::StaticHcurlInterpolants, X, orientations)
    mapped = MappedHcurlInterpolants(interps, X)
    return MappedHcurlInterpolants(
        mapped.X_q, orientations .* mapped.N, orientations .* mapped.curlN_X, mapped.JxW
    )
end

function MappedHcurlInterpolants(e::ReferenceFE, X, q)
    return MappedHcurlInterpolants(e.cell_interps[q], X)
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
function MappedHcurlSurfaceInterpolants(
    e::ReferenceFE, X::SMatrix{2, NG, T, NX}, q::Integer, f::Integer
) where {NG, T <: Number, NX}
    interps = e.surf_interps[q, f]
    mapped = MappedHcurlInterpolants(interps, X)
    t, det_J = _side_tangent(e, X, f)
    N_reduced = (mapped.N * t)[boundary_dofs(e, f)]
    return MappedHcurlSurfaceInterpolants(
        mapped.X_q, mapped.N, N_reduced, det_J * interps.w, t
    )
end
