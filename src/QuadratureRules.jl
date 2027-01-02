"""
$(TYPEDEF)
Quadrature rule with the degree `CD` for the cell and `SD` for its sides.
"""
abstract type AbstractQuadratureType{CD, SD} end
"""
    cell_quadrature_points_and_weights(e, q_rule)

Points of the cell, one column per point, and their weights.
"""
function cell_quadrature_points_and_weights end
"""
    surface_quadrature_points_and_weights(e, q_rule)

Points of the sides, an array with the coordinate, the point and the side as its dimensions, and
their weights.
"""
function surface_quadrature_points_and_weights end
"""
$(TYPEDSIGNATURES)
"""
cell_quadrature_degree(::AbstractQuadratureType{CD, SD}) where {CD, SD} = CD
"""
$(TYPEDSIGNATURES)
"""
surface_quadrature_degree(::AbstractQuadratureType{CD, SD}) where {CD, SD} = SD

"""
$(TYPEDEF)
Gauss quadrature, `GaussLegendre(degree)` or `GaussLegendre(cell_degree, surface_degree)`. For `Edge`,
`Quad` and `Hex` the degree is the number of points per direction, which integrate polynomials up
to degree `2 * degree - 1`. For `Tri` and `Tet` it is the degree of the polynomials that are
integrated exactly. `surface_degree` is currently ignored, the sides use `cell_degree`.
"""
struct GaussLegendre{CD, SD} <: AbstractQuadratureType{CD, SD}
  function GaussLegendre(degree::Int)
    return GaussLegendre{degree, degree}()
  end

  function GaussLegendre(cell_degree::Int, surf_degree::Int)
    return GaussLegendre{cell_degree, surf_degree}()
  end

  function GaussLegendre{CD, SD}() where {CD, SD}
    @assert isa(CD, Integer)
    @assert isa(SD, Integer)
    @assert CD > 0 "Cell quadrature degree must be greater than zero"
    @assert SD > 0 "Surface quadrature degree must be greater than zero"
    new{CD, SD}()
  end
end

########################################################################
# Edge implementation
########################################################################
function cell_quadrature_points_and_weights(e::AbstractEdge, q_rule::GaussLegendre)
    ξs, ws = gausslegendre(cell_quadrature_degree(q_rule))

    # if e.shifted
    if _is_shifted(e)
        ξs .= (ξs .+ 1.) ./ 2.
        ws .= ws ./ 2.
    end

    return reshape(ξs, 1, length(ξs)), ws
end

num_cell_quadrature_points(::AbstractEdge, ::Type{GaussLegendre{CD, SD}}) where {CD, SD} = CD

function surface_quadrature_points_and_weights(e::AbstractEdge, ::GaussLegendre)
    if _is_shifted(e)
        x_min = 0.
    else
        x_min = -1.
    end

    ξs = zeros(1, 1, 2)
    ξs[1, 1, 1] = x_min
    ξs[1, 1, 2] = 1.
    ws = ones(1, 2)
    return ξs, ws
end

########################################################################
# Hex implementation
########################################################################
function cell_quadrature_points_and_weights(e::AbstractHex, q_rule::GaussLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(boundary_element(e, 0), 0), q_rule)
    n = length(ws)
    ξ_return = Matrix{eltype(ξs)}(undef, 3, n * n * n)
    w_return = Vector{eltype(ξs)}(undef, n * n * n)
    for (q, ξ) in enumerate(Base.Iterators.product(ξs, ξs, ξs))
        ξ_return[1, q] = ξ[1]
        ξ_return[2, q] = ξ[2]
        ξ_return[3, q] = ξ[3]
    end
    for (q, w) in enumerate(Base.Iterators.product(ws, ws, ws))
        w_return[q] = w[1] * w[2] * w[3]
    end
    return ξ_return, w_return
end

num_cell_quadrature_points(::AbstractHex, ::Type{GaussLegendre{CD, SD}}) where {CD, SD} = CD * CD * CD

function surface_quadrature_points_and_weights(e::AbstractHex, q_rule::GaussLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)

    ξ_return = zeros(3, length(ws), 6)
    w_return = zeros(length(ws), 6)

    # Faces in the order of face_vertices (the Exodus side order):
    # 1: η = -1, 2: ξ = +1, 3: η = +1, 4: ξ = -1, 5: ζ = -1, 6: ζ = +1.
    ξ_return[1, :, 1]   .= ξs[1, :]
    ξ_return[2, :, 1]   .= -1.
    ξ_return[3, :, 1]   .= ξs[2, :]
    ξ_return[1, :, 2]   .= 1.
    ξ_return[2:3, :, 2] .= ξs
    ξ_return[1, :, 3]   .= ξs[1, :]
    ξ_return[2, :, 3]   .= 1.
    ξ_return[3, :, 3]   .= ξs[2, :]
    ξ_return[1, :, 4]   .= -1.
    ξ_return[2:3, :, 4] .= ξs
    ξ_return[1:2, :, 5] .= ξs
    ξ_return[3, :, 5]   .= -1.
    ξ_return[1:2, :, 6] .= ξs
    ξ_return[3, :, 6]   .= 1.

    for n in 1:6
        w_return[:, n] .= ws
    end
    return ξ_return, w_return
end

########################################################################
# Quad implementation
########################################################################
function cell_quadrature_points_and_weights(e::AbstractQuad, q_rule::GaussLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)
    ξ_return = Matrix{eltype(ξs)}(undef, 2, length(ws) * length(ws))
    w_return = Vector{eltype(ξs)}(undef, length(ws) * length(ws))
    for (q, ξ) in enumerate(Base.Iterators.product(ξs, ξs))
        ξ_return[1, q] = ξ[1]
        ξ_return[2, q] = ξ[2]
    end
    for (q, w) in enumerate(Base.Iterators.product(ws, ws))
        w_return[q] = w[1] * w[2]
    end
    return ξ_return, w_return
end

num_cell_quadrature_points(::AbstractQuad, ::Type{GaussLegendre{CD, SD}}) where {CD, SD} = CD * CD

function surface_quadrature_points_and_weights(e::AbstractQuad, q_rule::GaussLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)

    ξ_return = zeros(2, length(ws), 4)
    w_return = zeros(length(ws), 4)

    ξ_return[1, :, 1] .= ξs[1, :]
    ξ_return[2, :, 1] .= -1.
    ξ_return[1, :, 2] .= 1.
    ξ_return[2, :, 2] .= ξs[1, :]
    ξ_return[1, :, 3] .= ξs[1, :]
    ξ_return[2, :, 3] .= 1.
    ξ_return[1, :, 4] .= -1.
    ξ_return[2, :, 4] .= ξs[1, :]

    for n in 1:4
        w_return[:, n] .= ws
    end
    return ξ_return, w_return
end

########################################################################
# Tet implementation
########################################################################
function cell_quadrature_points_and_weights(::AbstractTet, q_rule::GaussLegendre)
    deg = cell_quadrature_degree(q_rule)
    if deg == 1
        # 1-point centroid rule (degree 1)
        ξs = Matrix{Float64}(undef, 3, 1)
        ξs[:, 1] = [1. / 4., 1. / 4., 1. / 4.]
        ws = [1. / 6.]
    elseif deg == 2
        # 4-point symmetric rule (degree 2)
        s = sqrt(5.0)
        a = (5. + 3. * s) / 20.
        b = (5. - s) / 20.
        ξs = Matrix{Float64}(undef, 3, 4)
        ξs[:, 1] = [b, b, b]
        ξs[:, 2] = [a, b, b]
        ξs[:, 3] = [b, a, b]
        ξs[:, 4] = [b, b, a]
        ws = [1. / 24., 1. / 24., 1. / 24., 1. / 24.]
    elseif deg == 3
        # 5-point rule (degree 3)
        ξs = Matrix{Float64}(undef, 3, 5)
        ξs[:, 1] = [1. / 4., 1. / 4., 1. / 4.]
        ξs[:, 2] = [1. / 6., 1. / 6., 1. / 6.]
        ξs[:, 3] = [1. / 6., 1. / 6., 1. / 2.]
        ξs[:, 4] = [1. / 6., 1. / 2., 1. / 6.]
        ξs[:, 5] = [1. / 2., 1. / 6., 1. / 6.]
        ws = [-2. / 15., 3. / 40., 3. / 40., 3. / 40., 3. / 40.]
    elseif deg == 4 || deg == 5
        # 14-point symmetric rule of degree 5 with positive weights
        # (Keast, Comput. Methods Appl. Mech. Engrg. 55 (1986) 339-348),
        # exact for every monomial through degree 5 and not at degree 6.
        # Two orbits of four points (one coordinate distinct) and one orbit
        # of six (two pairs of equal barycentric coordinates).
        a1, w1 = 0.0927352503108912, 0.01224884051939366
        a2, w2 = 0.3108859192633006, 0.01878132095300264
        b,  w3 = 0.4544962958743503, 0.007091003462846911
        ξs = Matrix{Float64}(undef, 3, 14)
        ws = Vector{Float64}(undef, 14)
        q = 0
        for (a, w) in ((a1, w1), (a2, w2))
            c = 1. - 3. * a
            for λ in ((c, a, a, a), (a, c, a, a), (a, a, c, a), (a, a, a, c))
                q += 1
                ξs[:, q] = [λ[2], λ[3], λ[4]]
                ws[q] = w
            end
        end
        c = 0.5 - b
        for λ in ((b, b, c, c), (b, c, b, c), (b, c, c, b), (c, b, b, c), (c, b, c, b), (c, c, b, b))
            q += 1
            ξs[:, q] = [λ[2], λ[3], λ[4]]
            ws[q] = w3
        end
    else
        ξs, ws = _tet_conical_rule(deg)
    end
    return ξs, ws
end

# Collapsed (conical) Gauss-Jacobi product rule of total degree `deg` on the
# reference tetrahedron, for the degrees above those of the symmetric rules.
# The map ξ = (u, v (1 - u), w (1 - u)(1 - v)) carries the unit cube onto the
# tetrahedron with Jacobian (1 - u)² (1 - v), which the Gauss-Jacobi rules
# with weights (1 - u)² and (1 - v) absorb.  With n = ⌈(deg + 1)/2⌉ points
# per direction the rule is exact for every polynomial of total degree
# 2n - 1 ≥ deg, has n³ points and positive weights, and has no point on the
# boundary of the element.
function _tet_conical_rule(deg::Int)
    n = cld(deg + 1, 2)
    # Gauss-Jacobi on [0, 1] with weight (1 - t)^a, from the rule on [-1, 1]
    # with weight (1 - x)^a: t = (1 + x)/2 and dx (1 - x)^a = 2^(a+1) dt (1 - t)^a.
    function gauss_jacobi01(a)
        x, w = gaussjacobi(n, Float64(a), 0.0)
        return (1. .+ x) ./ 2., w ./ 2. ^ (a + 1)
    end
    tu, wu = gauss_jacobi01(2)
    tv, wv = gauss_jacobi01(1)
    tw, ww = gauss_jacobi01(0)
    ξs = Matrix{Float64}(undef, 3, n^3)
    ws = Vector{Float64}(undef, n^3)
    q = 0
    for i in 1:n, j in 1:n, k in 1:n
        q += 1
        u, v, w = tu[i], tv[j], tw[k]
        ξs[:, q] = [u, v * (1. - u), w * (1. - u) * (1. - v)]
        ws[q] = wu[i] * wv[j] * ww[k]
    end
    return ξs, ws
end

num_cell_quadrature_points(::AbstractTet, ::Type{GaussLegendre{CD, SD}}) where {CD, SD} = cld(CD + 1, 2)^3
num_cell_quadrature_points(::AbstractTet, ::Type{GaussLegendre{1, SD}}) where SD = 1
num_cell_quadrature_points(::AbstractTet, ::Type{GaussLegendre{2, SD}}) where SD = 4
num_cell_quadrature_points(::AbstractTet, ::Type{GaussLegendre{3, SD}}) where SD = 5
num_cell_quadrature_points(::AbstractTet, ::Type{GaussLegendre{4, SD}}) where SD = 14
num_cell_quadrature_points(::AbstractTet, ::Type{GaussLegendre{5, SD}}) where SD = 14

function surface_quadrature_points_and_weights(e::AbstractTet, q_rule::GaussLegendre)
    return surface_quadrature_points_and_weights(e, GaussLobattoLegendre(cell_quadrature_degree(q_rule), surface_quadrature_degree(q_rule)))
end

########################################################################
# Tri implementation
########################################################################
function cell_quadrature_points_and_weights(::AbstractTri, q_rule::GaussLegendre)
    deg = cell_quadrature_degree(q_rule)
    if deg == 1
        # 1-point centroid rule (degree 1)
        ξs = Matrix{Float64}(undef, 2, 1)
        ξs[:, 1] = [1. / 3., 1. / 3.]
        ws = [0.5]
    elseif deg == 2
        # 3-point rule (degree 2)
        ξs = Matrix{Float64}(undef, 2, 3)
        ξs[:, 1] = [1. / 6., 1. / 6.]
        ξs[:, 2] = [4. / 6., 1. / 6.]
        ξs[:, 3] = [1. / 6., 4. / 6.]
        ws = [1. / 6., 1. / 6., 1. / 6.]
    elseif deg == 3
        # 4-point rule (degree 3): centroid + 3 edge midpoints
        ξs = Matrix{Float64}(undef, 2, 4)
        ξs[:, 1] = [1. / 3., 1. / 3.]
        ξs[:, 2] = [1. / 5., 3. / 5.]
        ξs[:, 3] = [3. / 5., 1. / 5.]
        ξs[:, 4] = [1. / 5., 1. / 5.]
        ws = [-27. / 96., 25. / 96., 25. / 96., 25. / 96.]
    else
        @assert false "GaussLegendre degree 1 through 3 supported for Tri."
    end
    return ξs, ws
end

num_cell_quadrature_points(::AbstractTri, ::Type{GaussLegendre{1, SD}}) where SD = 1
num_cell_quadrature_points(::AbstractTri, ::Type{GaussLegendre{2, SD}}) where SD = 3
num_cell_quadrature_points(::AbstractTri, ::Type{GaussLegendre{3, SD}}) where SD = 4

function surface_quadrature_points_and_weights(e::AbstractTri, q_rule::GaussLegendre)
    return surface_quadrature_points_and_weights(e, GaussLobattoLegendre(cell_quadrature_degree(q_rule), surface_quadrature_degree(q_rule)))
end

"""
$(TYPEDEF)
Alternative to [`GaussLegendre`](@ref) with the same arguments. It has other rules for `Tri` and `Tet`,
but currently the same Gauss-Legendre points for `Edge`, `Quad` and `Hex`.
"""
struct GaussLobattoLegendre{CD, SD} <: AbstractQuadratureType{CD, SD}
  function GaussLobattoLegendre(degree::Int)
    return GaussLobattoLegendre{degree, degree}()
  end
  
  function GaussLobattoLegendre(cell_degree::Int, surf_degree::Int)
    return GaussLobattoLegendre{cell_degree, surf_degree}()
  end

  function GaussLobattoLegendre{CD, SD}() where {CD, SD}
    @assert isa(CD, Integer)
    @assert isa(SD, Integer)
    @assert CD > 0 "Cell quadrature degree must be greater than zero"
    @assert SD > 0 "Surface quadrature degree must be greater than zero"
    new{CD, SD}()
  end
end

########################################################################
# Edge implementation
########################################################################
function cell_quadrature_points_and_weights(e::AbstractEdge, q_rule::GaussLobattoLegendre)
    ξs, ws = gausslegendre(cell_quadrature_degree(q_rule))

    if _is_shifted(e)
        ξs .= (ξs .+ 1.) ./ 2.
        ws .= ws ./ 2.
    end

    return reshape(ξs, 1, length(ξs)), ws
end

num_cell_quadrature_points(::AbstractEdge, ::Type{GaussLobattoLegendre{CD, SD}}) where {CD, SD} = CD

function surface_quadrature_points_and_weights(e::AbstractEdge, ::GaussLobattoLegendre)
    if _is_shifted(e)
        x_min = 0.
    else
        x_min = -1.
    end

    ξs = zeros(1, 1, 2)
    ξs[1, 1, 1] = x_min
    ξs[1, 1, 2] = 1.
    ws = ones(1, 2)
    return ξs, ws
end

########################################################################
# Hex implementation
########################################################################
function cell_quadrature_points_and_weights(e::AbstractHex, q_rule::GaussLobattoLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(boundary_element(e, 0), 0), q_rule)
    n = length(ws)
    ξ_return = Matrix{eltype(ξs)}(undef, 3, n * n * n)
    w_return = Vector{eltype(ξs)}(undef, n * n * n)
    for (q, ξ) in enumerate(Base.Iterators.product(ξs, ξs, ξs))
        ξ_return[1, q] = ξ[1]
        ξ_return[2, q] = ξ[2]
        ξ_return[3, q] = ξ[3]
    end
    for (q, w) in enumerate(Base.Iterators.product(ws, ws, ws))
        w_return[q] = w[1] * w[2] * w[3]
    end
    return ξ_return, w_return
end

num_cell_quadrature_points(::AbstractHex, ::Type{GaussLobattoLegendre{CD, SD}}) where {CD, SD} = CD * CD * CD

function surface_quadrature_points_and_weights(e::AbstractHex, q_rule::GaussLobattoLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)
  
    ξ_return = zeros(3, length(ws), 6)
    w_return = zeros(length(ws), 6)

    # Faces in the order of face_vertices (the Exodus side order):
    # 1: η = -1, 2: ξ = +1, 3: η = +1, 4: ξ = -1, 5: ζ = -1, 6: ζ = +1.
    ξ_return[1, :, 1]   .= ξs[1, :]
    ξ_return[2, :, 1]   .= -1.
    ξ_return[3, :, 1]   .= ξs[2, :]
    ξ_return[1, :, 2]   .= 1.
    ξ_return[2:3, :, 2] .= ξs
    ξ_return[1, :, 3]   .= ξs[1, :]
    ξ_return[2, :, 3]   .= 1.
    ξ_return[3, :, 3]   .= ξs[2, :]
    ξ_return[1, :, 4]   .= -1.
    ξ_return[2:3, :, 4] .= ξs
    ξ_return[1:2, :, 5] .= ξs
    ξ_return[3, :, 5]   .= -1.
    ξ_return[1:2, :, 6] .= ξs
    ξ_return[3, :, 6]   .= 1.
    #
    #
    # ξ_return[1, :, 2] .= 1.
    # ξ_return[2, :, 2] .= ξs[1, :]
    # ξ_return[1, :, 3] .= ξs[1, :]
    # ξ_return[2, :, 3] .= 1.
    # ξ_return[1, :, 4] .= -1.
    # ξ_return[2, :, 4] .= ξs[1, :]

    for n in 1:6
        w_return[:, n] .= ws
    end
    return ξ_return, w_return
end

########################################################################
# Quad implementation
########################################################################
function cell_quadrature_points_and_weights(e::AbstractQuad, q_rule::GaussLobattoLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)
    ξ_return = Matrix{eltype(ξs)}(undef, 2, length(ws) * length(ws))
    w_return = Vector{eltype(ξs)}(undef, length(ws) * length(ws))
    for (q, ξ) in enumerate(Base.Iterators.product(ξs, ξs))
        ξ_return[1, q] = ξ[1]
        ξ_return[2, q] = ξ[2]
    end
    for (q, w) in enumerate(Base.Iterators.product(ws, ws))
        w_return[q] = w[1] * w[2]
    end
    return ξ_return, w_return
end

num_cell_quadrature_points(::AbstractQuad, ::Type{GaussLobattoLegendre{CD, SD}}) where {CD, SD} = CD * CD

function surface_quadrature_points_and_weights(e::AbstractQuad, q_rule::GaussLobattoLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)
  
    ξ_return = zeros(2, length(ws), 4)
    w_return = zeros(length(ws), 4)

    ξ_return[1, :, 1] .= ξs[1, :]
    ξ_return[2, :, 1] .= -1.
    ξ_return[1, :, 2] .= 1.
    ξ_return[2, :, 2] .= ξs[1, :]
    ξ_return[1, :, 3] .= ξs[1, :]
    ξ_return[2, :, 3] .= 1.
    ξ_return[1, :, 4] .= -1.
    ξ_return[2, :, 4] .= ξs[1, :]

    for n in 1:4
        w_return[:, n] .= ws
    end
    return ξ_return, w_return
end

########################################################################
# Tet implementation
########################################################################
function cell_quadrature_points_and_weights(::AbstractTet, q_rule::GaussLobattoLegendre)
    if cell_quadrature_degree(q_rule) == 1
        ξs = Matrix{Float64}(undef, 3, 1)
        ξs[:, 1] = [1. / 4., 1. / 4., 1. / 4.]
        ws = [1. / 6.]
    elseif cell_quadrature_degree(q_rule) == 2
        ξs = Matrix{Float64}(undef, 3, 5)
        ξs[:, 1] = [1. / 4., 1. / 4., 1. / 4.]
        ξs[:, 2] = [1. / 6., 1. / 6., 1. / 6.]
        ξs[:, 3] = [1. / 6., 1. / 6., 1. / 2.]
        ξs[:, 4] = [1. / 6., 1. / 2., 1. / 6.]
        ξs[:, 5] = [1. / 2., 1. / 6., 1. / 6.]

        #
        ws = [
            -2. / 15.
            3. / 40.
            3. / 40.
            3. / 40.
            3. / 40.
        ]
    else
        @assert false "Quadrature 1 through 2 currently supported."
    end
    return ξs, ws
end

num_cell_quadrature_points(::AbstractTet, ::Type{GaussLobattoLegendre{1, SD}}) where SD = 1
num_cell_quadrature_points(::AbstractTet, ::Type{GaussLobattoLegendre{2, SD}}) where SD = 5

function surface_quadrature_points_and_weights(e::AbstractTet, q_rule::GaussLobattoLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)

    ξ_return = zeros(3, length(ws), 4)
    w_return = zeros(length(ws), 4)

    ξ_return[1, :, 1] .= ξs[1, :]
    ξ_return[2, :, 1] .= 0.
    ξ_return[3, :, 1] .= ξs[2, :]
    #
    ξ_return[1, :, 2] .= ξs[1, :]
    ξ_return[2, :, 2] .= ξs[2, :]
    ξ_return[3, :, 2] .= 1. .- ξs[1, :] .- ξs[2, :]
    #
    ξ_return[1, :, 3] .= 0.
    ξ_return[2, :, 3] .= ξs[1, :]
    ξ_return[3, :, 3] .= ξs[2, :]
    #
    ξ_return[1, :, 4] .= ξs[1, :]
    ξ_return[2, :, 4] .= ξs[2, :]
    ξ_return[3, :, 4] .= 0.

    for n in 1:4
        w_return[:, n] .= ws
    end

    return ξ_return, w_return
end

########################################################################
# Tri implementation
########################################################################
function cell_quadrature_points_and_weights(::AbstractTri, q_rule::GaussLobattoLegendre)
    if cell_quadrature_degree(q_rule) == 1
      ξs = Matrix{Float64}(undef, 2, 1)
      ξs[:, 1] = [1. / 3., 1. / 3.]
      ws = [0.5]
    elseif cell_quadrature_degree(q_rule) == 2
      ξs = Matrix{Float64}(undef, 2, 3)
      ξs[:, 1] = [2. / 3., 1. / 6.]
      ξs[:, 2] = [1. / 6., 2. / 3.]
      ξs[:, 3] = [1. / 6., 1. / 6.]
      ws = [1. / 6., 1. / 6., 1. / 6.]
    elseif cell_quadrature_degree(q_rule) <= 4
      ξs = Matrix{Float64}(undef, 2, 6)
      ξs[:, 1] = [1.081030181680700E-01, 4.459484909159650E-01]
      ξs[:, 2] = [4.459484909159650E-01, 1.081030181680700E-01]
      ξs[:, 3] = [4.459484909159650E-01, 4.459484909159650E-01]
      ξs[:, 4] = [8.168475729804590E-01, 9.157621350977100E-02]
      ξs[:, 5] = [9.157621350977100E-02, 8.168475729804590E-01]
      ξs[:, 6] = [9.157621350977100E-02, 9.157621350977100E-02]
  
      ws = [
        1.116907948390055E-01,
        1.116907948390055E-01,
        1.116907948390055E-01,
        5.497587182766100E-02,
        5.497587182766100E-02,
        5.497587182766100E-02
      ]
    elseif cell_quadrature_degree(q_rule) <= 5
      ξs = Matrix{Float64}(undef, 2, 7)
      ξs[:, 1] = [3.33333333333333E-01, 3.33333333333333E-01]
      ξs[:, 2] = [5.97158717897700E-02, 4.70142064105115E-01]
      ξs[:, 3] = [4.70142064105115E-01, 5.97158717897700E-02]
      ξs[:, 4] = [4.70142064105115E-01, 4.70142064105115E-01]
      ξs[:, 5] = [7.97426985353087E-01, 1.01286507323456E-01]
      ξs[:, 6] = [1.01286507323456E-01, 7.97426985353087E-01]
      ξs[:, 7] = [1.01286507323456E-01, 1.01286507323456E-01]
  
      ws = [
        1.12500000000000E-01,
        6.61970763942530E-02,
        6.61970763942530E-02,
        6.61970763942530E-02,
        6.29695902724135E-02,
        6.29695902724135E-02,
        6.29695902724135E-02
      ]
    elseif cell_quadrature_degree(q_rule) <= 6
      ξs = Matrix{Float64}(undef, 2, 12)
      ξs[:, 1]  = [5.01426509658179E-01, 2.49286745170910E-01]
      ξs[:, 2]  = [2.49286745170910E-01, 5.01426509658179E-01]
      ξs[:, 3]  = [2.49286745170910E-01, 2.49286745170910E-01]
      ξs[:, 4]  = [8.73821971016996E-01, 6.30890144915020E-02]
      ξs[:, 5]  = [6.30890144915020E-02, 8.73821971016996E-01]
      ξs[:, 6]  = [6.30890144915020E-02, 6.30890144915020E-02]
      ξs[:, 7]  = [5.31450498448170E-02, 3.10352451033784E-01]
      ξs[:, 8]  = [6.36502499121399E-01, 5.31450498448170E-02]
      ξs[:, 9]  = [3.10352451033784E-01, 6.36502499121399E-01]
      ξs[:, 10] = [5.31450498448170E-02, 6.36502499121399E-01]
      ξs[:, 11] = [6.36502499121399E-01, 3.10352451033784E-01]
      ξs[:, 12] = [3.10352451033784E-01, 5.31450498448170E-02]
  
      ws = [
        5.83931378631895E-02,
        5.83931378631895E-02,
        5.83931378631895E-02,
        2.54224531851035E-02,
        2.54224531851035E-02,
        2.54224531851035E-02,
        4.14255378091870E-02,
        4.14255378091870E-02,
        4.14255378091870E-02,
        4.14255378091870E-02,
        4.14255378091870E-02,
        4.14255378091870E-02
      ]
    else
        @assert false "Quadrature degree 1 through 6 currently supported."
    end

    return ξs, ws
end

num_cell_quadrature_points(::AbstractTri, ::Type{GaussLobattoLegendre{1, SD}}) where SD = 1
num_cell_quadrature_points(::AbstractTri, ::Type{GaussLobattoLegendre{2, SD}}) where SD = 3
num_cell_quadrature_points(::AbstractTri, ::Type{GaussLobattoLegendre{3, SD}}) where SD = 6
num_cell_quadrature_points(::AbstractTri, ::Type{GaussLobattoLegendre{4, SD}}) where SD = 6
num_cell_quadrature_points(::AbstractTri, ::Type{GaussLobattoLegendre{5, SD}}) where SD = 7
num_cell_quadrature_points(::AbstractTri, ::Type{GaussLobattoLegendre{6, SD}}) where SD = 12

function surface_quadrature_points_and_weights(e::AbstractTri, q_rule::GaussLobattoLegendre)
    ξs, ws = cell_quadrature_points_and_weights(boundary_element(e, 0), q_rule)

    ξ_return = zeros(2, length(ws), 3)
    w_return = zeros(length(ws), 3)

    # The edge element is shifted (its coordinate runs over [0, 1]).  Edges
    # in the order of edge_vertices, each traversed from its first vertex:
    # 1: (0,0)->(1,0), 2: (1,0)->(0,1), 3: (0,1)->(0,0).
    ξ_return[1, :, 1] .= ξs[1, :]
    ξ_return[2, :, 1] .= 0.
    ξ_return[1, :, 2] .= 1. .- ξs[1, :]
    ξ_return[2, :, 2] .= ξs[1, :]
    ξ_return[1, :, 3] .= 0.
    ξ_return[2, :, 3] .= 1. .- ξs[1, :]

    for n in 1:3
        w_return[:, n] .= ws
    end
    return ξ_return, w_return
end
