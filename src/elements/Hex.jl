"""
$(TYPEDEF)
Hexahedron on ``[-1, 1]^3``, with polynomials of type `PT` and degree `PD`.
"""
struct Hex{PT, PD} <: AbstractHex{PT, PD}
end

# Indices of the 1D nodes of Edge{Lagrange, PD} (ends first) whose product is each node
function _node_indices(::Quad{Lagrange, PD}) where PD
    ns = 3:PD + 1
    return [
        [(1, 1), (2, 1), (2, 2), (1, 2)];
        [(i, 1) for i in ns]; [(2, j) for j in ns];
        [(i, 2) for i in ns]; [(1, j) for j in ns];
        vec([(i, j) for i in ns, j in ns])
    ]
end

# Exodus HEX27 order, used for every degree: vertices, bottom, vertical and top edges,
# interior, then the faces -z, +z, -x, +x, -y, +y
function _node_indices(::Hex{Lagrange, PD}) where PD
    PD == 0 && return [(1, 1, 1)]
    ns = 3:PD + 1
    quad = _node_indices(Quad{Lagrange, PD}())
    vertices, edges, face = quad[1:4], quad[5:4 * PD], quad[4 * PD + 1:end]
    return [
        [(i, j, k) for k in 1:2 for (i, j) in vertices];
        [(i, j, 1) for (i, j) in edges];
        [(i, j, k) for (i, j) in vertices for k in ns];
        [(i, j, 2) for (i, j) in edges];
        [(i, j, k) for k in ns for j in ns for i in ns];
        [(i, j, k) for k in 1:2 for (i, j) in face];
        [(i, j, k) for i in 1:2 for (j, k) in face];
        [(i, j, k) for j in 1:2 for (i, k) in face]
    ]
end

########################################################################
# Lagrange implementation
########################################################################
# The dofs of a face are in the order of the nodes of its Quad{Lagrange, PD}
function boundary_dofs(e::Hex{Lagrange, PD}) where PD
    faces = face_vertices(e)
    PD < 2 && return faces

    nodes = _node_indices(e)
    flip(n) = n < 3 ? 3 - n : PD + 4 - n
    along(n, start) = start == 1 ? n : flip(n)
    return mapreduce(hcat, eachcol(faces)) do verts
        v1, v2, v4 = nodes[verts[1]], nodes[verts[2]], nodes[verts[4]]
        map(_node_indices(boundary_element(e, 1))) do (i, j)
            node = ntuple(3) do d
                v2[d] != v1[d] ? along(i, v1[d]) :
                v4[d] != v1[d] ? along(j, v1[d]) : v1[d]
            end
            findfirst(==(node), nodes)
        end
    end
end

function dof_coordinates(e::Hex{Lagrange, PD}) where PD
    x = dof_coordinates(Edge{Lagrange, PD}())
    return [x[node[d]] for d in 1:3, node in _node_indices(e)]
end

function interior_dofs(e::Hex{Lagrange, PD}) where PD
    PD < 2 && return Int[]
    offset = 8 + 12 * (PD - 1)
    return offset + 1:offset + num_interior_dofs(e) |> collect
end

num_cell_dofs(::Hex{Lagrange, PD}) where PD = (PD + 1)^3

function num_interior_dofs(::Hex{Lagrange, PD}) where PD
    if PD == 0
        return 1
    elseif PD == 1
        return 0
    else
        return (PD - 1) * (PD - 1) * (PD - 1)
    end
end

function shape_function_value(::Hex{Lagrange, 0}, _)
    return ones(1)
end

function shape_function_gradient(::Hex{Lagrange, 0}, _)
    return zeros(1, 3)
end

function shape_function_hessian(::Hex{Lagrange, 0}, _)
    return zeros(1, 3, 3)
end

function shape_function_value(::Hex{Lagrange, 1}, ξ)
    Ns = [
        0.125 * (1 - ξ[1]) * (1 - ξ[2]) * (1 - ξ[3]),
        0.125 * (1 + ξ[1]) * (1 - ξ[2]) * (1 - ξ[3]),
        0.125 * (1 + ξ[1]) * (1 + ξ[2]) * (1 - ξ[3]),
        0.125 * (1 - ξ[1]) * (1 + ξ[2]) * (1 - ξ[3]),
        0.125 * (1 - ξ[1]) * (1 - ξ[2]) * (1 + ξ[3]),
        0.125 * (1 + ξ[1]) * (1 - ξ[2]) * (1 + ξ[3]),
        0.125 * (1 + ξ[1]) * (1 + ξ[2]) * (1 + ξ[3]),
        0.125 * (1 - ξ[1]) * (1 + ξ[2]) * (1 + ξ[3]),
    ]
    return Ns
end

function shape_function_gradient(::Hex{Lagrange, 1}, ξ)
    Ns = zeros(8, 3)
    #
    Ns[1, 1] = -0.125 * (1 - ξ[2]) * (1 - ξ[3])
    Ns[2, 1] = 0.125 * (1 - ξ[2]) * (1 - ξ[3])
    Ns[3, 1] = 0.125 * (1 + ξ[2]) * (1 - ξ[3])
    Ns[4, 1] = -0.125 * (1 + ξ[2]) * (1 - ξ[3])
    Ns[5, 1] = -0.125 * (1 - ξ[2]) * (1 + ξ[3])
    Ns[6, 1] = 0.125 * (1 - ξ[2]) * (1 + ξ[3])
    Ns[7, 1] = 0.125 * (1 + ξ[2]) * (1 + ξ[3])
    Ns[8, 1] = -0.125 * (1 + ξ[2]) * (1 + ξ[3])
    #
    Ns[1, 2] = -0.125 * (1 - ξ[1]) * (1 - ξ[3])
    Ns[2, 2] = -0.125 * (1 + ξ[1]) * (1 - ξ[3])
    Ns[3, 2] = 0.125 * (1 + ξ[1]) * (1 - ξ[3])
    Ns[4, 2] = 0.125 * (1 - ξ[1]) * (1 - ξ[3])
    Ns[5, 2] = -0.125 * (1 - ξ[1]) * (1 + ξ[3])
    Ns[6, 2] = -0.125 * (1 + ξ[1]) * (1 + ξ[3])
    Ns[7, 2] = 0.125 * (1 + ξ[1]) * (1 + ξ[3])
    Ns[8, 2] = 0.125 * (1 - ξ[1]) * (1 + ξ[3])
    #
    Ns[1, 3] = -0.125 * (1 - ξ[1]) * (1 - ξ[2])
    Ns[2, 3] = -0.125 * (1 + ξ[1]) * (1 - ξ[2])
    Ns[3, 3] = -0.125 * (1 + ξ[1]) * (1 + ξ[2])
    Ns[4, 3] = -0.125 * (1 - ξ[1]) * (1 + ξ[2])
    Ns[5, 3] = 0.125 * (1 - ξ[1]) * (1 - ξ[2])
    Ns[6, 3] = 0.125 * (1 + ξ[1]) * (1 - ξ[2])
    Ns[7, 3] = 0.125 * (1 + ξ[1]) * (1 + ξ[2])
    Ns[8, 3] = 0.125 * (1 - ξ[1]) * (1 + ξ[2])
    return Ns
end

function shape_function_hessian(e::Hex{Lagrange, 1}, ξ)
    X = vertex_coordinates(e)
    ∇∇N = zeros(eltype(ξ), 8, 3, 3)
    for (i, j, k) in ((1, 2, 3), (2, 3, 1), (3, 1, 2)), a in 1:8
        ∇∇N[a, i, j] = ∇∇N[a, j, i] = 0.125 * X[i, a] * X[j, a] * (1 + X[k, a] * ξ[k])
    end
    return ∇∇N
end

# values and derivatives of the 1D functions, indexed by [direction][derivative order + 1]
function _axis_functions(::Hex{Lagrange, PD}, ξ, order::Int) where PD
    e = Edge{Lagrange, PD}()
    fs = (shape_function_value, shape_function_gradient, shape_function_hessian)
    return [[vec(f(e, ξ[d])) for f in fs[1:order + 1]] for d in 1:3]
end

function shape_function_value(e::Hex{Lagrange, PD}, ξ) where PD
    N = _axis_functions(e, ξ, 0)
    return [prod(N[d][1][node[d]] for d in 1:3) for node in _node_indices(e)]
end

function shape_function_gradient(e::Hex{Lagrange, PD}, ξ) where PD
    N = _axis_functions(e, ξ, 1)
    return [
        prod(N[d][1 + (d == i)][node[d]] for d in 1:3)
        for node in _node_indices(e), i in 1:3
    ]
end

function shape_function_hessian(e::Hex{Lagrange, PD}, ξ) where PD
    N = _axis_functions(e, ξ, 2)
    return [
        prod(N[d][1 + (d == i) + (d == j)][node[d]] for d in 1:3)
        for node in _node_indices(e), i in 1:3, j in 1:3
    ]
end

########################################################################
# Raviart-Thomas implementation
########################################################################
boundary_dofs(::Hex{RaviartThomas, 0}) = reshape(collect(1:6), 1, 6)
# face centers of the reference cube
dof_coordinates(e::Hex{RaviartThomas, 0}) = boundary_normals(e)
geometry_element(::Hex{RaviartThomas, 0}) = Hex{Lagrange, 1}()
interior_dofs(::Hex{RaviartThomas, 0}) = Int[]
num_cell_dofs(::Hex{RaviartThomas, 0}) = 6
num_dofs_on_boundary(::Hex{RaviartThomas, 0}, ::Int) = 1
num_interior_dofs(::Hex{RaviartThomas, 0}) = 0

# in the order of face_vertices, each function has a unit flux out of its own face
function shape_function_value(::Hex{RaviartThomas, 0}, ξ)
    return @SMatrix [
        0.0                 (ξ[2] - 1.0) / 8.0  0.0;
        (ξ[1] + 1.0) / 8.0  0.0                 0.0;
        0.0                 (ξ[2] + 1.0) / 8.0  0.0;
        (ξ[1] - 1.0) / 8.0  0.0                 0.0;
        0.0                 0.0                 (ξ[3] - 1.0) / 8.0;
        0.0                 0.0                 (ξ[3] + 1.0) / 8.0
    ]
end

shape_function_divergence(::Hex{RaviartThomas, 0}, ξ) = fill(0.125, 6)

########################################################################
# Hex20 implementation
########################################################################
Hex{Serendipity, 1}() = Hex{Lagrange, 1}()

# Exodus numbering: the vertical edges come before the top ones, unlike in edge_vertices
boundary_dofs(::Hex{Serendipity, 2}) = [
     1  2  3  1  1  5
     2  3  4  5  4  6
     6  7  8  8  3  7
     5  6  7  4  2  8
     9 10 11 13 12 17
    14 15 16 20 11 18
    17 18 19 16 10 19
    13 14 15 12  9 20
]
function dof_coordinates(::Hex{Serendipity, 2})
    return [
        -1.0  1.0  1.0 -1.0 -1.0  1.0  1.0 -1.0  0.0  1.0  0.0 -1.0 -1.0  1.0  1.0 -1.0  0.0  1.0  0.0 -1.0
        -1.0 -1.0  1.0  1.0 -1.0 -1.0  1.0  1.0 -1.0  0.0  1.0  0.0 -1.0 -1.0  1.0  1.0 -1.0  0.0  1.0  0.0
        -1.0 -1.0 -1.0 -1.0  1.0  1.0  1.0  1.0 -1.0 -1.0 -1.0 -1.0  0.0  0.0  0.0  0.0  1.0  1.0  1.0  1.0
    ]
end
interior_dofs(::Hex{Serendipity, 2}) = Int[]
num_cell_dofs(::Hex{Serendipity, 2}) = 20
num_dofs_on_boundary(::Hex{Serendipity, 2}, ::Int) = 8
num_interior_dofs(::Hex{Serendipity, 2}) = 0

# With c = X_a the coordinates of node a, N = f_1(ξ_1) f_2(ξ_2) f_3(ξ_3) s(ξ) / 8 where
#   f_i = 1 + c_i ξ_i, or 1 - ξ_i^2 if c_i = 0
#   s   = c ⋅ ξ - 2 for the vertices and 2 for the edge midpoints
# Returns f and its first two derivatives, s and the gradient of s.
function _hex20_factors(X_a, ξ)
    c = SVector{3, eltype(ξ)}(X_a[1], X_a[2], X_a[3])
    x = SVector{3, eltype(ξ)}(ξ[1], ξ[2], ξ[3])
    mid = iszero.(c)
    f = ifelse.(mid, 1 .- x.^2, 1 .+ c .* x)
    df = ifelse.(mid, -2 .* x, c)
    d2f = ifelse.(mid, -2 .* one.(x), zero.(x))
    return any(mid) ? (f, df, d2f, 2 * one(x[1]), zero(c)) : (f, df, d2f, dot(c, x) - 2, c)
end

function shape_function_value(e::Hex{Serendipity, 2}, ξ)
    return map(eachcol(dof_coordinates(e))) do X_a
        f, _, _, s, _ = _hex20_factors(X_a, ξ)
        prod(f) * s / 8
    end
end

function shape_function_gradient(e::Hex{Serendipity, 2}, ξ)
    ∇N = Matrix{typeof(one(eltype(ξ)) / 8)}(undef, 20, 3)
    for (a, X_a) in enumerate(eachcol(dof_coordinates(e)))
        f, df, _, s, ds = _hex20_factors(X_a, ξ)
        for i in 1:3
            ∇N[a, i] = (prod(Base.setindex(f, df[i], i)) * s + prod(f) * ds[i]) / 8
        end
    end
    return ∇N
end

function shape_function_hessian(e::Hex{Serendipity, 2}, ξ)
    ∇∇N = Array{typeof(one(eltype(ξ)) / 8), 3}(undef, 20, 3, 3)
    for (a, X_a) in enumerate(eachcol(dof_coordinates(e)))
        f, df, d2f, s, ds = _hex20_factors(X_a, ξ)
        for i in 1:3, j in 1:3
            f_i = Base.setindex(f, df[i], i)
            f_j = Base.setindex(f, df[j], j)
            f_ij = i == j ? Base.setindex(f, d2f[i], i) : Base.setindex(f_i, df[j], j)
            ∇∇N[a, i, j] = (prod(f_ij) * s + prod(f_i) * ds[j] + prod(f_j) * ds[i]) / 8
        end
    end
    return ∇∇N
end
