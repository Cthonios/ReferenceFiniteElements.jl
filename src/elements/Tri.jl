"""
$(TYPEDEF)
Triangle with the vertices ``(0, 0)``, ``(1, 0)`` and ``(0, 1)``, with polynomials of type `PT` and
degree `PD`.
"""
struct Tri{PT, PD} <: AbstractTri{PT, PD}
end

########################################################################
# Lagrange implementation
########################################################################
function boundary_dofs(e::Tri{Lagrange, PD}) where PD
    linear_edges = edge_vertices(e)
    if PD < 2
        return linear_edges
    else
        edges = zeros(Int, PD + 1, 3)
        edges[1:2, 1:3] .= linear_edges
        offset = 4
        for n in 1:3
            edges[3:end, n] = offset:offset + PD - 2
            offset += PD - 1
        end
        return edges
    end
end

function dof_coordinates(e::Tri{Lagrange, PD}) where PD
    PD == 0 && return fill(1. / 3., 2, 1)
    return [node[d] / PD for d in 2:3, node in _barycentric_indices(e)]
end

function interior_dofs(::Tri{Lagrange, PD}) where PD
    if PD < 3
        return Int[]
    else
        @assert false "TODO"
    end
end

num_cell_dofs(::Tri{Lagrange, PD}) where PD = (PD + 1) * (PD + 2) ÷ 2
num_dofs_on_boundary(::Tri{Lagrange, PD}, ::Int) where PD = PD == 0 ? 2 : PD + 1
num_interior_dofs(::Tri{Lagrange, PD}) where PD = PD < 3 ? 0 : (PD - 1) * (PD - 2) ÷ 2

function shape_function_value(::Tri{Lagrange, 0}, _)
    return ones(1)
end

function shape_function_gradient(::Tri{Lagrange, 0}, _)
    return zeros(1, 2)
end

function shape_function_hessian(::Tri{Lagrange, 0}, _)
    return zeros(1, 2, 2)
end

function shape_function_value(::Tri{Lagrange, 2}, ξ)
    λ1 = 1 - ξ[1] - ξ[2]
    λ2 = ξ[1]
    λ3 = ξ[2]
    return [
        λ1 * (2 * λ1 - 1),
        λ2 * (2 * λ2 - 1),
        λ3 * (2 * λ3 - 1),
        4 * λ1 * λ2,
        4 * λ2 * λ3,
        4 * λ3 * λ1
    ]
end

function shape_function_gradient(::Tri{Lagrange, 2}, ξ)
    λ1 = 1 - ξ[1] - ξ[2]
    λ2 = ξ[1]
    λ3 = ξ[2]
    z = zero(λ1)
    # by columns, since a 6×2 literal is not inferred with juliac --trim
    return hcat(
        [1 - 4 * λ1, 4 * λ2 - 1, z, 4 * (λ1 - λ2), 4 * λ3, -4 * λ3],
        [1 - 4 * λ1, z, 4 * λ3 - 1, -4 * λ2, 4 * λ2, 4 * (λ1 - λ3)]
    )
end

function shape_function_hessian(::Tri{Lagrange, 2}, ξ)
    H = zeros(eltype(ξ), 6, 2, 2)
    H[:, 1, 1] = [4, 4, 0, -8, 0, 0]
    H[:, 2, 2] = [4, 0, 4, 0, 0, -8]
    H[:, 1, 2] = H[:, 2, 1] = [4, 0, 0, -4, 4, -4]
    return H
end

# Multiples (i, j, k) of 1 / PD of the barycentric coordinates of each node: the
# vertices, then the edges 1-2, 2-3 and 3-1, then the interior
function _barycentric_indices(::Tri{Lagrange, PD}) where PD
    indices = NTuple{3, Int}[(PD, 0, 0), (0, PD, 0), (0, 0, PD)]
    append!(indices, [(PD - i, i, 0) for i in 1:PD - 1])
    append!(indices, [(0, PD - i, i) for i in 1:PD - 1])
    append!(indices, [(i, 0, PD - i) for i in 1:PD - 1])
    append!(indices, [(i, j, PD - i - j) for i in 1:PD - 2 for j in 1:PD - 1 - i])
    return indices
end

# Value and first two derivatives of the polynomial of degree n in λ that is one
# at λ = n / PD and zero at 0, 1 / PD, ..., (n - 1) / PD
function _lagrange_factor(PD::Int, n::Int, λ)
    v, dv, d2v = one(λ), zero(λ), zero(λ)
    for m in 0:n - 1
        f, df = (PD * λ - m) / (n - m), PD / (n - m)
        v, dv, d2v = v * f, dv * f + v * df, d2v * f + 2 * dv * df
    end
    return v, dv, d2v
end

# The shape function of the node (i, j, k) is A(λ1) * B(λ2) * C(λ3), the product of
# the factors for i, j and k
function _lagrange_factors(e::Tri{Lagrange, PD}, ξ) where PD
    λs = (1 - ξ[1] - ξ[2], ξ[1], ξ[2])
    return map(ns -> map((n, λ) -> _lagrange_factor(PD, n, λ), ns, λs), _barycentric_indices(e))
end

function shape_function_value(e::Tri{Lagrange, PD}, ξ) where PD
    return map(((A, B, C),) -> A[1] * B[1] * C[1], _lagrange_factors(e, ξ))
end

function shape_function_gradient(e::Tri{Lagrange, PD}, ξ) where PD
    dN = Matrix{eltype(ξ)}(undef, num_cell_dofs(e), 2)
    for (n, ((A, dA), (B, dB), (C, dC))) in enumerate(_lagrange_factors(e, ξ))
        dN[n, 1] = A * dB * C - dA * B * C
        dN[n, 2] = A * B * dC - dA * B * C
    end
    return dN
end

function shape_function_hessian(e::Tri{Lagrange, PD}, ξ) where PD
    H = Array{eltype(ξ)}(undef, num_cell_dofs(e), 2, 2)
    for (n, ((A, dA, d2A), (B, dB, d2B), (C, dC, d2C))) in enumerate(_lagrange_factors(e, ξ))
        H[n, 1, 1] = d2A * B * C - 2 * dA * dB * C + A * d2B * C
        H[n, 2, 2] = d2A * B * C - 2 * dA * B * dC + A * B * d2C
        H[n, 1, 2] = H[n, 2, 1] = d2A * B * C - dA * dB * C - dA * B * dC + A * dB * dC
    end
    return H
end

########################################################################
# Raviart-Thomas implementation
########################################################################
boundary_dofs(::Tri{RaviartThomas, 0}) = reshape(collect(1:3), 1, 3)
function dof_coordinates(::Tri{RaviartThomas, 0})
    # edge midpoints of reference triangle
    return [
        0.5  0.5  0.0;
        0.0  0.5  0.5
    ]
end
geometry_element(::Tri{RaviartThomas, 0}) = Tri{Lagrange, 1}()
interior_dofs(::Tri{RaviartThomas, 0}) = Int[]
num_cell_dofs(::Tri{RaviartThomas, 0}) = 3
num_dofs_on_boundary(::Tri{RaviartThomas, 0}, ::Int) = 1
num_interior_dofs(::Tri{RaviartThomas, 0}) = 0

# https://defelement.org/elements/examples/triangle-raviart-thomas-lagrange-0.html
# but re-ordered for exodus numbering and signed such that each function
# has a unit flux out of its own edge
function shape_function_value(::Tri{RaviartThomas, 0}, ξ)
    return @SMatrix [
        ξ[1]        ξ[2] - 1.0;
        ξ[1]        ξ[2];
        ξ[1] - 1.0  ξ[2]
    ]
end

shape_function_divergence(::Tri{RaviartThomas, 0}, ξ) = fill(2.0, 3)

########################################################################
# Nedelec (first kind) implementation
########################################################################
boundary_dofs(::Tri{NedelecFirstKind, 0}) = reshape(collect(1:3), 1, 3)
dof_coordinates(::Tri{NedelecFirstKind, 0}) = dof_coordinates(Tri{RaviartThomas, 0}())
geometry_element(::Tri{NedelecFirstKind, 0}) = Tri{Lagrange, 1}()
interior_dofs(::Tri{NedelecFirstKind, 0}) = Int[]
num_cell_dofs(::Tri{NedelecFirstKind, 0}) = 3
num_dofs_on_boundary(::Tri{NedelecFirstKind, 0}, ::Int) = 1
num_interior_dofs(::Tri{NedelecFirstKind, 0}) = 0

# the Raviart-Thomas functions rotated by 90 degrees, which turns outward normals
# into counterclockwise tangents, so each function has a unit circulation along its own edge
function shape_function_value(::Tri{NedelecFirstKind, 0}, ξ)
    return @SMatrix [
        1.0 - ξ[2]  ξ[1];
        -ξ[2]       ξ[1];
        -ξ[2]       ξ[1] - 1.0
    ]
end

shape_function_curl(::Tri{NedelecFirstKind, 0}, ξ) = fill(2.0, 3)
