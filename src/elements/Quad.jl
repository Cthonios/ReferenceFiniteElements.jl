"""
$(TYPEDEF)
Quadrilateral on ``[-1, 1]^2``, with polynomials of type `PT` and degree `PD`.
"""
struct Quad{PT, PD} <: AbstractQuad{PT, PD}
end

function boundary_dofs(e::Quad{Lagrange, PD}) where PD
    linear_edges = edge_vertices(e)
    if PD < 2
        return linear_edges
    else
        edges = zeros(Int, PD + 1, 4)
        edges[1:2, 1:4] .= linear_edges
        offset = 5
        for n in 1:4
            edges[3:end, n] = offset:offset + PD - 2
            offset += PD - 1
        end
        return edges
    end
end

function dof_coordinates(e::Quad{Lagrange, PD}) where PD
    PD == 0 && return zeros(2, 1)
    x = dof_coordinates(Edge{Lagrange, PD}())
    return [x[node[d]] for d in 1:2, node in _node_indices(e)]
end

function interior_dofs(e::Quad{Lagrange, PD}) where PD
    if PD < 2
        return Int[]
    else
        offset = 4 + 4 * (PD - 1) + 1
        return offset:offset + num_interior_dofs(e) - 1 |> collect
    end
end

num_cell_dofs(::Quad{Lagrange, PD}) where PD = (PD + 1) * (PD + 1)
# provides bdofs...?
num_dofs_on_boundary(::Quad{Lagrange, PD}, ::Int) where PD = PD == 0 ? 2 : PD + 1

function num_interior_dofs(::Quad{Lagrange, PD}) where PD
    if PD == 0
        return 1
    elseif PD == 1
        return 0
    else
        return (PD - 1) * (PD - 1)
    end
end

function shape_function_value(::Quad{Lagrange, 0}, _)
    return ones(1)
end

function shape_function_gradient(::Quad{Lagrange, 0}, _)
    return zeros(1, 2)
end

function shape_function_hessian(::Quad{Lagrange, 0}, _)
    return zeros(1, 2, 2)
end

function shape_function_value(e::Quad{Lagrange, PD}, ξ) where PD
    N_x = shape_function_value(boundary_element(e, 0), ξ[1])
    N_y = shape_function_value(boundary_element(e, 0), ξ[2])
  
    N = Vector{eltype(ξ)}(undef, num_cell_dofs(e))
  
    # corner nodes first
    N[1] = N_x[1] * N_y[1]
    N[2] = N_x[2] * N_y[1]
    N[3] = N_x[2] * N_y[2]
    N[4] = N_x[1] * N_y[2]

    # facet 1
    offset = 4
    for n in 2:PD
        N[offset + n - 1] = N_x[n + 1] * N_y[1]
    end

    # facet 2
    offset += PD - 1
    for n in 2:PD
        N[offset + n - 1] = N_x[2] * N_y[n + 1]
    end

    # facet 3
    offset += PD - 1
    for n in 2:PD
        N[offset + n - 1] = N_x[n + 1] * N_y[2]
    end

    # facet 4
    offset += PD - 1
    for n in 2:PD
        N[offset + n - 1] = N_x[1] * N_y[n + 1]
    end
    
    # now for interior nodes
    m = 4 + 4 * (PD - 1) + 1
    for (N_1, N_2) in Iterators.product(N_x[3:end], N_y[3:end])
        N[m] = N_1 * N_2
        m = m + 1
    end 
    return N
end

function shape_function_gradient(e::Quad{Lagrange, PD}, ξ) where PD
    N_x = shape_function_value(boundary_element(e, 0), ξ[1])
    N_y = shape_function_value(boundary_element(e, 0), ξ[2])
    ∇N_x = shape_function_gradient(boundary_element(e, 0), ξ[1])
    ∇N_y = shape_function_gradient(boundary_element(e, 0), ξ[2])
  
    # return N_x * N_y
  
    ∇N = Matrix{eltype(ξ)}(undef, num_cell_dofs(e), 2)
  
    # corner nodes first
    ∇N[1, 1] = ∇N_x[1] * N_y[1]
    ∇N[1, 2] = N_x[1] * ∇N_y[1]
    ∇N[2, 1] = ∇N_x[2] * N_y[1]
    ∇N[2, 2] = N_x[2] * ∇N_y[1]
    ∇N[3, 1] = ∇N_x[2] * N_y[2]
    ∇N[3, 2] = N_x[2] * ∇N_y[2]
    ∇N[4, 1] = ∇N_x[1] * N_y[2]
    ∇N[4, 2] = N_x[1] * ∇N_y[2]
    
    # edge nodes next
    # facet 1
    offset = 4
    for n in 2:PD
        ∇N[offset + n - 1, 1] = ∇N_x[n + 1] * N_y[1]
        ∇N[offset + n - 1, 2] = N_x[n + 1] * ∇N_y[1]
    end

    # facet 2
    offset += PD - 1
    for n in 2:PD
        ∇N[offset + n - 1, 1] = ∇N_x[2] * N_y[n + 1]
        ∇N[offset + n - 1, 2] = N_x[2] * ∇N_y[n + 1]
    end

    # facet 3
    offset += PD - 1
    for n in 2:PD
        ∇N[offset + n - 1, 1] = ∇N_x[n + 1] * N_y[2]
        ∇N[offset + n - 1, 2] = N_x[n + 1] * ∇N_y[2]
    end

    # facet 4
    offset += PD - 1
    for n in 2:PD
        ∇N[offset + n - 1, 1] = ∇N_x[1] * N_y[n + 1]
        ∇N[offset + n - 1, 2] = N_x[1] * ∇N_y[n + 1]
    end
  
    # now for interior nodes
    m = 4 + 4 * (PD - 1) + 1
    Ns = Iterators.product(N_x[3:end], N_y[3:end])
    ∇Ns = Iterators.product(∇N_x[3:end], ∇N_y[3:end])
    for ((N_1, N_2), (∇N_1, ∇N_2)) in zip(Ns, ∇Ns)
        ∇N[m, 1] = ∇N_1 * N_2
        ∇N[m, 2] = N_1 * ∇N_2
        m = m + 1
    end 
  
    return ∇N
end

function shape_function_hessian(e::Quad{Lagrange, PD}, ξ) where PD
    N_x = shape_function_value(boundary_element(e, 0), ξ[1])
    N_y = shape_function_value(boundary_element(e, 0), ξ[2])
    ∇N_x = shape_function_gradient(boundary_element(e, 0), ξ[1])
    ∇N_y = shape_function_gradient(boundary_element(e, 0), ξ[2])
    ∇∇N_x = shape_function_hessian(boundary_element(e, 0), ξ[1])
    ∇∇N_y = shape_function_hessian(boundary_element(e, 0), ξ[2])
  
    ∇∇N = Array{eltype(ξ), 3}(undef, num_cell_dofs(e), 2, 2)
  
    # corner nodes first
    ∇∇N[1, 1, 1] = ∇∇N_x[1] * N_y[1]
    ∇∇N[1, 1, 2] = ∇N_x[1] * ∇N_y[1]
    ∇∇N[1, 2, 1] = ∇N_x[1] * ∇N_y[1]
    ∇∇N[1, 2, 2] = N_x[1] * ∇∇N_y[1]
    #
    ∇∇N[2, 1, 1] = ∇∇N_x[2] * N_y[1]
    ∇∇N[2, 1, 2] = ∇N_x[2] * ∇N_y[1]
    ∇∇N[2, 2, 1] = ∇N_x[2] * ∇N_y[1]
    ∇∇N[2, 2, 2] = N_x[2] * ∇∇N_y[1]
    #
    ∇∇N[3, 1, 1] = ∇∇N_x[2] * N_y[2]
    ∇∇N[3, 1, 2] = ∇N_x[2] * ∇N_y[2]
    ∇∇N[3, 2, 1] = ∇N_x[2] * ∇N_y[2]
    ∇∇N[3, 2, 2] = N_x[2] * ∇∇N_y[2]
    #
    ∇∇N[4, 1, 1] = ∇∇N_x[1] * N_y[2]
    ∇∇N[4, 1, 2] = ∇N_x[1] * ∇N_y[2]
    ∇∇N[4, 2, 1] = ∇N_x[1] * ∇N_y[2]
    ∇∇N[4, 2, 2] = N_x[1] * ∇∇N_y[2]
    
    # TODO need to fix midpoints and interiors
    # edge nodes next
    # facet 1
    offset = 4
    for n in 2:PD
        ∇∇N[offset + n - 1, 1, 1] = ∇∇N_x[n + 1] * N_y[1]
        ∇∇N[offset + n - 1, 1, 2] = ∇N_x[n + 1] * ∇N_y[1]
        ∇∇N[offset + n - 1, 2, 1] = ∇N_x[n + 1] * ∇N_y[1]
        ∇∇N[offset + n - 1, 2, 2] = N_x[n + 1] * ∇∇N_y[1]
    end

    # facet 2
    offset += PD - 1
    for n in 2:PD
        ∇∇N[offset + n - 1, 1, 1] = ∇∇N_x[2] * N_y[n + 1]
        ∇∇N[offset + n - 1, 1, 2] = ∇N_x[2] * ∇N_y[n + 1]
        ∇∇N[offset + n - 1, 2, 1] = ∇N_x[2] * ∇N_y[n + 1]
        ∇∇N[offset + n - 1, 2, 2] = N_x[2] * ∇∇N_y[n + 1]
    end

    # facet 3
    offset += PD - 1
    for n in 2:PD
        ∇∇N[offset + n - 1, 1, 1] = ∇∇N_x[n + 1] * N_y[2]
        ∇∇N[offset + n - 1, 1, 2] = ∇N_x[n + 1] * ∇N_y[2]
        ∇∇N[offset + n - 1, 2, 1] = ∇N_x[n + 1] * ∇N_y[2]
        ∇∇N[offset + n - 1, 2, 2] = N_x[n + 1] * ∇∇N_y[2]
    end

    # facet 4
    offset += PD - 1
    for n in 2:PD
        ∇∇N[offset + n - 1, 1, 1] = ∇∇N_x[1] * N_y[n + 1]
        ∇∇N[offset + n - 1, 1, 2] = ∇N_x[1] * ∇N_y[n + 1]
        ∇∇N[offset + n - 1, 2, 1] = ∇N_x[1] * ∇N_y[n + 1]
        ∇∇N[offset + n - 1, 2, 2] = N_x[1] * ∇∇N_y[n + 1]
    end
  
    # # now for interior nodes
    m = 4 + 4 * (PD - 1) + 1
    Ns = Iterators.product(N_x[3:end], N_y[3:end])
    ∇Ns = Iterators.product(∇N_x[3:end], ∇N_y[3:end])
    ∇∇Ns = Iterators.product(∇∇N_x[3:end], ∇∇N_y[3:end])

    for ((N_1, N_2), (∇N_1, ∇N_2), (∇∇N_1, ∇∇N_2)) in zip(Ns, ∇Ns, ∇∇Ns)
        ∇∇N[m, 1, 1] = ∇∇N_1 * N_2
        ∇∇N[m, 1, 2] = ∇N_1 * ∇N_2
        ∇∇N[m, 2, 1] = ∇N_1 * ∇N_2
        ∇∇N[m, 2, 2] = N_1 * ∇∇N_2
        m = m + 1
    end
  
    return ∇∇N
end

########################################################################
# Raviart-Thomas implementation
########################################################################
boundary_dofs(::Quad{RaviartThomas, 0}) = reshape(collect(1:4), 1, 4)
function dof_coordinates(::Quad{RaviartThomas, 0})
    # edge midpoints of reference square
    return [
         0.0  1.0  0.0  -1.0;
        -1.0  0.0  1.0   0.0
    ]
end
geometry_element(::Quad{RaviartThomas, 0}) = Quad{Lagrange, 1}()
interior_dofs(::Quad{RaviartThomas, 0}) = Int[]
num_cell_dofs(::Quad{RaviartThomas, 0}) = 4
num_dofs_on_boundary(::Quad{RaviartThomas, 0}, ::Int) = 1
num_interior_dofs(::Quad{RaviartThomas, 0}) = 0

# https://defelement.org/elements/examples/quadrilateral-raviart-thomas-lagrange-0.html
# but re-ordered for exodus numbering and signed such that each function
# has a unit flux out of its own edge
function shape_function_value(::Quad{RaviartThomas, 0}, ξ)
    return @SMatrix [
        0.0                 (ξ[2] - 1.0) / 4.0;
        (ξ[1] + 1.0) / 4.0  0.0;
        0.0                 (ξ[2] + 1.0) / 4.0;
        (ξ[1] - 1.0) / 4.0  0.0
    ]
end

shape_function_divergence(::Quad{RaviartThomas, 0}, ξ) = fill(0.25, 4)

########################################################################
# Nedelec (first kind) implementation
########################################################################
boundary_dofs(::Quad{NedelecFirstKind, 0}) = reshape(collect(1:4), 1, 4)
dof_coordinates(::Quad{NedelecFirstKind, 0}) = dof_coordinates(Quad{RaviartThomas, 0}())
geometry_element(::Quad{NedelecFirstKind, 0}) = Quad{Lagrange, 1}()
interior_dofs(::Quad{NedelecFirstKind, 0}) = Int[]
num_cell_dofs(::Quad{NedelecFirstKind, 0}) = 4
num_dofs_on_boundary(::Quad{NedelecFirstKind, 0}, ::Int) = 1
num_interior_dofs(::Quad{NedelecFirstKind, 0}) = 0

# the Raviart-Thomas functions rotated by 90 degrees, see Tri
function shape_function_value(::Quad{NedelecFirstKind, 0}, ξ)
    return @SMatrix [
        (1.0 - ξ[2]) / 4.0   0.0;
        0.0                  (ξ[1] + 1.0) / 4.0;
        -(ξ[2] + 1.0) / 4.0  0.0;
        0.0                  (ξ[1] - 1.0) / 4.0
    ]
end

shape_function_curl(::Quad{NedelecFirstKind, 0}, ξ) = fill(0.25, 4)

########################################################################
# Quad8 implementation
########################################################################
Quad{Serendipity, 1}() = Quad{Lagrange, 1}()

boundary_dofs(::Quad{Serendipity, 2}) = boundary_dofs(Quad{Lagrange, 2}())
function dof_coordinates(::Quad{Serendipity, 2})
    return [
        -1.0  1.0  1.0  -1.0   0.0  1.0  0.0  -1.0;
        -1.0 -1.0  1.0   1.0  -1.0  0.0  1.0   0.0
    ]
end
interior_dofs(::Quad{Serendipity, 2}) = Int[]
num_cell_dofs(::Quad{Serendipity, 2}) = 8
num_dofs_on_boundary(::Quad{Serendipity, 2}, ::Int) = 3
num_interior_dofs(::Quad{Serendipity, 2}) = 0

function shape_function_value(::Quad{Serendipity, 2}, ξ)
    x, y = ξ[1], ξ[2]
    return [
        (1 - x) * (1 - y) * (-x - y - 1) / 4,
        (1 + x) * (1 - y) * ( x - y - 1) / 4,
        (1 + x) * (1 + y) * ( x + y - 1) / 4,
        (1 - x) * (1 + y) * (-x + y - 1) / 4,
        (1 - x^2) * (1 - y) / 2,
        (1 + x) * (1 - y^2) / 2,
        (1 - x^2) * (1 + y) / 2,
        (1 - x) * (1 - y^2) / 2
    ]
end

function shape_function_gradient(::Quad{Serendipity, 2}, ξ)
    x, y = ξ[1], ξ[2]
    return [
        (1 - y) * (2 * x + y) / 4   (1 - x) * (x + 2 * y) / 4;
        (1 - y) * (2 * x - y) / 4   (1 + x) * (2 * y - x) / 4;
        (1 + y) * (2 * x + y) / 4   (1 + x) * (x + 2 * y) / 4;
        (1 + y) * (2 * x - y) / 4   (1 - x) * (2 * y - x) / 4;
        -x * (1 - y)                -(1 - x^2) / 2;
        (1 - y^2) / 2               -y * (1 + x);
        -x * (1 + y)                (1 - x^2) / 2;
        -(1 - y^2) / 2              -y * (1 - x)
    ]
end

function shape_function_hessian(::Quad{Serendipity, 2}, ξ)
    x, y = ξ[1], ξ[2]
    N_xx = [
        (1 - y) / 2, (1 - y) / 2, (1 + y) / 2, (1 + y) / 2,
        y - 1, zero(y), -y - 1, zero(y)
    ]
    N_yy = [
        (1 - x) / 2, (1 + x) / 2, (1 + x) / 2, (1 - x) / 2,
        zero(x), -x - 1, zero(x), x - 1
    ]
    N_xy = [
        ( 1 - 2 * x - 2 * y) / 4,
        (-1 - 2 * x + 2 * y) / 4,
        ( 1 + 2 * x + 2 * y) / 4,
        (-1 + 2 * x - 2 * y) / 4,
        x, -y, -x, y
    ]
    return reshape(hcat(N_xx, N_xy, N_xy, N_yy), 8, 2, 2)
end
