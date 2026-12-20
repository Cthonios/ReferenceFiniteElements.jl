using JLArrays
using KernelAbstractions: @index, @kernel

const _ARRAY_RFE_CASES = [
    (Edge{Lagrange, 1}(), GaussLegendre(2)),
    (Edge{Lagrange, 1}(; shifted = true), GaussLegendre(2)),
    (Edge{Lagrange, 2}(), GaussLegendre(3)),
    (Edge{Lagrange, 2}(; shifted = true), GaussLegendre(3)),
    (Edge{Lagrange, 3}(), GaussLobattoLegendre(4)),
    (Quad{Lagrange, 1}(), GaussLegendre(2)),
    (Quad{Lagrange, 2}(), GaussLegendre(3)),
    (Quad{Lagrange, 3}(), GaussLobattoLegendre(4)),
    (Tri{Lagrange, 1}(), GaussLegendre(1)),
    (Tri{Lagrange, 2}(), GaussLegendre(3)),
    (Tri{EnrichedLagrange, 2}(), GaussLegendre(3)),
    (Hex{Lagrange, 1}(), GaussLegendre(2)),
    (Tet{Lagrange, 1}(), GaussLegendre(2)),
    (Tet{Lagrange, 2}(), GaussLegendre(5)),
    (Tet{EnrichedLagrange, 2}(), GaussLegendre(5)),
]

# Hex{Lagrange, 1} tabulates zero hessians although its trilinear functions have
# nonzero mixed derivatives, so it is left out of the mapped hessian checks.
_has_exact_hessians(el) = !(el isa Hex{Lagrange, 1})

_point_arg(el, ξ) = dimension(el) == 1 ? ξ[1] : ξ

# Lagrange-type bases reproduce linear functions, Σ_a N_a(ξ) ξ_a = ξ, so the
# reference nodes follow from a least squares fit over points in [0, 0.3]^d.
function _array_rfe_reference_nodes(el)
    ND, NN = dimension(el), num_cell_dofs(el)
    ξs = 0.3 .* rand(ND, 3 * NN)
    Ns = reduce(hcat, [vec(ReferenceFiniteElements.shape_function_value(el, _point_arg(el, ξ))) for ξ in eachcol(ξs)])
    return ξs / Ns
end

function _is_nodal(el, ξn)
    Ns = reduce(hcat, [vec(ReferenceFiniteElements.shape_function_value(el, _point_arg(el, ξ))) for ξ in eachcol(ξn)])
    return isapprox(Ns, I; atol = 1e-8)
end

_affine_map(ND) = (I + 0.2 .* (rand(ND, ND) .- 0.5), rand(ND))

function _physical_boundary_measure(el, X_vertices, f)
    ND = dimension(el)
    if ND == 1
        return 1.0
    elseif ND == 2
        ev = edge_vertices(el)[:, f]
        return norm(X_vertices[:, ev[2]] - X_vertices[:, ev[1]])
    else
        ids = face_vertices(el)[:, f]
        a = zeros(3)
        for k in eachindex(ids)
            a .+= cross(X_vertices[:, ids[k]], X_vertices[:, ids[mod1(k + 1, length(ids))]])
        end
        return norm(a) / 2
    end
end

function _volume_and_flux(re::ArrayReferenceFE{T, ND}, X, M) where {T, ND}
    vol = zero(T)
    div = zero(T)
    for q in 1:num_cell_quadrature_points(re)
        m = MappedArrayInterpolants(re, X, q)
        vol += m.JxW
        div += tr(M) * m.JxW
    end
    flux = zero(T)
    for f in 1:num_boundaries(re), q in 1:ReferenceFiniteElements.num_surface_quadrature_points(re, f)
        m = MappedArraySurfaceInterpolants(re, X, q, f)
        flux += dot(M * m.X_q, m.n) * m.JxW
    end
    return vol, div, flux
end

@testset "ArrayReferenceFE - agrees with ReferenceFE" begin
    for (el, q_rule) in _ARRAY_RFE_CASES
        ref = ReferenceFE(el, q_rule, StaticH1OrL2InterpolantsWithHessians)
        re = ArrayReferenceFE(el, q_rule; hessians = true)
        ND, NN = dimension(el), num_cell_dofs(el)
        @test dimension(re) == ND
        @test num_cell_dofs(re) == NN
        @test num_boundaries(re) == num_boundaries(el)
        @test polynomial_degree(re) == polynomial_degree(el)
        @test num_cell_quadrature_points(re) == num_cell_quadrature_points(ref)
        @test num_surface_quadrature_points(re) == num_surface_quadrature_points(ref)
        for q in 1:num_cell_quadrature_points(re)
            interps = cell_interpolants(re, q)
            @test cell_quadrature_weight(re, q) ≈ cell_quadrature_weight(ref, q)
            @test cell_quadrature_point(re, q) ≈ cell_quadrature_point(ref, q)
            @test cell_shape_function_value(re, q) ≈ cell_shape_function_value(ref, q)
            @test cell_shape_function_gradient(re, q) ≈ cell_shape_function_gradient(ref, q)
            @test size(cell_shape_function_hessian(re, q)) == (NN, ND, ND)
            if _has_exact_hessians(el)
                @test cell_shape_function_hessian(re, q) ≈ cell_shape_function_hessian(ref, q) atol = 1e-10
            end
            for a in 1:NN
                @test ReferenceFiniteElements.shape_function_gradient(interps, a) ≈ cell_shape_function_gradient(ref, q)[a, :]
            end
        end
        for f in 1:num_boundaries(el)
            @test boundary_dofs(re, f) == boundary_dofs(ref, f)
            @test boundary_normal(re, f) ≈ boundary_normals(el)[1:ND, f]
            if ND > 1
                for q in 1:num_surface_quadrature_points(re)
                    @test surface_quadrature_weight(re, q, f) ≈ surface_quadrature_weight(ref, q, f)
                    @test surface_quadrature_point(re, q, f) ≈ surface_quadrature_point(ref, q, f)
                    @test surface_shape_function_value(re, q, f) ≈ surface_shape_function_value(ref, q, f)
                    @test surface_shape_function_gradient(re, q, f) ≈ surface_shape_function_gradient(ref, q, f)
                end
            end
            # the face's own shape functions form a partition of unity on it
            for q in 1:num_surface_quadrature_points(re)
                @test sum(surface_shape_function_value(re, q, f)[boundary_dofs(re, f)]) ≈ 1 atol = 1e-12
            end
        end
    end
end

@testset "ArrayReferenceFE - construction" begin
    ref = ReferenceFE(Tet{Lagrange, 2}(), GaussLegendre(2))
    re = ArrayReferenceFE(ref)
    @test re.w ≈ ArrayReferenceFE(Tet{Lagrange, 2}(), GaussLegendre(2)).w
    @test !ReferenceFiniteElements.has_hessians(re)
    @test size(re.∇∇N_ξ) == (0, 0, 0, 0)
    @test_throws BoundsError ReferenceFiniteElements.shape_function_hessian(cell_interpolants(re, 1), 1)
    info = ReferenceFiniteElements.element_info(re)
    @test info.topology == ReferenceFiniteElements.TetTopology
    @test info.interpolation == ReferenceFiniteElements.LagrangeInterpolation
    @test info.quadrature == ReferenceFiniteElements.GaussLegendreQuadrature
    @test info.cell_quadrature_degree == 2
    @test info.num_cell_dofs == 10
    @test info.num_dofs_per_boundary == 6
    @test info.num_surface_quadrature_points == num_surface_quadrature_points(re, 1)
    @test occursin("TetTopology", sprint(show, re))
    @test_throws ArgumentError ArrayReferenceFE(Vertex(), GaussLegendre(1))
    @test_throws ArgumentError ArrayReferenceFE(Tri{RaviartThomas, 0}(), GaussLegendre(1))
end

function _array_rfe_kernel_volume(re, X)
    v = zero(eltype(re.w))
    for q in 1:num_cell_quadrature_points(re)
        v += MappedArrayInterpolants(re, X, q).JxW
    end
    return v
end

function _array_rfe_kernel_gradient(re::ArrayReferenceFE{T, ND}, X, u) where {T, ND}
    g = zero(SVector{ND, T})
    for q in 1:num_cell_quadrature_points(re)
        m = MappedArrayInterpolants(re, X, q)
        for a in 1:num_cell_dofs(m)
            g += m.JxW * u[a] * ReferenceFiniteElements.shape_function_gradient(m, a)
        end
    end
    return g
end

_array_rfe_allocations(re, X) = @allocated _array_rfe_kernel_volume(re, X)

@testset "ArrayReferenceFE - type stable collections" begin
    els = [
        (Hex{Lagrange, 1}(), GaussLegendre(2), false),
        (Tet{Lagrange, 1}(), GaussLegendre(1), false),
        (Tet{Lagrange, 2}(), GaussLegendre(2), true),
        (Tet{EnrichedLagrange, 2}(), GaussLegendre(5), false),
    ]
    refs = [ArrayReferenceFE(el, q; hessians = h) for (el, q, h) in els]
    Xs = [_array_rfe_reference_nodes(el) for (el, _, _) in els]
    @test isconcretetype(eltype(refs))
    @test isconcretetype(eltype(Xs))
    for (re, X) in zip(refs, Xs)
        @inferred cell_interpolants(re, 1)
        @inferred surface_interpolants(re, 1, 2)
        @inferred cell_shape_function_value(re, 1)
        @inferred cell_shape_function_gradient(re, 1)
        @inferred ReferenceFiniteElements.shape_function_gradient(cell_interpolants(re, 1), 1)
        @inferred MappedArrayInterpolants(re, X, 1)
        @inferred MappedArraySurfaceInterpolants(re, X, 1, 1)
        @inferred _array_rfe_kernel_volume(re, X)
        @inferred _array_rfe_kernel_gradient(re, X, X[1, :])
        _array_rfe_allocations(re, X)
        @test _array_rfe_allocations(re, X) == 0
    end
    # flat coordinate vectors, as gathered by FiniteElementContainers, give the same map
    re, X = refs[3], Xs[3]
    @test MappedArrayInterpolants(re, vec(X), 2).JxW ≈ MappedArrayInterpolants(re, X, 2).JxW
end

@testset "ArrayReferenceFE - mapped cell interpolants" begin
    for (el, q_rule) in _ARRAY_RFE_CASES
        re = ArrayReferenceFE(el, q_rule; hessians = true)
        ND, NN = dimension(el), num_cell_dofs(el)
        ξn = _array_rfe_reference_nodes(el)
        A, b = _affine_map(ND)
        X = A * ξn .+ b
        c = rand(ND)
        u_lin = X' * c

        @test sum(q -> MappedArrayInterpolants(re, X, q).JxW, 1:num_cell_quadrature_points(re)) ≈ det(A) * sum(re.w)
        for q in 1:num_cell_quadrature_points(re)
            m = MappedArrayInterpolants(re, X, q)
            @test m.X_q ≈ A * cell_quadrature_point(re, q) + b
            ∇u = sum(a -> u_lin[a] * ReferenceFiniteElements.shape_function_gradient(m, a), 1:NN)
            @test ∇u ≈ c
        end

        if polynomial_degree(el) ≥ 2 && _has_exact_hessians(el) && _is_nodal(el, ξn)
            B = rand(ND, ND); B = B + B'
            u_quad = [0.5 * dot(x, B * x) + dot(c, x) for x in eachcol(X)]
            for q in 1:num_cell_quadrature_points(re)
                m = MappedArrayInterpolants(re, X, q)
                ∇∇u = sum(a -> u_quad[a] * ReferenceFiniteElements.shape_function_hessian(m, a), 1:NN)
                @test ∇∇u ≈ B atol = 1e-8
            end
        end

        # isoparametric identities on a curved element: ∇_X X = I and ∇_X ∇_X X = 0
        if _has_exact_hessians(el)
            X_curved = X .+ 0.05 .* rand(ND, NN)
            for q in 1:num_cell_quadrature_points(re)
                m = MappedArrayInterpolants(re, X_curved, q)
                for k in 1:ND
                    ∇X_k = sum(a -> X_curved[k, a] * ReferenceFiniteElements.shape_function_gradient(m, a), 1:NN)
                    ∇∇X_k = sum(a -> X_curved[k, a] * ReferenceFiniteElements.shape_function_hessian(m, a), 1:NN)
                    @test ∇X_k ≈ I[1:ND, k]
                    @test norm(∇∇X_k) < 1e-8
                end
            end
        end
    end
end

@testset "ArrayReferenceFE - mapped surface interpolants" begin
    for (el, q_rule) in _ARRAY_RFE_CASES
        re = ArrayReferenceFE(el, q_rule)
        ND, NN = dimension(el), num_cell_dofs(el)
        ξn = _array_rfe_reference_nodes(el)
        A, b = _affine_map(ND)
        X = A * ξn .+ b
        X_vertices = A * vertex_coordinates(el)[1:ND, :] .+ b
        for f in 1:num_boundaries(el)
            n_exact = normalize(inv(A)' * boundary_normal(re, f))
            area = 0.0
            for q in 1:num_surface_quadrature_points(re, f)
                m = MappedArraySurfaceInterpolants(re, X, q, f)
                @test m.n ≈ n_exact
                @test m.X_q ≈ A * surface_quadrature_point(re, q, f) + b
                area += m.JxW
            end
            @test area ≈ _physical_boundary_measure(el, X_vertices, f)
        end

        # divergence theorem for F = M X: ∫ tr(M) dV = ∮ (M X)·n dA, on curved
        # elements where the quadrature integrates the mapped integrands exactly
        exact_on_curved = polynomial_type(el) == Lagrange && polynomial_degree(el) ≤ 2
        X_test = exact_on_curved ? X .+ 0.05 .* rand(ND, NN) : X
        M = rand(ND, ND)
        vol, div, flux = _volume_and_flux(re, X_test, M)
        @test vol > 0
        @test div ≈ flux
    end
end

# Issues in the existing element definitions that the cases above avoid.
@testset "ArrayReferenceFE - known element issues" begin
    # Tri{Lagrange, PD ≥ 2} tabulates the Bernstein basis rather than a nodal one
    el = Tri{Lagrange, 2}()
    @test_broken _is_nodal(el, _array_rfe_reference_nodes(el))
    # trilinear functions have nonzero mixed second derivatives
    @test_broken norm(ReferenceFiniteElements.shape_function_hessian(Hex{Lagrange, 1}(), zeros(3))) > 0
    # Hex{Lagrange, PD ≥ 2} shape functions call boundary_element without a side index
    @test_broken ArrayReferenceFE(Hex{Lagrange, 2}(), GaussLegendre(3)) isa ArrayReferenceFE
end

@kernel function _array_rfe_block_kernel!(out, refs, Xs, M)
    b = @index(Global)
    @inbounds begin
        vol, div, flux = _volume_and_flux(refs[b], Xs[b], M)
        out[1, b] = vol
        out[2, b] = flux
    end
end

@testset "ArrayReferenceFE - Adapt" begin
    els = [
        (Hex{Lagrange, 1}(), GaussLegendre(2)),
        (Tet{Lagrange, 1}(), GaussLegendre(2)),
        (Tet{Lagrange, 2}(), GaussLegendre(5)),
        (Tet{EnrichedLagrange, 2}(), GaussLegendre(5)),
    ]
    refs = [ArrayReferenceFE(el, q) for (el, q) in els]
    Xs = [_array_rfe_reference_nodes(el) .+ 0.02 .* rand(3, num_cell_dofs(el)) for (el, _) in els]
    M = SMatrix{3, 3}(rand(3, 3))

    re_cpu = Adapt.adapt(Array, refs[3])
    @test typeof(re_cpu) == typeof(refs[3])
    @test re_cpu.∇N_ξ == refs[3].∇N_ξ

    drefs = map(re -> Adapt.adapt(JLArray, re), refs)
    @test isconcretetype(eltype(drefs))
    @test drefs[1].N isa JLArray
    @test drefs[1].boundary_dofs isa JLArray{Int32}
    @test isbitstype(typeof(Adapt.adapt(JLArrays.Adaptor(), drefs[1])))
    @test Adapt.adapt(JLArray, cell_interpolants(refs[1], 1)).∇N_ξ isa JLArray

    # one launch over every block, indexing a homogeneous tuple by block id
    out = JLArray(zeros(2, length(drefs)))
    kernel! = _array_rfe_block_kernel!(JLBackend())
    kernel!(out, Tuple(drefs), Tuple(map(JLArray, Xs)), M; ndrange = length(drefs))
    out_cpu = Array(out)
    for (b, (re, X)) in enumerate(zip(refs, Xs))
        vol, div, flux = _volume_and_flux(re, X, M)
        @test out_cpu[1, b] ≈ vol
        @test out_cpu[2, b] ≈ flux
    end
end
