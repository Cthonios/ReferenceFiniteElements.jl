module RecipesBaseExt

using RecipesBase
using ReferenceFiniteElements
import ReferenceFiniteElements as RFE

const Dofs = Union{Integer, Colon, AbstractVector{<:Integer}}

# shape functions ns, or their derivatives with respect to the coordinates ds
struct ShapeFunctions{RE <: AbstractReferenceFE, N}
    re::RE
    ns::Vector{Int}
    ds::NTuple{N, Int}

    function ShapeFunctions(re::RE, ns::Dofs, ds::Vararg{Integer, N}) where {RE <: AbstractReferenceFE, N}
        dimension(re) in (1, 2) || throw(ArgumentError("Shape functions can only be plotted for 1D and 2D elements"))
        ns = Int[(ns isa Colon ? (1:num_cell_dofs(re)) : ns)...]
        all(in(1:num_cell_dofs(re)), ns) || throw(ArgumentError("The element has $(num_cell_dofs(re)) shape functions"))
        all(in(1:dimension(re)), ds) || throw(ArgumentError("The element has dimension $(dimension(re))"))
        if N > 0 && _is_vector_valued(re)
            throw(ArgumentError("Derivatives can only be plotted for scalar shape functions"))
        end
        return new{RE, N}(re, ns, ds)
    end
end

_is_vector_valued(re) = re.cell_interps isa Union{HcurlInterpolants, HdivInterpolants}

_subscript(n) = join('₀' + d for d in reverse(digits(n)))
_name(n, ::Tuple{}) = "N$(_subscript(n))"
_name(n, ds::NTuple{1, Int}) = "∂N$(_subscript(n))/∂ξ$(_subscript(ds[1]))"
_name(n, ds::NTuple{2, Int}) = "∂²N$(_subscript(n))/" * join("∂ξ$(_subscript(d))" for d in ds)

# one row per shape function and one column per point
_evaluate(el, ξs, ::Tuple{}) = H1OrL2Interpolants(el, ξs, zeros(size(ξs, 2))).N
_evaluate(el, ξs, ds::NTuple{1, Int}) = H1OrL2Interpolants(el, ξs, zeros(size(ξs, 2))).∇N_ξ[:, ds..., :]
_evaluate(el, ξs, ds::NTuple{2, Int}) =
    H1OrL2InterpolantsWithHessians(el, ξs, zeros(size(ξs, 2))).∇∇N_ξ[:, ds..., :]

_evaluate_vectors(re, ξs) = _evaluate_vectors(re.cell_interps, element(re), ξs)
_evaluate_vectors(::HdivInterpolants, el, ξs) = HdivInterpolants(el, ξs, zeros(size(ξs, 2))).N
_evaluate_vectors(::HcurlInterpolants, el, ξs) = HcurlInterpolants(el, ξs, zeros(size(ξs, 2))).N

# polygons separated by NaN, one per column of ids
function _polygons(X, ids)
    return ntuple(size(X, 1)) do d
        reduce(vcat, [[X[d, id]; NaN] for id in eachcol(ids)])
    end
end

_edges(re) = _polygons(vertex_coordinates(re)[1:dimension(re), :], edge_vertices(element(re)))

# ends and middle of the range of coordinate d
_ticks(re, d) = collect(range(extrema(vertex_coordinates(re)[d, :])...; length = 3))

# range of coordinate d with a margin, so markers and arrows are not cut off
function _limits(re, d, margin)
    x_min, x_max = extrema(vertex_coordinates(re)[d, :])
    return x_min - margin * (x_max - x_min), x_max + margin * (x_max - x_min)
end

# points of a regular grid with m cells along each side and the cells as columns
function _grid(::RFE.AbstractQuad, m)
    x = range(-1., 1.; length = m + 1)
    id(i, j) = i + (m + 1) * (j - 1)
    points = reduce(hcat, [[x[i], x[j]] for j in 1:m + 1 for i in 1:m + 1])
    cells = reduce(hcat, [[id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)] for j in 1:m for i in 1:m])
    return points, cells
end

function _grid(::RFE.AbstractTri, m)
    nodes = [(i, j) for j in 0:m for i in 0:m - j]
    ids = Dict(node => n for (n, node) in enumerate(nodes))
    points = reduce(hcat, [[i / m, j / m] for (i, j) in nodes])
    lower = [[ids[i, j], ids[i + 1, j], ids[i, j + 1]] for j in 0:m - 1 for i in 0:m - 1 - j]
    upper = [[ids[i + 1, j], ids[i + 1, j + 1], ids[i, j + 1]] for j in 0:m - 2 for i in 0:m - 2 - j]
    return points, reduce(hcat, [lower; upper])
end

_centers(points, cells) = reduce(hcat, [sum(points[:, cell]; dims = 2) ./ length(cell) for cell in eachcol(cells)])

"""
    plot(re; dof_labels = true, quadrature_points = true)

Element with its dofs and the quadrature points of the cell.
"""
@recipe function f(re::AbstractReferenceFE; dof_labels = true, quadrature_points = true)
    ND = dimension(re)
    ND > 0 || throw(ArgumentError("A vertex cannot be plotted"))
    # a 1D element is drawn on the horizontal axis
    coordinates(X) = ND == 1 ? (X[1, :], zeros(size(X, 2))) : ntuple(d -> X[d, :], ND)

    xguide --> "ξ₁"
    if ND == 1
        yticks --> nothing
        ylims --> (-1., 1.)
        xlims --> _limits(re, 1, 0.06)
    else
        yguide --> "ξ₂"
        aspect_ratio --> :equal
    end
    if ND == 3
        zguide --> "ξ₃"
        projection := "3d"
    end
    xticks --> _ticks(re, 1)
    ND > 1 && (yticks --> _ticks(re, 2))
    if ND == 2
        xlims --> _limits(re, 1, 0.06)
        ylims --> _limits(re, 2, 0.06)
    end
    ND > 2 && (zticks --> _ticks(re, 3))
    legend --> :outertop
    legend_columns --> -1
    grid --> false

    X = dof_coordinates(re)
    if dof_labels
        annotations := [(x..., (string(n), 8, :white)) for (n, x) in enumerate(zip(coordinates(X)...))]
    end

    edges = _edges(re)
    @series begin
        seriestype := :path
        seriescolor := :black
        linewidth --> 2
        label := ""
        ND == 1 ? (edges[1], zero(edges[1])) : edges
    end

    @series begin
        seriestype := :scatter
        seriescolor := :steelblue
        markersize --> (dof_labels ? 9 : 5)
        markerstrokewidth --> 0
        label := "dofs"
        coordinates(X)
    end

    if quadrature_points
        ξ, w = re.cell_interps.ξ, re.cell_interps.w
        for (name, color, ids) in (
            ("quadrature points", :darkorange, findall(>=(0), w)), ("negative weight", :crimson, findall(<(0), w))
        )
            isempty(ids) && continue
            @series begin
                seriestype := :scatter
                seriescolor := color
                markershape := :diamond
                # area proportional to the weight
                markersize := 7 .* sqrt.(abs.(w[ids]) ./ maximum(abs, w))
                markerstrokewidth --> 0
                label := name
                coordinates(ξ[:, ids])
            end
        end
    end
end

@recipe f(re::AbstractReferenceFE, ns::Dofs) = ShapeFunctions(re, ns)
@recipe f(re::AbstractReferenceFE, ns::Dofs, d::Integer) = ShapeFunctions(re, ns, d)
@recipe f(re::AbstractReferenceFE, ns::Dofs, d1::Integer, d2::Integer) = ShapeFunctions(re, ns, d1, d2)

@recipe function f(s::ShapeFunctions; resolution = 40)
    re, ns, ds = s.re, s.ns, s.ds
    el = element(re)
    xguide --> "ξ₁"

    if dimension(re) == 1
        x_min, x_max = extrema(vertex_coordinates(re)[1, :])
        ξs = collect(range(x_min, x_max; length = 10 * resolution + 1))
        Ns = _evaluate(el, reshape(ξs, 1, :), ds)
        linewidth --> 2
        for n in ns
            @series begin
                seriestype := :path
                label --> _name(n, ds)
                ξs, Ns[n, :]
            end
        end
        X = dof_coordinates(re)
        @series begin
            seriestype := :scatter
            seriescolor := :black
            markersize := 4
            label := ""
            X[1, :], zeros(size(X, 2))
        end
    else
        yguide --> "ξ₂"
        length(ns) > 1 && (layout --> length(ns))
        # the height shows the value with these, otherwise the color does
        is_surface = get(plotattributes, :seriestype, :shape) in (:surface, :mesh3d)
        is_surface || (aspect_ratio --> :equal)
        grid --> is_surface
        xticks --> _ticks(re, 1)
        yticks --> _ticks(re, 2)
        if !is_surface
            margin = _is_vector_valued(re) ? 0.15 : 0.03
            xlims --> _limits(re, 1, margin)
            ylims --> _limits(re, 2, margin)
        end
        edges = _edges(re)
        is_surface && (edges = (edges..., zero(edges[1])))

        if _is_vector_valued(re)
            m = 8
            points, _ = _grid(el, m)
            Ns = _evaluate_vectors(re, points)
            # the longest arrow is as long as a cell of the grid
            arrow_length = (maximum(points) - minimum(points)) / m
        else
            points, cells = _grid(el, is_surface ? min(resolution, 16) : resolution)
            Ns = _evaluate(el, is_surface ? points : _centers(points, cells), ds)
        end

        # Plots needs the attributes of a subplot in each of its series
        for (i, n) in enumerate(ns)
            # zero is always in the middle of the color map
            limit = maximum(abs, selectdim(Ns, 1, n))
            color_limits = iszero(limit) ? (-1., 1.) : (-limit, limit)
            @series begin
                length(ns) > 1 && (subplot := i)
                title --> _name(n, ds)
                label := ""
                if _is_vector_valued(re)
                    u, v = Ns[n, 1, :], Ns[n, 2, :]
                    scale = arrow_length / maximum(hypot.(u, v))
                    seriestype := :quiver
                    seriescolor --> :steelblue
                    quiver := (scale .* u, scale .* v)
                    points[1, :], points[2, :]
                elseif is_surface
                    seriestype := :mesh3d
                    seriescolor --> :lightsteelblue
                    linecolor --> :steelblue
                    linewidth --> 0.5
                    connections := [Tuple(cell) for cell in eachcol(cells)]
                    points[1, :], points[2, :], Ns[n, :]
                else
                    clims --> color_limits
                    seriestype := :shape
                    seriescolor --> :balance
                    # lines of the same color hide the gaps between the polygons
                    fill_z := Ns[n, :]
                    line_z := Ns[n, :]
                    linecolor := plotattributes[:seriescolor]
                    linewidth := 1
                    _polygons(points, cells)
                end
            end
            @series begin
                length(ns) > 1 && (subplot := i)
                title --> _name(n, ds)
                clims --> color_limits
                seriestype := is_surface ? :path3d : :path
                seriescolor := :black
                linewidth := 2
                label := ""
                edges
            end
        end
    end
end

end # module
