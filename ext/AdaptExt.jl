module AdaptExt

import Adapt
import Adapt: adapt
import ReferenceFiniteElements as RFE

function Adapt.adapt_structure(to, re::RFE.ReferenceFE)
    bdofs = adapt(to, re.boundary_dofs)
    bnorms = adapt(to, re.boundary_normals)
    cell_interps = adapt(to, re.cell_interps)
    surf_interps = adapt(to, re.surf_interps)
    return RFE.ReferenceFE{typeof(re.element), RFE.quadrature_rule(re)}(
        re.element, bdofs, bnorms, cell_interps, surf_interps
    )
end

function Adapt.adapt_structure(to, re::RFE.ArrayReferenceFE{T, ND}) where {T, ND}
    arrays = map(n -> adapt(to, getfield(re, n)), Base.tail(fieldnames(RFE.ArrayReferenceFE)))
    return RFE.ArrayReferenceFE{T, ND}(re.info, arrays...)
end

function Adapt.adapt_structure(to, interps::RFE.ArrayInterpolants{T, ND}) where {T, ND}
    return RFE.ArrayInterpolants{T, ND}(
        adapt(to, interps.w), adapt(to, interps.ξ), adapt(to, interps.N),
        adapt(to, interps.∇N_ξ), adapt(to, interps.∇∇N_ξ), interps.index
    )
end

end # module
