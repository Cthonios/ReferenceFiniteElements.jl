module AdaptExt

import Adapt
import ReferenceFiniteElements as RFE

Adapt.@adapt_structure RFE.ReferenceFE

function Adapt.adapt_structure(to, re::RFE.TypedReferenceFE)
    fields = map(name -> Adapt.adapt(to, getfield(re, name)), fieldnames(typeof(re)))
    return RFE.TypedReferenceFE(fields..., Val(RFE._static_num_points(re)))
end

for location in (:Cell, :Surface), family in (
    :H1OrL2Interpolants, :H1OrL2InterpolantsWithHessians, :L2Interpolants, :HcurlInterpolants, :HdivInterpolants
)
    I = Symbol(location, family)
    @eval Adapt.@adapt_structure RFE.$I
end

end # module
