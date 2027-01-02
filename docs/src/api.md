# API reference

```@index
Pages = ["api.md"]
```

## Reference elements
```@autodocs
Modules = [ReferenceFiniteElements]
Pages = ["ReferenceFE.jl"]
```

## Elements and topology
```@autodocs
Modules = [ReferenceFiniteElements]
Pages = [
    "AbstractElements.jl", "elements/Vertex.jl", "elements/Edge.jl", "elements/Quad.jl",
    "elements/Tri.jl", "elements/Hex.jl", "elements/Tet.jl", "elements/Enriched.jl"
]
```

## Polynomial types
```@autodocs
Modules = [ReferenceFiniteElements]
Pages = ["PolynomialTypes.jl"]
```

## Quadrature rules
```@autodocs
Modules = [ReferenceFiniteElements]
Pages = ["QuadratureRules.jl"]
```

## Interpolants
```@autodocs
Modules = [ReferenceFiniteElements]
Pages = ["src/Interpolants.jl"]
```

## Mapped interpolants
```@autodocs
Modules = [ReferenceFiniteElements]
Pages = ["MappedInterpolants.jl"]
```

## Interpolating fields
```@autodocs
Modules = [ReferenceFiniteElements]
Pages = ["Interpolation.jl"]
```
