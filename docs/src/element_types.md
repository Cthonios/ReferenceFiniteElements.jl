# Element types
Below is the currently implemented set of elements organized
by vertices, edges, faces, and volumes respectively. If you would
like to see an additional element type supported, please file and issue
or open a PR.

## 0-Dimensional Elements
```@docs
Vertex
```

## 1-Dimensional Elements
```@docs
Edge
```

## 2-Dimensional Elements
```@docs
Quad
Tri
```

## Node numbering of `Hex{Lagrange, PD}`
The order is that of Exodus HEX27 for every degree: vertices, then the nodes inside the
bottom, vertical and top edges, the interior, and the faces -z, +z, -x, +x, -y, +y. The
coordinates are given by `dof_coordinates`.

## Serendipity elements
`Quad{Serendipity, 2}` is the eight node quadrilateral, with the vertices numbered
first and then the edge midpoints. Its edges are `Edge{Lagrange, 2}`.

`Hex{Serendipity, 2}` is the twenty node hexahedron in the Exodus numbering: vertices,
then the midpoints of the bottom, vertical and top edges. This is not the order of
`edge_vertices`. Its faces are `Quad{Serendipity, 2}`.

## Enriched elements
`Tri{EnrichedLagrange, 2}` and `Tet{EnrichedLagrange, 2}` carry the degree-2
Lagrange space enriched with bubbles in a nodal basis; see `EnrichedLagrange`.

## 3-Dimensional Elements
```@docs
Hex
Tet
```

# Polynomial types
```@docs
EnrichedLagrange
Hermite
Lagrange
NedelecFirstKind
ReferenceFiniteElements.NedelecSecondKind
ReferenceFiniteElements.NoInterpolation
RaviartThomas
Serendipity
```

# H(div) elements
`Quad{RaviartThomas, 0}` and `Tri{RaviartThomas, 0}` have one dof per edge and
`Hex{RaviartThomas, 0}` and `Tet{RaviartThomas, 0}` one per face, the flux out of the
element through that edge or face.
```@docs
geometry_element
HdivInterpolants
CellHdivInterpolants
SurfaceHdivInterpolants
MappedHdivInterpolants
MappedHdivSurfaceInterpolants
```

# H(curl) elements
`Quad{NedelecFirstKind, 0}` and `Tri{NedelecFirstKind, 0}` have one dof per edge, the
circulation along that edge counterclockwise around the element.
```@docs
HcurlInterpolants
CellHcurlInterpolants
SurfaceHcurlInterpolants
MappedHcurlInterpolants
MappedHcurlSurfaceInterpolants
```

# L2 elements
Pass `L2Interpolants` to `ReferenceFE` for the shape functions of a discontinuous
space of any degree, including `0`, on elements with straight sides.
```@docs
linear_element
L2Interpolants
CellL2Interpolants
SurfaceL2Interpolants
```

# Quadrature types
```@docs
GaussLegendre
GaussLobattoLegendre
```