# Quadrature rules

There are two families, [`GaussLegendre`](@ref) and [`GaussLobattoLegendre`](@ref). Both take a
degree, e.g. `GaussLegendre(2)`, which is used for the cell and its sides.

!!! warning "What the degree means"
    For `Edge`, `Quad` and `Hex` the degree is the **number of points per direction**, and a rule
    with ``n`` points is exact up to degree ``2n - 1`` in each coordinate. For `Tri` and `Tet` it
    is the **polynomial degree** that is integrated exactly.

!!! note
    Despite its name, `GaussLobattoLegendre` currently has the same points as `GaussLegendre` on
    `Edge`, `Quad` and `Hex`. There are no points at the ends of the interval. On `Tri` and `Tet` the two
    have different symmetric rules, listed below.

!!! note
    The constructors also accept a second degree for the sides, as in `GaussLegendre(2, 3)`. It is
    currently ignored, and the sides use the degree of the cell.

## Triangles

| Degree | `GaussLegendre` | `GaussLobattoLegendre` |
|:--|:--|:--|
| 1 | 1 point | 1 point |
| 2 | 3 points | 3 points |
| 3 | 4 points, one negative weight | 6 points, exact to degree 4 |
| 4 | | 6 points |
| 5 | | 7 points |
| 6 | | 12 points |

## Tetrahedra

| Degree | `GaussLegendre` | `GaussLobattoLegendre` |
|:--|:--|:--|
| 1 | 1 point | 1 point |
| 2 | 4 points | 5 points, one negative weight, exact to degree 3 |
| 3 | 5 points, one negative weight | |
| 4, 5 | 14 points, exact to degree 5 | |
| 6 | 64 points, exact to degree 7 | |

Rules for tetrahedra go up to degree 6, since their sides use the rules for triangles.

[Quadrature](learn/quadrature.md) explains how to choose a rule.
