# Vector valued elements

Some fields are only partly continuous. Across a material interface the normal component of a flux
is continuous, its tangential component is not. For an electric field it is the other way around.
Elements for such fields have *vector valued* shape functions, and a dof belongs to a side instead
of a node.

```@example vector
using ReferenceFiniteElements, LinearAlgebra, Plots
```

## Raviart-Thomas: fluxes

The dof of a side is the total flux out of the element through that side. Each shape function has
a flux of one through its own side and none through the others.

```@example vector
re = ReferenceFE(Tri{RaviartThomas, 0}(), GaussLegendre(2))
plot(re, :; layout = (1, 3), size = (1100, 380))
savefig("rt.png"); nothing # hide
```

![Raviart-Thomas shape functions of a triangle](rt.png)

Follow the arrows at the edges: ``N_1`` leaves through the bottom and runs *along* the other two
edges. The integrals confirm it. Rows are functions and columns are sides.

```@example vector
function fluxes(re, X)
    return reduce(hcat, map(1:num_boundaries(re)) do side
        sum(1:num_surface_quadrature_points(re)) do q
            s = MappedHdivSurfaceInterpolants(re, X, q, side)
            s.N * s.n * s.JxW
        end
    end)
end
X_ref = [0. 1. 0.; 0. 0. 1.]
round.(fluxes(re, X_ref); digits = 12)
```

## Nédélec: circulations

The dof of an edge is the circulation along it, counterclockwise around the element. In 2D the
functions are those of Raviart-Thomas turned by 90°. Now the arrows of ``N_1`` run along
the bottom and meet the other two edges at a right angle.

```@example vector
re_curl = ReferenceFE(Tri{NedelecFirstKind, 0}(), GaussLegendre(2))
plot(re_curl, :; layout = (1, 3), size = (1100, 380))
savefig("nedelec.png"); nothing # hide
```

![Nedelec shape functions of a triangle](nedelec.png)

## Piola transforms

Mapping the components one by one would change the fluxes. The *contravariant Piola transform*
``N_x = F N_ξ / \det F`` preserves them, so a dof has the same meaning on every element. The
fluxes on a distorted triangle are still the identity.

```@example vector
X = [0. 3. 1.; 0. 1. 2.]
round.(fluxes(re, X); digits = 12)
```

The *covariant* transform ``N_x = F^{-T} N_ξ`` does the same for circulations.
[`map_interpolants`](@ref) selects the right one for the element.

## Orientations

Two elements that share a side disagree about which direction is *out*. One of them has to flip
the sign of its dof. [`MappedHdivInterpolants`](@ref) and [`MappedHcurlInterpolants`](@ref)
accept a vector of signs for this purpose.

```@example vector
q = 1
plain = MappedHdivInterpolants(cell_interpolants(re, q), X)
flipped = MappedHdivInterpolants(cell_interpolants(re, q), X, [1, -1, 1])
flipped.N[2, :] == -plain.N[2, :]
```

The divergence theorem ties it together: the integral of ``∇ ⋅ N`` over the element is the total
flux, which is one.

```@example vector
sum(1:num_cell_quadrature_points(re)) do q
    mapped = map_interpolants(re, X, q)
    mapped.divN_X * mapped.JxW
end
```

## Exercises

- Plot the functions of `Quad{RaviartThomas, 0}` and `Quad{NedelecFirstKind, 0}`.
- Repeat the calculation of `fluxes` after mapping each component like a scalar. Which
  triangles still give the identity?
