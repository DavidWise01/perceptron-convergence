# ERB-001 | Einstein–Rosen bridge geometry and invariants

Date: 2026-12-15. Independent research track; **no RSI-084 enumeration credit**.

## Schwarzschild spacetime
Set r_s=2GM/c², dΩ²=dθ²+sin²θ dφ², vacuum Λ=0, signature (-,+,+,+).

```text
ds² = -(1-r_s/r)c²dt² + dr²/(1-r_s/r) + r²dΩ²
K = 12r_s²/r⁶ = 48G²M²/(c⁴r⁶)
```

The coordinate singularity at r=r_s is removable. The curvature singularity at r=0 is not.

## Two-ended time-symmetric spatial slice
Let a=r_s/4, ρ>0, and define areal radius

```text
R(ρ) = ρ(1+a/ρ)² = ρ + 2a + a²/ρ
dl² = (1+a/ρ)⁴(dρ²+ρ²dΩ²)
```

The involution ρ -> a²/ρ exchanges the two asymptotically flat ends without changing R. At ρ=a, the areal radius is minimized: R=r_s, A_throat=4πr_s². The usual static Schwarzschild coordinate t is not a global time across the horizon.

## Equatorial Flamm embedding
On the time-symmetric slice at θ=π/2,

```text
dl² = dR²/(1-r_s/R) + R² dφ²
    = [1+(dz/dR)²]dR² + R²dφ²
dz/dR = ±sqrt(r_s/(R-r_s))
z(R)  = ±2sqrt(r_s(R-r_s)), R>=r_s
```

The height z is an *embedding illustration*, not an extra physical dimension. Proper distance from the throat is

```text
ell(R)=sqrt(R(R-r_s))
       +r_s ln[(sqrt(R)+sqrt(R-r_s))/sqrt(r_s)].
```

## Full spacetime, not just its spatial shape
Dimensionless Kruskal coordinates can be chosen with

```text
X² - T² = (R/r_s - 1) exp(R/r_s).
```

At T=0 the two exterior regions correspond to X>0 and X<0, meeting at the bifurcation sphere. This **does not permit causal traversal**: no future-directed timelike or null curve crosses from one exterior to the other in the standard maximally extended Schwarzschild spacetime. Two spatial ends alone do not prove quantum entanglement, faster-than-light travel, or physically realizable wormhole transport.

## Qualification
SymPy algebraic verification is available in `verify_bridge.py`. Checks: radial inversion, throat minimum, isotropic radial metric, embedding derivative, proper-distance derivative in u=sqrt(R-r_s). These identities qualify mathematical consistency, **not physical traversability**.

## Source material
- [David Tong, General Relativity: Einstein–Rosen Bridge](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html)
- [Wormholes and holography: an introduction (2022)](https://link.springer.com/article/10.1140/epjc/s10052-022-10376-z)
- [Embedding diagrams in stationary spacetimes (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11329697/)

**Boundary:** RSI-084 remains at 70/72; no historical artifacts modified. Hosted GitHub Pages and independent custody not verified.
