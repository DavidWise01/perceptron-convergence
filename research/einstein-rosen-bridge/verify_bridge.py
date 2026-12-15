#!/usr/bin/env python3
"""ERB-001 exact symbolic checks for the time-symmetric Schwarzschild slice."""
import sympy as s

r, rs, rho = s.symbols("r r_s rho", positive=True)
a = rs / 4
R = rho * (1 + a / rho)**2

# The inversion exchanges the asymptotic ends.
assert s.simplify(R.subs(rho, a*a/rho) - R) == 0
# Throat of the areal radius.
assert s.simplify(R.subs(rho, a) - rs) == 0
assert s.simplify(s.diff(R, rho).subs(rho, a)) == 0

# Pull back the radial Schwarzschild spatial metric to isotropic rho.
radial_iso = s.factor(s.diff(R, rho)**2 / (1 - rs/R))
assert s.simplify(radial_iso - (1 + a/rho)**4) == 0

# Flamm paraboloid's induced metric agrees with the radial slice.
z = 2*s.sqrt(rs*(r-rs))
assert s.simplify(1 + s.diff(z, r)**2 - 1/(1-rs/r)) == 0

# Proper distance: substitute u=sqrt(r-r_s), differentiate directly.
u = s.symbols("u", positive=True)
ell_u = u*s.sqrt(u*u + rs) + rs*s.asinh(u/s.sqrt(rs))
assert s.simplify(s.diff(ell_u,u) - 2*s.sqrt(u*u + rs)) == 0

print("PASS: inversion, throat, isotropic metric, Flamm embedding, radial distance")
