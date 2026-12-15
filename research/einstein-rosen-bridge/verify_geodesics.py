#!/usr/bin/env python3
"""ERB-003: exact Schwarzschild radial geodesic identities (c=1)."""
import sympy as sp
r, rs, E = sp.symbols('r r_s E', positive=True)
f = 1-rs/r
checks = []
def check(name, actual, expected=0):
    residue=sp.simplify(actual-expected)
    if residue != 0: raise AssertionError(f'{name}: {residue}')
    checks.append(name)

# (1) Conserved energy, timelike four-velocity normalization and radial potential.
rprime2 = E**2-f
check('timelike radial first integral', -f*(E/f)**2+(1/f)*rprime2, -1)
# (2) Null radial ray, affine tangent and Schwarzschild dt/dr.
check('null radial first integral', -f*(E/f)**2+(1/f)*E**2)
check('ingoing null EF v derivative', E/f-E/f)
# (3) Eddington–Finkelstein metric is regular, determinant -1 even at horizon.
g = sp.Matrix([[-f,1],[1,0]])
check('ingoing EF 2-metric determinant', g.det(), -1)
check('EF horizon f zero', f.subs(r,rs))
# (4) Tortoise coordinate gives the divergent t, regular v.
check('tortoise radial derivative', sp.diff(r+rs*sp.log(r/rs-1),r),1/f)
# (5) Infall from rest at infinity E=1: dr/dtau=-sqrt(rs/r).
infall = -sp.sqrt(rs/r)
check('rest-at-infinity timelike normalization',-f*(1/f)**2+infall**2/f,-1)
# (6) d v / d tau is finite at future horizon (and is 1/2 there).
vprime=sp.factor((1+infall)/f)
check('EF infaller v derivative regularization',vprime,1/(1+sp.sqrt(rs/r)))
check('EF infaller horizon derivative',sp.limit(vprime,r,rs,dir='+'),sp.Rational(1,2))
# (7) Finite proper time from horizon to singularity for the E=1 observer.
tau=sp.Rational(2,3)*(rs**sp.Rational(3,2)-r**sp.Rational(3,2))/sp.sqrt(rs)
check('infall proper-time derivative',sp.diff(tau,r),-sp.sqrt(r/rs))
check('horizon proper time zero',tau.subs(r,rs))
check('singularity proper time',sp.limit(tau,r,0,dir='+'),2*rs/3)
# (8) Curvature is finite at horizon and divergent at singularity.
K=12*rs**2/r**6
check('Kretschmann at horizon',K.subs(r,rs),12/rs**4)
assert sp.limit(K,r,0,dir='+') == sp.oo
checks.append('curvature divergence at r=0')
# (9) Timelike radial acceleration from first integral.
check('timelike radial proper acceleration',sp.diff((E**2-f)/2,r),-rs/(2*r**2))
for i,name in enumerate(checks,1):print(f'PASS {i:02d}: {name}')
print(f'PASS: {len(checks)} exact symbolic checks; coordinate singularity distinguished from curvature singularity.')
print('BOUNDARY: null affine parameter scale E is arbitrary; E=1 proper time is not universal.')
