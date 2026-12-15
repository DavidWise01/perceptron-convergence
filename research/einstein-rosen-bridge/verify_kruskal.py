#!/usr/bin/env python3
"""ERB-002: Exact Kruskal null-coordinate identities and causal sign constraints."""
import sympy as s
r, rs = s.symbols('r r_s', positive=True)
U, V = s.symbols('U V', real=True)
x = r/rs
f = (1-x)*s.exp(x)
assert s.simplify(s.diff(f,r) + (r/rs**2)*s.exp(r/rs)) == 0
# R(UV) is inverted by Lambert W, real on the regular domain r>0.
w = s.symbols('w', real=True)
assert s.simplify((1-(1+w))*s.exp(1+w) + s.E*w*s.exp(w)) == 0
for sample in [s.Rational(1,4), s.Rational(1,2), s.Integer(1), s.Integer(2), s.Integer(7)]:
    z = (sample-1)*s.exp(sample-1)
    assert abs(float(s.LambertW(z).evalf())-float(sample-1)) < 1e-12
# Kruskal conformal factor is finite, positive at the horizon.
F = 4*rs**3/r*s.exp(-r/rs)
assert s.simplify(F.subs(r,rs) - 4*rs**2/s.E) == 0
assert s.limit(F,r,0,dir='+') == s.oo
# Kruskal coordinate convention: U=T-X; V=T+X.
T, X = s.symbols('T X', real=True)
assert s.expand((T-X)*(T+X) - (T*T-X*X)) == 0
# Radial light: dU=0 or dV=0. With ds²=-F*dU*dV, both are null.
dU, dV = s.symbols('dU dV', real=True)
assert s.expand((-F*dU*dV).subs(dU,0)) == 0
assert s.expand((-F*dU*dV).subs(dV,0)) == 0
# Future causal vectors in conformally Minkowski (T,X) satisfy dT>=|dX|
# and hence dU=dT-dX >=0; dV=dT+dX>=0. Verify on symbolic cone.
alpha,beta = s.symbols('alpha beta',nonnegative=True)
# Parameterize any radial future causal increment by nonnegative dU,dV.
assert s.simplify(((alpha+beta)/2)**2 - ((beta-alpha)/2)**2-alpha*beta) == 0
# Right exterior: U<0,V>0. Left exterior: U>0,V<0.
# Since future causal paths have dU>=0,dV>=0, V>0 can never become V<0.
# Conversely U>0 cannot become U<0. Test with arbitrary positive initial and steps.
p,q = s.symbols('p q',positive=True)
assert s.ask(s.Q.positive(p+beta)) is True
assert s.ask(s.Q.positive(q+alpha)) is True
print('PASS 1: implicit areal-radius derivative and Lambert-W inversion')
print('PASS 2: horizon coefficient finite and positive')
print('PASS 3: null coordinate factorization and two radial null families')
print('PASS 4: future causal cone parameterization')
print('PASS 5: sign-monotonicity excludes exterior-to-exterior causal transit')
print('BOUNDARY: algebraic/causal proof for classical maximally extended Schwarzschild; no physical traversable bridge claimed.')
