#!/usr/bin/env python3
"""ERB-004: Morris–Thorne throat and radial NEC in G=c=1 units."""
import sympy as sp
r, r0, beta=sp.symbols("r r_0 beta",positive=True)
b=sp.Function("b")(r); Phi=sp.Function("Phi")(r)
checks=[]
def ck(name,expr,expected=0):
    if sp.simplify(expr-expected)!=0: raise AssertionError(name)
    checks.append(name)
rho=sp.diff(b,r)/(8*sp.pi*r**2)
pr=(-b/r**3+2*(1-b/r)*sp.diff(Phi,r)/r)/(8*sp.pi)
nec=sp.factor(rho+pr)
ck("radial NEC identity",8*sp.pi*r**3*nec,r*sp.diff(b,r)-b+2*r*(r-b)*sp.diff(Phi,r))
th={b:r0,sp.diff(b,r):beta}
ck("throat NEC",(nec.subs(th)).subs(r,r0),(beta-1)/(8*sp.pi*r0**2))
assert sp.ask(sp.Q.negative(((beta-1)/(8*sp.pi*r0**2)).subs(beta,sp.Rational(1,2)))) is True
checks.append("flare-out negative NEC")
flare=(b-r*sp.diff(b,r))/(2*b**2)
ck("flare-out embedding",flare.subs(th).subs(r,r0),(1-beta)/(2*r0))
ex=r0**2/r
rhoex=sp.simplify(rho.subs(b,ex).doit())
prex=sp.simplify(pr.subs({b:ex,sp.diff(Phi,r):0}))
ck("example density",rhoex,-r0**2/(8*sp.pi*r**4))
ck("example pressure",prex,-r0**2/(8*sp.pi*r**4))
ck("example radial NEC",rhoex+prex,-r0**2/(4*sp.pi*r**4))
ck("example throat shape",ex.subs(r,r0),r0)
ck("example throat derivative",sp.diff(ex,r).subs(r,r0),-1)
ell=sp.sqrt(r*r-r0*r0)
ck("proper-distance derivative squared",sp.diff(ell,r)**2,r**2/(r*r-r0*r0))
l=sp.symbols("ell",real=True); rl=sp.sqrt(l*l+r0*r0)
ck("regular minimum",rl.subs(l,0),r0)
ck("first derivative at throat",sp.diff(rl,l).subs(l,0))
ck("second derivative at throat",sp.diff(rl,l,2).subs(l,0),1/r0)
L=sp.symbols("L",positive=True)
ck("finite radial null interval",sp.integrate(1,(l,-L,L)),2*L)
for i,name in enumerate(checks,1):print(f"PASS {i:02d}: {name}")
print(f"PASS: {len(checks)}/14 symbolic checks")
print("BOUNDARY: exotic NEC-violating stress-energy required; no physical wormhole demonstrated.")
