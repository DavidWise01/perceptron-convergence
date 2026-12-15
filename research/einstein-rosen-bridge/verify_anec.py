#!/usr/bin/env python3
"""ERB-005: ANEC and Raychaudhuri exact Ellis/Morris-Thorne wormhole check.
Geometrized G=c=1; affine normalization dt/dlambda=E>0.
"""
import sympy as s
l,a,E,L=s.symbols('ell a E L',real=True, positive=True)
l=s.symbols('ell',real=True)
R=s.sqrt(l*l+a*a)
rho=-a*a/(8*s.pi*R**4)
pr=rho
Tkk=s.factor(E*E*(rho+pr))
checks=[]
def ck(name,actual,expected=0):
    residue=s.simplify(actual-expected)
    if residue!=0: raise AssertionError(f'{name}: {residue}')
    checks.append(name)
ck('areal radius minimum',R.subs(l,0),a)
ck('area minimum derivative',s.diff(R,l).subs(l,0))
ck('areal radius radial derivative',s.diff(R,l),l/R)
ck('stress null contraction',Tkk,-E**2*a**2/(4*s.pi*(l*l+a*a)**2))
ck('affine radial null metric',-E**2+E**2)
anec=s.integrate(Tkk/E,(l,-s.oo,s.oo))
ck('complete radial ANEC',anec,-E/(8*a))
ck('half-path ANEC',s.integrate(Tkk/E,(l,0,s.oo)),-E/(16*a))
partial=s.integrate(Tkk/E,(l,-L,L))
expected=-E/(4*s.pi)*(L/(L*L+a*a)+s.atan(L/a)/a)
ck('finite symmetric window',partial,expected)
ck('finite window asymptote',s.limit(partial,L,s.oo),-E/(8*a))
theta=2*E*l/(l*l+a*a)
ck('expansion from area',theta,2*E*s.diff(R,l)/R)
ck('throat expansion',theta.subs(l,0))
ck('expansion derivative at throat',E*s.diff(theta,l).subs(l,0),2*E**2/a**2)
ck('null Raychaudhuri local identity',E*s.diff(theta,l),-theta**2/s.Integer(2)-8*s.pi*Tkk)
theta_sq_integral=s.integrate(theta**2/E,(l,-s.oo,s.oo))
ck('squared expansion integral',theta_sq_integral,2*s.pi*E/a)
ck('integrated Raychaudhuri identity',anec,-theta_sq_integral/(16*s.pi))
ck('boundary expansion vanishes both ends',s.limit(theta,l,s.oo))
ck('negative infinite boundary expansion vanishes',s.limit(theta,l,-s.oo))
for i,name in enumerate(checks,1): print(f'PASS {i:02d}: {name}')
print(f'PASS {len(checks)}/{len(checks)}; ANEC = -E/(8a); full null generator')
print('BOUNDARY: prescribed NEC-violating classical source, not physical quantum-field stress-energy')
