#!/usr/bin/env python3
"""Exact algebra checks for the toric/Hilbert/Siegel sections, 2026-11-30.

Requires Python 3 and SymPy. These are polynomial/lattice computations, not a
proof of generic Picard rank, primitive geometric embeddings, monodromy, or
period-map identification. Run from any directory: python scripts/verify_toric.py.
"""
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


def zero(expr, label):
    assert S.cancel(expr) == 0, label
    print('PASS:', label)


q1, q2, u, x, y, X, Y, s, t = S.symbols('q1 q2 u x y X Y s t')
F = q2*u*x + q1*u**2*y - u*x*y + (u+1)*x*x*y + (u+1)*x*y*y
xs = (u*u - 4*q2*u*(1+u) - 4*(X+Y*Y))/(4*(1+u)*(u+2*Y))
ys = (u+2*Y)/(2*(1+u))
a = -u*u/S.Integer(2) - 4*q1*u*u*(1+u) + 2*q2*u*(1+u)
b = -4*q1*u**3*(1+u)
c = u**4/S.Integer(16) - q1*u**4*(1+u) - q2*u**3*(1+u)/2 + q2*q2*u*u*(1+u)**2
quartic = X*X - Y**4 - a*Y*Y - b*Y - c
zero(F.subs({x: xs, y: ys}) - quartic/(2*(2*Y+u)*(u+1)**2),
     'corrected cubic-to-quartic transformation')
S0, T0 = S.symbols('S0 T0')
ys2 = (T0-b/4)/(2*S0+a/3)
xs2 = 2*S0-a/6-ys2**2
P = 4*q2*(1+u)+u*(-1+4*q1*(1+u))
W = s**3-6*u*P*s*s+576*q1*q2*u**3*(1+u)**2*s-t*t
expr = S.factor(quartic.subs({X: xs2, Y: ys2})*(2*S0+a/3))
zero(expr.subs({S0: (s-2*u*P)/24, T0: t/(24*S.sqrt(6))}) - W/1728,
     'quartic-to-Weierstrass transformation')
zero(W.subs({s: 24*q2*u*(1+u), t: 24*S.sqrt(6)*q2*u*u*(1+u)}), 'section R')
Q = P*P-64*q1*q2*u*(1+u)**2
D12 = 64*(q1+q2)**3-48*(q1+q2)**2+432*q1*q2+12*(q1+q2)-1
zero(S.discriminant(Q,u) + 2**20*q1**3*q2**3*D12, 'D12 discriminant')
m,n = S.symbols('m n')
rec = (m+n)*(2*m+2*n)*(2*m+2*n-1)
r1 = (m*m-n*n)*rec+m**3*(-4*m*m-8*n*n-12*m*n+2*m+4*n)+n**3*(4*n*n+8*m*m+12*m*n-2*n-4*m)
r2 = (m*n-2*n*n)*rec+m**3*(-2*n-4*(m-1)*n-4*n*n)+n**3*(4+14*m+12*(n-1)+12*m*m+20*m*(n-1)+8*(n-1)**2)
zero(r1, 'PF D1 coefficient identity for all indices')
zero(r2, 'PF D2 coefficient identity for all indices')
K=(1+2*(x+y))*(4*(x+y)-1)
nu=2*x*y*K
lam=-y*y*(16*(x+y)**2+28*x-8*y+1)
mu=-x*x*(16*(x+y)**2-8*x+28*y+1)
zero(lam*mu-nu*nu-3*x*x*y*y*D12.subs({q1:x,q2:y}), 'PF principal-symbol discriminant')

# The two rank-18 chain blocks and the two hyperplane classes in D21.
G=S.zeros(18)
for i in range(16): G[i,i]=-2
for off in (0,8):
    for i in range(7): G[off+i,off+i+1]=G[off+i+1,off+i]=1
for i,j in ((2,16),(5,17),(10,16),(13,17)): G[i,j]=G[j,i]=1
G[16,16]=G[17,17]=6
G[16,17]=G[17,16]=15
assert G.det()==-3**7*7
assert list(smith_normal_form(G,domain=ZZ).diagonal())==[1]*14+[3,3,9,189]
print('PASS: D21 determinant and Smith normal form')
M=S.Matrix([[1,-1,1,0],[-1,1,0,1],[1,0,1,-1],[0,1,-1,1]])
assert M.det()==-3
print('PASS: D21 quotient monomial map degree 3')

# D10+E6: truncated binomial construction versus exact discriminants.
a1,a2,a3=S.symbols('a1 a2 a3')
AA=1+a1*s+a2*s*s+a3*s**3
BB=S.series(AA**S.Rational(3,2),s,0,6).removeO()
HH=S.cancel((BB*BB-AA**3)/s**6).expand()
assert S.Poly(HH,s).degree()==4
h0=-(7*a1**6-60*a1**4*a2+96*a1**3*a3+144*a1*a1*a2*a2-384*a1*a2*a3-64*a2**3+384*a3*a3)/512
h4=S.Rational(9,2**16)*(a1*a1-4*a2)**2*(a1**3-4*a1*a2+16*a3)**2
zero(HH.coeff(s,0)-h0,'D10E6 h0')
zero(HH.coeff(s,4)-h4,'D10E6 h4')
L3=a1**3-4*a1*a2+8*a3
L4=7*a1**3-36*a1*a2+144*a3
psi=S.cancel(2**24*S.resultant(AA,BB,s)/L3)
assert S.denom(psi)==1
zero(S.discriminant(HH,s)+S.Rational(27,2**71)*L3**3*L4*psi**3,
     'D10E6 discriminant distinguished from resultant')
zero(psi.subs(a1,0)-12288*a2**6-262144*a3**4, 'D10E6 Psi specialization')

# Genus-two normalized discriminant polynomial.
A,B,C,D=S.symbols('A B C D')
p=4*(A*x+C)**3+27*x*(x*x+B*x+D)**2
R=A*A*D+C*C-A*B*C
delta=(11664*D**5-5832*B**2*D**4+864*A**3*D**4+16200*A*C*C*D**3
 -2592*A*A*B*C*D**3+729*B**4*D**3+216*A**3*B*B*D**3+16*A**6*D**3
 -13500*B*C**3*D*D-5670*A*B*B*C*C*D*D+888*A**4*C*C*D*D
 +4125*A*A*C**4*D+6075*B**3*C**3*D-3420*A**3*B*C**3*D
 +729*A*B**4*C*C*D+216*A**4*B*B*C*C*D+16*A**7*C*C*D
 +3125*C**6-5625*A*B*C**5+2700*A*A*B*B*C**4+16*A**5*C**4
 -729*B**5*C**3-216*A**3*B**3*C**3-16*A**6*B*C**3)
zero(S.discriminant(p,x)-136048896*R**3*delta,'Siegel R20^3 delta60 factorization')
for monom, coeff in S.Poly(delta,A,B,C,D).terms():
    assert sum(i*j for i,j in zip(monom,(4,6,10,12)))==60
print('PASS: delta60 weighted homogeneity')

# Two presentations and the necessary quotient in the first one.
z,w,Z,W,t2,t4,t6,t10=S.symbols('z w Z W t2 t4 t6 t10')
Fq=x*x+y**3+(t4*W**4*Z**4+Z**5)*y+t10*W**10*Z**5+t6*W**6*Z**6+t2*W**2*Z**7
Fn=X*X+Y**3+(t4*W**4*Z**4+t10*Z**5)*Y+W**10*Z**5+t6*W**6*Z**6+t2*t10*W**2*Z**7
zero(Fq.subs({x:t10**3*X,y:t10**2*Y,Z:t10*Z})-t10**6*Fn,'first quotient-to-CD scaling')
F2=x*x*z+z**5*y+y**3+t2*z**6*w*w+t4*y*z*z*w**4+t6*z**3*w**6+t10*w**10
zero(F2.subs({x:X/(t10**4*Z**7),y:Y/(t10**3*Z**5),z:1/(t10*Z),w:W/(t10*Z)})*t10**9*Z**15-Fn,
     'second model-to-CD rational transformation')

# Elementary symmetric polynomial branch identity.
x1,x2,x3=S.symbols('x1 x2 x3')
roots=[x1,x2,x3,-x1-x2-x3]
e2,e3,e4=(S.symmetric_poly(i,*roots) for i in (2,3,4))
vd=S.prod(roots[i]-roots[j] for i in range(4) for j in range(i+1,4))
zero(27*vd*vd-4*(e2*e2+12*e4)**3+(27*e3*e3+2*e2**3-72*e2*e4)**2,
     'S4 Vandermonde discriminant identity')
print('All exact algebra checks passed. Geometric gaps remain as stated in the note.')
