#!/usr/bin/env python3
"""Exact checks for the ADE/slice/toric sections (SymPy, characteristic zero)."""
import sympy as s
x, X = s.symbols('x X')
a = s.symbols('a0:6')
c = s.symbols('c0:9')
A = sum(a[i]*x**(5-i) for i in range(6))
B = sum(c[i]*x**(8-i) for i in range(9))

def normalize(poly, scale, shift, exponent):
    return s.Poly(s.expand(scale**exponent * poly.subs(x,(X-shift)/scale)),X)

# Entire coefficient lists are encoded, not a sample of numerical fibers.
for name, Ap, Bp, scale, shift, eA, eB, degA, degB in [
 ('E12', A.subs(a[0],0), B.subs(c[0],0), c[1], c[2]/7, 4,6,4,7),
 ('E13', A, B.subs(c[0],0), a[0], a[1]/5, 4,6,5,7),
 ('E14', A, B, c[0]**2, c[0]*c[1]/8,5,s.Rational(15,2),5,8),
]:
    if name=='E14':
        AN=s.Poly(s.expand(c[0]**10*Ap.subs(x,(X-shift)/scale)),X)
        BN=s.Poly(s.expand(c[0]**15*Bp.subs(x,(X-shift)/scale)),X)
        divisorA, divisorB=c[0]**10,c[0]**15
    else:
        AN=normalize(Ap,scale,shift,eA); BN=normalize(Bp,scale,shift,eB)
        divisorA, divisorB=scale**eA,scale**eB
    assert s.cancel(AN.as_expr().subs(X,scale*x+shift)/divisorA-Ap)==0
    assert s.cancel(BN.as_expr().subs(X,scale*x+shift)/divisorB-Bp)==0
    assert AN.degree()==degA and BN.degree()==degB
    if name=='E12':
        assert BN.coeff_monomial(X**7)==1 and BN.coeff_monomial(X**6)==0
        assert s.expand(BN.coeff_monomial(X**5)-(c[1]*c[3]-3*c[2]**2/7))==0
    elif name=='E13':
        assert AN.coeff_monomial(X**5)==1 and AN.coeff_monomial(X**4)==0
    else:
        assert BN.coeff_monomial(X**8)==1 and BN.coeff_monomial(X**7)==0
        assert s.expand(AN.coeff_monomial(X**4)-c[0]*(8*a[1]*c[0]-5*a[0]*c[1])/8)==0
    print(name, 'full normalization: all coefficients verified')

alpha,beta,p=s.symbols('alpha beta p',nonzero=True)
u=s.symbols('u1:5'); v=s.symbols('v0:6')
AA=beta*x**5+p*x**4+sum(u[j-1]*x**(4-j) for j in range(1,5))
BB=alpha**2*beta**2*x**8+(1+s.Rational(8,5)*p*alpha**2*beta)*x**7+s.Rational(28,25)*p**2*alpha**2*x**6+sum(v[k]*x**(5-k) for k in range(6))
scale=alpha*beta
A2=s.expand(scale**4*AA.subs(x,x/scale))
B2=s.expand(scale**6*BB.subs(x,x/scale))
h=1/(8*alpha*beta)+p*alpha/5
Ar=s.Poly(s.expand(A2.subs(x,X-h)),X)
Br=s.Poly(s.expand(B2.subs(x,X-h)),X)
r1=Ar.coeff_monomial(X**5); r4=Ar.coeff_monomial(X**4); r6=Br.coeff_monomial(X**6)
assert s.cancel(r1-1/alpha)==0
assert s.cancel(r4+5/(8*alpha**2*beta))==0
assert s.cancel(r6+7*p/(5*beta)+7/(16*alpha**2*beta**2))==0
assert Br.coeff_monomial(X**8)==1 and Br.coeff_monomial(X**7)==0
assert s.cancel(-5*r1**2/(8*r4)-beta)==0
assert s.cancel(r4/2+25*r1**2*r6/(56*r4)-p)==0
print('simultaneous slice: exact forward identity and low-weight inverse verified')

av,bv,cv,sv=s.symbols('av bv cv sv')
res=s.factor(s.resultant(sv**2+av, cv-(bv+av*sv)**2,sv))
E=(av**3-bv**2+cv)**2+4*av**3*bv**2
assert s.expand(res-E)==0
print('U+E8+E8 affine discriminant resultant verified')

xx,yy,zz=s.symbols('xx yy zz')
f=xx**2*zz+zz**5*yy+yy**3
G=s.groebner([s.diff(f,t) for t in (xx,yy,zz)],xx,yy,zz,order='lex')
basis=[zz**i for i in range(10)]+[yy*zz**i for i in range(5)]+[xx,xx*yy]
assert len(basis)==17
LM=[p.LM(order=G.order).exponents for p in G.polys]
for m in basis:
    exp=s.Poly(m,xx,yy,zz).monoms()[0]
    assert not any(all(a<=b for a,b in zip(lm,exp)) for lm in LM)
# The stated set equals the complete standard monomial set.
std=[]
for i in range(4):
 for j in range(4):
  for k in range(12):
   if not any(all(a<=b for a,b in zip(lm,(i,j,k))) for lm in LM):std.append(xx**i*yy**j*zz**k)
assert set(std)==set(basis)
print('second transpose Jacobi ring: 17 standard monomials verified')
print('All ADE-section exact checks passed.')
