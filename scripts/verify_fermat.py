#!/usr/bin/env python3
"""Exact algebra supporting the Fermat/Inose development (SymPy, Python 3).

These checks do not prove the Shioda--Inose or transcendental-lattice theorems;
those are invoked with their hypotheses in papers/k3-modular.tex.
"""
from itertools import product
import sympy as s

a, b, c, t, z, U, V = s.symbols("a b c t z U V")
A, B, d, xq, yq, zq = s.symbols("A B d xq yq zq")
checks = []


def zero(name, expression):
    assert s.cancel(expression) == 0, (name, s.factor(expression))
    checks.append(name)


# The SL diagonal group modulo the projective grading element.
sl = [(aa, bb, gg, dd) for aa, bb, gg, dd in
      product((0, 6), (0, 4, 8), range(12), range(12))
      if (aa + bb + gg + dd) % 12 == 0]
residual = {((aa - 6 * dd) % 12, (bb - 4 * dd) % 12,
             (gg - dd) % 12) for aa, bb, gg, dd in sl}
assert len(sl) == 72
assert residual == {(6*k % 12, 4*k % 12, 2*k % 12) for k in range(6)}
for aa, bb, gg in residual:
    assert (bb - 2*gg) % 12 == 0
    assert (aa - 3*gg) % 12 == 0
    assert 6*gg % 12 == 0
checks.append("SL/J is mu_6 and U,V,t are invariant")

F = (-s.I*z**3*V)**2 + (z**2*U)**3 + z**12 + c + 2*b*z**6 + 3*a*(z**2*U)*z**4
laurent = V**2 - U**3 - 3*a*U - t - 2*b - c/t
zero("quotient Laurent equation", F/z**6 + laurent.subs(t, z**6))
quartic = yq**2*zq - 4*xq**3*zq + 3*A*xq*zq + B*zq - (d*zq**2 + 1)/2
zero("direct CD quartic Q(-a,-b,c)",
     2*t*quartic.subs({xq:U/2, yq:V/s.sqrt(2), zq:1/t, A:-a, B:-b, d:c}) - laurent)

xf, yf = s.symbols("xf yf")
weier = yf**2 - xf**3 - 3*a*t**4*xf - t**5*(t**2 + 2*b*t+c)
zero("global Weierstrass equation", weier.subs({xf:t**2*U,yf:t**3*V})/t**6-laurent)
f, g = 3*a*t**4, t**5*(t**2+2*b*t+c)
zero("Weierstrass discriminant", -16*(4*f**3+27*g**2) + 432*t**10*((t**2+2*b*t+c)**2+4*a**3*t**2))

D = (a**3-b**2+c)**2+4*a**3*b**2
sigma, pi = (c-a**3-b**2)/c, -a**3/c
zero("elliptic-pair discriminant", sigma**2-4*pi-D/c**2)
zero("Inose second invariant", pi-sigma+1-b**2/c)
X, Y, Z = -a, b, -a**3+b**2-c
zero("symmetric-product boundary", X**3+Y**2-Z-c)
zero("symmetric-product exchange discriminant", Z**2-4*X**3*Y**2-D)

J = s.symbols("J")
eu, ev = J/(J-1), J/(J-1)
zero("explicit elliptic curve has normalized invariant J", eu**3/(eu**3-ev**2)-J)

# The standard Nikulin involution and its quotient.
zero("Nikulin involution preserves F1", laurent.subs({t:c/t,V:-V}, simultaneous=True)-laurent)
r, W = s.symbols("r W")
kum_eq = W**2-(r**2-4*c)*(U**3+3*a*U+r+2*b)
zero("Nikulin invariant quotient equation", kum_eq.subs({r:t+c/t, W:(t-c/t)*V})-(t-c/t)**2*laurent)

# Normalize every F^(n) using a common root c=r0^12.
r0, tau, un, vn, alpha, beta = s.symbols("r0 tau un vn alpha beta")
for n in range(1, 7):
    # Avoid fractional exponents: raise the coordinate substitution to its n-th power.
    zero(f"F({n}) coefficient normalization",
         (V**2-U**3-3*a*U-r0**6*(tau**n+tau**(-n))-2*b).subs(
             {U:r0**2*un,V:r0**3*vn,a:-alpha*r0**4,b:-beta*r0**6})/r0**6
         - (vn**2-un**3+3*alpha*un-tau**n-tau**(-n)+2*beta))

# A rational two-isogeny from a point of order two.
es, et, ex, ey = s.symbols("es et ex ey")
ex2 = ex + es + et/ex
emy = ey*(1-et/ex**2)
isog_eq = emy**2-ex2**3+2*es*ex2**2-(es**2-4*et)*ex2
zero("explicit degree-2 isogeny equation", isog_eq.subs(ey**2,ex**3+es*ex**2+et*ex))
zero("two-isogeny kernel involution: x-coordinate", ex2.subs(ex,et/ex)-ex2)
zero("two-isogeny kernel involution: y-coordinate", emy.subs({ex:et/ex,ey:-et*ey/ex**2},simultaneous=True)-emy)

# Degree-2 modular correspondence, in the usual j convention j(i)=1728.
jx, jy, h, q = s.symbols("jx jy h q")
Phi2 = (jx**3+jy**3-jx**2*jy**2+1488*jx*jy*(jx+jy)
        -162000*(jx**2+jy**2)+40773375*jx*jy
        +8748000000*(jx+jy)-157464000000000)
j1, j2 = (q+256)**3/q**2, (q+16)**3/q
zero("classical Phi_2 parametrization", Phi2.subs({jx:j1,jy:j2}))
zero("Fricke involution exchanges j-values", j1.subs(q,4096/q)-j2)
ph = (h+272)**3/1728**2
qh = (h-520)**2*(h+128)/1728**2
sh = (h**2+49*h-6656)/1728
zero("Fricke-coordinate product", ph.subs(h,q+4096/q)-j1*j2/1728**2)
zero("Fricke-coordinate shifted product", qh.subs(h,q+4096/q)-(j1-1728)*(j2-1728)/1728**2)
zero("Fricke-coordinate sum", sh.subs(h,q+4096/q)-(j1+j2)/1728)
zero("Fricke-coordinate exchange cover", sh**2-4*ph-(h**2-128**2)*(h+47)**2/1728**2)

P2 = (64*(a**3+b**2)**3+c*(21360*a**6-83424*a**3*b**2+5808*b**4)
      +c**2*(1792857*a**3+175692*b**2)+1771561*c**3)
zero("degree-2 isogeny locus in Fermat coefficients", P2.subs({a**3:-ph,b**2:qh,c:1}))
zero("diagonal Phi_2 factorization", Phi2.subs({jx:jx,jy:jx})+(jx-1728)*(jx-8000)*(jx+3375)**2)
zero("diagonal isogeny intersection in normalized J", P2.subs({a**3:-J**2,b**2:(J-1)**2,c:1})
     - (J-1)*(27*J-125)*(64*J+125)**2)

special = [(1,(-1,0,1)), (s.Rational(125,27),(-25,98,729)),
           (-s.Rational(125,64),(-25,189,4096))]
for jj, (aa,bb,cc) in special:
    sub={a:aa,b:bb,c:cc}
    zero(f"CM coefficient point J={jj}: sum",sigma.subs(sub)-2*jj)
    zero(f"CM coefficient point J={jj}: product",pi.subs(sub)-jj**2)
    zero(f"CM coefficient point J={jj}: Hecke equation",P2.subs(sub))

# A node of the unordered Hecke cubic: two different h-values map to one pair.
node_min = h**2+49*h+184369
sn, pn = -s.Rational(7075,64), -s.Rational(166375,4096)
zero("unordered Hecke node: sum",s.rem(sh-sn,node_min,h))
zero("unordered Hecke node: product",s.rem(ph-pn,node_min,h))
assert 1728*sn == -191025 and 1728**2*pn == -121287375
assert s.discriminant(node_min,h) == -735075
checks.append("two distinct normalization points over the unordered Hecke node")
h2 = s.symbols("h2")
det_tangents = s.diff(sh,h)*s.diff(ph,h).subs(h,h2)-s.diff(sh,h).subs(h,h2)*s.diff(ph,h)
det_reduced = s.rem(s.cancel(det_tangents.subs(h2,-49-h)),node_min,h)
zero("unordered Hecke node has distinct tangents",det_reduced+735075*(2*h+49)/1728**3)

# Integral Hodge-plane computation for E_tau x E_tau, tau^2+B0*tau+C0=0.
B0,C0=s.symbols("B0 C0")
pairing=s.Matrix([[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]])
basis=s.Matrix([[0,1],[1,0],[1,0],[-B0,-C0]])
assert basis.T*pairing*basis == s.Matrix([[2,B0],[B0,2*C0]])
checks.append("primitive CM transcendental basis and its Gram matrix")

# Explicit sections at the Fermat point; these do not assert a full MW basis.
for uu,vv in [(-z**2,z**(-3)),(-z**(-2),z**3)]:
    zero("Fermat section", vv**2-uu**3-z**6-z**(-6))

print(f"PASS: {len(checks)} exact checks")
for name in checks:
    print("  " + name)
print("Fermat discriminant:",s.factor(D))
print("Degree-2 isogeny equation:",P2)
print("Diagonal intersection:",s.factor(P2.subs({a**3:-J**2,b**2:(J-1)**2,c:1})))
