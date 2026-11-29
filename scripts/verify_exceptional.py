"""Exact checks for the Z11/Q10 adjacency and exceptional discriminants.

The global irreducibility and multiplicity proofs are in the note.  The two
one-parameter discriminant checks below are reproducible examples, not a
substitute for those proofs.  No automorphic period theorem is proved here.
"""
from collections import Counter
from itertools import combinations, product

import sympy as s

x, y, z, a, b, p = s.symbols("x y z a b p")
t4, t6, t10, t12, t16, t18, t24 = s.symbols("t4 t6 t10 t12 t16 t18 t24")
B = t4*x**2+t10*x+t16
C = x**4+t6*x**3+t12*x**2+t18*x+t24
fQ = x*z**2+y**3+B*y+C+(a*y+b)*z
zZ = x*z+(a*y+b)/2
fZ = zZ**2+x*y**3-a**2*y**2/4+(x*B-a*b/2)*y+x*C-b**2/4
assert s.expand(fZ-x*fQ) == 0
assert s.expand(2*zZ-s.diff(fQ, z)) == 0

# Coefficients in the CMW normalizations: Q7=i*a/2, Q15=i*b/2.
T = s.symbols("T")
Q7, Q15 = s.I*a/2, s.I*b/2
cmw = T**3+Q7**2*T**2+(x**2*B+2*Q7*Q15*x)*T+x**3*C+Q15**2*x**2
eta = s.I*(x**2*z+x*(a*y+b)/2)
assert s.expand(eta**2-cmw.subs(T, x*y)+x**3*fQ) == 0
H45 = b**3+a**2*b*t16-a**3*t24
assert s.expand(Q15**3+Q7**2*Q15*t16-Q7**3*t24+s.I*H45/8) == 0
assert s.expand((-a*b/2)**2-4*(-a**2/4)*(-b**2/4)) == 0
print("PASS: birational adjacency, Hodge denominator, coefficient normalization")

# Exact restriction identities.  These use all coefficient variables;
# no full multivariate discriminant expansion is needed for the proof.
AZ = x*(x*B-a*b/2)-(-a**2/4)**2/3
GZ = x**2*(x*C-b**2/4)-(-a**2/4)*x*(x*B-a*b/2)/3+2*(-a**2/4)**3/27
AQ = x**2*B-a*b*x/2-a**4/48
GQ = x**3*C-b**2*x**2/4+a**2*x**2*B/12-a**3*b*x/24-a**6/864
assert s.expand(AZ-AQ) == s.expand(GZ-GQ) == 0
deltaQ, remainder = s.div(s.expand(4*AQ**3+27*GQ**2), x**3, x)
assert remainder == 0
assert s.expand(deltaQ.subs(x, 0)-a**3*H45/16) == 0
assert 330 == 240+2*45 and 165 == 120+45
assert -s.Rational(1, 16**2*64**3) == -s.Rational(1, 2**26)

# A nondegenerate specialization checks the normalization and sign of
# j^*R_Z=-64*a^2*R_Q and j^*D_Z=-2^(-26)*H45^2*D_Q.
special = {a: 2, b: 3, t4: 1, t6: -1, t10: 2, t12: 0,
           t16: 1, t18: -2, t24: 3}
av, azv = s.Integer(2), s.Integer(-1)
Av, Gv, Qv = [s.expand(f.subs(special)) for f in (AQ, GQ, deltaQ)]
res = s.resultant(Av, Gv, x)
RZv, RQv = res/azv**3, res/av**8
assert res != 0 and RZv == -64*av**2*RQv
DQv = s.discriminant(Qv, x)/RQv**3
DZv = s.discriminant(x*Qv, x)/RZv**3
assert DQv != 0
assert DZv == -H45.subs(special)**2*DQv/2**26

# The new factor is seen at an ordinary I4 point, away from R_Q and D_Q.
special[t24] = s.Rational(39, 8)
Ah, Gh, Qh = [s.expand(f.subs(special)) for f in (AQ, GQ, deltaQ)]
assert H45.subs(special) == Qh.subs(x, 0) == 0
assert s.diff(Qh, x).subs(x, 0) != 0
assert s.resultant(Ah, Gh, x) != 0 and s.discriminant(Qh, x) != 0
print("PASS: exact adjacency restriction, discriminant constant -2^(-26), I4 witness")

# Boundary witnesses used to exclude an extra divisor a=0.
boundary_Z = x*(4+27*x*(x**5+x+1)**2)
boundary_Q = x*(4*x**2+27*(x*(x**4+x+1)-s.Rational(1,4))**2)
for name, poly, deg in [("Z", boundary_Z, 12), ("Q", boundary_Q, 11)]:
    assert s.degree(poly, x) == deg
    assert s.gcd(poly, s.diff(poly, x)) == 1
    assert s.diff(poly, x).subs(x, 0) != 0
    print(f"PASS: square-free a=0 witness for {name}")

# Exact one-parameter checks of Disc(Delta_1)=Res(A,G)^3*D, with a=1.
for name in ["Z", "Q"]:
    if name == "Z":
        BB, CC = x**3+x+1, x**5+x+p
        AA = x*BB-s.Rational(1,3)
        GG = x**2*CC-x*BB/3+s.Rational(2,27)
        multiplicity = 2
    else:
        BB, CC = x**2+x+1, x**4+x+p
        AA = x**2*BB-x/2-s.Rational(1,48)
        GG = x**3*CC-x**2/4+x**2*BB/12-x/24-s.Rational(1,864)
        multiplicity = 3
    delta1 = s.div(4*AA**3+27*GG**2, x**multiplicity, x)
    assert delta1[1] == 0
    rr = s.Poly(s.resultant(AA, GG, x), p)
    dd = s.Poly(s.discriminant(delta1[0], x), p)
    quotient, remainder = s.div(dd, rr**3)
    assert remainder.is_zero and quotient.degree() > 0
    assert s.gcd(quotient, quotient.diff()).degree() == 0
    assert s.gcd(quotient, rr).degree() == 0
    print(f"PASS: {name} pencil resultant-cube identity, residual degree {quotient.degree()}")

# E8 roots in the standard Euclidean model; exact rational projections.
roots = []
for i, j in combinations(range(8), 2):
    for si, sj in product([-1, 1], repeat=2):
        r = s.zeros(8, 1)
        r[i], r[j] = si, sj
        roots.append(r)
for signs in product([-1, 1], repeat=8):
    if sum(v < 0 for v in signs) % 2 == 0:
        roots.append(s.Matrix([s.Rational(v, 2) for v in signs]))
assert len(roots) == 240
assert all((r.T*r)[0] == 2 for r in roots)
e = s.eye(8)
for name, K, expected, nproj, lifts in [
    ("E7", e[:, 0]-e[:, 1], {s.Integer(0): 2, s.Integer(2): 126, s.Rational(3,2): 112}, 56, 2),
    ("E6", s.Matrix.hstack(e[:, 0]-e[:, 1], e[:, 1]-e[:, 2]),
     {s.Integer(0): 6, s.Integer(2): 72, s.Rational(4,3): 162}, 54, 3),
]:
    proj = s.eye(8)-K*(K.T*K).inv()*K.T
    counts = Counter()
    minuscule = Counter()
    for r in roots:
        v = proj*r
        norm = (v.T*v)[0]
        counts[norm] += 1
        if 0 < norm < 2:
            minuscule[tuple(v)] += 1
    assert counts == expected
    assert len(minuscule) == nproj and set(minuscule.values()) == {lifts}
    print(f"PASS: E8 to {name}, {nproj} minuscule projections, {lifts} lifts each")

assert 12+(480+2)//2 == 165+2*44 == 253
assert 12+(480+6)//2 == 120+3*45 == 255
print("PASS: quasi-pullback weight identities")

# A nested A1 < A2 in E8 gives E7 > E6.  The four new A2 roots
# restrict to two opposite pairs of the same normal linear form.
alpha, beta = e[:, 0]-e[:, 1], e[:, 1]-e[:, 2]
normal = alpha+2*beta
P7 = s.eye(8)-alpha*alpha.T/2
K6 = s.Matrix.hstack(alpha, beta)
P6 = s.eye(8)-K6*(K6.T*K6).inv()*K6.T
assert (normal.T*normal)[0] == 6 and (normal.T*alpha)[0] == 0
assert P7*beta == P7*(alpha+beta) == normal/2
e7roots = [r for r in roots if (r.T*alpha)[0] == 0]
assert len(e7roots) == 126
assert s.gcd_list([(r.T*normal)[0] for r in e7roots]) == 2
projection_counts, mixed = Counter(), Counter()
for r in e7roots:
    pr = P6*r
    norm = (pr.T*pr)[0]
    projection_counts[norm] += 1
    if norm == s.Rational(4, 3):
        mixed[tuple(pr)] += 1
assert projection_counts == {s.Integer(2): 72, s.Rational(4, 3): 54}
assert len(mixed) == 54 and set(mixed.values()) == {1}
assert 253+2 == 255 and 44+1 == 45
print("PASS: E7 to E6 restriction and normal coefficients of weights 45 and 255")
