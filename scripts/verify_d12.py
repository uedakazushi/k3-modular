#!/usr/bin/env python3
"""Exact certificates for the D12 two-isogeny calculation, 2026-11-30.

Run: python scripts/verify_d12.py
Requires SymPy 1.14.0. The geometric arguments about the period-map dimension,
component groups, and Kummer criterion are written in papers/k3-modular.tex; this
script verifies their explicit algebra and finite lattice certificates.
"""
import sympy as S
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


def zero(expr, label):
    assert S.cancel(expr) == 0, label
    print("PASS:", label)


def order_at_zero(poly, variable):
    return min(mon[0] for mon, _ in S.Poly(S.expand(poly), variable).terms())


def fractional(v):
    return tuple(a % 1 for a in v)


u, p, q, x, y, a, b = S.symbols("u p q x y a b")
f = x * (x*x + a*x + b)
xi = x + a + b/x
eta = y*(1-b/x**2)
quotient = xi**3 - 2*a*xi**2 + (a*a-4*b)*xi
zero((eta**2-quotient).subs(y**2, f), "generic two-isogeny equation")
zero((b/x)+a+b/(b/x)-xi, "invariant x-coordinate")
zero((-b*y/x**2)*(1-b/(b/x)**2)-eta,
     "invariant y-coordinate")
zero(S.diff(xi, x)/(1-b/x**2)-1,
     "pullback of the relative differential")
dual_x = (xi-2*a+(a*a-4*b)/xi)/4
double_x = (x*x-b)**2/(4*f)
zero(dual_x-double_x, "dual isogeny composed with quotient is doubling")

P = 4*q*(1+u)+u*(-1+4*p*(1+u))
Q = S.expand(P*P-64*p*q*u*(1+u)**2)
A = -6*u*P
B = 576*p*q*u**3*(1+u)**2
Ap = -2*A
Bp = A*A-4*B
zero(Bp-36*u*u*Q, "quotient coefficient")
zero(Q.subs(u, -1)-1, "the I4/I2 base point is not a zero of Q")
zero(u**2*P.subs(u, 1/u)-P.xreplace({p:q, q:p}),
     "base inversion exchanges the two parameters")

xR = 24*q*u*(1+u)
yR = 24*S.sqrt(6)*q*u*u*(1+u)
zero(yR*yR-xR*(xR*xR+A*xR+B), "section R")
d = p*u-q
H = 2*(1+u)*d*d-u*(p*u+q)
x2 = 24*(1+u)**2*d*d
y2 = 24*S.sqrt(6)*(1+u)**2*d*H
slope = (3*xR*xR+2*A*xR+B)/(2*yR)
zero(slope*slope-A-2*xR-x2, "simple x-coordinate of 2R")
zero(-yR+slope*(xR-x2)-y2, "polynomial y-coordinate of 2R")
assert S.degree(x2, u) == 4 and S.degree(y2, u) == 6
assert x2.subs(u, -1) == 0 and y2.subs(u, -1) == 0
assert S.factor(x2.subs(u, 0)) == 24*q*q
assert S.LC(S.Poly(x2, u)) == 24*p*p
print("PASS: 2R is globally integral and meets the I4 node")

xRp = 6*u*u
yRp = -24*S.sqrt(6)*u*u*(1+u)*d
zero(xR+A+B/xR-xRp, "image of R: x-coordinate")
zero(yR*(1-B/xR**2)-yRp, "image of R: y-coordinate")
zero(yRp*yRp-xRp*(xRp*xRp+Ap*xRp+Bp), "section R-prime")
x2p = x2+A+24*p*q*u**3/d**2
y2p = y2*(1-B/x2**2)
zero(x2+A+B/x2-x2p, "x-coordinate of twice R-prime")
slopep = (3*xRp*xRp+2*Ap*xRp+Bp)/(2*yRp)
zero(slopep*slopep-Ap-2*xRp-x2p,
     "doubling commutes with the two-isogeny")
zero(-yRp+slopep*(xRp-x2p)-y2p,
     "doubling commutes in the y-coordinate")
# The only finite pole is u=q/p, of orders two and three.
numx, denx = S.fraction(S.cancel(x2p))
numy, deny = S.fraction(S.cancel(y2p/S.sqrt(6)))
assert S.degree(denx, u) == 2 and S.degree(deny, u) == 3
assert S.cancel(numx.subs(u, q/p)) != 0
assert S.cancel(numy.subs(u, q/p)) != 0
assert S.degree(numx, u)-S.degree(denx, u) == 4
assert S.degree(numy, u)-S.degree(deny, u) == 6
zero(x2p.subs(u, 0)-24*q*q, "2R-prime is smooth at u=0")
zero(S.limit(x2p/u**4, u, S.oo)-24*p*p,
     "2R-prime is smooth at u=infinity")
zero((x*(x*x+Ap*x+Bp)).subs(u, -1)-x*(x-6)**2,
     "quotient nodal fiber at u=-1")
assert xRp.subs(u, -1) == 6 and yRp.subs(u, -1) == 0
print("PASS: R-prime has odd I2 component and 2R-prime intersects O once")

Delta = S.factor(16*B*B*(A*A-4*B))
Delta_p = S.factor(16*Bp*Bp*(Ap*Ap-4*Bp))
c4 = S.factor(16*(A*A-3*B))
c4p = S.factor(16*(Ap*Ap-3*Bp))
zero(Delta_p-256*B*(A*A-4*B)**2, "quotient discriminant")
v = S.symbols("v")
for aa, bb, expected in ((A, B, 8), (Ap, Bp, 7)):
    cc = 16*(aa*aa-3*bb)
    dd = 16*bb*bb*(aa*aa-4*bb)
    assert order_at_zero(cc, u) == 2
    assert order_at_zero(dd, u) == expected
    aa_inf = S.cancel(v**4*aa.subs(u, 1/v))
    bb_inf = S.cancel(v**8*bb.subs(u, 1/v))
    assert order_at_zero(16*(aa_inf**2-3*bb_inf), v) == 2
    assert order_at_zero(16*bb_inf**2*(aa_inf**2-4*bb_inf), v) == expected
assert order_at_zero(c4.subs(u, v-1), v) == 0
assert order_at_zero(Delta.subs(u, v-1), v) == 4
assert order_at_zero(c4p.subs(u, v-1), v) == 0
assert order_at_zero(Delta_p.subs(u, v-1), v) == 2
print("PASS: c4/Delta orders for the two starred fibers and u=-1")

# An explicit integer Gram matrix, followed by the torsion gluing.
CD = 2*S.eye(6)
for i, j in ((0,1), (1,2), (2,3), (3,4), (3,5)):
    CD[i,j] = CD[j,i] = -1
CA = 2*S.eye(3)
for i, j in ((0,1), (1,2)):
    CA[i,j] = CA[j,i] = -1
# Basis: O,F,a1,...,a6,b1,...,b6,c1,c2,c3,R.
G = S.zeros(18)
G[0,0] = G[17,17] = -2
G[0,1] = G[1,0] = G[1,17] = G[17,1] = 1
G[2:8,2:8] = -CD
G[8:14,8:14] = -CD
G[14:17,14:17] = -CA
for i in (2,12,14):
    G[i,17] = G[17,i] = 1
assert G.det() == -48
T = S.zeros(18, 1)
T[0], T[1] = 1, 2
T[2:8,0] = -CD.inv()[:,5]
T[8:14,0] = -CD.inv()[:,5]
T[14:17,0] = -CA.inv()[:,1]
assert (T.T*G*T)[0] == -2
assert all(a.q == 1 for a in G*T)
# Replacing a1 by T gives the complete index-two overlattice.
basis = S.eye(18)
basis[:,2] = T
assert basis.det() == -S.Rational(1,2)
Gram = basis.T*G*basis
assert all(a.q == 1 for a in Gram)
assert all(Gram[i,i] % 2 == 0 for i in range(18))
assert Gram.det() == -12
assert [abs(a) for a in smith_normal_form(Gram, domain=ZZ).diagonal()] == [1]*16+[2,6]
print("PASS: the explicit torsion overlattice has determinant -12")

dual = Gram.inv()
g2, g6 = dual[:,6], dual[:,14]  # a5-dual and c1-dual.
assert S.ilcm(*[a.q for a in g2]) == 2
assert S.ilcm(*[a.q for a in g6]) == 6
assert (g2.T*Gram*g2)[0] == -S.Rational(13,2)
assert (g6.T*Gram*g6)[0] == -S.Rational(11,6)
assert (g2.T*Gram*g6)[0] == -2
assert len({fractional(i*g2+j*g6) for i in range(2) for j in range(6)}) == 12
print("PASS: discriminant form <-1/2> + <1/6>, with explicit generators")

U = S.Matrix([[0,1],[1,0]])
TX = S.diag(U, 2, -6)
U3 = S.diag(U,U,U)
embedding = S.zeros(6,4)
embedding[0,0] = embedding[1,1] = 1
embedding[2,2] = embedding[3,2] = 1
embedding[4,3], embedding[5,3] = 1, -3
assert embedding.T*U3*embedding == TX
assert [abs(a) for a in smith_normal_form(embedding,domain=ZZ).diagonal()] == [1]*4
complement = S.zeros(6,2)
complement[2,0], complement[3,0] = 1,-1
complement[4,1], complement[5,1] = 1,3
assert embedding.T*U3*complement == S.zeros(4,2)
assert complement.T*U3*complement == S.diag(-2,6)
assert (S.Matrix([1,1]).T*S.diag(-2,6)*S.Matrix([1,1]))[0] == 4
assert (2*TX).det() == 192
assert not any((a*a) % 3 == 2 for a in range(3))
print("PASS: primitive U^3 embedding, (1,2) polarization class, and mod-3 obstruction")

for determinant, candidates in ((12,[1,2]), (192,[1,2,4,8])):
    assert [n for n in range(1,15) if determinant % (n*n) == 0] == candidates
print("PASS: the index-square constraint excludes all odd prime divisors")
print("All D12 algebra and lattice certificates passed.")


# Principal abelian quotients, integral real multiplication, and period bases.
def _verify_principal_quotients():
    from itertools import product

    import sympy as s


    def check(label, condition):
        assert condition, label
        print("PASS:", label)


    def integral(matrix):
        return all(x.q == 1 for x in matrix)


    def alternating(coefficients):
        ans = s.zeros(4)
        for c, (i, j) in zip(coefficients, pairs):
            ans[i, j], ans[j, i] = c, -c
        return ans


    def wedge_pairing():
        ans = s.zeros(6)
        for i, ij in enumerate(pairs):
            for j, kl in enumerate(pairs):
                word = ij + kl
                if len(set(word)) == 4:
                    inversions = sum(word[a] > word[b]
                                     for a in range(4) for b in range(a + 1, 4))
                    ans[i, j] = (-1) ** inversions
        return ans


    def exterior_square(matrix):
        return s.Matrix(6, 6, lambda i, j:
                        matrix.extract(pairs[i], pairs[j]).det())


    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    G2 = wedge_pairing()
    a = s.Matrix([0, 1, 0, 0, 1, 0])
    b = s.Matrix([0, 0, 1, 3, 0, 0])
    N = s.Matrix.hstack(a, b)
    Ea, Eb = alternating(a), alternating(b)
    Eh, Ek = Ea + Eb, 3 * Ea + Eb
    J = Ea.inv() * Eb
    t = s.symbols("t")

    check("NS(A) = <-2> + <6>", N.T * G2 * N == s.diag(-2, 6))
    check("a gives a symmetric isomorphism", Ea.det() == 1)
    check("integral real multiplication", integral(J) and J * J == 3 * s.eye(4))
    check("characteristic polynomial", s.expand(J.charpoly(t).as_expr() - (t*t - 3)**2) == 0)
    check("h is rho-self-adjoint", J.T * Eh == Eh * J)
    check("h polarization determinant", Eh.det() == 4)
    check("principal quotient companion class", Eh.inv() * Ek == J)

    kernel = {tuple(w) for w in product(range(2), repeat=4)
              if all(x % 2 == 0 for x in Eh * s.Matrix(w))}
    w1, w2, w3 = (1, 1, 0, 0), (0, 0, 1, 1), (1, 1, 1, 1)
    check("four elements of K(h)", kernel == {(0, 0, 0, 0), w1, w2, w3})
    check("rho is scalar modulo 2 on K(h)", all(
        all(x % 2 == 0 for x in (J - s.eye(4)) * s.Matrix(w)) for w in kernel))
    check("ramified prime square", (s.eye(4) + J)**2 == 2 * (2*s.eye(4) + J))
    sqrt3 = s.sqrt(3)
    o_coordinates = [(1, 0), (sqrt3, 0), (0, sqrt3), (0, 1)]
    trace_pairing = s.Matrix(4, 4, lambda i, j:
        s.simplify(((o_coordinates[i][0]*o_coordinates[j][1]
                     - o_coordinates[i][1]*o_coordinates[j][0])/(2*sqrt3))
                   + ((o_coordinates[i][0]*o_coordinates[j][1]
                       - o_coordinates[i][1]*o_coordinates[j][0])/(2*sqrt3))
                   .xreplace({sqrt3: -sqrt3})))
    check("O-module trace pairing on H1", trace_pairing == Ea)

    P1, P2, P3 = s.eye(4), s.eye(4), s.eye(4)
    P1[:, 0], P2[:, 2], P3[:, 0] = (s.Matrix(w1)/2,
                                    s.Matrix(w2)/2, s.Matrix(w3)/2)
    Ps = [P1, P2, P3]
    S = s.Matrix([[1, 3], [1, 1]])  # columns h, k in the a,b basis
    check("parity sublattice and scaled Gram",
          abs(S.det()) == 2 and S.T * s.diag(-2, 6) * S / 2 == s.diag(2, -6))

    TA = s.Matrix.hstack(s.Matrix([1, 0, 0, 0, 0, 0]),
                        s.Matrix([0, 0, 0, 0, 0, 1]),
                        s.Matrix([0, 1, 0, 0, -1, 0]),
                        s.Matrix([0, 0, 1, -3, 0, 0]))
    GT = s.diag(1, 1, 2, -6)
    GT[:2, :2] = s.Matrix([[0, 1], [1, 0]])
    GB = s.diag(1, 1, -2, 6)
    GB[:2, :2] = s.Matrix([[0, 1], [1, 0]])
    check("T(A) and orthogonality", TA.T * G2 * TA == GT
          and N.T * G2 * TA == s.zeros(2, 4))

    V1 = s.Matrix([[2, 0, 0, 0], [0, 1, 0, 0],
                   [0, 0, 1, 3], [0, 0, 1, 1]])
    V2 = s.Matrix([[1, 0, 0, 0], [0, 2, 0, 0],
                   [0, 0, 1, 3], [0, 0, 1, 1]])
    V3 = s.Matrix([[2, -1, -2, 6], [0, 1, 0, 0],
                   [0, 1, 1, -3], [0, 0, 1, -1]])
    Vs = [V1, V2, V3]
    conditions = [lambda z: z[0] % 2 == 0 and (z[2] - z[3]) % 2 == 0,
                  lambda z: z[1] % 2 == 0 and (z[2] - z[3]) % 2 == 0,
                  lambda z: (z[0]-z[1]) % 2 == 0
                  and (z[0]-z[2]-z[3]) % 2 == 0]

    for i, (P, V, congruence) in enumerate(zip(Ps, Vs, conditions), 1):
        Q = P.inv()
        check(f"branch {i}: degree-2 integral lattice inclusion",
              P.det() == s.Rational(1, 2) and integral(Q))
        check(f"branch {i}: principal Riemann form",
              integral(P.T * Eh * P) and (P.T * Eh * P).det() == 1)
        check(f"branch {i}: maximal-order RM descends",
              integral(Q * J * P) and (Q * J * P)**2 == 3*s.eye(4))
        check(f"branch {i}: exact NS image modulo 2", all(
            integral(P.T * (r*Ea + n*Eb) * P) == ((r-n) % 2 == 0)
            for r, n in product(range(2), repeat=2)))
        check(f"branch {i}: exterior-square pullback has index 8",
              abs(exterior_square(Q.T).det()) == 8)
        check(f"branch {i}: T-image congruences", all(
            integral(P.T * alternating(TA * s.Matrix(z)) * P) == congruence(z)
            for z in product(range(2), repeat=4)))
        check(f"branch {i}: T-image basis index 4", abs(V.det()) == 4
              and all(congruence(list(V[:, j])) for j in range(4)))
        check(f"branch {i}: exact scaled T(B) Gram", V.T * GT * V / 2 == GB)
        check(f"branch {i}: full integral pullback for T basis", all(
            integral(P.T * alternating(TA * V[:, j]) * P) for j in range(4)))

    # A chart of the principal D=12 Humbert domain from branch 1.
    N1 = (P1.T * Eh * P1)[:2, 2:]
    R = s.diag(s.eye(2), N1.inv())
    Jstd = s.Matrix([[0, 0, 1, 0], [0, 0, 0, 1],
                     [-1, 0, 0, 0], [0, -1, 0, 0]])
    check("branch 1 symplectic normalization",
          integral(R) and R.T * P1.T * Eh * P1 * R == Jstd)
    C = (R.inv() * P1.inv() * J * P1 * R)[:2, :2]
    check("branch 1 RM in symplectic coordinates",
          R.inv() * P1.inv() * J * P1 * R == s.diag(C, C.T))
    x, y, z = s.symbols("x y z")
    Z = s.Matrix([[x, y], [y, z]])
    comm = C*Z-Z*C.T
    check("D12 Humbert plane in this chart",
          comm[0, 1] == x+6*y+6*z and comm[1, 0] == -x-6*y-6*z
          and comm[0, 0] == comm[1, 1] == 0)
    check("Humbert discriminant", 6**2 - 4*1*6 == 12)

    print("All exact D12 quotient lattice certificates passed.")


_verify_principal_quotients()
