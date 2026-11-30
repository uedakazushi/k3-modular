#!/usr/bin/env python3
"""Exact certificates for D12 isogenies and quaternionic periods, 2026-11-30 / v2.0.

Run: python scripts/verify_d12.py
Requires SymPy 1.14.0. The geometric arguments about the period-map dimension,
component groups, and Kummer criterion are written in papers/quaternionic-k3.tex;
Richelot kernels and relative descent are in papers/richelot-descent.tex. This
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


def verify_d12_nikulin_cover():
    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


    CHECKS = []


    def check(name, condition):
        if not condition:
            raise AssertionError(name)
        CHECKS.append(name)
        print(f"PASS {name}")


    def zero(expr):
        return sp.cancel(expr) == 0


    def rank2(rows):
        rows = [set(row) for row in rows]
        pivots = []
        for row in rows:
            for pivot, basis_row in pivots:
                if pivot in row:
                    row.symmetric_difference_update(basis_row)
            if row:
                pivots.append((min(row, key=str), row))
        return len(pivots)


    def main():
        u, t, xi, v, z = sp.symbols("u t xi v z")
        a, b, alpha, beta = sp.symbols("a b alpha beta")
        P = 4 * (1 + u) * (a * u + b) - u
        Q = sp.expand(P**2 - 64*a*b*u*(1+u)**2)

        check("P and Q at the distinguished fibers", (
            P.subs(u, -1) == 1
            and Q.subs(u, -1) == 1
            and Q.subs(u, 0) == 16*b**2
            and sp.Poly(Q, u).LC() == 16*a**2
            and zero(sp.diff(Q, u).subs(u, -1)
                     - 2*sp.diff(P, u).subs(u, -1))))

        new_xi = (u+1)*v-1
        check("two-conic birational change", zero(
            u*new_xi*((new_xi+P)**2-64*a*b*u*(1+u)**2)
            -(u+1)**2*u*((u+1)*v-1)
            *((v+4*a*u+4*b-1)**2-64*a*b*u)))
        check("inverse and Hodge Jacobian", (
            zero((new_xi+1)/(u+1)-v)
            and sp.diff(new_xi, v) == u+1))

        c4 = 16*(4*P**2-3*Q)
        delta = 16*Q**2*((2*P)**2-4*Q)
        check("rational elliptic discriminant and c4", (
            zero(delta-4096*a*b*u*(1+u)**2*Q**2)
            and zero(c4-16*(P**2+192*a*b*u*(1+u)**2))
            and sp.degree(delta, u) == 11))
        check("ramified discriminant degree and twelve I2 orders", (
            sp.degree(delta.subs(u, t**2), t) == 22
            and sp.degree(Q.subs(u, t**2), t) == 8))

        Pab = P.subs({a: alpha**2, b: beta**2})
        Qab = Q.subs({a: alpha**2, b: beta**2})
        ep = sp.expand(t**2-4*(1+t**2)*(alpha*t-beta)**2)
        em = sp.expand(t**2-4*(1+t**2)*(alpha*t+beta)**2)
        check("split roots and Nikulin cover identity", (
            zero(ep+em+2*Pab.subs(u, t**2))
            and zero(ep*em-Qab.subs(u, t**2))
            and zero(ep.subs(t, -t)-em)))
        conic_v = 1-4*beta**2-4*alpha**2*t**2+8*alpha*beta*t
        check("C2 parametrization and C1 restriction", (
            zero((conic_v+4*alpha**2*t**2+4*beta**2-1)**2
                 -64*alpha**2*beta**2*t**2)
            and zero((t**2+1)*conic_v-1-ep)))
        sx = t**2
        sy = 4*t*(1+t**2)*(beta**2-alpha**2*t**2)
        check("fourth visible section S", zero(
            sy**2-sx*(sx-ep)*(sx-em)))

        # Verify the pair-section identity conditional on A dividing Q.
        s, p = sp.symbols("s p")
        A = u**2-s*u+p
        B, remainder = sp.div(Q, A, u)
        am = A.subs(u, -1)
        c = -1/am
        D = c*c*A+2*c*P+B-(c+4*a)**2*(u+1)**2
        rm = remainder.subs(u, -1)
        rpm = sp.diff(remainder, u).subs(u, -1)
        apm = sp.diff(A, u).subs(u, -1)
        check("pair-section identity modulo the factor condition", zero(
            D + rm/am + (rpm/am-rm*apm/am**2)*(u+1)))

        # Exact general formulas for the half-sections.  Error terms are
        # displayed as explicit multiples of e_+(z), so no generic root is
        # approximated or treated as an unconstrained independent variable.
        ez = ep.subs(t, z)
        for eps in [1, -1]:
            j = eps*sp.I
            cz = 4*alpha**2*(z+j)/(z-j)
            Hz = -em/(4*alpha**2*(t+z))
            xw = cz*(t-z)*Hz
            dz = 4*alpha*(z+j)*(alpha*z-beta)/z
            target_plus = ((cz+4*alpha**2)*(t-z)*(t-j)
                           *(t+j*beta/(alpha*z))**2)
            check(f"half-section minus factor eps={eps}", zero(
                xw-em-(cz+4*alpha**2)*(t-j)*Hz))
            check(f"half-section plus factor modulo e+(z), eps={eps}", zero(
                xw-ep-target_plus
                +2*ez*t**2*(t-j)/(z*(z-j)*(t+z))))
            check(f"half-section square root modulo e+(z), eps={eps}", zero(
                dz**2-cz+cz*ez/z**2))
            check(f"half-section y normalization, eps={eps}", zero(
                cz+4*alpha**2-8*alpha*(alpha*z-beta)*dz
                -8*alpha**2*ez/(z*(z-j))))

        # A small rational point on the root-label cover makes all four roots
        # rational.  This tests the complete section formulas over Q(i),
        # rather than their reductions at finitely many t values.
        aa = sp.Rational(-84, 1105)
        bb = sp.Rational(66, 221)
        roots = [sp.Rational(-220,21), sp.Rational(-33,56),
                 sp.Rational(4,3), sp.Rational(15,8)]
        ep0 = sp.factor(ep.subs({alpha: aa, beta: bb}))
        em0 = sp.factor(em.subs({alpha: aa, beta: bb}))
        p0 = Pab.subs({alpha: aa, beta: bb})
        q0 = Qab.subs({alpha: aa, beta: bb})
        check("exact nondegenerate rational-root input", (
            all(zero(ep0.subs(t, rr)) for rr in roots)
            and len(set(rr**2 for rr in roots)) == 4
            and sp.discriminant(q0, u) != 0))

        def on_curve(xp, yp):
            return zero(yp**2-xp*(xp-ep0)*(xp-em0))

        for ii in range(4):
            for jj in range(ii+1, 4):
                Ai = (u-roots[ii]**2)*(u-roots[jj]**2)
                ci = -1/Ai.subs(u, -1)
                # 1+r^2 is a rational square for the chosen four roots.
                di = sp.I*sp.sqrt(-ci)
                xp = ci*Ai.subs(u, t**2)
                yp = di*(ci+4*aa**2)*Ai.subs(u,t**2)*(t*t+1)
                check(f"pair section and split factor ({ii+1},{jj+1})", (
                    on_curve(xp, yp)
                    and zero(xp-ep0-(ci+4*aa**2)*(t*t+1)
                             *(t-roots[ii])*(t-roots[jj]))))

        for ii, rr in enumerate(roots):
            for eps in [1, -1]:
                j = eps*sp.I
                ci = 4*aa**2*(rr+j)/(rr-j)
                Hi = sp.prod(t+other for other in roots if other != rr)
                xp = ci*(t-rr)*Hi
                yp = 8*aa*(aa*rr-bb)*(t-j)*(t+j*bb/(aa*rr))*xp
                check(f"explicit half-section ({ii+1},{eps})", on_curve(xp, yp))

        # Universal elementary halving formula; no elliptic-curve package.
        r0, r1, r2, px = sp.symbols("r0 r1 r2 px")
        rs = [r0, r1, r2]
        es = [px-r**2 for r in rs]
        py = -r0*r1*r2
        sig1 = sum(rs)
        sig2 = r0*r1+r0*r2+r1*r2
        hx, hy = px+sig2, -py-sig1*sig2
        slope = -sig1
        check("universal halving curve identity", zero(
            hy**2-sp.prod(hx-e for e in es)))
        deriv_at_hx = sum(sp.prod(hx-es[k] for k in range(3) if k != i)
                         for i in range(3))
        check("universal halving tangent and doubling", (
            zero(deriv_at_hx-2*hy*slope)
            and zero(slope**2+sum(es)-2*hx-px)
            and zero(-hy+slope*(hx-px)-py)))

        # Component order: z1,z2,z3,z4,-z1,-z2,-z3,-z4,0,infty,i,-i.
        R_support = [{0,j,4,4+j,10,11} for j in [1,2,3]]
        V_support = {0,5,6,7,10}
        T0_support = set(range(8))
        Tp_support = {0,1,2,3,8,9,10,11}
        supports = R_support+[V_support]
        hdiag = [4-sp.Rational(len(ds),2) for ds in supports]
        G = sp.eye(4)
        G[3,3] = sp.Rational(3,2)
        for i in range(3):
            G[i,3] = G[3,i] = sp.Rational(1,2)
        check("fiber contributions and visible height Gram", (
            hdiag == [1,1,1,sp.Rational(3,2)]
            and all(len(R_support[i]&R_support[j]) == 4
                    for i in range(3) for j in range(i))
            and all(len(ds&V_support) == 3 for ds in R_support)
            and G.det() == sp.Rational(3,4)))

        # Descent parity vectors are valuations of (x, x-e_+) modulo 2.
        R_delta = []
        for j in [1,2,3]:
            R_delta.append({(0,k) for k in [0,j,4,4+j]}
                           | {(1,k) for k in [0,j,10,11]})
        S_delta = {(1,10),(1,11)}
        T0_delta = {(0,k) for k in range(8)}|{(1,k) for k in range(4)}
        Tp_delta = {(0,k) for k in range(4)}|{(1,k) for k in [0,1,2,3,8,10,11]}
        V_delta = {(0,k) for k in [0,5,6,7]}|{(1,0),(1,10)}
        half_relation = set()
        for row in R_delta+[S_delta,T0_delta]:
            half_relation.symmetric_difference_update(row)
        check("half-sum descent relation", not half_relation)
        check("six descent classes have rank six", (
            rank2(R_delta+[V_delta,T0_delta,Tp_delta]) == 6))
        check("height denominator leaves only indices one or two", (
            [m for m in range(1,13) if 12 % (m*m) == 0] == [1,2]))

        # NS presentation from O,F,12 fiber components,R1,R2,R3,V.
        # All four sections are oriented so that off-diagonal intersections
        # are zero; the geometric proof of this orientation is in the TeX.
        N = sp.zeros(18)
        N[0,0] = -2
        N[0,1] = N[1,0] = 1
        for j in range(12):
            N[2+j,2+j] = -2
        for j, ds in enumerate(supports):
            k = 14+j
            N[k,k] = -2
            N[1,k] = N[k,1] = 1
            for vtx in ds:
                N[k,vtx+2] = N[vtx+2,k] = 1
        check("unextended NS determinant", N.det() == -3072)
        torsion_vectors = []
        for ds in [T0_support,Tp_support]:
            vv = sp.zeros(18,1)
            vv[0], vv[1] = 1,2
            for j in ds:
                vv[j+2] = -sp.Rational(1,2)
            torsion_vectors.append(vv)
        doubled = (2*sp.eye(18).row_join(sp.Matrix.hstack(*torsion_vectors)))
        doubled = doubled.applyfunc(sp.Integer)
        change = hermite_normal_form(doubled)/2
        full = change.T*N*change
        check("torsion overlattice is integral and even", (
            all(entry.q == 1 for entry in full)
            and all(full[j,j] % 2 == 0 for j in range(18))
            and change.det() == sp.Rational(1,4)))
        smith = smith_normal_form(full, domain=sp.ZZ)
        invariants = [abs(smith[i,i]) for i in range(18)]
        check("full NS determinant and discriminant group", (
            full.det() == -192
            and invariants == [1]*14+[2,2,4,12]))
        check("transcendental pullback index", sp.sqrt(sp.Rational(2**4*192,192)) == 4)

        # Short non-Kummer certificate, independent of the HNF choice.
        witness_support = {8,0,5,6,7}
        w = sp.zeros(18,1)
        for j in witness_support:
            w[j+2] = sp.Rational(1,2)
        check("non-Kummer witness component overlaps", (
            [len(witness_support&ds) for ds in supports] == [2,2,2,4]
            and [len(witness_support&ds) for ds in [T0_support,Tp_support]] == [4,2]))
        check("non-Kummer witness belongs to the full dual", (
            all(entry.q == 1 for entry in (w.T*N*change))
            and all(entry.q == 1 for entry in change.inv()*(2*w))))
        check("order-two discriminant value is three-halves", (
            (w.T*N*w)[0] == -sp.Rational(5,2)
            and (w.T*N*w)[0] % 2 == sp.Rational(3,2)
            and any(entry.q > 1 for entry in change.inv()*w)))

        print(f"\nAll {len(CHECKS)} exact check groups passed.")
        print("NS Smith invariants:", invariants)
        print("NS discriminant value of the order-two witness: 3/2 mod 2Z")


    main()


verify_d12_nikulin_cover()


def verify_d12_quartic_candidate():
    import sympy as sp


    def main():
        u,r,a,b,xi = sp.symbols("u r a b xi")
        d = r-1
        H = 4*(a+b)+d
        P = 4*(1+u)*(a*u+b)-u
        F = sp.expand((4*a*u*u+H*u+4*b)**2-64*a*b*u*(u+1)**2)
        checks = []

        def check(name, condition):
            if not condition:
                raise AssertionError(name)
            checks.append(name)
            print("PASS",name)

        def zero(value):
            return sp.expand(value) == 0

        check("quartic coefficient change and inverse", (
            zero(P+r*u-(4*a*u*u+H*u+4*b))
            and sp.cancel((u*r)/u-r) == 0))
        check("quartic double-cover equation", zero(
            u*(u*r)*((u*r+P)**2-64*a*b*u*(u+1)**2)-u*u*r*F))
        check("Hodge-form Jacobian", sp.diff(u*r,r) == u)

        A4,A3,A2,A1,A0 = sp.Poly(F,u).all_coeffs()
        I = sp.expand(12*A4*A0-3*A3*A1+A2*A2)
        J = sp.expand(72*A4*A2*A0+9*A3*A2*A1-27*A4*A1*A1
                      -27*A3*A3*A0-2*A2**3)
        disc = sp.discriminant(F,u)
        claimed_disc = 2**20*a**3*b**3*d**3*(H**3-432*a*b*d)
        check("quartic I invariant", zero(I-H*(H**3-384*a*b*d)))
        check("quartic J invariant", zero(
            J+2*(H**6-576*a*b*d*H**3+55296*a*a*b*b*d*d)))
        check("quartic discriminant", zero(disc-claimed_disc))
        check("binary quartic normalization", zero(4*I**3-J**2-27*disc))
        check("nonempty smooth generic fiber", (
            A4 == 16*a*a and sp.Poly(disc,r).LC() != 0
            and disc.subs({a:1,b:2,r:3}) != 0))

        # Tate a1=H,a3=16abd; a2=a4=a6=0.
        K = 16*a*b*d
        b2,b4,b6,b8 = H*H,H*K,K*K,sp.Integer(0)
        c4 = b2*b2-24*b4
        c6 = -b2**3+36*b2*b4-216*b6
        delta = -b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6
        check("Tate c4 and c6", zero(c4-I) and zero(c6-J/2))
        check("Tate discriminant scaling", (
            zero(delta-2**12*a**3*b**3*d**3*(H**3-432*a*b*d))
            and zero(256*delta-disc)))
        check("Tate discriminant identity", zero(c4**3-c6**2-1728*delta))
        x,y = sp.symbols("x y")
        tate = y*y+H*x*y+K*y-x**3
        check("Tate flex at (0,0)", (
            tate.subs({x:0,y:0}) == 0
            and sp.diff(tate,x).subs({x:0,y:0}) == 0
            and sp.diff(tate,y).subs({x:0,y:0}) == K
            and tate.subs(y,0) == -x**3))

        coeffs = [r*value for value in (A4,A3,A2,A1,A0)]
        B4,B3,B2,B1,B0 = coeffs
        Ir = 12*B4*B0-3*B3*B1+B2*B2
        Jr = (72*B4*B2*B0+9*B3*B2*B1-27*B4*B1*B1
              -27*B3*B3*B0-2*B2**3)
        check("the actual r-twist has scaled invariants", (
            zero(Ir-r*r*I) and zero(Jr-r**3*J)
            and zero(sp.discriminant(r*F,u)-r**6*disc)))
        print(f"\nAll {len(checks)} exact candidate check groups passed.")
    main()


if __name__ == "__main__":
    verify_d12_quartic_candidate()


def verify_d12_integral_transcendental():
    """D12: exact selection among all 35 integral transcendental candidates.

    Python 3.10+, SymPy 1.13+.  Run: python scripts/verify_d12.py

    The NS input is the fully saturated component/section presentation already
    proved in the research note.  This script computes its order-two quadratic
    form, enumerates every 2-plane of F_2^4, and checks explicit integral
    isometries and push/pull matrices.  No lattice genus uniqueness theorem,
    floating-point comparison, or finite-field specialization is used.
    """
    from collections import Counter
    from itertools import product

    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


    CHECKS = []


    def check(name, condition):
        if not condition:
            raise AssertionError(name)
        CHECKS.append(name)
        print("PASS", name)


    def integral(matrix):
        return all(value.q == 1 for value in matrix)


    def smith(matrix):
        diagonal = smith_normal_form(matrix, domain=sp.ZZ)
        return tuple(abs(diagonal[j,j]) for j in range(matrix.rows))


    def bit_vector(mask, length=4):
        return sp.Matrix([(mask >> j) & 1 for j in range(length)])


    def quadratic_count(gram):
        """For a rank-four even matrix divisible by 2, all A[2] are v/2."""
        assert gram.shape == (4,4)
        assert all(value % 2 == 0 for value in gram)
        count = Counter()
        for mask in range(16):
            v = bit_vector(mask)
            count[(v.T*gram*v)[0]/4 % 2] += 1
        return tuple(count.get(q,0) for q in [0,sp.Rational(1,2),1,sp.Rational(3,2)])


    def ns_input():
        """Return N0 Gram, basis change for full NS, and fiber support sets.

        N0 basis: O,F,D_z1,...,D_z4,D_-z1,...,D_-z4,D_0,D_inf,D_i,D_-i,
                  R12,R13,R14,V.
        Full NS adds the two torsion vectors O+2F-(1/2)*support.
        """
        N = sp.zeros(18)
        N[0,0] = -2
        N[0,1] = N[1,0] = 1
        for j in range(12):
            N[j+2,j+2] = -2
        R = [{0,j,4,4+j,10,11} for j in [1,2,3]]
        supports = R+[{0,5,6,7,10}]
        for j, support in enumerate(supports):
            idx = 14+j
            N[idx,idx] = -2
            N[1,idx] = N[idx,1] = 1
            for v in support:
                N[idx,v+2] = N[v+2,idx] = 1
        C0 = set(range(8))
        Cp = {0,1,2,3,8,9,10,11}
        torsion = []
        for support in [C0,Cp]:
            v = sp.zeros(18,1)
            v[0],v[1] = 1,2
            for j in support:
                v[j+2] = -sp.Rational(1,2)
            torsion.append(v)
        twice = 2*sp.eye(18).row_join(sp.Matrix.hstack(*torsion))
        change = hermite_normal_form(twice.applyfunc(sp.Integer))/2
        return N,change,C0,Cp


    def main():
        N0,change,C0,Cp = ns_input()
        N = change.T*N0*change
        check("NS input is integral, even and saturated as presented", (
            integral(N) and all(N[j,j] % 2 == 0 for j in range(18))
            and change.det() == sp.Rational(1,4)
            and N.det() == -192))
        check("known NS Smith form", smith(N) == (1,)*14+(2,2,4,12))

        # Four short representatives of the whole order-two discriminant group.
        supports = [{0,1,4,5},{0,2,4,6},{1,2,3,4,8},{1,2,3,4,9}]
        columns = []
        for support in supports:
            v = sp.zeros(18,1)
            for j in support:
                v[j+2] = sp.Rational(1,2)
            columns.append(v)
        W = sp.Matrix.hstack(*columns)
        C = change.inv()*W
        check("four half-component classes lie in NS dual", integral(W.T*N0*change))
        check("their doubles belong to NS", integral(2*C))
        pairing = W.T*N0*W
        expected = sp.Matrix([
            [-2,-1,-1,-1],[-1,-2,-1,-1],
            [-1,-1,-sp.Rational(5,2),-2],[-1,-1,-2,-sp.Rational(5,2)]])
        check("short order-two quadratic-form certificate", pairing == expected)
        classes = set()
        ns_counts = Counter()
        t_counts = Counter()
        for mask in range(16):
            v = bit_vector(mask)
            classes.add(tuple(x % 1 for x in C*v))
            q = (v.T*pairing*v)[0] % 2
            check_value = -sp.Rational(v[2]+v[3],2) % 2
            assert q == check_value
            ns_counts[q] += 1
            t_counts[-q % 2] += 1
        check("sixteen distinct classes exhaust NS order-two part", len(classes) == 16)
        target_count = tuple(t_counts.get(q,0) for q in
                             [0,sp.Rational(1,2),1,sp.Rational(3,2)])
        check("transcendental order-two value distribution", target_count == (4,8,4,0))

        # All 35 two-dimensional subspaces, represented by their three nonzero
        # vectors.  Bits 1,2,4,8 denote e,f,p,k, respectively.
        G = sp.Matrix([[0,1,0,0],[1,0,0,0],[0,0,2,0],[0,0,0,-6]])
        planes = sorted({tuple(sorted((u,v,u^v)))
                         for u in range(1,16) for v in range(u+1,16)})
        check("all two-planes are enumerated without duplication", len(planes) == 35)
        types = Counter()
        seven = []
        matches = []
        matrices = {}
        for plane in planes:
            generators = sp.Matrix.hstack(bit_vector(plane[0]),bit_vector(plane[1]))
            basis = hermite_normal_form((2*sp.eye(4)).row_join(generators))
            gram = basis.T*G*basis
            assert basis.det() == 4 and integral(basis.inv()*2)
            assert gram.det() == 192
            snf = smith(gram)
            types[snf] += 1
            matrices[plane] = basis,gram
            if snf == (2,2,4,12):
                spectrum = quadratic_count(gram)
                seven.append((plane,spectrum))
                if spectrum == target_count:
                    matches.append(plane)
        check("Smith-type distribution of all 35 candidates", types == Counter({
            (1,1,8,24):16,(2,2,2,24):12,(2,2,4,12):7}))
        check("seven remaining candidates split into three quadratic types", (
            Counter(spectrum for _,spectrum in seven)
            == Counter({(8,0,8,0):3,(4,4,4,4):3,(4,8,4,0):1})))
        check("exactly the radical plane matches the NS input", matches == [(4,8,12)])
        basis,H = matrices[matches[0]]
        check("selected integral basis is canonical", basis == sp.diag(2,2,1,1))
        check("selected Gram is U(4) plus <2> plus <-6>", H == sp.Matrix([
            [0,4,0,0],[4,0,0,0],[0,0,2,0],[0,0,0,-6]]))

        # Independently verify the structural enumeration used in the proof.
        e,f,p,k = [sp.eye(4)[:,j] for j in range(4)]
        projection_one = set()
        for r,s in [(p,k),(k,p),(p+k,p)]:
            for u,up in [(e,f),(f,e),(e+f,f)]:
                for eps in [0,1]:
                    A = sp.Matrix.hstack(u+eps*s,2*up,r,2*s)
                    half = A.T*G*A/2
                    elim = sp.eye(4)
                    elim[1,2] = -half[0,2]
                    elim[1,3] = -half[0,3]
                    assert integral(half) and integral(elim) and elim.det() == 1
                    sigma = (u.T*G*u)[0]/2
                    ss = (s.T*G*s)[0]
                    rs = (r.T*G*s)[0]
                    rr = (r.T*G*r)[0]
                    expected = sp.diag(sp.Matrix([[sigma+eps*ss/2,1],[1,0]]),
                                       sp.Matrix([[rr/2,rs],[rs,2*ss]]))
                    assert elim.T*half*elim == expected
                    rb = sum(int(r[j] % 2) << j for j in range(4))
                    ub = sum(int((u+eps*s)[j] % 2) << j for j in range(4))
                    projection_one.add(tuple(sorted([rb,ub,rb^ub])))
        check("all eighteen projection-rank-one planes and Gram reductions", (
            len(projection_one) == 18 and projection_one.issubset(set(planes))))

        # Explicit unimodular isometry to <2>^2 + A2(-4).
        M = sp.Matrix.hstack(p,e+f+k,e-f,e+2*f+2*k)
        target = sp.diag(2,2,sp.Matrix([[-8,4],[4,-8]]))
        check("explicit integral isometry to <2>^2 plus A2(-4)", (
            M.det() == -1 and M.T*H*M == target and integral(M.inv())))
        check("intrinsic characterization L=T intersect 2T-dual", all(
            (all(x % 2 == 0 for x in G*bit_vector(mask))) == (mask & 3 == 0)
            for mask in range(16)))

        # Relative lattice markings induced by the two geometric maps.
        TY = 2*G
        pull = sp.diag(1,1,2,2)
        push = sp.diag(2,2,1,1)
        check("integer pullback scales pairing by two", pull.T*H*pull == 2*TY)
        check("pushforward is the integral adjoint", pull.T*H == TY*push)
        check("push-pull and both index-four images", (
            push*pull == 2*sp.eye(4) and pull*push == 2*sp.eye(4)
            and pull.det() == 4 and push.det() == 4))

        # Full discriminant form, not only its order-two restriction.
        D = sp.diag(sp.Rational(1,4),sp.Rational(1,4),
                    sp.Rational(1,2),sp.Rational(1,6))
        check("chosen discriminant generators are dual vectors", integral(H*D))
        check("full discriminant Gram formula", D.T*H*D == sp.Matrix([
            [0,sp.Rational(1,4),0,0],[sp.Rational(1,4),0,0,0],
            [0,0,sp.Rational(1,2),0],[0,0,0,-sp.Rational(1,6)]]))
        discriminant = []
        for rs,ss,cc,dd in product(range(4),range(4),range(2),range(6)):
            x = D*sp.Matrix([rs,ss,cc,dd])
            q = (x.T*H*x)[0] % 2
            assert q == (sp.Rational(rs*ss,2)+sp.Rational(cc*cc,2)
                         -sp.Rational(dd*dd,6)) % 2
            discriminant.append(x)
        check("all 192 discriminant classes and their quadratic values", (
            len({tuple(x) for x in discriminant}) == 192))
        order2 = [x for x in discriminant if integral(2*x)]
        radical = [x for x in order2
                   if all(((x.T*H*y)[0] % 1) == 0 for y in order2)]
        expected_radical = [sp.Matrix([sp.Rational(i,2),sp.Rational(j,2),0,0])
                            for i,j in product(range(2),repeat=2)]
        check("intrinsic radical of the order-two bilinear form", (
            {tuple(x) for x in radical} == {tuple(x) for x in expected_radical}
            and all((x.T*H*x)[0] % 2 == 0 for x in radical)))
        ext_generators = sp.eye(4).row_join(sp.Matrix.hstack(e/2,f/2))
        extension = hermite_normal_form((2*ext_generators).applyfunc(sp.Integer))/2
        check("canonical isotropic extension recovers T(X)", (
            basis*extension == sp.eye(4) and extension.T*H*extension == G))

        print(f"\nAll {len(CHECKS)} exact check groups passed.")
        print("Smith types:",dict(types))
        print("Seven candidate order-two spectra:",seven)
        print("Selected plane: span(p,k); Ttilde = U(4) + <2> + <-6>.")


    main()


verify_d12_integral_transcendental()


def verify_d12_quartic_torsor():
    """D12 quartic: exact birational normalization and Jacobian twist.

    Python 3.10+, SymPy 1.13+.  The period/index argument uses the proved NS
    lattice of Y and is a mathematical proof in papers/quaternionic-k3.tex;
    the assertions below check its polynomial and finite numerical inputs.
    """
    import sympy as sp


    def main():
        u,w,A,B,H = sp.symbols("u w A B H")
        d = H-A-B
        K = A*B*d
        F = sp.expand((A*u*u+H*u+B)**2-4*A*B*u*(u+1)**2)
        X = B*(w+B+(H-2*A)*u-A*u*u)/(2*u*u)
        Y = (B*X+K)/u-A*X
        checks = []

        def check(name, value):
            if not value:
                raise AssertionError(name)
            checks.append(name)
            print("PASS",name)

        def zero(value):
            return sp.cancel(value) == 0

        def curve_zero(value):
            numerator,_ = sp.fraction(sp.cancel(value))
            return sp.rem(numerator,w*w-F,w) == 0

        E = Y*Y+H*X*Y+K*Y-X**3
        check("exact quartic-to-Tate identity", zero(
            E+B*B*(X+A*d)*(w*w-F)/(4*u**4)))
        uu = (B*X+K)/(Y+A*X)
        ww = 2*uu*uu*X/B-B-(H-2*A)*uu+A*uu*uu
        check("explicit inverse u", zero(uu-u))
        check("explicit inverse w", zero(ww-w))
        x,y = sp.symbols("x y")
        inv_u = (B*x+K)/(y+A*x)
        inv_w = 2*inv_u**2*x/B-B-(H-2*A)*inv_u+A*inv_u**2
        forward_x = X.subs({u:inv_u,w:inv_w}, simultaneous=True)
        forward_y = Y.subs({u:inv_u,w:inv_w}, simultaneous=True)
        check("inverse followed by forward map", zero(forward_x-x) and zero(forward_y-y))
        relative_dx = sp.diff(X,u)+sp.diff(X,w)*sp.diff(F,u)/(2*w)
        check("relative differential normalization", curve_zero(
            w*relative_dx+(2*Y+H*X+K)))

        Sx,Sy = -A*d,A*d*d
        negSy = -Sy-H*Sx-K
        check("translation point S and its negative", (
            zero(Sy**2+H*Sx*Sy+K*Sy-Sx**3)
            and zero(negSy-A*A*d)))
        Xm,Ym = X.subs(w,-w),Y.subs(w,-w)
        slope = B/u-A
        intercept = K/u
        check("hyperelliptic conjugates share a chord through minus S", (
            zero(Y-slope*X-intercept)
            and zero(Ym-slope*Xm-intercept)
            and zero(negSy-slope*Sx-intercept)))
        sum_x = slope**2+H*slope-X-Xm
        sum_y = -(slope+H)*sum_x-intercept-K
        check("Tate addition yields P plus conjugate P equals S", (
            curve_zero(sum_x-Sx) and curve_zero(sum_y-Sy)))

        # Twisted Jacobian.  The parameter r is independent of H for this
        # normalization check, and H=A+B+r-1 is imposed for the surface.
        r,s = sp.symbols("r s")
        Yc = y+(H*x+K)/2
        completed = x**3+H**2*x*x/4+H*K*x/2+K*K/4
        check("Tate square completion", zero(
            Yc**2-completed-(y*y+H*x*y+K*y-x**3)))
        tx,ty = r*x,r*s*Yc
        twist_rhs = tx**3+r*H**2*tx**2/4+r*r*H*K*tx/2+r**3*K*K/4
        numerator,_ = sp.fraction(sp.cancel(ty**2-twist_rhs-r**3*(Yc**2-completed)))
        check("r-twist coordinate normalization", sp.rem(numerator,s*s-r,s) == 0)
        a2,a4,a6 = r*H**2/4,r*r*H*K/2,r**3*K*K/4
        c4 = 16*(a2*a2-3*a4)
        c6 = -64*a2**3+288*a2*a4-864*a6
        I = H**4-24*H*K
        Jhalf = -H**6+36*H**3*K-216*K*K
        check("twisted c4 and c6 retain all factors of r", (
            zero(c4-r*r*I) and zero(c6-r**3*Jhalf)))
        delta = (c4**3-c6**2)/1728
        check("twisted Weierstrass discriminant", zero(
            delta-r**6*K**3*(H**3-27*K)))

        HH = A+B+r-1
        KK = A*B*(r-1)
        cubic = HH**3-27*KK
        DE = sp.expand(KK**3*cubic)
        DJ = sp.expand(r**6*DE)
        check("residual cubic has three simple roots generically", zero(
            sp.discriminant(cubic,r)+3**9*A*A*B*B*(A-B)**2))
        check("residual roots avoid zero and one on the stated open set", (
            zero(cubic.subs(r,0)-((A+B-1)**3+27*A*B))
            and zero(cubic.subs(r,1)-(A+B)**3)))
        check("finite discriminant orders of E and its twist", (
            sp.degree(DE,r) == 6 and sp.degree(DJ,r) == 12))
        # Explicit divisibility tests without simplifying rational Poly input.
        QE,RE = sp.div(DE,(r-1)**3,r)
        QJ,RJ = sp.div(DJ,r**6,r)
        check("I3 and I0-star discriminant multiplicities", (
            RE == 0 and QE.subs(r,1) != 0 and RJ == 0 and QJ.subs(r,0) != 0))
        c4E = sp.expand(HH**4-24*HH*KK)
        c4J = sp.expand(r*r*c4E)
        c6J = sp.expand(r**3*(-HH**6+36*HH**3*KK-216*KK**2))
        infinity_orders = (8-sp.degree(c4J,r),12-sp.degree(c6J,r),24-sp.degree(DJ,r))
        check("minimal infinity valuations of the Jacobian", infinity_orders == (2,3,12))
        check("Jacobian fiber Euler numbers and trivial-lattice rank/determinant", (
            (6+6)+6+3+3 == 24 and 2+10+4+2 == 18 and 4*4*3 == 48))
        check("section hypothesis contradicts the known NS discriminant", sp.Rational(48,192) == sp.Rational(1,4))
        check("degree-two point at u=0", F.subs(u,0) == B*B)

        # The nonzero three-torsion pair on the twist is defined over k(s).
        point_y = r*s*K/2
        numerator,_ = sp.fraction(point_y**2-r**3*K*K/4)
        check("three-torsion pair on the quadratic extension", (
            sp.rem(numerator,s*s-r,s) == 0
            and point_y.subs(s,-s) == -point_y))
        check("Tate (0,0) is a flex", (
            (y*y+H*x*y+K*y-x**3).subs(y,0) == -x**3
            and sp.diff(y*y+H*x*y+K*y-x**3,y).subs({x:0,y:0}) == K))

        print(f"\nAll {len(checks)} exact quartic/Jacobian check groups passed.")
        print("Jacobian fibers: I6* + I0* + I3 + 3 I1.")
        print("The geometric NS contradiction and period=index=2 proof are in the TeX.")


    main()


verify_d12_quartic_torsor()

def verify_d12_jacobian():
    """Exact lattice certificates for the D12 genus-one Jacobian.

    Requires Python 3 and SymPy.  Run this file directly; it has no repository imports.
    These are finite exact checks, not formal proofs of the geometric input:
    Meinsma--Shinder Lemma 4.4, the K3 period argument, or the rational-map degree bound.
    Date: 2026-11-30.  See papers/quaternionic-k3.tex for the geometric proof.
    """

    from itertools import product

    from sympy import Matrix, Rational, ZZ, diag, eye
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


    def cartan_d(n):
        assert n >= 4
        result = 2 * eye(n)
        for i in range(n - 3):
            result[i, i + 1] = result[i + 1, i] = -1
        result[n - 3, n - 2] = result[n - 2, n - 3] = -1
        result[n - 3, n - 1] = result[n - 1, n - 3] = -1
        return result


    def smith_diagonal(matrix):
        snf = smith_normal_form(matrix, domain=ZZ)
        return tuple(abs(int(snf[i, i])) for i in range(snf.rows))


    def norm(matrix, vector):
        return (vector.T * matrix * vector)[0]


    def is_integral(matrix):
        return all(entry.q == 1 for entry in matrix)


    def is_even_lattice(matrix):
        return is_integral(matrix) and all(matrix[i, i] % 2 == 0
                                           for i in range(matrix.rows))


    def all_pairings_even(matrix):
        return is_integral(matrix) and all(entry % 2 == 0 for entry in matrix)


    def main():
        u = Matrix([[0, 1], [1, 0]])
        a2 = Matrix([[2, -1], [-1, 2]])
        ns_j = diag(u, -cartan_d(10), -cartan_d(4), -a2)
        assert ns_j.rows == 18
        assert ns_j.det() == -48
        assert smith_diagonal(ns_j) == (1,) * 14 + (2, 2, 2, 6)
        print("J trivial/NS lattice: rank 18, determinant -48, Smith 1^14,2,2,2,6")

        # TY basis: e,f,p,k.  TJ basis: e,f,v,w.
        gy = diag(2 * u, 4, -12)
        gj = diag(2 * u, 6, -2)
        assert gy.det() == 192
        assert gj.det() == 48
        assert smith_diagonal(gy) == (2, 2, 4, 12)
        assert smith_diagonal(gj) == (2, 2, 2, 6)

        # Columns are the TJ basis expressed in TY tensor Q:
        # v=(3p+k)/2, w=(p+k)/2.
        change = diag(eye(2), Matrix([[3, 1], [1, 1]]) / 2)
        embedding = change.inv()
        assert change.det() == Rational(1, 2)
        assert change.T * gy * change == gj
        assert is_integral(embedding)
        assert embedding.det() == 2
        assert embedding == diag(eye(2), Matrix([[1, -1], [-1, 3]]))
        print("TY < TJ: index 2; TJ = U(2) + <6> + <-2>")

        # Enumerate all possible index-2 even overlattices of TY.  Since TY has
        # even pairings, all order-2 candidates have the form TY+Z*(bits/2).
        bit_vectors = [Matrix(b) for b in product(range(2), repeat=4)]
        even_overlattices = []
        pairings_even_overlattices = []
        for bits in bit_vectors[1:]:
            if norm(gy, bits) % 8:
                continue
            columns = (2 * eye(4)).row_join(bits)
            basis = hermite_normal_form(columns) / 2
            gram = basis.T * gy * basis
            assert basis.det() == Rational(1, 2)
            assert gram.det() == 48
            assert is_even_lattice(gram)
            even_overlattices.append(tuple(bits))
            if all_pairings_even(gram):
                pairings_even_overlattices.append(tuple(bits))
        assert len(even_overlattices) == 7
        assert pairings_even_overlattices == [(0, 0, 1, 1)]
        print("7 even index-2 overlattices; unique all-even-pairing extension: (p+k)/2")

        # The intrinsic order-two Brauer character alpha(x)=x^2/4 modulo Z.
        # As GJ is even entrywise, its value is determined modulo 2 in coordinates.
        for x in bit_vectors:
            alpha = norm(gj, x) / 4 % 1
            assert alpha == Rational(int(x[2] + x[3]), 2) % 1
            for y in bit_vectors:
                assert (norm(gj, x + y) / 4 - alpha - norm(gj, y) / 4) % 1 == 0
        for basis_vector in embedding.columnspace():
            assert norm(gj, basis_vector) % 4 == 0
        zero_norm_classes = {tuple(x) for x in bit_vectors if norm(gj, x) % 4 == 0}
        assert len(zero_norm_classes) == 8
        print("alpha(x)=x^2/4 mod Z=(v-coordinate+w-coordinate)/2; ker alpha=TY")

        # Enumerate Br(J)[2]\{0}.  This establishes the finite linear-algebra
        # uniqueness, not by itself the Ogg--Shafarevich geometric interpretation.
        admissible_characters = []
        witnesses = {}
        for character in bit_vectors[1:]:
            kernel = [x for x in bit_vectors if (character.T * x)[0] % 2 == 0]
            assert len(kernel) == 8
            bad = [tuple(x) for x in kernel if norm(gj, x) % 4 != 0]
            if bad:
                witnesses[tuple(character)] = bad[0]
            else:
                admissible_characters.append(tuple(character))
        assert admissible_characters == [(0, 0, 1, 1)]
        assert len(witnesses) == 14
        print("15 nonzero 2-characters: exactly 1 kernel has every norm divisible by 4")

        # Pull/push under a compatible sign of the integral Hodge embedding.
        # Their geometric identification additionally uses End_Hdg(T_Q)=Q.
        pull = diag(2 * eye(2), Matrix([[3, 1], [1, 1]]))
        push = diag(2 * eye(2), Matrix([[2, -2], [-2, 6]]))
        assert pull == 2 * change
        assert pull.det() == 8
        assert push.det() == 32
        assert pull.T * gy * pull == 4 * gj
        assert push * pull == 4 * eye(4)
        assert pull * push == 4 * eye(4)
        assert pull.T * gy == gj * push
        assert is_integral(push)
        print("degree-4 pull/push: indices 8/32, similitude factor 4, adjoint and composition checked")

        # If g*=c*iota^{-1}, c is integral (c^2=degree).  Integrality of g*
        # is exactly c even; the following denominator certificate makes that
        # divisibility assertion transparent without sampling possible degrees.
        assert all(entry.q in (1, 2) for entry in change)
        assert any(entry.q == 2 for entry in change)
        assert is_integral(2 * change)
        print("degree divisibility certificate: integral c*iota^{-1} iff 2 divides c")
        print("All exact finite certificates passed.")


    main()


verify_d12_jacobian()


def verify_d12_six_polarizations():
    from itertools import product
    import sympy as s
    from sympy.matrices.normalforms import smith_normal_form
    from sympy.polys.domains import ZZ

    def integral(m):
        return all(t.q == 1 for t in m)

    def check(label, statement):
        assert statement, label
        print("PASS:", label)

    I = s.eye(4)
    J = s.Matrix([[0, 3, 0, 0], [1, 0, 0, 0],
                  [0, 0, 0, 1], [0, 0, 3, 0]])
    Ea = s.Matrix([[0, 0, 1, 0], [0, 0, 0, 1],
                   [-1, 0, 0, 0], [0, -1, 0, 0]])
    Eh = Ea*(I+J)
    Ps = [I.copy(), I.copy(), I.copy()]
    Ps[0][:, 0] = s.Matrix([1, 1, 0, 0])/2
    Ps[1][:, 2] = s.Matrix([0, 0, 1, 1])/2
    Ps[2][:, 0] = s.Matrix([1, 1, 1, 1])/2
    Es = [P.T*Eh*P for P in Ps]
    Js = [P.inv()*J*P for P in Ps]
    Eprimes = [E*(2*I-Ji) for E, Ji in zip(Es, Js)]
    check("two unimodular alternating polarizations on every B_i",
          all(integral(E) and E.T == -E and E.det() == 1
              for E in Es+Eprimes))
    check("ramified prime, positive unit, and dual identity",
          J*J == 3*I and (I+J)**2 == 2*(2*I+J)
          and (J-I)*(I+J) == 2*I
          and (2*I-J)*(2*I+J) == I)

    x, y = s.symbols("x y")
    p_basis = s.Matrix([[1, 3], [1, 1]])
    for i, Pi in enumerate(Ps):
        kernels = []
        check(f"B_{i+1} to A: integral degree-two factor",
              integral((I+J)*Pi) and ((I+J)*Pi).det() == 2)
        for j, Pj in enumerate(Ps):
            symbolic = Pj.inv()*(x*I+y*J)*Pi
            condition = s.Matrix([[v.coeff(x), v.coeff(y)] for v in symbolic])
            basis = s.eye(2) if i == j else p_basis
            normalized = condition*basis
            check(f"Hom(B_{i+1},B_{j+1}) exact ideal certificate",
                  integral(normalized)
                  and [abs(t) for t in smith_normal_form(normalized, domain=ZZ).diagonal()]
                  == [1, 1])
            Q = symbolic.subs({x: 1, y: 1})
            D = Pi.inv()*(J-I)*Pj
            check(f"Richelot {i+1}->{j+1}: integer kernel and polarization",
                  integral(Q) and integral(D) and D*Q == 2*I
                  and [abs(t) for t in smith_normal_form(Q, domain=ZZ).diagonal()]
                  == [1, 1, 2, 2]
                  and Q.T*Eprimes[j]*Q == 2*Es[i]
                  and D.T*Es[i]*D == 2*Eprimes[j])
            ker = frozenset(v for v in product(range(2), repeat=4)
                            if all(t % 2 == 0 for t in Q*s.Matrix(v)))
            check(f"Richelot {i+1}->{j+1}: maximal isotropic kernel",
                  len(ker) == 4 and all((s.Matrix(v).T*Es[i]*s.Matrix(w))[0] % 2 == 0
                                       for v in ker for w in ker))
            kernels.append(ker)
        check(f"three distinct internal Richelot kernels at B_{i+1}",
              len(set(kernels)) == 3)

    Vs = [s.Matrix([[2, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 3], [0, 0, 1, 1]]),
          s.Matrix([[1, 0, 0, 0], [0, 2, 0, 0], [0, 0, 1, 3], [0, 0, 1, 1]]),
          s.Matrix([[2, -1, -2, 6], [0, 1, 0, 0], [0, 1, 1, -3], [0, 0, 1, -1]])]
    U = s.Matrix([[0, 1], [1, 0]])
    G = s.diag(U, 2, -6)
    for i, Vi in enumerate(Vs):
        check(f"Kummer {i+1}: primitive content, exponent-two quotient, scaled Gram",
              abs(Vi.det()) == 4 and s.gcd_list(list(Vi)) == 1
              and [abs(t) for t in smith_normal_form(Vi, domain=ZZ).diagonal()] == [1, 1, 2, 2]
              and integral(2*Vi.inv()) and not integral(Vi.inv())
              and Vi.T*G*Vi == 2*s.diag(U, -2, 6))
        for j, Vj in enumerate(Vs):
            check(f"Kummer {j+1} to {i+1}: exact scalar inclusion parity",
                  integral(2*Vi.inv()*Vj)
                  and integral(Vi.inv()*Vj) == (i == j))
    print("All D12 six-polarization and Kummer degree certificates passed.")


verify_d12_six_polarizations()


def verify_d12_all_richelot_neighbors():
    from collections import Counter
    from itertools import combinations, product
    import sympy as s
    from sympy.matrices.normalforms import hermite_normal_form

    count = 0

    def check(label, condition):
        nonlocal count
        assert condition, label
        count += 1
        print(f"PASS {count}: {label}")

    I = s.eye(4)
    Ea = s.Matrix([[0, 0, 1, 0], [0, 0, 0, 1],
                   [-1, 0, 0, 0], [0, -1, 0, 0]])
    J = s.Matrix([[0, 3, 0, 0], [1, 0, 0, 0],
                  [0, 0, 0, 1], [0, 0, 3, 0]])
    Ps = [I.copy(), I.copy(), I.copy()]
    Ps[0][:, 0] = s.Matrix([1, 1, 0, 0])/2
    Ps[1][:, 2] = s.Matrix([0, 0, 1, 1])/2
    Ps[2][:, 0] = s.Matrix([1, 1, 1, 1])/2
    P = Ps[0]
    E = P.T*Ea*(I+J)*P
    R = P.inv()*J*P

    def integral(A):
        return all(a.q == 1 for a in A)

    def vector(n):
        return s.Matrix([(n >> i) & 1 for i in range(4)])

    def number(v):
        return sum((int(a) % 2) << i for i, a in enumerate(v))

    def lagrangians(F):
        return sorted({tuple(sorted((0, a, b, a ^ b)))
                       for a, b in combinations(range(1, 16), 2)
                       if (vector(a).T*F*vector(b))[0] % 2 == 0})

    def quotient_basis(h):
        return hermite_normal_form(s.Matrix.hstack(2*I, *[vector(v) for v in h]))/2

    def act(A, h):
        return tuple(sorted(number(A*vector(v)) for v in h))

    def pfaff(F):
        return F[0, 1]*F[2, 3]-F[0, 2]*F[1, 3]+F[0, 3]*F[1, 2]

    def pairing(F, G):
        return pfaff(F+G)-pfaff(F)-pfaff(G)

    hs = lagrangians(E)
    vs = [quotient_basis(h) for h in hs]
    stable = [h for h, V in zip(hs, vs) if integral(V.inv()*R*V)]
    other = [h for h in hs if h not in stable]
    K = tuple(v for v in range(16) if number((R+I)*vector(v)) == 0)
    check("all fifteen Lagrangians, seven RM-stable and eight nonstable",
          len(hs) == 15 and len(stable) == 7 and len(other) == 8)
    check("ramified kernel and the six free rank-one O/2 submodules",
          K in stable and all(len(set(K) & set(h)) == 2 for h in stable if h != K)
          and all(len(set(K) & set(h)) == 1 for h in other))
    internal = [tuple(v for v in range(16)
                      if all(x % 2 == 0 for x in Q.inv()*(I+J)*P*vector(v)))
                for Q in Ps]
    check("the three old K3,3 edges occupy exactly three of the seven stable kernels",
          len(set(internal)) == 3 and set(internal) <= set(stable) and K == internal[0])

    C = s.Matrix.hstack(I[:, 1], I[:, 2]+I[:, 3], I[:, 2], I[:, 0])
    E0 = s.Matrix([[0, 0, 1, 0], [0, 0, 0, 1],
                   [1, 0, 0, 0], [0, 1, 0, 0]])
    N0 = s.Matrix([[0, 0, 0, 1], [0, 0, 1, 0],
                   [0, 0, 0, 0], [0, 0, 0, 0]])
    check("explicit symplectic mod-two nilpotent normal form",
          C.det() == 1 and all(x % 2 == 0 for x in C.T*E*C-E0)
          and all(x % 2 == 0 for x in C.inv()*(R+I)*C-N0))
    dirs = [s.Matrix([[1, 0], [0, 0]]), s.Matrix([[0, 0], [0, 1]]),
            s.ones(2)]
    cubes = {}
    for bits in product(range(2), repeat=3):
        X = sum((b*A for b, A in zip(bits, dirs)), s.zeros(2)) % 2
        W = C*s.Matrix.vstack(X, s.eye(2))
        h = tuple(sorted(number(W*s.Matrix(t)) for t in product(range(2), repeat=2)))
        cubes[bits] = h
    check("eight nonstable kernels are the vertices of a cube",
          set(cubes.values()) == set(other)
          and all((len(set(cubes[a]) & set(cubes[b])) == 2)
                  == (sum(x != y for x, y in zip(a, b)) == 1)
                  for a, b in combinations(cubes, 2)))
    eps = 2*I+R
    check("the positive unit exchanges antipodal vertices and fixes the seven stable planes",
          all(act(eps, cubes[a]) == cubes[tuple(1-x for x in a)] for a in cubes)
          and all(act(eps, h) == h for h in stable))

    for h, V in zip(hs, vs):
        c = 1 if h in stable else 2
        F = 2*V.T*E*V
        G = 2*c*V.T*E*R*V
        check(f"kernel {h[1:]}: order conductor {c} and NS determinant {12*c*c}",
              V.det() == s.Rational(1, 4) and integral(F) and integral(G)
              and integral(c*V.inv()*R*V)
              and (c == 1 or not integral(V.inv()*R*V))
              and pfaff(F) == 1 and pfaff(G) == -3*c*c and pairing(F, G) == 0)

    # O-basis (v, rho*v, w, rho*w), v=e0 and w=e3.
    W = s.Matrix.hstack(I[:, 0], R*I[:, 0], I[:, 3], R*I[:, 3])
    Jr = s.Matrix([[0, 3], [1, 0]])
    generators = []
    for t in [s.eye(2), Jr]:
        for upper in [True, False]:
            G = s.eye(4)
            if upper:
                G[:2, 2:] = t
            else:
                G[2:, :2] = t
            G = W*G*W.inv()
            check("integral SL2(O) transvection preserves polarization and RM",
                  integral(G) and G.det() == 1 and G.T*E*G == E and G*R == R*G)
            generators.append(tuple(number(G*vector(v)) for v in range(16)))
    group = {tuple(range(16))}
    queue = list(group)
    for g in queue:
        for h in generators:
            gh = tuple(g[h[v]] for v in range(16))
            if gh not in group:
                group.add(gh)
                queue.append(gh)
    perms = {tuple(hs.index(tuple(sorted(g[v] for v in h))) for h in hs) for g in group}
    orbits = {tuple(sorted({p[i] for p in perms})) for i in range(15)}
    pairs = sorted({tuple(sorted((h, act(eps, h)))) for h in other})
    pairperms = {tuple(pairs.index(tuple(sorted(tuple(sorted(g[v] for v in h)) for h in pair)))
                       for pair in pairs) for g in group}
    check("arithmetic reduction has order 48, with orbits 1,6,8 and S4 on four antipodal pairs",
          len(group) == len(perms) == 48
          and sorted(map(len, orbits)) == [1, 6, 8] and len(pairperms) == 24)

    for h in other:
        V = quotient_basis(h)
        F = 2*V.T*E*V
        Rd = V.inv()*R*V
        next_hs = lagrangians(F)
        lattices = [V*quotient_basis(k) for k in next_hs]
        inverses = [A.inv() for A in lattices]
        conductors = [next(c for c in (1, 2, 4) if integral(c*Ainv*R*A))
                      for A, Ainv in zip(lattices, inverses)]
        up = [i for i, c in enumerate(conductors) if c == 1]
        check(f"D48 kernel {h[1:]}: unique D12 return, six D48 and eight D192 neighbors",
              Counter(conductors) == {1: 1, 2: 6, 4: 8}
              and integral(2*lattices[up[0]]) and abs((2*lattices[up[0]]).det()) == 1
              and all(x % 2 == 0 for x in (7*I+4*Rd)-I))
        eps_isos = [(i, j) for i, A in enumerate(lattices) for j, Ainv in enumerate(inverses)
                    if integral(Ainv*eps*A)]
        check(f"D48 kernel {h[1:]}: all fifteen target abelian surfaces are distinct",
              eps_isos == [(up[0], up[0])])

    print(f"All {count} D12 full Richelot-neighbor certificates passed.")


verify_d12_all_richelot_neighbors()


#!/usr/bin/env python3
"""Exact certificates: Weierstrass cube, quartic resolvent, discriminant twist.

2026-11-30. Run with Python 3 and SymPy. The period-domain argument proving
universal Hilbert monodromy is mathematical, not a finite-computation claim.
The sample Richelot curves below check formulas, not real multiplication.
"""


def verify_d12_weierstrass_resolvent():
    from itertools import combinations, permutations, product
    import sympy as S

    def checked(condition, message):
        assert condition, message
        print("PASS:", message)

    def canon(subset):
        return min(subset, subset ^ 63)

    def pairmask(pair):
        return (1 << pair[0]) | (1 << pair[1])

    def matching(edges):
        return tuple(sorted(tuple(sorted(edge)) for edge in edges))

    def matchings(vertices):
        if not vertices:
            yield ()
        else:
            i = vertices[0]
            for j in vertices[1:]:
                for rest in matchings(tuple(v for v in vertices if v not in (i, j))):
                    yield matching(((i, j),) + rest)

    def kernel(m):
        return frozenset((0,) + tuple(canon(pairmask(edge)) for edge in m))

    def act_mask(p, v):
        return canon(sum((1 << p[i]) for i in range(6) if v & (1 << i)))

    def act_matching(p, m):
        return matching(tuple((p[i], p[j]) for i, j in m))

    def parity(p):
        return (-1) ** sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))

    V = sorted({canon(v) for v in range(64) if v.bit_count() % 2 == 0})
    match_list = sorted(set(matchings(tuple(range(6)))))
    K_matching = matching(((0, 1), (2, 3), (4, 5)))
    K = kernel(K_matching)
    checked(len(V) == 16 and len(match_list) == 15,
            "even-subset quotient has dimension four and fifteen perfect matchings")
    checked(all(len(kernel(m)) == 4 and all((u & v).bit_count() % 2 == 0
                    for u in kernel(m) for v in kernel(m)) for m in match_list),
            "all fifteen matching kernels are Lagrangian")
    checked(len({kernel(m) for m in match_list}) == 15,
            "matching-to-kernel correspondence is injective")

    antipode = (1, 0, 3, 2, 5, 4)
    N = {v: canon(v ^ act_mask(antipode, v)) for v in V}
    checked({v for v in V if N[v] == 0} == set(K) == set(N.values()),
            "triple transposition has ker(N)=im(N)=the ramified kernel")
    checked(all((v & N[v]).bit_count() % 2 == 0 for v in V),
            "the nilpotent pairing E(v,Nv) is alternating")
    shared = {j: [m for m in match_list if len(set(m) & set(K_matching)) == j]
              for j in (0, 1, 3)}
    checked(tuple(len(shared[j]) for j in (3, 1, 0)) == (1, 6, 8),
            "canonical, one-edge, and zero-edge matchings split as 1+6+8")
    checked(all((act_matching(antipode, m) == m) == (m not in shared[0])
                for m in match_list), "exactly seven kernels are stable")

    signs = list(product((1, -1), repeat=3))

    def branch(i, sign):
        return 2 * i + (0 if sign == 1 else 1)

    def mixed(e):
        return matching(tuple((branch(i, e[i]), branch((i + 1) % 3, -e[(i + 1) % 3]))
                              for i in range(3)))

    cube = {e: mixed(e) for e in signs}
    checked(set(cube.values()) == set(shared[0]),
            "cyclic mixed quadratic factors enumerate the eight unstable kernels")
    checked(all((len(set(cube[e]) & set(cube[f])) == 1) ==
                (sum(e[i] != f[i] for i in range(3)) == 1)
                for e, f in combinations(signs, 2)), "kernel intersection graph is the cube")
    checked(all(act_matching(antipode, cube[e]) == cube[tuple(-v for v in e)] for e in signs),
            "the RM unit exchanges the antipodal sign vectors")

    cube_actions, pair_actions = set(), set()
    oriented_cube_actions, oriented_pair_actions = set(), set()
    pairs = [frozenset((e, tuple(-v for v in e))) for e in signs if e[0] == 1]
    no_twist_failures = 0
    for sigma in permutations(range(3)):
        for eta in signs:
            p = tuple(branch(sigma[i], eta[i] * sign) for i in range(3) for sign in (1, -1))
            image = {}
            for e in signs:
                f = [0] * 3
                for i in range(3):
                    f[sigma[i]] = parity(sigma) * eta[i] * e[i]
                f = tuple(f)
                assert act_matching(p, cube[e]) == cube[f]
                image[e] = f
                # W=Vandermonde(a_i)*sum(e_i*d_i) transforms with this extra sign.
                coeff_w = [0] * 3
                for i in range(3):
                    coeff_w[sigma[i]] = parity(sigma) * eta[i] * e[i]
                assert tuple(coeff_w) == f
                if parity(sigma) == -1:
                    no_twist_failures += int(tuple(-v for v in f) != f)
            cube_action = tuple(signs.index(image[e]) for e in signs)
            pair_action = tuple(pairs.index(frozenset(image[e] for e in pair)) for pair in pairs)
            assert parity(pair_action) == parity(sigma)
            cube_actions.add(cube_action)
            pair_actions.add(pair_action)
            if parity(sigma) == 1:
                oriented_cube_actions.add(cube_action)
                oriented_pair_actions.add(pair_action)
    checked(len(cube_actions) == 48 and len(pair_actions) == 24,
            "full wreath group acts faithfully on eight kernels and as S4 on four pairs")
    checked(no_twist_failures == 192,
            "all 192 odd-permutation checks require the Vandermonde twist")
    checked(len(oriented_cube_actions) == 24 and len(oriented_pair_actions) == 12,
            "orientation of the three-pair algebra cuts the groups to C2xA4 and A4")

    a, b, c, T, U, W, Z = S.symbols("a b c T U W Z")
    d = S.symbols("d1 d2 d3")
    s1, s2, s3 = a+b+c, a*b+b*c+c*a, a*b*c
    D = (a-b)**2 * (a-c)**2 * (b-c)**2
    R = T**4 - 2*s2*T**2 - 8*s3*T + s2**2 - 4*s1*s3
    radical_roots = [e[0]*e[1]*d[0]*d[1] + e[1]*e[2]*d[1]*d[2]
                     + e[2]*e[0]*d[2]*d[0] for e in signs if e[0] == 1]
    abc_subs = {a:d[0]**2, b:d[1]**2, c:d[2]**2}
    checked(S.expand(S.prod(T-t for t in radical_roots) - R.subs(abc_subs)) == 0,
            "four antipodal pairs satisfy the stated monic quartic resolvent")
    checked(S.factor(S.discriminant(R, T) - 4096*s3**2*D) == 0,
            "quartic discriminant is 2^12*s3^2*Disc(cubic of squared differences)")
    cubic = Z**3 - s1*Z**2 + s2*Z - s3
    checked(S.factor(S.discriminant(cubic, Z) - D) == 0,
            "the alternating factor is the discriminant of the three-pair algebra")
    checked(S.expand((Z-a*b)*(Z-b*c)*(Z-c*a)
                     - (Z**3-s2*Z**2+s1*s3*Z-s3**2)) == 0,
            "the three pair products give the cubic S4/S3 resolvent")
    P = ((U**2-s1)**2-4*s2)**2-64*s3*U**2
    checked(S.expand(S.prod(U-sum(e[i]*d[i] for i in range(3)) for e in signs)
                     - P.subs(abc_subs)) == 0,
            "the untwisted eight signed sums satisfy the even octic")
    # Treat D as an independent symbol for this universal polynomial identity;
    # expanding its six-degree expression first creates unnecessary large output.
    DD = S.symbols("D")
    twisted_octic = ((W**2-DD*s1)**2-4*DD**2*s2)**2-64*DD**3*s3*W**2
    checked(S.expand(twisted_octic - DD**4*P.subs(U**2, W**2/DD)) == 0,
            "the actual eight-kernel cover has the discriminant-twisted octic")
    checked(S.expand(P.subs(U, 0)-(s1**2-4*s2)**2) == 0,
            "zero signed sums are exactly the additional coordinate-collision locus")
    for e, t in zip((e for e in signs if e[0] == 1), radical_roots):
        u = sum(e[i]*d[i] for i in range(3))
        assert S.expand(u*u-(s1.subs(abc_subs)+2*t)) == 0
    checked(True, "W^2=D*(s1+2T) gives the polarization double cover over every quartic root")

    # Formula-only sample: do not infer real multiplication from these points.
    x = S.symbols("x")
    centers, radii = (0, 10, 30), (1, 2, 4)
    source = S.prod((x-centers[i])**2-radii[i]**2 for i in range(3))
    for e in signs:
        B = [S.expand((x-centers[i]-e[i]*radii[i]) *
                      (x-centers[(i+1)%3]+e[(i+1)%3]*radii[(i+1)%3])) for i in range(3)]
        assert S.expand(S.prod(B)-source) == 0
        Delta = S.Matrix([[S.expand(g).coeff(x, j) for j in range(3)] for g in B]).det()
        L = [S.expand(S.diff(B[(i+1)%3], x)*B[(i+2)%3]
                      - B[(i+1)%3]*S.diff(B[(i+2)%3], x)) for i in range(3)]
        assert Delta != 0 and S.discriminant(S.prod(L), x) != 0
        assert S.degree(S.prod(L), x) in (5, 6)
        # Reordering the three factors changes both determinant and bracket product signs.
        for sigma in permutations(range(3)):
            BB = [B[i] for i in sigma]
            DD = S.Matrix([[g.coeff(x, j) for j in range(3)] for g in BB]).det()
            LL = [S.diff(BB[(i+1)%3], x)*BB[(i+2)%3]
                  - BB[(i+1)%3]*S.diff(BB[(i+2)%3], x) for i in range(3)]
            assert S.expand(S.prod(LL)*Delta-S.prod(L)*DD) == 0
    checked(True, "eight sample Richelot curves are nonsingular and their formulas descend under all factor permutations")

    # O/2 = F2[rho]/(rho^2-1); values p+q*rho encoded by p+2*q.
    def mul(u, v):
        p, q, r, s = u & 1, u >> 1, v & 1, v >> 1
        return ((p*r+q*s) % 2) + 2*((p*s+q*r) % 2)

    def matmul(A, B):
        return tuple(mul(A[2*i], B[j]) ^ mul(A[2*i+1], B[2+j])
                     for i in range(2) for j in range(2))

    SL = {A for A in product(range(4), repeat=4) if mul(A[0], A[3]) ^ mul(A[1], A[2]) == 1}
    generators = [(1, t, 0, 1) for t in (1, 2)] + [(1, 0, t, 1) for t in (1, 2)]
    generated, frontier = {(1, 0, 0, 1)}, [(1, 0, 0, 1)]
    while frontier:
        A = frontier.pop()
        for B in generators:
            C = matmul(A, B)
            if C not in generated:
                generated.add(C)
                frontier.append(C)
    checked(generated == SL and len(SL) == 48 and mul(2, 2) == 1,
            "SL2(O/2) is generated by elementary matrices and rho is a unit mod 2")


if __name__ == "__main__":
    verify_d12_weierstrass_resolvent()


#!/usr/bin/env python3
"""Exact arithmetic certificates for the D12 relative definition-field theorem.

2026-12-01. Geometry and descent are proved in papers/richelot-descent.tex; this script
checks the explicit BFS specialization and the CM counterexample, not those
geometric theorems. Requires Python 3 and SymPy.
"""


def verify_relative_definition_fields():
    import sympy as S
    from itertools import permutations, product

    def check(condition, message):
        assert condition, message
        print("PASS:", message)

    x, z, T, U = S.symbols("x z T U")
    s = S.sqrt(-31)
    quartic = 8*x**4-11*x**3+9*x*x-16*x+20
    source = (x+1)*quartic
    reciprocal = z*(z+1)*(20*z**4-16*z**3+9*z*z-11*z+8)
    check(S.expand(z**6*source.subs(x, 1/z)-reciprocal) == 0,
          "BFS source under x=1/z has the stated six finite branch points")
    A = [z*z+z,
         z*z+(s-2)*z/5-(19+3*s)/40,
         z*z+(-s-2)*z/5-(19-3*s)/40]
    check(S.expand(20*S.prod(A)-reciprocal) == 0,
          "canonical rational pair and two conjugate quadratic factors multiply correctly")
    a = [S.Rational(1, 4), (41+7*s)/200, (41-7*s)/200]
    check(all(S.simplify(S.discriminant(A[i], z)/4-a[i]) == 0 for i in range(3)),
          "squared half-differences are 1/4 and (41 +/- 7sqrt(-31))/200")
    s1 = S.simplify(sum(a))
    s2 = S.simplify(sum(a[i]*a[j] for i in range(3) for j in range(i+1, 3)))
    s3 = S.simplify(S.prod(a))
    D = S.simplify(S.prod((a[i]-a[j])**2 for i in range(3) for j in range(i+1, 3)))
    check((s1, s2, s3, D) == (S.Rational(33, 50), S.Rational(73, 400),
                              S.Rational(1, 50), -S.Rational(1519, 6250000)),
          "specialized symmetric coefficients and discriminant are exact")
    R = T**4-2*s2*T*T-8*s3*T+s2*s2-4*s1*s3
    check(S.expand(160000*R) == 160000*T**4-58400*T*T-25600*T-3119,
          "fourfold resolvent has integral coefficients (160000,-58400,-25600,-3119)")
    check(S.factor(S.discriminant(R, T)-4096*s3*s3*D) == 0 and S.Poly(R, T).is_irreducible,
          "quartic resolvent is irreducible with discriminant -97216/244140625")
    q = S.sqrt(2)/5
    b2, bp2 = 41+40*S.sqrt(2), 41-40*S.sqrt(2)
    check(S.expand(((T-q)**2-b2/400)*((T+q)**2-bp2/400)-R) == 0,
          "the four roots are +/-sqrt(2)/5 +/-sqrt(41 +/-40sqrt(2))/20")
    check(S.Poly(U**4-82*U*U-1519, U).is_irreducible and S.expand(b2*bp2) == -1519,
          "the real quartic field has degree four and radical-product square class -31")
    check(S.Poly(R, T).count_roots(-S.oo, S.oo) == 2 and
          S.Poly(R, T).count_roots(-S.Rational(1,4), -S.Rational(1,5)) == 1 and
          S.Poly(R, T).count_roots(S.Rational(3,4), S.Rational(4,5)) == 1,
          "exact Sturm count places the two real moduli roots where s1+2T is positive")
    check(S.Poly(quartic, x).is_irreducible and S.Poly(quartic, x).count_roots(-S.oo, S.oo) == 0,
          "the original residual quartic is irreducible and has no real roots")

    # Work in Q(sqrt(2),b,s), b^2=41+40sqrt(2), s^2=-31.
    b = S.symbols("b", nonzero=True)
    bp = 7*s/b
    d2, d3 = (b+bp)/20, (b-bp)/20
    for expression, expected in ((d2*d2, a[1]), (d3*d3, a[2]), (d2*d3, q)):
        numerator = S.together(expression-expected).as_numer_denom()[0]
        check(S.simplify(S.rem(numerator, b*b-b2, b, extension=[S.sqrt(2), s])) == 0,
              "branch-point radicals lie in the degree-eight splitting field")
    for sign in (1, -1):
        t = q+sign*b/20
        square = (S.Rational(1,2)+sign*b/10)**2
        check(S.simplify(S.rem(S.expand(square-s1-2*t), b*b-b2, b, extension=S.sqrt(2))) == 0,
              "over either real quartic root the polarization extension is sqrt(-31)")

    # D4 is precisely the subgroup of the 48 pair-preserving permutations
    # fixing the two rational branch points individually.
    signs = list(product((1,-1), repeat=3))
    pairs = [frozenset((e, tuple(-v for v in e))) for e in signs if e[0] == 1]
    actions = []
    conjugation = None
    for sigma in permutations(range(3)):
        if sigma[0] != 0:
            continue
        parity = (-1)**sum(sigma[i] > sigma[j] for i in range(3) for j in range(i+1,3))
        for eta in signs:
            if eta[0] != 1:
                continue
            action = {}
            for e in signs:
                f = [0]*3
                for i in range(3):
                    f[sigma[i]] = parity*eta[i]*e[i]
                action[e] = tuple(f)
            actions.append(action)
            if sigma == (0,2,1) and eta == (1,1,1):
                conjugation = action
    check(len(actions) == 8 and all(len({g[e] for g in actions}) == 8 for e in signs),
          "the specialized D4 acts regularly on all eight kernels")
    check(all(len({frozenset(g[e] for e in pair) for g in actions}) == 4 for pair in pairs),
          "the D4 action is transitive on the four unpolarized classes")
    check(sum(conjugation[e] == e for e in signs) == 0 and
          sum(frozenset(conjugation[e] for e in pair) == pair for pair in pairs) == 2,
          "complex conjugation fixes two unpolarized classes and no polarization kernel")

    # CM boundary example: E:y^2=x^3+1, H=< (u,sqrt(-3)) >, u^3=-4.
    u = S.symbols("u")
    division3 = 3*u**4+12*u
    check(S.rem(division3, u**3+4, u) == 0,
          "the CM counterexample kernel has order three")
    velu_a, velu_b = -30*u*u, S.Integer(253)
    phi_x = x+6*u*u/(x-u)-12/(x-u)**2
    morphism_numerator = S.together((x**3+1)*S.diff(phi_x, x)**2
                                   - phi_x**3-velu_a*phi_x-velu_b).as_numer_denom()[0]
    check(S.rem(S.expand(morphism_numerator), u**3+4, u) == 0,
          "the explicit degree-three Velu x map and derivative y map satisfy the target equation")
    j_velu = 1728*4*velu_a**3/(4*velu_a**3+27*velu_b**2)
    j_numerator = S.together(j_velu+12288000).as_numer_denom()[0]
    check(S.rem(j_numerator, u**3+4, u) == 0,
          "the Velu quotient has rational j=-12288000")
    j_rational = S.Rational(1728)*4*(-120)**3/(4*(-120)**3+27*506**2)
    check(j_rational == -12288000 and S.Poly(u**3+4, u, extension=S.sqrt(-3)).is_irreducible,
          "a rational target model exists although the chosen kernel field has degree three")

    # The finite Hom^0 character has image mu_6, while the target's integral
    # automorphisms are only +/-1.  This checks the exact quotient mu_6/mu_2
    # in Proposition rd-cyclic-kernel-bound, not merely its numerical bound.
    v, zeta = S.symbols("v zeta")
    check(S.Poly(v**6-2, v, extension=S.sqrt(-3)).is_irreducible,
          "the isogeny character is realized over a cyclic degree-six Kummer extension")

    def reduce_cm(expression):
        numerator = S.together(expression).as_numer_denom()[0]
        return S.rem(S.rem(S.expand(numerator), v**6-2, v),
                     zeta**2-zeta+1, zeta).expand()

    phi_v = phi_x.subs(u, -v**4)
    target_x = v*v*phi_v
    target_y_factor = v**3*S.diff(phi_v, x)
    check(reduce_cm(v**4*velu_a.subs(u, -v**4)+120) == 0 and
          reduce_cm(v**6*velu_b-506) == 0,
          "scaling the Velu quotient by (v^2,v^3) gives the fixed rational target")
    check(reduce_cm(target_x.subs(v, zeta*v)-
                    target_x.subs(x, zeta**2*x)) == 0 and
          reduce_cm(target_y_factor.subs(v, zeta*v)-
                    zeta**3*target_y_factor.subs(x, zeta**2*x)) == 0,
          "sigma(f_v)=f_v o (zeta^2*x,zeta^3*y) holds as an exact rational-map identity")
    check([j for j in range(6)
           if S.rem(zeta**(4*j)-1, zeta**2-zeta+1, zeta) == 0] == [0, 3],
          "the kernel stabilizer in mu_6 is exactly +/-1, with quotient C3")


if __name__ == "__main__":
    verify_relative_definition_fields()


def verify_discriminant_quaternionic_curve():
    """Exact D12 discriminant and quaternion certificates, 2026-11-30.

    These certify polynomial, lattice, and endomorphism-matrix identities.
    Generic Picard rank, ampleness, and finite monodromy use the geometric
    proofs in subsection '判別曲線上の四元数乗法と有限monodromy' of the paper.
    """
    import sympy as s
    from sympy.matrices.normalforms import smith_normal_form as snf

    def check(condition, label):
        assert condition, label
        print("PASS:", label)

    def identical(expression):
        return s.cancel(expression) == 0

    t, u, a, b = s.symbols("t u a b")
    D = (4*(a+b)-1)**3+432*a*b
    specialization = {a: (1+t)**3/32, b: (1-t)**3/32}
    at, bt = specialization[a], specialization[b]
    check(identical(D.subs(specialization)) and
          identical(6*(at-bt)/(2*(at+bt)+1)-t),
          "the nodal discriminant cubic has the stated rational normalization")
    ss, dd = s.symbols("ss dd")
    check(identical(D.subs({a: (ss+dd)/2, b: (ss-dd)/2})
                    -((2*ss+1)**2*(16*ss-1)-108*dd**2)),
          "the sum-difference equation separates the two branches of the node")
    check(D.subs({a: -s.Rational(1,4), b: -s.Rational(1,4)}) == 0 and
          s.diff(D,a).subs({a: -s.Rational(1,4), b: -s.Rational(1,4)}) == 0 and
          s.diff(D,b).subs({a: -s.Rational(1,4), b: -s.Rational(1,4)}) == 0 and
          s.hessian(D,(a,b)).subs({a: -s.Rational(1,4), b: -s.Rational(1,4)}).det() != 0,
          "the finite discriminant singularity is an ordinary node")

    P = 4*(1+u)*(a*u+b)-u
    Q = s.expand(P*P-64*a*b*u*(1+u)**2)
    check(identical(s.discriminant(Q,u)+2**20*a**3*b**3*D),
          "the residual quartic discriminant is -2^20 a^3 b^3 D")
    Pt, Qt = P.subs(specialization), Q.subs(specialization)
    residual = (t+1)**4*u*u+2*(t*t-1)*(t*t+7)*u+(t-1)**4
    linear = (t+1)*u+t-1
    u0 = (1-t)/(1+t)
    check(identical(Qt-linear**2*residual/64) and
          identical(s.discriminant(residual,u)-64*(t*t-1)**2*(t*t+3)),
          "the double root and the two residual roots have the stated factorization")
    check(identical(residual.subs(u,u0)+12*(t-1)**2) and
          identical(Pt.subs(u,u0)+(t-1)**2/2),
          "the double root is separated from the residual roots and has P nonzero")
    xR = 24*bt*u*(1+u)
    check(identical((xR-3*u*Pt).subs(u,u0)+3*(t-1)**3/(t+1)**2),
          "R avoids the new I2 node and contributes no extra height correction")
    A, B = -6*u*Pt, 576*at*bt*u**3*(1+u)**2
    Ap, Bp = -2*A, A*A-4*B
    c4 = 16*(A*A-3*B)
    c4p = 16*(Ap*Ap-3*Bp)
    check(identical(c4.subs(u,u0)-36*(t-1)**6/(t+1)**2) and
          identical(c4p.subs(u,u0)-576*(t-1)**6/(t+1)**2),
          "c4 is nonzero at the new I2 and I4 fibers")
    delta = 16*B*B*Bp
    deltap = 256*B*Bp*Bp
    check(identical(delta.subs(u,u0)) and
          identical(s.diff(delta,u).subs(u,u0)) and
          s.factor(s.diff(delta,u,2).subs(u,u0)) != 0 and
          all(identical(s.diff(deltap,u,j).subs(u,u0)) for j in range(4)) and
          s.factor(s.diff(deltap,u,4).subs(u,u0)) != 0,
          "the new discriminant orders are exactly two on X and four on Y")
    check(identical((6*u*u).subs(u,u0)-6*(t-1)**2/(t+1)**2) and
          Bp.subs(u,-1) == 36 and Ap.subs(u,-1) == -12,
          "R-prime avoids the new node; at the old I2, T-prime is smooth and R-prime nodal")
    check(identical(Qt.subs(t,0)-(u-1)**2*(u*u-14*u+1)/64) and
          identical(Q.subs({a: -s.Rational(1,4), b: -s.Rational(1,4)})
                    -(u*u+u+1)**2),
          "the two diagonal specializations have the recorded repeated factors")

    # Gram is the explicit saturated old NS lattice certified above, not a
    # conjectural diagonal form for the new rank-three transcendental lattice.
    new_ns = s.diag(Gram,-2)
    check(new_ns.det() == 24 and
          [abs(x) for x in snf(new_ns,domain=ZZ).diagonal()] == [1]*16+[2,2,6],
          "adding the orthogonal fiber root gives determinant 24 and the stated discriminant group")
    order_two_squares = {
        (s.Rational(i*i,2)-s.Rational(j*j,6)) % 2
        for i,j in ((1,0),(0,3),(1,3))
    }
    check(order_two_squares == {s.Rational(1,2),s.Integer(1)} and
          s.Rational(3,2) not in order_two_squares,
          "the old discriminant form has no order-two vector of square -1/2")
    check([n for n in range(1,25) if 24 % (n*n) == 0] == [1,2] and
          [n for n in range(1,25) if 192 % (n*n) == 0] == [1,2,4,8] and
          2**3*24 == 192,
          "the section-index constraints and the rank-three pushforward determinant agree")

    Ea = s.Matrix([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]])
    Eb = s.Matrix([[0,0,0,1],[0,0,3,0],[0,-3,0,0],[-1,0,0,0]])
    r, k, v, w = s.symbols("r k v w")
    Ec = s.Matrix([[0,r,v,w],[-r,0,-3*w,-v],[-v,3*w,0,k],[-w,v,-k,0]])
    rho, iota = Ea.inv()*Eb, Ea.inv()*Ec
    norm = r*k+v*v-3*w*w
    expected = s.Matrix([[v,-3*w,0,-k],[w,-v,k,0],
                         [0,r,v,w],[-r,0,-3*w,-v]])
    check(iota == expected and rho*rho == 3*s.eye(4) and
          (iota*iota-norm*s.eye(4)).applyfunc(s.expand) == s.zeros(4) and
          rho*iota+iota*rho == s.zeros(4),
          "the integral Riemann-form matrices give rho^2=3, iota^2=-1, and anticommutation on norm=-1")
    check(s.factor((Ea+Eb+Ec).det()-(norm+2)**2) == 0 and Ea.det() == 1,
          "the new positive square-two class has unimodular alternating form")
    check([(x,y) for x in range(3) for y in range(3) if (x*x+y*y) % 3 == 0] == [(0,0)],
          "the mod-three step for anisotropy of x^2+y^2-3z^2 is exact")


if __name__ == "__main__":
    verify_discriminant_quaternionic_curve()


def verify_d12_integral_lattice():
    from fractions import Fraction
    from itertools import product
    from math import isqrt

    import sympy as s
    from sympy.matrices.normalforms import smith_normal_form
    from sympy.polys.domains import ZZ

    def check(condition, label):
        assert condition, label
        print("PASS:", label)

    U = s.Matrix([[0, 1], [1, 0]])
    W = s.diag(2, 2, -6)
    L = W/2
    check(W.det() == -24 and L.det() == -3 and
          [abs(v) for v in smith_normal_form(W, domain=ZZ).diagonal()] == [2, 2, 6],
          "the integral diagonal candidate has the prescribed determinant and discriminant group")

    # Explicit index-three odd-unimodular gluing of diag(1,1,-3)+<3>.
    pre_glue = s.diag(1, 1, -3, 3)
    glue_basis = s.eye(4)
    glue_basis[:, 3] = s.Matrix([0, 0, s.Rational(2, 3), s.Rational(1, 3)])
    M = glue_basis.T*pre_glue*glue_basis
    check(glue_basis.det() == s.Rational(1, 3) and M.det() == -1 and
          all(v.q == 1 for v in M) and M[3, 3] == -1,
          "the three-primary gluing is integral odd unimodular of index three")
    diagonal_basis = s.eye(4)
    diagonal_basis[3, 2] = -2
    J = s.diag(1, 1, 1, -1)
    e = s.Matrix([0, 0, -2, 3])
    check(diagonal_basis.det() == 1 and diagonal_basis.T*M*diagonal_basis == J and
          (e.T*M*e)[0] == 3 and M*e == s.Matrix([0, 0, 0, 1]),
          "the gluing contains a primitive square-three vector with complement L")

    root = s.Matrix([1, 1, 1, 1])
    reflection = s.eye(4)-root*(root.T*J)
    check(reflection.T*J*reflection == J and reflection.det() == -1 and
          reflection*s.Matrix([2, 0, 0, 1]) == s.Matrix([1, -1, -1, 0]),
          "the Lorentzian square-two reflection gives the terminal square-three reduction")

    def reduce_square_three(v):
        v = tuple(abs(a) for a in v)
        while v[3] > 0:
            a, b, c, d = v
            inner = a+b+c-d
            nxt = tuple(abs(z-inner) for z in v)
            assert sum(z*z for z in nxt[:3])-nxt[3]**2 == 3
            assert nxt[3] < d
            v = nxt
        assert v == (1, 1, 1, 0)

    count = 0
    for a in range(25):
        for b in range(a+1):
            for c in range(b+1):
                d2 = a*a+b*b+c*c-3
                if d2 < 0:
                    continue
                d = isqrt(d2)
                if d*d == d2:
                    reduce_square_three((a, b, c, d))
                    count += 1
    check(count > 0,
          f"bounded descent check for {count} square-three vectors with positive coordinates at most 24")

    A2_minus_one = s.Matrix([[2, -1, 0], [-1, 2, 0], [0, 0, -1]])
    basis = s.Matrix([[1, 0, 1], [0, 1, -1], [1, -1, 3]])
    check(basis.det() == 1 and basis.T*A2_minus_one*basis == L,
          "A2 plus <-1> is integrally diagonalized by the stated unimodular basis")

    U3 = s.diag(U, U, U)
    n_basis, t_basis = s.zeros(6, 3), s.zeros(6, 3)
    for i in range(3):
        n_basis[2*i, i] = t_basis[2*i, i] = 1
        n_basis[2*i+1, i] = -1 if i < 2 else 3
        t_basis[2*i+1, i] = 1 if i < 2 else -3
    check(n_basis.T*U3*n_basis == s.diag(-2, -2, 6) and
          t_basis.T*U3*t_basis == W and n_basis.T*U3*t_basis == s.zeros(3) and
          [abs(v) for v in smith_normal_form(n_basis, domain=ZZ).diagonal()] == [1]*3 and
          [abs(v) for v in smith_normal_form(t_basis, domain=ZZ).diagonal()] == [1]*3 and
          abs(s.Matrix.hstack(n_basis, t_basis).det()) == 24,
          "the complementary NS and T embeddings in 3U are primitive with total gluing index 24")

    def finite_form(moduli, diagonal):
        elements = tuple(product(*(range(m) for m in moduli)))

        def q(x):
            return sum(Fraction(diagonal[i])*x[i]*x[i] for i in range(len(x))) % 2

        def add(x, y):
            return tuple((x[i]+y[i]) % moduli[i] for i in range(len(x)))

        def multiple(a, x):
            return tuple((a*x[i]) % moduli[i] for i in range(len(x)))

        zero = (0,)*len(moduli)
        gens = tuple(tuple(int(i == j) for i in range(len(moduli))) for j in range(len(moduli)))
        candidates = [tuple(x for x in elements
                            if multiple(moduli[i], x) == zero and q(x) == q(gens[i]))
                      for i in range(len(moduli))]
        isometries = []
        for images in product(*candidates):
            action = []
            for element in elements:
                image = zero
                for coeff, generator_image in zip(element, images):
                    image = add(image, multiple(coeff, generator_image))
                action.append(image)
            if len(set(action)) == len(elements) and all(q(x) == q(y) for x, y in zip(elements, action)):
                isometries.append(tuple(elements.index(y) for y in action))
        return elements, q, tuple(isometries)

    elements_W, qW, OqW = finite_form((2, 2, 6), (Fraction(1, 2), Fraction(1, 2), Fraction(-1, 6)))
    check(len(OqW) == 12 and
          {x for x in elements_W if all((2*x[i]) % (2, 2, 6)[i] == 0 for i in range(3))
           and qW(x) == Fraction(1, 2)} == {(1, 0, 0), (0, 1, 0), (0, 0, 3)},
          "the full ternary discriminant isometry group has order twelve and three half-square vectors")

    def action_on_discriminant(matrix, diagonal):
        moduli = tuple(abs(int(x)) for x in diagonal)
        elements = tuple(product(*(range(m) for m in moduli)))
        result = []
        for element in elements:
            # e_i/moduli_i is a valid representative, including negative diagonal entries.
            vector = s.Matrix([s.Rational(element[i], moduli[i]) for i in range(len(moduli))])
            image = matrix*vector
            coordinates = [image[i]*moduli[i] for i in range(len(moduli))]
            assert all(v.q == 1 for v in coordinates)
            target = tuple(int(coordinates[i]) % moduli[i] for i in range(len(moduli)))
            result.append(elements.index(target))
        return tuple(result)

    def generated_permutations(generators):
        identity = tuple(range(len(generators[0])))
        group, queue = {identity}, [identity]
        while queue:
            current = queue.pop()
            for generator in generators:
                nxt = tuple(generator[current[i]] for i in range(len(identity)))
                if nxt not in group:
                    group.add(nxt)
                    queue.append(nxt)
        return group

    swap = s.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    flip = s.diag(1, 1, -1)
    v = s.Matrix([1, 2, 1])
    R = s.eye(3)-v*(v.T*L)
    check(all(g.T*W*g == W for g in (swap, flip, R)) and
          generated_permutations([action_on_discriminant(g, (2, 2, -6)) for g in (swap, flip, R)])
          == set(OqW),
          "the displayed integral matrices surject onto every discriminant isometry")

    V = s.diag(U, 2, -6)
    delta = s.Matrix([1, -1, 0, 0])
    K_to_V = s.Matrix([[1, 1, 0, 0], [-1, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    check(abs(K_to_V.det()) == 2 and K_to_V.T*V*K_to_V == s.diag(-2, W),
          "the old rank-four lattice is the index-two gluing of the root and its ternary complement")

    w = s.Matrix([2, 1, 1])
    Rstar = s.eye(3)-w*(w.T*L)
    Gstar = K_to_V*s.diag(1, Rstar)*K_to_V.inv()
    expected = s.Matrix([[-1, -2, -2, 6], [-2, -1, -2, 6],
                         [-1, -1, 0, 3], [-1, -1, -1, 4]])
    check(Gstar == expected and Gstar.T*V*Gstar == V and Gstar*delta == delta,
          "the root stabilizer reflection has the asserted integral rank-four matrix")

    elements_V, qV, OqV = finite_form((2, 6), (Fraction(1, 2), Fraction(-1, 6)))

    def old_discriminant_action(g):
        action = []
        for a, b in elements_V:
            image = g*s.Matrix([0, 0, s.Rational(a, 2), s.Rational(b, 6)])
            assert image[0].q == image[1].q == 1
            target = (int(2*image[2]) % 2, int(6*image[3]) % 6)
            action.append(elements_V.index(target))
        return tuple(action)

    Gflip = s.diag(1, 1, 1, -1)
    check(len(OqV) == 4 and
          generated_permutations([old_discriminant_action(Gstar), old_discriminant_action(Gflip)]) == set(OqV),
          "the standard root stabilizer surjects onto the old discriminant group of order four")
    check({qV(x) for x in elements_V if x != (0, 0) and (2*x[0] % 2, 2*x[1] % 6) == (0, 0)}
          == {Fraction(1, 2), Fraction(1)},
          "no old discriminant order-two element can give a divisible square-minus-two root")

    positive_root = s.Matrix([1, 1, 0, 0])
    negative_root = s.Matrix([1, 1, 1, 1])
    for root in (positive_root, negative_root):
        norm = (root.T*V*root)[0]
        reflection = s.eye(4)-(2/norm)*root*(root.T*V)
        check(abs(norm) == 2 and reflection.T*V*reflection == V and reflection*delta == delta and
              old_discriminant_action(reflection) == tuple(range(12)),
              "a signed root reflection fixes delta and lies in the discriminant kernel")


def verify_d12_integral_qm_order():
    from itertools import product
    import sympy as S


    def rank_mod2(matrix):
        rows = [[int(x) % 2 for x in matrix.row(i)] for i in range(matrix.rows)]
        rank = 0
        for col in range(matrix.cols):
            pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
            if pivot is None:
                continue
            rows[rank], rows[pivot] = rows[pivot], rows[rank]
            for i in range(len(rows)):
                if i != rank and rows[i][col]:
                    rows[i] = [x ^ y for x, y in zip(rows[i], rows[rank])]
            rank += 1
        return rank


    def kernel_mod2(matrix):
        return {
            x for x in product(range(2), repeat=matrix.cols)
            if all(int(y) % 2 == 0 for y in matrix * S.Matrix(x))
        }


    r, s, v, w = S.symbols("r s v w")
    root = r*s + v*v - 3*w*w + 1
    groebner = S.groebner([root], r, s, v, w, domain=S.QQ)
    J = S.Matrix([[0, 3, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 3, 0]])
    K = S.Matrix([[v, -3*w, 0, -s], [w, -v, s, 0],
                  [0, r, v, w], [-r, 0, -3*w, -v]])
    I = S.eye(4)
    alpha = (I + K + J + K*J)/2
    eta, zeta = J+K, J*K-K
    kappa = eta*zeta-I
    Ea = S.Matrix([[0, 0, 1, 0], [0, 0, 0, 1],
                   [-1, 0, 0, 0], [0, -1, 0, 0]])
    Eb, Ec = Ea*J, Ea*K
    Ed = Ea+Eb+Ec


    def vanishes(matrix):
        assert all(groebner.reduce(S.expand(x))[1] == 0 for x in matrix)


    identities = [
        J**2-3*I, K**2+I, J*K+K*J,
        alpha**2-alpha-I,
        K*alpha-alpha+I+J, J*alpha+alpha-2*I-J+K,
        alpha*K-K+alpha-J, alpha*J-alpha-I-K,
        eta**2-2*I, zeta**2-2*I, (eta-zeta)**2-2*I,
        eta*zeta+zeta*eta-2*I,
        eta*zeta+zeta-eta-I-K,
        2*eta-eta*zeta-zeta+I-J,
        K.T*Ea*K+Ea, K.T*Eb*K-Eb, K.T*Ec*K+Ec,
        eta.T*Ed-Ed*eta, zeta.T*Ed-Ed*zeta,
        eta.T*Ed*eta-2*Ed, zeta.T*Ed*zeta-2*Ed,
        zeta*eta-(I-J-3*K+J*K),
        (eta-zeta)*eta-(I+J+3*K-J*K),
        (eta-zeta)*zeta-(-I+J+3*K-J*K),
        kappa**2+3*I, kappa.T*Ed+Ed*kappa,
    ]
    for identity in identities:
        vanishes(identity)

    q = [I, J, K, J*K]
    trace_gram = S.Matrix([[S.trace(a*b)/2 for b in q] for a in q])
    vanishes(trace_gram-S.diag(2, 6, -2, 6))
    assert S.diag(2, 6, -2, 6).det() == -144

    x, y, z = S.symbols("x y z")
    e_square = -2*x*x+6*y*y-2*z*z
    de = -2*x+6*y-2*z
    assert S.expand(de**2-2*e_square-8*((x-y)**2+(x-y)*(z-y)+(z-y)**2)) == 0

    aa, bb, cc, dd = S.symbols("aa bb cc dd")
    generic_q = aa*I+bb*eta+cc*zeta+dd*kappa
    # Under root=0, Ed^{-1}=(J+K-I) Ea^{-1}; avoid rational-function inversion.
    q_dagger = (J+K-I)*Ea.inv()*generic_q.T*Ed
    rosati_difference = S.trace(q_dagger*generic_q)/4 - (aa*aa+2*(bb*bb+bb*cc+cc*cc)+3*dd*dd)
    for coefficient in S.Poly(S.expand(rosati_difference), aa, bb, cc, dd).coeffs():
        assert groebner.reduce(coefficient)[1] == 0
    primitive_pure_basis = S.Matrix([[1, 0, 1], [1, -1, 3], [0, 1, -1]])
    assert abs(primitive_pure_basis.det()) == 1
    assert [(b,c) for b,c in product(range(-2,3),repeat=2) if b*b+b*c+c*c==1] == [(-1,0),(-1,1),(0,-1),(0,1),(1,-1),(1,0)]

    parities = []
    Wbasis = S.Matrix([[1, 0], [1, 0], [0, 1], [0, 1]])
    for rr, ss, vv, ww in product(range(2), repeat=4):
        if (rr*ss+vv+ww+1) % 2 or (rr, ss) == (0, 0):
            continue
        parities.append((rr, ss, vv, ww))
        KK = K.subs({r: rr, s: ss, v: vv, w: ww})
        basis = S.Matrix.hstack(*[S.Matrix(list(a)) for a in (I, J, KK, J*KK)])
        assert rank_mod2(basis) == 4
        LL = S.Matrix([[vv+ww, ss], [rr, vv+ww]])
        assert all(int(a) % 2 == 0 for a in KK*Wbasis-Wbasis*LL)
        assert rank_mod2(LL+S.eye(2)) == 1
        assert all(int(a) % 2 == 0 for a in (LL+S.eye(2))**2)
        NN = (I+KK)*(I+J)
        assert rank_mod2(NN) == 1
        ee, zz = J+KK, J*KK-KK
        kernels = [kernel_mod2(a) for a in (ee, zz, ee-zz)]
        assert all(len(a) == 4 for a in kernels)
        assert all(len(kernels[a] & kernels[b]) == 2 for a, b in ((0, 1), (0, 2), (1, 2)))
        assert len(kernels[0] & kernels[1] & kernels[2]) == 2
    assert len(parities) == 6

    print(f"PASS: {len(identities)} symbolic matrix identities; trace discriminant; Humbert/Rosati forms;")
    print("      all 6 admissible parity cases, unique invariant line, three Richelot kernels.")


def verify_d12_qm_neighbors():
    import itertools
    import sympy as S

    count = 0


    def check(value, label):
        nonlocal count
        assert value, label
        count += 1
        print("PASS QM neighbors:", label)


    I = S.eye(4)
    Ea = S.Matrix([[0, 0, 1, 0], [0, 0, 0, 1],
                   [-1, 0, 0, 0], [0, -1, 0, 0]])
    Eb = S.Matrix([[0, 0, 0, 1], [0, 0, 3, 0],
                   [0, -3, 0, 0], [-1, 0, 0, 0]])
    J = Ea.inv()*Eb
    Eh = Ea+Eb
    P = [S.Matrix([[S.Rational(1,2), 0, 0, 0],
                   [S.Rational(1,2), 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]),
         S.Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                   [0, 0, S.Rational(1,2), 0], [0, 0, S.Rational(1,2), 1]]),
         S.Matrix([[S.Rational(1,2), 0, 0, 0],
                   [S.Rational(1,2), 1, 0, 0],
                   [S.Rational(1,2), 0, 1, 0],
                   [S.Rational(1,2), 0, 0, 1]])]
    W = [S.Matrix([1, 1, 0, 0]), S.Matrix([0, 0, 1, 1]),
         S.Matrix([1, 1, 1, 1])]
    representatives = [(2, 1, 0, 1), (-2, 1, 1, 0),
                       (1, 2, 0, 1), (1, -2, 1, 0),
                       (1, -1, 0, 0), (1, 1, 1, 1)]


    def integral(M):
        return all(a.q == 1 for a in M)


    for r, s, v, w in representatives:
        assert r*s+v*v-3*w*w == -1
        K = S.Matrix([[v, -3*w, 0, -s], [w, -v, s, 0],
                      [0, r, v, w], [-r, 0, -3*w, -v]])
        Ec = Ea*K
        star = [i for i in range(3) if all(int(a) % 2 == 0 for a in K*W[i]-W[i])]
        assert len(star) == 1
        star = star[0]
        for i in range(3):
            for a, b, c in itertools.product(range(2), repeat=3):
                descent = integral(P[i].T*(a*Ea+b*Eb+c*Ec)*P[i])
                expected = (a+b+c) % 2 == 0 if i == star else (a+b) % 2 == 0 and c == 0
                assert descent == expected
        check(True, f"full NS descent for parity {tuple(n % 2 for n in (r,s,v,w))}")
        for i in range(3):
            matrices = [P[i].inv()*M*P[i] for M in (I, J, K, K*J)]
            valid = []
            for a, b, c, d in itertools.product(range(4), repeat=4):
                M = (a*matrices[0]+b*matrices[1]+c*matrices[2]+d*matrices[3])/2
                actual = integral(M)
                expected = (a % 2 == b % 2 == c % 2 == d % 2) if i == star else (
                    all(n % 2 == 0 for n in (a,b,c,d)) and (c-d) % 4 == 0)
                assert actual == expected
                if actual:
                    valid.append((a,b,c,d))
            assert len(valid) == (32 if i == star else 8)
            assert (P[i].T*Eh*P[i]).det() == 1
        check(True, f"all half-integral order residues for root {(r,s,v,w)}")
        other = [i for i in range(3) if i != star]
        isom = P[other[1]].inv()*K*P[other[0]]
        check(integral(isom) and isom.det() == 1,
              f"integral isomorphism of the two nonmaximal quotients for root {(r,s,v,w)}")

    G = S.diag(-2, 6, -2)
    star_basis = S.Matrix([[1,3,2],[1,1,1],[0,0,-1]])
    other_basis = S.Matrix([[1,3,0],[1,1,0],[0,0,2]])
    Gstar = star_basis.T*G*star_basis/2
    Gother = other_basis.T*G*other_basis/2
    check(abs(star_basis.det()) == 2 and Gstar == S.Matrix([[2,0,1],[0,-6,-3],[1,-3,-2]])
          and Gstar.det() == 12, "saturated maximal-branch NS basis and determinant 12")
    check(abs(other_basis.det()) == 4 and Gother == S.diag(2,-6,-4)
          and Gother.det() == 48, "saturated two other NS bases and determinant 48")

    K = S.Matrix([[0,0,0,1],[0,0,-1,0],[0,1,0,0],[-1,0,0,0]])
    Ec = Ea*K
    alpha = (I+K)*(I+J)/2
    nu = -K*(I+J)
    check(Eh*alpha == 2*Ea+Eb-Ec and alpha.T*Eh == Eh*alpha
          and alpha*alpha-alpha-I == S.zeros(4), "Humbert 5 action on the maximal branch")
    check(nu == I+J-2*alpha and nu.T*Eh == Eh*nu and nu*nu == 2*I,
          "Humbert 8 action on the maximal branch")
    check(J.T*Eh == Eh*J and J*J == 3*I, "Humbert 12 action on the maximal branch")
    SB = [I, J, K+K*J, 2*K]
    SM = S.Matrix.hstack(*[S.Matrix(list(M)) for M in SB])
    for L in SB:
        for R in SB:
            coeff = SM.gauss_jordan_solve(S.Matrix(list(L*R)))[0]
            assert integral(coeff)
    trace = S.Matrix([[(L*R).trace()/2 for R in SB] for L in SB])
    check(trace.det() == -24**2, "nonmaximal order closure and reduced discriminant 24")
    a,b,c,e = S.symbols('a b c e')
    g = a*I+b*J+c*K+e*K*J
    norm = S.expand((Eh.inv()*g.T*Eh*g).trace()/4)
    check(S.expand(norm-(a*a+3*b*b+2*(c*c-3*c*e+3*e*e))) == 0,
          "positive Rosati trace form for h")
    check(K.T*Eh*K == -Ea+Eb and 2*Eh-(3*Ea+Eb) == -Ea+Eb,
          "the two induced principal polarizations differ by 2 theta minus beta")
    print(f"All {count} QM-neighbor certificate groups passed.")


def verify_d12_finite_inertia():
    from itertools import permutations, product
    from math import gcd
    from functools import reduce
    import sympy as S

    u, v, t, lam, r, ss, xx, yy, zz = S.symbols("u v t lam r ss xx yy zz")
    passed = []


    def same(lhs, rhs):
        assert S.cancel(lhs - rhs) == 0, S.factor(lhs - rhs)


    def ok(name):
        passed.append(name)
        print(f"[{len(passed):02d}] {name}")


    def coeffs(aa, bb, uu):
        pp = 4 * bb * (1 + uu) + uu * (-1 + 4 * aa * (1 + uu))
        return -6 * uu * pp, 576 * aa * bb * uu**3 * (1 + uu)**2


    def invariants(aa, bb):
        return 16 * (aa**2 - 3 * bb), 16 * bb**2 * (aa**2 - 4 * bb)


    def order_at(poly, var, point, infinity_weight=None):
        poly = S.Poly(S.expand(poly), var)
        if point == S.oo:
            return infinity_weight - poly.degree()
        shifted = S.Poly(S.expand(poly.as_expr().subs(var, var + point)), var)
        return min(monom[0] for monom, coeff in shifted.terms() if coeff != 0)


    # 1. Parameter and elliptic-base substitutions.
    aa = (1 + t)**3 / 32
    bb = (1 - t)**3 / 32
    same(aa.subs(t, (1 - lam) / (1 + lam)), 1 / (4 * (1 + lam)**3))
    same(bb.subs(t, (1 - lam) / (1 + lam)), lam**3 / (4 * (1 + lam)**3))
    ok("lambda parameter and cubic coefficient formulas")

    # 2. The model has polynomial coefficients in lambda and uses only sqrt(lambda).
    aa_lam, bb_lam = 1 / (4 * (1 + lam)**3), lam**3 / (4 * (1 + lam)**3)
    al, bl = coeffs(aa_lam, bb_lam, lam * v)
    scale = lam**3 / (1 + lam)**4
    AL = -6 * (1 + lam) * v * (v**2 - 3 * (1 + lam) * v + lam)
    BL = 36 * (1 + lam)**2 * v**3 * (1 + lam * v)**2
    same(al / scale, AL)
    same(bl / scale**2, BL)
    ok("polynomial Weierstrass family at t=1")

    # 3. Relative two-form: du/dv times dx/dX divided by the y multiplier.
    xs = ss**6 / (1 + ss**2)**4
    ys = ss**9 / (1 + ss**2)**6
    same(xs**3, ys**2)
    same(ss**2 * xs / ys, (1 + ss**2)**2 / ss)
    ok("exact Hodge multiplier at t=1")

    # 4. Central discriminant and valuations at all four fibers.
    A0, B0 = AL.subs(lam, 0), BL.subs(lam, 0)
    c4, disc = invariants(A0, B0)
    same(A0**2 - 4 * B0, 36 * v**3 * (v - 1)**2 * (v - 4))
    same(disc, 2**10 * 3**6 * v**9 * (v - 1)**2 * (v - 4))
    for point, expected in [(0, (3, 9)), (S.oo, (2, 12)), (1, (0, 2)), (4, (0, 1))]:
        got = (order_at(c4, v, point, 8), order_at(disc, v, point, 24))
        assert got == expected, (point, got)
    ok("III*, I6*, I2, I1 central valuation certificate")

    # 5. Swapping a,b and inverting the elliptic base is exact.
    a_var, b_var = S.symbols("a_var b_var")
    AO, BO = coeffs(a_var, b_var, u)
    AS, BS = coeffs(b_var, a_var, u)
    same(AO.subs(u, 1 / u) * u**4, AS)
    same(BO.subs(u, 1 / u) * u**8, BS)
    ok("t=-1 is carried to t=1 by the exact symmetry")

    # 6. Infinity: a=(r+1)^3/(32r^3), b=(r-1)^3/(32r^3).
    ar, br = coeffs((r + 1)**3 / (32 * r**3), (r - 1)**3 / (32 * r**3), u)
    AR = -S.Rational(3, 4) * u * ((r - 1)**3 * (1 + u) + u * (r + 1)**3 * (1 + u) - 8 * r**3 * u)
    BR = S.Rational(9, 16) * (r**2 - 1)**3 * u**3 * (1 + u)**2
    same(ar * r**3, AR)
    same(br * r**6, BR)
    ok("regular Weierstrass family at infinity")

    # 7. Exact two-form multiplier for r=s^2.
    same((ss**-6)**3, (ss**-9)**2)
    same(ss**-6 / ss**-9, ss**3)
    ok("exact Hodge multiplier at infinity")

    # 8. Three I2* fibers and no other discriminant zeros.
    AI, BI = AR.subs(r, 0), BR.subs(r, 0)
    c4i, disci = invariants(AI, BI)
    same(AI, -S.Rational(3, 4) * u * (u**2 - 1))
    same(BI, -S.Rational(9, 16) * u**3 * (u + 1)**2)
    same(AI**2 - 4 * BI, S.Rational(9, 16) * u**2 * (u + 1)**4)
    same(disci, S.Rational(3**6, 2**8) * u**8 * (u + 1)**8)
    for point in (0, -1, S.oo):
        assert (order_at(c4i, u, point, 8), order_at(disci, u, point, 24)) == (2, 8)
    ok("three I2* central valuation certificate")

    # 9. Full two-torsion on the infinity center.
    same(xx**3 + AI * xx**2 + BI * xx,
         xx * (xx - S.Rational(3, 4) * u**2 * (u + 1))
            * (xx + S.Rational(3, 4) * u * (u + 1)))
    assert S.Rational(2 * 4 * 2, 2**2) == 4
    assert S.Rational(4**3, 4**2) == 4
    ok("central torsion factorizations and NS determinant 4")

    # 10. The residual discriminant is a simple zero at both nodal parameters.
    qres = (t + 1)**4 * u**2 + 2 * (t**2 - 1) * (t**2 + 7) * u + (t - 1)**4
    dres = S.factor(S.discriminant(qres, u))
    same(dres, 64 * (t**2 - 1)**2 * (t**2 + 3))
    assert S.rem(S.diff(dres, t), t**2 + 3, t) == 2048 * t
    same(qres.subs(u, (1 - t) / (1 + t)), -12 * (t - 1)**2)
    ok("simple transverse A1 collision at t=+/-sqrt(-3)")

    # 11. Nodal central full two-torsion and fiber discriminant.
    AN, BN = coeffs(-S.Rational(1, 4), -S.Rational(1, 4), u)
    same(xx**3 + AN * xx**2 + BN * xx, xx * (xx + 6 * u**2) * (xx + 6 * u * (u + 1)**2))
    c4n, discn = invariants(AN, BN)
    qnode = u**2 + u + 1
    same(AN**2 - 4 * BN, 36 * u**2 * qnode**2)
    for point, expected in [(0, (2, 8)), (-1, (0, 4)), (S.oo, (2, 8))]:
        assert (order_at(c4n, u, point, 8), order_at(discn, u, point, 24)) == expected
    assert S.rem(c4n, qnode, u) != 0
    assert S.rem(discn, qnode**2, u) == 0
    ok("nodal center 2I2*+I4+2I2")

    # 12. R remains away from both new nodes, and its saturation index is 1 or 2.
    XR, YR = -6 * u * (u + 1), -6 * S.sqrt(6) * u**2 * (u + 1)
    same(YR**2, XR**3 + AN * XR**2 + BN * XR)
    same(XR - (-6 * u**2), -6 * u)
    assert S.gcd(u, qnode) == 1
    indices = [nn for nn in range(1, 13) if S.Rational(12, nn**2).q == 1]
    assert indices == [1, 2]
    assert S.Rational(256, 16) * S.Rational(3, 4) == 12
    ok("nodal section height input and finite saturation candidates")

    # 13. Enumerate reduced positive even binary lattices of determinant 4 and 12.
    def binary_forms(determinant):
        forms = []
        for aa in range(1, int(S.sqrt(S.Rational(determinant, 3))) + 1):
            for bb in range(aa + 1):
                cc = S.Rational(determinant + bb**2, 4 * aa)
                if cc.q == 1 and cc >= aa:
                    forms.append((2 * aa, bb, 2 * int(cc)))
        return forms

    assert binary_forms(4) == [(2, 0, 2)]
    assert binary_forms(12) == [(2, 0, 6), (4, 2, 4)]
    assert {(x*x + 3*y*y - 2*z*z) % 3 for x in (1, 2) for y in range(3) for z in (1, 2)} == {2}
    ok("complete reduced binary-lattice candidates")

    # 14. The exponent-six discriminant and determinant-four complement force splitting.
    possibilities = [(dd, S.Rational(dd**2, 6)) for dd in (1, 2, 3, 6)
                     if S.Rational(dd**2, 6).q == 1 and int(S.Rational(dd**2, 6)) % 2 == 0]
    assert possibilities == [(6, S.Integer(6))]
    ok("primitive negative complement: norm -6 and divisibility 6")

    # 15. Both reflection types in the now determined integral T.
    G = S.diag(2, 2, -6)
    delta = S.Matrix([1, 1, 1])
    vv = S.Matrix([0, 0, 1])
    ref = lambda w: S.eye(3) - 2 * w * (w.T * G) / (w.T * G * w)[0]
    M_node, M_end = ref(delta), -ref(vv)
    for MM in (M_node, M_end):
        assert MM.T * G * MM == G and MM**2 == S.eye(3)
        assert all(z.q == 1 for z in (MM - S.eye(3)) * G.inv())
    assert any(z.q != 1 for z in -2 * G.inv())
    assert S.factor(M_node.charpoly(zz).as_expr()) == (zz - 1)**2 * (zz + 1)
    assert S.factor(M_end.charpoly(zz).as_expr()) == (zz - 1) * (zz + 1)**2
    ok("two involution types, trivial discriminant action, and exclusion of -Id")

    # 16. Primitive A1 orthogonal complement equals the determinant-twelve lattice.
    K = S.Matrix([[1, 2], [-1, 1], [0, 1]])
    assert delta.T * G * K == S.zeros(1, 2)
    assert K.T * G * K == S.Matrix([[4, 2], [2, 4]])
    minors = [int(K.extract(rows, [0, 1]).det()) for rows in [(0, 1), (0, 2), (1, 2)]]
    assert reduce(gcd, minors) in (1, -1)
    assert reduce(gcd, [abs(int(z)) for z in G * delta]) == 2
    assert reduce(gcd, [abs(int(z)) for z in G * vv]) == 6
    ok("primitive A1 complement and both divisibilities")

    # 17. Finite diagram certificate for the NS marking.
    d6edges = {tuple(sorted(edge)) for edge in [(0, 2), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6)]}
    auts = []
    for perm in permutations(range(7)):
        if perm[0] != 0 or perm[6] != 6:
            continue
        if {tuple(sorted((perm[a], perm[b]))) for a, b in d6edges} == d6edges:
            auts.append(perm)
    assert auts == [tuple(range(7))]
    c4edges = {tuple(sorted((j, (j + 1) % 4))) for j in range(4)}
    auts = []
    for perm in permutations(range(4)):
        if perm[0] != 0 or perm[1] != 1 or perm[2] != 2:
            continue
        if {tuple(sorted((perm[a], perm[b]))) for a, b in c4edges} == c4edges:
            auts.append(perm)
    assert auts == [tuple(range(4))]
    ok("affine D6 and I4 graph markings have trivial stabilizer")

    # 18. The full H2 characteristic polynomials use the fixed rank-19 NS.
    same((zz - 1)**19 * M_node.charpoly(zz).as_expr(), (zz - 1)**21 * (zz + 1))
    same((zz - 1)**19 * M_end.charpoly(zz).as_expr(), (zz - 1)**20 * (zz + 1)**2)
    ok("rank-22 characteristic polynomials")

    assert len(passed) == 18
    print("All 18 exact groups passed.")


def verify_d12_triangle_group():
    from itertools import product
    from math import isqrt
    import sympy as s

    def check(condition, label):
        assert condition, label
        print("PASS:", label)

    G = s.diag(1, 1, -3)
    W = 2*G
    s1 = s.diag(1, -1, 1)
    s2 = s.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    s3 = s.Matrix([[-2, 0, 3], [0, 1, 0], [-1, 0, 2]])
    check(all(g.T*G*g == G and g*g == s.eye(3) and g.det() == -1 for g in (s1, s2, s3)),
          "the three chamber reflections are integral involutive isometries")

    normals = s.Matrix([[0, -1, 3], [-1, 1, 0], [0, 0, 1]])
    gram = normals.T*G*normals
    check(gram == s.Matrix([[1, -1, 0], [-1, 2, -3], [0, -3, 6]]) and
          all(g == s.eye(3)-2*normals[:, i]*(normals[:, i].T*G)/gram[i, i]
              for i, g in enumerate((s1, s2, s3))),
          "the side normals have squared cosine data 1/2, 0, 3/4")

    A, B, C = s1*s2, s2*s3, s3*s1
    check(all(g**m == s.eye(3) and all(g**k != s.eye(3) for k in range(1, m))
              for g, m in ((A, 4), (B, 6), (C, 2))) and A*B*C == s.eye(3),
          "the holomorphic generators have exact orders four, six, two and product one")

    c = s.symbols("c")
    check(s.expand(9*(c-1)**2-(6*c*c-6)-3*(c-1)*(c-5)) == 0,
          "the Dirichlet comparison inequality reduces to 3(c-1)(c-5)")
    small = {}
    for c in (2, 3, 4):
        small[c] = {(a, b) for a in range(2*c) for b in range(2*c)
                    if a*a+b*b == 3*c*c-3}
    check(small == {2: {(3, 0), (0, 3)}, 3: set(), 4: {(6, 3), (3, 6)}} and
          s3*s.Matrix([0, 0, 1]) == s.Matrix([3, 0, 2]),
          "all small-height norm-minus-three vectors and the square faces are exact")

    count = 0
    for height in range(1, 81):
        for aa in range(2*height):
            bb2 = 3*height*height-3-aa*aa
            if bb2 < 0:
                continue
            bb = isqrt(bb2)
            if bb*bb != bb2 or bb > aa:
                continue
            a, b, c = aa, bb, height
            while c > 1:
                a, b = sorted((abs(a), abs(b)), reverse=True)
                assert a > c
                new_a, new_c = -2*a+3*c, 2*c-a
                assert 0 < new_c < c
                a, c = new_a, new_c
                assert a*a+b*b-3*c*c == -3
            assert a == b == 0
            count += 1
    check(count > 0,
          f"bounded full-group descent check for {count} sorted vectors of height at most 80")

    two_basis = (s.Matrix([s.Rational(1, 2), 0, 0]),
                 s.Matrix([0, s.Rational(1, 2), 0]),
                 s.Matrix([0, 0, s.Rational(1, 2)]))
    three_generator = s.Matrix([0, 0, s.Rational(1, 3)])

    def integral(v):
        return all(x.q == 1 for x in v)

    def discr_action(matrix):
        perm = []
        for vector in two_basis:
            matches = [i for i, target in enumerate(two_basis) if integral(matrix*vector-target)]
            assert len(matches) == 1
            perm.append(matches[0])
        signs = [eps for eps in (1, -1) if integral(matrix*three_generator-eps*three_generator)]
        assert len(signs) == 1
        return tuple(perm), signs[0]

    identity = ((0, 1, 2), 1)
    center = ((0, 1, 2), -1)
    expected = (identity, ((1, 0, 2), 1), ((2, 1, 0), -1))
    check(tuple(discr_action(g) for g in (s1, s2, s3)) == expected and
          discr_action(-s.eye(3)) == center,
          "the reflection discriminant images and the nontrivial central image of minus identity agree")

    def compose(g, h):
        return tuple(g[0][h[0][i]] for i in range(3)), g[1]*h[1]

    generators = [discr_action(g) for g in (A, B, C)]
    group, queue = {identity}, [identity]
    while queue:
        current = queue.pop()
        for generator in generators:
            nxt = compose(generator, current)
            if nxt not in group:
                group.add(nxt)
                queue.append(nxt)
    check(len(group) == 12 and len({g[0] for g in group}) == 6 and discr_action(B**3) == center,
          "even words map onto S3 times C2 and the projective quotient has order six")

    # Normal subgroup index six: d is the order in S3 of the local generator.
    cover = [(2, 2, 3, 1), (4, 2, 3, 2), (6, 3, 2, 2)]
    check(all(points == 6//d and upstairs == m//d for m, d, points, upstairs in cover) and
          sum(points for m, d, points, upstairs in cover if upstairs == 2) == 5 and
          6*(2-s.Rational(1, 2)-s.Rational(3, 4)-s.Rational(5, 6)) == -s.Rational(1, 2),
          "the index-six cover has five order-two points and orbifold Euler characteristic minus one half")

    root = s.Matrix([1, 1, 1])
    r = s.eye(3)+2*root*(root.T*G)
    check(A**2 == s.diag(-1, -1, 1) and -B**3 == r and
          (A**2).det() == 1 and r.det() == -1 and
          discr_action(A**2) == discr_action(r) == identity,
          "the three order-four lifts and two order-six lifts have distinct integral involution types")
    center4 = s.Matrix.hstack(s.Matrix([1, 0, 0]), s.Matrix([0, 1, 0]))
    center6 = s.Matrix.hstack(s.Matrix([1, -1, 0]), s.Matrix([2, 1, 1]))
    check(center4.T*W*center4 == s.diag(2, 2) and
          center6.T*W*center6 == s.Matrix([[4, 2], [2, 4]]) and
          center6.T*W*root == s.zeros(2, 1),
          "the two elliptic lift types have the stated positive definite rank-two orthogonal complements")


def verify_d12_period_quotient():
    import sympy as S
    t=S.symbols('t')
    count=0

    def check(value,label):
        nonlocal count
        assert value,label
        count+=1
        print('PASS D12 period map:',label)

    sigma=-t
    tau=(t+3)/(1-t)
    J=(t*t+3)**3/(27*(t*t-1)**2)
    check(S.cancel(tau.subs(t,tau).subs(t,tau)-t)==0,'the second generator has order three')
    check(S.cancel(sigma.subs(t,sigma)-t)==0,'the first generator is an involution')
    check(S.cancel(J.subs(t,sigma)-J)==0 and S.cancel(J.subs(t,tau)-J)==0,'both generators preserve the degree-six quotient')
    M1=S.Matrix([[-1,0],[0,1]])
    M2=S.Matrix([[1,3],[-1,1]])
    def canonical(M):
        v=next(a for a in M if a)
        return tuple(S.cancel(a/v) for a in M)
    known={canonical(S.eye(2)):S.eye(2)}
    queue=[S.eye(2)]
    while queue:
        M=queue.pop()
        for A in (M1,M2):
            N=M*A;k=canonical(N)
            if k not in known:known[k]=N;queue.append(N)
    check(len(known)==6,'the projective Mobius group has exactly six elements')
    check(S.cancel(J-1-t*t*(t*t-9)**2/(27*(t*t-1)**2))==0,'the third branch fiber has three double points')
    num,den=S.fraction(S.factor(J))
    check(S.gcd(num,den)==1 and max(S.degree(num,t),S.degree(den,t))==6,'coprime quotient coordinates and degree six')
    check(S.factor(S.diff(J,t))==2*t*(t-3)*(t+3)*(t*t+3)**2/(27*(t-1)**3*(t+1)**3),'the finite critical divisor is exact')
    check(2*(3-1)+3*(2-1)+3*(2-1)==2*6-2,'Riemann-Hurwitz accounts for all branch points')
    check(-2+5*S.Rational(1,2)==S.Rational(1,2),'both marked orbifold canonical degrees are one half')
    G=S.diag(2,2,-6)
    V=S.Matrix([1,0,1]);B=S.Matrix([[0,3],[1,0],[0,1]])
    check(V.T*G*B==S.zeros(1,2) and B.T*G*B==S.diag(2,12),
          'the order-two triangle vertex has integral orthogonal complement <2,12>')
    print(f'All {count} D12 period-map certificate groups passed.')


if __name__ == "__main__":
    verify_d12_integral_lattice()
    verify_d12_integral_qm_order()
    verify_d12_qm_neighbors()
    verify_d12_finite_inertia()
    verify_d12_triangle_group()
    verify_d12_period_quotient()


def verify_d12_bg_comparison():
    from itertools import product
    import sympy as S

    GROUPS = []


    def zero(x):
        if isinstance(x, S.MatrixBase):
            return all(S.factor(a) == 0 for a in x)
        return S.factor(x) == 0


    def checked(name, condition):
        assert condition, name
        GROUPS.append(name)


    def multiply(x, y, a=-1, b=3):
        x0, x1, x2, x3 = x
        y0, y1, y2, y3 = y
        return S.Matrix([
            x0*y0 + a*x1*y1 + b*x2*y2 - a*b*x3*y3,
            x0*y1 + x1*y0 - b*x2*y3 + b*x3*y2,
            x0*y2 + x2*y0 + a*x1*y3 - a*x3*y1,
            x0*y3 + x3*y0 + x1*y2 - x2*y1,
        ]).applyfunc(S.expand)


    one, i, r, k = [S.eye(4)[:, z] for z in range(4)]
    alpha = (one+i+r+k)/2
    O_basis = S.Matrix.hstack(one, i, r, alpha)
    trace_form = S.diag(2, -2, 6, 6)
    checked("trace discriminants and index", trace_form.det() == -144
            and O_basis.det() == S.Rational(1, 2)
            and (O_basis.T*trace_form*O_basis).det() == -36)

    checked("maximal overorder is closed under multiplication",
            all(all(z.q == 1 for z in O_basis.inv()*multiply(x,y))
                for x in [one,i,r,alpha] for y in [one,i,r,alpha]))

    integral_norm_classes = [v for v in product(range(2),repeat=4)
                            if (v[0]**2+v[1]**2-3*v[2]**2-3*v[3]**2)%4 == 0]
    checked("unique nonzero half-integral norm class",
            integral_norm_classes == [(0,0,0,0),(1,1,1,1)])

    # On the basis (1,i,r,alpha), trd is 2 a+d.  Even trace therefore
    # recovers exactly R; its index-two basis has determinant 2 in O.
    even_trace_basis = S.diag(1,1,1,2)
    checked("R is the even-trace suborder",
            even_trace_basis.det() == 2 and
            all(z.q == 1 for z in O_basis*even_trace_basis) and
            (O_basis*even_trace_basis).det() == 1)

    M_basis = S.Matrix.hstack(r,k,3*i)
    norm_form = S.diag(1,1,-3,-3)
    checked("canonical pure lattice and norm",
            M_basis.T*norm_form*M_basis == S.diag(-3,-3,9)
            and all(z.q == 1 for z in trace_form*M_basis/6))

    mu = -3*i-k
    I = -i-k
    J = -r-3*i-k
    beta = (one+J)/2
    checked("BG quaternion generators and polarization element",
            multiply(I,I) == 2*one and multiply(J,J) == -3*one
            and zero(multiply(I,J)+multiply(J,I))
            and 2*J+multiply(I,J) == mu and multiply(mu,mu) == -6*one)

    BG_basis = S.Matrix.hstack(one,I,beta,multiply(I,beta))
    change = O_basis.inv()*BG_basis
    checked("BG integral order equals O",
            change.det() == 1 and all(z.q == 1 for z in change)
            and I == one+r-2*alpha and beta == one-i-alpha
            and multiply(I,beta) == r+i)

    def bar(x):
        return S.diag(1,-1,-1,-1)*x


    def inverse(x):
        n = multiply(x,bar(x))[0]
        return bar(x)/n


    mu_a = -k
    def dagger_mu(x,m):
        return multiply(multiply(inverse(m),bar(x)),m)

    checked("Rosati polarization change",
            all(zero(dagger_mu(x,mu) - multiply(multiply(inverse(one+r),
                               dagger_mu(x,mu_a)),one+r))
                for x in [one,i,r,k])
            and multiply(mu_a,one+r) == mu)

    def K(v):
        rr,ss,vv,ww=v
        return S.Matrix([[vv,-3*ww,0,-ss],
                         [ww,-vv,ss,0],
                         [0,rr,vv,ww],
                         [-rr,0,-3*ww,-vv]])


    def q(v):
        rr,ss,vv,ww=v
        return rr*ss+vv*vv-3*ww*ww


    def pairing(v,w):
        return S.expand(q(tuple(a+b for a,b in zip(v,w)))-q(v)-q(w))


    v=S.symbols("r1 s1 v1 w1")
    w=S.symbols("r2 s2 v2 w2")
    d=S.symbols("r0 s0 v0 w0")
    eye=S.eye(4)
    rho=S.Matrix([[0,3,0,0],[1,0,0,0],[0,0,0,1],[0,0,3,0]])
    checked("universal integral Clifford identities",
            zero(K(v)**2-q(v)*eye)
            and zero(K(v)*K(w)+K(w)*K(v)-pairing(v,w)*eye)
            and zero(K(v)*rho+rho*K(v)))

    checked("even Clifford products lie in the right commutant",
            zero(K(v)*K(w)*rho-rho*K(v)*K(w))
            and zero(K(v)*K(w)*K(d)-K(d)*K(v)*K(w)
                     -pairing(w,d)*K(v)+pairing(v,d)*K(w)))

    # A concrete lattice model is an additional check only.  The proof uses
    # the preceding universal identity and does not assume a lift of an H2 marking.
    delta=K((1,-1,0,0))
    p1=K((1,1,0,0))
    p2=K((0,0,1,0))
    p3=K((0,0,0,1))
    right_i=-p1*p2
    right_r=p2*p3
    left_alpha=(eye+delta+rho+delta*rho)/2
    right_alpha=(eye+right_i+right_r+right_i*right_r)/2
    e=S.eye(4)[:,0]
    Lambda_star=S.Matrix.hstack(e,delta*e,rho*e,left_alpha*e)
    checked("left and right maximal orders preserve the explicit quotient lattice",
            abs(Lambda_star.det()) == S.Rational(1,2)
            and all(all(z.q == 1 for z in Lambda_star.inv()*g*Lambda_star)
                    for g in [delta,rho,left_alpha,right_i,right_r,right_alpha]))

    omega_matrix=p1+S.I*p2
    IA=-p1*p2
    checked("actual Hodge kernel gives the Clifford complex structure",
            IA**2 == -eye and len(omega_matrix.nullspace()) == 2
            and all(zero((IA+S.I*eye)*xi) for xi in omega_matrix.nullspace()))

    t=S.symbols("t")
    D=t*t+3
    j=-16*(t*t-1)**2/D**3
    Jtri=D**3/(27*(t*t-1)**2)
    checked("degree-six invariant and branch divisor identities",
            zero(j+16/(27*Jtri))
            and zero(Jtri.subs(t,-t)-Jtri)
            and zero(Jtri.subs(t,(t+3)/(1-t))-Jtri)
            and zero(D**3-27*(t*t-1)**2-t*t*(t*t-9)**2))

    first=-6*j
    second=-2*(27*j+16)
    checked("Mestre squareclass reduction",
            zero(first/(6*D)-(4*(t*t-1)/D**2)**2)
            and zero(second/(-2*D)-(4*t*(t*t-9)/D**2)**2))

    # Explicit generators of (3,D) inside (6D,-2D), giving more than a
    # numerical check of a Hilbert-symbol identity.
    a,b=6*D,-2*D
    def m(x,y):
        return multiply(x,y,a,b)


    u,vq=i,r
    C=m(u,vq)/(2*D)
    E=m(3*one-C,u)/6
    checked("explicit quaternion isomorphism (6D,-2D)=(3,D)",
            zero(m(C,C)-3*one) and zero(m(E,E)-D*one)
            and zero(m(C,E)+m(E,C))
            and S.factor(S.Matrix.hstack(one,C,E,m(C,E)).det()) != 0)

    checked("constant quadratic splitting points and sextic field",
            zero(t*t-3*S.I**2-D)
            and zero(S.sqrt(3)**2-3)
            and zero((4*(t*t-1)/D**2)**2*(6*D)-first))

    x,s=S.symbols("x s")
    c=9*s*s-32
    f=((-4+3*s)*x**6+6*c*x**5+3*c*(28+9*s)*x**4-4*c*c*x**3
       +3*c*c*(28-9*s)*x*x+6*c**3*x-c**3*(4+3*s))
    checked("BG sextic discriminant", zero(S.discriminant(f,x)
            -2**39*3**12*s**6*c**15))

    disc_t=2**39*3**12*first**3*second**15
    expected= -2**129*3**15*t**30*(t*t-1)**6*(t*t-9)**30/D**54
    checked("pulled-back discriminant and three model degenerations",
            zero(disc_t-expected)
            and all(second.subs(t,u) == 0 for u in (0,3,-3)))

    print(f"PASS: {len(GROUPS)} exact check groups")
    for name in GROUPS:
        print(" - "+name)

if __name__ == "__main__":
    verify_d12_bg_comparison()


# Discriminant-12 explicit curves, polarized Hom modules and arithmetic descent.
# Each verification is isolated: helper names, imports and symbols stay local.


def verify_d12_v12_hom_polarization():
    'Exact Hom modules, conductor, Rosati forms and inverse degree-two quotients.'
    #!/usr/bin/env python3
    from itertools import product
    import sympy as S
    from sympy.matrices.normalforms import hermite_normal_form

    GROUPS = []


    def checked(name, condition):
        assert condition, name
        GROUPS.append(name)


    def zero(value):
        if isinstance(value, S.MatrixBase):
            return all(S.expand(entry) == 0 for entry in value)
        return S.expand(value) == 0


    def multiply(x, y):
        x0, x1, x2, x3 = x
        y0, y1, y2, y3 = y
        return S.Matrix([
            x0*y0-x1*y1+3*x2*y2+3*x3*y3,
            x0*y1+x1*y0-3*x2*y3+3*x3*y2,
            x0*y2+x2*y0-x1*y3+x3*y1,
            x0*y3+x3*y0+x1*y2-x2*y1,
        ]).applyfunc(S.expand)


    def conjugate(q):
        return S.diag(1, -1, -1, -1)*q


    def norm(q):
        return S.expand(multiply(q, conjugate(q))[0])


    def inverse(q):
        return conjugate(q)/norm(q)


    def rosati(q, mu):
        return multiply(multiply(inverse(mu), conjugate(q)), mu)


    one, i, r, k = [S.eye(4)[:, j] for j in range(4)]
    alpha = (one+i+r+k)/2
    eta = r+i
    zeta = -i-k
    J = -r-3*i-k
    beta = (one+J)/2
    mu_h = -3*i-k
    O = S.Matrix.hstack(one, i, r, alpha)
    P = S.Matrix.hstack(one+i, i+r, r+k, 2*one)

    checked("order and conductor bases",
            O.det() == S.Rational(1, 2)
            and abs(P.det()) == 2
            and all(z.q == 1 for z in O.inv()*P)
            and abs((O.inv()*P).det()) == 4)

    checked("conductor is a two-sided O ideal",
            all(all(z.q == 1 for z in P.inv()*multiply(x, y))
                and all(z.q == 1 for z in P.inv()*multiply(y, x))
                for x in P.columnspace() for y in O.columnspace()))

    for generator in (one+i, zeta):
        left = S.Matrix.hstack(*(multiply(generator, b) for b in O.columnspace()))
        right = S.Matrix.hstack(*(multiply(b, generator) for b in O.columnspace()))
        checked("left and right principal conductor: " + str(tuple(generator)),
                hermite_normal_form(left) == hermite_normal_form(P)
                and hermite_normal_form(right) == hermite_normal_form(P))

    products = S.Matrix.hstack(*(multiply(x, y)
                                for x in P.columnspace()
                                for y in P.columnspace()))
    checked("conductor square equals twice O",
            hermite_normal_form(products) == hermite_normal_form((2*O).applyfunc(S.Integer)))


    def f4_multiply(a, b):
        coeff0 = ((a & 1)*(b & 1)) ^ ((a >> 1)*(b >> 1))
        coeff1 = ((a & 1)*(b >> 1)) ^ ((a >> 1)*(b & 1)) ^ ((a >> 1)*(b >> 1))
        return coeff0 | (coeff1 << 1)


    def residue(q):
        c = O.inv()*q
        assert all(x.q == 1 for x in c)
        return (int(c[0]+c[1]+c[2]) % 2) | ((int(c[3]) % 2) << 1)


    checked("explicit F4 quotient and unit generator",
            all(residue(multiply(a, b)) == f4_multiply(residue(a), residue(b))
                for a in O.columnspace() for b in O.columnspace())
            and all(residue(a) == 0 for a in P.columnspace())
            and residue(beta) == 2
            and f4_multiply(2, 2) == 3
            and f4_multiply(2, 3) == 1)

    # The faithful mod-2 representation used in the manuscript is regular.
    # In the basis (1,X,Y,XY), multiplication is multiplication of monomials,
    # with X^2=Y^2=0.  This enumerates all elements, not a numerical sample.
    monomials = [(0, 0), (1, 0), (0, 1), (1, 1)]


    def regular_matrix(coefficients):
        matrix = [[0]*4 for _ in range(4)]
        for col, v in enumerate(monomials):
            for a, exponent in zip(coefficients, monomials):
                w = (v[0]+exponent[0], v[1]+exponent[1])
                if max(w) < 2:
                    matrix[monomials.index(w)][col] ^= a
        return matrix


    def binary_rank(matrix):
        rows = [sum(value << j for j, value in enumerate(row)) for row in matrix]
        rank = 0
        for col in range(4):
            pivot = next((j for j in range(rank, 4) if (rows[j] >> col) & 1), None)
            if pivot is None:
                continue
            rows[rank], rows[pivot] = rows[pivot], rows[rank]
            for j in range(4):
                if j != rank and ((rows[j] >> col) & 1):
                    rows[j] ^= rows[rank]
            rank += 1
        return rank


    ranks = {v: binary_rank(regular_matrix(v)) for v in product(range(2), repeat=4)}
    checked("all sixteen mod-2 elements and unique rank-one action",
            [v for v, rank in ranks.items() if rank == 1] == [(0, 0, 0, 1)]
            and {rank: list(ranks.values()).count(rank) for rank in (0, 1, 2, 4)}
            == {0: 1, 1: 1, 2: 6, 4: 8})

    a, b, c, e = S.symbols("a b c e", integer=True)
    q = a*one+b*i+c*r+e*k
    checked("reverse Hom denominator and norm parity",
            all(all(x.q == 1 for x in multiply(v, alpha))
                == (sum(v) % 2 == 0)
                for v in (S.Matrix(x) for x in product(range(2), repeat=4)))
            and norm(q) == a*a+b*b-3*c*c-3*e*e
            and all(int(norm(S.Matrix(v))) % 2 == sum(v) % 2
                    for v in product(range(2), repeat=4)))

    left_q = S.Matrix.hstack(*(multiply(q, x) for x in (one, i, r, k)))
    checked("determinant equals square of reduced norm",
            S.factor(left_q.det()-norm(q)**2) == 0
            and norm(zeta) == -2)

    checked("three Richelot generators and the order-six cycle",
            all(multiply(x, x) == 2*one for x in (eta, zeta, eta-zeta))
            and multiply(zeta, beta) == eta
            and multiply(eta, beta) == eta-zeta
            and multiply(eta-zeta, beta) == -zeta
            and multiply(beta, beta)-beta+one == S.zeros(4, 1)
            and multiply(multiply(beta, beta), beta) == -one)

    mu_d = multiply(-k, one+r+i)
    D0 = multiply(inverse(one+r+i), one+r)
    checked("polarized adjoint and the two pullback factors",
            mu_d == J and D0 == 2*one-zeta
            and multiply(mu_h, 2*one+zeta) == 2*J
            and multiply(2*one-zeta, 2*one+zeta) == 2*one
            and rosati(zeta, mu_h) == zeta)

    u = zeta-one
    checked("unit identifies both signs preserving the kernel",
            norm(u) == -1
            and multiply(u, zeta+one) == one
            and multiply(multiply(u, u), 2*one+zeta) == 2*one-zeta
            and residue(u) == 1)

    A, B, C, D = S.symbols("A B C D", real=True)
    kappa = -J
    q_polarized = A*one+B*eta+C*zeta+D*kappa
    trace_half = multiply(rosati(q_polarized, J), q_polarized)[0]
    checked("positive Rosati trace on the enlarged integral lattice",
            zero(trace_half-(A*A+2*(B*B+B*C+C*C)+3*D*D)))

    unit_candidates = []
    for AA, BB, CC, DD in product(range(-2, 3), repeat=4):
        if BB % 2 or CC % 2 or (AA-DD) % 2:
            continue
        if AA*AA+2*(BB*BB+BB*CC+CC*CC)+3*DD*DD == 4:
            unit_candidates.append((AA*one+BB*eta+CC*zeta+DD*kappa)/2)
    expected_units = [one, -one, beta, -beta, multiply(beta,beta), -multiply(beta,beta)]
    checked("complete positive-trace enumeration gives C6",
            {tuple(v) for v in unit_candidates} == {tuple(v) for v in expected_units}
            and all(multiply(rosati(v, J), v) == one for v in expected_units))

    v = b*i+c*r+e*k
    checked("unique symmetric square-root-two equation",
            multiply(mu_h, v)+multiply(v, mu_h) == 6*(b-e)*one
            and zero(multiply(v.subs(e,b), v.subs(e,b))-(2*b*b+3*c*c)*one)
            and [(bb,cc) for bb,cc in product(range(-1,2),repeat=2)
                 if 2*bb*bb+3*cc*cc == 2] == [(-1,0),(1,0)])

    # Pullback to NS(A), then blow up the ordinary double point of e.
    source_gram = S.diag(-2, 6, -2)
    pullbacks = S.Matrix([[1, 2], [1, 2], [0, 2]])
    target_gram = pullbacks.T*source_gram*pullbacks/2
    blowup_gram = S.diag(target_gram, S.Matrix([[-1]]))
    strict_transform = S.Matrix([0, 1, -2])
    point_divisor = S.Matrix([1, 0, -1])
    checked("curve correspondence intersection numbers",
            target_gram == S.Matrix([[2, 4], [4, 4]])
            and (strict_transform.T*blowup_gram*point_divisor)[0] == 2
            and (strict_transform.T*blowup_gram*strict_transform)[0] == 0
            and (strict_transform.T*blowup_gram*S.Matrix([0,0,1]))[0] == 2)

    for number, name in enumerate(GROUPS, 1):
        print(f"PASS {number:02d}: {name}")
    print(f"PASS: {len(GROUPS)} exact algebra groups; geometry and class-number inputs are proved/cited in the text.")


def verify_d12_v12_original_curve():
    'Original nonmaximal QM sextic and its three explicit Richelot self-correspondences.'
    import sympy as s


    def verify_original_qm_curve():
        a, b, h, x, z, m, t, r, w = s.symbols("a b h x z m t r w")
        count = 0

        def check(name, expression):
            nonlocal count
            assert s.cancel(expression) == 0, (name, s.factor(expression))
            count += 1
            print("PASS", name, flush=True)

        def reduce_h(expression):
            numerator, denominator = s.cancel(expression).as_numer_denom()
            return s.rem(numerator, h**2 - b**2 + b - 1, h) / denominator

        # Bending, Theorems 5.1 and 6.1: exact input and output normalization.
        N = a**3
        FN = ((N - 1) * x**6 - 6 * N * x**5 + 3 * (N + 1) * x**4
              - 8 * N**2 * x**3 + 3 * (N - 1) * x**2 + 6 * N * x + N + 1)
        U = -2 * (a**2 + a - 1) / (a - 1)
        V = 2 * a * (a + 1) / (a - 1)
        W = 4 * (a**4 - a**3 + 2 * a**2 + a + 1) / (a**2 + a + 1)
        S = (W * (U - V) * (U + V) + 4 * (V**2 + 4)) / (4 * U)

        def bending_sextic(u, v, ww, dd, variable):
            u, v, ww, dd = [s.factor(value) for value in (u, v, ww, dd)]
            ss = s.factor((ww * (u - v) * (u + v) + 4 * (v**2 + 4)) / (4 * u))
            quartic = sum(s.factor(value) * variable**power for power, value in enumerate([
                16/v**2 - 4*ss*u/v**2 + ww*u**2/v**2,
                -4*ss/v + 2*ww*u/v,
                -8/v + ss*u/v + ww,
                ss,
                1,
            ]))
            return s.factor(dd*(variable**2 + u*variable + v)*quartic)

        check("Bending input after x=X-1", FN.subs(x, x - 1)
              - bending_sextic(U, V, W, a**3 - 1, x))
        den = (U - V)**2 * (W * (V - 1) - 4 * V) + 4 * (V - 2)**2
        Up = s.factor(2 * (V - U + 2) / (U - 2))
        Vp = s.factor(2 * (U - V) / (U - 2))
        Wp = s.factor((W * (U - V) * (V**3 + V**2 * (U - 8)
                                 + 4 * (V * (U + 1) - U))
              + 4 * (V**4 - 8 * (V**3 - V**2 * (U + 1)
                                 + V * (U**2 - 2 * (U - 2)) - 2))) / den)
        Dp = s.factor((a**3 - 1) * (U - 2) * den / (4 * U * V * (V - 2)))
        check("Bending U prime", Up + 2 * (a + 2) * (2*a - 1)/(a**2 + 2*a - 2))
        check("Bending V prime", Vp - 2 * (2*a**2 + 2*a - 1)/(a**2 + 2*a - 2))
        check("Bending W prime", Wp - 4 * (3*a**2 - 5*a + 4)*(4*a**2 + 5*a + 3)/(8*a**4 - 4*a**3 + a + 4))
        check("Bending Delta prime", Dp - (a**2 + 2*a - 2)*(8*a**4 - 4*a**3 + a + 4))
        Az = ((a**2 + 2*a - 2)*z**2 - 2*(a + 2)*(2*a - 1)*z
              + 2*(2*a**2 + 2*a - 1))
        Bz = (8*a**4*z**4 - 40*a**4*z**3 + 72*a**4*z**2 - 56*a**4*z + 16*a**4
              - 4*a**3*(z - 1)**4 + a*(z - 2)**4 + 4*(z - 1)*(z - 2)**3)
        check("Bending output factors", bending_sextic(Up, Vp, Wp, Dp, z) - Az*Bz)
        F = (x**2 - 2*x - 2)*(x**4 - 4*x**3 - 8*m*x - 4*m)
        check("Mobius output is N twist of original curve",
              (x + a)**6 * (Az*Bz).subs(z, (x + 2*a)/(x + a)) - a**3*F.subs(m, a**6))

        # Smoothness and reciprocal parameter.
        check("sextic discriminant", s.discriminant(F, x) + 2**22*3**6*m**2*(m + 1)**6)
        check("quartic discriminant", s.discriminant(x**4 - 4*x**3 - 8*m*x - 4*m, x)
              + 2**12*3**3*m**2*(m + 1)**2)
        check("quadratic-quartic resultant",
              s.resultant(x**2 - 2*x - 2, x**4 - 4*x**3 - 8*m*x - 4*m, x)
              + 48*(m + 1)**2)
        check("reciprocal parameter isomorphism", x**6*F.subs(x, -2/x) - 8*m*F.subs(m, 1/m))

        # Three self-Richelot factorizations, with b^3=m and h^2=b^2-b+1.
        A = x**2 - 2*x - 2
        B = x**2 - 2*(1 + h)*x + 2*b*(b - 1 - h)
        C = x**2 - 2*(1 - h)*x + 2*b*(b - 1 + h)
        G = [A, B, C]
        H = [s.diff(G[(i+1) % 3], x)*G[(i+2) % 3]
             - G[(i+1) % 3]*s.diff(G[(i+2) % 3], x) for i in range(3)]
        det = s.Matrix([[s.expand(g).coeff(x, j) for j in range(3)] for g in G]).det()
        check("quartic splitting", reduce_h(B*C - (x**4 - 4*x**3 - 8*b**3*x - 4*b**3)))
        check("Richelot determinant", det - 8*h*(b**2 - b + 1))
        check("first Richelot quadratic", H[0] - 4*h*(x**2 + 2*b*x - 2*b**2))
        check("self-Richelot polynomial identity", reduce_h(
            4*b**3*s.prod(H) - det*x**6*F.subs(m, b**3).subs(x, 2*b/x)))

        def E(aa):
            return s.Matrix([[0, -1/aa], [-2*aa, 0]])

        def matrix_check(name, matrix, omega=False):
            for value in matrix:
                if omega:
                    numerator, denominator = s.cancel(value).as_numer_denom()
                    value = s.rem(numerator, w**2 + w + 1, w)/denominator
                check(name, value)

        matrix_check("differential square", E(a)**2 - 2*s.eye(2))
        matrix_check("three differential matrices sum to zero", E(a) + E(a*w) + E(a*w**2), True)
        matrix_check("mixed anticommutator", E(a)*E(a*w) + E(a*w)*E(a) + 2*s.eye(2), True)

        eta, zeta = E(a), -E(a*w)
        order_basis = [s.eye(2), eta, zeta, eta*zeta-s.eye(2)]
        trace_gram = s.Matrix([[s.trace(u*v) for v in order_basis] for u in order_basis])
        expected_gram = s.diag(2, s.Matrix([[4, 2], [2, 4]]), -6)
        gram_remainders = [s.rem(s.cancel(value).as_numer_denom()[0], w*w+w+1, w)
                           for value in trace_gram-expected_gram]
        determinant_remainder = s.rem(
            s.cancel(trace_gram.det()+144).as_numer_denom()[0], w*w+w+1, w)
        assert all(value == 0 for value in gram_remainders) and determinant_remainder == 0
        print("PASS: one exact matrix group for the trace Gram, determinant -144 and reduced discriminant 12.")

        # Parameter equation uses the independently established j(N) identity.
        mt = -((t-r)/(t+r))**3
        relation = -4*(mt+1)**2/(27*mt) + 16*(t**2-1)**2/(t**2+3)**3
        numerator, denominator = s.cancel(relation).as_numer_denom()
        check("parameter equation r^2=-3", s.rem(numerator, r**2+3, r)/denominator)
        numerator, denominator = s.cancel(mt+1 - 6*r*(t**2-1)/(t+r)**3).as_numer_denom()
        check("five deleted coefficient points", s.rem(numerator, r**2+3, r)/denominator)
        print(f"All {count} exact scalar identities passed.")

    verify_original_qm_curve()


def verify_d12_v12_original_arithmetic():
    'Arithmetic descent identities for the original nonmaximal QM curve.'
    import sympy as S

    def verify_original_arithmetic():
        count = 0
        def checked(label, condition):
            nonlocal count
            assert bool(condition), label
            count += 1
        def zero(expr):
            return S.cancel(expr) == 0
        def reduce_num(expr, generator, square):
            n = S.together(expr).as_numer_denom()[0]
            return S.expand(S.rem(n, generator**2-square, generator))
        x,z,t,r,h,m,k = S.symbols('x z t r h m k')
        def F(u, mm):
            return (u*u-2*u-2)*(u**4-4*u**3-8*mm*u-4*mm)
        checked('reciprocal geometric isomorphism',zero(x**6*F(-2/x,m)-8*m*F(x,1/m)))
        mt=-((t-r)/(t+r))**3
        jt=-16*(t*t-1)**2/(t*t+3)**3
        checked('m(t) and BG parameter',reduce_num(-4*(mt+1)**2/(27*mt)-jt,r,-3)==0)
        checked('conjugation sends m to inverse',zero(mt*mt.subs(r,-r)-1))
        M=S.Matrix([[0,-2],[1,0]])
        checked('PGL2 descent cocycle',M*M==-2*S.eye(2))
        Qi=S.Matrix([[S.I,0],[0,-S.I]])
        Qj=S.Matrix([[0,1],[-1,0]])
        Qk=Qi*Qj; aa=Qi+Qj+Qk;bb=Qi-Qj
        checked('Hamilton generator square -3',(aa*aa+3*S.eye(2)).applyfunc(S.simplify)==S.zeros(2))
        checked('Hamilton generator square -2',(bb*bb+2*S.eye(2)).applyfunc(S.simplify)==S.zeros(2))
        checked('Hamilton generators anticommute',(aa*bb+bb*aa).applyfunc(S.simplify)==S.zeros(2))
        checked('Hamilton generators span the algebra',S.Matrix.hstack(*[S.Matrix(4,1,list(v)) for v in [S.eye(2),aa,bb,aa*bb]]).det()!=0)
        checked('conic point over Q(sqrt(-3))',reduce_num(r*r+3,r,-3)==0)
        checked('conic point over Q(i)',1+3*S.I**2+2==0)
        a=1+S.I*r
        checked('norm of Mobius coefficient',reduce_num(a*a.subs(r,-r)+2,r,-3)==0)
        u=a*(z+r)/(z-r)
        checked('inverse Mobius map',zero(r*(u+a)/(u-a)-z))
        checked('equivariant Mobius map',reduce_num(u.subs(r,-r)+2/u,r,-3)==0)
        scale=(t+r)**3/a**3
        checked('scaling descent cocycle',reduce_num(scale.subs(r,-r)/scale-mt*a**6/8,r,-3)==0)
        # Compute the complete binary-form identity without rational expansion in m.
        rr=S.I*h; av=1-h
        X=av*(z+rr);Y=z-rr
        q=X*X-2*X*Y-2*Y*Y
        p=(t+rr)**3*(X**4-4*X**3*Y)+(t-rr)**3*(8*X*Y**3+4*Y**4)
        polynomial=S.rem(S.expand(q*p*(-5-3*h)/4),h*h-3,h).expand()
        checked('all descended coefficients in Q(i)[t]',not polynomial.has(h))
        kt=-4*S.I*t*(t*t-9)/(t*t-1)
        quintic=x*(x**4+8*x**3+k*x*x+16*x-4)
        checked('complete descent identity',zero(polynomial.subs(z,S.I*(x+1))-432*S.I*(t*t-1)*quintic.subs(k,kt)))
        checked('quintic discriminant',S.factor(S.discriminant(quintic,x))==-2**10*(k*k-432)**2)
        checked('coefficient discriminant identity',zero(kt*kt-432+16*(t*t+3)**3/(t*t-1)**2))
        checked('three smooth internal specializations',all(kt.subs(t,p)==0 for p in (0,3,-3)) and S.discriminant(quintic.subs(k,0),x)!=0)
        checked('original sextic discriminant',S.factor(S.discriminant(F(x,m),x))==-2**22*3**6*m*m*(m+1)**6)
        print(f'PASS: original-curve arithmetic and descent ({count} groups).')
        return count

    verify_original_arithmetic()


def verify_d12_v12_maximal_descent():
    'Constant quadratic-field models of the maximal-order quotient.'
    #!/usr/bin/env python3

    import sympy as sp


    def bg_binary(X, Z, s, c, odd_multiplier=1):
        return (
            (-4 + 3 * s) * X**6
            + 6 * odd_multiplier * c * X**5 * Z
            + 3 * c * (28 + 9 * s) * X**4 * Z**2
            - 4 * odd_multiplier * c**2 * X**3 * Z**3
            + 3 * c**2 * (28 - 9 * s) * X**2 * Z**4
            + 6 * odd_multiplier * c**3 * X * Z**5
            - c**3 * (4 + 3 * s) * Z**6
        )


    def sqrt3_form(X, beta, lam):
        return (
            (beta + 3) * X**6 + 6 * X**5
            + 3 * lam * (beta - 3) * X**4 - 8 * lam * X**3
            - 3 * lam**2 * (beta + 3) * X**2 + 6 * lam**2 * X
            - lam**3 * (beta - 3)
        )


    def reduced_numerator(expr, generator, square):
        numerator = sp.together(expr).as_numer_denom()[0]
        return sp.Poly(numerator, generator).rem(
            sp.Poly(generator**2 - square, generator)
        ).as_expr()


    def main():
        X, beta, v, t, z, w = sp.symbols("X beta v t z w")
        D = t**2 + 3
        lam = 2 / (beta**2 + 9)
        lam_t = 6 * (t**2 - 1)**2 / D**3
        beta_t_squared = t**2 * (t**2 - 9)**2 / (3 * (t**2 - 1)**2)
        assert sp.cancel(2 / (beta_t_squared + 9) - lam_t) == 0

        # The change of variables is exact even before imposing beta^2+9=2/v^2.
        g = sqrt3_form(X, beta, v**2)
        transformed = bg_binary(
            4 * beta * v * (X + v), X - v, 4 * v, -16 * beta**2 * v**2
        )
        assert sp.expand(transformed + 2**18 * beta**6 * v**7 * g) == 0
        forward_x = 4 * beta * v * (X + v) / (X - v)
        inverse_X = v * (forward_x + 4 * beta * v) / (forward_x - 4 * beta * v)
        assert sp.cancel(inverse_X - X) == 0

        actual_g = sqrt3_form(X, beta, lam)
        disc_g = sp.discriminant(actual_g, X)
        assert sp.cancel(disc_g + 2**21 * 3**12 * lam**13) == 0
        expected_t_disc = -2**34 * 3**25 * (t**2 - 1)**26 / D**39
        assert sp.cancel(-2**21 * 3**12 * lam_t**13 - expected_t_disc) == 0

        H = (X**2 + 2*X + 2) * (X**4 + 4*X**3 - 16*X**2 + 8*X + 4)
        assert sp.expand(243 * sqrt3_form(X/3, 0, sp.Rational(2, 9)) - H) == 0
        assert sp.discriminant(H, X) == -2**34 * 3**6

        # Independent conic-to-cubic identity with free coefficients.
        A, B, C, a0, c0, n, m = sp.symbols("A B C a0 c0 n m")
        Q = A + B*w
        cubic = 8 * (
            -4*A**3 + 24*c0*A*C**2
            + 3*n*a0*B*(A**2 + 2*c0*C**2)
            + 3*m*c0*C*A**2 - 2*m*c0**2*C**3
        )
        difference = sp.expand(bg_binary(Q, C, n*w, c0, m) - Q**3*cubic)
        difference = sp.Poly(difference, A).rem(
            sp.Poly(A**2 - a0*B**2 - c0*C**2, A)
        ).as_expr()
        difference = sp.Poly(difference, w).rem(sp.Poly(w**2-a0, w)).as_expr()
        assert sp.expand(difference) == 0

        # Explicit parametrization over Q(i), with no extra exceptional t values.
        I = sp.I
        U = -t*(z**2+3) + 6*I*z
        V = I*(z**2+3) - 2*t*z
        W = z**2-3
        assert sp.expand(U**2 - 3*V**2 - D*W**2) == 0
        At, Bt, Ct = 2*D*W, U+V, U+3*V
        assert sp.expand(At**2 - 6*D*Bt**2 + 2*D*Ct**2) == 0

        P = (
            -D*A*(A**2+12*D*C**2)
            + 18*(t**2-1)*B*(A**2-4*D*C**2)
            - 2*t*(t**2-9)*C*(3*A**2+4*D*C**2)
        )
        n_t = 4*(t**2-1)/D**2
        m_t = 4*t*(t**2-9)/D**2
        assert sp.cancel(cubic.subs({a0: 6*D, c0: -2*D, n: n_t, m: m_t}) - 32*P/D) == 0

        g0 = 3*I-t
        r = 3*(t-I)
        epsilon = 1-r/w
        Lplus, Lminus = g0*z-r+w, g0*z-r-w
        assert reduced_numerator(Ct-Lminus*Lplus/g0, w, 6*D) == 0
        assert reduced_numerator(At+Bt*w-2*D*epsilon*Lminus**2/g0**2, w, 6*D) == 0

        q = 2*D*epsilon/g0
        forward = m_t*q*Lminus/Lplus
        inverse = (r-w*(forward+m_t*q)/(forward-m_t*q))/g0
        assert sp.cancel(inverse-z) == 0
        determinant = 2*m_t*q*g0*w
        assert sp.cancel(determinant-4*m_t*D*epsilon*w) == 0

        P_t = sp.Poly(P.subs({A: At, B: Bt, C: Ct}), z, domain=sp.QQ_I.poly_ring(t))
        disc_P = P_t.discriminant()
        expected_P = -2**64 * 3**30 * (t**2-1)**6 * D**31
        assert sp.expand(disc_P-expected_P) == 0
        assert all(expected_P.subs(t, point) != 0 for point in (0, 3, -3))
        print(
            "PASS: exact sqrt(3) model and twist isomorphism; both sextic discriminants; "
            "Mestre parametrization and universal conic-cubic identity; "
            "Q(i) Mobius map and inverse; smooth CM24 specializations."
        )

    main()


def verify_d12_v12_bending_bg_invariants():
    'Direct normalized-transvectant computation and comparison of four Bending/BG invariants.'
    import sympy as S


    def verify_bending_bg_invariants():
        x, z, N, s, m = S.symbols("x z N s m")

        def transvectant(f, g, r):
            p = S.Poly(f, x, z).total_degree()
            q = S.Poly(g, x, z).total_degree()
            result = sum(
                (-1)**k * S.binomial(r, k)
                * S.diff(f, x, r-k, z, k)
                * S.diff(g, x, k, z, r-k)
                for k in range(r+1)
            )
            normalization = (S.factorial(p-r) * S.factorial(q-r)
                             / (S.factorial(p) * S.factorial(q)))
            return S.expand(normalization * result)

        def invariants(f):
            A = S.factor(transvectant(f, f, 6))
            H = transvectant(f, f, 4)
            B = S.factor(transvectant(H, H, 4))
            C = S.factor(transvectant(H, transvectant(H, H, 2), 4))
            D = S.factor(S.discriminant(f.subs(z, 1), x))
            return A, B, C, D

        def substitute_square(expression, variable, square):
            polynomial = S.Poly(expression, variable)
            if any(power[0] % 2 for power, coefficient in polynomial.terms()):
                raise AssertionError("The calculated invariant is not even")
            return S.factor(sum(coefficient * square**(power[0]//2)
                                for power, coefficient in polynomial.terms()))

        bending = (
            (N-1)*x**6 - 6*N*x**5*z + 3*(N+1)*x**4*z**2
            - 8*N**2*x**3*z**3 + 3*(N-1)*x**2*z**4
            + 6*N*x*z**5 + (N+1)*z**6
        )
        c = 9*s**2 - 32
        bg = (
            (-4+3*s)*x**6 + 6*c*x**5*z + 3*c*(28+9*s)*x**4*z**2
            - 4*c**2*x**3*z**3 + 3*c**2*(28-9*s)*x**2*z**4
            + 6*c**3*x*z**5 - c**3*(4+3*s)*z**6
        )
        bending_values = invariants(bending)
        bg_values = invariants(bg)
        v = 8*(m+1)**2/(9*m)
        Q = 2**15*(m-1)**6/m**4
        for name, weight, bending_value, bg_value in zip(
                ("A", "B", "C", "discriminant"), (1, 2, 3, 5),
                bending_values, bg_values):
            left = substitute_square(bg_value, s, v)
            right = Q**weight * substitute_square(bending_value, N, m)
            assert S.cancel(left-right) == 0, name
            print(f"PASS direct Bending/BG invariant {name}: factor Q^{weight}")
        print("PASS: four exact scalar identities from directly calculated A, B, C and discriminants.")

    verify_bending_bg_invariants()


if __name__ == "__main__":
    verify_d12_v12_hom_polarization()
    verify_d12_v12_original_curve()
    verify_d12_v12_original_arithmetic()
    verify_d12_v12_maximal_descent()
    verify_d12_v12_bending_bg_invariants()


"""Exact checks for the normalized discriminant-12 degree-two correspondence.

2026-11-30 / v2.0.  All calculations use rational function fields.
The script checks polynomial identities and differential matrices; it does
not replace the geometric proof about Jacobians, adjoints or polarizations.
"""


def verify_d13_correspondence():
    import sympy as s

    a, x, u, X, z, c = s.symbols("a x u X z c")
    scalar_count = 0
    matrix_count = 0

    def check(name, expression):
        nonlocal scalar_count
        assert s.cancel(expression) == 0, (name, s.factor(expression))
        scalar_count += 1
        print("PASS", name, flush=True)

    def matrix_check(name, actual, expected):
        nonlocal matrix_count
        assert all(s.cancel(v) == 0 for v in actual-expected), name
        matrix_count += 1
        print("PASS matrix group", name, flush=True)

    N = a**3
    FN = ((N-1)*x**6 - 6*N*x**5 + 3*(N+1)*x**4 - 8*N**2*x**3
          + 3*(N-1)*x**2 + 6*N*x + N+1)
    fm = (u**2-2*u-2)*(u**4-4*u**3-8*a**6*u-4*a**6)
    G = (a-1)*x**2-2*a**2*x+a+1

    p2 = 2*a**2*x**2+2*a**3*x+(a+1)*(x+1)**2
    p1 = 2*a*((a**3+1)*(x**2-1)+2*a**2*x*(x-1)-2*a*(a**3-1)*x)
    p0 = 2*a**3*((a+1)*x**2-2*a*x+(a-1)*(2*a**2+1))
    P = s.expand(p2*u**2+p1*u+p0)
    L = s.expand(p2*(a*(1-x)+x*u)+p1*x)
    q2, q1 = [s.Poly(P,x).nth(i) for i in (2,1)]
    Lt = s.expand(q2*(2*a-u+u*x)+q1*u)
    Px, Pu = s.diff(P,x), s.diff(P,u)
    R = -a**2*Px/L
    quotient_field = s.QQ.frac_field(a,x)
    Pu_poly = s.Poly(P,u,domain=quotient_field)

    def mod_p(expression):
        numerator = s.cancel(expression).as_numer_denom()[0]
        return s.rem(s.Poly(numerator,u,domain=quotient_field),Pu_poly).as_expr()

    check("curve identity with exact N twist", mod_p(N*fm*L**2-a**4*FN*Px**2))
    check("reverse correspondence identity", mod_p(a*Px*Pu-L*Lt))
    check("forward and transpose vertical ratios", mod_p(R*(-Pu/(a*Lt))-1))
    check("Bending kernel factor", s.rem(FN,G,x))

    # The trace formula for a quadratic p2*u^2+p1*u+p0 is
    # Tr(1/Pu)=0, Tr(u/Pu)=1/p2, Tr(u^2/Pu)=-p1/p2^2.
    check("first forward differential trace", (p2*x/a**2)/p2-x/a**2)
    check("second forward differential trace",
          (p2*x/a**2)*(-p1/p2**2)
          +(a*(1-x)*p2+p1*x)/(a**2*p2)-(1-x)/a)
    check("first transpose differential trace", (a*q2*u)/q2-a*u)
    check("second transpose differential trace",
          a*q2*u*(-q1/q2**2)+a*(q2*(2*a-u)+q1*u)/q2-(2*a**2-a*u))
    M = s.Matrix([[0,a**-2],[a**-1,-a**-1]])
    D = s.Matrix([[0,a],[2*a**2,-a]])
    eps_b = s.Matrix([[-1,-1],[-1,1]])
    eps_a = s.Matrix([[0,-1/a],[-2*a,0]])
    matrix_check("adjoint composition on maximal-order source", D*M,2*s.eye(2)+eps_b)
    matrix_check("composition on original curve", M*D,2*s.eye(2)+eps_a)
    check("determinant of adjoint composition", (D*M).det()-2)

    # Check the actual Bending Theorem 5.1 input and correspondence, not just
    # the resulting curve.  X=x+1 and z=(u+2a)/(u+a).
    U = -2*(a**2+a-1)/(a-1)
    V = 2*a*(a+1)/(a-1)
    W = 4*(a**4-a**3+2*a**2+a+1)/(a**2+a+1)

    def sextic(U,V,W,Delta,v):
        U,V,W,Delta = [s.factor(q) for q in (U,V,W,Delta)]
        S = s.factor((W*(U-V)*(U+V)+4*(V**2+4))/(4*U))
        coeffs = [16/V**2-4*S*U/V**2+W*U**2/V**2,
                  -4*S/V+2*W*U/V,-8/V+S*U/V+W,S,1]
        return s.factor(Delta*(v**2+U*v+V)*sum(
            s.factor(q)*v**i for i,q in enumerate(coeffs)))

    check("Bending input in shifted coordinate",
          sextic(U,V,W,N-1,X)-FN.subs(x,X-1))
    den = (U-V)**2*(W*(V-1)-4*V)+4*(V-2)**2
    Up = s.factor(2*(V-U+2)/(U-2))
    Vp = s.factor(2*(U-V)/(U-2))
    Wp = s.factor((W*(U-V)*(V**3+V**2*(U-8)+4*(V*(U+1)-U))
                  +4*(V**4-8*(V**3-V**2*(U+1)+V*(U**2-2*(U-2))-2)))/den)
    Dp = s.factor((N-1)*(U-2)*den/(4*U*V*(V-2)))
    Az = ((a**2+2*a-2)*z**2-2*(a+2)*(2*a-1)*z+2*(2*a**2+2*a-1))
    Bz = (8*a**4*z**4-40*a**4*z**3+72*a**4*z**2-56*a**4*z+16*a**4
          -4*a**3*(z-1)**4+a*(z-2)**4+4*(z-1)*(z-2)**3)
    check("exact output multiplier Delta prime",
          Dp-(a**2+2*a-2)*(8*a**4-4*a**3+a+4))
    check("Bending output equals Az Bz",sextic(Up,Vp,Wp,Dp,z)-Az*Bz)
    mobius = (u+2*a)/(u+a)
    check("output quadratic kernel transforms to H star",
          (u+a)**2*Az.subs(z,mobius)-a**2*(u**2-2*u-2))
    check("output quartic transformation",
          (u+a)**4*Bz.subs(z,mobius)-a*(u**4-4*u**3-8*a**6*u-4*a**6))
    check("exact output twist",
          (u+a)**6*(Az*Bz).subs(z,mobius)-N*fm)
    check("simultaneous N inverse twist gives original curve",
          (u+a)**6*(Az*Bz/N).subs(z,mobius)-fm)

    Phi = s.Matrix([
        [2*V*(U-2),2*V*(4-U),2*(U-2*(V-1))],
        [2*(U*(U-2)+V*(V-2)),2*(U*(V-U+2)-(V-2)**2),U*(U-V)-2*(V-2)],
        [V*(U+V-4),2*(2*V-U),U-V]
    ]).applyfunc(s.factor)
    old_P = sum(Phi[i,j]*X**i*z**j for i in range(3) for j in range(3))
    check("Bending bidegree polynomial specializes to P",
          old_P.subs({X:x+1,z:mobius})-2*P/((a-1)**2*(u+a)**2))

    psi1 = (2*(U**2-V*(V+2))*X**3
        -(U*V**2+(U+4)*(6*V-U*(U+2)))*X**2
        -(V**2*(4*V-U**2-16)+(U+2)*(2*V*(U+10)+U**3-4*(2*U**2-U+2)))*X
        -2*(4*V**3-(U+2)*((U+V**2)*(U+2)-V*(U**2-U+8))))
    psi2 = ((8*V-U*(U+V)*(V-U+2))*X**3
        +((U+V)*(U-V)*(U**2-2*V)-4*(3*V**2-8*V+U**2))*X**2
        +2*(4*V**2*(V-3)-(U+2)*(V**2*U+V*(U-8)-U*(U-1)*(U-2)))*X
        +2*V*(4*V**2-(U+2)*(V*(U+2)-U**2+2*(U-2))))
    psi1,psi2 = [s.factor(q.subs(X,x+1)) for q in (psi1,psi2)]
    old_R = s.factor((u+a)**3*(V-2)*(psi1*mobius+psi2)
        /(((x+1)**2+U*(x+1)+V)*sum(Phi[i,2]*(x+1)**i for i in range(3))**2))
    check("Bending vertical formula equals derivative formula",mod_p(old_R-R))

    # Differential normalization and field recovery.
    T = s.Matrix([[1,0],[1,1]])
    J = s.Matrix([[-a**2,-a],[-2*a**2,-a]])
    matrix_check("coordinate changes recover Bending forward differential",J*M,-T)
    matrix_check("coordinate changes recover Bending reverse differential",
                 T*D,s.Matrix([[-2,1],[2,-2]])*J)
    # For the untwisted F_N source put c^2=a, nu=c^3, N=c^6.
    matrix_check("extra twist differential over Q(c)",
                 c**3*M.subs(a,c**2),s.Matrix([[0,1/c],[c,-c]]))
    check("minimal-field recovery for normalized correspondence",1/M[1,0]-a)
    check("minimal-field recovery after removing target N twist",
          (c**3*M.subs(a,c**2))[1,0]-c)
    print(f"All {scalar_count} exact scalar identities and {matrix_count} matrix groups passed.",flush=True)


if __name__ == "__main__":
    verify_d13_correspondence()


"""Exact identities for the canonical Prym and its elliptic quotient."""

def verify_d12_v13_prym_legendre():
    import sympy as sp
    x, z, m, v, X, YE, t, r, T, b, kap = sp.symbols('x z m v X YE t r T b kap')
    count = 0

    def check(expr, label):
        nonlocal count
        assert sp.cancel(expr) == 0, label
        count += 1

    def mod_r(expr):
        num, den = sp.fraction(sp.cancel(expr))
        return sp.rem(num, r**2+3, r), den

    G0 = x*x-2*x-2
    G4 = x**4-4*x**3-8*m*x-4*m
    check(sp.discriminant(G0,x)-12, 'quadratic discriminant')
    check(sp.discriminant(G4,x)+2**12*3**3*m*m*(m+1)**2, 'quartic discriminant')
    check(sp.resultant(G0,G4,x)+48*(m+1)**2, 'branch resultant')
    xz=(z*z+2*z+3)/(2*z)
    wz=(z*z-3)/(2*z)
    H=z**8-12*z**6-64*(m+1)*z**5-(192*m+138)*z**4-192*(m+1)*z**3-108*z*z+81
    check(wz*wz-G0.subs(x,xz),'conic parametrization')
    check(16*z**4*G4.subs(x,xz)-H,'genus three equation')
    check(z**8*H.subs(z,3/z)-81*H,'deck involution')
    check(sp.diff(xz,z)*8*z**3/(z*z-3)-4*z,'first Prym differential')
    check(xz*sp.diff(xz,z)*8*z**3/(z*z-3)-2*(z*z+2*z+3),'second Prym differential')
    check(4*z*z*sp.diff(xz,z)-2*(z*z-3),'elliptic differential')
    XX=(v+x*x-2*x)/2
    YY=(x-1)*XX-x-m
    check(sp.rem(sp.expand(YY**2-XX**3-3*m*XX-m*(m-1)),v*v-G4,v),'quartic to cubic')
    check(((YY+XX+m)/(XX-1))-x,'inverse coordinate')
    numerator=sp.together((sp.diff(G4,x)/(2*v)+2*x-2)/2 * v-2*YY)
    check(sp.rem(sp.fraction(numerator)[0],v*v-G4,v),'Weierstrass differential')
    check(-16*(4*(3*m)**3+27*m*m*(m-1)**2)+432*m*m*(m+1)**2,'Weierstrass discriminant')
    check((-48*3*m)**3/(-432*m*m*(m+1)**2)-6912*m/(m+1)**2,'elliptic j')
    check((b-b*b)**3+3*b**3*(b-b*b)+b**3*(b**3-1),'two torsion roots')
    check((b**3+b-b*b)/(1-b+b*b)-b,'root generates cubic field')
    mm=-((t-r)/(t+r))**3
    delta=-6*(t-r)/(t+r)**2
    lam=(t+1)/2
    AL=-(t*t+3)/12
    BL=-t*(t*t-9)/108
    check((T*(T-1)*(T-lam)).subs(T,z+(1+lam)/3)-(z**3+AL*z+BL),'depressed Legendre cubic')
    check(mod_r(3*mm-delta**2*AL)[0],'Legendre A coefficient')
    check(mod_r(mm*(mm-1)-delta**3*BL)[0],'Legendre B coefficient')
    check(mod_r(6912*mm/(mm+1)**2-64*(t*t+3)**3/(t*t-1)**2)[0],'Legendre j after t pullback')
    I=kap*kap-432
    J=-2*kap*I
    check(6912*I**3/(4*I**3-J**2)-(1728-4*kap*kap),'quintic Prym elliptic j')
    check((1728-4*kap*kap).subs(kap,-4*sp.I*t*(t*t-9)/(t*t-1))-64*(t*t+3)**3/(t*t-1)**2,'quintic Prym t coordinate')
    assert sp.Matrix([[0,6,-12],[4,4,0],[0,2,4]]).det()==-192
    count += 1
    print(f'PASS: v1.13 Prym/Legendre {count} exact checks; geometry is proved in the manuscript.')

if __name__ == '__main__':
    verify_d12_v13_prym_legendre()


def verify_d12_v13_canonical_quotient():
    from itertools import product
    import sympy as S

    GROUPS = []


    def checked(name, assertion):
        assert assertion, name
        GROUPS.append(name)


    def mul(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return S.Matrix([
            a*e-b*f+3*c*g+3*d*h,
            a*f+b*e-3*c*h+3*d*g,
            a*g+c*e-b*h+d*f,
            a*h+d*e+b*g-c*f,
        ]).applyfunc(S.expand)


    one, i, r, ir = [S.eye(4)[:, j] for j in range(4)]
    eta, zeta = r+i, -i-ir
    kappa = mul(eta, zeta)-one
    beta0 = (one+kappa)/2
    R = S.Matrix.hstack(one, eta, zeta, kappa)
    O = S.Matrix.hstack(one, eta, zeta, beta0)
    checked("integral R basis and maximal overorder",
            abs(R.det()) == 1 and abs(O.det()) == S.Rational(1,2)
            and mul(kappa,kappa) == -3*one
            and mul(beta0,beta0)-beta0+one == S.zeros(4,1))

    T2 = S.Matrix([[0,-1],[1,1]])
    S2 = S.Matrix([[1,1],[0,-1]])
    TR = S.diag(S.Matrix([[1]]), T2, S.Matrix([[1]]))
    SR = S.diag(S.Matrix([[1]]), S2, S.Matrix([[-1]]))
    TO, SO = O.inv()*R*TR*R.inv()*O, O.inv()*R*SR*R.inv()*O


    def galois(q, matrix):
        return R*matrix*R.inv()*q


    checked("both Galois generators preserve quaternion multiplication",
            all(galois(mul(x,y),M) == mul(galois(x,M),galois(y,M))
                for M in (TR,SR) for x in R.columnspace() for y in R.columnspace()))
    checked("maximal overorder action is integral",
            all(v.q == 1 for M in (TO,SO) for v in M)
            and galois(beta0,TR) == beta0
            and galois(beta0,SR) == one-beta0)
    checked("faithful dihedral order twelve",
            TR**6 == S.eye(4) and SR**2 == S.eye(4)
            and SR*TR*SR == TR**-1
            and len({tuple(TR**j*SR**e) for j in range(6) for e in range(2)}) == 12)

    # Derive the new integral NS bases from the manuscript's (a0,b0,c0).
    old_gram = S.diag(-2,6,-2)
    U = S.Matrix([[1,2,1],[1,1,1],[1,1,2]])  # d, d*eta, d*zeta
    GA = U.T*old_gram*U
    pullback = S.diag(2,1,1)
    GP = pullback.T*GA*pullback/2
    checked("NS(A) basis and norm",
            abs(U.det()) == 1
            and GA == S.Matrix([[2,0,0],[0,-4,-2],[0,-2,-4]]))
    checked("saturated quotient NS and pullback parity",
            GP == S.Matrix([[4,0,0],[0,-2,-1],[0,-1,-2]])
            and GP.det() == 12 and abs(pullback.det()) == 2
            and (S.ones(1,3)*U) == S.Matrix([[3,4,4]]))

    T = S.diag(S.Matrix([[1]]),T2)
    F = S.diag(S.Matrix([[1]]),S2)
    checked("Galois isometries of the integral quotient NS",
            T.T*GP*T == GP and F.T*GP*F == GP
            and T**6 == S.eye(3) and F*T*F == T**-1)

    G = [T**j for j in range(6)] + [T**j*F for j in range(6)]
    G4 = [TR**j for j in range(6)] + [TR**j*SR for j in range(6)]
    index = {tuple(M):j for j,M in enumerate(G)}
    table = [[index[tuple(x*y)] for y in G] for x in G]


    def closure(generators):
        H = {0, *generators}
        while True:
            enlarged = H | {table[x][y] for x in H for y in H}
            if enlarged == H:
                return frozenset(H)
            H = enlarged


    subgroups = {frozenset({0})}
    while True:
        larger = subgroups | {closure(set(H)|{g}) for H in subgroups for g in range(12)}
        if larger == subgroups:
            break
        subgroups = larger


    def fixed_basis(matrices, dimension):
        equations = S.Matrix.vstack(*(M-S.eye(dimension) for M in matrices))
        return equations.nullspace()


    checked("all sixteen subgroups and fixed NS ranks",
            len(subgroups) == 16
            and all(len(fixed_basis([G[g] for g in H],3)) ==
                    (3 if len(H)==1 else 2 if len(H)==2 and next(iter(H-{0}),0)>=6 else 1)
                    for H in subgroups))

    vectors = [(1,0),(1,1),(0,1),(-1,2),(1,-1),(2,-1)]
    for j,(b,c) in enumerate(vectors):
        v = S.Matrix([0,b,c])
        Hbasis = S.Matrix.hstack(S.Matrix([1,0,0]),v)
        checked(f"reflection {j}: primitive fixed lattice",
                G[6+j]*v == v and S.gcd(b,c) == 1
                and len(fixed_basis([G[6+j]],3)) == 2
                and Hbasis.T*GP*Hbasis == S.diag(4,-2 if j%2==0 else -6))

    checked("odd reflection excludes all principal norms modulo three",
            not any((2*u*u-3*v*v-1)%3 == 0 for u,v in product(range(3),repeat=2)))

    six_principals = {tuple(T**j*S.Matrix([1,1,0])) for j in range(6)}
    checked("six elementary principal classes and their exact stabilizers",
            len(six_principals) == 6
            and all((S.Matrix(v).T*GP*S.Matrix(v))[0] == 2 for v in six_principals)
            and all(len([g for g in range(12) if G[g]*S.Matrix(v)==S.Matrix(v)]) == 2
                    for v in six_principals)
            and {g for v in six_principals for g in range(1,12)
                 if G[g]*S.Matrix(v)==S.Matrix(v)} == {6,8,10})

    generic_principal = S.Matrix([2,1,2])
    checked("principal class whose full field is L",
            (generic_principal.T*GP*generic_principal)[0] == 2
            and [g for g in range(12) if G[g]*generic_principal==generic_principal] == [0])

    # End invariants in R and O.  The candidate bases are saturated because
    # the displayed action matrices directly force all other coefficients.
    checked("full and rotational End invariants",
            fixed_basis([TR,SR],4) == [S.Matrix([1,0,0,0])]
            and fixed_basis([TR],4) == [S.Matrix([1,0,0,0]), S.Matrix([0,0,0,1])]
            and fixed_basis([TO],4) == [S.Matrix([1,0,0,0]), S.Matrix([0,0,0,1])]
            and fixed_basis([TR**2,SR],4) == [S.Matrix([1,0,0,0])]
            and fixed_basis([TO**2,SO],4) == [S.Matrix([1,0,0,0])])

    checked("all reflection fixed End rings have no half-integral enlargement",
            all((G4[6+j]*S.Matrix([0,b,c,0]) == S.Matrix([0,b,c,0]))
                and len(fixed_basis([G4[6+j]],4)) == 2
                and (O.inv()*R*G4[6+j]*R.inv()*O)[3,3] == -1
                for j,(b,c) in enumerate(vectors)))

    # Constants in Q(omega), omega^2+omega+1=0.
    w = S.symbols("w")


    def cw(expr):
        num,den = S.cancel(expr).as_numer_denom()
        return S.rem(num,w*w+w+1,w)/den


    def constant_action(c,j,reflection):
        if reflection:
            c = c.subs(w,w*w)
        return cw(c*(-w)**j)


    good = [w**j for j in range(3)]       # coefficient of a
    bad = [(1+2*w)*w**j for j in range(3)]
    checked("three good and three bad sextic fixed fields",
            all([j+6*e for e in range(2) for j in range(6)
                 if cw(constant_action(c,j,e)-c)==0] == [0,6+2*n]
                for n,c in enumerate(good))
            and all([j+6*e for e in range(2) for j in range(6)
                     if cw(constant_action(c,j,e)-c)==0] == [0,6+(3+2*n)%6]
                    for n,c in enumerate(bad))
            and all(cw(c**6-1)==0 for c in good)
            and all(cw(c**6+27)==0 for c in bad))

    checked("quadratic and cubic subfield stabilizers",
            closure({2,6}) == frozenset({0,2,4,6,8,10})  # k(N)
            and closure({3,6}) == frozenset({0,3,6,9})   # k(b)
            and closure({3}) == frozenset({0,3}))       # k(omega,b)

    u,v = S.symbols("u v", integer=True)
    checked("fixed principal Pell form and unit square",
            S.expand((2*u+v)**2-2*(u+v)**2) == 2*u*u-v*v
            and mul(one+eta,one+eta) == 3*one+2*eta)

    # Root-free model of each Richelot quotient.
    x,z,b,m,t,rr,yprime = S.symbols("x z b m t rr yprime")
    Fm = (x*x-2*x-2)*(x**4-4*x**3-8*m*x-4*m)
    dual_rhs = x**6*Fm.subs(x,2*b/x)/(4*b**3)
    after = S.cancel(dual_rhs.subs(x,2*b/z)*z**6/(16*b*b))
    checked("root-free Richelot target is exactly the b-twist",
            S.cancel(after-b*Fm.subs(x,z)) == 0)

    bt = -(t-rr)/(t+rr)
    inverse_t = rr*(1-bt)/(1+bt)
    checked("t field equals the central-involution fixed field",
            S.cancel(inverse_t-t)==0
            and cw((w*w)**2-w)==0
            and T**3 == S.diag(1,-1,-1)
            and TR**3 == S.diag(1,-1,-1,1))

    for j,name in enumerate(GROUPS,1):
        print(f"PASS {j:02d}: {name}")
    print(f"PASS: {len(GROUPS)} exact algebra groups; all 16 dihedral subgroups were checked.")


if __name__ == "__main__":
    verify_d12_v13_canonical_quotient()


def verify_d12_v13_coarse_moduli():
    import sympy as sp

    X, Z, m, S, j, t, h, r, alpha, q = sp.symbols(
        "X Z m S j t h r alpha q"
    )
    checked = []


    def check(name, value):
        """One named symbolic identity (possibly with several coefficients)."""
        assert sp.cancel(sp.expand(value)) == 0, (name, sp.factor(value))
        checked.append(name)


    def condition(name, value):
        assert value, name
        checked.append(name)


    def reduce_poly(value, generator, relation):
        return sp.rem(sp.expand(value), relation, generator)


    def tv(f, g, order):
        if f == 0 or g == 0:
            return sp.Integer(0)
        p = sp.Poly(f, X, Z).total_degree()
        qq = sp.Poly(g, X, Z).total_degree()
        return sp.expand(
            sp.factorial(p - order)
            * sp.factorial(qq - order)
            / (sp.factorial(p) * sp.factorial(qq))
            * sum(
                (-1) ** k
                * sp.binomial(order, k)
                * sp.diff(f, X, order - k, Z, k)
                * sp.diff(g, X, k, Z, order - k)
                for k in range(order + 1)
            )
        )


    F = (X**2 - 2 * X * Z - 2 * Z**2) * (
        X**4 - 4 * X**3 * Z - 8 * m * X * Z**3 - 4 * m * Z**4
    )
    H = tv(F, F, 4)
    A = tv(F, F, 6)
    B = tv(H, H, 4)
    C = tv(H, tv(H, H, 2), 4)
    D = sp.discriminant(F.subs(Z, 1), X)
    check("A from transvectants", A + sp.Rational(16, 5) * (m**2 - 25*m + 1))
    check("B from transvectants", B - sp.Rational(512, 1875) * (
        4*m**4 - 65*m**3 + 2778*m**2 - 65*m + 4
    ))
    check("C from transvectants", C + sp.Rational(4096, 140625) * (
        m**2 + 110*m + 1
    ) * (16*m**4 + 1225*m**3 - 498*m**2 + 1225*m + 16))
    check("discriminant from resultant", D + 2**22 * 3**6 * m**2 * (m+1)**6)

    An = -sp.Rational(16, 5) * (S - 25)
    Bn = sp.Rational(512, 1875) * (4*S**2 - 65*S + 2770)
    Cn = -sp.Rational(4096, 140625) * (S + 110) * (
        16*S**2 + 1225*S - 530
    )
    Dn = -2**22 * 3**6 * (S + 2)**3
    for name, original, normalized, power in [
        ("normalized A", A, An, 1), ("normalized B", B, Bn, 2),
        ("normalized C", C, Cn, 3), ("normalized D", D, Dn, 5),
    ]:
        check(name, original - m**power * normalized.subs(S, m + 1/m))

    U = (S - 25)**2 / (4*S**2 - 65*S + 2770)
    V = (S - 25) * (4*S**2 - 65*S + 2770) / (
        (S + 110) * (16*S**2 + 1225*S - 530)
    )
    check("absolute invariant U", sp.Rational(2, 75) * An**2 / Bn - U)
    check("absolute invariant V", sp.Rational(1, 30) * An * Bn / Cn - V)
    for name, function, degree in [("U degree 2", U, 2), ("V degree 3", V, 3)]:
        numerator, denominator = sp.fraction(function)
        condition(name, sp.gcd(numerator, denominator, S) == 1
                  and max(sp.degree(numerator, S), sp.degree(denominator, S)) == degree)
    condition("A and B have no common zero", sp.gcd(An, Bn, S).is_number)

    Delta = 3*j*(27*j+16)
    Sj = -2-sp.Rational(27, 4)*j
    check("double-cover discriminant", Sj**2 - 4 - sp.Rational(9, 16)*Delta)
    jm = -4*(m+1)**2/(27*m)
    check("j from m", Sj.subs(j, jm) - (m + 1/m))
    check("m inversion identity", X**6 * F.subs({X: -2/X, Z: 1})
          - 8*m*F.subs({m: 1/m, Z: 1}))
    M = sp.Matrix([[0, -2], [1, 0]])
    condition("projective cocycle square", M*M == -2*sp.eye(2))

    jt = -16*(t*t-1)**2/(t*t+3)**3
    square = 16*t*(t*t-1)*(t*t-9)/(t*t+3)**3
    check("pullback discriminant squareclass", Delta.subs(j, jt) + 3*square**2)
    check("norm giving Brauer comparison", (27*j+16) - (4**2 - (-3*j)*3**2))

    # Tame residues at j=0, j=-16/27, and infinity, modulo squares.
    # Local variable v gives all three places; unit constants are exact rationals.
    v = sp.symbols("v")
    def residue(a, b, substitution):
        aa = sp.cancel(a.subs(j, substitution))
        bb = sp.cancel(b.subs(j, substitution))
        def valuation_unit(f):
            n, d = sp.fraction(f)
            pn, pd = sp.Poly(n, v), sp.Poly(d, v)
            vn = min(exp[0] for exp, coefficient in pn.terms() if coefficient)
            vd = min(exp[0] for exp, coefficient in pd.terms() if coefficient)
            val = vn-vd
            return val, sp.limit(f/v**val, v, 0)
        va, ua = valuation_unit(aa)
        vb, ub = valuation_unit(bb)
        return sp.Rational((-1)**(va*vb)) * ua**vb / ub**va

    for symbol_name, first, second, expected in [
        ("original", Delta, sp.Integer(-2), [-2, -2, 1]),
        ("maximal", -6*j, -2*(27*j+16), [-2, 2, -1]),
        ("difference", sp.Integer(-1), -(27*j+16), [1, -1, -1]),
    ]:
        for place, substitution, representative in zip(
            ["0", "-16/27", "infinity"], [v, v-sp.Rational(16, 27), 1/v], expected
        ):
            ratio = sp.factor(residue(first, second, substitution)/representative)
            condition(f"{symbol_name} residue at {place}", ratio > 0
                      and sp.sqrt(ratio).is_Rational is True)

    # A model over Q(sqrt(-2))(j), with h=(27j+16)/(27j).
    Q = (2+alpha)*X**2 + (2-alpha)*h
    R = ((1+2*alpha)*X**4 - 4*(1+alpha)*X**3 + 6*h*X**2
         - 4*(1-alpha)*h*X + (1-2*alpha)*h**2)
    G = sp.expand(Q*R)
    mr = (1+r)/(1-r)
    vnum, vden = alpha*(X+r), X-r
    image = (vnum**2-2*vnum*vden-2*vden**2) * (
        vnum**4-4*vnum**3*vden-8*mr*vnum*vden**3-4*mr*vden**4
    )
    identity = sp.cancel(image - 8*(mr-1)*G.subs(h, r*r))
    check("constant-field sextic identity", reduce_poly(
        sp.fraction(identity)[0], alpha, alpha**2+2
    ))
    check("h discriminant squareclass", Delta - 81*j*j * (27*j+16)/(27*j))
    check("h in m", ((m+1/m-2)/(m+1/m+2)) - ((m-1)/(m+1))**2)
    check("Mobius inverse", sp.cancel(r*(vnum/vden+alpha)/(vnum/vden-alpha)) - X)
    check("Mobius determinant", sp.det(sp.Matrix([[alpha, alpha*r], [1, -r]]))
          + 2*alpha*r)
    epsilon = r/(1-r)
    check("twist scale", 8*(mr-1) - 16*epsilon)
    dq = reduce_poly(sp.discriminant(Q, X), alpha, alpha**2+2)
    dr = reduce_poly(sp.discriminant(R, X), alpha, alpha**2+2)
    qr = reduce_poly(sp.resultant(Q, R, X), alpha, alpha**2+2)
    check("quadratic discriminant", dq + 24*h)
    check("quartic discriminant", dr + 2**14*3**3*h**3*(h-1)**2)
    check("quadratic/quartic resultant", qr + 768*h**3)
    check("descended sextic discriminant", reduce_poly(dq*dr*qr**2,
          alpha, alpha**2+2) - 2**33*3**6*h**10*(h-1)**2)

    # All possible extra automorphisms; existence at both exceptional values.
    q1 = tv(F, H, 4)
    q2 = tv(H, q1, 2)
    q3 = tv(H, q2, 2)
    covariant_matrix = sp.Matrix([
        [sp.Poly(qq, X, Z).coeff_monomial(mon) for mon in [X*X, X*Z, Z*Z]]
        for qq in [q1, q2, q3]
    ])
    check("covariant determinant", covariant_matrix.det()
          - sp.Rational(2**32, 5**10)*m*m*(m-1)**2*(m+1)**7*(125*m*m+8998*m+125))
    check("second exceptional j", sp.rem(sp.together(
        jm-sp.Rational(1296, 125)).as_numer_denom()[0], 125*m*m+8998*m+125, m))
    mq = (-4499+1836*q)/125
    check("exceptional m equation", reduce_poly(125*mq*mq+8998*mq+125, q, q*q-6))
    Mextra = sp.Matrix([[10, 8-2*q], [4+q, -10]])
    for row in range(2):
        for col in range(2):
            check(f"extra involution matrix square {row},{col}", reduce_poly(
                (Mextra*Mextra-120*sp.eye(2))[row, col], q, q*q-6))
    extra_image = F.subs({X: Mextra[0, 0]*X+Mextra[0, 1]*Z,
                         Z: Mextra[1, 0]*X+Mextra[1, 1]*Z}, simultaneous=True)
    check("extra involution sextic identity", reduce_poly(
        (extra_image-120**3*F).subs(m, mq), q, q*q-6))
    check("m=1 j value", jm.subs(m, 1)+sp.Rational(16, 27))
    check("m=1 order-four lift square", sp.Integer(8)/(-2)**3 + 1)

    print(f"PASS: {len(checked)} named exact checks.")
    print("Includes transvectants, both coprime degrees, residues, descent/twist,")
    print("the full sextic discriminant, and both extra-automorphism values.")


if __name__ == "__main__":
    verify_d12_v13_coarse_moduli()



def verify_d14_six_lines():
    """Exact identities for papers/quaternionic-k3.tex, section c14d12-six-lines, 2026-11-30.
    Run with Python/SymPy.  The no-section valuation argument is in the proof.
    """
    import sympy as s

    x,U,V,W,m,u,l,r,h,L,Q,T,Z,b,t,rho = s.symbols(
        'x U V W m u l r h L Q T Z b t rho')
    checks=[]
    def ck(name,f):
        assert s.cancel(s.expand(f)) == 0, (name,s.factor(f))
        checks.append(name)
    def red(f,z,rel):
        nn,dd=s.fraction(s.cancel(f))
        return s.rem(s.expand(nn),rel,z)
    G0=x*x-2*x-2
    G4=x**4-4*x**3-8*m*x-4*m
    Q0=V*V-2*U*V-2*U*U+8*V+4*U+4
    Q4=(V**4-4*U*V**3+16*V**3
        +m*(-4*U**4-8*U**3*V+16*U**3+48*U*U*V+24*U*V*V-48*U*V-72*V*V)
        +16*m*m*(2*U+4*V+1))
    ck('quadratic resultant',s.resultant(x*x-U*x+V,G0,x)-Q0)
    ck('quartic resultant',s.resultant(x*x-U*x+V,G4,x)-Q4)
    ck('special shape G4',G4-G0**2+4*(m+1)*(2*x+1))
    Q0h=s.Poly(Q0,U,V).homogenize(W).as_expr()
    Q4h=s.Poly(Q4,U,V).homogenize(W).as_expr()
    ck('quadratic branch covariance',Q0h.subs({U:-U,V:2*W,W:V/2},simultaneous=True)-Q0h)
    ck('quartic branch covariance',Q4h.subs(m,1/m).subs(
        {U:-U,V:2*W,W:V/2},simultaneous=True)-Q4h/m**2)
    ck('plane involution Jacobian',s.det(s.Matrix([
        [s.diff(-2*U/V,U),s.diff(-2*U/V,V)],
        [s.diff(4/V,U),s.diff(4/V,V)]]))-8/V**3)
    ck('descent scalar',((1/(1/m+1))/m)-1/(m+1))

    mr=(1+r)/(1-r)
    sub={U:r*(L-Q)/2,V:(T+r*Q)/2,W:(T-r*Q)/4}
    B=(9*T**4+(4*L-24*Q)*T**3
       +(6*(1-h)*L*L-12*L*Q+18*Q*Q)*T*T
       +12*h*L*Q*Q*T+h*(h-1)*L**4-4*h*L*Q**3-3*h*Q**4)
    ck('descended quadratic',red(Q0h.subs(sub)-(3*T*T-h*L*L)/2,r,r*r-h))
    ck('descended quartic',red(Q4h.subs(sub).subs(m,mr)/(mr+1)**2-h*B/16,r,r*r-h))
    ck('descended sextic factor',64*(s.Rational(1,2))*h/16-2*h)
    conic=h*(L-Q)**2+2*h*Q*Q-2*T*T
    ck('tangency conic descent',red(4*(U*U-4*V*W).subs(sub)-conic,r,r*r-h))
    ck('Mestre conic identification',(h*Q)**2-h*T*T+2*(h*(L-Q)/2)**2-h*conic/2)
    ua=2*r*(L-Q)/(1-r*Q);va=2*(1+r*Q)/(1-r*Q)
    jac=s.det(s.Matrix([[s.diff(ua,L),s.diff(ua,Q)],[s.diff(va,L),s.diff(va,Q)]]))
    ck('descended 2-form Jacobian',jac-8*r*r/(1-r*Q)**3)

    n=m+1;g=l*l-3;A=l*(l+2);B0=2*l+3;S6=A**3+m*B0**3
    R=(g*g-4*n*B0)*u**4+24*n*(l+1)**2*u**3-24*n*(l+1)*(l+3)*u*u+32*n*n*B0*u-48*n*n
    ck('node-pencil quadratic factor',Q0.subs({U:u+2,V:(l+1)*u-2})-g*u*u)
    ck('node-pencil quartic',Q4.subs({U:u+2,V:(l+1)*u-2})-R)
    pc=s.Poly(R,u);a4,a3,a2,a1,a0=[pc.nth(j) for j in range(4,-1,-1)]
    I=12*a4*a0-3*a3*a1+a2*a2
    J=72*a4*a2*a0+9*a3*a2*a1-27*a4*a1*a1-27*a3*a3*a0-2*a2**3
    ck('quartic I',I+2304*m*n*n*A*B0)
    ck('quartic J',J+110592*m*n**3*(A**3-m*B0**3))
    ck('quartic discriminant',s.discriminant(R,u)+2**24*3**3*m*m*n**6*S6*S6)
    ck('six singular values discriminant',s.discriminant(S6,l)-2**6*3**12*m**4*n*n)
    ck('I,J discriminant identity',4*I**3-J*J-27*s.discriminant(R,u))
    ck('no collision with I0star',s.rem(S6-n*B0**3,g,l))
    ck('cubic splitting',red((b*b*B0-b*A)**3+3*m*A*B0*(b*b*B0-b*A)+m*(A**3-m*B0**3),b,b**3-m))
    ck('Jacobian discriminant',-16*(4*(3*m*A*B0)**3+27*(m*(A**3-m*B0**3))**2)+2**4*3**3*m*m*S6*S6)
    ck('quartic/Jacobian normalization a4',(-27*g*g*I)/144**2-3*m*A*B0*(n*g)**2)
    ck('quartic/Jacobian normalization a6',(-27*g**3*J)/144**3-m*(A**3-m*B0**3)*(n*g)**3)
    ck('rational bisection',g*R.subs(u,0)+48*n*n*g)
    ck('valuation m=-1 leading',R.subs(m,-1)-g*g*u**4)
    ck('valuation u=n v leading',s.limit((g*R.subs(u,n*V))/n**2,m,-1)+48*g)
    mt=-((t-rho)/(t+rho))**3
    ck('simple-zero t pullback',red(mt+1-6*rho*(t*t-1)/(t+rho)**3,rho,rho*rho+3))
    print(f'PASS: {len(checks)} named exact identities.')


if __name__ == "__main__":
    verify_d14_six_lines()


"""Exact rational identities for canonical D12 Kummer quotient models."""
import sympy as sp


def verify_d12_v14_canonical_kummer():
    checks = []
    def check(label, value):
        value = sp.cancel(value, extension=sp.sqrt(3)) if value.has(sp.sqrt(3)) else sp.cancel(value)
        assert value == 0, (label, sp.factor(value))
        checks.append(label)
        print('PASS: canonical Kummer:', label)

    x,s,p,q,k,v,c0,c1,c2,c3 = sp.symbols('x s p q k v c0 c1 c2 c3')
    F = q**4-c3*q**3+c2*q*q-c1*q+c0
    G = -c0*c2+2*c0*c3*q-4*c0*q*q+c1*c1/4-c1*c3*q*q/2+2*c1*q**3-c2*q**4+c3*c3*q**4/4
    L=q*q-c0/p
    M=2*q*(p-c0/p)+c3*q*q-c1
    N=2*q*(c3*p-c1)-(p-q*q)*(c2-p-c0/p)
    rel=L*s*s+M*s+N
    check('general quadratic discriminant', M*M-4*L*N-4*(F*(p+c0/p)+G))
    v0=((p-c0/p)*s+c3*p-c1)/(p-q*q)
    spr=v0-c3-s
    ff=x**4+c3*x**3+c2*x*x+c1*x+c0
    residue=sp.Poly(sp.expand(ff-v0*x*(x+q)**2-(x*x-s*x+p)*(x*x-spr*x+c0/p)),x)
    check('factor exchange x coefficient', residue.nth(1))
    check('factor exchange x2 coefficient', residue.nth(2)+rel/(p-q*q))
    check('factor exchange leading coefficients', residue.nth(4)+residue.nth(3)+residue.nth(0))
    zeta=p*v0*(p+q*s+q*q)
    # The quotient of this error by the relation gives a short exact certificate.
    check('Abel two-form Jacobian', p*sp.diff(rel,q)-2*zeta + 2*p*q*rel/(p-q*q))
    R=p*(L*s+M/2)
    check('square-root coordinate', R**2-p*(F*p*p+G*p+c0*F)-p*p*L*rel)
    qdef=(c2-p-c0/p-s*spr)/(2*v0)
    check('inverse q', 2*v0*(qdef-q)+rel/(p-q*q))
    # Explicit source product coordinate recovers the second symmetric divisor.
    spr_from_zeta=(s*(p*p+c2*p+c0)+2*c3*p*p+2*c1*p-2*zeta)/(p*(s*s-4*p))
    nerr=sp.cancel(spr_from_zeta-spr).as_numer_denom()[0]
    rem=sp.rem(nerr, sp.cancel(rel).as_numer_denom()[0],s)
    check('inverse symmetric coordinate modulo relation', rem)
    K=p+c0/p
    B=2*q*k*k-(c3*q*q+c1)*k+2*c3*c0+2*c1*q*q-8*c0*q
    A=q*q*k-c0-q**4
    check('quotient radical from cubic resolvent', (A*v0+B/2).subs(k,K)-(p-c0/p)*R/p)
    check('quotient equation', (1-c0/p**2)**2*p*(F*p*p+G*p+c0*F)-(K*K-4*c0)*(F*K+G))
    check('quotient differential', sp.diff(K,p)-(1-c0/p**2))

    kap=sp.symbols('kap')
    fk=F.subs({c0:-4,c1:16,c2:kap,c3:8})
    gk=G.subs({c0:-4,c1:16,c2:kap,c3:8})
    Rk=R.subs({c0:-4,c1:16,c3:8})
    check('Galois q,F', q**4*fk.subs({q:-2/q,kap:-kap},simultaneous=True)+4*fk)
    check('Galois q,G', q**4*gk.subs({q:-2/q,kap:-kap},simultaneous=True)-4*gk)
    check('Galois R sign', Rk.subs({s:-2*s/p,p:4/p,q:-2/q},simultaneous=True)+8*Rk/(p*p*q*q))
    check('F quartic discriminant', sp.discriminant(fk,q)+64*(kap*kap-432)**2)
    check('plus quartic discriminant', sp.discriminant(gk+4*sp.I*fk,q)-2**24*(kap*kap-432)**2)
    check('minus quartic discriminant', sp.discriminant(gk-4*sp.I*fk,q)-2**24*(kap*kap-432)**2)
    check('quartic resultant', sp.resultant(fk,gk,q)-16*(kap*kap-432)**4)

    m,h,z,xi=sp.symbols('m h z xi')
    rho=sp.sqrt(3);alpha=1+rho;beta=1-rho;aa=alpha/2
    d=(m-1)/(m+1);kappa=-12*rho*d;chi=2*(3-rho)*(m+1)
    xm=(alpha-aa*beta*x)/(1-aa*x)
    original=(xm*xm-2*xm-2)*(xm**4-4*xm**3-8*m*xm-4*m)
    yscale=48/(alpha*alpha*(xm-beta)**3)
    check('Cm to specified quintic twist', yscale*yscale*original-chi*x*(x**4+8*x**3+kappa*x*x+16*x-4))
    mat=sp.Matrix([[rho/6,rho*alpha/12],[-rho*alpha/6,rho/6]])
    check('Abel determinant m+1', chi*mat.det()-(m+1))
    D=1-2*h-2*h*h;U=2*(1+4*h-2*h*h);V=2*(1+2*h*h)
    FF=3*((U-8*D)*V-12*d*D*D)
    GG=16*(U+D)**2+36*d*U*V
    qh=(alpha+2*h)/(1-alpha*h)
    pz=2*(1+rho*z)/(1-rho*z)
    check('conic relation', 3*V*V-U*U-8*D*D)
    check('invariant base coordinate U', qh-2/qh-U/D)
    check('invariant base coordinate V', (qh+2/qh)/rho-V/D)
    check('invariant coordinate h inverse', (qh-alpha)/(alpha*(qh-beta))-h)
    check('invariant coordinate z inverse', (pz-2)/(rho*(pz+2))-z)
    check('F descent', rho*D*D*fk.subs({q:qh,kap:kappa})/qh**2-FF)
    check('G descent', D*D*gk.subs({q:qh,kap:kappa})/qh**2-GG)
    check('q logarithmic differential', sp.diff(qh,h)/qh-2*rho/D)
    check('p logarithmic differential', sp.diff(pz,z)/pz-2*rho/(1-3*z*z))
    kmap=8*z/(1-3*z*z)
    wscale=4*(1+3*z*z)/(1-3*z*z)**2
    source=(1-3*z*z)*(GG*(1-3*z*z)+8*FF*z)
    target=(3*xi*xi+16)*(FF*xi+GG)
    check('source descent', D*D*(1-3*z*z)**2*(fk.subs({q:qh,kap:kappa})*(pz-4/pz)+gk.subs({q:qh,kap:kappa}))/qh**2-source)
    check('map xi descent', (pz-4/pz)/rho-kmap)
    check('map eta descent', (pz+4/pz)/(1-3*z*z)-wscale)
    z0=-V/U; zz0=8*D*(U-2*D)**2/U**2
    check('source rational section', source.subs(z,z0)-zz0*zz0)
    check('source section target x', kmap.subs(z,z0)-U*V/D**2)
    check('source section target y', wscale.subs(z,z0)*zz0-(U*U+3*V*V)*(U-2*D)**2/(2*D**3))
    check('canonical degree2 equation', wscale*wscale*source-target.subs(xi,kmap))
    check('canonical degree2 differential', sp.diff(kmap,z)/wscale-2)
    check('deck x invariance', kmap.subs(z,-1/(3*z))-kmap)
    check('deck y invariance', wscale.subs(z,-1/(3*z))/(3*z*z)-wscale)
    check('deck curve identity', source.subs(z,-1/(3*z))-source/(9*z**4))
    check('deck two-form', sp.diff(-1/(3*z),z)*3*z*z-1)
    check('target Weierstrass', (3*FF)**2*target-((3*FF*xi)**2+48*FF*FF)*(3*FF*xi+3*GG))
    check('source isogeny discriminant', 16*sp.discriminant(x*(x*x+gk*x-4*fk*fk),x)-256*fk**4*(gk*gk+16*fk*fk))
    check('target isogeny discriminant', 16*sp.discriminant((x*x+16*fk*fk)*(x+gk),x)+1024*fk*fk*(gk*gk+16*fk*fk)**2)
    check('source MW determinant', sp.Rational(192*4,4**4)-3)
    check('target MW determinant', sp.Rational(96*16,2**12)-sp.Rational(3,8))
    check('forward MW index squared', sp.Rational(2**5*3,1)/sp.Rational(3,8)-16**2)
    check('reverse MW index squared', sp.Rational(2**5,1)*sp.Rational(3,8)/3-2**2)
    print(f'PASS: {len(checks)} canonical Kummer named exact checks.')


if __name__=='__main__':
    verify_d12_v14_canonical_kummer()


"""Exact identities for the dual Prym Kummer fibration (2026-11-30).

The geometric identification with the canonical dual quotient is proved in
papers/quaternionic-k3.tex, not inferred from these identities.
"""


def verify_d14_dual_prym():
    import sympy as s

    x, R, T, z, w, kap = s.symbols("x R T z w kappa")
    c0, c1, c2, c3 = s.symbols("c0 c1 c2 c3")
    count = 0

    def check(name, expression):
        nonlocal count
        assert s.cancel(expression) == 0, (name, s.factor(expression))
        count += 1
        print("PASS", name, flush=True)

    g = x**4+c3*x**3+c2*x**2+c1*x+c0
    A = R**3+c3*R**2+(c2-2*T)*R+c1-c3*T
    B = T**2-T*R**2-c3*T*R-c2*T+c0
    H = s.expand(B**2+R*A*B+T*A**2)
    check("quartic remainder",s.rem(g,x**2-R*x+T,x)-(A*x+B))
    check("resultant from two linear remainders",s.resultant(g,x**2-R*x+T,x)-H)
    check("coefficient degree in R",s.Poly(H,R).nth(4)-c0)
    check("symmetric-square invariant equation",H.subs({R:z*z+w*w,T:z*z*w*w})-g.subs(x,z*z)*g.subs(x,w*w))
    check("positive rational section",H.subs({R:2*z,T:z*z})-g.subs(x,z)**2)
    check("negative rational section",H.subs({R:-2*z,T:z*z})-g.subs(x,-z)**2)
    # Pullback of dR wedge dT / Z under T=z^2, Z=z V.
    check("holomorphic two-form multiplier",s.diff(z*z,z)/z-2)
    check("fiber at zero",H.subs(T,0)-c0*g.subs(x,R))
    # At infinity use R=z^2*r and V=z^4*v, then z -> 1/z.
    Hinf=s.expand(z**8*H.subs({R:R/z**2,T:1/z**2}))
    check("fiber at infinity",Hinf.subs(z,0)-(1+c3*R+c2*R**2+c1*R**3+c0*R**4))

    # Products of two quartic roots have the standard degree-six resolvent.
    Res6=(T**6-c2*T**5+(c1*c3-c0)*T**4
          -(c3*c3*c0+c1*c1-2*c0*c2)*T**3
          +c0*(c1*c3-c0)*T**2-c0*c0*c2*T+c0**3)
    Delta=s.discriminant(g,x)
    check("discriminant of elliptic quartic",s.discriminant(H,R)-Delta*Res6**2)

    sub={c3:8,c2:kap,c1:16,c0:-4}
    gk=g.subs(sub)
    Hk=H.subs(sub)
    R6=s.factor(Res6.subs(sub))
    check("QM quartic discriminant",s.discriminant(gk,x)+64*(kap**2-432)**2)
    check("QM product resolvent",R6-
          ((T**2-4)*(T**4+136*T**2+16)-kap*T*(T**2+4)**2))
    check("QM product-resolvent discriminant",s.discriminant(R6,T)-2**42*(kap**2-432)**4)
    check("QM fiber quartic discriminant",s.discriminant(Hk,R)+64*(kap**2-432)**2*R6**2)
    check("branch products cannot equal sqrt(-4)",s.rem(R6,T*T+4,T)-4096)
    # Six roots give twelve singular fibers as long as kappa^2 != 432.
    print("D14 scalar checks:",count,flush=True)


if __name__ == "__main__":
    verify_d14_dual_prym()



def verify_d14_original_alternate():
    #!/usr/bin/env python3
    """Exact identities for the original D12 Kummer, preserving its function field.
    No numerical approximation and no Jacobian replacement of a torsor.
    """
    import sympy as S

    t,u,v,xi,eta,x,y,s,z,K,U,V,X,Y=S.symbols('t u v xi eta x y s z K U V X Y')
    a=(1-t)/(1+t); b=(1+t)/2
    p=(1+t)**3/S.Integer(32); q=(1-t)**3/S.Integer(32)
    h=-a*b**3; c=4*a*a*b**3; d=6*a*b
    P=4*(1+u)*(p*u+q)-u
    Q=P**2-64*p*q*u*(1+u)**2
    C1=(u+1)*v-1
    C2=(v+4*p*u+4*q-1)**2-64*p*q*u
    checks=0

    def eq(lhs,rhs,title):
        nonlocal checks
        assert S.cancel(lhs-rhs)==0, title
        checks+=1
        print(f'PASS {checks:02d}: {title}')

    def matdet(f,g,xx,yy):
        return S.det(S.Matrix([[S.diff(f,xx),S.diff(f,yy)],[S.diff(g,xx),S.diff(g,yy)]]))

    eq(S.diff(Q,u).subs(u,a),0,'double root derivative')
    eq(Q.subs(u,a),0,'double root value')
    eq(C1.subs({u:a,v:b}),0,'first conic contact')
    eq(C2.subs({u:a,v:b}),0,'second conic contact')
    eq(C1.subs({u:a+x,v:b-b*b*x+y}), y/b+x*y-b*b*x*x,'contact-adapted first conic')
    eq(C2.subs({u:a+x,v:b-b*b*x+y}),(y+h*x)**2-c*y,'contact-adapted second conic')

    # Original quotient coordinates, with no square root of 6.
    orig=(6*u*xi)**3+12*u*P*(6*u*xi)**2+36*u*u*Q*(6*u*xi)
    eq(orig/(36*u*u),6*u*xi*((xi+P)**2-64*p*q*u*(1+u)**2),'original rational normalization retains factor 6')
    eq((6*u*xi*((xi+P)**2-64*p*q*u*(1+u)**2)).subs(xi,(u+1)*v-1)/(u+1)**2,6*u*C1*C2,'two-conic model')

    uu=a+s/z; vv=b-b*b*s/z+s*s/z
    branch=6*z*(a*z+s)*(z/b+s-b*b)*((s+h)**2-c*z)
    eq((6*u*C1*C2).subs({u:uu,v:vv}),branch*s**4/z**6,'quadratic Cremona surface identity')
    eq(matdet(uu,vv,s,z),s*s/z**3,'Cremona two-form multiplier')
    eq((v-b+b*b*(u-a)).subs({u:uu,v:vv}),s*s/z,'inverse adapted tangent coordinate')

    # The normalized elliptic pencil.
    ss=a*b**3*(U+1); zz=b**3*K*U
    norm=d*K*(U-4*K)*((K+1)*U+1)*(((a+1)*K+a)*U-1)
    eq(branch.subs({s:ss,z:zz}),a*a*b**14*U*U*norm,'normalized elliptic cubic and factor 6')
    eq(matdet(ss,zz,K,U)/(a*b**7*U),-1/b,'normalized K3 two-form')
    A=K+1; B=(a+1)*K+a
    r1=4*d*K*K*A*B; r2=-d*K*B; r3=d*K*A
    ell=(X-r1)*(X-r2)*(X-r3)
    eq(ell.subs(X,d*K*A*B*U),d*d*K*K*A*A*B*B*norm,'split Weierstrass conversion')
    eq(r1-r2,d*K*B*(2*K+1)**2,'first root difference')
    H=4*(a+1)*K*K+4*a*K-1; L=(a+2)*K+a+1
    eq(r1-r3,d*K*A*H,'second root difference')
    eq(r2-r3,-d*K*L,'third root difference')
    Delta=16*(r1-r2)**2*(r1-r3)**2*(r2-r3)**2
    DeltaFact=16*d**6*K**6*A*A*B*B*(2*K+1)**4*H*H*L*L
    eq(Delta,DeltaFact,'complete discriminant factorization')
    assert S.degree(S.cancel(Delta),K)==20
    checks+=1; print(f'PASS {checks:02d}: degree 20 gives order 4 at infinity')
    c4=8*((r1-r2)**2+(r1-r3)**2+(r2-r3)**2)
    eq(S.cancel(c4/K**2).subs(K,0),16*d*d*(a*a+a+1),'I0-star c4 leading term')
    eq(S.cancel(c4/K**8).subs(K,1/S.Symbol('j')).limit(S.Symbol('j'),0),256*d*d*(a+1)**2,'multiplicative infinity c4')
    eq(S.discriminant(H,K),16*(a*a+a+1),'two simple H roots')
    # Every potential fiber collision is excluded generically by an exact resultant.
    fs=[K,A,B,2*K+1,H,L]
    for i in range(len(fs)):
        for j in range(i+1,len(fs)):
            assert S.cancel(S.resultant(fs[i],fs[j],K))!=0,(i,j)
    checks+=1; print(f'PASS {checks:02d}: all six finite discriminant factors are generically coprime')
    eq(a*a+a+1,(t*t+3)/(t+1)**2,'specialization of c4/residual discriminant')
    # Constant section U=0 of the cubic; its square class can be useful later.
    eq(norm.subs(U,0),4*d*K*K,'explicit non-torsion candidate U=0')
    # Geometric full 2-torsion and height determinant are justified in the text.
    assert S.Rational(192)*16/(4*4*4*2**5)==S.Rational(3,2)
    checks+=1; print(f'PASS {checks:02d}: Shioda determinant for rank-two MW')

    # Honest S3 on the original coefficient family, with exact arithmetic lifts.
    aa,kk,uu=S.symbols('aa kk uu')
    bb=1/(aa+1)
    def Fc(aaa,kkk,uuu):
        dd=6*aaa/(aaa+1)
        return dd*kkk*(uuu-4*kkk)*((kkk+1)*uuu+1)*(((aaa+1)*kkk+aaa)*uuu-1)
    D0=kk*uu+uu+1
    ks=-D0/(uu+2); us=-uu-2; vs=-uu/(aa*(uu+2))
    eq(Fc(1/aa,ks,us),vs**2*Fc(aa,kk,uu),'coefficient swap on split cubic')
    eq(Fc(-aa/(aa+1),1/uu,1/kk),Fc(aa,kk,uu)/(kk**4*uu**4),'second involution has no quadratic twist')
    # Derive sigma from the original surface coordinate inversion.
    uo=aa+aa*(uu+1)/(kk*uu)
    vo=bb-aa*bb**2*(uu+1)/(kk*uu)+aa**2*bb**3*(uu+1)**2/(kk*uu)
    zc=aa**3*bb**4*(uu+1)**2/(kk**3*uu**2)
    asig=1/aa; bsig=aa*bb; hsig=-asig*bsig**3
    xs=1/uo-asig
    ys=(vo+uo-1)/uo-bsig+bsig**2*xs
    kderived=asig*ys/(xs*(ys+hsig*xs))
    uderived=(ys+hsig*xs)/(asig*bsig**3*xs)
    vderived=(zc/uo**3)*ys/(xs**3*(ys+hsig*xs)*bsig**4)
    eq(kderived,ks,'sigma K from original u inversion')
    eq(uderived,us,'sigma U from original u inversion')
    eq(vderived,vs,'sigma V from original Y inversion')
    def sig(st):
        aaa,kkk,uuu,vvv=st
        sub={aa:aaa,kk:kkk,uu:uuu}
        return (S.factor(1/aaa),S.factor(ks.subs(sub,simultaneous=True)),S.factor(us.subs(sub,simultaneous=True)),S.factor(vvv*vs.subs(sub,simultaneous=True)))
    def tau(st):
        aaa,kkk,uuu,vvv=st
        return (S.factor(-aaa/(aaa+1)),S.factor(1/uuu),S.factor(1/kkk),S.factor(vvv/(kkk**2*uuu**2)))
    st=(aa,kk,uu,S.Integer(1))
    for name,end in [('sigma square',sig(sig(st))),('tau square',tau(tau(st)))]:
        assert all(S.cancel(e-o)==0 for e,o in zip(end,st)),name
        checks+=1;print(f'PASS {checks:02d}: {name} on all coordinates')
    r=st
    for _ in range(3):r=sig(tau(r))
    assert all(S.cancel(e-o)==0 for e,o in zip(r,st))
    checks+=1;print(f'PASS {checks:02d}: exact S3 braid relation without central deck cocycle')
    eq(matdet(ks,us,kk,uu)/vs,-aa,'sigma relative two-form')
    eq(matdet(1/uu,1/kk,kk,uu)*kk**2*uu**2,-1,'tau relative two-form')
    tp=(3-t)/(1+t)
    Jtri=(t*t+3)**3/(27*(t*t-1)**2)
    eq(Jtri.subs(t,tp),Jtri,'triangle invariant under second involution')
    eq(Jtri.subs(t,-t),Jtri,'triangle invariant under coefficient swap')
    eq(S.diff(tp,t)*(-b*b),1,'total three-form under second involution')


    # Compact S3 plane and coefficient descent.
    pa,pb,pc=S.symbols('pa pb pc')
    def plane(aaa,AA,BB,CC):
        return 6*aaa/(aaa+1)*AA*CC*(BB**2-4*AA*CC)*(AA+BB+CC)*((aaa+1)*AA+aaa*BB-CC)
    eq(plane(aa,kk*uu,uu,1),uu*uu*Fc(aa,kk,uu),'compact S3 double plane')
    eq(plane(1/aa,pa+pb+pc,-pb-2*pc,pc),plane(aa,pa,pb,pc)/aa**2,'homogeneous sigma coefficient and W multiplier')
    eq(plane(-aa/(aa+1),pc,pb,pa),plane(aa,pa,pb,pc),'homogeneous tau without W twist')
    Ms=S.Matrix([[1,1,1],[0,-1,-2],[0,0,1]]);Mt=S.Matrix([[0,0,1],[0,1,0],[1,0,0]])
    assert Ms**2==Mt**2==(Ms*Mt)**3==S.eye(3)
    assert Ms*S.Matrix([1,-1,1])==Mt*S.Matrix([1,-1,1])==S.Matrix([1,-1,1])
    checks+=1;print(f'PASS {checks:02d}: projective S3 matrices and common fixed point')
    jbg=-16*(t*t-1)**2/(t*t+3)**3
    jp=32*t*(t*t-1)*(t*t-9)/(t*t+3)**4
    eq(S.diff(jbg,t),jp,'derivative of coarse coordinate for descended form')
    eq(jp.subs(t,tp)*S.diff(tp,t),jp,'descended two-form cocycle')

    print(f'PASS: {checks} exact algebra groups; local resolutions and lattice input are proved in papers/quaternionic-k3.tex.')


if __name__ == "__main__":
    verify_d14_original_alternate()


def verify_d15_coarse_plane():
    t, c, e = S.symbols("t c e")
    x0, x1, x2 = S.symbols("x0 x1 x2")
    checks = 0

    def eq(left, right, label):
        nonlocal checks
        assert S.cancel(left-right) == 0, label
        checks += 1
        print(f"PASS {checks:02d}: {label}")

    ct = (t*t+3)**3/(4*(t*t-1)**2)
    j = -16*(t*t-1)**2/(t*t+3)**3
    a = (1-t)/(1+t)
    b = (1+t)/2
    d = 3*(1-t)
    es = [(t*t+3)/(2*(t-1)),
          -(t*t+3)/(t*t-1),
          -(t*t+3)/(2*(t+1))]
    r = -es[2]
    eq(ct, -4/j, "coarse parameter")
    for i, ei in enumerate(es):
        eq(ei**3-ct*ei-ct, 0, f"cubic root {i+1}")
    eq(sum(es), 0, "sum of cubic roots")
    eq(sum(es[i]*es[k] for i in range(3) for k in range(i+1, 3)),
       -ct, "second symmetric coefficient")
    eq(S.prod(es), ct, "third symmetric coefficient")
    eq(S.discriminant(e**3-c*e-c, e), c*c*(4*c-27),
       "cubic discriminant")
    tp = (3-t)/(1+t)
    for i in range(3):
        eq(es[i].subs(t, -t), es[[2,1,0][i]], f"sigma root permutation {i+1}")
        eq(es[i].subs(t, tp), es[[1,0,2][i]], f"tau root permutation {i+1}")
    eq(r.subs(t,-t), r/a, "sigma vertical multiplier")
    eq(r.subs(t,tp), r, "tau vertical multiplier")

    mult = S.Matrix([[x0,c*x2,c*x1],
                     [x1,x0+c*x2,c*(x1+x2)],
                     [x2,x1,x0+c*x2]])
    norm = (x0**3+2*c*x0*x0*x2+c*c*x0*x2*x2-c*x0*x1*x1
            -3*c*x0*x1*x2+c*x1**3-c*c*x1*x2*x2+c*c*x2**3)
    quad = -3*x0*x0+4*c*x1*x1+12*c*x1*x2-4*c*x0*x2
    eq(mult.det(), norm, "explicit cubic norm")
    eq(S.resultant(e**3-c*e-c, x0+x1*e+x2*e*e, e),
       norm, "norm equals resultant")
    us = [x0+x1*ei+x2*ei**2 for ei in es]
    nt, qt = norm.subs(c,ct), quad.subs(c,ct)
    eq(S.prod(us), nt, "norm splits into the three branch lines")
    eq(sum(ui*ui for ui in us)-2*sum(us[i]*us[k] for i in range(3) for k in range(i+1,3)),
       qt, "descended conic")
    eq(sum(es[i]*us[i] for i in range(3)),ct*(2*x1+3*x2),
       "trace hyperplane")
    eq(us[0]-(a+1)*us[1]+a*us[2],
       ct*(2*x1+3*x2)/es[0], "fourth branch line")
    eq(d/es[0], -6*r*r/ct, "arithmetic square factor with its sign")
    # The preceding factor identities give the complete sextic identity.
    eq((d/es[0])*ct, -6*r*r, "complete sextic multiplier")
    V = S.Matrix([[1,ei,ei**2] for ei in es])
    det = -t*(t*t-9)*(t*t+3)**3/(4*(t*t-1)**3)
    eq(V.det(), det, "nonzero Vandermonde determinant")
    inverse = V.inv()
    assert all(S.cancel(z) == 0 for z in V*inverse-S.eye(3))
    checks += 1
    print(f"PASS {checks:02d}: explicit inverse of the linear projective change")
    invrows = [[(ei*ei-ct)/(3*ei*ei-ct) for ei in es],
               [ei/(3*ei*ei-ct) for ei in es],
               [1/(3*ei*ei-ct) for ei in es]]
    assert all(S.cancel(z) == 0 for z in S.Matrix(invrows)*V-S.eye(3))
    checks += 1
    print(f"PASS {checks:02d}: Lagrange formula for the inverse coordinates")
    # Forms: [u:v:w]=[A:C:A+B+C], W=r*zeta, x2=1.
    va = us[1].subs(x2,1)
    aa = S.cancel(us[0].subs(x2,1)/va)
    bb = S.cancel((us[2]-us[0]-us[1]).subs(x2,1)/va)
    jac = S.diff(aa,x0)*S.diff(bb,x1)-S.diff(aa,x1)*S.diff(bb,x0)
    eq(jac*va**3/r, -det/r, "affine double-plane two-form")
    eq(det/(b*r)/S.diff(j,t), -ct*ct/2, "exact descended two-form")
    gram = S.Matrix([[-3,0,-2*c],[0,4*c,6*c],[-2*c,6*c,0]])
    eq(gram.det(), 4*c*c*(27-4*c), "smoothness determinant of the conic")
    eq(quad.subs({x0:0,x1:0,x2:1}),0,"rational point on the descended conic")
    eq(quad.subs(x1,-3*x2/2),
       -3*x0*x0-4*c*x0*x2-9*c*x2*x2,"intersection with the fourth line")
    eq(S.discriminant(quad.subs({x1:-S.Rational(3,2),x2:1}),x0),
       4*c*(4*c-27), "quadratic field of the two transverse intersections")
    s = S.symbols("s")
    parametrization = {x0:4*c*(3*s-1),x1:4*c*s*(3*s-1),x2:3-4*c*s*s}
    eq(quad.subs(parametrization, simultaneous=True),0,
       "rational parametrization of the descended conic")
    print(f"PASS: {checks} exact coarse-plane checks; smooth minimal descent is proved in papers/quaternionic-k3.tex.")



def verify_d15_split_isogenies():
    import sympy as s
    from fractions import Fraction

    N = 0
    def check(name, expression=0):
        nonlocal N
        if expression is not True:
            assert s.cancel(expression) == 0, (name, s.factor(expression))
        N += 1
        print(f'PASS {N}: {name}')

    a, K = s.symbols('a K')
    d = 6*a/(a+1)
    A = K+1
    B = (a+1)*K+a
    C = 2*K+1
    H = 4*(a+1)*K**2+4*a*K-1
    L = (a+2)*K+a+1
    J = 2*(a+1)*K+2*a+1
    r = [4*d*K**2*A*B, -d*K*B, d*K*A]
    x = s.symbols('x')
    f = s.prod(x-ri for ri in r)
    xP = 0
    xQ = -d*K**2/(a+1)
    yP2 = 4*d**3*K**4*A**2*B**2
    yQ2 = 216*a**4*K**4*J**2*L**2/(a+1)**6
    check('first section P', f.subs(x, xP)-yP2)
    check('second section Q', f.subs(x, xQ)-yQ2)
    check('Q first difference is a square times a constant', xQ-r[0]+d*K**2*J**2/(a+1))
    check('Q second difference', xQ-r[1]-d*a*K*L/(a+1))
    check('Q third difference', xQ-r[2]+d*K*L/(a+1))
    check('root difference 12', r[0]-r[1]-d*K*B*C**2)
    check('root difference 13', r[0]-r[2]-d*K*A*H)
    check('root difference 23', r[1]-r[2]+d*K*L)
    check('P height from local corrections', 4-(1+1+s.Rational(1,2)+s.Rational(1,2))-1)
    check('Q height from local corrections', 4-(1+1+s.Rational(1,2))-s.Rational(3,2))
    check('basis determinant', s.Matrix([[1,0],[0,s.Rational(3,2)]]).det()-s.Rational(3,2))

    # Universal isogeny, deck transformation, dual map and differentials.
    u,v,z = s.symbols('u v z')
    g = z*(z*z+u*z+v)
    c = u*u-4*v
    zp = z+u+v/z
    vf = 1-v/z**2
    check('universal degree-two quotient identity', g*vf**2-zp*(zp**2-2*u*zp+c))
    check('invariant differential', s.diff(zp,z)-vf)
    check('deck fixes quotient x', zp.subs(z,v/z)-zp)
    check('deck fixes quotient y', (-v/z**2)*vf.subs(z,v/z)-vf)
    zdual=(zp-2*u+c/zp)/4
    dupx=(3*z*z+2*u*z+v)**2/(4*g)-u-2*z
    check('dual composition x is multiplication by 2', zdual-dupx)
    dupy=-1+(3*z*z+2*u*z+v)*(z-dupx)/(2*g)
    check('dual composition y is multiplication by 2', vf*(1-c/zp**2)/8-dupy)
    check('dual differential multiplier', s.diff((z-2*u+c/z)/4,z)-2*(1-c/z**2)/8)

    ps = [B*C*C+A*H, -(B*C*C+L), L-A*H]
    bs = [d*d*K*K*A*B*C*C*H,d*d*K*K*B*L*C*C,-d*d*K*K*A*H*L]
    cs = [d*d*K*K*L*L,d*d*K*K*A*A*H*H,d*d*K*K*B*B*C**4]
    deltas = [256*d**6*K**6*A*B*C*C*H*L**4,
              256*d**6*K**6*A**4*B*C*C*H**4*L,
              -256*d**6*K**6*A*B**4*C**8*H*L]
    finite_prod=A*B*C*H*L
    R=s.QQ.frac_field(a)
    for i in range(3):
        js=[j for j in range(3) if j!=i]
        ai=2*r[i]-r[js[0]]-r[js[1]]
        bi=(r[i]-r[js[0]])*(r[i]-r[js[1]])
        ci=(r[js[0]]-r[js[1]])**2
        check(f'quotient {i+1} a coefficient', ai-d*K*ps[i])
        check(f'quotient {i+1} b factor', bi-bs[i])
        check(f'quotient {i+1} squared root difference', ci-cs[i])
        check(f'quotient {i+1} discriminant', 256*bi*ci*ci-deltas[i])
        c4=s.cancel(16*(4*ai*ai-3*ci))
        c4poly=s.Poly(c4,K,domain=R)
        assert min(m[0] for m,c0 in c4poly.terms())==2
        assert c4poly.degree()==8
        assert s.gcd(c4poly,s.Poly(finite_prod,K,domain=R)).degree()==0
        check(f'quotient {i+1} minimal c4 valuations and coprimeness',True)
        deg=s.Poly(deltas[i],K,domain=R).degree()
        assert 24-deg==[8,2,2][i]
        check(f'quotient {i+1} infinity discriminant valuation',True)

    # Geometric 2-descent: columns K,A,B,H,L; H may split, but its two
    # distinct simple roots enter with the same coefficient in this subgroup.
    rows=[[[1,0,1,0,0],[1,1,0,1,0],[0,1,1,0,0],[0,0,0,0,0]],
          [[1,0,1,0,0],[1,0,0,0,1],[1,0,1,0,0],[1,0,0,0,1]],
          [[1,1,0,1,0],[1,0,0,0,1],[1,1,0,0,0],[1,0,0,0,1]]]
    def rank2(mat):
        mat=[row[:] for row in mat]
        rank=0
        for col in range(len(mat[0])):
            k=next((k for k in range(rank,len(mat)) if mat[k][col]),None)
            if k is None: continue
            mat[rank],mat[k]=mat[k],mat[rank]
            for j in range(len(mat)):
                if j!=rank and mat[j][col]: mat[j]=[x^y for x,y in zip(mat[j],mat[rank])]
            rank+=1
        return rank
    for i,rr in enumerate(rows):
        rank=rank2(rr)
        assert rank==[3,2,3][i]
        check(f'quotient {i+1} geometric descent rank',True)
        index=16//(2**rank)
        assert index==[2,4,2][i]
        detmw=Fraction(6,index**2)
        dettriv=[256,1024,256][i]
        assert Fraction(dettriv,4)*detmw==96
        check(f'quotient {i+1} MW index, height determinant and NS determinant',True)



    # Explicit saturated bases on all three targets. The auxiliary parameter
    # rationalises the indicated square root; q represents sqrt(6).
    wpar, q6 = s.symbols('wpar q6')
    qY = 6*q6*a**2*K**2*J*L/(a+1)**3

    def shifted_point(xx, yy, torsion_index):
        jj = torsion_index
        others=[z for z in range(3) if z!=jj]
        beta=(r[jj]-r[others[0]])*(r[jj]-r[others[1]])
        return (s.cancel(r[jj]+beta/(xx-r[jj])),
                s.cancel(-beta*yy/(xx-r[jj])**2))

    def verify_half(name, index, xhalf, yhalf, sx, sy, aval):
        subs={a:aval}
        xx=s.factor(xhalf.subs(subs))
        yy=s.factor(yhalf.subs(subs))
        ai=s.factor((d*K*ps[index]).subs(subs))
        ci=s.factor(cs[index].subs(subs))
        def reduce(e):
            return s.factor(s.cancel(e).subs(q6**2,6))
        check(name+' lies on target',reduce(yy**2-xx*(xx**2-2*ai*xx+ci)))
        check(name+' dual x',reduce((xx-2*ai+ci/xx)/4-(sx-r[index]).subs(subs)))
        check(name+' dual y with exact sign',reduce(yy*(1-ci/xx**2)/8-sy.subs(subs)))

    # R1: wpar^2=-a, x=squared-root parameter theta1 times d*K*L.
    xR1=d*(a-1-2*wpar)*K*L/(a+1)
    yR1=2*q6*wpar*K*J*xR1/(a+1)
    verify_half('R1',0,xR1,yR1,xQ,qY,-wpar**2)

    # R3: wpar^2=a+1, dual image Q+T2.
    xR3=d*(a+2-2*wpar)*K*B*C**2/a
    yR3=2*q6*K*J*xR3/wpar
    xS,yS=shifted_point(xQ,qY,1)
    verify_half('R3',2,xR3,yR3,xS,yS,wpar**2-1)

    # R2: express sqrt(d) as q6*(wpar-1)/(wpar+1).
    aval=(wpar-1)**2/(4*wpar)
    sd=q6*(wpar-1)/(wpar+1)
    xR2=-d*A**2*H
    yR2=sd*C*xR2
    xS,yS=shifted_point(s.Integer(0),2*d*sd*K**2*A*B,0)
    verify_half('R2',1,xR2,yR2,xS,yS,aval)

    # S2: eta=wpar; sqrt(a(a+1))=(wpar^2-1)/(4*wpar).
    xS2=d*wpar*K*A*H
    yS2=2*sd*K*J*xS2
    xS,yS=shifted_point(xQ,qY,2)
    verify_half('S2',1,xS2,yS2,xS,yS,aval)
    for i,gram in enumerate([s.diag(2,s.Rational(3,4)),
                             s.diag(s.Rational(1,2),s.Rational(3,4)),
                             s.diag(2,s.Rational(3,4))]):
        check(f'target {i+1} full-basis determinant',gram.det()-[s.Rational(3,2),s.Rational(3,8),s.Rational(3,2)][i])

    print(f'PASS: {N} exact algebra and finite linear-algebra checks.')


def verify_c15d12_three_quotient_lattices():
    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
    from collections import Counter
    from itertools import product
    from math import lcm

    checks = 0
    def check(name, condition):
        nonlocal checks
        assert bool(condition), name
        checks += 1
        print(f"PASS {checks}: {name}")

    def negative_A(n):
        mat = -2*sp.eye(n)
        for j in range(n-1):
            mat[j,j+1] = mat[j+1,j] = 1
        return mat
    def negative_D4():
        mat = -2*sp.eye(4)
        for j in (1,2,3):
            mat[0,j] = mat[j,0] = 1
        return mat
    def f2_kernel(mat):
        rows = [[int(mat[i,j])%2 for j in range(mat.cols)] for i in range(mat.rows)]
        pivots = []
        r = 0
        for col in range(mat.cols):
            chosen = next((j for j in range(r,mat.rows) if rows[j][col]),None)
            if chosen is None:
                continue
            rows[r], rows[chosen] = rows[chosen], rows[r]
            for j in range(mat.rows):
                if j != r and rows[j][col]:
                    rows[j] = [x^y for x,y in zip(rows[j],rows[r])]
            pivots.append(col)
            r += 1
        free = [j for j in range(mat.cols) if j not in pivots]
        ans=[]
        for j in free:
            vec=[0]*mat.cols; vec[j]=1
            for row,pivot in enumerate(pivots):
                vec[pivot]=rows[row][j]
            ans.append(sp.Matrix(vec))
        return ans
    def two_torsion_values(gram):
        basis=f2_kernel(gram)
        ans=Counter()
        for coeffs in product((0,1),repeat=len(basis)):
            vec=sum((c*v for c,v in zip(coeffs,basis)),sp.zeros(gram.rows,1))
            ans[sp.Mod((vec.T*gram*vec)[0]/4,2)] += 1
        return ans
    expected_values={
        1:Counter({sp.Rational(0):2,sp.Rational(1):2,sp.Rational(1,2):2,sp.Rational(3,2):2}),
        2:Counter({sp.Rational(0):2,sp.Rational(1):2,sp.Rational(3,2):4}),
        3:Counter({sp.Rational(0):2,sp.Rational(1):2,sp.Rational(1,2):2,sp.Rational(3,2):2}),
    }
    for which in (1,2,3):
        if which in (1,3):
            blocks=[negative_D4(),negative_A(7),negative_A(1),negative_A(3)]
            first=[0,4,0,0] if which==1 else [1,0,0,2]
            profiles=[first,[2,2,0,1],[1,4,0,2]]
            heights=[sp.Rational(2),sp.Rational(3,4)]
        else:
            blocks=[negative_D4(),negative_A(1),negative_A(1),negative_A(3),negative_A(3),negative_A(3)]
            profiles=[[0,1,1,2,1,1],[2,0,0,1,1,1],[1,0,0,2,2,2]]
            heights=[sp.Rational(1,2),sp.Rational(3,4)]
        R=sp.diag(*blocks); n=R.rows
        G=sp.diag(R,-heights[0],-heights[1])
        columns=[sp.eye(n+2)[:,j] for j in range(n)]
        for row,profile in enumerate(profiles):
            vec=sp.zeros(n,1); offset=0
            for block_index,component in enumerate(profile):
                if component:
                    pos=component if block_index==0 else component-1
                    vec[offset+pos]=1
                offset+=blocks[block_index].rows
            lifted=sp.Matrix.vstack(R.inv()*vec,sp.zeros(2,1))
            if row<2:
                lifted[n+row]=1
            columns.append(lifted)
        generators=sp.Matrix.hstack(*columns)
        denominator=lcm(*[int(x.q) for x in generators])
        basis=hermite_normal_form((denominator*generators).applyfunc(sp.Integer))/denominator
        gram=sp.simplify(basis.T*G*basis)
        check(f'NS{which} generator recipe gives an integral lattice',all(x.q==1 for x in gram))
        check(f'NS{which} is even',all(int(gram[j,j])%2==0 for j in range(gram.rows)))
        check(f'NS{which} determinant',gram.det()==-96)
        smith=[abs(int(x)) for x in smith_normal_form(gram,domain=sp.ZZ).diagonal() if abs(x)!=1]
        expected=[2,2,24] if which==2 else [2,4,12]
        check(f'NS{which} discriminant group',smith==expected)
        check(f'NS{which} discriminant two-torsion values',two_torsion_values(gram)==expected_values[which])

    # There are seven index-two sublattices, with exactly three O(L)-orbits.
    N=sp.diag(1,1,-3); Lgram=4*N
    v=sp.Matrix([1,2,1]); reflection=sp.eye(3)-v*v.T*N
    check('integral reflection preserves L',reflection.T*Lgram*reflection==Lgram)
    check('reflection induces coordinate transposition (13)',reflection.applyfunc(lambda x:int(x)%2)==sp.Matrix([[0,0,1],[0,1,0],[1,0,0]]))
    normals=[v for v in product((0,1),repeat=3) if any(v)]
    check('seven nonzero normals have orbit sizes 3,3,1',Counter(map(sum,normals))==Counter({1:3,2:3,3:1}))
    bases=[sp.diag(2,1,1),sp.Matrix([[1,1,0],[1,-1,0],[0,0,1]]),sp.Matrix([[1,2,2],[1,-1,-2],[0,1,2]])]
    forms=[sp.diag(8,2,-6),sp.diag(4,4,-6),sp.diag(sp.Matrix([[4,2],[2,4]]),-8)]
    for i,(basis,form) in enumerate(zip(bases,forms),1):
        check(f'plane type {i} has index two',abs(basis.det())==2)
        check(f'plane type {i} integral Gram identity',basis.T*Lgram*basis/2==form)
        check(f'plane type {i} determinant',form.det()==-96)
    check('Kummer plane has integral discriminant values on two-torsion',set(two_torsion_values(forms[2]))=={sp.Rational(0),sp.Rational(1)})
    check('weight-one plane has a half-integral two-torsion value',sp.Rational(1,2) in two_torsion_values(forms[0]))
    check('both actual T halves are odd',any((x/2)%2 for x in forms[0].diagonal()) and any((x/2)%2 for x in forms[1].diagonal()))
    print(f'PASS: {checks} exact algebra and lattice groups; geometry is proved in the manuscript.')
    return checks


def verify_d15_tangent_ratio_cover():
    import sympy as sy
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
    from sympy.polys.domains import ZZ

    count = 0
    def eq(label, value):
        nonlocal count
        assert sy.cancel(value) == 0, label
        count += 1
        print(f'PASS cover {count}: {label}')
    def ok(label, condition):
        nonlocal count
        assert condition, label
        count += 1
        print(f'PASS cover {count}: {label}')
    a, d, z, s, K, U, q, b = sy.symbols('ca cd cz cs cK cU cq cb')
    w = z*z
    c = a+1
    fs = d*(s-z)*(s+z)*(2*s+w+1)*(2*a*s+c*w-1)
    ft = d*K*(U-4*K)*((K+1)*U+1)*((c*K+a)*U-1)
    km, um = w/(2*s), 2*s
    eq('degree-two map defining identity', ft.subs({K:km,U:um}, simultaneous=True)-w*fs/s**2)
    jac = sy.Matrix([km,um]).jacobian([z,s]).det()
    eq('two-form multiplier', jac/(z/s)-2)
    eq('deck preserves quartic',fs.subs(z,-z)-fs)
    E=[d*(z-1)**2*(w-c),d*(z+1)**2*(w-c),-a*d*(w-1)**2]
    C=d*(w-1)**2*(w-c)/2
    den=s+(w+1)/2
    xm=C/den
    eq('quartic to Weierstrass', C*C*fs/den**4-sy.prod(xm-e for e in E))
    eq('inverse coordinate', C/xm-(w+1)/2-s)
    pp=c*w+2*a*z-1;pm=c*w-2*a*z-1
    eq('first root difference',E[0]-E[1]+4*d*z*(w-c))
    eq('second root difference',E[0]-E[2]-d*(z-1)**2*pp)
    eq('third root difference',E[1]-E[2]-d*(z+1)**2*pm)
    discr=256*d**6*z**2*(w-1)**4*(w-c)**2*pp**2*pm**2
    eq('discriminant',16*sy.prod((E[i]-E[j])**2 for i in range(3) for j in range(i))-discr)
    ok('finite discriminant degree 22',sy.degree(discr,z)==22)
    eq('quadratic discriminants',sy.discriminant(pp,z)-4*(a*a+a+1))
    eq('no accidental common P roots',sy.resultant(pp,pm,z)+16*a*a*(a+1))
    # Sections: Y is delta times Ybar, with delta^2=d/a.
    Xp=d*(w-1)*(w-c)/q
    Yp=2*d/q*(w-1)*(w-c)*((a*q+1)*w-(a*q+1)-a)
    aq=-4*q/(3*q*q+2*q-1)
    eq('section P', (Yp*Yp*d/a-sy.prod(Xp-e for e in E)).subs(a,aq))
    Xs=sy.Integer(0);Ys=d*a*(w-1)**2*(w-c)
    eq('section S',Ys*Ys*d/a-sy.prod(Xs-e for e in E))
    Xq=-a*d*(w-c)*(w-1/c)
    Yq=d*a*a*b*z*(w-c)*(w-1/c**2)
    eq('section Q',(Yq*Yq*d/a-sy.prod(Xq-e for e in E)).subs(a,b*b-1))
    Xr=d*(b+1)/(b-1)*(z-b)*(w-1)*((2*b-1)*z-b+2)
    Yr=-2*d*(b+1)/(b-1)*(z-b)*(w-1)*(b*z+1)*(b*b*w-2*(b*b-1)*z-1)
    eq('section R',(Yr*Yr*d/a-sy.prod(Xr-e for e in E)).subs(a,b*b-1))
    # For addition take d=a,delta=1. All expressions for arbitrary d are
    # recovered by X -> delta^2 X, Y -> delta^3 Y, delta^2=d/a.
    sub={a:b*b-1,d:b*b-1}
    EE=[e.subs(sub,simultaneous=True) for e in E]
    aa2=-sum(EE);aa4=sum(EE[i]*EE[j] for i in range(3) for j in range(i))
    xs,ys=Xs,Ys.subs(sub,simultaneous=True)
    xq,yq=[v.subs(sub,simultaneous=True) for v in [Xq,Yq]]
    xr,yr=[v.subs(sub,simultaneous=True) for v in [Xr,Yr]]
    sl=sy.factor((yq-ys)/(xq-xs))
    xsum=sy.factor(sl*sl-aa2-xs-xq)
    ysum=sy.factor(-ys+sl*(xs-xsum))
    dl=sy.factor((3*xr*xr+2*aa2*xr+aa4)/(2*yr))
    xdouble=sy.factor(dl*dl-aa2-2*xr)
    ydouble=sy.factor(-yr+dl*(xr-xdouble))
    eq('2R=S+Q x',xdouble-xsum)
    eq('2R=S+Q y',ydouble-ysum)
    eq('P fixed by z sign',Xp.subs(z,-z)-Xp)
    eq('P ordinate fixed by z sign',Yp.subs(z,-z)-Yp)
    eq('Q negated by z sign',Yq.subs(z,-z)+Yq)
    k=(q+1)/(q-1)
    eq('marked root of P+',pp.subs(z,k).subs(a,aq))
    eq('P first descent factor',Xp-E[0]-d*(1-q)/q*(w-c)*(z-1)*(z-k))
    eq('P second descent factor',Xp-E[1]-d*(1-q)/q*(w-c)*(z+1)*(z+k))
    eb=[e.subs(a,b*b-1) for e in E]
    eq('R first descent factor',Xr-eb[0]-2*d/(b-1)*(z-b)*(z-1)*(b*z+1)**2)
    eq('R second descent factor',Xr-eb[1]-2*d/(b-1)*(z-b)*(z+1)*(b*b*w-2*(b*b-1)*z-1))
    eq('R third descent factor',Xr-eb[2]-d*(b+1)/(b-1)*(w-1)*(b*b*w-2*(b*b-1)*z-1))
    eq('coefficient-field beta character',Xr-Xr.subs(b,-b)-4*d*b/(b*b-1)*(w-1)*(b*b*w-2*(b*b-1)*z-1))
    # First-component square classes, columns z,z-l,z-k,z+b,z-1.
    descent=sy.Matrix([[0,0,1,1,1],[0,0,0,1,0],[0,0,0,0,1],[1,1,1,1,0],[0,1,1,0,0]])
    ok('five independent 2-descent classes',int(descent.det())%2==1)
    components={
      'P':[1,1,0,0,1,1,1,0,1,0],
      'S':[2,2,0,0,1,1,0,0,0,0],
      'R':[1,3,0,0,1,0,0,0,1,1],
      'Q':[0,0,0,0,1,1,0,0,0,0],
      'T1':[2,0,1,1,1,1,1,1,0,0],
      'T3':[2,2,0,0,0,0,1,1,1,1]}
    sizes=[4,4]+[2]*8
    def contr(u,v):return sum(sy.Rational(min(i,j)*(n-max(i,j)),n) for i,j,n in zip(u,v,sizes))
    for name,h in [('P',sy.Rational(1,2)),('S',1),('Q',3),('R',1),('T1',0),('T3',0)]:
        eq('height '+name,4-contr(components[name],components[name])-h)
    for u,v,h,inter in [('P','S',0,0),('P','R',0,0),('S','R',sy.Rational(1,2),0),('R','T1',0,1),('R','T3',0,0)]:
        eq('height pairing '+u+','+v,2-inter-contr(components[u],components[v])-h)
    height=sy.Matrix([[sy.Rational(1,2),0,0],[0,1,sy.Rational(1,2)],[0,sy.Rational(1,2),1]])
    eq('height determinant',height.det()-sy.Rational(3,8))
    # Reproduce the integral NS lattice directly from the geometric component table.
    n=19;G=sy.zeros(n);G[0,0]=-2;G[0,1]=G[1,0]=1
    fibers=[(4,[2,3,4]),(4,[5,6,7])]+[(2,[8+j]) for j in range(8)]
    for typ,inds in fibers:
        for i in inds:G[i,i]=-2
        for i,j in zip(inds,inds[1:]):G[i,j]=G[j,i]=1
    for j,name in enumerate(['P','S','R'],16):
        G[j,j]=-2;G[j,1]=G[1,j]=1
        for comp,(typ,inds) in zip(components[name],fibers):
            if comp:G[j,inds[comp-1]]=G[inds[comp-1],j]=1
    eq('integral intersection determinant before torsion',G.det()-1536)
    inv=G.inv();tv=[]
    for name in ['T1','T3']:
        inter=sy.zeros(n,1);inter[1]=1
        for comp,(typ,inds) in zip(components[name],fibers):
            if comp:inter[inds[comp-1]]=1
        if name=='T1':inter[18]=1
        v=inv*inter;tv.append(v)
        eq('torsion divisor norm '+name,(v.T*G*v)[0]+2)
    gens=sy.eye(n).row_join(sy.Matrix.hstack(*tv));denom=sy.ilcm(*[u.q for u in gens])
    basis=hermite_normal_form((denom*gens).applyfunc(lambda x:sy.Integer(x)))/denom
    NS=basis.T*G*basis
    ok('NS extension integral and even',all(x.q==1 for x in NS) and all(NS[i,i]%2==0 for i in range(n)))
    eq('torsion extension index',1/basis.det()-4)
    eq('NS discriminant',NS.det()-96)
    smith=smith_normal_form(NS,domain=ZZ)
    ok('NS Smith invariants',[abs(smith[i,i]) for i in range(n) if abs(smith[i,i])!=1]==[2,2,24])
    arr=[[int(NS[i,j])%2 for j in range(n)] for i in range(n)];piv=[];row=0
    for col in range(n):
        lead=next((i for i in range(row,n) if arr[i][col]),None)
        if lead is None:continue
        arr[row],arr[lead]=arr[lead],arr[row]
        for i in range(n):
            if i!=row and arr[i][col]:arr[i]=[u^v for u,v in zip(arr[i],arr[row])]
        piv.append(col);row+=1
    ker=[]
    for free in [j for j in range(n) if j not in piv]:
        v=[0]*n;v[free]=1
        for i,pivot in enumerate(piv):v[pivot]=arr[i][free]
        ker.append(sy.Matrix(v))
    values=[]
    for mask in range(1,1<<len(ker)):
        v=sum((ker[j] for j in range(len(ker)) if mask>>j&1),sy.zeros(n,1))/2
        values.append((v.T*NS*v)[0]%2)
    ok('NS two-torsion quadratic form',sorted(values)==[0,1,1]+[sy.Rational(3,2)]*4)
    ok('full lattice has no possible odd residual index',all(96%(p*p) for p in sy.primerange(3,11)))
    print(f'PASS: {count} tangent-cover checks; geometry and lattice classification are manuscript inputs.')



def verify_c15d12_fourteen_curve_bound():
    from fractions import Fraction as F
    from itertools import product
    count=0
    def check(name,condition):
        nonlocal count
        assert condition,name
        count+=1
        print(f'PASS {count}: {name}')
    # D4 arms use F2^2={0,1,2,3}; remaining component groups are cyclic.
    # Fiber order: 0,infinity,C,A,B,L,H+,H-.
    cp=[1,2,0,1,1,0,0,0]
    cq=[1,2,0,0,0,1,0,0]
    ct1=[1,0,2,1,1,0,1,1]
    ct2=[2,2,2,0,1,1,0,0]
    moduli=[None,4,4,2,2,2,2,2]
    def components(n,m,t):
        out=[]
        for j in range(8):
            if j==0:
                x=(cp[j] if n%2 else 0)^(cq[j] if m%2 else 0)^(ct1[j] if t&1 else 0)^(ct2[j] if t&2 else 0)
            else:
                x=(n*cp[j]+m*cq[j]+(t&1)*ct1[j]+((t>>1)&1)*ct2[j])%moduli[j]
            out.append(x)
        return out
    def correction(a,b):
        ans=F(0)
        for j,(x,y) in enumerate(zip(a,b)):
            if not x or not y:continue
            if j==0:ans+=F(1) if x==y else F(1,2)
            else:ans+=F(min(x,y)*(moduli[j]-max(x,y)),moduli[j])
        return ans
    sections={}
    for n,m,t in product(range(-2,3),range(-1,2),range(4)):
        h=F(n*n)+F(3*m*m,2)
        if h>4:continue
        c=components(n,m,t)
        o=(h-4+correction(c,c))/2
        sections[(n,m,t)]={'n':n,'m':m,'t':t,'c':c,'o':o,'h':h}
    def S(n,m,t):return ('S',n,m,t)
    def C(v,j):return ('F',v,j)
    def intersection(a,b):
        if a[0]==b[0]=='S':
            p,q=sections[a[1:]],sections[b[1:]]
            return 2+p['o']+q['o']-F(p['n']*q['n'])-F(3*p['m']*q['m'],2)-correction(p['c'],q['c'])
        if a[0]==b[0]=='F':
            if a[1]!=b[1]:return 0
            v,j=a[1:];ell=b[2]
            if j==ell:return -2
            if v==0:return 1 if 4 in (j,ell) else 0
            n=moduli[v]
            if n==2:return 2
            return 1 if (j-ell)%n in (1,n-1) else 0
        if a[0]=='F':a,b=b,a
        return int(sections[a[1:]]['c'][b[1]]==b[2])
    O=S(0,0,0)
    section_candidates={S(*key) for key,value in sections.items() if value['o']==0}
    fiber_candidates={C(0,j) for j in (1,2,3,4)}|{C(v,j) for v in range(1,8) for j in range(1,moduli[v])}
    check('height at most four gives exactly forty-four section classes',len(sections)==44)
    check('exactly twenty-three sections are disjoint from O',len(section_candidates)==23)
    check('exactly fifteen fiber components are disjoint from O',len(fiber_candidates)==15)
    check('all listed candidates have self-intersection minus two',all(intersection(c,c)==-2 for c in section_candidates|fiber_candidates))
    groups=[
      [C(1,1),C(1,2)],[C(1,3)],
      [C(2,1),C(2,2)],[C(2,3)],
      [C(0,1),C(0,4)],
      [S(-1,0,3),S(1,0,1),C(6,1)],
      [S(-1,0,1),S(1,0,3),C(7,1)],
      [S(-1,0,0),S(0,-1,3),S(0,1,3),S(1,0,2),C(3,1)],
      [S(-1,-1,0),S(-1,1,0),S(1,0,0),C(4,1)],
      [S(-1,0,2),S(1,-1,0),S(1,1,0),C(5,1)],
      [S(-2,0,0),S(0,-1,0),S(0,0,1),S(0,1,0),S(2,0,0)],
      [S(0,0,2),C(0,2)],
      [S(0,-1,2),S(0,0,3),S(0,1,2),C(0,3)],
    ]
    flat=[c for row in groups for c in row]
    check('thirteen groups partition all thirty-eight candidates',len(flat)==len(set(flat))==38 and set(flat)==section_candidates|fiber_candidates)
    for j,row in enumerate(groups,1):
        check(f'group {j} contains only pairwise intersecting curves',all(intersection(c,e)>0 for k,c in enumerate(row) for e in row[:k]))
    witness=[O,S(2,0,0),C(0,1),C(0,2),C(0,3),C(1,1),C(1,3),C(2,1),C(2,3)]+[C(v,1) for v in range(3,8)]
    check('fourteen-curve witness has distinct minus-two classes',len(set(witness))==14 and all(intersection(c,c)==-2 for c in witness))
    check('fourteen-curve witness is pairwise disjoint',all(intersection(c,e)==0 for k,c in enumerate(witness) for e in witness[:k]))
    print(f'PASS: {count} exact curve-configuration groups; completeness follows from translation and the height bound proved in the manuscript.')
    return count



def verify_d15_rank_one_return():
    import sympy as sy

    count=0
    def eq(label,value):
        nonlocal count
        assert sy.cancel(value)==0,label
        count+=1;print(f'PASS return {count}: {label}')
    def ok(label,value):
        nonlocal count
        assert value,label
        count+=1;print(f'PASS return {count}: {label}')
    a,d,K,U,w,x,y,A,B,t=sy.symbols('ra rd rK rU rw rx ry rA rB rt')
    c=a+1;F=c*w*w-3*a*w-1;H=(c*w-1)**2-4*a*a*w
    aa=-2*d*w*F;bb=d*d*w*w*(w-1)**2*H
    FF=d*K*(U-4*K)*((K+1)*U+1)*((c*K+a)*U-1)
    wm=K*U;D=U+wm+1
    xm=d*wm*(wm-1)**2*(c*wm+a*U-1)/D
    ym=d*wm*U*(wm-1)**2*(wm-c)/D**2 # y=ym*V
    eq('direct defining identity',ym*ym*FF-xm*(xm*xm+aa.subs(w,wm)*xm+bb.subs(w,wm)))
    fm=xm/(d*wm*(wm-1)**2)
    um=((c-fm)*wm-fm-1)/(fm-a)
    eq('inverse U',um-U)
    eq('inverse K',wm/um-K)
    jac=sy.Matrix([wm,xm]).jacobian([K,U]).det()
    eq('relative two-form multiplier',jac/ym+1)
    disc=16*bb**2*(aa*aa-4*bb)
    eq('pencil discriminant',disc-256*d**6*w**7*(w-1)**4*(w-c)**2*H**2)
    c4=16*(aa*aa-3*bb)
    ok('I1 star vanishing at zero',sy.Poly(c4,w).nth(0)==0 and sy.Poly(c4,w).nth(1)==0 and sy.Poly(c4,w).nth(2)!=0)
    ok('I1 star vanishing at infinity',sy.degree(c4,w)==6 and sy.degree(disc,w)==17)
    eq('H discriminant',sy.discriminant(H,w)-16*a*a*(a*a+a+1))
    eq('H avoids w=1',H.subs(w,1)+3*a*a)
    eq('H avoids w=c',H.subs(w,c)-a**4)
    # Generator: actual arithmetic normalization d=6a/c.
    dg=6*a/c
    xg=d*a**3/c*w*w
    yg=d*a*a*w*w*(w-c)*(w-c**-2) # ordinate is sqrt(6)*yg
    eq('rank-one generator',(6*yg**2-xg*(xg*xg+aa*xg+bb)).subs(d,dg))
    # General standard two-isogeny with differential multiplier 1.
    xp=x+A+B/x;ymult=1-B/x**2
    eq('standard isogeny identity',ymult**2*x*(x*x+A*x+B)-xp*(xp*xp-2*A*xp+A*A-4*B))
    eq('standard isogeny one-form',sy.diff(xp,x)/ymult-1)
    eq('rank-one coefficient identity',F*F-(w-1)**2*H-4*w*(w-c)**2)
    aout=4*d*w*F;bout=16*d*d*w**3*(w-c)**2
    eq('quotient coefficients',aa*aa-4*bb-bout)
    outdisc=16*bout*bout*(aout*aout-4*bout)
    eq('quotient discriminant',outdisc-65536*d**6*w**8*(w-c)**4*(w-1)**2*H)
    ok('I2 star discriminant orders',sy.degree(outdisc,w)==16 and sy.Poly(outdisc,w).nth(8)!=0 and all(sy.Poly(outdisc,w).nth(i)==0 for i in range(8)))
    # Exact original-family identifications.
    apr=-1/c;cpr=a/c;up=-w/c
    pp=1/(4*cpr**3);qq=apr**3/(4*cpr**3)
    P=4*(1+up)*(pp*up+qq)-up
    Q=P*P-64*pp*qq*up*(1+up)**2
    eq('original P coefficient',P-F/a**3)
    eq('original Q coefficient',Q-(w-1)**2*H/a**6)
    AY=12*up*P;BY=36*up**2*Q
    eq('S3-translated Y quadratic coefficient',aa.subs(d,dg)-a**4*AY)
    eq('S3-translated Y linear coefficient',bb.subs(d,dg)-a**8*BY)
    AX=-6*up*P;BX=576*pp*qq*up**3*(1+up)**2
    eq('quotient is original X quadratic coefficient',aout.subs(d,dg)-4*a**4*AX)
    eq('quotient is original X linear coefficient',bout.subs(d,dg)-16*a**8*BX)
    # Image of the original known section.
    GX=6*up*up;GY=24*up*up*(1+up)*(qq-pp*up)
    eq('original generator x',xg.subs(d,dg)-a**4*GX)
    eq('original generator y coefficient',yg.subs(d,dg)+a**6*GY)
    eq('t parameter action',(1-apr)/(1+apr)-((1-a)/c+3)/(1-(1-a)/c))
    kp=-1/(U+2);uup=-(U+2)/D
    oldbase=apr*(kp*uup+uup+1)/(kp*uup)
    eq('S3 action on original elliptic base',oldbase+wm/c)
    eq('Y two-form normalization',(-1/c)*(1/a**4)/(-1/a**6)*(1/c)-a*a/(c*c))
    eq('X-return two-form normalization',(-1/c)*(1/(4*a**4))/(1/(8*a**6))*(1/c)+2*a*a/(c*c))
    eq('t form multiplier',(-2*a*a/c**2).subs(a,(1-t)/(1+t))+(1-t)**2/2)
    D0=-d*a**3
    eq('old rational surface twist quadratic coefficient',D0*2*P+2*d*F)
    eq('old rational surface twist linear coefficient',D0**2*Q-d*d*(w-1)**2*H)
    eq('arithmetic twist square class',(D0/(-6/c)).subs(d,dg)-a**4)
    print(f'PASS: {count} rank-one-return checks; full MW, minimal fields and geometry are proved in the manuscript.')



def verify_c15d12_multisection_candidates():
    import sympy as s
    from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form
    from math import lcm,prod
    checks=0
    def check(name,value):
        nonlocal checks
        assert value,name
        checks+=1
        print(f'PASS {checks}: {name}')
    def negative_A(n):
        m=-2*s.eye(n)
        for j in range(n-1):m[j,j+1]=m[j+1,j]=1
        return m
    D=-2*s.eye(4)
    for j in (1,2,3):D[0,j]=D[j,0]=1
    blocks=[D,negative_A(3),negative_A(3)]+[negative_A(1)]*5
    root=s.diag(*blocks)
    G=s.diag(s.Matrix([[0,1],[1,0]]),root,-1,-s.Rational(3,2))
    columns=[s.eye(19)[:,j] for j in range(17)]
    profiles=[[1,2,0,1,1,0,0,0],[1,2,0,0,0,1,0,0],[1,0,2,1,1,0,1,1],[2,2,2,0,1,1,0,0]]
    for j,profile in enumerate(profiles):
        vec=s.zeros(15,1);offset=0
        for h,c in enumerate(profile):
            if c:vec[offset+(c if h==0 else c-1)]=1
            offset+=blocks[h].rows
        out=s.Matrix.vstack(s.zeros(2,1),root.inv()*vec,s.zeros(2,1))
        if j<2:out[17+j]=1
        columns.append(out)
    gen=s.Matrix.hstack(*columns)
    denominator=lcm(*[int(x.q) for x in gen])
    basis=hermite_normal_form((gen*denominator).applyfunc(s.Integer))/denominator
    NS=basis.T*G*basis
    check('source NS determinant and integrality',NS.det()==192 and all(x.q==1 for x in NS))
    O=s.eye(19)[:,0]-s.eye(19)[:,1]
    P2=s.eye(19)[:,0]+s.eye(19)[:,1]+2*s.eye(19)[:,17]
    selected=[3,4,5,6,8,9,11,12,13,14,15,16]
    curves=s.Matrix.hstack(O,P2,*[s.eye(19)[:,j] for j in selected])
    check('fourteen-curve Gram matrix',curves.T*G*curves==-2*s.eye(14))
    integral=basis.inv()*curves
    check('fourteen classes are integral',all(x.q==1 for x in integral))
    smith=smith_normal_form(integral.applyfunc(s.Integer),domain=s.ZZ)
    diagonal=[abs(int(smith[j,j])) for j in range(14)]
    check('primitive closure index eight',diagonal==[1]*11+[2]*3 and prod(diagonal)==8)
    lam0=s.Matrix.vstack(s.zeros(2,1),root.inv()[:,0],s.zeros(2,1))
    laminf=s.Matrix.vstack(s.zeros(2,1),root.inv()[:,5],s.zeros(2,1))
    lamc=s.Matrix.vstack(s.zeros(2,1),root.inv()[:,8],s.zeros(2,1))
    def candidate(d,alpha,beta,gamma,v):
        return d*(s.eye(19)[:,0]+s.eye(19)[:,1]+s.eye(19)[:,17])+alpha*lam0+beta*laminf+gamma*lamc+v*s.eye(19)[:,18]
    fixed=[(4,2,0,2,-2),(4,2,0,2,2),(4,2,2,0,-2),(4,2,2,0,2),(8,1,2,6,-4),(10,2,2,6,-6)]
    vectors=[]
    for row in fixed:
        v=candidate(*row);vectors.append(v)
        check(f'candidate {row} is integral with stated degree, norm and fourteen orthogonalities',all(x.q==1 for x in basis.inv()*v) and v[0]==row[0] and (v.T*G*v)[0]==-2 and v.T*G*curves==s.zeros(1,14))
    four=s.Matrix.hstack(*vectors[:4])
    expected=s.Matrix([[-2,10,2,14],[10,-2,14,2],[2,14,-2,10],[14,2,10,-2]])
    check('degree-four intersection matrix',four.T*G*four==expected)
    check('degree-eight and degree-ten classes are orthogonal',(vectors[4].T*G*vectors[5])[0]==0)
    print(f'PASS: {checks} fixed lattice-certificate groups; irreducibility and curve equations are not asserted.')
    return checks



if __name__ == "__main__":
    verify_d15_coarse_plane()
    verify_d15_split_isogenies()
    verify_c15d12_three_quotient_lattices()
    verify_d15_tangent_ratio_cover()
    verify_c15d12_fourteen_curve_bound()
    verify_d15_rank_one_return()
    verify_c15d12_multisection_candidates()
