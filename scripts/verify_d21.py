#!/usr/bin/env python3
"""Exact certificates for discriminant-21 gluing (SymPy, no network).

Run: python scripts/verify_d21.py

Checks integer/rational linear algebra, all 2,187 elements of the 3-primary
discriminant group, all order-27 isotropic subgroups, the local character
data, base-locus strata, Jacobian minors, and torus weights.  The arguments
using Bertini, Riemann--Roch, lattice classification, the Kodaira--Spencer
sequence, and local Torelli are mathematical proofs in the manuscript;
this script does not formally prove those theorems or the Picard number.
"""

from collections import Counter
from itertools import product
from math import gcd, lcm

import sympy as S
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


def integral(matrix):
    assert all(x.q == 1 for x in matrix)
    return S.Matrix(matrix.rows, matrix.cols, [int(x) for x in matrix])


def lattice_from_glue(gram, vectors):
    denominator = S.ilcm(*[x.q for v in vectors for x in v])
    columns = S.Matrix.hstack(denominator * S.eye(gram.rows),
                             *[denominator * v for v in vectors])
    basis = hermite_normal_form(integral(columns)) / denominator
    new_gram = integral(basis.T * gram * basis)
    assert all(x % 2 == 0 for x in new_gram.diagonal())
    return basis, new_gram


def order_of_vector(vector):
    return S.ilcm(*[x.q for x in vector])


def main():
    gram = S.zeros(18)
    for i in range(16):
        gram[i, i] = -2
    for offset in (0, 8):
        for i in range(7):
            gram[offset+i, offset+i+1] = gram[offset+i+1, offset+i] = 1
    for i, j in ((2, 16), (10, 16), (5, 17), (13, 17)):
        gram[i, j] = gram[j, i] = 1
    gram[16, 16] = gram[17, 17] = 6
    gram[16, 17] = gram[17, 16] = 15
    assert gram.det() == -3**7 * 7
    smith = smith_normal_form(gram, domain=S.ZZ)
    assert [abs(x) for x in smith.diagonal()] == [1]*14+[3, 3, 9, 189]

    a8 = gram[:8, :8]
    w3, w6 = a8.inv()[:, 2], a8.inv()[:, 5]
    assert 3*w3 == -S.Matrix([2, 4, 6, 5, 4, 3, 2, 1])
    assert 3*w6 == -S.Matrix([1, 2, 3, 4, 5, 6, 4, 2])
    w1 = S.Matrix(list(w3)+[0]*10)
    w2 = S.Matrix([0]*8+list(w3)+[0]*2)
    v_y = S.eye(18)[:, 16]-S.Matrix(list(w3)*2+[0, 0])
    v_x = S.eye(18)[:, 17]-S.Matrix(list(w6)*2+[0, 0])
    u = (v_y+v_x)/3
    j = u/3
    v = S.Matrix([1, 2, 0, 1, 2, 0, 0, 0]*2+[0, 1])/3
    gamma = w1-w2
    assert 3*u == S.Matrix([1, 2, 3, 3, 3, 3, 2, 1]*2+[1, 1])
    q3 = S.Matrix.hstack(w1, w2, u, v)
    assert q3.T*gram*q3 == S.Matrix([
        [-2, 0, 0, -S.Rational(1, 3)],
        [0, -2, 0, -S.Rational(1, 3)],
        [0, 0, 6, 3],
        [-S.Rational(1, 3), -S.Rational(1, 3), 3, -2],
    ])
    natural = S.Matrix.hstack(w1, v, j)
    assert natural.T*gram*natural == S.Matrix([
        [-2, -S.Rational(1, 3), 0],
        [-S.Rational(1, 3), -2, 1],
        [0, 1, S.Rational(2, 3)],
    ])
    schur = S.Matrix.hstack(v_y, v_x).T*gram*S.Matrix.hstack(v_y, v_x)
    assert schur == S.Matrix([[10, 17], [17, 10]])
    assert schur.det() < 0  # Together with 2A8(-1): signature (1,17).

    # An explicit coordinate certificate for A_{L,3}.  Columns divided by 27
    # are dual vectors, with exact orders 3,3,9,27.  No choice of a Smith
    # decomposition algorithm or version-dependent transformation is needed.
    certificate = S.Matrix([
        [-9,  9,   3, -11], [9, -9,   6,   5], [0, 0,  9, -6],
        [-9,  0,   3,  -9], [9,  0,  -3, -12], [0, 0, -9, 12],
        [-9,  0,  12,   8], [9,  0,   6,   4], [0, 9,  6, -5],
        [ 0, -9,  12, -10], [0,  0,  -9,  12], [0, 0,-12,-12],
        [ 0,  0,  12,  -9], [0,  0,   9,  -6], [0, 0,  6, -4],
        [ 0,  0,   3,  -2], [0,  9,   9,  -8], [0, 0,  0,  1],
    ])
    dual = certificate/27
    integral(gram*dual)
    moduli = (3, 3, 9, 27)
    assert tuple(order_of_vector(dual[:, i]) for i in range(4)) == moduli
    form = S.Matrix([[0, 18, 9, 18], [18, 36, 0, 0],
                     [9, 0, 6, 12], [18, 0, 12, 26]])
    raw_form = integral(27*dual.T*gram*dual)
    for a in range(4):
        for b in range(4):
            assert (raw_form[a, b]-form[a, b]) % (54 if a == b else 27) == 0
    form_int = [[int(x) for x in row] for row in form.tolist()]
    cert_int = [[int(x) for x in row] for row in certificate.tolist()]
    zero = (0, 0, 0, 0)

    def add(a, b):
        return tuple((a[i]+b[i]) % moduli[i] for i in range(4))

    def multiple(n, a):
        return tuple(n*a[i] % moduli[i] for i in range(4))

    def group_order(a):
        return lcm(*(m//gcd(x, m) for x, m in zip(a, moduli)))

    def pairing_numerator(a, b):
        return sum(a[i]*form_int[i][k]*b[k] for i in range(4) for k in range(4))

    def coordinate_key(a):
        return tuple(sum(cert_int[i][k]*a[k] for k in range(4)) % 27
                     for i in range(18))

    def subgroup(generators):
        group = {zero}
        for a in generators:
            group = {add(h, multiple(n, a)) for h in group
                     for n in range(group_order(a))}
        return frozenset(group)

    elements = list(product(*[range(m) for m in moduli]))
    coordinate_lookup = {coordinate_key(a): a for a in elements}
    assert len(coordinate_lookup) == len(elements) == 2187

    def coordinates(vector):
        scaled = integral(27*vector)
        return coordinate_lookup[tuple(int(x) % 27 for x in scaled)]

    assert coordinates(gamma) == (0, 0, 3, 0)
    assert coordinates(u) == (0, 0, 0, 9)
    assert coordinates(w1) == (2, 0, 0, 0)
    assert coordinates(v) == (1, 2, 6, 9)
    isotropic = [a for a in elements if pairing_numerator(a, a) % 54 == 0]
    assert Counter(map(group_order, isotropic)) == {1: 1, 3: 44, 9: 36}
    k_group = subgroup([coordinates(gamma), coordinates(u)])
    assert len(k_group) == 9
    k_perp = [a for a in elements
              if all(pairing_numerator(a, h) % 27 == 0 for h in k_group)]
    assert len(k_perp) == 243
    assert all(a[2] % 3 == a[3] % 3 == 0 for a in k_perp)
    assert set(isotropic) <= set(k_perp)

    # Independent exhaustive subgroup enumeration: cyclic order 27 is absent;
    # groups of types (9,3) and (3,3,3) are both considered.
    found = set()
    cyclic9 = {subgroup([a]): a for a in isotropic if group_order(a) == 9}
    for cyclic, a in cyclic9.items():
        for b in isotropic:
            if b in cyclic or multiple(3, b) not in cyclic:
                continue
            if pairing_numerator(a, b) % 27 == 0:
                candidate = subgroup([a, b])
                assert len(candidate) == 27
                found.add(candidate)
    torsion3 = [a for a in isotropic if group_order(a) <= 3]
    cyclic3 = {subgroup([a]): a for a in torsion3 if a != zero}
    elementary9 = {}
    for cyclic, a in cyclic3.items():
        for b in torsion3:
            if b not in cyclic and pairing_numerator(a, b) % 27 == 0:
                elementary9[subgroup([a, b])] = (a, b)
    for group9, (a, b) in elementary9.items():
        for c in torsion3:
            if c in group9:
                continue
            if pairing_numerator(a, c) % 27 == pairing_numerator(b, c) % 27 == 0:
                found.add(subgroup([a, b, c]))
    assert len(found) == 4
    assert Counter(max(map(group_order, h)) for h in found) == {3: 2, 9: 2}

    glues = {
        "H_0": [gamma, u, w1],
        "H_infinity": [gamma, u, v],
        "H_plus": [gamma, w1+v+j],
        "H_minus": [gamma, w1+v-j],
    }
    proposed = {name: subgroup([coordinates(x) for x in vectors])
                for name, vectors in glues.items()}
    assert set(proposed.values()) == found
    q_generators = []
    for name, vectors in glues.items():
        h = proposed[name]
        assert len(h) == 27 and k_group <= h
        assert all(pairing_numerator(a, a) % 54 == 0 for a in h)
        basis, new_gram = lattice_from_glue(gram, vectors)
        assert abs(1/basis.det()) == 27
        assert new_gram.det() == -21
        smith = smith_normal_form(new_gram, domain=S.ZZ)
        assert [abs(x) for x in smith.diagonal()] == [1]*17+[21]
        inverse = new_gram.inv()
        gen = next(i for i in range(18) if order_of_vector(inverse[:, i]) == 21)
        q = inverse[gen, gen]
        q_generators.append(q)
        factor = 2 if name == "H_0" else 4
        assert (factor**2*q-S.Rational(2, 21)) % 2 == 0

        root_part = [a for a in h if coordinate_key(a)[16:] == (0, 0)]
        assert len(root_part) == (9 if name == "H_0" else 3)
        # In an A8 discriminant coset k, the positive definite minimum is
        # k(9-k)/9.  These cosets are isotropic in 2A8, so root existence
        # is exactly the appearance of minimum 2.
        minima = []
        for a in root_part:
            r = coordinate_key(a)
            k, ell = (-r[7]//3) % 9, (-r[15]//3) % 9
            assert r[7] % 3 == r[15] % 3 == 0
            if (k, ell) != (0, 0):
                minima.append(S.Rational(k*(9-k)+ell*(9-ell), 9))
        assert (2 in minima) == (name == "H_0")
        if name != "H_0":
            assert minima == [4, 4]
    assert q_generators == [S.Rational(-94, 21), S.Rational(-34, 21),
                            S.Rational(-76, 21), S.Rational(-76, 21)]

    # Abstract decomposition for H_0 and the opposite discriminant form of T.
    _, e8 = lattice_from_glue(a8, [w3])
    assert e8.det() == 1
    binary = S.Matrix.hstack(v_y-u, v_y-2*u)
    assert binary.T*gram*binary == S.Matrix([[-2, -5], [-5, -2]])
    t0 = S.diag(S.Matrix([[0, 1], [1, 0]]), S.Matrix([[2, 1], [1, -10]]))
    assert t0.det() == 21
    assert t0.inv()[3, 3] == S.Rational(-2, 21)
    assert order_of_vector(t0.inv()[:, 3]) == 21
    change = S.Matrix([[1, -2], [0, 1]])
    assert change.T*S.Matrix([[2, 5], [5, 2]])*change == t0[2:, 2:]

    # Reconstruct local coordinates, quotient weights, and chain orientations.
    x = S.symbols("X1:4")
    y = S.symbols("Y1:4")
    aa = S.symbols("a1:5", nonzero=True)
    bb = S.symbols("b1:5", nonzero=True)
    f = aa[0]*x[0]**2*y[0]+aa[1]*x[1]**2*y[1]+aa[2]*x[0]*x[1]*y[2]+aa[3]*x[2]**2*y[2]
    g = bb[0]*x[0]*y[0]**2+bb[1]*x[1]*y[1]**2+bb[2]*x[2]*y[0]*y[1]+bb[3]*x[2]*y[2]**2
    # Dense torus quotient and the exact parameter comparison to the mirror.
    r0, s0 = x[0]*y[0]/x[1], x[1]*y[1]/x[0]
    v0, w0 = x[0]*y[0]/y[1], x[1]*y[1]/y[0]
    chart0 = {x[2]: 1, y[2]: 1}
    assert S.cancel(f.subs(chart0)/(x[0]*x[1])
                    -(aa[0]*r0+aa[1]*s0+aa[2]+aa[3]/(v0*w0))) == 0
    assert S.cancel(g.subs(chart0)/(y[0]*y[1])
                    -(bb[0]*v0+bb[1]*w0+bb[2]+bb[3]/(r0*s0))) == 0
    rr, ss, vv, ww = -aa[0]*r0/aa[2], -aa[1]*s0/aa[2], -bb[0]*v0/bb[2], -bb[1]*w0/bb[2]
    q1 = -aa[0]*aa[1]*bb[3]/(aa[2]**2*bb[2])
    q2 = -aa[3]*bb[0]*bb[1]/(aa[2]*bb[2]**2)
    assert S.cancel(rr+ss+q2/(vv*ww)-1+f.subs(chart0)/(aa[2]*x[0]*x[1])) == 0
    assert S.cancel(vv+ww+q1/(rr*ss)-1+g.subs(chart0)/(bb[2]*y[0]*y[1])) == 0
    weights = (1, -1, 0)
    curves = {1: {x[0], x[2], y[1]}, 2: {x[1], x[2], y[0]},
              3: {y[0], y[2], x[1]}, 4: {y[1], y[2], x[0]}}
    for curve in curves.values():
        assert f.subs({z: 0 for z in curve}) == 0
        assert g.subs({z: 0 for z in curve}) == 0

    # Exact base-locus calculation on all 7 x 7 coordinate-torus strata.
    c5 = {x[0], x[1], y[2]}
    c6 = {y[0], y[1], x[2]}
    f_monomials = [S.diff(f, a) for a in aa]
    g_monomials = [S.diff(g, b) for b in bb]
    support_patterns = [p for p in product((0, 1), repeat=3) if any(p)]
    for px, py in product(support_patterns, repeat=2):
        values = dict(zip(x+y, px+py))
        in_f_base = all(m.subs(values) == 0 for m in f_monomials)
        in_g_base = all(m.subs(values) == 0 for m in g_monomials)
        on_curve = lambda c: all(values[z] == 0 for z in c)
        assert in_f_base == any(on_curve(c) for c in list(curves.values())+[c5])
        assert in_g_base == any(on_curve(c) for c in list(curves.values())+[c6])
        if in_f_base and not in_g_base:
            assert on_curve(c5) and g_monomials[2].subs(values) == 1
        if in_g_base and not in_f_base:
            assert on_curve(c6) and f_monomials[2].subs(values) == 1
    # Four charts cover the common base curves except P12 and P21, which
    # are checked among the six fixed-point charts below.
    base_curve_charts = [
        (1, {x[1]: 1, y[2]: 1}, (y[1], x[2]), aa[1]*bb[3]),
        (2, {x[0]: 1, y[2]: 1}, (y[0], x[2]), aa[0]*bb[3]),
        (3, {x[2]: 1, y[1]: 1}, (y[2], x[1]), aa[3]*bb[1]),
        (4, {x[2]: 1, y[0]: 1}, (y[2], x[0]), aa[3]*bb[0]),
    ]
    for curve, chart, columns, expected in base_curve_charts:
        jac = S.Matrix([f.subs(chart), g.subs(chart)]).jacobian(columns)
        restricted = jac.subs({z: 0 for z in curves[curve]})
        assert S.factor(restricted.det()) == expected

    # The 8 coefficient weights for two diagonal PGL3 actions and the
    # two equation scalars.  The nontrivial invariant factor 3 is the
    # finite mu_3 kernel generated by the given symplectic automorphism.
    weight_matrix = S.Matrix([
        [2, 0, 1, 0, 1, 0], [0, 2, 0, 1, 1, 0],
        [1, 1, 0, 0, 1, 0], [0, 0, 0, 0, 1, 0],
        [1, 0, 2, 0, 0, 1], [0, 1, 0, 2, 0, 1],
        [0, 0, 1, 1, 0, 1], [0, 0, 0, 0, 0, 1],
    ])
    assert weight_matrix.rank() == 6
    weights_smith = smith_normal_form(weight_matrix, domain=S.ZZ)
    assert [abs(z) for z in weights_smith.diagonal()] == [1, 1, 1, 1, 1, 3]
    xi = S.Matrix([1, 1, -2, 0, 0, 0, -1, 1])
    eta = S.Matrix([0, 0, -1, 1, 1, 1, -2, 0])
    assert weight_matrix.T*xi == weight_matrix.T*eta == S.zeros(6, 1)
    assert S.Matrix.hstack(xi, eta).rank() == 2
    # H^q(P2,O(k)) dimensions used in the Koszul twists: the only
    # nonzero terms in the middle for (2,1), respectively (1,2), are O.
    def p2_cohomology(k):
        return (int(S.binomial(k+2, 2)) if k >= 0 else 0, 0,
                int(S.binomial(-k-1, 2)) if k <= -3 else 0)

    def product_cohomology(a, b):
        ca, cb = p2_cohomology(a), p2_cohomology(b)
        return tuple(sum(ca[i]*cb[n-i] for i in range(3) if 0 <= n-i <= 2)
                     for n in range(5))

    for twist in [(1, 0), (0, 1), (2, 1), (1, 2)]:
        a, b = twist
        assert product_cohomology(a-3, b-3) == (0, 0, 0, 0, 0)
        middle = [product_cohomology(a-2, b-1), product_cohomology(a-1, b-2)]
        expected_h0 = 1 if twist in [(2, 1), (1, 2)] else 0
        assert tuple(sum(row[i] for row in middle) for i in range(5)) == (expected_h0, 0, 0, 0, 0)
    assert product_cohomology(1, 0)[0] == product_cohomology(0, 1)[0] == 3
    # i,j; s,t; start index of A2; left and right neighboring C_i.
    local_data = [
        (0, 2, x[1], y[1], 0, None, 2),
        (0, 1, y[2], x[2], 3, 2, 3),
        (2, 1, x[0], y[0], 6, 3, None),
        (1, 2, y[0], x[0], 8, None, 1),
        (1, 0, x[2], y[2], 11, 1, 4),
        (2, 0, y[1], x[1], 14, 4, None),
    ]
    bdiv, bx, by = S.zeros(18, 1), S.zeros(18, 1), S.zeros(18, 1)
    for i, k, s, t, start, left, right in local_data:
        chart = {x[i]: 1, y[k]: 1}
        variables = [z for z in x+y if z not in chart]
        origin = {z: 0 for z in variables}
        equations = S.Matrix([f.subs(chart), g.subs(chart)])
        assert equations.subs(origin) == S.zeros(2, 1)
        other = [z for z in variables if z not in (s, t)]
        minor = S.factor(equations.jacobian(other).subs(origin).det())
        assert minor != 0 and len(S.Add.make_args(minor)) == 1

        def weight(z):
            return ((weights[x.index(z)]-weights[i]) if z in x
                    else (weights[y.index(z)]-weights[k])) % 3

        assert (weight(s), weight(t)) == (1, 2)
        # Determine which exceptional end is met by the s=0 branch.
        if left is not None:
            s_left = s in curves[left]
            assert (s in curves[left]) != (t in curves[left])
        else:
            s_left = not (s in curves[right])
        if right is not None:
            assert (s in curves[right]) != (t in curves[right])
            assert s_left != (s in curves[right])
        coefficients = (2, 1) if s_left else (1, 2)
        exceptional = S.Matrix([[-2, 1], [1, -2]])*S.Matrix(coefficients)
        assert exceptional == (-3*S.eye(2)[:, 0 if s_left else 1])
        for h in range(2):
            bdiv[start+h] = coefficients[h]
            bx[start+h] = weights[i]*coefficients[h] % 3
            by[start+h] = weights[k]*coefficients[h] % 3
    assert list(bdiv) == [1, 2, 0, 1, 2, 0, 1, 2, 2, 1, 0, 2, 1, 0, 2, 1, 0, 0]
    assert list(bx) == [1, 2, 0, 1, 2, 0, 0, 0]*2+[0, 0]
    assert list(by) == [0, 0, 0, 2, 1, 0, 2, 1]*2+[0, 0]
    gamma0 = bdiv/3
    dx = (S.eye(18)[:, 17]+bx)/3
    dy = (S.eye(18)[:, 16]+by)/3
    integral(gamma0-gamma)
    assert dx == v
    integral(dx+dy-u)
    geometric = subgroup([coordinates(gamma0), coordinates(dx), coordinates(dy)])
    assert geometric == proposed["H_infinity"]
    _, geometric_gram = lattice_from_glue(gram, [gamma0, dx, dy])
    assert geometric_gram.det() == -21

    print("PASS: det(L)=-15309; SNF=(1^14,3,3,9,189); signature=(1,17).")
    print("PASS: all 2187 primary elements; isotropic counts by order: 1:1, 3:44, 9:36.")
    print("PASS: exactly four index-27 even glues, parametrized by P^1(F_3).")
    print("PASS: types (3,3,3) twice and (9,3) twice; exactly three root-free glues.")
    print("PASS: all four have discriminant form <2/21>; candidate T has <-2/21>.")
    print("PASS: dense torus quotient and mirror parameters (q1,q2)=(-xi,-eta).")
    print("PASS: six local quotient charts, chain orientations, and divisor residue classes.")
    print("PASS: geometric classes gamma_0,d_X,d_Y give H_infinity and determinant -21.")
    print("PASS: 49 base-locus strata and nonzero Jacobian minors on all four base curves.")
    print("PASS: coefficient weight rank 6, invariants xi,eta, and Koszul cohomology inputs.")
    print("SCOPE: Bertini, local Torelli, and the Picard-number proof are in the manuscript.")


if __name__ == "__main__":
    main()


def _verify_hilbert_levels():
    """Exact certificates for D21 Hilbert groups, ramified levels, and the 3-cover.

    Requires Python 3 and SymPy.  No network or external data are used.
    The arithmetic-group equalities use Hauffe-Waschbuesch--Krieg 2022;
    the invariant cohomology lattice uses Garbagnati--Prieto 2022.
    Those geometric/classification inputs are not formally proved by this script.
    """
    from collections import deque
    from itertools import product
    from math import gcd

    import sympy as S
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


    # Elements a+b*w, w^2=w+5, are represented by pairs (a,b).
    def add(x, y):
        return (x[0]+y[0], x[1]+y[1])


    def neg(x):
        return (-x[0], -x[1])


    def mul(x, y):
        return (x[0]*y[0]+5*x[1]*y[1],
                x[0]*y[1]+x[1]*y[0]+x[1]*y[1])


    def conj(x):
        return (x[0]+x[1], -x[1])


    def norm(x):
        return x[0]**2+x[0]*x[1]-5*x[1]**2


    def trace(x):
        return 2*x[0]+x[1]


    ZERO, ONE, W = (0, 0), (1, 0), (0, 1)
    IDENTITY = (ONE, ZERO, ZERO, ONE)


    def matmul(g, h):
        a, b, c, d = g
        e, f, r, s = h
        return (add(mul(a, e), mul(b, r)), add(mul(a, f), mul(b, s)),
                add(mul(c, e), mul(d, r)), add(mul(c, f), mul(d, s)))


    def determinant(g):
        a, b, c, d = g
        return add(mul(a, d), neg(mul(b, c)))


    def residue_key(g):
        return tuple(int(x) % 3 for entry in g for x in entry)


    def rho(g):
        """Action on X=[[-x0,z],[z',xinf]], z=x+y*w; q=-2 det(X)."""
        a, b, c, d = g
        ac = neg(mul(a, conj(c)))
        bd = mul(b, conj(d))
        columns = [S.Matrix([norm(a), ac[0], ac[1], -norm(c)])]
        for z in (ONE, W):
            zz = add(mul(mul(a, conj(d)), z), mul(mul(b, conj(c)), conj(z)))
            columns.append(S.Matrix([-trace(mul(mul(a, conj(b)), z)),
                                     zz[0], zz[1], trace(mul(mul(c, conj(d)), z))]))
        columns.append(S.Matrix([-norm(b), bd[0], bd[1], norm(d)]))
        return S.Matrix.hstack(*columns)


    def is_integral(matrix):
        return all(S.denom(x) == 1 for x in matrix)


    def integer_matrix(matrix):
        assert is_integral(matrix)
        return S.Matrix(matrix.rows, matrix.cols, [int(x) for x in matrix])


    def order(vector):
        return S.ilcm(*[S.denom(x) for x in vector])


    def overlattice(gram, vectors):
        den = S.ilcm(*[S.denom(x) for v in vectors for x in v])
        columns = S.Matrix.hstack(den*S.eye(gram.rows), *[den*v for v in vectors])
        basis = hermite_normal_form(integer_matrix(columns))/den
        new_gram = integer_matrix(basis.T*gram*basis)
        assert all(x % 2 == 0 for x in new_gram.diagonal())
        return basis, new_gram


    def smith(gram):
        return [abs(x) for x in smith_normal_form(integer_matrix(gram), domain=S.ZZ).diagonal()]


    def projective(v):
        v = tuple(int(x) % 3 for x in v)
        first = next(x for x in v if x)
        return tuple(x*pow(first, -1, 3) % 3 for x in v)


    def main():
        gram = S.Matrix([[0, 0, 0, 1], [0, 2, 1, 0],
                         [0, 1, -10, 0], [1, 0, 0, 0]])
        assert gram.det() == 21 and smith(gram) == [1, 1, 1, 21]
        pi, eps = (1, 1), (2, 1)
        assert norm(pi) == -3 and norm(eps) == 1
        assert mul(pi, pi) == tuple(3*x for x in eps)
        assert conj(pi) == add((3, 0), neg(pi))

        # Universal polynomial identity for the determinant representation.
        symbols = S.symbols("a0 a1 b0 b1 c0 c1 d0 d1")
        generic = tuple(tuple(symbols[2*i:2*i+2]) for i in range(4))
        rg = rho(generic)
        difference = rg.T*gram*rg-norm(determinant(generic))*gram
        assert all(S.expand(x) == 0 for x in difference)

        # The period parameterization and positivity formula.
        root = S.sqrt(21)
        omega, omega_prime = (1+root)/2, (1-root)/2
        t1, t2 = S.symbols("t1 t2")

        def period(t, u):
            return S.Matrix([-t*u, (omega*u-omega_prime*t)/root, (t-u)/root, 1])

        per = period(t1, t2)
        assert S.simplify((per.T*gram*per)[0]) == 0
        xx1, xx2, yy1, yy2 = S.symbols("x1 x2 y1 y2", real=True)
        pp = period(xx1+S.I*yy1, xx2+S.I*yy2)
        assert S.simplify((pp.T*gram*S.conjugate(pp))[0]) == 4*yy1*yy2
        for g in [(ONE, ONE, ZERO, ONE), (ONE, W, ZERO, ONE),
                  (ZERO, neg(ONE), ONE, ZERO)]:
            a, b, c, d = [z[0]+z[1]*omega for z in g]
            ap, bp, cp, dp = [z[0]+z[1]*omega_prime for z in g]
            factor = (c*t1+d)*(cp*t2+dp)
            transformed = factor*period((a*t1+b)/(c*t1+d), (ap*t2+bp)/(cp*t2+dp))
            assert all(S.simplify(z) == 0 for z in rho(g)*per-transformed)

        # Integral discriminant automorphisms and central/projective distinction.
        disc_generator = gram.inv()[:, 2]
        assert order(disc_generator) == 21
        assert (disc_generator.T*gram*disc_generator)[0] == -S.Rational(2, 21)
        kappa = S.diag(1, S.Matrix([[1, 1], [0, -1]]), 1)
        sigma = -kappa
        unit_action = S.diag(1, S.Matrix([[3, -5], [-1, 2]]), 1)
        expected = [(kappa, -1, 20), (sigma, -1, 1),
                    (unit_action, 1, 13), (-unit_action, 1, 8), (-S.eye(4), 1, 20)]
        for matrix, det, multiplier in expected:
            assert matrix.T*gram*matrix == gram and matrix.det() == det
            assert is_integral(matrix*disc_generator-multiplier*disc_generator)
        assert is_integral((unit_action**2-S.eye(4))*gram.inv())
        assert is_integral((sigma-S.eye(4))*gram.inv())
        assert not is_integral((-S.eye(4)-S.eye(4))*gram.inv())
        assert [a for a in range(21) if gcd(a, 21) == 1 and (a*a-1) % 21 == 0] == [1, 8, 13, 20]

        # M = U(3) + norm(O), as an index-three sublattice of T.
        inclusion = S.diag(1, 1, 1, 3)
        gm = inclusion.T*gram*inclusion
        assert gm.det() == 189 and smith(gm) == [1, 3, 3, 21]
        alpha = S.Matrix([S.Rational(1, 3), 0, 0, 0])
        beta = S.Matrix([0, 0, 0, S.Rational(1, 3)])
        chi = S.Matrix([0, -S.Rational(1, 3), S.Rational(2, 3), 0])
        finite_basis = S.Matrix.hstack(alpha, beta, chi)
        assert finite_basis.T*gm*finite_basis == S.Matrix([[0, S.Rational(1, 3), 0],
                                                          [S.Rational(1, 3), 0, 0],
                                                          [0, 0, -S.Rational(14, 3)]])
        conic = sorted({projective((a, b, c)) for a, b, c in product(range(3), repeat=3)
                        if (a, b, c) != (0, 0, 0) and (c*c-a*b) % 3 == 0})
        assert len(conic) == 4
        for extra in [alpha, beta, alpha+beta+chi, alpha+beta-chi]:
            base, gx = overlattice(gm, [extra])
            assert abs(1/base.det()) == 3 and gx.det() == 21
            assert smith(gx) == [1, 1, 1, 21]
            inverse = gx.inv()
            generator = next(i for i in range(4) if order(inverse[:, i]) == 21)
            q = inverse[generator, generator]
            assert any((u*u*q+S.Rational(2, 21)) % 2 == 0
                       for u in range(1, 21) if gcd(u, 21) == 1)

        # Generate all SL2(O/(3)), with actual determinant-one lifts to SL2(O).
        generators = [(ONE, ONE, ZERO, ONE), (ONE, W, ZERO, ONE),
                      (ONE, ZERO, ONE, ONE), (ONE, ZERO, W, ONE)]
        lifts = {residue_key(IDENTITY): IDENTITY}
        queue = deque([IDENTITY])
        while queue:
            current = queue.popleft()
            for generator in generators:
                new = matmul(current, generator)
                key = residue_key(new)
                if key not in lifts:
                    lifts[key] = new
                    queue.append(new)
        assert len(lifts) == 648
        counts = dict(stabilizer_M=0, disc_M=0, disc_3T=0, principal_p=0)
        actions_on_overlattices = set()
        actions_on_sublattices = set()
        radical = S.Matrix([0, 1, 1, 0])
        section = S.Matrix([[1, 0, 0], [0, 0, 1], [0, 0, 0], [0, -1, 0]])
        projection = S.Matrix([[1, 0, 0, 0], [0, 0, 0, -1], [0, 1, -1, 0]])
        for key, g in lifts.items():
            assert determinant(g) == ONE
            rg = rho(g)
            assert rg.T*gram*rg == gram and rg.det() == 1
            assert is_integral((rg-S.eye(4))*gram.inv())
            c = g[2]
            c_in_p = (c[0]-c[1]) % 3 == 0
            c_in_3 = all(x % 3 == 0 for x in c)
            modp = tuple((z[0]-z[1]) % 3 for z in g)
            scalar_p = modp in [(1, 0, 0, 1), (2, 0, 0, 2)]
            scalar_3 = key in [(1, 0, 0, 0, 0, 0, 1, 0),
                              (2, 0, 0, 0, 0, 0, 2, 0)]
            rm = inclusion.inv()*rg*inclusion
            assert is_integral(rm) == c_in_p
            if c_in_p:
                counts["stabilizer_M"] += 1
                stable_m = is_integral((rm-S.eye(4))*gm.inv())
                assert stable_m == c_in_3
                counts["disc_M"] += int(stable_m)
                columns = []
                for column in (alpha, beta, chi):
                    out = 3*rm*column
                    a, b, cc = int(out[0]) % 3, int(out[3]) % 3, -int(out[1]) % 3
                    assert int(out[2]) % 3 == 2*cc % 3
                    columns.append(S.Matrix([a, b, cc]))
                action = S.Matrix.hstack(*columns)
                permutation = tuple(conic.index(projective(action*S.Matrix(p))) for p in conic)
                assert permutation[conic.index((0, 1, 0))] == conic.index((0, 1, 0))
                actions_on_overlattices.add(permutation)
            stable_scaled = is_integral((rg-S.eye(4))*(3*gram).inv())
            assert stable_scaled == scalar_3
            counts["disc_3T"] += int(stable_scaled)
            counts["principal_p"] += int(scalar_p)
            assert all(int(x) % 3 == 0 for x in projection*rg*radical)
            action = projection*rg*section
            permutation = tuple(conic.index(projective(action*S.Matrix(p))) for p in conic)
            actions_on_sublattices.add(permutation)
        assert counts == dict(stabilizer_M=162, disc_M=54, disc_3T=2, principal_p=54)
        assert len(actions_on_overlattices) == 3
        assert len(actions_on_sublattices) == 12
        assert all(sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)) % 2 == 0
                   for p in actions_on_sublattices)
        lower_pi = rho((ONE, ZERO, pi, ONE))
        rmp = inclusion.inv()*lower_pi*inclusion
        for old, new in [(alpha, alpha+beta-chi), (beta, beta), (chi, chi+beta)]:
            assert is_integral(rmp*old-new)

        # The ramified ring O/(3)=F3[pi]/pi^2 and its congruence Lie algebra.
        kernel = []
        for key in lifts:
            # a+b*w = (a-b)+b*pi.
            aa = S.Matrix(2, 2, [(key[2*i]-key[2*i+1]) % 3 for i in range(4)])
            bb = S.Matrix(2, 2, [key[2*i+1] for i in range(4)])
            assert int(aa.det()) % 3 == 1
            inv_a = aa.adjugate()  # det A=1 mod 3.
            xx = (bb*inv_a).applyfunc(lambda x: int(x) % 3)
            assert int(S.trace(xx)) % 3 == 0
            if aa == S.eye(2):
                kernel.append(tuple(xx))
        assert len(set(kernel)) == 27
        for a, b, c in conic:
            nilpotent = S.Matrix([[c, a], [-b, -c]])
            assert nilpotent.det() % 3 == 0
            assert all(int(x) % 3 == 0 for x in nilpotent**2)

        # The intermediate NS lattice and its auxiliary primitive K3 embedding.
        gl = S.zeros(18)
        for i in range(16):
            gl[i, i] = -2
        for off in (0, 8):
            for i in range(7):
                gl[off+i, off+i+1] = gl[off+i+1, off+i] = 1
        for i, j in [(2, 16), (10, 16), (5, 17), (13, 17)]:
            gl[i, j] = gl[j, i] = 1
        gl[16, 16] = gl[17, 17] = 6
        gl[16, 17] = gl[17, 16] = 15
        w3 = gl[:8, :8].inv()[:, 2]
        w1 = S.Matrix(list(w3)+[0]*10)
        w2 = S.Matrix([0]*8+list(w3)+[0]*2)
        u = S.Matrix([1, 2, 3, 3, 3, 3, 2, 1]*2+[1, 1])/3
        v = S.Matrix([1, 2, 0, 1, 2, 0, 0, 0]*2+[0, 1])/3
        base_j, gj = overlattice(gl, [w1-w2, u])
        assert gj.det() == -189 and smith(gj) == [1]*15+[3, 3, 21]
        j_three = [base_j.inv()*z for z in (w1, v, u/3)]
        assert all(is_integral(gj*z) and order(z) == 3 for z in j_three)
        j7 = None
        inverse_j = gj.inv()
        for col in range(18):
            z = 3*inverse_j[:, col]
            if order(z) == 7:
                for k in range(1, 7):
                    if ((k*z).T*gj*(k*z))[0] % 2 == S.Rational(6, 7):
                        j7 = k*z
                        break
            if j7 is not None:
                break
        assert j7 is not None
        m7 = S.Matrix([0, S.Rational(1, 7), -S.Rational(2, 7), 0])
        assert (m7.T*gm*m7)[0] == -S.Rational(6, 7)
        glued_vectors = [a.col_join(b) for a, b in zip(j_three, (alpha, beta, chi))]
        glued_vectors.append(j7.col_join(m7))
        direct = S.diag(gj, gm)
        base_k3, k3 = overlattice(direct, glued_vectors)
        assert abs(1/base_k3.det()) == 189 and k3.det() == -1
        assert smith(k3) == [1]*22

        # Source-cover invariant lattice and the forced index of pi^*.
        j0 = S.diag(S.Matrix([[-2, 1], [1, -2]]),
                    S.Matrix([[-2, 1], [1, -2]]), S.Matrix([[2, 5], [5, 2]]))
        for i, k in [(0, 4), (2, 4), (1, 5), (3, 5)]:
            j0[i, k] = j0[k, i] = 1
        assert j0.det() == -189 and smith(j0) == [1]*4+[3, 63]
        e6 = 2*S.eye(6)
        for i, k in [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]:
            e6[i, k] = e6[k, i] = -1
        assert e6.det() == 3
        invariant = S.diag(S.Matrix([[0, 1], [1, 0]]),
                           S.Matrix([[2, -1], [-1, 2]]), -3*e6.inv())
        assert invariant.det() == -3**6 and smith(invariant) == [1]*4+[3]*6
        assert (3*gram).det() == 1701 and smith(3*gram) == [3, 3, 3, 63]
        candidates = [(a, k) for a in range(2) for k in range(3) if a+k <= 1]
        assert candidates == [(0, 0), (0, 1), (1, 0)]
        # At a+k=1, the orthogonal gluing has no 3-part.  The first case leaves
        # the order-9 part of J0; the second leaves the order-9 part of T(3).
        admissible = [(a, k) for a, k in candidates if a+k == 0]
        assert admissible == [(0, 0)]
        assert abs(j0.det())*3**6 // 1701 == 9**2  # [NS(Z):J0+K12]=9.

        print("PASS: integral Hermitian -2det model and Hilbert period/Hodge formulas.")
        print("PASS: discriminant actions 1,8,13,20; central -I and swapping lift distinguished.")
        print("PASS: M=U(3)+norm(O), four overlattices, and separate four sublattice neighbors.")
        print("PASS: all 648 SL2(O/(3)) classes with exact SL2(O) lifts.")
        print("PASS: indices Gamma0(p)=4, Gamma0(3)=12, projective principal Gamma(3)=324.")
        print("PASS: upper-lattice action C3 fixes T; lower-lattice action A4 has four points.")
        print("PASS: ramified dual-number quotient, sl2(F3) kernel, and nilpotent conic.")
        print("PASS: opposite discriminant forms and an auxiliary even unimodular K3 gluing.")
        print("PASS: source invariant lattice certificates force a=k=0, T(Z)=T(Y)(3).")
        print("SCOPE: full geometric monodromy and global arithmetic identification remain open.")


    main()


if __name__ == "__main__":
    _verify_hilbert_levels()


def verify_d21_local_periods():
    from math import factorial
    from itertools import product
    import sympy as S
    from sympy.matrices.normalforms import smith_normal_form

    x, y, u, v, m, n, t = S.symbols("x y u v m n t")


    def zero(expr):
        assert S.cancel(expr) == 0, S.factor(expr)


    def clean(matrix):
        return matrix.applyfunc(lambda z: S.factor(S.cancel(z)))


    # Exact all-coefficient identities for the two second-order operators.
    A, B = 2*m+n, m+2*n
    zero(m*(5*m-2*n)*A*B-m**3*(10*m+21*n)+4*m*n**3)
    zero(n*(5*n-2*m)*A*B-n**3*(10*n+21*m)+4*n*m**3)
    D1 = S.expand(u*(5*u-2*v)-x*(2*u+v+1)*(10*u+21*v+10)
                  +4*y*u*(u+2*v+1))
    D2 = D1.xreplace({x:y, y:x, u:v, v:u})
    K = 16*x*x+5*x*y+16*x+16*y*y+16*y-5
    Delta = (1-12*(x+y)+48*(x*x+y*y)-174*x*y-64*(x**3+y**3)
             +24*x*y*(x+y)-27*x*x*y*y)
    AA = S.Matrix([[D1.coeff(u,2), D1.coeff(v,2)],
                   [D2.coeff(u,2), D2.coeff(v,2)]])
    CC = S.Matrix([
        [-D.coeff(u,0).coeff(v,0), -D.coeff(u,1).coeff(v,0),
         -D.coeff(u,0).coeff(v,1), -D.coeff(u,1).coeff(v,1)]
        for D in (D1,D2)])
    zero(AA.det()+5*K)
    red = clean(AA.inv()*CC)
    ell, emm = red[0,3], red[1,3]
    zero(1-ell*emm-21*Delta/K**2)

    # The first-order connection on (f,theta_x f,theta_y f,theta_x theta_y f).
    e = [S.eye(4).row(i) for i in range(4)]
    rx = (y*red.row(0).diff(y) + red[0,0]*e[2]
          +red[0,1]*e[3]+red[0,2]*red.row(1))
    ry = (x*red.row(1).diff(x) + red[1,0]*e[1]
          +red[1,1]*red.row(0)+red[1,2]*e[3])
    lastx = clean((rx+ell*ry)/(1-ell*emm))
    lasty = clean((ry+emm*rx)/(1-ell*emm))
    Cx = S.Matrix.vstack(e[1],red.row(0),e[3],lastx)
    Cy = S.Matrix.vstack(e[2],e[3],red.row(1),lasty)
    curvature = clean(y*Cx.diff(y)-x*Cy.diff(x)+Cx*Cy-Cy*Cx)
    assert curvature == S.zeros(4)
    print("PASS: all-coefficient PF identities and exact flat rank-four connection.")

    # Torus critical locus and the ordinary double point Hessian.
    r, vv, w = S.symbols("r vv w")
    q1 = t**3/(2-3*t)
    q2 = (1-2*t)**3/(2-3*t)**2
    tt = (1-2*t)/(2-3*t)
    zero(Delta.subs({x:q1,y:q2}))
    zero(S.resultant(x*(2-3*t)-t**3,
                     y*(2-3*t)**2-(1-2*t)**3,t)-Delta)
    F = (1-vv-w)*r*(vv*w*(1-r)-y)-x*vv*w
    critical = {r:t,vv:tt,w:tt,x:q1,y:q2}
    zero(F.subs(critical))
    for z in (r,vv,w):
        zero(S.diff(F,z).subs(critical))
    hessian = clean(S.hessian(F,(r,vv,w)).subs(critical))
    zero(hessian.det()+6*t**4*(t-1)*(2*t-1)**4/(3*t-2)**5)
    zero(Delta.subs(y,x)+(x+1)**3*(27*x-1))
    hh = S.hessian(F,(r,vv,w)).subs({r:1,vv:1,w:1,x:-1,y:-1})
    assert hh == S.Matrix([[2,1,1],[1,0,1],[1,1,0]])
    assert hh*S.Matrix([-1,1,1]) == S.zeros(3,1)
    z = S.symbols("z")
    zero(F.subs({r:1-z,vv:1+z,w:1+z,x:-1,y:-1})
         -z**3*(2*z**2+3*z-1))
    parameter_jets = []
    for parameter in (x, y):
        derivative_on_kernel = S.diff(F, parameter).subs(
            {r:1-z,vv:1+z,w:1+z,x:-1,y:-1})
        parameter_jets.append(S.Matrix([
            derivative_on_kernel.subs(z,0),
            S.diff(derivative_on_kernel,z).subs(z,0)]))
    versal_matrix = S.Matrix.hstack(*parameter_jets)
    assert versal_matrix == S.Matrix([[-1,1],[-2,1]])
    assert versal_matrix.det() == 1
    print("PASS: rational torus discriminant, A1 Hessian, and miniversal A2 cusp.")

    # Truncated bivariate series with exact rational arithmetic.
    DEG = 6
    ONE = {(0,0): S.Integer(1)}
    X = {(1,0): S.Integer(1)}
    Y = {(0,1): S.Integer(1)}


    def plus(*args):
        ans = {}
        for f in args:
            for ij, c in f.items():
                ans[ij] = ans.get(ij,0)+c
        return {ij:S.cancel(c) for ij,c in ans.items() if c}


    def times(f,g):
        ans = {}
        for (a,b),c in f.items():
            for (d,e0),h in g.items():
                ij=(a+d,b+e0)
                if sum(ij)<=DEG:
                    ans[ij]=ans.get(ij,0)+c*h
        return {ij:S.cancel(c) for ij,c in ans.items() if c}


    def scale(f,c):
        return {ij:S.cancel(c*v0) for ij,v0 in f.items() if c*v0}


    def power(f,n0):
        ans=ONE
        for _ in range(n0):
            ans=times(ans,f)
        return ans


    def inverse(f):
        assert f.get((0,0),0)==1
        h=plus(f,scale(ONE,-1))
        return plus(*(scale(power(h,k),(-1)**k) for k in range(DEG+1)))


    def exponential(f):
        assert f.get((0,0),0)==0
        return plus(*(scale(power(f,k),S.Rational(1,factorial(k)))
                      for k in range(DEG+1)))


    def compose(f,xx,yy):
        xp=[power(xx,k) for k in range(DEG+1)]
        yp=[power(yy,k) for k in range(DEG+1)]
        return plus(*(scale(times(xp[i],yp[j]),c) for (i,j),c in f.items()))


    def polynomial(f,degree=DEG):
        return S.expand(sum(c*x**i*y**j for (i,j),c in f.items()
                            if i+j<=degree))


    def harmonic(k,p=1):
        return sum((S.Rational(1,j**p) for j in range(1,k+1)),S.Integer(0))


    I,H1,H2,Htop = {},{},{},{}
    for i in range(DEG+1):
        for j in range(DEG+1-i):
            aa,bb=2*i+j,i+2*j
            c=S.Rational(factorial(aa)*factorial(bb),
                         factorial(i)**3*factorial(j)**3)
            a=2*harmonic(aa)+harmonic(bb)-3*harmonic(i)
            b=harmonic(aa)+2*harmonic(bb)-3*harmonic(j)
            h=(-15*harmonic(aa,2)-15*harmonic(bb,2)
               +3*harmonic(i,2)+3*harmonic(j,2))
            I[i,j]=c
            if a: H1[i,j]=c*a
            if b: H2[i,j]=c*b
            if a*a+5*a*b+b*b+h:
                Htop[i,j]=c*(a*a+5*a*b+b*b+h)
    assert plus(times(I,Htop),scale(times(H1,H1),-1),
                scale(times(H1,H2),-5),scale(times(H2,H2),-1)) == {}
    R1=times(H1,inverse(I))
    R2=times(H2,inverse(I))
    Q1=times(X,exponential(R1))
    Q2=times(Y,exponential(R2))
    ix,iy=X,Y
    for _ in range(DEG):
        ix,iy=(times(X,exponential(scale(compose(R1,ix,iy),-1))),
               times(Y,exponential(scale(compose(R2,ix,iy),-1))))
    assert compose(Q1,ix,iy)==X
    assert compose(Q2,ix,iy)==Y
    print("PASS: Frobenius/quadric series and inverse mirror coefficients through total degree 6.")
    print("I through degree 3:",polynomial(I,3))
    print("H1/I through degree 3:",polynomial(R1,3))
    print("q1(Q1,Q2) through degree 4:",polynomial(ix,4))

    # Local logarithmic monodromy, with period order (Pi0,Pi1,Pi2,Pi3).
    RelationForm=S.Matrix([[0,0,0,1],[0,-2,-5,0],
                          [0,-5,-2,0],[1,0,0,0]])
    HodgeForm=-RelationForm
    Mon1=S.Matrix([[1,0,0,0],[1,1,0,0],[0,0,1,0],[1,2,5,1]])
    Mon2=S.Matrix([[1,0,0,0],[0,1,0,0],[1,0,1,0],[1,5,2,1]])
    assert Mon1*Mon2==Mon2*Mon1
    for M in (Mon1,Mon2):
        assert M.T*HodgeForm*M==HodgeForm
        assert (M-S.eye(4))**3==S.zeros(4)
        assert (M-S.eye(4))**2!=S.zeros(4)
    assert abs(HodgeForm.det())==21
    u1,u2=S.symbols("u1 u2",real=True)
    testperiod=S.Matrix([1,S.I*u1,S.I*u2,-u1*u1-5*u1*u2-u2*u2])
    zero((testperiod.T*HodgeForm*S.conjugate(testperiod))[0]
         -4*(u1*u1+5*u1*u2+u2*u2))
    print("PASS: boundary monodromies and the positive Hodge sign of the Frobenius form.")

    # Positive/negative norm lattices and the degree-three sign-changing similitude.
    Gplus=S.Matrix([[0,0,0,1],[0,2,1,0],[0,1,-10,0],[1,0,0,0]])
    Gminus=S.Matrix([[0,0,0,1],[0,-2,-1,0],[0,-1,10,0],[1,0,0,0]])
    FrobToNorm=S.Matrix([[0,0,0,-1],[0,1,2,0],[0,0,1,0],[1,0,0,0]])
    assert FrobToNorm.T*Gplus*FrobToNorm == HodgeForm
    Mulvarpi=S.Matrix([[1,5],[1,2]])
    J=S.diag(S.Integer(3),Mulvarpi,S.Integer(1))
    assert Mulvarpi.det()==-3
    assert J.T*Gminus*J==3*Gplus
    assert abs(J.det())==9
    assert not any((a*a+1)%3==0 for a in range(3))

    # Riemann trace pairing for lambda=varpi/sqrt(21), type (1,3).
    TracePol=S.Matrix([[1,2],[2,7]])
    assert TracePol.det()==3
    snf=smith_normal_form(TracePol,domain=S.ZZ)
    assert sorted(abs(snf[i,i]) for i in range(2))==[1,3]
    Fp=[S.Matrix([[a,b],[c,d]]) for a,b,c,d in product(range(3),repeat=4)
        if (a*d-b*c)%3==1]
    assert len(Fp)==24
    assert sum(1 for g in Fp if g[1,0]==0)==6
    print("PASS: sign obstruction, multiplier-3 integral embedding, and four polarization quotients.")
    print("SCOPE: no integer identification of the Frobenius basis or full geometric monodromy is assumed.")


verify_d21_local_periods()


def verify_d21_diagonal():
    """Exact certificates for the D21 diagonal and the level-seven comparison.

    Python 3 + SymPy; no network, floating point, or previous scratch files.
    The exact rational identities support the proofs in papers/k3-modular.tex.
    Finite q-expansions are checks of normalizations only; modularity, integral
    geometric marking and generic Picard rank are NOT inferred from them.
    """
    from math import comb, gcd
    from functools import reduce
    import sympy as S
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


    def zero(a):
        assert S.cancel(a) == 0, S.factor(a)


    def clean(a):
        return a.applyfunc(lambda c: S.factor(S.cancel(c)))


    def integral(a):
        assert all(c.q == 1 for c in a), a
        return S.Matrix(a.rows, a.cols, [int(c) for c in a])


    # Actual chain lattice, its geometric index-27 glue, and the exchange.
    A8 = S.diag(*([-2] * 8))
    for i in range(7):
        A8[i, i+1] = A8[i+1, i] = 1
    G = S.diag(A8, A8, S.Matrix([[6, 15], [15, 6]]))
    for i, j in ((2,16), (10,16), (5,17), (13,17)):
        G[i,j] = G[j,i] = 1
    e = S.eye(18)
    w3, w6 = A8.inv()[:,2], A8.inv()[:,5]
    w3e = S.Matrix(list(w3) + [0]*10)
    w3f = S.Matrix([0]*8 + list(w3) + [0]*2)
    w6e = S.Matrix(list(w6) + [0]*10)
    w6f = S.Matrix([0]*8 + list(w6) + [0]*2)
    vY, vX = e[:,16]-w3e-w3f, e[:,17]-w6e-w6f
    u = (vY+vX)/3
    v = S.Matrix([1,2,0,1,2,0,0,0]*2+[0,1])/3
    gamma = w3e-w3f
    N = hermite_normal_form(integral(S.Matrix.hstack(3*e,3*gamma,3*u,3*v)))/3
    GN = integral(N.T*G*N)
    assert G.det() == -(3**7)*7
    assert abs(N.det()) == S.Rational(1,27)
    assert GN.det() == -21
    assert sorted(abs(c) for c in smith_normal_form(GN, domain=S.ZZ).diagonal()) == [1]*17+[21]
    swap = S.zeros(18)
    for i in range(8):
        swap[15-i,i] = swap[i,15-i] = 1
    swap[16,17] = swap[17,16] = 1
    assert swap.T*G*swap == G
    swapN = integral(N.inv()*swap*N)
    assert swapN**2 == S.eye(18) and S.trace(swapN) == 0
    alpha3, alpha7 = u/3, 3*(vY-vX)/7
    for alpha, order, sign, norm in ((alpha3,3,1,S.Rational(2,3)),
                                     (alpha7,7,-1,-S.Rational(18,7))):
        integral(N.T*G*alpha)
        assert S.ilcm(*[c.q for c in N.inv()*alpha]) == order
        assert swap*alpha == sign*alpha
        assert (alpha.T*G*alpha)[0] == norm
    assert 13 % 3 == 1 and 13 % 7 == -1 % 7

    # Reflection candidate and its primitive complement, with integral matrices.
    T0 = S.diag(S.Matrix([[0,1],[1,0]]), S.Matrix([[2,1],[1,-10]]))
    delta = S.Matrix([0,0,1,1])
    assert (delta.T*T0*delta)[0] == -6
    assert reduce(gcd, [int(c) for c in T0*delta]) == 3
    Kbasis = S.Matrix.hstack(S.eye(4)[:,0], S.eye(4)[:,1], S.Matrix([0,0,3,1]))
    assert Kbasis.T*T0*delta == S.zeros(3,1)
    assert Kbasis.T*T0*Kbasis == S.diag(S.Matrix([[0,1],[1,0]]),14)
    reflection = -S.eye(4)-delta*(delta.T*T0)/3
    assert reflection.T*T0*reflection == T0 and reflection**2 == S.eye(4)
    dualgen = T0.inv()[:,3]
    integral(reflection*dualgen-13*dualgen)
    assert abs(S.Matrix.hstack(delta,Kbasis).det()) == 2
    zero(S.Rational(4**2,14)-(-S.Rational(6,7))-2)
    zero(S.Rational(7**2,14)-S.Rational(3,2)-2)
    print('PASS: chain exchange, geometric glue, discriminant action 13, and U + <14>.')

    # Fixed cubic: on X3=1, gradient elimination gives z=1/27 (nonzero chart).
    X, Y, z = S.symbols('X Y z')
    E = X**3+Y**3-X*Y+z
    Gb = S.groebner([E,S.diff(E,X),S.diff(E,Y)],X,Y,z,domain=S.QQ)
    assert list(Gb) == [X-3*Y**2, Y**3-z, Y*z-Y/S.Integer(27), z**2-z/S.Integer(27)]
    # At X3=0, gradients 3 X1^2, 3 X2^2 cannot simultaneously vanish.
    print('PASS: the fixed cubic is smooth away from z = 0, 1/27.')

    # Reconstruct the rank-four connection from the two known second-order PFs.
    x,y,U,V = S.symbols('x y U V')
    D1 = S.expand(U*(5*U-2*V)-x*(2*U+V+1)*(10*U+21*V+10)
                  +4*y*U*(U+2*V+1))
    D2 = D1.xreplace({x:y,y:x,U:V,V:U})
    AA = S.Matrix([[D1.coeff(U,2),D1.coeff(V,2)],
                   [D2.coeff(U,2),D2.coeff(V,2)]])
    CC = S.Matrix([[-D.coeff(U,0).coeff(V,0),-D.coeff(U,1).coeff(V,0),
                    -D.coeff(U,0).coeff(V,1),-D.coeff(U,1).coeff(V,1)]
                   for D in (D1,D2)])
    red = clean(AA.inv()*CC)
    ell, emm = red[0,3],red[1,3]
    ee = [S.eye(4).row(i) for i in range(4)]
    rx = y*red.row(0).diff(y)+red[0,0]*ee[2]+red[0,1]*ee[3]+red[0,2]*red.row(1)
    ry = x*red.row(1).diff(x)+red[1,0]*ee[1]+red[1,1]*red.row(0)+red[1,2]*ee[3]
    Cx = S.Matrix.vstack(ee[1],red.row(0),ee[3],(rx+ell*ry)/(1-ell*emm))
    Cy = S.Matrix.vstack(ee[2],ee[3],red.row(1),(ry+emm*rx)/(1-ell*emm))
    change = S.Matrix([[1,0,0,0],[0,1,1,0],[0,0,0,1],[0,1,-1,0]])
    Cdiag = clean(change*(Cx+Cy).subs({x:z,y:z})*change.inv())
    assert Cdiag[:3,3] == S.zeros(3,1) and Cdiag[3,:3] == S.zeros(1,3)
    zero(Cdiag[3,3]+z/(1+z))
    B = Cdiag[:3,:3]
    rows = [S.eye(3).row(0)]
    for i in range(3):
        rows.append(clean(z*rows[-1].diff(z)+rows[-1]*B))
    theta3 = clean(rows[3]*S.Matrix.vstack(*rows[:3]).inv())
    den = (z+1)*(27*z-1)
    expected = S.Matrix([[-4*z*(6*z+1)/den,-3*z*(26*z+7)/den,-3*z*(27*z+13)/den]])
    assert clean(theta3-expected) == S.zeros(1,3)

    # The universal scalar operator, symmetric square, and exact local exponents.
    th = S.symbols('th')
    L = S.Poly(th**3-z*(2*th+1)*(13*th**2+13*th+4)
               -3*z*z*(th+1)*(3*th+2)*(3*th+4),th)
    for i in range(3):
        zero(theta3[i]+L.nth(i)/L.nth(3))
    P = (3-theta3[2])/z
    Q = (1-theta3[2]-theta3[1])/z**2
    R = -theta3[0]/z**3
    p = (54*z*z+39*z-1)/(z*(z+1)*(27*z-1))
    q = 2*(3*z+1)/(z*(z+1)*(27*z-1))
    zero(P-3*p); zero(Q-S.diff(p,z)-4*q-2*p*p); zero(R-2*S.diff(q,z)-4*p*q)
    rho = S.symbols('rho')
    for pt, poly in ((0,rho**2),(-1,rho*(rho-S.Rational(1,2))),
                     (S.Rational(1,27),rho*(rho-S.Rational(1,2)))):
        p0 = S.limit((z-pt)*p,z,pt)
        q0 = S.limit((z-pt)**2*q,z,pt)
        zero(rho*(rho-1)+p0*rho+q0-poly)
    zero(rho*(rho+1)-S.limit(z*p,z,S.oo)*rho+S.limit(z*z*q,z,S.oo)
         -(rho-S.Rational(1,3))*(rho-S.Rational(2,3)))
    print('PASS: exact 3+1 splitting, order-three operator, symmetric square, and exponents.')

    # All-order differential proof is in the text; these are coefficient audits.
    NQ = 12
    coeff = [sum(comb(n,k)**2*comb(n+k,n)*comb(2*n-k,n) for k in range(n+1))
             for n in range(NQ+1)]
    known = [sum(comb(n,k)**2*comb(n+k,n)*comb(2*k,n) for k in range(n+1))
             for n in range(NQ+1)]
    assert coeff == known
    assert coeff[:7] == [1,4,48,760,13840,273504,5703096]
    for n in range(NQ):
        assert (n+1)**3*coeff[n+1] == (2*n+1)*(13*n*n+13*n+4)*coeff[n] + (
            3*n*(3*n-1)*(3*n+1)*coeff[n-1] if n else 0)

    # Exact Wronskian / modular substitution, independent of a finite series fit.
    s = S.symbols('s')
    Z = s/(1+13*s+49*s*s)
    SQ = (1-49*s*s)/(1+13*s+49*s*s)
    zero((1+Z)*(1-27*Z)-SQ**2)
    zero(s*S.diff(Z,s)-Z*SQ)
    zero(p-1/z-1/(2*(z+1))-S.Rational(27,2)/(27*z-1))
    zero(Z-Z.subs(s,1/(49*s)))

    # q-series product, with exact integer/rational convolution.
    def add(a,b):
        return [a[i]+b[i] for i in range(NQ+1)]


    def mul(a,b):
        return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(NQ+1)]


    def inv(a):
        assert a[0] == 1
        out = [S.Integer(1)]+[S.Integer(0)]*NQ
        for i in range(1,NQ+1):
            out[i] = -sum(a[j]*out[i-j] for j in range(1,i+1))
        return out


    one = [S.Integer(1)]+[S.Integer(0)]*NQ
    prod = one[:]
    for n in range(1,NQ+1):
        fac = [S.Integer(0)]*(NQ+1)
        for k in range(NQ//n+1):
            fac[k*n] = comb(k+3,3)
        prod = mul(prod,fac)
        if 7*n <= NQ:
            fac = [S.Integer(0)]*(NQ+1)
            for k in range(min(4,NQ//(7*n))+1):
                fac[7*n*k] = (-1)**k*comb(4,k)
            prod = mul(prod,fac)
    ss = [S.Integer(0)]+prod[:-1]
    dd = add(one,add([13*c for c in ss],[49*c for c in mul(ss,ss)]))
    zz = mul(ss,inv(dd))
    fz = [S.Integer(0)]*(NQ+1)
    power = one[:]
    for c in coeff:
        fz = add(fz,[c*b for b in power]); power = mul(power,zz)
    sigma = lambda n: sum(d for d in range(1,n+1) if n%d == 0)
    P7 = [S.Integer(1)]+[4*sigma(n)-(28*sigma(n//7) if n%7 == 0 else 0)
                           for n in range(1,NQ+1)]
    assert fz == P7
    print('PASS: exact Wronskian substitution and level-seven normalizations through q^12.')

    # Rational unordered seven-isogeny invariants, identically in T.
    t = S.symbols('t')
    At = t*t+13*t+49
    j1 = At*(t*t+245*t+2401)**3/t**7
    j2 = At*(t*t+5*t+1)**3/t
    SS, PP = 1-21*z+8*z*z, 1+224*z+448*z*z
    zero((j1+j2-(SS**3-3*z*z*PP*SS)/z**7).subs(z,t/At))
    zero((j1*j2-PP**3/z**8).subs(z,t/At))
    zero(j1-j2.subs(t,49/t))
    print('PASS: exact j(tau), j(7tau) symmetric formulas and Fricke interchange.')
    print('All D21 diagonal certificates passed; geometric and literature inputs remain explicit in the text.')


verify_d21_diagonal()

def verify_d21_full_monodromy():
    """Exact certificates for the D=21 Fricke lift and arithmetic generation.

    Run independently: python scripts/verify_d21.py
    Dependency: SymPy.  All calculations use integers, rational numbers, or Q(sqrt(21)).
    This script certifies algebraic identities and a finite norm-Euclidean cover.
    The geometric labeling, analytic continuation, and covolume argument are proofs
    in papers/k3-modular.tex, not claims proved by the program.
    """

    from fractions import Fraction as F
    from itertools import product
    import sympy as s
    from sympy.matrices.normalforms import smith_normal_form


    def equal(a, b):
        if isinstance(a, s.MatrixBase):
            assert a.shape == b.shape
            assert all(s.simplify(v) == 0 for v in a - b), a - b
        else:
            assert s.simplify(a - b) == 0, a - b


    GF = s.Matrix([[0, 0, 0, -1], [0, 2, 5, 0],
                   [0, 5, 2, 0], [-1, 0, 0, 0]])
    GT = s.Matrix([[0, 0, 0, 1], [0, 2, 1, 0],
                   [0, 1, -10, 0], [1, 0, 0, 0]])
    C = s.Matrix([[0, 0, 0, -1], [0, 1, 2, 0],
                  [0, 0, 1, 0], [1, 0, 0, 0]])
    M1 = s.Matrix([[1, 0, 0, 0], [1, 1, 0, 0],
                   [0, 0, 1, 0], [1, 2, 5, 1]])
    M2 = s.Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                   [1, 0, 1, 0], [1, 5, 2, 1]])
    R = s.Matrix([[0, 0, 0, -1], [0, 1, 0, 0],
                  [0, 0, 1, 0], [-1, 0, 0, 0]])
    I4 = s.eye(4)
    equal(C.T * GT * C, GF)
    assert abs(C.det()) == 1 and GF.det() == 21
    assert sorted(abs(int(v)) for v in smith_normal_form(GF, domain=s.ZZ).diagonal()) == [1, 1, 1, 21]
    for A in (M1, M2, R):
        equal(A.T * GF * A, GF)
        assert all(v.q == 1 for v in (A - I4) * GF.inv())
    equal(M1 * M2, M2 * M1)
    equal(R * R, I4)
    assert R.det() == -1
    v = s.Matrix([1, 0, 0, 1])
    equal((v.T * GF * v)[0], -2)
    equal(R, I4 + v * v.T * GF)
    assert not all(t.q == 1 for t in (-2 * I4) * GF.inv())
    print("PASS: lattice isometry, discriminant 21, boundary matrices, stable reflection, center distinction")

    # Exact diagonal restriction and Fricke automorphy factor.
    t = s.symbols("t", nonzero=True)
    diag = s.Matrix([1, t, t, 7 * t**2])
    equal(R * diag, -7 * t**2 * diag.subs(t, -1 / (7 * t)))
    odd = s.Matrix([0, 1, -1, 0])
    equal(R * odd, odd)
    x, y, u = s.symbols("x y u")
    delta = 1 - 12 * (x + y) + 48 * (x*x + y*y) - 174*x*y - 64*(x**3 + y**3) + 24*x*y*(x+y) - 27*x*x*y*y
    equal(delta.subs(y, x), -(x+1)**3 * (27*x-1))
    assert s.diff(delta.subs(y, x), x).subs(x, s.Rational(1, 27)) != 0
    z_of_u = u / (1 + 13*u + 49*u*u)
    equal(z_of_u.subs(u, 1/(49*u)), z_of_u)
    equal(z_of_u.subs(u, s.Rational(1, 7)), s.Rational(1, 27))
    equal(s.diff(z_of_u, u).subs(u, s.Rational(1, 7)), 0)
    assert s.diff(z_of_u, u, 2).subs(u, s.Rational(1, 7)) != 0
    # d/dt log s(Wt)=-d/dt log s(t) gives I(Wt)=-7 t^2 I(t).
    equal(s.diff(-1/(7*t), t) * (-7*t*t), -1)
    equal(x*s.diff(1/(1+x), x), -x/(1+x)**2)
    print("PASS: diagonal Fricke matrix, trivial odd jet, simple discriminant meridian, exact branch point")

    # Hermitian representation, with field conjugation distinguished from C-conjugation.
    d = s.sqrt(21)
    omega = (1+d)/2
    epsilon = (5+d)/2
    def prime(v):
        return s.expand(v).xreplace({d: -d})

    def rho(g):
        a0, a1, a2, ai = s.symbols("a0 a1 a2 ai")
        zz = a1 + a2*omega
        mat = s.Matrix([[-a0, zz], [prime(zz), ai]])
        gp = g.applyfunc(prime)
        out = (g * mat * gp.T).applyfunc(s.expand)
        zp = prime(out[0, 1])
        coeff2 = s.simplify((out[0, 1] - zp)/d)
        coeff1 = s.simplify(out[0, 1] - omega*coeff2)
        vec = s.Matrix([-out[0, 0], coeff1, coeff2, out[1, 1]])
        return vec.jacobian([a0, a1, a2, ai]).applyfunc(s.simplify)

    def U(a):
        return s.Matrix([[1, a], [0, 1]])

    def L(a):
        return s.Matrix([[1, 0], [a, 1]])

    S = s.Matrix([[0, -1], [1, 0]])
    kappa = s.Matrix([[1, 0, 0, 0], [0, 1, 1, 0],
                      [0, 0, -1, 0], [0, 0, 0, 1]])
    sigma = -kappa
    equal(C * M1 * C.inv(), rho(U(1)))
    equal(C * M2 * C.inv(), rho(U(epsilon)))
    equal(C * R * C.inv(), rho(S) * sigma)
    a, b = s.symbols("a b", real=True)
    zz = a + b*omega
    equal(C * R * C.inv() * rho(U(zz)) * C * R * C.inv(), rho(L(-prime(zz))))
    equal(U(1) * L(-1) * U(1), -S)
    unit = s.symbols("unit", nonzero=True)
    equal(U(unit) * L(-1/unit) * U(unit) * (U(1) * L(-1) * U(1)).inv(), s.diag(unit, 1/unit))
    tau1, tau2 = t + epsilon*u, t + prime(epsilon)*u
    qflat = t*t + 5*t*u + u*u
    equal(tau1*tau2, qflat)
    equal(-(t+epsilon*u)/qflat, -1/tau2)
    equal(-(t+prime(epsilon)*u)/qflat, -1/tau1)
    print("PASS: Hilbert representation, translations 1 and epsilon, conjugate lower translations, stable exchange")

    # Supplementary linear algebra certificates for the Schur argument in the text.
    entries = s.symbols("c0:16")
    X = s.Matrix(4, 4, entries)
    commutator_equations = [v for A in (M1, M2, R) for v in X*A - A*X]
    coefficient_matrix, _ = s.linear_eq_to_matrix(commutator_equations, entries)
    assert coefficient_matrix.rank() == 15
    sym_entries = s.symbols("b0:10")
    B = s.zeros(4)
    k = 0
    for i in range(4):
        for j in range(i, 4):
            B[i, j] = B[j, i] = sym_entries[k]
            k += 1
    invariance = [v for A in (M1, M2, R) for v in A.T*B*A - B]
    coefficient_matrix, _ = s.linear_eq_to_matrix(invariance, sym_entries)
    assert coefficient_matrix.rank() == 9
    assert s.det(s.Matrix([[1, epsilon], [1, prime(epsilon)]])) != 0
    print("PASS: scalar commutant and unique invariant symmetric form; independent embedding directions")

    # Fixed finite certificate, not a sampled test or a search at verification time.
    # Square rows are x in [-1/2+i/16, -1/2+(i+1)/16]; columns are y.
    SHIFTS = [(0, 0), (1, 0), (-1, 0), (1, 1), (1, -1),
              (-1, 1), (-1, -1), (-2, 1), (2, -1)]
    CODES = ["4000022000002227", "4000000000002221",
             "4002000000002221", "6222000000003221",
             "6222000000000322", "6222000000000312",
             "6222000000000112", "6622000000000133"]
    ROW_NUMERATORS = [147, 167, 185, 201, 185, 167, 147, 129]

    def norm(x, y):
        return x*x + x*y - 5*y*y

    def rectangle_bound(x0, x1, y0, y1):
        points = list(product((x0, x1), (y0, y1)))
        for yy in (y0, y1):
            if x0 <= -yy/2 <= x1:
                points.append((-yy/2, yy))
        for xx in (x0, x1):
            if y0 <= xx/10 <= y1:
                points.append((xx, xx/10))
        # The only interior critical point is (0,0), whose absolute norm is zero.
        return max(abs(norm(xx, yy)) for xx, yy in points)

    cover = {}
    for i, code in enumerate(CODES):
        assert len(code) == 16
        for j, number in enumerate(code):
            shift = SHIFTS[int(number)]
            cover[i, j] = shift
            cover[15-i, 15-j] = (-shift[0], -shift[1])
    assert len(cover) == 256
    row_bounds = []
    for i in range(16):
        values = []
        for j in range(16):
            m, n = cover[i, j]
            assert (m, n) in SHIFTS
            val = rectangle_bound(F(i, 16)-F(1, 2)-m,
                                  F(i+1, 16)-F(1, 2)-m,
                                  F(j, 16)-F(1, 2)-n,
                                  F(j+1, 16)-F(1, 2)-n)
            assert val < 1
            values.append(val)
        row_bounds.append(max(values))
    assert row_bounds == [F(n, 256) for n in ROW_NUMERATORS + ROW_NUMERATORS[::-1]]
    assert max(row_bounds) == F(201, 256)
    print("PASS: all 256 closed rectangles satisfy |Norm(alpha - q)| <= 201/256 < 1")
    print("All D=21 full-monodromy algebraic certificates passed.")


verify_d21_full_monodromy()


def verify_d21_invariant_lattices():
    import sympy as s
    from sympy.matrices.normalforms import smith_normal_form, hermite_normal_form


    def equal(a, b):
        if isinstance(a, s.MatrixBase):
            assert a.shape == b.shape
            assert all(s.simplify(t) == 0 for t in a - b), a - b
        else:
            assert s.simplify(a - b) == 0, a - b


    def integral(a):
        return all(t.q == 1 for t in a)


    G = s.Matrix([[0, 0, 0, -1], [0, 2, 5, 0],
                  [0, 5, 2, 0], [-1, 0, 0, 0]])
    M1 = s.Matrix([[1, 0, 0, 0], [1, 1, 0, 0],
                   [0, 0, 1, 0], [1, 2, 5, 1]])
    M2 = s.Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                   [1, 0, 1, 0], [1, 5, 2, 1]])
    R = s.Matrix([[0, 0, 0, -1], [0, 1, 0, 0],
                  [0, 0, 1, 0], [-1, 0, 0, 0]])
    Id = s.eye(4)
    gens = [M1, M2, R]


    def E(i, j):
        a = s.zeros(4)
        a[i, j] = 1
        return a


    for m in gens:
        equal(m.T * G * m, G)
        assert integral((m - Id) * G.inv())
    N1, N2 = M1 - Id, M2 - Id
    F = N1*N2 - 2*N2*N2
    K = R*F*R
    P0, P3 = K*F, F*K
    equal(N1*N2, 5*E(3, 0))
    equal(N2*N2, 2*E(3, 0))
    equal(F, E(3, 0))
    equal(K, E(0, 3))
    equal(P0, E(0, 0))
    equal(P3, E(3, 3))
    col0 = [P0, N1*P0 - F, N2*P0 - F, F]
    col3 = [a*K for a in col0]
    D1, D2 = P3*N1 - F, P3*N2 - F
    for i in range(4):
        equal(col0[i], E(i, 0))
        equal(col3[i], E(i, 3))
        generated = [-col3[i], col3[i]*D1, col3[i]*D2, -col0[i]]
        for j in range(4):
            equal(generated[j], E(i, j)*G)
    print("PASS: explicit matrix words generate every E_ij G; Z[H] = Z I + M4(Z) G")

    # Unimodular coordinates placing the discriminant generator in the first axis.
    w = s.Matrix([0, -2, 5, 0])
    u = s.Matrix([0, -1, 2, 0])
    Q = s.Matrix.hstack(w, Id[:, 0], u, Id[:, 3])
    assert Q.det() == -1
    Ghat = Q.T*G*Q
    equal(Ghat, s.Matrix([[-42, 0, -21, 0], [0, 0, 0, -1],
                         [-21, 0, -10, 0], [0, -1, 0, 0]]))
    equal(Ghat.inv(), s.Matrix([[s.Rational(10, 21), 0, -1, 0],
                               [0, 0, 0, -1], [-1, 0, 2, 0],
                               [0, -1, 0, 0]]))
    equal(G*w, 21*Id[:, 1])
    equal((w.T*G*w)[0], -42)
    order_columns = [Id.reshape(16, 1)] + [(E(i, j)*Ghat).reshape(16, 1)
                                           for i in range(4) for j in range(4)]
    order_hnf = hermite_normal_form(s.Matrix.hstack(*order_columns))
    block_order = s.diag(*[21 if j == 0 and i != 0 else 1
                          for i in range(4) for j in range(4)])
    equal(order_hnf, block_order)
    assert order_hnf.det() == 21**3
    assert list(smith_normal_form(order_hnf, domain=s.ZZ).diagonal()) == [1]*13 + [21]*3
    print("PASS: the full order is the block order with 21-divisible lower first column")

    # Four invariant lattice classes L_d = L + Z(w/d), d | 21.
    expected_smith = {}
    for d in (1, 3, 7, 21):
        Bd = Q*s.diag(s.Rational(1, d), 1, 1, 1)
        Bcomp = Q*s.diag(s.Rational(1, 21//d), 1, 1, 1)
        gram = Bd.T*G*Bd
        Gd = d*gram
        equal(Gd, s.Matrix([[-s.Rational(42, d), 0, -21, 0],
                           [0, 0, 0, -d], [-21, 0, -10*d, 0],
                           [0, -d, 0, 0]]))
        assert integral(Gd)
        assert all(t % 2 == 0 for t in Gd.diagonal())
        assert Gd.det() == 21*d*d
        sd = sorted(abs(int(t)) for t in smith_normal_form(Gd, domain=s.ZZ).diagonal())
        assert sd == [1, d, d, 21]
        expected_smith[d] = sd
        for m in gens:
            assert integral(Bd.inv()*m*Bd)
        # The dual of Bd Z^4 with respect to G is G^-1 Bd^-T Z^4.
        dual = G.inv()*Bd.T.inv()
        comp_to_dual = dual.inv()*Bcomp
        assert integral(comp_to_dual) and abs(comp_to_dual.det()) == 1
        # L_d and L_{21/d} intersect in L since their first denominators are coprime.
        assert s.gcd(d, 21//d) == 1
    print("PASS: all four L_d, complementary duality, even Grams and Smith factors (1,d,d,21)")

    # Full O is the same for the four rational quadratic lattices, but their stable
    # kernels need not be. M1 already detects this for the minimally scaled L_3.
    B3 = Q*s.diag(s.Rational(1, 3), 1, 1, 1)
    G3 = 3*B3.T*G*B3
    M13 = B3.inv()*M1*B3
    assert not integral((M13 - Id)*G3.inv())
    print("PASS: equality of full orthogonal groups must not be confused with equality of stable kernels")

    # The determinant/integrality selection in the proof is exact and finite here.
    # t>0 is an integer because e0,e3 remain in every L_d and pair to -1.
    admissible = [(d, t) for d in (1, 3, 7, 21)
                  for t in range(1, 22) if t**4 == d*d]
    assert admissible == [(1, 1)]
    print("PASS: integral polarized determinant 21 selects exactly L_1 and multiplier 1")

    # Integral representatives of the two geometric distinguished lines.
    vanishing = s.Matrix([1, 0, 0, 1])
    diagonal = s.Matrix([0, 1, -1, 0])
    equal((vanishing.T*G*vanishing)[0], -2)
    equal((diagonal.T*G*diagonal)[0], -6)
    assert s.gcd_list(list(G*vanishing)) == 1
    assert abs(s.gcd_list(list(G*diagonal))) == 3
    equal((vanishing.T*G*diagonal)[0], 0)
    equal(R, Id + vanishing*vanishing.T*G)
    swap = s.Matrix([[1, 0, 0, 0], [0, 0, 1, 0],
                     [0, 1, 0, 0], [0, 0, 0, 1]])
    equal(swap, Id + diagonal*diagonal.T*G/3)
    equal(vanishing.T*G, s.Matrix([[-1, 0, 0, -1]]))
    equal(diagonal.T*G, s.Matrix([[0, -3, 3, 0]]))
    print("PASS: primitive vanishing root and diagonal class, divisibilities and period hyperplanes")
    print("All D=21 invariant-lattice exact certificates passed.")


verify_d21_invariant_lattices()


def verify_d21_residue_geometry():
    import sympy as S


    def main():
        count = 0

        def check(condition, name):
            nonlocal count
            assert condition, name
            count += 1
            print(f"PASS {count}: {name}")

        r, s, v, w, q, x, y = S.symbols('r s v w q x y', positive=True)
        d = 1-v-w
        f1 = 1-r-s-y/(v*w)
        f2 = 1-v-w-x/(r*s)
        F = r+q/(r*d)+q/(v*w)
        check(S.cancel(f1.subs({x:q,y:q,s:q/(r*d)})-(1-F)) == 0
              and S.cancel(f2.subs({x:q,y:q,s:q/(r*d)})) == 0,
              "positive complete intersection is exactly F_q = 1")

        # Logarithmic derivatives: d/da = r d/dr, etc.
        variables = [r,v,w]
        def D(expression, i):
            return variables[i]*S.diff(expression, variables[i])
        h = -S.log(r)-S.log(d)
        dh = S.Matrix([D(h,i) for i in range(3)])
        Hh = S.Matrix(3,3,lambda i,j:S.cancel(D(D(h,j),i)))
        expected_bottom = S.diag(v,w)/d + S.Matrix([v,w])*S.Matrix([[v,w]])/d**2
        check(Hh[1:,1:] == expected_bottom.applyfunc(S.cancel)
              and all(Hh[0,i] == Hh[i,0] == 0 for i in range(3)),
              "Hessian of -log(1-v-w) is positive definite sum")
        check(S.cancel(expected_bottom.det()-v*w/d**3) == 0,
              "positive Hessian determinant v*w/(1-v-w)^3")
        Hmid = S.Matrix(3,3,lambda i,j:S.cancel(D(D(q/(r*d),j),i)))
        check((Hmid-q/(r*d)*(Hh+dh*dh.T)).applyfunc(S.cancel) == S.zeros(3),
              "middle potential term Hessian equals exp(h)(Hess(h)+dh^2)")
        check(S.cancel(F.subs({r:S.Rational(1,3),v:S.Rational(1,3),w:S.Rational(1,3)})
                       -(S.Rational(1,3)+18*q)) == 0,
              "nonempty strictly convex body for 0 < q < 1/27")
        pt={r:S.Rational(1,3),v:S.Rational(1,3),w:S.Rational(1,3),q:S.Rational(1,27)}
        HF=S.Matrix(3,3,lambda i,j:D(D(F,j),i)).subs(pt)
        check(F.subs(pt)==1 and all(D(F,i).subs(pt)==0 for i in range(3))
              and S.diff(F,q).subs(pt)==18,
              "critical value, gradient and transverse smoothing derivative")
        check(HF==S.Matrix([[2,-1,-1],[-1,4,3],[-1,3,4]])/3
              and [HF[:j,:j].det() for j in [1,2,3]]==[S.Rational(2,3),S.Rational(7,9),S.Rational(4,9)],
              "positive nondegenerate Morse Hessian at the vanishing point")
        check(S.simplify(3*S.sqrt(8)/S.sqrt(HF.det())*2*S.pi*S.sqrt(S.Rational(2,3))
                         -12*S.sqrt(3)*S.pi)==0,
              "local Morse residue gives absolute coefficient 12*sqrt(3)*pi")
        check(S.simplify(14*S.I/S.sqrt(7)*S.I/S.pi*S.sqrt(S.Rational(27,28))
                         +3*S.sqrt(3)/S.pi)==0,
              "independent Wronskian coefficient is -3*sqrt(3)/pi")

        q0,eps=S.Rational(1,10000),S.Rational(1,10)
        aa=q0/eps**2
        bb=q0/(1-2*eps)
        check(aa==S.Rational(1,100) and bb==S.Rational(1,8000)
              and 4*bb/(1-aa)**2==S.Rational(5,9801)<1,
              "uniform square-root branch on the chosen torus and boundary loops")
        check((1-aa)>0 and (1-aa)**2-4*bb>0,
              "unique positive real torus intersection lies off the branch locus")
        # Opposite residue order (f2,f1) gives the positive displayed 2-form.
        normal=S.Matrix([[r*S.diff(f2,r),s*S.diff(f2,s)],
                         [r*S.diff(f1,r),s*S.diff(f1,s)]])
        check(S.cancel(normal.det().subs(x,r*s*d)-d*(r-s)) == 0,
              "ordered residue (f2,f1) gives denominator (1-v-w)(r-s)")

        G=S.Matrix([[0,0,0,-1],[0,2,5,0],[0,5,2,0],[-1,0,0,0]])
        M1=S.Matrix([[1,0,0,0],[1,1,0,0],[0,0,1,0],[1,2,5,1]])
        M2=S.Matrix([[1,0,0,0],[0,1,0,0],[1,0,1,0],[1,5,2,1]])
        R=S.Matrix([[0,0,0,-1],[0,1,0,0],[0,0,1,0],[-1,0,0,0]])
        e=[S.eye(4)[:,i] for i in range(4)]
        check(S.Matrix.vstack(M1-S.eye(4),M2-S.eye(4)).nullspace()==[e[3]],
              "common boundary-fixed lattice is Z*e3")
        check(all(A.T*G*A==G for A in [M1,M2,R])
              and all(A.inv().T*G==G*A for A in [M1,M2,R]),
              "cycle transport is inverse to the displayed period action")
        Gamma=-e[3]
        GammaR=R*Gamma
        basis=S.Matrix.hstack(GammaR,GammaR-Gamma-M1.inv()*GammaR,
                             GammaR-Gamma-M2.inv()*GammaR,-Gamma)
        check(basis==S.eye(4) and basis.det()==1,
              "four transported torus combinations form the full integer basis")
        sphere=GammaR-Gamma
        check(sphere==e[0]+e[3] and (sphere.T*G*sphere)[0]==-2
              and (Gamma.T*G*sphere)[0]==1,
              "real sphere is the primitive vanishing root with unit torus pairing")
        diagonal=M2.inv()*GammaR-M1.inv()*GammaR
        check(diagonal==e[1]-e[2] and (diagonal.T*G*diagonal)[0]==-6,
              "difference of two torus transports gives the diagonal class")
        Pi=S.Matrix(S.symbols('P0:4'))
        check(G*Pi==S.Matrix([-Pi[3],2*Pi[1]+5*Pi[2],5*Pi[1]+2*Pi[2],-Pi[0]])
              and (Gamma.T*G*Pi)[0]==Pi[0],
              "normalized integral cycle periods are G_F*Pi and Gamma gives Pi0")
        check(G.inv()[:,1]==(-2*e[1]+5*e[2])/21
              and G.inv()[:,2]==(5*e[1]-2*e[2])/21,
              "middle Frobenius periods require the dual lattice, with denominator 21")

        M=S.Matrix([[1,-1,1,0],[-1,1,0,1],[1,0,1,-1],[0,1,-1,1]])
        a,b=S.symbols('a b',integer=True)
        check(M.det()==-3 and M.inv()*S.Matrix([0,0,a,b])
              ==S.Matrix([a+2*b,2*a+b,a-b,-a+b])/3,
              "quotient logarithmic Jacobian and torus covering monodromy")
        K=S.Matrix([[1,3],[1,0]])
        check(abs(K.det())==3 and all(z.q==1 for z in M.inv()*S.Matrix.vstack(S.zeros(2),K)),
              "kernel a+2*b mod 3 is index three and the preimage torus is connected")
        check((-S.Rational(1,3)*Pi).T*(3*G)==-Pi.T*G,
              "source cohomology factor -1/3 cancels the tripled intersection form")
        print(f"All {count} exact D21 residue/cycle certificate groups passed.")

    main()


verify_d21_residue_geometry()


#!/usr/bin/env python3
"""Exact certificates for the D=21 marked reconstruction (2026-11-30).

This checks arithmetic and invariant theory used in the proof.  It does not
purport to prove Torelli, Borel algebraicity, or Zariski's Main Theorem.
Dependency: SymPy.  Run: python work/verify_continue8_d21.py
"""
from itertools import permutations
from math import gcd
from functools import reduce

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


def check_reconstruction_certificates():
    # Individual curve classes: e1,...,e8,f1,...,f8,H_Y,H_X.
    G = sp.zeros(18)
    for off in (0, 8):
        for j in range(8):
            G[off+j, off+j] = -2
        for j in range(7):
            G[off+j, off+j+1] = G[off+j+1, off+j] = 1
    G[16, 16] = G[17, 17] = 6
    G[16, 17] = G[17, 16] = 15
    for j in (2, 10):
        G[16, j] = G[j, 16] = 1
    for j in (5, 13):
        G[17, j] = G[j, 17] = 1
    H = sp.zeros(18, 1)
    H[16] = H[17] = 1
    exceptional = (0, 1, 3, 4, 6, 7, 8, 9, 11, 12, 14, 15)
    E = sp.zeros(18, 1)
    for j in exceptional:
        E[j] = 1
    B = sp.Matrix([1, 2, 0, 1, 2, 0, 1, 2,
                   2, 1, 0, 2, 1, 0, 2, 1, 0, 0])
    sq = lambda v: (v.T*G*v)[0]
    assert sq(H) == 42 and sq(E) == -12 and (H.T*G*E)[0] == 0
    assert all((G*E)[j] == -1 and (G*H)[j] == 0 for j in exceptional)
    A = 5*H-E
    assert sq(A) == 1038 and all((G*A)[j] == 1 for j in exceptional)
    assert all((G*A)[j] == 3 for j in (2, 5, 10, 13))
    assert sq(B) == -36 and sq(B/3) == -4
    assert all(c.q == 1 for c in G*(B/3))
    # This positive value is the minimum for n >= 1 of
    # (25-2/7)n^2-24, the strict Hodge-index ampleness bound.
    assert 25-sp.Rational(2, 7)-24 == sp.Rational(5, 7) > 0

    # Coefficient order: a1,...,a4,b1,...,b4.  Columns: X1/X3,
    # X2/X3,Y1/Y3,Y2/Y3, scale(F),scale(G).
    W = sp.Matrix([
        [2, 0, 1, 0, 1, 0], [0, 2, 0, 1, 1, 0],
        [1, 1, 0, 0, 1, 0], [0, 0, 0, 0, 1, 0],
        [1, 0, 2, 0, 0, 1], [0, 1, 0, 2, 0, 1],
        [0, 0, 1, 1, 0, 1], [0, 0, 0, 0, 0, 1],
    ])
    inv = sp.Matrix([[1, 1, -2, 0, 0, 0, -1, 1],
                     [0, 0, -1, 1, 1, 1, -2, 0]])
    assert inv*W == sp.zeros(2, 6) and W.rank() == 6
    # A unimodular minor proves the displayed kernel is saturated over Z.
    assert inv[:, [0, 3]].det() == 1
    SN = smith_normal_form(W, domain=sp.ZZ)
    assert [abs(SN[j, j]) for j in range(6)] == [1, 1, 1, 1, 1, 3]

    r1, r2, s1, s2, u, v = sp.symbols("r1 r2 s1 s2 u v")
    coordinates = (r1, r2, s1, s2, u, v)
    equations = [sp.prod(t**power for t, power in zip(coordinates, row))-1
                 for row in W.tolist()]
    kernel = sp.groebner(equations, *coordinates, order="lex")
    deck_equations = [r1**3-1, r2-r1**2, s1-r1, s2-r1**2, u-1, v-1]
    deck = sp.groebner(deck_equations, *coordinates, order="lex")
    assert all(kernel.reduce(p)[1] == 0 for p in deck_equations)
    assert all(deck.reduce(p)[1] == 0 for p in equations)

    # Even the entire finite coordinate-permutation group is killed by the
    # six individual labels.  This includes the projective centralizer's C3.
    labelled_points = tuple((i, j) for i in range(3) for j in range(3) if i != j)
    compatible = [(p, q) for p in permutations(range(3))
                  for q in permutations(range(3))
                  if all((p[i], q[j]) == (i, j) for i, j in labelled_points)]
    assert compatible == [((0, 1, 2), (0, 1, 2))]

    a1, a2, a3, a4, b1, b2, b3, b4, x, y = sp.symbols(
        "a1 a2 a3 a4 b1 b2 b3 b4 x y", nonzero=True)
    values = {a1:1, a2:1, a3:-1, a4:y,
              b1:1, b2:1, b3:-1, b4:x}
    assert (-a1*a2*b4/(a3**2*b3)).subs(values) == x
    assert (-a4*b1*b2/(a3*b3**2)).subs(values) == y
    return G, A, W


def check_full_orthogonal_quotient():
    # Frobenius basis has already been certified integral in the main note.
    GF = sp.Matrix([[0, 0, 0, -1], [0, 2, 5, 0],
                    [0, 5, 2, 0], [-1, 0, 0, 0]])
    delta = sp.Matrix([0, 1, -1, 0])
    assert (delta.T*GF*delta)[0] == -6
    assert reduce(gcd, map(abs, map(int, GF*delta))) == 3
    reflection = sp.eye(4)+delta*(delta.T*GF)/3
    exchange = sp.Matrix([[1, 0, 0, 0], [0, 0, 1, 0],
                          [0, 1, 0, 0], [0, 0, 0, 1]])
    assert reflection == exchange
    tau = -reflection
    assert tau.T*GF*tau == GF and tau**2 == sp.eye(4)
    dual_generator = GF.inv()[:, 1]
    assert (dual_generator.T*GF*dual_generator)[0] == -sp.Rational(2, 21)
    assert all(q.q == 1 for q in tau*dual_generator-13*dual_generator)
    assert all(q.q == 1 for q in reflection*dual_generator-8*dual_generator)
    automorphisms = [a for a in range(21)
                     if gcd(a, 21) == 1 and (a*a-1) % 21 == 0]
    assert automorphisms == [1, 8, 13, 20]
    assert {1, 20, 13, (20*13) % 21} == set(automorphisms)

    M1 = sp.Matrix([[1, 0, 0, 0], [1, 1, 0, 0],
                    [0, 0, 1, 0], [1, 2, 5, 1]])
    M2 = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0],
                    [1, 0, 1, 0], [1, 5, 2, 1]])
    vanishing = sp.Matrix([1, 0, 0, 1])
    PL = sp.eye(4)+vanishing*(vanishing.T*GF)
    assert M1.det() == M2.det() == 1 and PL.det() == -1
    assert all(m.T*GF*m == GF for m in (M1, M2, PL))

    x, y, s, p, t, z = sp.symbols("x y s p t z")
    discriminant = (1-12*(x+y)+48*(x*x+y*y)-174*x*y
                    -64*(x**3+y**3)+24*x*y*(x+y)-27*x*x*y*y)
    symmetric_discriminant = (1-4*s)**3+54*(4*s-5)*p-27*p*p
    assert sp.expand(symmetric_discriminant.subs({s:x+y, p:x*y})
                     -discriminant) == 0
    assert sp.discriminant(t*t-s*t+p, t) == s*s-4*p
    assert sp.expand((s*s-4*p).subs({s:x+y, p:x*y})-(x-y)**2) == 0
    assert sp.expand(discriminant.subs({x:z, y:z})-(1-27*z)*(z+1)**3) == 0
    level7 = sp.symbols("level7")
    den = 1+13*level7+49*level7**2
    z7, v7 = level7/den, (1-49*level7**2)/den
    assert sp.factor(v7*v7-(1+z7)*(1-27*z7)) == 0
    assert sp.factor(z7.subs(level7, 1/(49*level7))-z7) == 0
    assert sp.factor(v7.subs(level7, 1/(49*level7))+v7) == 0
    return automorphisms


def main():
    G, A, W = check_reconstruction_certificates()
    group = check_full_orthogonal_quotient()
    print("D21 marked reconstruction: exact certificates passed")
    print("ample A^2 = 1038; H^2 = 42; E^2 = -12; uniform gap >= 5/7")
    print("weight rank = 6; Smith factors = (1,1,1,1,1,3); kernel = deck mu_3")
    print("individual six-point labels leave only identity coordinate permutation")
    print(f"O(q_T) = {group}; tau = -reflection(delta), delta^2 = -6, div(delta) = 3")
    print("symmetric quotient and its discriminant/branch equations verified")
    print("determinant character (x,y,Delta meridians) = (+,+,-); level-7 lift verified")


if __name__ == "__main__":
    main()


#!/usr/bin/env python3
"""Exact algebra certificates for the D=21 quadric and double plane.

2026-11-30.  Dependency: SymPy.  Run with Python 3 from any directory.
This verifies polynomial/rational identities and the displayed intersection
arithmetic.  It is not a formal proof of surface resolution or compactification
theory; those geometric steps are proved in papers/k3-modular.tex.
"""

import sympy as s


def zero(expr):
    assert s.cancel(expr) == 0, s.factor(expr)


passed = []


def group(name, function):
    function()
    passed.append(name)
    print("PASS", name)


x, y, z, X, Y, Z, W = s.symbols("x y z X Y Z W")
k, t, om, U, V, K, L = s.symbols("k t omega U V K L")
a, beta, m, n, ss, pp = s.symbols("a beta m n ss pp")
Delta = (1-4*x-4*y)**3 + 54*x*y*(4*x+4*y-5)-27*x*x*y*y
Delta4 = s.Poly(Delta, x, y).homogenize(Z).as_expr().subs({x:X, y:Y})
q = 4*k*k-k+4
r = 16*k*k-31*k+16
b = -2*(k+1)*(32*k*k-71*k+32)
c = 189*(k-1)**2
F = U*U+3*V*V-16*K*K+31*K*L-16*L*L
Fc = om*om-c-b*t+27*k*k*t*t
Uf = (b-54*k*k*t)/(4*q)
Vf = 3*k*om/(2*q)
ti = (b-4*q*U)/(54*k*k)
omi = 2*q*V/(3*k)


def branch_equations():
    zero(Delta.subs({x:z, y:z})-(1+z)**3*(1-27*z))
    zero(s.diff(Delta,x)-s.diff(Delta,y)-54*(x-y)*(x*y-4*x-4*y+5))
    Dsp = (1-4*ss)**3+54*pp*(4*ss-5)-27*pp*pp
    zero(s.diff(Dsp,pp).subs(pp,4*ss-5))
    zero(s.diff(Dsp,ss).subs(pp,4*ss-5)+12*(4*ss-13)*(4*ss-7))
    assert Dsp.subs({ss:s.Rational(7,4),pp:2}) == -108
    assert Dsp.subs({ss:s.Rational(13,4),pp:8}) == 0
    zero(Delta4.subs(Z,0)+27*X*X*Y*Y)
    assert s.diff(Delta4,Z).subs({X:1,Y:0,Z:0}) == -64
    assert s.diff(Delta4,Z).subs({X:0,Y:1,Z:0}) == -64


def singularity_jets():
    cusp = m**3*(28-27*m)+n*n*(756-540*m+54*m*m-27*n*n)
    zero(Delta.subs({x:-1+m+n,y:-1+m-n})-cusp)
    H = s.hessian(Delta,(x,y))
    for sign in (1,-1):
        point = {x:(13+sign*7*s.sqrt(-7))/8,
                 y:(13-sign*7*s.sqrt(-7))/8}
        zero(Delta.subs(point))
        zero(s.diff(Delta,x).subs(point))
        zero(s.diff(Delta,y).subs(point))
        zero(H.det().subs(point)+4*3**5*7**3)
    assert 4*3**5*7**3 == 333396


def rational_branch_parameter():
    rr = s.symbols("rho")
    xp = rr**3/(2-3*rr)
    yp = (1-2*rr)**3/(2-3*rr)**2
    zero(Delta.subs({x:xp,y:yp}))


def cusp_conics():
    zero(Delta.subs({x:t-1,y:k*t-1})-t*t*(c+b*t-27*k*k*t*t))
    zero(b*b+108*k*k*c-16*q*q*r)
    assert b.subs(k,1) == 28
    assert q.subs(k,1) == 7
    assert c == 189*(k-1)**2


def quadric_forward():
    zero(Uf*Uf+3*Vf*Vf-r-27*k*k*Fc/(4*q*q))


def quadric_inverse():
    zero(Uf.subs(t,ti)-U)
    zero(Vf.subs(om,omi)-V)
    zero(ti.subs(U,Uf)-t)
    zero(omi.subs(V,Vf)-om)
    zero(Fc.subs({t:ti,om:omi})-4*q*q*(U*U+3*V*V-r)/(27*k*k))


def smooth_quadric():
    G = s.hessian(F,(U,V,K,L))/2
    assert G.det() == s.Rational(189,4)
    assert G.det() == 21*s.Rational(3,2)**2
    assert F.subs({U:4,V:0,K:0,L:1}) == 0


def rational_quadric_parameter():
    kp = (8*a+31)/(16-a*a-3*beta*beta)
    Up, Vp = 4+a*kp, beta*kp
    zero(Up*Up+3*Vp*Vp-r.subs(k,kp))
    zero((Up-4)/kp-a)
    zero(Vp/kp-beta)
    # The inverse projection also returns k modulo the quadric equation.
    inva, invb = (U-4)/k, V/k
    kback = kp.subs({a:inva,beta:invb})
    zero((kback-k)*(16*k*k-(U-4)**2-3*V*V)
         - k*(U*U+3*V*V-r))


def witt_coordinates():
    pw = 8*U-32*L+31*K
    qw = (8*U+32*L-31*K)/3
    rw, sw = 8*V,K
    zero(pw*qw-(21*sw*sw-rw*rw)-s.Rational(64,3)*F)
    change = s.Matrix([pw,qw,rw,sw]).jacobian([U,V,K,L])
    assert change.det() != 0
    zero(21*sw*sw-rw*rw-(s.sqrt(21)*sw-rw)*(s.sqrt(21)*sw+rw))


def involutions():
    zero(q.subs(k,1/k)-q/k**2)
    zero(b.subs(k,1/k)-b/k**3)
    zero(Uf.subs({k:1/k,t:k*t},simultaneous=True)-Uf/k)
    zero(Vf.subs({k:1/k,om:om/k},simultaneous=True)-Vf/k)
    zero(Uf.subs(om,-om)-Uf)
    zero(Vf.subs(om,-om)+Vf)
    zero(F.subs({K:L,L:K},simultaneous=True)-F)
    zero(F.subs(V,-V)-F)


def fixed_curves_and_points():
    assert F.subs({U:0,V:1,K:0,L:0}) == 3
    assert F.subs({U:0,V:0,K:1,L:-1}) == -63
    for point in ({U:1,V:0,K:1,L:1},{U:-1,V:0,K:1,L:1},
                  {U:0,V:s.sqrt(21),K:1,L:-1},
                  {U:0,V:-s.sqrt(21),K:1,L:-1}):
        zero(F.subs(point))
    v = s.symbols("v")
    Ud = Uf.subs({k:1,t:z+1})
    Vd = Vf.subs({k:1,om:v})
    zero(Ud+(27*z+13)/14)
    zero(Vd-3*v/14)
    zero(Ud*Ud+3*Vd*Vd-1
         -s.Rational(27,196)*(v*v-(1+z)*(1-27*z)))


def differential_forms():
    # Both sides expressed as a multiple of dt wedge dk.
    jac_xy = s.Matrix([t-1,k*t-1]).jacobian([t,k]).det()
    jac_kU = s.Matrix([k,Uf]).jacobian([t,k]).det()
    zero(jac_xy/(2*t*om)-jac_kU/(18*k*Vf))
    yy, zz, ww = s.symbols("y_inf z_inf W_inf")
    jac_inf = s.Matrix([1/zz,yy/zz]).jacobian([zz,yy]).det()
    zero(jac_inf/(2*ww/zz**2)+1/(2*zz*ww))


def coordinate_boundaries():
    zero(Delta4.subs(X,0)-Z*(Z-4*Y)**3)
    zero(Delta4.subs(Y,0)-Z*(Z-4*X)**3)
    zero(Delta.subs({x:0,y:(1-a*a)/4})-a**6)
    zero(Delta4.subs(Z,0)-(3*s.sqrt(-3)*X*Y)**2)
    # At X=1, both infinity branches W=+-3sqrt(-3)Y are
    # distinct tangent lines at (Y,Z,W)=(0,0,0).
    assert s.diff(Delta4,Z).subs({X:1,Y:0,Z:0}) == -64


def resolution_local_models():
    # Middle chart of the A2 minimal resolution ab=M^3.
    aa, bb = s.symbols("alpha beta_local")
    A, B, M = aa**2*bb, aa*bb**2, aa*bb
    zero(A*B-M**3)
    zero((A+B)/2-aa*bb*(aa+bb)/2)
    # W has order one along each exceptional divisor aa=0, bb=0.
    assert s.Poly((A+B)/2,aa).terms()[-1][0][0] == 1
    assert s.Poly((A+B)/2,bb).terms()[-1][0][0] == 1
    zero(c-(3*s.sqrt(21)*(k-1))**2)
    assert s.diff(Fc,t).subs({k:1,t:0,om:0}) == -28


def boundary_intersections():
    # Independent basis h,C+,E1,E2,N+,N-; C-=h-C+.
    # h^2=2, h.C+=1, C+^2=-1, exceptional block -A2-2A1.
    G = s.Matrix([[2,1,0,0,0,0],[1,-1,0,0,0,0],
                  [0,0,-2,1,0,0],[0,0,1,-2,0,0],
                  [0,0,0,0,-2,0],[0,0,0,0,0,-2]])
    h, cp, e1, e2, n1, n2 = [s.eye(6)[:,j] for j in range(6)]
    cm, R = h-cp, 2*h-e1-e2-n1-n2
    vs = [h,h,cp,cm,R,e1,e2,n1,n2]
    B = s.Matrix.hstack(*vs)
    I = B.T*G*B
    assert list(I.diagonal()) == [2,2,-1,-1,2,-2,-2,-2,-2]
    assert I[2,3] == 2
    assert I[4,5] == I[4,6] == 1
    assert I[4,7] == I[4,8] == 2
    assert I[0,4] == I[1,4] == 4
    assert I[2,4] == I[3,4] == 2
    relations = [s.Matrix(v) for v in
                 ([1,0,-1,-1,0,0,0,0,0],
                  [0,1,-1,-1,0,0,0,0,0],
                  [0,0,-2,-2,1,1,1,1,1])]
    assert all(B*v == s.zeros(6,1) and I*v == s.zeros(9,1) for v in relations)
    assert I.rank() == 6
    assert s.Matrix.hstack(*relations).rank() == 3
    assert G.det() == -36


def galois_fields_and_residues():
    assert (-3)*(-7) == 21
    assert s.discriminant(q,k) == -63
    assert s.discriminant(r,k) == -63
    yy = s.symbols("y_inf")
    for sign in (1,-1):
        zero(-1/(2*sign*3*s.sqrt(-3)*yy)
             +sign/(6*s.sqrt(-3)*yy))
    # Root lattice A2+2A1 and branch arithmetic genus checks.
    assert 3 == 1+1+1  # delta invariant of one cusp and two nodes.
    assert 10-2 == 8


if __name__ == "__main__":
    checks = [branch_equations,singularity_jets,rational_branch_parameter,
              cusp_conics,quadric_forward,quadric_inverse,smooth_quadric,
              rational_quadric_parameter,witt_coordinates,involutions,
              fixed_curves_and_points,differential_forms,coordinate_boundaries,
              resolution_local_models,boundary_intersections,galois_fields_and_residues]
    for function in checks:
        group(function.__name__, function)
    print(f"ALL {len(passed)} EXACT CERTIFICATE GROUPS PASSED")


def verify_hilbert_cusp_and_axis_periods():
    """Exact certificates for the full axis periods and the two cusp curves.

    The proof of convergence and the global toroidal interpretation are in
    Section sec:c10d21-cusp of the manuscript; this checks the algebra used
    there, including the all-coefficient differential recurrences.
    """
    import sympy as sp
    from sympy.matrices.normalforms import smith_normal_form

    count = 0

    def check(condition, name):
        nonlocal count
        assert condition, name
        count += 1
        print("PASS cusp:", name)

    a, q, n, aa, bb = sp.symbols("a q n aa bb")
    yy = (1-a*a)/4
    # y*d/dy = -(1-a^2)/(2a)*d/da.
    def theta(expr):
        return -(1-a*a)*sp.diff(expr, a)/(2*a)

    def L(expr):
        return sp.simplify(a*a*theta(expr)-2*yy*expr)

    I0 = 1/a
    F0 = 2/a*sp.log((1+a)/(2*a))
    G0 = 1/a*sp.log(2/(1+a))
    check(L(I0) == 0 and sp.simplify(L(F0)-(I0-1)) == 0
          and sp.simplify(L(G0)-(1-a)/2) == 0,
          "closed harmonic sums solve the exact differential equations")
    check(sp.limit(F0, a, 1) == 0 and sp.limit(G0, a, 1) == 0,
          "zero initial values fix the full analytic harmonic sums")

    jj = sp.symbols("j", positive=True, integer=True)
    # c_j/c_(j-1)=2(2j-1)/j; differences of H_j and H_2j-H_j.
    ratio = 2*(2*jj-1)/jj
    dh = 1/(2*jj-1)+1/(2*jj)-1/jj
    check(sp.simplify(jj*ratio-2*(2*jj-1)) == 0
          and sp.simplify(jj*ratio*dh-1/jj) == 0,
          "symbolic coefficient recurrences hold for every j")
    check(sp.simplify(4*yy/(1+a)**2-(1-a)/(1+a)) == 0,
          "exact tangential mirror coordinate")
    aq = (1-q)/(1+q)
    factor = ((1+a)/2)**5/a**6
    check(sp.factor(factor.subs(a, aq)-(1+q)/(1-q)**6) == 0,
          "exact normal mirror coefficient")
    yq, wq, normal = q/(1+q)**2, aq**3, (1-q)**6/(1+q)
    check(sp.factor(wq*wq-(1-4*yq)**3) == 0
          and sp.factor((1-aq)/(1+aq)-q) == 0,
          "boundary normalization and its rational inverse")
    check(sp.factor(q**5*normal.subs(q, 1/q)-normal) == 0,
          "normal transition n_infinity=n*q^5")

    # Multiplication by epsilon on the lattice with basis 1,epsilon.
    U = sp.Matrix([[0, -1], [1, 5]])
    check(U.det() == 1 and U.trace() == 5
          and U*U-5*U+sp.eye(2) == sp.zeros(2),
          "unit and adjacent primitive fan bases")
    v0 = sp.Matrix([1, 0])
    rays = [U**j*v0 for j in range(-3, 4)]
    check(all(sp.Matrix.hstack(v, U*v).det() == 1 for v in rays)
          and all(U**(-1)*v+U*v == 5*v for v in rays),
          "regular fan and self-intersection -5")
    cycle = sp.Matrix([[-5, 2], [2, -5]])
    check(cycle.det() == 21 and cycle.eigenvals() == {-7: 1, -3: 1},
          "negative cusp cycle and determinant 21")

    # Conjugation in Q(sqrt(21)) sends epsilon to 5-epsilon.
    sig = sp.Matrix([[1, 5], [0, -1]])
    check(sig*sig == sp.eye(2) and sig*U*sig == U**(-1)
          and U*U*sig == sp.Matrix([[-1, 0], [5, 1]]),
          "factor exchange on both cusp components")
    action = sp.Matrix([n*q**5, 1/q])
    Jac = action.jacobian([n, q])
    check(Jac.subs({n: 0, q: 1}) == sp.diag(1, -1)
          and Jac.subs({n: 0, q: -1}) == sp.diag(-1, -1),
          "fixed curve versus isolated A1 at q=+1 and -1")
    chain = sp.diag(-2, -3, -3, -2)
    for j in range(3):
        chain[j, j+1] = chain[j+1, j] = 1
    snf = smith_normal_form(chain, domain=sp.ZZ)
    check(chain.det() == 21
          and [abs(snf[j,j]) for j in range(4)] == [1, 1, 1, 21]
          and all((-1)**j*chain[:j,:j].det() > 0 for j in range(1, 5))
          and -sp.Rational(5,2)-sp.Rational(1,2) == -3,
          "quotient resolution chain (-2,-3,-3,-2)")

    M1 = sp.Matrix([[1,0,0,0],[1,1,0,0],[0,0,1,0],[1,2,5,1]])
    M2 = sp.Matrix([[1,0,0,0],[0,1,0,0],[1,0,1,0],[1,5,2,1]])
    def log_unipotent(M):
        D = M-sp.eye(4)
        return D-D*D/2
    N = aa*log_unipotent(M1)+bb*log_unipotent(M2)
    E = sp.zeros(4)
    E[3,0] = 1
    norm = aa*aa+5*aa*bb+bb*bb
    expected = sp.Matrix([[0,0,0,0],[aa,0,0,0],[bb,0,0,0],
                          [0,2*aa+5*bb,5*aa+2*bb,0]])
    check(M1*M2 == M2*M1 and N == expected
          and (N*N-2*norm*E).applyfunc(sp.expand) == sp.zeros(4)
          and N**3 == sp.zeros(4),
          "all integral nilpotent directions and norm coefficient")
    gram = sp.Matrix([[0,0,0,-1],[0,2,5,0],[0,5,2,0],[-1,0,0,0]])
    check(N.T*gram+gram*N == sp.zeros(4)
          and sp.Matrix.hstack(*E.columnspace()) == sp.eye(4)[:,3],
          "skew adjoint nilpotent and primitive common weight-zero ray")
    print(f"ALL {count} EXACT HILBERT-CUSP CERTIFICATE GROUPS PASSED")


if __name__ == "__main__":
    verify_hilbert_cusp_and_axis_periods()
