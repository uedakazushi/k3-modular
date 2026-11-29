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
