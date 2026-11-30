#!/usr/bin/env python3
"""Exact algebra supporting the Fermat/Inose development (SymPy, Python 3).

These checks do not prove the Shioda--Inose or transcendental-lattice theorems;
those are invoked with their hypotheses in papers/fermat-torsors.tex.

Use --splitting-field for just the finite witnesses in the degree-48 proof.
The geometric rank bound and torsion-freeness are proved in the manuscript.
"""
from itertools import product
import sympy as s


def verify_fermat_full_mw(*, splitting_field_only=False):
    import sympy as sp
    from itertools import product
    from sympy.matrices.normalforms import smith_normal_form
    from sympy.polys.rings import ring

    checks = 0


    def check(condition, title):
        nonlocal checks
        assert condition, title
        checks += 1
        print("PASS", title, flush=True)


    def scale_var(f, q):
        return f.ring.from_dict({mon: c*q**mon[0] for mon, c in f.items()})


    def height(P, Q):
        """Height for these polynomial sections, all disjoint from O."""
        if P == Q:
            return 4
        polynomial_ring = P[1].ring
        dx = polynomial_ring(P[0])-polynomial_ring(Q[0])
        dy = polynomial_ring(P[1])-polynomial_ring(Q[1])
        finite = dx.gcd(dy).degree()
        infinity = min(4-dx.degree() if dx else 100,
                       6-dy.degree() if dy else 100)
        return 2-finite-infinity


    def gram(points):
        result = sp.zeros(len(points))
        for j in range(len(points)):
            for k in range(j, len(points)):
                result[j, k] = result[k, j] = height(points[j], points[k])
        return result


    def on_surface(P, variable):
        return P[1]**2-P[0]**3-variable**12-1 == 0


    # K=Q(theta,i), theta>0; theta^8-6 theta^4-3 is 3-Eisenstein.
    v = sp.Symbol("v")
    theta = sp.CRootOf(v**8-6*v**4-3, 1)
    K = sp.QQ.algebraic_field(theta, sp.I)
    R, s = ring("s", K)
    tt = K.from_sympy(theta)
    ii = K.from_sympy(sp.I)
    one = K.one
    rr = (tt**4-3)/2
    zz = (-one+ii*rr)/2
    check(K.mod.degree() == 16 and rr**2 == 3*one and zz**2+zz+1 == K.zero,
          "exact coefficient field K of degree 16")


    def rho(P):
        return P[0]*zz, P[1]


    def sigma(P):
        # Graph pushforward of (X,Y,s)->(zeta X,-Y,zeta_6 s).
        return scale_var(P[0], -zz)*zz, -scale_var(P[1], -zz)


    def iota(P):
        return (R.from_dict({(4-mon[0],): c for mon, c in P[0].items()}),
                R.from_dict({(6-mon[0],): c for mon, c in P[1].items()}))


    Tplus = (-s**4+tt**2*s**2-1, rr*tt*s**5-tt**3*s**3+rr*tt*s)
    Tminus = (-s**4-tt**2*s**2-1,
              ii*rr*tt*s**5+ii*tt**3*s**3+ii*rr*tt*s)
    first = [Tplus, Tminus, rho(Tplus), rho(Tminus)]
    M3points = first+[sigma(P) for P in first]
    check(all(on_surface(P, s) for P in M3points), "eight Phi3 sections")
    check(all((scale_var(P[0], -one), scale_var(P[1], -one)) == (P[0], -P[1])
              for P in M3points), "delta=-1 on the eight Phi3 sections")
    for P in first:
        Q, V = sigma(P), sigma(sigma(P))
        check(sigma(V) == P and (Q[0]-P[0])*(V[1]-P[1]) ==
              (V[0]-P[0])*(Q[1]-P[1]), "Phi3 order and collinearity relation")
    G3 = gram(M3points)
    C = sp.Matrix([[2, 0, -1, -1], [0, 2, 1, -1],
                   [-1, 1, 2, 0], [-1, -1, 0, 2]])
    A2 = sp.Matrix([[2, -1], [-1, 2]])
    check(G3 == sp.kronecker_product(A2, C) and G3.det() == 1296,
          "Phi3 height matrix A2 tensor D4, determinant 1296")
    D4basis = sp.Matrix([[1, 1, 0, 0], [1, -1, 0, 0],
                         [0, -1, 1, 0], [-1, 0, 0, -1]]).T
    check(D4basis.T*D4basis == C and abs(D4basis.det()) == 2,
          "explicit Euclidean D4 realization")

    # Q(cuberoot(2),sqrt(-3)) suffices for the E8(2) summand.
    lam = sp.real_root(2, 3)
    K2 = sp.QQ.algebraic_field(lam, sp.sqrt(-3))
    R2, t = ring("s", K2)
    ll = K2.from_sympy(lam)
    hh = K2.from_sympy(sp.sqrt(-3))
    z2 = (-K2.one+hh)/2
    P0 = (-t**4, R2.one)
    P1 = (P0[0]*z2, P0[1])
    Q0 = (-R2.one, t**6)
    Q1 = (Q0[0]*z2, Q0[1])
    Rplus = (ll*t**2, t**6+1)
    Rplus1 = (Rplus[0]*z2, Rplus[1])
    Rminus = (-ll*t**2, t**6-1)
    Rminus1 = (Rminus[0]*z2, Rminus[1])
    frame = [P0, P1, Q0, Q1, Rplus, Rplus1, Rminus, Rminus1]
    G0 = gram(frame)
    check(all(on_surface(P, t) for P in frame), "A2(2)^4 frame sections")
    check(G0 == sp.kronecker_product(sp.eye(4), 2*A2),
          "orthogonal A2(2)^4 height matrix")
    check(all((scale_var(P[0], -K2.one), scale_var(P[1], -K2.one)) == P
              for P in frame), "delta=+1 on the eight elementary frame sections")
    # Together with the Phi_12 eigenvalue on H^(2,0), these two nondegenerate
    # opposite-delta blocks prove rank 16 without determinant/saturation input.
    # Torsion-freeness then makes this full-rank subgroup suffice for descent.
    check(G0.det()*G3.det() == 12**4*1296 != 0,
          "sixteen independent witnesses for the constant-field upper bound")
    recovered_r = (Tplus[0][(2,)]**2-3)/2
    recovered_theta = Tplus[1][(5,)]/recovered_r
    recovered_i = Tminus[1][(5,)]/Tplus[1][(5,)]
    check(Rplus[0][(2,)] == ll and recovered_theta == tt and recovered_i == ii,
          "lambda, theta and i recovered from three explicit sections")
    if splitting_field_only:
        print(f"All {checks} exact splitting-field witness checks passed.")
        print("Geometric inputs proved in the paper: the Phi_12 rank bound, "
              "the Shioda--Tate formula, torsion-freeness, and Galois descent.")
        print("This mode does not verify the integral saturation or the "
              "published degree-96 polynomial certificate.")
        return

    A = (-t**4-ll**2, hh*(ll*t**4+1))
    B = (-ll**2*t**4-1, hh*(t**6+ll*t**2))
    mu = ll*z2**2
    W = (-(mu**2+2*mu+2)*(t**2-1)**2-mu*t**2,
         hh*(1-t**2)*((2*mu**2+2*mu+3)*(t**2-1)**2+(mu**2+1)*t**2))
    check(all(on_surface(P, t) for P in [A, B, W]), "ternary glue and W sections")
    fraction_field = R2.to_field()


    def add(P, Q):
        x, y = map(fraction_field, P)
        X, Y = map(fraction_field, Q)
        slope = (Y-y)/(X-x)
        xsum = slope**2-x-X
        return xsum, -y+slope*(x-xsum)


    Rminus2 = (-ll*z2**2*t**2, t**6-1)
    Wsum = add(add(B, (A[0], -A[1])), Rminus2)
    check(all(not (f-fraction_field(w)).numer for f, w in zip(Wsum, W)),
          "W=iota(A)-A+Rminus_2 by group law")
    ca = G0.inv()*sp.Matrix([height(P, A) for P in frame])
    cb = G0.inv()*sp.Matrix([height(P, B) for P in frame])
    check(3*ca == sp.Matrix([-1, -2, 0, 0, 1, 2, -1, -2]) and
          3*cb == sp.Matrix([0, 0, -1, -2, 1, 2, 1, 2]),
          "two ternary glue vectors")
    code = {tuple((x*a+y*b) % 3 for a, b in zip((1, 0, -1, 1), (0, 1, -1, -1)))
            for x, y in product(range(3), repeat=2)}
    check(len(code) == 9 and {sum(c != 0 for c in w) for w in code} == {0, 3},
          "length-four ternary tetracode")
    standard = sp.eye(8)
    cw = cb-ca-standard[:, 6]-standard[:, 7]
    Ecoords = sp.Matrix.hstack(standard[:, 0:4], ca, standard[:, 5], cw, standard[:, 7])
    E8points = frame[:4]+[A, Rplus1, W, Rminus1]
    GE = gram(E8points)
    check(GE == Ecoords.T*G0*Ecoords and abs(Ecoords.det()) == sp.Rational(1, 9)
          and GE.det() == 256, "explicit E8(2) basis and index-nine ternary glue")

    # Four actual binary glue sections; delta-traces -P0,-P1,-Q0,-Q1.
    kap = (one+ii)*tt
    D = -one-rr
    eta = -ii*rr*tt**2
    S = (kap*s**3+D, s**6+(ii-one)*tt**3*s**3+eta)
    mixed = [iota(S), rho(iota(S)), S, rho(S)]
    check(all(on_surface(P, s) for P in mixed), "four binary glue sections")
    check(kap**4/4-2*D == -one and kap**2*(D+one)/2 == eta,
          "addition-law identities for S+delta(S)=-Q0")
    H = sp.Matrix(8, 4, lambda j, k: height(M3points[j], mixed[k]))
    Q = 2*G3.inv()*H
    Qexpected = sp.Matrix([[0, -1, 1, -1], [0, 1, -1, 1],
                          [1, -1, 1, 0], [-1, 1, -1, 0],
                          [-1, 0, 1, 0], [1, 0, -1, 0],
                          [0, -1, 0, 1], [0, 1, 0, -1]])
    check(Q == Qexpected, "integer binary glue matrix Q")
    GS = gram(mixed)
    check(GS == (GE[:4, :4]+Q.T*G3*Q)/4 == sp.diag(2*A2, 2*A2),
          "binary glue norms and pairings")

    # Full basis (T1,...,T8,A,Rplus_1,W,Rminus_1,S1,...,S4).
    # E8/Phi3 cross terms vanish by delta. E8/S pairings follow from trace.
    Gfull = sp.BlockMatrix([
        [G3, sp.zeros(8, 4), H],
        [sp.zeros(4, 8), GE[4:8, 4:8], -GE[4:8, 0:4]/2],
        [H.T, -GE[0:4, 4:8]/2, GS]
    ]).as_explicit()
    check(Gfull.det() == 1296 and all(x.q == 1 for x in Gfull)
          and all(Gfull[j, j] == 4 for j in range(16)),
          "full rank-sixteen integral height matrix, determinant 6^4")
    smith = smith_normal_form(Gfull, domain=sp.ZZ)
    check([abs(smith[j, j]) for j in range(16)] == [1]*12+[6]*4,
          "full discriminant group (Z/6)^4")
    check(GE.det()*G3.det() == 16**2*Gfull.det() and
          G0.det()*G3.det() == 144**2*Gfull.det(),
          "indices 16 and 144")
    print(f"All {checks} exact certificates passed.")


# A short, independently executable witness uses the same section and height
# routines as the full verification.  No second implementation is maintained.
if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--splitting-field", action="store_true",
                        help="check only the sixteen sections and coefficient "
                             "recovery used for the degree-48 constant field")
    arguments = parser.parse_args()
    if arguments.splitting_field:
        verify_fermat_full_mw(splitting_field_only=True)
        raise SystemExit(0)


a, b, c, t, z, U, V = s.symbols("a b c t z U V")
A, B, d, xq, yq, zq = s.symbols("A B d xq yq zq")
checks = []


def zero(name, expression):
    assert s.cancel(expression) == 0, (name, s.factor(expression))
    checks.append(name)


def verify_fermat_auxiliary_field_identities():
    """Polynomial identities used to distinguish the 48- and 96-degree fields.

    Minimality and the quadratic subfield argument are proved in the paper;
    this function checks the three sections, both changes of base variable,
    and the semilinear descent after the quadratic translation.
    """
    import sympy as sp

    u, v, q, th, rt, lam, ii = sp.symbols("u v q theta rt lambda ii")
    relations = sp.groebner(
        [rt**2-3, th**4-3-2*rt, lam**3-2, ii**2+1],
        rt, th, lam, ii, u)
    f6 = u**6-6*u**4+9*u**2-2
    sections = [
        (lam, u**3-3*u),
        (-u**2+2+th**2, rt*th*u**2-2*rt*th-th**3),
        (-u**2+2-th**2, ii*rt*th*u**2-2*ii*rt*th+ii*th**3),
    ]
    for j, (xx, yy) in enumerate(sections, 1):
        assert relations.reduce(sp.expand(yy**2-xx**3-f6))[1] == 0, j
    assert sp.cancel(f6.subs(u, q+1/q)-q**6-q**-6) == 0
    sq2 = sp.sqrt(2)
    shifted = v*(v-2*sq2)*(v**2-sq2*v-1)*(v**2-3*sq2*v+3)
    assert sp.expand(f6.subs(u, v-sq2)-shifted) == 0
    assert sp.expand((u**3-3*u).subs(u, v-sq2)
                     -(v**3-3*sq2*v**2+3*v+sq2)) == 0
    # Salami's Points-6.mw, u1/a1/.../h1, at commit
    # d5a55c42a94b8dd37b4921e00948c0a7c05696c4, uses this point and
    # s := t + 1/t + sqrt(2).  The inverse translation has the plus sign.
    published_first_y = v**3-3*sq2*v**2+3*v+sq2
    assert sp.expand(published_first_y.subs(v, u+sq2)-(u**3-3*u)) == 0
    alpha = sp.symbols("alpha")
    for xx, yy in sections:
        for coordinate in (xx, yy):
            shifted_coordinate = sp.expand(coordinate.subs(u, v-alpha))
            # gamma(alpha)=-alpha fixes K and the original base variable u.
            assert sp.expand(shifted_coordinate.subs(alpha, -alpha)
                             -shifted_coordinate.subs(v, v+2*alpha)) == 0
            restored = sp.expand(shifted_coordinate.subs(v, u+alpha))
            assert restored == coordinate
    print("PASS: auxiliary sections, inverse translation, and quadratic descent")


def verify_published_fermat_field_certificate():
    """Identify the published degree-96 polynomial by exact certificates.

    Source: Salami, K3Surface-Check-Codes, min-pols, n=6 FINAL POLYNOMIAL;
    commit d5a55c42a94b8dd37b4921e00948c0a7c05696c4,
    Git blob 5b6b745a58fa0bb851654d661131b37a89dbfe85.

    Write F(x)=G(x^2).  Each list below contains coefficients in ascending
    powers of z=x^2.  The three certified roots modulo F are
        n_i(z)/d_i(z), n_beta(z)/(x*d_beta(z)),
        n_theta(z)/(x*d_theta(z)).
    They were found with PARI/GP 2.17.3 nfisincl(P,F,2), P equal to
    x^2+1, x^6-2, and x^8-6*x^4-3.  Verification below only needs SymPy;
    it checks integer polynomial remainders and denominator coprimality.
    No numerical root approximation or unverified PARI output is trusted.

    As proved in the paper, any irreducible factor of F then defines a field
    containing Q(i, 2^(1/6), theta), of degree 96.  Since deg(F)=96, F is
    irreducible and defines precisely this field.  The code checks the
    finite certificates, not that field-degree argument.
    """
    zz = s.symbols("zz")

    def polynomial(coefficients):
        return s.Poly.from_dict({(j,): c for j, c in enumerate(coefficients)},
                                zz, domain=s.ZZ)

    g = polynomial([
        16, -192, 5952, -107136, 47040, 11100480, -36342400, -466690176,
        2039043744, 10140408384, -3551144256, -59947085664, -28906326560,
        226658566944, 335238790464, -264936188160, -947952654768,
        -211671563040, 1584642371552, 1857494219424, -269357950512,
        -2140098596544, -1466119158960, 462845148528, 1202802958264,
        542923569936, -121492247952, -135999555072, 72845748768,
        99237655152, 2847107552, -47479784832, -31028442648, -4271878608,
        5189233200, 3610711224, 930135832, -67617432, -137775120,
        -50125200, -7996524, 671208, 763976, 238104, 47052, 6480, 612, 36, 1])
    numerators = [
        [-4, 24, -24, 2016, -4080, -11304, 68560, 144576, 13356, -82752,
         100512, 122100, -250444, -449676, -249024, -23904, 43560, 33228,
         14236, 3336, -156, -396, -126, -18, -1],
        [8, -176, 2240, -14304, -171860, 2411048, 2137296, -73009804,
         -77130496, 566740452, 1067258992, -1056460608, -3937423464,
         -783142808, 6546179120, 5032729656, -7098073292, -12066373336,
         289121060, 15176845108, 15231829632, 3752555532, -4914766464,
         -5193774992, -1780624808, 396585188, 670159480, 299455520,
         51054123, -13387602, -11559274, -3926451, -820482, -97809,
         294, 2662, 529, 50, 2],
        [48, -480, 22336, -329840, 1907824, 1370360, -27402992, -32029184,
         187877408, 359324376, 865942968, 3016869712, 7290244960,
         5548945728, -11706679208, -28521204008, -10267670760, 30853347108,
         31686334168, -16440462064, -44538196576, -21713282864, 5711665024,
         4609920264, -5047447348, -2713394240, 4256890256, 5100592732,
         1721201412, -507663866, -664634560, -226099848, -3041960, 24758682,
         9307482, 1233960, -225188, -148120, -37334, -5750, -534, -23],
    ]
    denominators = [
        [0, -72, 624, 3280, -50064, -84792, 129696, 330528, -166752,
         -967864, -779508, 291300, 729336, 213948, -207432, -142208,
         12672, 42468, 15780, 48, -1758, -616, -96, -6],
        [24, -8, -4848, 17480, 125688, 426664, -7015792, 47151604,
         237373224, -116193924, -1544595916, -1327541620, 3171048604,
         6064081452, -494237124, -9273916008, -4929367944, 10150714656,
         16794036328, 7281117188, -5767705896, -9581323884, -5281497972,
         -514621380, 1138918178, 808677618, 248177916, 14136602, -19835298,
         -9544334, -2620616, -627451, -178454, -54801, -14047, -2647,
         -341, -27, -1],
        [96, -1328, 42896, -796848, 2834336, 18990912, -104576992,
         -720829104, -580325088, 1067495136, 1716059104, -1066834720,
         -4342981512, -9238335448, -19299006952, -17046626824, 19414797728,
         59222118480, 40949859312, -25292665824, -61675685192, -39641656912,
         -6584049808, 959842736, -4191544584, -3010927516, 2195786948,
         3661084420, 1734454040, 45311104, -329293792, -157251924,
         -22548660, 7813672, 4672264, 1020784, 62362, -27574, -10106,
         -1794, -180, -8],
    ]
    assert g.degree() == 48 and g.LC() == 1 and g.nth(0) == 16
    zp = polynomial([0, 1])
    for j, (nn, dd) in enumerate(zip(numerators, denominators)):
        nn, dd = polynomial(nn), polynomial(dd)
        assert g.gcd(dd).degree() == 0, (j, "denominator is not a unit")
        if j == 0:
            residue = nn**2+dd**2
        elif j == 1:
            residue = nn**6-2*zp**3*dd**6
        else:
            residue = nn**8-6*zp**2*nn**4*dd**4-3*zp**4*dd**8
        assert residue.rem(g).is_zero, (j, "root certificate failed")
    print("PASS: published degree-96 polynomial; 3 unit denominators and 3 exact root certificates")


verify_fermat_auxiliary_field_identities()
verify_published_fermat_field_certificate()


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


# CM(-15) node and the saturated sixth-character lattice at the Fermat point.
def _verify_cm_and_sixth():
    from itertools import product
    from math import gcd
    import sympy as s

    checks = []


    def zero(name, value):
        assert s.cancel(value) == 0, (name, s.factor(value))
        checks.append(name)


    def equal(name, left, right):
        assert left == right, (name, left, right)
        checks.append(name)


    S, P, x, y, h, th = s.symbols("S P x y h theta")
    F = (S**3-P**2+1485*P*S-162000*S**2+41097375*P
         +8748000000*S-157464000000000)
    Sh = h**2+49*h-6656
    Ph = (h+272)**3
    zero("symmetric Phi_2 parametrization", F.subs({S:Sh, P:Ph}))
    zero("exact local nodal cubic",
         F.subs({S:x-191025, P:y-121287375})
         -(x**3-735075*x**2+1485*x*y-y**2))
    node = h**2+49*h+184369
    zero("normalization x-coordinate", Sh+191025-node)
    zero("normalization slope", Ph+121287375-(h+767)*node)
    equal("node branch discriminant", s.discriminant(node,h), -3*495**2)
    equal("node tangent discriminant", 1485**2-4*735075, -3*495**2)

    # Arithmetic calculations in Q(r,w), r^2=-3, w^2=5.
    r, w = s.symbols("r w")


    def red(expr):
        return s.rem(s.rem(s.expand(expr), r*r+3, r), w*w-5, w).expand()


    j0, j1 = (-191025-85995*w)/2, (-191025+85995*w)/2
    zero("CM j sum", red(j0+j1+191025))
    zero("CM j product", red(j0*j1+121287375))
    quartic = th**4+49*th**3+192561*th**2+200704*th+2**24
    zero("theta quartic from the two h branches",
         s.cancel(th**2*node.subs(h,th+4096/th))-quartic)
    for sign in (1,-1):
        t0 = (-49-21*w+sign*(495+231*w)*r)/4
        t1 = (-49+21*w+sign*(495-231*w)*r)/4
        hp = (-49+sign*495*r)/2
        zero(f"theta source j0, sign {sign}", red((t0+16)**3-j0*t0))
        zero(f"theta target j1, sign {sign}", red((t0+256)**3-j1*t0**2))
        zero(f"Fricke pair product, sign {sign}", red(t0*t1-4096))
        zero(f"Fricke pair sum, sign {sign}", red(t0+t1-hp))
        zero(f"theta quartic, sign {sign}", red(quartic.subs(th,t0)))
    equal("theta quartic irreducible over Q", s.Poly(quartic,th).is_irreducible, True)

    # The optional third 2-isogeny goes to the conductor-2 order, D=-60.
    jv = -192511*j0+121831425
    Phi2 = (x**3+y**3-x*x*y*y+1488*x*y*(x+y)
            -162000*(x*x+y*y)+40773375*x*y
            +8748000000*(x+y)-157464000000000)
    zero("two horizontal and one vertical isogeny",
         red(Phi2.subs(x,j0)-(y-j1)**2*(y-jv)))
    zero("conductor-2 Hilbert polynomial",
         red(jv**2-37018076625*jv+153173312762625))

    # Reduced primitive positive binary forms, using the reduction bound.
    def reduced_forms(D):
        out = []
        for aa in range(1, int(s.sqrt(s.Rational(-D,3)))+1):
            for bb in range(-aa,aa+1):
                if (bb*bb-D) % (4*aa):
                    continue
                cc = (bb*bb-D)//(4*aa)
                if aa > cc or gcd(gcd(aa,abs(bb)),cc) != 1:
                    continue
                if (abs(bb)==aa or aa==cc) and bb < 0:
                    continue
                out.append((aa,bb,cc))
        return out

    equal("class number two for D=-15",reduced_forms(-15),[(1,1,4),(2,1,2)])
    equal("class number two for D=-60",reduced_forms(-60),[(1,0,15),(3,0,5)])
    for D, expected in [(-4,[(1,0,1)]),(-8,[(1,0,2)]),(-7,[(1,1,2)])]:
        equal(f"diagonal CM reduced form {D}",reduced_forms(D),expected)

    # O=Z[omega], omega^2-omega+4=0.  Columns are in the basis (1,omega).
    omega = s.Matrix([[0,-4],[1,1]])
    equal("omega characteristic polynomial",omega.charpoly(x).as_expr(),x*x-x+4)
    p_basis = s.diag(2,1)
    pbar_basis = s.Matrix([[2,1],[0,-1]])
    equal("p is O-stable", p_basis.inv()*omega*p_basis,
          s.Matrix([[0,-2],[2,1]]))
    # p^2 is generated by 4,2omega,omega^2; its Z-span equals (omega).
    p2_generators = s.Matrix([[4,0,-4],[0,2,1]])
    from sympy.matrices.normalforms import hermite_normal_form
    equal("p squared is principal", hermite_normal_form(p2_generators),
          hermite_normal_form(omega))
    L = s.diag(1,s.Rational(1,2))
    fbar, fp = s.eye(2), omega/2
    fbar_dual, fp_dual = 2*s.eye(2), s.eye(2)-omega
    for name, fmap in [("bar p",fbar),("p",fp)]:
        coords = L.inv()*fmap
        equal(f"{name} isogeny integral target coordinates",
              all(v.q==1 for v in coords),True)
        equal(f"{name} isogeny degree",abs(coords.det()),2)
    equal("dual bar p followed by p is omega",fbar_dual*fp,omega)
    equal("dual p followed by bar p is conjugate omega",fp_dual*fbar,s.eye(2)-omega)
    m,n=s.symbols("m n", integer=True)
    zero("Hom degree form",2*(m*s.eye(2)+n*omega/2).det()-(2*m*m+m*n+2*n*n))
    equal("degree-two Hom vectors",
          [(mm,nn) for mm in range(-2,3) for nn in range(-2,3)
           if 2*mm*mm+mm*nn+2*nn*nn==2],
          [(-1,0),(0,-1),(0,1),(1,0)])

    # Primitive integral Hodge plane in the mixed H^2 basis (u,v,w,z).
    cup = s.Matrix([[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]])
    B = s.Matrix([[1,0],[0,1],[0,2],[-2,1]])
    G = B.T*cup*B
    equal("primitive product transcendental Gram",G,s.Matrix([[4,-1],[-1,4]]))
    change = s.Matrix([[0,-1],[1,0]])
    T15 = s.Matrix([[4,1],[1,4]])
    equal("oriented Gram change",change.T*G*change,T15)
    equal("Hodge basis has a unit minor",B[:2,:].det(),1)
    equal("transcendental determinants",[(nn*T15).det() for nn in (1,2,6)],
          [15,60,540])

    a,b,c=s.symbols("a b c")
    sigma=(c-a**3-b*b)/c
    pi=-a**3/c
    point={a:55,b:539,c:4096}
    zero("CM(-15) Fermat coefficient sum",sigma.subs(point)+s.Rational(7075,64))
    zero("CM(-15) Fermat coefficient product",pi.subs(point)+s.Rational(166375,4096))
    disc=(x*x+1078*x+4096)**2+4*55**3*x*x
    equal("CM(-15) F6 residual discriminant squarefree",
          s.gcd(s.Poly(disc,x),s.Poly(s.diff(disc,x),x)).degree(),0)
    equal("CM(-15) F6 residual discriminant nonzero at zero",disc.subs(x,0),4096**2)

    # Fermat F6: Y^2=X^3+s^12+1.  ζ^2+ζ+1=0.
    t,zeta=s.symbols("t zeta")


    def rz(expr):
        return s.rem(s.expand(expr),zeta*zeta+zeta+1,zeta).expand()


    Ps=[(-zeta**i*t**4,s.Integer(1)) for i in range(3)]
    Qs=[(-zeta**i,t**6) for i in range(3)]
    for kind, family in [("P",Ps),("Q",Qs)]:
        for i,(xx,yy) in enumerate(family):
            zero(f"Fermat {kind}_{i} is a section",rz(yy*yy-xx**3-t**12-1))
            # Graph pushforward by (X,Y,t)->(zeta X,-Y,zeta_6 t), zeta_6=-zeta^2.
            image_x=rz(zeta*xx.subs(t,-zeta*t))  # zeta_6^{-1}=-zeta
            image_y=rz(-yy.subs(t,-zeta*t))
            target=family[(i-1)%3] if kind=="P" else family[(i+1)%3]
            zero(f"graph action on {kind}_{i}: X",rz(image_x-target[0]))
            zero(f"graph action on {kind}_{i}: Y",rz(image_y+target[1]))

    # Intersection multiplicities: within a block the x-coordinate difference
    # vanishes to order four at 0 (P) or infinity (Q); cross intersections are
    # two simple points, since gcd(t^4-zeta^k,t^6-1) has degree two.
    for k in range(3):
        # Work in the algebraic field by substituting an exact primitive root.
        zz=(-1+s.sqrt(-3))/2
        gg=s.gcd(s.Poly(t**4-zz**k,t,extension=s.sqrt(-3)),
                 s.Poly(t**6-1,t,extension=s.sqrt(-3)))
        equal(f"cross-intersection count k={k}",gg.degree(),2)
        equal(f"cross intersections simple k={k}",s.gcd(gg,gg.diff()).degree(),0)

    A2twice=s.Matrix([[4,-2],[-2,4]])
    L6=s.diag(A2twice,A2twice)
    action=s.diag(s.Matrix([[1,-1],[1,0]]),s.Matrix([[0,1],[-1,1]]))
    equal("section action characteristic polynomial",s.factor(action.charpoly(x).as_expr()),
          (x*x-x+1)**2)
    equal("section action preserves heights",action.T*L6*action,L6)
    equal("explicit sixth-character lattice determinant",L6.det(),144)
    equal("rational cyclic multiplicities",(0,4,4,2),(0,4,(8-0)//2,(16-4-8)//2))

    # Complete discriminant-group check of the saturation obstruction.
    # On each A2(2) block the order-2 part is represented by {0,e/2,f/2,(e+f)/2}.
    half=[s.Matrix([s.Rational(aa,2),s.Rational(bb,2)])
          for aa,bb in product(range(2),repeat=2)]
    equal("all nonzero 2-primary classes have norm one",
          [(v.T*A2twice*v)[0] for v in half[1:]],[1,1,1])
    third=s.Matrix([s.Rational(2,3),s.Rational(1,3)])
    equal("order-three discriminant norm",(third.T*A2twice*third)[0],s.Rational(4,3))
    q3=[s.Rational(4,3)*(aa*aa+bb*bb)%2 for aa,bb in product(range(3),repeat=2)
        if aa or bb]
    equal("3-primary discriminant is anisotropic",all(v!=0 for v in q3),True)
    isotropic_two=[]
    for aa,bb in product(half,repeat=2):
        vv=aa.col_join(bb)
        norm=(vv.T*L6*vv)[0]
        if norm and norm%2==0:
            isotropic_two.append(norm)
    equal("nine isotropic 2-classes all have norm-two representatives",isotropic_two,[2]*9)

    print(f"PASS: {len(checks)} exact checks")
    for name in checks:
        print("  "+name)
    print("CM(-15): T(F1) =",T15.tolist(),"; T(F6) =",(6*T15).tolist())
    print("Fermat sixth-character lattice:",L6.tolist())


_verify_cm_and_sixth()




verify_fermat_full_mw()


def verify_fermat_galois():
    """Exact Galois action on the complete Fermat F6 Mordell--Weil basis.

    2026-11-30. Uses only Python/SymPy and exact algebraic fields.
    The complete MW basis and its height pairing are inputs proved in the note.
    """
    import sympy as sp
    from itertools import product
    from sympy.polys.rings import ring
    from sympy.matrices.normalforms import smith_normal_form

    checks=0

    def check(ok,title):
        nonlocal checks
        assert ok,title
        checks+=1
        print('PASS',title,flush=True)

    A2=sp.Matrix([[2,-1],[-1,2]])
    C=sp.Matrix([[2,0,-1,-1],[0,2,1,-1],[-1,1,2,0],[-1,-1,0,2]])
    G3=sp.kronecker_product(A2,C)
    Gframe=sp.kronecker_product(sp.eye(4),2*A2)
    ca=sp.Matrix([-1,-2,0,0,1,2,-1,-2])/3
    cb=sp.Matrix([0,0,-1,-2,1,2,1,2])/3
    I8=sp.eye(8)
    cw=cb-ca-I8[:,6]-I8[:,7]
    E=sp.Matrix.hstack(I8[:,:4],ca,I8[:,5],cw,I8[:,7])
    GE=E.T*Gframe*E
    Q=sp.Matrix([[0,-1,1,-1],[0,1,-1,1],[1,-1,1,0],[-1,1,-1,0],
                 [-1,0,1,0],[1,0,-1,0],[0,-1,0,1],[0,1,0,-1]])
    # Columns of the established integral basis in rational coordinates (T,E).
    P=sp.zeros(16)
    P[:8,:8]=I8
    P[12:16,8:12]=sp.eye(4)
    P[:8,12:16]=Q/2
    P[8:12,12:16]=-sp.eye(4)/2
    G0=sp.diag(G3,GE)
    G=P.T*G0*P
    check(G.det()==1296 and abs(P.det())==sp.Rational(1,16),'previous full MW lattice input')

    # Primitive generator theta+i in the degree-16 splitting field.
    v=sp.Symbol('v')
    theta=sp.CRootOf(v**8-6*v**4-3,1)
    K=sp.QQ.algebraic_field(theta,sp.I)
    R,s=ring('s',K)
    th=K.from_sympy(theta); ii=K.from_sympy(sp.I); one=K.one
    rr=(th**4-3)/2; zz=(-one+ii*rr)/2
    check(K.ext.as_expr()==theta+sp.I and K.mod.degree()==16,'degree-16 primitive element')
    h=(rr-one)*(one+ii)/2
    broot=h*th

    def aut(c,image):
        value=K.zero
        for coefficient in c.to_list():
            value=value*image+coefficient
        return value

    bprim=broot+ii
    cprim=th-ii
    b=lambda c:aut(c,bprim)
    c=lambda a:aut(a,cprim)
    check(b(th)==broot and b(ii)==ii and b(rr)==-rr,'b on field generators')
    check(c(th)==th and c(ii)==-ii and c(rr)==rr,'complex conjugation')
    check(b(b(th))==-ii*th and c(b(c(th)))==b(b(b(th))) and
          c(b(c(ii)))==b(b(b(ii))),'semidihedral field relations')
    check(b(b(b(b(th))))==-th,'b^4 sends theta to minus theta')

    def scale(f,q):
        return R.from_dict({m:a*q**m[0] for m,a in f.items()})

    def sigma(pt):
        return scale(pt[0],-zz)*zz,-scale(pt[1],-zz)

    def rho(pt):
        return pt[0]*zz,pt[1]

    def image(pt,f):
        return tuple(R.from_dict({m:f(a) for m,a in p.items()}) for p in pt)

    def height(pt,qt):
        if pt==qt:return 4
        dx=pt[0]-qt[0];dy=pt[1]-qt[1]
        return 2-dx.gcd(dy).degree()-min(4-dx.degree() if dx else 100,
                                        6-dy.degree() if dy else 100)

    Tp=(-s**4+th**2*s**2-1,rr*th*s**5-th**3*s**3+rr*th*s)
    Tm=(-s**4-th**2*s**2-1,ii*rr*th*s**5+ii*th**3*s**3+ii*rr*th*s)
    F=[Tp,Tm,rho(Tp),rho(Tm)]
    T=F+[sigma(a) for a in F]
    images=[image(Tp,b),image(Tm,b)]
    check(all(y*y-x*x*x-s**12-1==0 for x,y in images),'b-conjugate sections on the surface')
    V=G3.inv()*sp.Matrix(8,2,lambda j,k:height(T[j],images[k]))
    check(all(a.q==1 for a in V),'first two b columns are integral')
    check(V==sp.Matrix([[0,-1],[1,0],[-1,-1],[1,-1],[0,0],[0,0],[0,0],[0,0]]),
          'explicit b-column certificate')
    Rho0=sp.Matrix([[0,0,-1,0],[0,0,0,-1],[1,0,-1,0],[0,1,0,-1]])
    Rho=sp.diag(Rho0,Rho0)
    Sig=sp.BlockMatrix([[sp.zeros(4),-sp.eye(4)],[sp.eye(4),-sp.eye(4)]]).as_explicit()
    Bfirst=V.row_join(Rho**2*V)
    B3=Bfirst.row_join(Sig**2*Bfirst)
    Cfirst=sp.Matrix([[1,0,-1,0],[0,-1,0,1],[0,0,-1,0],[0,0,0,1]])
    C3=sp.BlockMatrix([[Cfirst,-Cfirst],[sp.zeros(4),-Cfirst]]).as_explicit()
    check(B3.T*G3*B3==G3 and B3**4==-I8 and B3**8==I8,'b on Phi3 is an order-eight isometry')
    check(C3.T*G3*C3==G3 and C3**2==I8 and C3*B3*C3==B3**3,'c and b semidihedral on Phi3')

    # On the E8 frame, b and c both conjugate zeta while fixing lambda.
    J=sp.Matrix([[1,-1],[0,-1]])
    Rot=sp.Matrix([[0,-1],[1,-1]])
    TE=E.inv()*sp.diag(sp.eye(4),Rot,Rot)*E
    CE=E.inv()*sp.diag(J,J,J,J)*E
    check(all(a.q==1 for a in TE) and all(a.q==1 for a in CE),
          'ternary glue preserved by tau,b,c')
    Tau=P.inv()*sp.diag(I8,TE)*P
    B=P.inv()*sp.diag(B3,CE)*P
    Cc=P.inv()*sp.diag(C3,CE)*P
    for name,D in [('tau',Tau),('b',B),('c',Cc)]:
        check(all(a.q==1 for a in D) and D.T*G*D==G,
              name+' is an integral isometry of the full MW basis')
    check(Tau**3==sp.eye(16) and B**8==sp.eye(16) and Cc**2==sp.eye(16)
          and Cc*B*Cc==B**3 and B*Tau*B.inv()==Tau**2
          and Cc*Tau*Cc==Tau**2,'full Galois presentation')
    Delta=P.inv()*sp.diag(-I8,I8)*P
    check(B**4==Delta,'b^4 equals the geometric deck delta on every basis section')
    S=((one+ii)*th*s**3-one-rr,s**6+(ii-one)*th**3*s**3-ii*rr*th**2)
    def iota(pt):
        return (R.from_dict({(4-m[0],):a for m,a in pt[0].items()}),
                R.from_dict({(6-m[0],):a for m,a in pt[1].items()}))
    mixed=[iota(S),rho(iota(S)),S,rho(S)]
    check(all(image(pt,lambda a:aut(a,-th+ii))==(scale(pt[0],-one),scale(pt[1],-one))
              for pt in T+mixed),'b^4=delta directly on twelve theta-dependent sections')
    group={tuple(Tau**a*B**j*Cc**k) for a,j,k in product(range(3),range(8),range(2))}
    check(len(group)==48,'faithful Galois action has order 48')
    qx,qy=B**2,B*Cc
    check(qx**2==qy**2==B**4 and qy*qx*qy.inv()==qx.inv()
          and qx*Tau==Tau*qx and qy*Tau==Tau*qy,'C3 times Q8 over Q(sqrt(-3))')

    # A rank-twelve invariant lattice over L=Q(theta,i).
    Ncols=list(range(8))+list(range(12,16))
    N=sp.eye(16)[:,Ncols]
    GN=N.T*G*N
    check(Tau*N==N and len((Tau-sp.eye(16)).nullspace())==12,
          'rank-twelve tau invariants')
    check(GN.det()==729,'rank-twelve invariant determinant 3^6')

    def fixed_lattice(title,generators,columns,expected_gram):
        rank=columns.cols
        constraints=sp.Matrix.vstack(*[g-sp.eye(16) for g in generators])
        snf=smith_normal_form(columns,domain=sp.ZZ)
        check(all(x.q==1 for x in columns) and all(g*columns==columns for g in generators)
              and 16-constraints.rank()==rank
              and all(abs(snf[j,j])==1 for j in range(rank))
              and columns.T*G*columns==expected_gram,title)

    Pi=P.inv()
    F6=Pi[:,8:12]
    FQ=sp.Matrix.hstack(F6[:,0],F6[:,2])
    FR=Pi*sp.Matrix.vstack(sp.zeros(8,2),E.inv()[:,[4,6]])
    Fcube=FQ.row_join(FR)
    FE8=Pi[:,8:16]
    fixed_lattice('MW over Q is <P0,Q0> with Gram 4I2',[Tau,B,Cc],FQ,4*sp.eye(2))
    fixed_lattice('MW over Q(i) remains 4I2',[Tau,B],FQ,4*sp.eye(2))
    fixed_lattice('MW over Q(sqrt(3)) remains 4I2',[Tau,B**2,Cc],FQ,4*sp.eye(2))
    fixed_lattice('MW over Q(sqrt(-3)) is A2(2)^2',[Tau,B**2,B*Cc],F6,sp.diag(2*A2,2*A2))
    fixed_lattice('MW over Q(cuberoot(2)) is 4I4',[B,Cc],Fcube,4*sp.eye(4))
    fixed_lattice('MW over the cubic splitting field is E8(2)',[B**2,B*Cc],FE8,GE)
    fixed_lattice('MW over Q(theta,i) has the stated integral rank-twelve basis',[Tau],N,GN)

    # Exact primary data, checked 2026-11-30:
    # G. Nebe and N. J. A. Sloane, Catalogue of Lattices, K12, GRAM entry.
    # https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/K12.html
    # Last modified 2014-07-18. The scale is minimum norm 4.
    ct_lower=[[4],[0,4],[0,0,4],[-2,0,0,4],[0,-2,0,0,4],[0,0,-2,0,0,4],
              [2,2,2,-1,-1,-1,4],[-1,-1,2,-1,2,-1,0,4],
              [-1,-1,2,2,-1,-1,0,0,4],[-1,-1,-1,2,2,2,-2,0,0,4],
              [2,-1,-1,-1,-1,2,0,-2,0,0,4],[-1,2,-1,-1,-1,2,0,0,-2,0,0,4]]
    Gct=sp.zeros(12)
    for j,row in enumerate(ct_lower):
        for k,a in enumerate(row):Gct[j,k]=Gct[k,j]=a
    e=list(sp.eye(12).columnspace())
    Uct=sp.Matrix.hstack(e[0],-e[1],-e[3]-e[8]-e[10],e[4],-e[5],
                        -e[7]+e[8]+e[9]-e[11],-e[2],-e[5]-e[10],
                        e[1]+e[5]-e[8],-e[6],e[1]+e[5]-e[11],-e[1]+e[8]+e[9])
    check(Uct.det()==-1 and Uct.T*GN*Uct==Gct,'unimodular isometry to Coxeter-Todd K12')
    snf=smith_normal_form(GN,domain=sp.ZZ)
    check([abs(snf[j,j]) for j in range(12)]==[1]*6+[3]*6,
          'Coxeter-Todd discriminant group (Z/3)^6')

    # Exact short-vector count. Retain no large list and use no floating bounds.
    from fractions import Fraction
    from math import isqrt
    ll,dd=GN.LDLdecomposition(hermitian=False)
    upper=[[Fraction(ll.T[j,k]) for k in range(12)] for j in range(12)]
    diagonal=[Fraction(dd[j,j]) for j in range(12)]
    coordinates=[0]*12
    def count_norm(k,budget):
        if k<0:return int(budget==0)
        center=sum(upper[k][j]*coordinates[j] for j in range(k+1,12))
        radius2=budget/diagonal[k]
        bound=isqrt(radius2.numerator//radius2.denominator)+1
        floor_center=(-center).numerator//(-center).denominator
        count=0
        for a in range(floor_center-bound,floor_center+bound+2):
            cost=diagonal[k]*(a+center)**2
            if cost<=budget:
                coordinates[k]=a
                count+=count_norm(k-1,budget-cost)
        coordinates[k]=0
        return count
    check(count_norm(11,Fraction(4))==756,'756 norm-four sections over Q(theta,i)')
    print('All',checks,'Galois certificates passed.',flush=True)


verify_fermat_galois()

def verify_fermat_symmetries():
    """Exact geometric, arithmetic and Coxeter--Todd symmetry certificates.

    2026-11-30. Python 3.10+, SymPy 1.14.0. Run from any directory.
    The prior complete MW basis and its Gram are mathematical inputs proved in
    papers/fermat-torsors.tex. The classification of base automorphisms and extensions
    across the K3 model is a proof in the TeX, not asserted by finite tests.

    Primary data checked 2026-11-30:
    https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/K12.html
    GRAM, SIMILARITY, and third AUTO matrix (row-image convention).
    Conway--Sloane, Math. Proc. Cambridge Philos. Soc. 93 (1983), 421--440,
    Section 5 equation (16) and following paragraph; real group order 78382080.
    https://neilsloane.com/doc/Me107.pdf
    """
    import sympy as sp
    from sympy.polys.rings import ring
    from sympy.combinatorics import Permutation, PermutationGroup
    from fractions import Fraction
    from itertools import product
    from math import isqrt, prod
    from collections import Counter


    def main():
        checks=[]
        def check(name, condition):
            assert condition,name
            checks.append(name)
            print('PASS',name,flush=True)

        v=sp.Symbol('v'); theta=sp.CRootOf(v**8-6*v**4-3,1)
        K=sp.QQ.algebraic_field(theta,sp.I); R,s=ring('s',K)
        th=K.from_sympy(theta); ii=K.from_sympy(sp.I); one=K.one
        rr=(th**4-3)/2; zz=(-one+ii*rr)/2; omega=(rr+ii)/2
        check('exact coefficient field and twelfth root',
              K.mod.degree()==16 and omega**12==one and omega**6==-one
              and omega**4==zz)

        def scale(f,q):return R.from_dict({m:a*q**m[0] for m,a in f.items()})
        def sig(pt):return scale(pt[0],-zz)*zz,-scale(pt[1],-zz)
        def rho(pt):return pt[0]*zz,pt[1]
        def inv(pt):return (R.from_dict({(4-m[0],):a for m,a in pt[0].items()}),
                            R.from_dict({(6-m[0],):a for m,a in pt[1].items()}))
        def rot(pt):return scale(pt[0],omega**-1),scale(pt[1],omega**-1)
        def cm(pt):return zz*pt[0],-pt[1]
        def height(pt,qt):
            if pt==qt:return 4
            dx=pt[0]-qt[0];dy=pt[1]-qt[1]
            return 2-dx.gcd(dy).degree()-min(4-dx.degree() if dx else 100,
                                            6-dy.degree() if dy else 100)

        Tp=(-s**4+th**2*s**2-1,rr*th*s**5-th**3*s**3+rr*th*s)
        Tm=(-s**4-th**2*s**2-1,ii*rr*th*s**5+ii*th**3*s**3+ii*rr*th*s)
        F=[Tp,Tm,rho(Tp),rho(Tm)];T=F+[sig(a) for a in F]
        S=((one+ii)*th*s**3-one-rr,s**6+(ii-one)*th**3*s**3-ii*rr*th**2)
        N=T+[inv(S),rho(inv(S)),S,rho(S)]
        A2=sp.Matrix([[2,-1],[-1,2]])
        D4=sp.Matrix([[2,0,-1,-1],[0,2,1,-1],[-1,1,2,0],[-1,-1,0,2]])
        G3=sp.kronecker_product(A2,D4)
        Q=sp.Matrix([[0,-1,1,-1],[0,1,-1,1],[1,-1,1,0],[-1,1,-1,0],
                     [-1,0,1,0],[1,0,-1,0],[0,-1,0,1],[0,1,0,-1]])
        G=sp.BlockMatrix([[G3,G3*Q/2],[Q.T*G3/2,sp.diag(2*A2,2*A2)]]).as_explicit()
        Gi=G.inv();M={}
        for name,fn in [('C',cm),('R',rot),('I',inv)]:
            im=[fn(p) for p in N]
            mat=Gi*sp.Matrix(12,12,lambda j,k:height(N[j],im[k]))
            check(name+' graph-action reconstruction by exact intersections',
                  all(y*y-x*x*x-s**12-1==0 for x,y in im)
                  and all(x.q==1 for x in mat) and mat.T*G*mat==G)
            M[name]=mat

        # The two semilinear arithmetic actions, reconstructed independently.
        h=(rr-one)*(one+ii)/2
        def aut(c,image):
            val=K.zero
            for a in c.to_list():val=val*image+a
            return val
        def image(pt,prim):
            return tuple(R.from_dict({m:aut(a,prim) for m,a in p.items()}) for p in pt)
        for name,prim in [('b',h*th+ii),('c',th-ii)]:
            im=[image(p,prim) for p in N]
            mat=Gi*sp.Matrix(12,12,lambda j,k:height(N[j],im[k]))
            check(name+' arithmetic-action reconstruction by exact intersections',
                  all(y*y-x*x*x-s**12-1==0 for x,y in im)
                  and all(x.q==1 for x in mat) and mat.T*G*mat==G)
            M[name]=mat
        C,Rot,I,b,c=[M[n] for n in ['C','R','I','b','c']]
        Id=sp.eye(12)
        check('all geometric group relations',C**6==Rot**12==I**2==Id
              and I*Rot*I==C**-1*Rot**-1 and C*Rot==Rot*C and C*I==I*C)
        check('semidihedral arithmetic group and common involution',
              b**8==c**2==Id and c*b*c==b**3 and b**4==Rot**6 and b**4!=Id)
        check('arithmetic normalization of all geometric generators',
              b*Rot*b**-1==Rot**5 and c*Rot*c==Rot**-1
              and b*C*b**-1==C**-1 and c*C*c==C**-1
              and b*I==I*b and c*I==I*c)
        geo={tuple(C**a*Rot**j*I**k) for a,j,k in product(range(6),range(12),range(2))}
        gal={tuple(b**j*c**k) for j,k in product(range(8),range(2))}
        check('faithful geometric 144, arithmetic 16, intersection 2 and joint 1152',
              len(geo)==144 and len(gal)==16 and len(geo&gal)==2
              and len(geo)*len(gal)//len(geo&gal)==1152)
        symp={(a,j,k) for a,j,k in product(range(6),range(12),range(2))
              if (-2*a+j+6*k)%12==0}
        gamma=C*Rot**2;j=Rot**6*I
        check('symplectic dihedral subgroup of order twelve',
              len(symp)==12 and gamma**6==j**2==Id and j*gamma*j==gamma**-1
              and len({tuple(gamma**a*j**k) for a,k in product(range(6),range(2))})==12)

        # Explicit table of the rotation, independent of the intersection reconstruction.
        e=list(Id.columnspace());rc=[-e[3]-e[7],e[2]+e[6],e[1]+e[3]+e[5]+e[7],
            -e[0]-e[2]-e[4]-e[6],e[3],-e[2],-e[1]-e[3],e[0]+e[2],
            e[1]+e[5]+e[7]-e[8]-e[9],e[3]-e[5]+e[8],e[0]+e[2]+e[4]-e[10],
            -e[0]+e[6]-e[11]]
        check('twelve integral rotation columns in the TeX',Rot==sp.Matrix.hstack(*rc))
        U=sp.Matrix.hstack(e[0],-e[1],-e[3]-e[8]-e[10],e[4],-e[5],
            -e[7]+e[8]+e[9]-e[11],-e[2],-e[5]-e[10],e[1]+e[5]-e[8],
            -e[6],e[1]+e[5]-e[11],-e[1]+e[8]+e[9])
        Gct=U.T*G*U
        nu=gamma**2;Theta=Id+2*nu
        block=sp.BlockMatrix([[-sp.eye(3),2*sp.eye(3)],[-2*sp.eye(3),sp.eye(3)]]).as_explicit()
        catalog=sp.diag(block,block)
        check('symplectic cubic deck equals canonical Eisenstein scalar',
              nu**2+nu+Id==sp.zeros(12) and U.inv()*Theta*U==catalog)
        check('geometric norm-three similarity and exact dual lattice image',
              Theta**2==-3*Id and Theta.T*G*Theta==3*G
              and all(x.q==1 for x in Theta*Gi) and (Theta*Gi).det()==1)
        check('linear and semilinear actions on the Eisenstein structure',
              C*nu==nu*C and Rot*nu==nu*Rot and I*nu*I==nu**2
              and b*nu*b**-1==nu**2 and c*nu*c==nu**2 and nu not in [-C,C**2])

        Acat=sp.eye(12);Acat[:,2]=-e[2]+e[6]+e[7]+e[8]
        Acat[:,5]=-e[5]+e[9]+e[10]+e[11]
        alpha=U*Acat*U.inv();delta=Rot**6
        P0=sp.Matrix.vstack(Q[:,0],sp.Matrix([-2,0,0,0]))
        alphaP=e[1]+e[3]-e[4]+e[5]-e[8]+e[10]
        check('additional catalogue involution is an integral isometry',
              alpha**2==Id and alpha.T*G*alpha==G and all(x.q==1 for x in alpha))
        check('extra involution commutes with nu and fails to commute with delta',
              alpha*nu==nu*alpha and alpha*delta!=delta*alpha
              and alpha*P0==alphaP and (alphaP.T*G*(Id+delta)*alphaP)[0]/2==2)

        # Complete norm-four enumeration uses exact rational LDL bounds.
        ll,dd=G.LDLdecomposition(hermitian=False)
        up=[[Fraction(ll.T[j,k]) for k in range(12)] for j in range(12)]
        diagonal=[Fraction(dd[j,j]) for j in range(12)]
        coords=[0]*12;short=set()
        def enumerate_norm(k,budget):
            if k<0:
                if budget==0:short.add(tuple(coords))
                return
            center=sum(up[k][j]*coords[j] for j in range(k+1,12))
            radius2=budget/diagonal[k]
            bound=isqrt(radius2.numerator//radius2.denominator)+1
            fc=(-center).numerator//(-center).denominator
            for a in range(fc-bound,fc+bound+2):
                cost=diagonal[k]*(a+center)**2
                if cost<=budget:
                    coords[k]=a;enumerate_norm(k-1,budget-cost)
            coords[k]=0
        enumerate_norm(11,Fraction(4))
        check('all 756 norm-four vectors and faithful permutation action',
              len(short)==756 and all(tuple(v) in short for v in e))
        mint={n:tuple(tuple(int(m[i,j]) for j in range(12)) for i in range(12))
              for n,m in M.items()}
        mint['alpha']=tuple(tuple(int(alpha[i,j]) for j in range(12)) for i in range(12))
        def action(mat,vec):return tuple(sum(a*b for a,b in zip(row,vec)) for row in mat)
        def orbit(rep,gens):
            ans={rep};todo=[rep]
            while todo:
                q=todo.pop()
                for d in gens:
                    w=action(d,q)
                    assert w in short
                    if w not in ans:ans.add(w);todo.append(w)
            return ans
        def partition(pool,gens):
            pool=set(pool);ans=[]
            while pool:
                o=orbit(min(pool),gens);pool-=o;ans.append(o)
            return ans
        geogens=[mint[n] for n in ['C','R','I']]
        allgens=[mint[n] for n in ['C','R','I','b','c']]
        check('eleven geometric orbits of minimal sections',
              sorted(len(o) for o in partition(short,geogens))==[12,36,36,48,48,72,72,72,72,144,144])
        representatives=[P0,e[0],e[8],e[0]+e[9]+e[11],e[0]+e[9]]
        expected=[(12,4,[12]),(72,0,[36,36]),(96,1,[48,48]),
                  (288,2,[72,72,72,72]),(288,1,[144,144])]
        covered=set()
        for q,(size,hplus,parts) in zip(representatives,expected):
            o=orbit(tuple(q),allgens)
            assert not covered&o
            covered|=o
            check('joint orbit '+str(size)+' with hplus '+str(hplus),
                  len(o)==size and (q.T*G*(Id+delta)*q)[0]/2==hplus
                  and sorted(len(p) for p in partition(o,geogens))==parts)
        check('five joint orbits exhaust all minimal sections',covered==short)

        # Deterministic exact permutation-group order; no random group procedure.
        roots=sorted(short);index={x:j for j,x in enumerate(roots)}
        perms=[Permutation([index[action(d,r)] for r in roots])
               for d in geogens+[mint['alpha']]]
        p=PermutationGroup(perms)
        order=p.order();sizes=[len(x) for x in p.basic_orbits]
        check('geometric generators plus one involution generate order 78382080',
              order==78382080 and prod(sizes)==78382080)
        print('Schreier--Sims stabilizer orbit lengths:',sizes)
        print('All',len(checks),'geometric/Coxeter--Todd certificate groups passed.')
        print('The full O(K12) upper bound is the cited Conway--Sloane theorem.')


    main()


verify_fermat_symmetries()


def verify_fermat_hexagon_geometry(gn, nu, theta, cm, rot, inv, pq):
    """Use the existing N basis (T_1,...,T_8,S_1,...,S_4).

    The seven matrices are the local variables of
    verify_fermat_extension_groups.main; no external certificate or global is
    needed.  The arithmetic matrices below are the established actions on M3.
    """
    from collections import Counter
    from fractions import Fraction
    from itertools import product, combinations
    from math import isqrt
    import sympy as s

    checks = []
    def check(name, condition):
        assert condition, name
        checks.append(name)
        print('PASS:', name, flush=True)
    def imat(m):
        return tuple(tuple(int(m[i,j]) for j in range(m.cols)) for i in range(m.rows))
    def act(m,v):
        return tuple(sum(x*y for x,y in zip(row,v)) for row in m)
    def neg(v):
        return tuple(-x for x in v)
    gg, nn, tt = map(imat, [gn,nu,theta])
    def bil(x,y):
        return sum(a*b for a,b in zip(x,act(gg,y)))
    def hkey(v):
        a=act(nn,v);b=act(nn,a)
        return min(v,a,b,neg(v),neg(a),neg(b))
    def disc(v):
        return tuple(-x % 3 for x in act(tt,v))
    def project(v):
        return min(v,tuple(-x % 3 for x in v))

    # Exhaustive norm-four enumeration with rational LDL bounds.
    ll,dd=gn.LDLdecomposition(hermitian=False)
    upper=[[Fraction(ll.T[j,k]) for k in range(12)] for j in range(12)]
    diagonal=[Fraction(dd[j,j]) for j in range(12)]
    coord=[0]*12;short=set()
    def enumerate_norm(k,budget):
        if k<0:
            if budget==0:short.add(tuple(coord))
            return
        center=sum(upper[k][j]*coord[j] for j in range(k+1,12))
        radius2=budget/diagonal[k]
        bound=isqrt(radius2.numerator//radius2.denominator)+1
        floor=(-center).numerator//(-center).denominator
        for value in range(floor-bound,floor+bound+2):
            cost=diagonal[k]*(value+center)**2
            if cost<=budget:
                coord[k]=value;enumerate_norm(k-1,budget-cost)
        coord[k]=0
    enumerate_norm(11,Fraction(4))
    hexagons={}
    for v in short:hexagons.setdefault(hkey(v),set()).add(v)
    classes=Counter(disc(v) for v in short)
    check('756 minimal sections form 126 hexagons and 252 ternary classes',
          len(short)==756 and len(hexagons)==126
          and set(map(len,hexagons.values()))=={6}
          and len(classes)==252 and set(classes.values())=={3})

    cols=[0,1,2,3,8,10]
    dual3=3*gn.inv()[:,cols]
    fv={tuple(int(x)%3 for x in dual3*s.Matrix(z)):z
        for z in product(range(3),repeat=6)}
    bb=imat(dual3.T*gn*dual3/3)
    def fbil(x,y):
        return sum(a*b for a,b in zip(x,act(bb,y)))%3
    normone={v for v,z in fv.items() if fbil(z,z)==1}
    check('all norm-one discriminant vectors are represented by minimal sections',
          len(fv)==729 and set(classes)==normone)
    vertices=sorted(hexagons)
    index={v:i for i,v in enumerate(vertices)}
    projected={project(disc(v)):i for i,v in enumerate(vertices)}
    check('hexagon-to-projective-discriminant map is bijective',len(projected)==126)
    adj=[set() for v in vertices]
    for i,j in combinations(range(126),2):
        r,t=vertices[i],vertices[j]
        finite_zero=fbil(fv[disc(r)],fv[disc(t)])==0
        actual_zero=all(bil(x,y)==0 for x in hexagons[r] for y in hexagons[t])
        assert finite_zero==actual_zero
        if finite_zero:adj[i].add(j);adj[j].add(i)
    check('ternary orthogonality equals every cross-height being zero',True)
    check('strongly regular parameters (126,45,12,18)',
          set(map(len,adj))=={45}
          and all(len(adj[i]&adj[j])==(12 if j in adj[i] else 18)
                  for i,j in combinations(range(126),2)))
    edges=[(i,j) for i in range(126) for j in adj[i] if i<j]
    planes=set()
    for i,j in edges:
        r,t=fv[disc(vertices[i])],fv[disc(vertices[j])]
        plane=tuple(sorted(tuple((a*x+b*y)%3 for x,y in zip(r,t))
                           for a,b in product(range(3),repeat=2)))
        assert all(fbil(v,v)!=0 for v in plane if any(v))
        planes.add(plane)
    check('2835 graph edges are distinct anisotropic glue planes',
          len(edges)==len(planes)==2835)

    frames=set();edge_frames={}
    for edge in edges:
        common=adj[edge[0]]&adj[edge[1]]
        components=[];pool=set(common)
        while pool:
            v=min(pool);component={v}|(adj[v]&common)
            assert len(component)==4 and all((component-{w})<=adj[w] for w in component)
            assert not any((adj[w]&common)-component for w in component)
            pool-=component;components.append(component)
        assert len(components)==3
        completions={tuple(sorted(set(edge)|c)) for c in components}
        edge_frames[edge]=completions;frames.update(completions)
    check('each edge has common-neighbor graph 3K4 and three six-frames',
          len(frames)==567 and all(len(x)==3 for x in edge_frames.values())
          and Counter(v for fr in frames for v in fr)=={i:27 for i in range(126)})
    # One integral frame verifies the determinant and actual binary glue code.
    fr=min(frames)
    frame=s.Matrix.hstack(*(s.Matrix(v) for i in fr
                           for v in [vertices[i],act(nn,vertices[i])]))
    a2=s.Matrix([[2,-1],[-1,2]])
    check('six orthogonal hexagons give A2(2)^6 of index 64',
          frame.T*gn*frame==s.diag(*([2*a2]*6)) and abs(frame.det())==64)
    fi=frame.inv()
    check('frame quotient is killed by two',all(x.q==1 for x in 2*fi))
    gens=[tuple(int(2*fi[i,j])%2 for i in range(12)) for j in range(12)]
    code={(0,)*12}
    for g in gens:code|={tuple((x+y)%2 for x,y in zip(c,g)) for c in list(code)}
    wordwt=lambda c:sum(bool(c[2*j] or c[2*j+1]) for j in range(6))
    check('actual index-64 glue has hexacode weight enumerator 1+45z4+18z6',
          len(code)==64 and Counter(map(wordwt,code))=={0:1,4:45,6:18})

    p0,p1,q0,q1=[tuple(int(x) for x in pq[:,j]) for j in range(4)]
    distinguished=tuple(sorted([index[hkey(p0)],index[hkey(q0)]]))
    hu=pq[:,0]+2*pq[:,1];hv=pq[:,2]+2*pq[:,3]
    check('the distinguished glue edge is precisely the M6 pair P,Q',
          distinguished in edge_frames and theta*hu/3==-pq[:,0]
          and theta*hv/3==pq[:,2] and nu*pq[:,0]==pq[:,1]
          and nu*pq[:,2]==-pq[:,2]-pq[:,3])
    common=adj[distinguished[0]]&adj[distinguished[1]]
    check('the twelve common hexagons are exactly the 72 minimal vectors of M3',
          len(common)==12 and
          {v for i in common for v in hexagons[vertices[i]]}
          =={v for v in short if not any(v[8:])})
    completions=sorted(edge_frames[distinguished])
    frame_perms=[]
    for name,g in [('C',cm),('R',rot),('I',inv)]:
        m=imat(g)
        perm={i:index[hkey(act(m,v))] for i,v in enumerate(vertices)}
        assert tuple(sorted(perm[i] for i in distinguished))==distinguished
        fp=tuple(completions.index(tuple(sorted(perm[i] for i in fr)))
                 for fr in completions)
        frame_perms.append(fp)
        print('three-frame action',name,fp,flush=True)
    group={(0,1,2)};todo=[(0,1,2)]
    while todo:
        x=todo.pop()
        for g in frame_perms:
            y=tuple(g[x[i]] for i in range(3))
            if y not in group:group.add(y);todo.append(y)
    print('geometric three-frame image order',len(group),flush=True)
    check('the geometric three-frame action is cyclic of order three',len(group)==3)
    b4=s.Matrix([[0,-1,-1,0],[1,0,0,-1],[-1,-1,0,1],[1,-1,-1,0]])
    c4=s.Matrix([[1,0,-1,0],[0,-1,0,1],[0,0,-1,0],[0,0,0,1]])
    # Only M3 vectors are acted upon here.  The identity block is padding,
    # not a proposed full Galois action on N.  The marked M6 edge is restored
    # as an unordered pair; its Galois invariance follows from the glue.
    gal_perms=[]
    for name,g4 in [('b',b4),('c',c4)]:
        g3=s.BlockMatrix([[g4,-g4],[s.zeros(4),-g4]]).as_explicit()
        m=imat(s.diag(g3,s.eye(4)))
        perm={i:index[hkey(act(m,vertices[i]))] for i in common}
        fp=tuple(completions.index(tuple(sorted(set(distinguished)|
                       {perm[i] for i in fr if i not in distinguished})))
                 for fr in completions)
        gal_perms.append(fp)
        print('three-frame arithmetic action',name,fp,flush=True)
    for g in gal_perms:
        assert all(g[g[i]]==i for i in range(3))
    allgroup={(0,1,2)};todo=[(0,1,2)]
    while todo:
        x=todo.pop()
        for g in frame_perms+gal_perms:
            y=tuple(g[x[i]] for i in range(3))
            if y not in allgroup:allgroup.add(y);todo.append(y)
    check('arithmetic conjugation adds the reflection, giving full S3 triality',
          len(allgroup)==6 and len(set(gal_perms))==1 and gal_perms[0]!=(0,1,2))
    explicit=[[(1,0,0,0),(0,1,0,0),(1,0,1,1),(0,-1,1,-1)],
              [(1,0,1,0),(1,0,0,1),(0,-1,1,0),(0,1,0,1)],
              [(1,-1,1,0),(1,1,0,1),(0,0,1,0),(0,0,0,1)]]
    natural=[]
    for row in explicit:
        natural.append(tuple(sorted(set(distinguished)|
                    {index[hkey(tuple(r)+(0,)*8)] for r in row})))
    check('three explicit D4 root frames in the T-basis',
          set(natural)==edge_frames[distinguished])
    natural_perms=[]
    for name,g in [('C',cm),('R',rot),('I',inv)]:
        m=imat(g)
        p=tuple(natural.index(tuple(sorted(index[hkey(act(m,vertices[i]))] for i in fr)))
                for fr in natural)
        natural_perms.append(p)
    for g4 in [b4,c4]:
        g3=s.BlockMatrix([[g4,-g4],[s.zeros(4),-g4]]).as_explicit()
        m=imat(s.diag(g3,s.eye(4)))
        p=tuple(natural.index(tuple(sorted(set(distinguished)|
                {index[hkey(act(m,vertices[i]))] for i in fr if i not in distinguished})))
                for fr in natural)
        natural_perms.append(p)
    check('table C,R=(132), iota=1, b,c=(23) in the stated frame ordering',
          natural_perms==[(2,0,1),(2,0,1),(0,1,2),(0,2,1),(0,2,1)])
    print('All',len(checks),'hexagon/frame certificate groups passed.',flush=True)
    return {'geometric_frame_group_order':len(group),'frame_permutations':frame_perms}


def verify_fermat_central_section_orbits(gn, pq):
    """Exact two-orbit certificate for the 32 shortest central sections.

    This uses the arithmetic b,c actions, not geometric base transformations.
    The statement about *every* section and every constant field is proved
    from the full Jacobian MW basis and the minimality theorem in the paper.
    """
    from itertools import product
    import sympy as sp

    b4 = sp.Matrix([[0,-1,-1,0], [1,0,0,-1],
                    [-1,-1,0,1], [1,-1,-1,0]])
    c4 = sp.Matrix([[1,0,-1,0], [0,-1,0,1],
                    [0,0,-1,0], [0,0,0,1]])
    block = lambda a: sp.BlockMatrix([[a, -a],
                                      [sp.zeros(4), -a]]).as_explicit()
    conjugation = sp.Matrix([[1,-1], [0,-1]])
    split = sp.Matrix.hstack(sp.eye(12)[:, :8], pq)
    b, c = [split*sp.diag(block(a), conjugation, conjugation)*split.inv()
            for a in (b4, c4)]
    ident = sp.eye(12)
    assert all(x.q == 1 for g in (b, c) for x in g)
    assert all(g.T*gn*g == gn and g*pq[:, 0] == pq[:, 0]
               and g*pq[:, 2] == pq[:, 2] for g in (b, c))
    assert b**8 == c**2 == ident and c*b*c == b**3
    group = [b**j*c**k for j, k in product(range(8), range(2))]
    assert len({tuple(g) for g in group}) == 16

    r0 = sp.Matrix([0,0,1,0,0,0,0,1,-1,-1,-1,0])
    u1 = sp.Matrix([0,-1,1,-1,-1,0,0,0,-1,0,0,1])
    orbits = [{tuple(g*v) for g in group} for v in (r0, u1)]
    assert all(len(orbit) == 16 for orbit in orbits)
    assert not orbits[0] & orbits[1]
    for orbit, expected in zip(orbits, [(1,2), (2,1)]):
        for vector in orbit:
            v = sp.Matrix(vector)
            assert (v.T*gn*v)[0] == 4
            pair = tuple((pq[:, j].T*gn*v)[0] for j in (0, 2))
            assert pair == expected and 4-sum(pair) == 1
    print('PASS: central shortest sections form two free SD16 orbits of size 16',
          flush=True)
    print('PASS: the two orbits have rational height-pair invariants (1,2) and (2,1)',
          flush=True)
    return set.union(*orbits)


def verify_fermat_neighbor_pencils(gm, n, pq, nu):
    from collections import Counter
    from fractions import Fraction
    from itertools import combinations, product
    from math import isqrt
    import sympy as sp

    checks = []

    def check(title, condition):
        assert condition, title
        checks.append(title)
        print('PASS', title, flush=True)

    def shell(gram, norm):
        """Enumerate every integer vector of exact norm, with rational bounds."""
        size = gram.rows
        lower, diag = gram.LDLdecomposition(hermitian=False)
        upper = [[Fraction(lower.T[i, j]) for j in range(size)]
                 for i in range(size)]
        diagonal = [Fraction(diag[i, i]) for i in range(size)]
        assert all(x > 0 for x in diagonal)
        coordinates = [0]*size
        result = []

        def visit(k, budget):
            if k < 0:
                if budget == 0:
                    result.append(tuple(coordinates))
                return
            center = sum(upper[k][j]*coordinates[j]
                         for j in range(k+1, size))
            radius_squared = budget/diagonal[k]
            bound = isqrt(radius_squared.numerator//radius_squared.denominator)+1
            floor = (-center).numerator//(-center).denominator
            for value in range(floor-bound, floor+bound+2):
                cost = diagonal[k]*(value+center)**2
                if cost <= budget:
                    coordinates[k] = value
                    visit(k-1, budget-cost)
            coordinates[k] = 0

        visit(size-1, Fraction(norm))
        return result

    gn = n.T*gm*n
    check('neighbor pencil: full MW and primitive N input dimensions',
          gm.shape == (16, 16) and n.shape == (16, 12)
          and gm.det() == 1296 and gn.det() == 729
          and nu.T*gn*nu == gn)
    p0, q0 = n*pq[:, 0], n*pq[:, 2]
    m = p0+q0
    check('orthogonal rational shortest sections and norm-eight sum',
          (p0.T*gm*p0)[0] == (q0.T*gm*q0)[0] == 4
          and (p0.T*gm*q0)[0] == 0 and (m.T*gm*m)[0] == 8)
    m_n = pq[:, 0]+pq[:, 2]
    check('central divisor primitive and geometric divisibility one',
          any(int(x) % 2 for x in m_n)
          and any(int(x) % 2 for x in gn*m_n))

    roots = shell(gm, 4)
    root_set = set(roots)
    check('complete rational LDL enumeration: 1848 old minimal sections',
          len(roots) == len(root_set) == 1848)
    paired_m = tuple(gm*m)
    pairing = lambda r: sum(a*b for a, b in zip(paired_m, r))
    distribution = Counter(map(pairing, roots))
    check('minimal-section height pairing distribution with P0+Q0',
          distribution == Counter({-4:22, -3:32, -2:256, -1:352,
                                   0:524, 1:352, 2:256, 3:32, 4:22}))
    complement = lambda r: tuple(a-b for a, b in zip(m, r))
    pairs = sorted({tuple(sorted((r, complement(r)))) for r in roots
                    if complement(r) in root_set})
    n_projection = n*(n.T*n).inv()*n.T
    in_n = lambda r: n_projection*sp.Matrix(r) == sp.Matrix(r)
    check('eleven decompositions: five in N and six outside N',
          len(pairs) == 11
          and sum(in_n(a) and in_n(b) for a, b in pairs) == 5
          and sum(not in_n(a) and not in_n(b) for a, b in pairs) == 6)
    r0 = sp.Matrix([0,0,1,0,0,0,0,1,0,0,0,0,-1,-1,-1,0])
    check('R=T3+T8-S1-S2-S3 is a new section defined over L',
          tuple(r0) in root_set and in_n(r0) and pairing(r0) == 3
          and sum(pairing(r) == 3 for r in roots) == 32)
    central_orbits = verify_fermat_central_section_orbits(gn, pq)
    check('two arithmetic orbits exhaust all old height-four central sections',
          {tuple(n*sp.Matrix(v)) for v in central_orbits}
          == {v for v in roots if pairing(v) == 3})

    explicit = [
        [(1,0,0,0), (0,1,0,0), (1,0,1,1), (0,-1,1,-1)],
        [(1,0,1,0), (1,0,0,1), (0,-1,1,0), (0,1,0,1)],
        [(1,-1,1,0), (1,1,0,1), (0,0,1,0), (0,0,0,1)],
    ]
    pencil_sets = []
    for row in explicit:
        reps = [sp.Matrix(v+(0,)*8) for v in row]+[pq[:, 0], pq[:, 2]]
        hexagons = [{tuple(sign*nu**j*v)
                     for sign, j in product([1, -1], range(3))} for v in reps]
        assert all(len(h) == 6 for h in hexagons)
        assert all((a.T*gn*b)[0] == 0
                   for a, b in combinations(reps, 2))
        pencil_sets.append({tuple(x+y for x, y in zip(a, b))
                           for h, k in combinations(hexagons, 2)
                           for a, b in product(h, k)})
    check('each distinguished frame gives 540 different fiber classes',
          all(len(ps) == 540 for ps in pencil_sets))
    common = set.intersection(*pencil_sets)
    check('three pairwise overlaps equal the common 108-pencil subset',
          len(common) == 108
          and all(a & b == common for a, b in combinations(pencil_sets, 2)))
    check('union of distinguished frame pencils has 1404 fiber classes',
          len(set.union(*pencil_sets)) == 1404
          and tuple(m_n) in common)

    s, t, X = sp.symbols('s t X')
    d = s**2+1
    ell = s**4+s**2+1
    h = s**8+s**6+s**4+s**2+1
    k = sp.expand(ell**2+(s**4+1)*d**2)
    line = (t*d**2+ell)*X+h-t*k
    c = s**4+1-t**2*d**2-2*t*ell
    q = t**2*k-2*t*h+s**4
    A = t**4+4*t**3-6*t**2+4*t+1
    B = 2*(t-1)*(t+1)**3
    check('P0 Q0 line and addition x-coordinate',
          sp.expand(d-ell*(-s**4)-h) == 0
          and sp.expand(d*s**6-ell*(-1)-h) == 0
          and k == 2*s**8+4*s**6+5*s**4+4*s**2+2)
    check('exact elimination factorization giving the quartic',
          sp.expand(d**2*(X**3+s**12+1)-line**2
                    -(d**2*X-k)*(X**2+c*X+q)) == 0)
    check('quadratic discriminant equals d^2 times the even quartic',
          sp.expand(c**2-4*q-d**2*(A*(s**4+1)+B*s**2)) == 0)
    check('Hodge form identity dX wedge ds/(2Y)=dt wedge ds/w',
          sp.expand(sp.diff(c, t)*X+sp.diff(q, t)+2*line) == 0)
    a, u, b = sp.symbols('a u b')
    f = (u**2-a**2)*s**2-2*a*u-b
    xx, yy = 2*a*u+b, 2*a*s*(u**2-a**2)
    check('Jacobian map over a^2=A, including the exact twist',
          sp.expand((u*s**2-a)**2-a**2*(s**4+1)-b*s**2-s**2*f) == 0
          and sp.expand(yy**2-xx*((xx-b)**2-4*a**4)
                        -4*a**2*(u**2-a**2)*f) == 0)
    gp = t**3-3*t**2+3*t+1
    gq = t**3+3*t**2-3*t+1
    g = t*gp*gq
    c4 = 16*(B**2+12*A**2)
    delta = 256*A**2*(B**2-4*A**2)**2
    check('factorization of the discriminant and twelve singular fibers',
          sp.expand(B-2*A+4*gp) == 0
          and sp.expand(B+2*A-4*t*gq) == 0
          and sp.expand(delta-2**16*A**2*g**2) == 0
          and sp.degree(A, t) == 4 and sp.degree(g, t) == 7)
    check('all finite bad fibers have ord(Delta)=2 and unit c4',
          sp.gcd(A, sp.diff(A, t)) == 1
          and sp.gcd(g, sp.diff(g, t)) == 1
          and sp.gcd(A, g) == 1 and sp.gcd(c4, A*g) == 1)
    check('fiber at infinity has ord(Delta)=2 and unit c4',
          sp.degree(delta, t) == 22 and sp.degree(c4, t) == 8
          and sp.Poly(c4, t).LC() == 256)

    ns_gram = sp.diag(sp.Matrix([[0, 1], [1, 0]]), -gm)
    section = lambda r: sp.Matrix([1, 1]+list(r))
    old_zero = sp.Matrix([1, -1]+[0]*16)
    fiber = sp.Matrix([2, 2]+list(m))
    new_zero = section(r0)
    components = [old_zero]
    for a, b in pairs:
        selected = [v for v in [a, b] if (sp.Matrix(v).T*gm*r0)[0] == 2]
        assert len(selected) == 1
        components.append(section(selected[0]))
    trivial = sp.Matrix.hstack(fiber, new_zero, *components)
    trivial_gram = trivial.T*ns_gram*trivial
    check('twelve nonidentity components and the exact trivial lattice',
          trivial_gram == sp.diag(sp.Matrix([[0, 1], [1, -2]]), -2*sp.eye(12)))
    projection = sp.eye(18)-trivial*trivial_gram.inv()*trivial.T*ns_gram
    eight = [(0,-1,1,-1,-1,0,0,0), (0,0,0,0,-1,1,-1,1),
             (1,-1,1,0,0,0,0,1), (1,0,1,0,0,1,0,1)]
    new_generators = [sp.Matrix(v+(0,)*4+(-1,0,0,1)) for v in eight]
    check('four explicit old shortest sections have new degree one',
          all(tuple(v) in root_set and in_n(v) and pairing(v) == 3
              for v in new_generators))
    height_columns = sp.Matrix.hstack(*(projection*section(v) for v in new_generators))
    height_gram = -height_columns.T*ns_gram*height_columns
    check('full new MW height lattice is (3/2) I4, determinant 81/16',
          height_gram == sp.Rational(3, 2)*sp.eye(4)
          and height_gram.det() == sp.Rational(1296*4**2, 2**12))
    invariant_basis = sp.Matrix.hstack(sp.eye(18)[:, :2],
                                     sp.Matrix([0, 0]+list(p0)),
                                     sp.Matrix([0, 0]+list(q0)))
    rational_degrees = fiber.T*ns_gram*invariant_basis
    check('Galois invariant NS has degree ideal 2 Z for the new pencil',
          rational_degrees == sp.Matrix([[2, 2, -4, -4]]))
    rational_vertical = sp.Matrix.hstack(fiber, section(p0), old_zero)
    check('rational vertical classes exhaust invariant D-perp: Jacobian Q-rank zero',
          rational_vertical.rank() == 3
          and fiber.T*ns_gram*rational_vertical == sp.zeros(1, 3)
          and invariant_basis.row_join(rational_vertical).rank() == 4)
    check('five rational closed bad places: exact Eisenstein translates',
          sp.expand(A.subs(t, t-1)) == t**4-12*t**2+24*t-12
          and sp.expand(gp.subs(t, t+1)) == t**3+2
          and sp.expand(gq.subs(t, t-1)) == t**3-6*t+6)
    aa, bb, ww = sp.symbols('aa bb ww')
    curve = ww**2-aa*(s**4+1)-bb*s**2
    xmap, ymap = aa*(s**2+s**-2)+bb, aa*ww*(s**4-1)/s**3
    map_residue = ymap**2-xmap*((xmap-bb)**2-4*aa**2)
    check('degree-four map to Jacobian satisfies the exact equation',
          sp.factor(map_residue-aa**2*(s**4-1)**2*curve/s**6) == 0)
    check('degree-four map relative differential factor is exactly two',
          sp.factor(sp.diff(xmap, s)*ww-2*ymap) == 0)
    verify_fermat_nikulin(gm, n, pq, roots, pairs, components, projection, new_generators)
    print(f'Fermat neighbor pencil: {len(checks)} certificate groups passed.', flush=True)
    return len(checks)




def verify_fermat_nikulin(gm, n, pq, roots, pairs, components,
                         projection, new_generators):
    from itertools import product
    import sympy as sp
    from sympy.matrices.normalforms import smith_normal_form

    checks = []

    def check(title, value):
        assert value, title
        checks.append(title)
        print('PASS', title, flush=True)

    t, s, w, u, v, x, aa, bb = sp.symbols('t s w u v x aa bb')
    A = t**4+4*t**3-6*t**2+4*t+1
    B = 2*(t-1)*(t+1)**3
    delta_e = 16*A**4*(B**2-4*A**2)
    c4_e = 16*(B**2-3*A**2)
    check('middle K3: four I4 and eight I1 with unit c4',
          sp.degree(delta_e, t) == 23 and sp.degree(c4_e, t) == 8
          and sp.degree(sp.gcd(c4_e, delta_e), t) == 0
          and sp.Poly(c4_e, t).LC() == 16)
    curve_f = w**2-aa*(s**4+1)-bb*s**2
    first_u, first_v = aa*s**2, aa*s*w
    check('first quotient equation and its involution',
          sp.expand(first_v**2-first_u*(first_u**2+bb*first_u+aa**2)
                    -aa**2*s**2*curve_f) == 0
          and first_u.subs(s, -s) == first_u
          and first_v.subs({s:-s, w:-w}, simultaneous=True) == first_v)
    second_x = u+bb+aa**2/u
    second_y = v*(1-aa**2/u**2)
    curve_e = v**2-u*(u**2+bb*u+aa**2)
    check('second quotient equation and translation by (0,0)',
          sp.factor(second_y**2-second_x*((second_x-bb)**2-4*aa**2)
                    -(1-aa**2/u**2)**2*curve_e) == 0
          and sp.factor(second_x.subs(u, aa**2/u)-second_x) == 0
          and sp.factor(second_y.subs({u:aa**2/u,v:-aa**2*v/u**2},
                                      simultaneous=True)-second_y) == 0)
    check('two relative differential factors are two and one',
          sp.factor(sp.diff(first_u, s)*w-2*first_v) == 0
          and sp.factor(sp.diff(second_x, u)*v-second_y) == 0)
    check('three fixed-node sets of the Klein four action',
          sp.expand(curve_f.subs({s:0,w:0})+aa) == 0
          and sp.expand(curve_f.subs({s:1,w:0})+2*aa+bb) == 0
          and sp.expand(curve_f.subs({s:sp.I,w:0})+2*aa-bb) == 0)
    check('middle nodal fixed points and absence of fourth roots of torsion',
          sp.expand((-bb/2)**2-aa**2-(bb**2-4*aa**2)/4) == 0
          and sp.degree(sp.gcd(B+2*A, sp.diff(B+2*A, t)), t) == 0
          and sp.degree(sp.gcd(B-2*A, sp.diff(B-2*A, t)), t) == 0)

    gn = n.T*gm*n
    split = sp.Matrix.hstack(sp.eye(12)[:, :8], pq)
    delta = split*sp.diag(-sp.eye(8), sp.eye(4))*split.inv()
    mn = pq[:, 0]+pq[:, 2]
    r0n = sp.Matrix([0,0,1,0,0,0,0,1,-1,-1,-1,0])
    tor1 = mn-delta*r0n
    tor3 = sp.Matrix([0,0,1,-1,0,0,1,0,-1,0,-1,-1])
    ns = sp.diag(sp.Matrix([[0,1],[1,0]]), -gm)

    def section(r):
        return sp.Matrix([1, (r.T*gm*r)[0]/2-1]+list(r))

    def bits(r):
        return tuple(int((section(r).T*ns*c)[0]) for c in components)

    t1bits, t3bits = bits(n*tor1), bits(n*tor3)
    check('two independent torsion sections reconstructed in the old NS',
          projection*section(n*tor1) == sp.zeros(18,1)
          and projection*section(n*tor3) == sp.zeros(18,1)
          and sum(t1bits) == sum(t3bits) == 8
          and t1bits != t3bits)
    places = [j for j in range(12) if t1bits[j]]
    allbits = [bits(r) for r in new_generators]+[t1bits,t3bits]
    matrix = sp.Matrix([[b[j] for b in allbits] for j in places])
    expected = sp.Matrix([[0,0,0,0,1,0],[1,1,1,1,1,0],
                          [0,0,0,0,1,1],[0,0,0,0,1,1],
                          [0,0,0,0,1,1],[1,1,1,1,1,0],
                          [1,1,1,1,1,0],[1,1,1,1,1,1]])
    check('exact eight-by-six isogeny descent matrix', matrix == expected)
    kernel = {a for a in product(range(2), repeat=6)
              if all(int(v) % 2 == 0 for v in matrix*sp.Matrix(a))}
    check('descent kernel is the even-sum free lattice with zero torsion',
          kernel == {a+(0,0) for a in product(range(2),repeat=4)
                     if sum(a) % 2 == 0})
    d4 = sp.Matrix([[1,-1,0,0],[0,1,-1,0],[0,0,1,-1],[0,0,1,1]]).T
    height = sp.Rational(3,4)*d4.T*d4
    check('full middle MW and NS determinants from the descent index',
          abs(d4.det()) == 2 and height.det() == sp.Rational(81,64)
          and height.det()*4**4/2**2 == 81)
    U = sp.Matrix([[0,1],[1,0]])
    tf, te = sp.diag(6*U,6*U), sp.diag(3*U,3*U)
    check('integral transcendental pullback images and indices',
          tf == 2*te and tf.det() == 1296 and te.det() == 81
          and (2*sp.eye(4)).T*te*(2*sp.eye(4)) == 2*tf
          and (2*sp.eye(4)).det() == 16)

    check('central involution fixed lattice has even m pairing',
          delta**2 == sp.eye(12) and delta*pq == pq
          and (delta-sp.eye(12)).rank() == 8
          and all(abs(v) == 1 for v in smith_normal_form(pq,domain=sp.ZZ).diagonal())
          and all(int(v) % 2 == 0 for v in mn.T*gn*pq))
    mul = lambda a,b: ((a[0]+3**a[1]*b[0]) % 8, (a[1]+b[1]) % 2)
    group = list(product(range(8),range(2)))
    involutions = {a for a in group if a != (0,0) and mul(a,a) == (0,0)}
    conjugates_c = {mul(mul((j,0),(0,1)),((-j)%8,0)) for j in range(8)}
    check('all SD16 involutions are b4 or conjugates of complex conjugation',
          involutions == {(4,0)} | conjugates_c
          and conjugates_c == {(2*j,1) for j in range(4)})
    check('real specialization giving the constant-field obstruction',
          A.subs(t,-1) == -12 and B.subs(t,-1) == 0
          and delta_e.subs(t,-1) != 0)
    verify_fermat_three_quotients(allbits,t1bits,t3bits)
    print(f'Fermat Nikulin and constant descent: {len(checks)} certificate groups passed.',
          flush=True)
    return len(checks)




def verify_fermat_three_quotients(allbits, t1bits, t3bits):
    """All three quotient lattices; square classes retain their torsion columns."""
    from itertools import combinations, product
    from collections import Counter
    import sympy as sp
    from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

    checks = []
    def check(title, condition):
        assert condition, title
        checks.append(title)
        print('PASS', title, flush=True)

    t, ss, w, u, v, a, b, x = sp.symbols('t s w u v a b x')
    A = t**4+4*t**3-6*t**2+4*t+1
    B = 2*(t-1)*(t+1)**3
    rp, rm = b+2*a, b-2*a
    cf = w**2-a*(ss**4+1)-b*ss**2
    for eps in [1,-1]:
        uu, vv = ss+eps/ss, w*(ss**2-eps)/ss**2
        target = vv**2-(uu**2-4*eps)*(a*uu**2+b-2*eps*a)
        check('remaining quotient equation, sign '+str(eps),
              sp.factor(target-(ss**2-eps)**2*cf/ss**4) == 0)
        xmap, ymap = a*u**2+b-2*eps*a, a*u*v
        cq = v**2-(u**2-4*eps)*(a*u**2+b-2*eps*a)
        check('quotient factors the degree-four map, sign '+str(eps),
              sp.factor(ymap**2-xmap*(xmap-rp)*(xmap-rm)-a**2*u**2*cq) == 0
              and sp.factor(sp.diff(uu,ss)*w-vv) == 0
              and sp.diff(xmap,u) == 2*a*u)
    r = sp.symbols('r')
    check('rational Mobius quotient giving the second Weierstrass model',
          sp.expand(a*((1+r)**4+(1-r)**4)+b*(1-r**2)**2
                    -rp*(r**4+1)-(12*a-2*b)*r**2) == 0)
    check('base inversion and the Q(i) conjugacy of the two quotients',
          sp.expand(t**4*A.subs(t,1/t)-A) == 0
          and sp.expand(t**4*B.subs(t,1/t)+B) == 0
          and sp.expand(((-u**2)+4)*(-a*u**2-b+2*a)
                        -(u**2-4)*(a*u**2+b-2*a)) == 0)
    check('third quotient has no real point at t=-1 and splits over Q(i)',
          A.subs(t,-1) == -12 and B.subs(t,-1) == 0
          and sp.expand((u**2+4)*(-12*u**2-24)
                        +12*(u**2+4)*(u**2+2)) == 0
          and ((u**2+4)*(a*u**2+rp)).subs(u,2*sp.I) == 0)

    for idx, aa, bb in [(2,12*A-2*B,(B+2*A)**2),
                         (3,-12*A-2*B,(B-2*A)**2)]:
        delta = sp.expand(16*bb**2*(aa**2-4*bb))
        c4 = sp.expand(16*(aa**2-3*bb))
        check('Jacobian '+str(idx)+': four I4 and eight I1, torsion exactly two',
              sp.degree(sp.gcd(delta,c4),t) == 0
              and (sp.degree(delta,t),sp.degree(c4,t)) == ((23,8) if idx==2 else (20,8))
              and sp.degree(sp.gcd(A,sp.diff(A,t)),t) == 0)

    t2bits = tuple((a+b)%2 for a,b in zip(t1bits,t3bits))
    projected = {a for a in product(range(2),repeat=4) if len(set(a))==1}
    for idx,tb,extra in [(2,t2bits,(0,1)),(3,t3bits,(1,1))]:
        matrix = sp.Matrix([[b[j] for b in allbits] for j in range(12) if tb[j]])
        kernel = {z for z in product(range(2),repeat=6)
                  if all(int(a)%2==0 for a in matrix*sp.Matrix(z))}
        check('complete descent kernel for quotient '+str(idx),
              kernel == {(0,0,0,0,0,0),(1,1,1,1)+extra}
              and {z[:4] for z in kernel} == projected)
    p = sp.Matrix.hstack(sp.ones(4,1),2*sp.eye(4)[:,1:])
    hp = sp.Rational(3,4)*p.T*p
    check('saturated MW lattice P with index eight and discriminant 81/4',
          abs(p.det()) == 8 and hp.det() == sp.Rational(81,4)
          and hp.det()*4**4/2**2 == 1296)
    similitude = sp.diag(sp.Matrix([[1,1],[1,-1]]),sp.Matrix([[1,1],[1,-1]]))
    d4 = sp.Matrix([[1,-1,0,0],[0,1,-1,0],[0,0,1,-1],[0,0,1,1]]).T
    change=p.inv()*similitude*d4
    check('P is isometric to D4 scaled by two',
          similitude.T*similitude == 2*sp.eye(4)
          and all(x.q==1 for x in change) and abs(change.det())==1)

    # Frame after adding the dual-isogeny sections, the torsion, and a half-sum.
    # At the four I4 fibers, all four dual sections meet component 2 at just
    # the final fiber; endpoint orientations make the half-sum meet component 1.
    a3 = sp.Matrix([[2,-1,0],[-1,2,-1],[0,-1,2]])
    fundamental = a3.inv()
    ambient = sp.diag(*([-a3]*4),-3*sp.eye(4))
    cols = list(sp.eye(16).columnspace())[:12]
    for j in range(4):
        point = sp.zeros(16,1); point[12+j] = 1
        point[9:12,0] = -fundamental[:,1]
        cols.append(point)
    tor, half = sp.zeros(16,1),sp.zeros(16,1)
    half[12:16,0] = sp.ones(4,1)/2
    for j in range(4):
        tor[3*j:3*j+3,0] = -fundamental[:,1]
        half[3*j:3*j+3,0] = -fundamental[:,0]
    cols += [tor,half]
    basis = hermite_normal_form((4*sp.Matrix.hstack(*cols)).applyfunc(int))/4
    gram = basis.T*ambient*basis
    sn = [abs(v) for v in smith_normal_form(gram,domain=sp.ZZ).diagonal()]
    check('full integral even frame and discriminant group',
          all(v.q==1 for v in gram) and all(v%2==0 for v in gram.diagonal())
          and gram.det()==1296 and sn == [1]*12+[3,3,12,12])
    residue = lambda v: tuple(x%1 for x in v)
    dual=gram.inv()
    group={residue(sp.zeros(16,1)):sp.zeros(16,1)}
    for gen in [3*dual[:,j] for j in range(16)]:
        for val in list(group.values()):
            for k in range(4):
                vv=val+k*gen;group.setdefault(residue(vv),vv)
    check('binary discriminant form: no isotropic element of order four',
          len(group)==16 and not any(any(x%1 for x in 2*val)
                and (val.T*gram*val)[0]%2==0 for val in group.values()))
    pairs=[(v1,v2) for v1 in group.values() for v2 in group.values()
           if (v1.T*gram*v1)[0]%2==sp.Rational(3,2)
           and (v2.T*gram*v2)[0]%2==sp.Rational(3,2)
           and (v1.T*gram*v2)[0]%1==sp.Rational(3,4)
           and len({residue(i*v1+j*v2) for i,j in product(range(4),repeat=2)})==16]
    check('explicit finite quadratic form -(a^2+ab+b^2)/2',bool(pairs))

    U=sp.Matrix([[0,1],[1,0]]);g=sp.diag(U,U)
    vectors=[v for v in product(range(2),repeat=4) if any(v)]
    planes={frozenset([(0,)*4,v1,v2,tuple(a^b for a,b in zip(v1,v2))])
            for v1,v2 in combinations(vectors,2)}
    census=Counter();admissible=[]
    for plane in planes:
        v1,v2=list(plane-{(0,)*4})[:2]
        lattice=hermite_normal_form(sp.Matrix.hstack(2*sp.eye(4),sp.Matrix(v1),sp.Matrix(v2)))
        qgram=lattice.T*g*lattice
        invariant=tuple(abs(x) for x in smith_normal_form(qgram,domain=sp.ZZ).diagonal())
        anis=sum((sp.Matrix(v).T*g*sp.Matrix(v))[0]/2%2==1 for v in plane)
        census[(invariant,anis)]+=1
        if invariant!=(1,1,4,4):continue
        inv=qgram.inv();elts={residue(sp.zeros(4,1)):sp.zeros(4,1)}
        for gen in inv.columnspace():
            for val in list(elts.values()):
                for k in range(4):
                    vv=val+k*gen;elts.setdefault(residue(vv),vv)
        if not any(any(x%1 for x in 2*val) and (val.T*qgram*val)[0]%2==0
                   for val in elts.values()):admissible.append(plane)
    check('all 35 binary planes leave exactly the two anisotropic planes',
          census=={((1,1,4,4),1):18,((1,1,4,4),3):2,
                   ((2,2,2,2),0):6,((2,2,2,2),2):9}
          and len(admissible)==2)
    bmat=sp.Matrix.hstack(sp.Matrix([1,1,0,0]),sp.Matrix([1,0,1,1]),
                         sp.Matrix([2,0,0,0]),sp.Matrix([0,0,2,0]))
    ell=sp.Matrix([[2,1,2,0],[1,2,0,2],[2,0,0,0],[0,2,0,0]])
    swap=sp.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
    check('full transcendental lattice and the index-four pullback',
          bmat.T*g*bmat==ell and abs(bmat.det())==4
          and (3*ell).det()==1296 and swap.T*g*swap==g
          and {tuple(int(x)%2 for x in swap*sp.Matrix(v)) for v in admissible[0]}
              ==set(admissible[1])
          and bmat.T*(6*g)*bmat==2*(3*ell))
    print(f'Fermat three quotient comparison: {len(checks)} certificate groups passed.',flush=True)
    return len(checks)


def verify_fermat_extension_groups():
    from collections import Counter
    from fractions import Fraction
    from functools import reduce
    from itertools import product
    from math import gcd, isqrt
    import sympy as s
    from sympy.combinatorics import Permutation, PermutationGroup
    from sympy.matrices.normalforms import smith_normal_form


    def main():
        checks = []
        def check(title, condition):
            assert condition, title
            checks.append(title)
            print('PASS', title, flush=True)
        def integral(a):
            return all(x.q == 1 for x in a)
        def residue(a, p=3):
            return tuple(int(x) % p for x in a)
        def primitive(a):
            d = smith_normal_form(a, domain=s.ZZ)
            return all(abs(d[j, j]) == 1 for j in range(a.cols))

        # Existing full MW basis B=(T_1,...,T_8,A,R_1^+,W,R_1^-,S_1,...,S_4).
        a2 = s.Matrix([[2, -1], [-1, 2]])
        d4 = s.Matrix([[2, 0, -1, -1], [0, 2, 1, -1],
                       [-1, 1, 2, 0], [-1, -1, 0, 2]])
        g3 = s.kronecker_product(a2, d4)
        frame_gram = s.diag(2*a2, 2*a2, 2*a2, 2*a2)
        i8 = s.eye(8)
        ca = s.Matrix([-1, -2, 0, 0, 1, 2, -1, -2])/3
        cb = s.Matrix([0, 0, -1, -2, 1, 2, 1, 2])/3
        ec = s.Matrix.hstack(i8[:, :4], ca, i8[:, 5],
                             cb-ca-i8[:, 6]-i8[:, 7], i8[:, 7])
        ge = ec.T*frame_gram*ec
        q = s.Matrix([[0, -1, 1, -1], [0, 1, -1, 1], [1, -1, 1, 0],
                      [-1, 1, -1, 0], [-1, 0, 1, 0], [1, 0, -1, 0],
                      [0, -1, 0, 1], [0, 1, 0, -1]])
        p = s.zeros(16)
        p[:8, :8] = i8
        p[12:16, 8:12] = s.eye(4)
        p[:8, 12:16] = q/2
        p[8:12, 12:16] = -s.eye(4)/2
        gm = p.T*s.diag(g3, ge)*p
        n = s.eye(16)[:, list(range(8))+list(range(12, 16))]
        gn = n.T*gm*n
        c = p.inv()*s.diag(i8, ec.inv())[:, 12:16]
        gc = s.diag(2*a2, 2*a2)
        split = n.row_join(c)
        split_inv = split.inv()
        check('primitive N and C=A2(2)^2, orthogonality and index nine',
              integral(gm) and gm.det() == 1296 and gn.det() == 729
              and integral(c) and primitive(n) and primitive(c)
              and n.T*gm*c == s.zeros(12, 4) and c.T*gm*c == gc
              and abs(split.det()) == 9)
        check('full MW discriminant group (Z/6)^4',
              sorted(abs(x) for x in smith_normal_form(gm, domain=s.ZZ).diagonal())
              == [1]*12+[6]*4)

        # The two graph generators are -u+d-e and -v+d+e.
        pq = s.Matrix.vstack(q, -2*s.eye(4))
        h_u, h_v = pq[:, 0]+2*pq[:, 1], pq[:, 2]+2*pq[:, 3]
        h_d, h_e = s.Matrix([1, 2, 0, 0]), s.Matrix([0, 0, 1, 2])
        glue_a = s.Matrix.vstack(-h_u/3, (h_d-h_e)/3)
        glue_b = s.Matrix.vstack(-h_v/3, (h_d+h_e)/3)
        a_in_m = s.eye(16)[:, 8]
        b_in_m = s.eye(16)[:, 10]+a_in_m+c[:, 2]+c[:, 3]
        check('two explicit ternary graph generators recover A and B',
              split*glue_a == a_in_m and split*glue_b == b_in_m
              and integral(b_in_m)
              and (s.Matrix.hstack(h_u, h_v).T*gn*s.Matrix.hstack(h_u, h_v))/9
              == s.Rational(4, 3)*s.eye(2))
        plane = {residue(a*h_u+b*h_v) for a, b in product(range(3), repeat=2)}
        phi = s.Matrix([[-1, -1], [1, -1]])
        check('anisotropic ternary glue plane and anti-isometry',
              len(plane) == 9 and residue(phi.T*phi) == residue(-s.eye(2))
              and all(((4*(a*a+b*b)) % 6) != 0
                      for a, b in product(range(3), repeat=2) if a or b))

        # Existing geometric generators in the twelve-element section basis of N.
        ident = s.eye(12)
        e = list(ident.columnspace())
        cm = s.zeros(12)
        for j, k in [(0, 2), (1, 3), (4, 6), (5, 7), (8, 9), (10, 11)]:
            cm[:, j], cm[:, k] = -e[k], e[j]+e[k]
        rot = s.Matrix.hstack(-e[3]-e[7], e[2]+e[6], e[1]+e[3]+e[5]+e[7],
            -e[0]-e[2]-e[4]-e[6], e[3], -e[2], -e[1]-e[3], e[0]+e[2],
            e[1]+e[5]+e[7]-e[8]-e[9], e[3]-e[5]+e[8],
            e[0]+e[2]+e[4]-e[10], -e[0]+e[6]-e[11])
        inv = ident.copy()
        for j in range(4):
            inv[:, j+4] = -e[j]-e[j+4]
        for j, k in [(8, 10), (9, 11), (10, 8), (11, 9)]:
            inv[:, j] = e[k]
        uct = s.Matrix.hstack(e[0], -e[1], -e[3]-e[8]-e[10], e[4], -e[5],
            -e[7]+e[8]+e[9]-e[11], -e[2], -e[5]-e[10],
            e[1]+e[5]-e[8], -e[6], e[1]+e[5]-e[11], -e[1]+e[8]+e[9])
        acat = ident.copy()
        acat[:, 2] = -e[2]+e[6]+e[7]+e[8]
        acat[:, 5] = -e[5]+e[9]+e[10]+e[11]
        alpha = uct*acat*uct.inv()
        nu = (cm*rot**2)**2
        verify_fermat_neighbor_pencils(gm, n, pq, nu)
        theta = ident+2*nu
        gens = [cm, rot, inv, alpha]
        check('four previously established isometries and norm-three duality',
              all(integral(g) and g.T*gn*g == gn for g in gens)
              and nu**2+nu+ident == s.zeros(12)
              and theta.T*gn*theta == 3*gn
              and integral(theta*gn.inv()) and abs((theta*gn.inv()).det()) == 1)
        alpha_hu = s.Matrix([-2, 1, 0, -1, -1, -1, 0, -2, -1, -2, -1, -2])
        check('explicit obstruction: alpha does not preserve the glue plane',
              alpha*h_u == alpha_hu and h_u[0]+h_u[1] == h_v[0]+h_v[1] == 0
              and (alpha_hu[0]+alpha_hu[1]) % 3 != 0
              and residue(alpha*h_u) not in plane)

        # A_N=F_3^6, using the dual basis entries 1,2,3,4,9,11.
        cols = [0, 1, 2, 3, 8, 10]
        dual3 = 3*gn.inv()[:, cols]
        vectors = {residue(dual3*s.Matrix(z)): z for z in product(range(3), repeat=6)}
        finite_b = s.Matrix([[1, 1, 2, 0, 1, 2], [1, 1, 1, 2, 2, 1],
            [2, 1, 1, 1, 2, 1], [0, 2, 1, 1, 1, 2],
            [1, 2, 2, 1, 1, 0], [2, 1, 1, 2, 0, 1]])
        witt = s.Matrix([[0, 0, 2, 1, 0, 1], [0, 0, 0, 1, 1, 2],
            [0, 0, 2, 1, 0, 0], [0, 0, 0, 0, 1, 2],
            [1, 0, 0, 1, 0, 2], [0, 1, 0, 2, 0, 1]])
        hyp = s.Matrix([[0, 1], [1, 0]])
        witt_gram = s.diag(s.eye(2), hyp, hyp)
        check('ternary discriminant form I2 plus H plus H and the marked plane',
              len(vectors) == 729 and integral(dual3)
              and residue(dual3.T*gn*dual3/3) == residue(finite_b)
              and residue(witt.T*finite_b*witt) == residue(witt_gram)
              and int(witt.det()) % 3 != 0
              and residue(h_u) == residue(dual3[:, 4])
              and residue(h_v) == residue(dual3[:, 5])
              and all(int(x) % 3 == 0 for x in (nu-ident)*dual3))

        roots = sorted(vectors)
        index = {v: j for j, v in enumerate(roots)}
        perms = [Permutation([index[residue(g*s.Matrix(v))] for v in roots]) for g in gens]
        finite_group = PermutationGroup(perms)
        check('exact discriminant image has order 26127360', finite_group.order() == 26127360)
        check('known full O(K12) order leaves exactly the cubic kernel',
              78382080 // finite_group.order() == 3 and nu**3 == ident and nu != ident)
        plane_indices = tuple(sorted(index[v] for v in plane))
        orbit = {plane_indices}
        todo = [plane_indices]
        while todo:
            item = todo.pop()
            for g in perms:
                nxt = tuple(sorted(g(j) for j in item))
                if nxt not in orbit:
                    orbit.add(nxt)
                    todo.append(nxt)
        check('2835 glue planes, stabilizer 9216 and inverse image 27648',
              len(orbit) == 2835 and finite_group.order()//len(orbit) == 9216
              and 78382080//len(orbit) == 27648)

        # Counts of orthogonal bases, independently determining finite O-group orders.
        def iso_counts(mat, first_hyperbolic_index, prime=3):
            pool = list(product(range(prime), repeat=mat.rows))
            def bil(x, y):
                return int((s.Matrix(x).T*mat*s.Matrix(y))[0]) % prime
            inv2 = pow(2, -1, prime)
            qf = lambda x: inv2*bil(x, x) % prime
            isotropic = [x for x in pool if any(x) and qf(x) == 0]
            first = tuple(int(j == first_hyperbolic_index) for j in range(mat.rows))
            partners = [x for x in pool if qf(x) == 0 and bil(first, x) == 1]
            return len(isotropic), len(partners)
        check('orthogonal-basis counts in minus six, minus four and plus four',
              iso_counts(witt_gram, 2) == (224, 81)
              and iso_counts(s.diag(s.eye(2), hyp), 2) == (20, 9)
              and iso_counts(s.diag(hyp, hyp), 0) == (32, 9)
              and 224*81*20*9*8 == 26127360 and 32*9*4 == 1152)
        binary = list(product(range(2), repeat=4))
        q2 = lambda x: (x[0]*x[1]+x[2]*x[3]) % 2
        check('binary split four-space has orthogonal group of order 72',
              sum(any(x) and q2(x) == 0 for x in binary) == 9
              and sum(q2(x) == 0 and x[1] == 1 for x in binary) == 4
              and 9*4*2 == 72)

        # All O(C), with the kernels on its two primary discriminant parts.
        r2 = s.Matrix([[0, -1], [1, -1]])
        reflection = s.Matrix([[-1, 1], [0, 1]])
        swap = s.BlockMatrix([[s.zeros(2), s.eye(2)], [s.eye(2), s.zeros(2)]]).as_explicit()
        cgens = [s.diag(r2, s.eye(2)), s.diag(reflection, s.eye(2)),
                 s.diag(-s.eye(2), s.eye(2)), swap]
        orth_c = {tuple(s.eye(4)): s.eye(4)}
        todo = [s.eye(4)]
        while todo:
            item = todo.pop()
            for g in cgens:
                nxt = g*item
                if tuple(nxt) not in orth_c:
                    orth_c[tuple(nxt)] = nxt
                    todo.append(nxt)
        cdisc3 = s.Matrix.hstack(h_d, h_e)
        kernel2 = [g for g in orth_c.values() if not any(residue(g-s.eye(4), 2))]
        kernel3 = [g for g in orth_c.values() if not any(residue((g-s.eye(4))*cdisc3))]
        check('complement O(C) order 288; ternary kernel 36, binary kernel 4',
              len(orth_c) == 288 and all(g.T*gc*g == gc for g in orth_c.values())
              and len(kernel2) == 4 and len(kernel3) == 36)
        check('gluing counts: full O(M), full discriminant image, kernel twelve',
              27648*36 == 995328 and 72*1152 == 82944
              and 995328//82944 == 3*len(kernel2) == 12)

        # Geometric lifts on C are read directly from R_i^+ and R_i^-.
        cc = s.diag(-r2, -r2)
        rc = s.BlockMatrix([[s.zeros(2), -r2], [-r2, s.zeros(2)]]).as_explicit()
        ic = s.diag(s.eye(2), -s.eye(2))
        mgens = [split*s.diag(g, h)*split_inv for g, h in zip(gens[:3], [cc, rc, ic])]
        cm_m, rot_m, inv_m = mgens
        check('three geometric lifts preserve the full integral MW lattice',
              all(integral(g) and g.T*gm*g == gm for g in mgens)
              and cm_m**6 == rot_m**12 == inv_m**2 == s.eye(16))
        gm_inv = gm.inv()
        stable = lambda g: integral((g-s.eye(16))*gm_inv)
        gamma_m, j_m = cm_m*rot_m**2, rot_m**6*inv_m
        symplectic = {tuple(gamma_m**a*j_m**b) for a, b in product(range(6), range(2))}
        check('geometric symplectic D12 is the entire discriminant kernel',
              len(symplectic) == 12 and gamma_m**6 == j_m**2 == s.eye(16)
              and j_m*gamma_m*j_m == gamma_m.inv()
              and stable(gamma_m) and stable(j_m))
        check('geometric group is inverse image of the cyclic order-twelve discriminant subgroup',
              next(k for k in range(1, 13) if stable(rot_m**k)) == 12
              and stable(cm_m*rot_m**2) and stable(inv_m*rot_m**-6)
              and 12*12 == 144)

        # Complete exact norm <=4 enumeration, supplementary to the written argument
        # using min(N^dual)=4/3. No list of short vectors is retained on disk.
        lower, diag = gm.LDLdecomposition(hermitian=False)
        upper = [[Fraction(lower.T[j, k]) for k in range(16)] for j in range(16)]
        diagonal = [Fraction(diag[j, j]) for j in range(16)]
        coordinate = [0]*16
        short = []
        def enumerate_short(k, budget):
            if k < 0:
                if any(coordinate):
                    short.append((tuple(coordinate), 4-budget))
                return
            center = sum(upper[k][j]*coordinate[j] for j in range(k+1, 16))
            radius2 = budget/diagonal[k]
            bound = isqrt(radius2.numerator//radius2.denominator)+1
            floor = (-center).numerator//(-center).denominator
            for value in range(floor-bound, floor+bound+2):
                cost = diagonal[k]*(value+center)**2
                if cost <= budget:
                    coordinate[k] = value
                    enumerate_short(k-1, budget-cost)
            coordinate[k] = 0
        enumerate_short(15, Fraction(4))
        special = [v for v, norm in short
                   if reduce(gcd, [abs(int(x)) for x in gm*s.Matrix(v)]) % 2 == 0]
        check('all 1848 minimal vectors; twelve with even pairing span C',
              Counter(norm for v, norm in short) == {Fraction(4): 1848}
              and len(special) == 12
              and all(n.T*gm*s.Matrix(v) == s.zeros(12, 1) for v in special)
              and all(tuple(c[:, j]) in special for j in range(4)))
        print('All', len(checks), 'Fermat extension/discriminant certificate groups passed.')
        print('Group completeness and the NS nonextension are proved in the TeX.')
        verify_fermat_hexagon_geometry(gn, nu, theta, cm, rot, inv, pq)


    main()


verify_fermat_extension_groups()
