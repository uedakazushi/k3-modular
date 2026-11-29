#!/usr/bin/env python3
"""Exact checks for the consolidated Shiga sections (SymPy, characteristic zero).

These check polynomial identities and explicitly stated specializations.  They do
not certify a period map, generic Picard lattice, irreducibility of residual
resultants, a modular-form ring, or a global compactification.
"""
import sympy as S


def zero(expr):
    assert S.cancel(S.expand(expr)) == 0


def coeff(expr, x, k):
    return S.expand(expr).coeff(x, k)


def check_transitions():
    x, u, a = S.symbols("x u a", nonzero=True)
    tt = {k: S.Symbol(f"t{k}") for k in [4, 10, 12, 16, 18, 22, 24, 28, 30, 36, 42]}
    At = a*u**5 + sum(tt[28-6*i]*u**i for i in range(5))
    Bt = u**7 + sum(tt[42-6*j]*u**j for j in range(6))
    h = tt[4]/5
    As = S.expand(a**4*At.subs(u, (x-h)/a))
    Bs = S.expand(a**6*Bt.subs(u, (x-h)/a))
    zero(coeff(As, x, 5)-1)
    zero(coeff(As, x, 4))
    ss = {20-4*i: coeff(As, x, i) for i in range(4)}
    ss.update({30-4*j: coeff(Bs, x, j) for j in range(8)})
    zero(ss[2]-1/a)
    zero(ss[6]+7*tt[4]/(5*a))
    ai = 1/ss[2]
    hi = -ss[6]/(7*ss[2])
    zero(ai-a)
    zero(hi-h)
    zero(ai**-4*As.subs(x, ai*u+hi)-At)
    zero(ai**-6*Bs.subs(x, ai*u+hi)-Bt)
    zero(tt[12]-(ss[2]*ss[10]-3*ss[6]**2/7))

    s = {k: S.Symbol(f"s{k}") for k in [2,6,8,10,12,14,16,18,20,22,26,30]}
    As0 = u**5 + sum(s[20-4*i]*u**i for i in range(4))
    Bs0 = a**2*u**8 + sum(s[30-4*j]*u**j for j in range(8))
    h = s[2]/(8*a)
    Ar = S.expand(a**4*As0.subs(u, (x-h)/a))
    Br = S.expand(a**6*Bs0.subs(u, (x-h)/a))
    zero(coeff(Br, x, 8)-1)
    zero(coeff(Br, x, 7))
    r = {16-3*i: coeff(Ar, x, i) for i in range(6)}
    r.update({24-3*j: coeff(Br, x, j) for j in range(7)})
    zero(r[1]-1/a)
    zero(r[4]+5*s[2]/(8*a**2))
    ai = 1/r[1]
    hi = -r[4]/(5*r[1])
    zero(ai-a)
    zero(hi-h)
    zero(ai**-4*Ar.subs(x, ai*u+hi)-As0)
    zero(ai**-6*Br.subs(x, ai*u+hi)-Bs0)
    s14 = (125*r[1]**4*r[12] + 14*r[4]**4 + 75*r[1]**2*r[4]**2*r[6]
           - 125*r[1]**3*r[4]*r[9])/(125*r[1]**2)
    zero(s14-s[14])
    # Relative two-form du wedge dy_old/(2 z_old) is unchanged.
    zero((1/a)*(1/a**2)/(1/a**3)-1)
    print("E12/E13 and E13/E14: all forward/inverse coefficients and residue factors verified")


def check_weierstrass():
    x,y,z,Y,Z,a,b = S.symbols("x y z Y Z a b")
    bb = S.symbols("b0:4")
    cc = S.symbols("c0:5")
    B = sum(bb[i]*x**i for i in range(4))
    C = x**5 + sum(cc[i]*x**i for i in range(5))
    fz = z**2 + x*y**3 + a*y**2+B*y+C
    Az = x*B-a**2/3
    Gz = x**2*C-a*x*B/3+2*a**3/27
    zero(x**2*fz.subs({y:(Y-a/3)/x,z:Z/x})-(Z**2+Y**3+Az*Y+Gz))
    Dz = S.Poly(4*Az**3+27*Gz**2,x)
    assert Dz.degree()==14
    for k in range(2): zero(Dz.nth(k))
    zero(Dz.nth(2)-a**2*(4*a*cc[0]-bb[0]**2))
    Dz0 = S.Poly(Dz.as_expr().subs(a,0),x)
    assert min(m[0][0] for m in Dz0.terms())==3

    qb = S.symbols("q0:3")
    qc = S.symbols("p0:4")
    B = sum(qb[i]*x**i for i in range(3))
    C = x**4+sum(qc[i]*x**i for i in range(4))
    fq = x*z**2+y**3+(B+a*z)*y+C+b*z
    Aq = x**2*B-a*b*x/2-a**4/48
    Gq = x**3*C-b**2*x**2/4+a**2*x**2*B/12-a**3*b*x/24-a**6/864
    ys = (Y+a**2/12)/x
    zs = Z/x**2-(a*ys+b)/(2*x)
    zero(x**3*fq.subs({y:ys,z:zs})-(Z**2+Y**3+Aq*Y+Gq))
    Dq = S.Poly(4*Aq**3+27*Gq**2,x)
    assert Dq.degree()==14
    for k in range(3): zero(Dq.nth(k))
    zero(Dq.nth(3)-a**3*(-a**3*qc[0]+a**2*b*qb[0]+b**3)/16)
    Dq0 = S.Poly(Dq.as_expr().subs(a,0),x)
    assert min(m[0][0] for m in Dq0.terms())==4

    # One-parameter specializations confirm (but do not replace the generic
    # local-root argument for) valuations 3 and 8 of the resultants.
    rz = S.Poly(S.resultant(Az.subs(dict(zip(bb,[2,3,5,7]))),
                           Gz.subs(dict(zip(bb,[2,3,5,7]))).subs(dict(zip(cc,[11,13,17,19,23]))),x),a)
    assert min(m[0][0] for m in rz.terms())==3
    subq = {**dict(zip(qb,[2,3,5])),**dict(zip(qc,[7,11,13,17])),b:19}
    rq = S.Poly(S.resultant(Aq.subs(subq),Gq.subs(subq),x),a)
    assert min(m[0][0] for m in rq.terms())==8
    print("Z11/Q10: Weierstrass identities, discriminant orders, specialized resultant orders verified")


def check_point_model():
    x,a,c,d,e = S.symbols("x a c d e")
    F = a*x**4+x**3+c*x**2+d*x+e
    depressed = S.expand(F.subs(x,x-1/(4*a))/a)
    expected = (x**4+(8*a*c-3)*x**2/(8*a**2)
                +(8*a**2*d-4*a*c+1)*x/(8*a**3)
                +(256*a**3*e-64*a**2*d+16*a*c-3)/(256*a**4))
    zero(depressed-expected)
    assert [S.limit((4*a)**k*coeff(depressed,x,4-k),a,0) for k in [2,3,4]]==[-6,8,-3]
    zero((x-1)**3*(x+3)-(x**4-6*x**2+8*x-3))
    disc = S.discriminant(x**4+c*x**2+d*x+e,x)
    delta = 256*e**3-128*c**2*e**2+144*c*d**2*e-27*d**4+16*c**4*e-4*c**3*d**2
    zero(disc-delta)
    q,u = S.symbols("q u")
    local = S.Poly(S.expand(delta.subs({c:-2,e:1+u})),d)
    assert all(m[0][0] % 2 == 0 for m in local.terms())
    coarse = sum(cc*q**(m[0]//2) for m,cc in local.terms())
    zero(coarse-(256*u**2+256*u**3-256*q-288*u*q-27*q**2))
    assert S.diff(coarse,q).subs({q:0,u:0})==-256
    # The six A3 reflection lines have four triple points and three double points.
    import itertools
    V = S.Matrix([[1,0,0],[0,1,0],[0,0,1],[-1,-1,-1]])
    lines = [V.row(i)-V.row(j) for i,j in itertools.combinations(range(4),2)]
    pts = set()
    for l,m in itertools.combinations(lines,2):
        q = S.Matrix(l).cross(S.Matrix(m))
        q = tuple(q)
        leading = next(t for t in q if t)
        pts.add(tuple(S.cancel(t/leading) for t in q))
    counts = {2:0,3:0}
    for q in pts:
        incidence = sum((l*S.Matrix(q))[0]==0 for l in lines)
        counts[incidence]+=1
    assert counts=={2:3,3:4}
    print("Quartic limit and A3 arrangement incidence verified")


def check_weights():
    cases = {
        "E14":(3,16,24,5,8,16,128,720,336),
        "E13":(4,20,30,5,7,15,150,840,390),
        "Z11":(6,28,42,4,7,12,154,792,330),
        "Q10":(6,28,42,4,7,11,140,660,240),
    }
    for name,(wx,wa,wb,da,db,n,residual,disc,branch) in cases.items():
        result = db*wa+da*wb-da*db*wx
        if name=="Z11": assert result-residual==3*14
        elif name=="Q10": assert result-residual==8*7
        else: assert result==residual
        assert n*(n-1)*wx==disc
        assert disc-3*residual==branch
    print("Four weight ledgers verified (factorization/automorphy not asserted)")


if __name__ == "__main__":
    check_transitions()
    check_weierstrass()
    check_point_model()
    check_weights()
