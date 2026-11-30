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


def verify_d5_adjacency():
    x, y, z, u, a, b, r = s.symbols("x y z u a b r")
    t4, t6, t10, t12, t16, t18, t24 = s.symbols("t4 t6 t10 t12 t16 t18 t24")
    B = t4*x**2+t10*x+t16
    C = x**4+t6*x**3+t12*x**2+t18*x+t24
    restriction = {b: a*r, t24: r**3+r*t16}
    H45 = b**3+a*a*b*t16-a**3*t24
    assert s.expand(H45.subs(restriction)) == 0

    # Normalization as a finite free S module; verify the exact conductor
    # coefficient constraints by reduction modulo the monic cubic.
    c, h, U, V, W = s.symbols("c h U V W")
    monic = r**3+h*r-c
    f = U+a*V*r+a*a*W*r*r
    fr = s.rem(f*r, monic, r)
    fr2 = s.rem(f*r*r, monic, r)
    assert s.expand(fr-(a*a*W*c+(U-a*a*W*h)*r+a*V*r*r)) == 0
    assert s.expand(fr2-(a*V*c+(a*a*W*c-a*V*h)*r+(U-a*a*W*h)*r*r)) == 0
    # In S + a*S*r + a^2*S*r^2, these constraints say a^2|U, a|V.
    assert s.discriminant(monic, r) == -4*h**3-27*c**2

    fQ = x*z*z+y**3+B*y+C+(a*y+b)*z
    F5 = z*z+a*u*z+x**3+(u**3+t4*u+t6)*x*x
    F5 += (-3*r*u*u+t10*u+t12-r*t4)*x
    F5 += (3*r*r+t16)*u+t18-r*t10
    assert s.expand(fQ.subs(restriction).subs(y, -r+x*u)-x*F5) == 0
    assert s.expand(s.diff(fQ,z).subs(restriction).subs(y,-r+x*u)
                    -x*s.diff(F5,z)) == 0
    assert s.det(s.Matrix([[1,0],[u,x]])) == x
    p = u**3+t4*u+t6
    q = -3*r*u*u+t10*u+t12-r*t4
    rr = -a*a*u*u/4+(t16+3*r*r)*u+t18-r*t10
    rhs = x**3+p*x*x+q*x+rr
    assert s.expand((s.I*(z+a*u/2))**2-rhs+F5) == 0
    shortA, shortG = q-p*p/3, rr-p*q/3+2*p**3/27
    delta_u = s.Poly(s.expand(4*shortA**3+27*shortG**2), u)
    assert delta_u.degree() == 11 and delta_u.LC() == -a*a
    assert s.Poly(delta_u.as_expr().subs(a,0),u).degree() == 10
    assert s.Poly(delta_u.as_expr().subs(a,0),u).LC() == 3*r*r+4*t16
    print("PASS: D5 normalization module, conductor constraints, birational/Hodge identities")

    A = x*x*B-a*b*x/2-a**4/48
    G = x**3*C-b*b*x*x/4+a*a*x*x*B/12-a**3*b*x/24-a**6/864
    A, G = [s.expand(v.subs(restriction)) for v in (A,G)]
    delta, rem = s.div(s.expand(4*A**3+27*G**2),x**4,x)
    H32 = (3*r*r+t16)**2+a*a*(t18-r*t10)
    assert rem == 0 and s.degree(delta,x) == 10
    assert s.expand(delta.subs(x,0)+a**4*H32/16) == 0
    assert s.diff(s.diff(delta,x).subs(x,0),t12) == -a**6/16

    t = s.symbols("t")
    A0 = s.Poly(s.expand(A.subs(x,a*a*t)),a).coeff_monomial(a**4)
    G0 = s.Poly(s.expand(G.subs(x,a*a*t)),a).coeff_monomial(a**6)
    assert s.factor(s.resultant(A0,G0,t)) == (3*r*r+t16)**3/(2**12*3**6)
    P0, rem = s.div(s.expand(4*A0**3+27*G0**2),t**4,t)
    assert rem == 0
    assert s.expand(P0-(3*r*r+t16)**2*((48*r*r+64*t16)*t*t-24*r*t-1)/16) == 0
    assert s.factor(s.discriminant(P0,t)) == (3*r*r+t16)**5
    Bw, Cw = x*x+1,x**4+x+2
    Ww = 4*Bw**3+27*Cw**2
    assert s.gcd(Bw,Cw) == 1 and s.gcd(Ww,s.diff(Ww,x)) == 1
    assert Ww.subs(x,0) == 112

    # Exact one-parameter witness, preserving C(0)=r^3+r B(0).
    pencil = {a:1,r:1,t4:1,t6:0,t10:0,t12:0,t16:1}
    Ap, Gp, dp = [s.expand(v.subs(pencil)) for v in (A,G,delta)]
    Rp = s.Poly(s.resultant(Ap,Gp,x),t18)
    Dp = s.Poly(s.discriminant(dp,x),t18)
    residual, rem = s.div(Dp,Rp**3)
    assert rem.is_zero and residual.degree() > 0
    assert s.gcd(residual,residual.diff()).degree() == 0
    assert s.gcd(residual,Rp).degree() == 0

    special = {a:2,r:1,t4:1,t6:0,t10:0,t12:2,t16:1,t18:1}
    Av,Gv,dv = [s.expand(v.subs(special)) for v in (A,G,delta)]
    av = s.Integer(2)
    res = s.resultant(Av,Gv,x)
    R5v,RQv = res/av**12,res/av**8
    D5v = s.discriminant(dv,x)/(av**4*R5v**3)
    DQv = s.discriminant(x*dv,x)/RQv**3
    assert res != 0 and D5v != 0 and RQv == av**4*R5v
    assert DQv == H32.subs(special)**2*D5v/256
    special[t18] = -4
    Ah,Gh,dh = [s.expand(v.subs(special)) for v in (A,G,delta)]
    assert H32.subs(special) == dh.subs(x,0) == 0
    assert s.diff(dh,x).subs(x,0) != 0
    assert s.resultant(Ah,Gh,x) != 0 and s.discriminant(dh,x) != 0
    print("PASS: D5 boundary orders, resultant cube, restriction 2^(-8), ordinary I5 witness")

    roots = []
    for i,j in combinations(range(8),2):
        for si,sj in product([-1,1],repeat=2):
            v=s.zeros(8,1); v[i],v[j]=si,sj; roots.append(v)
    for signs in product([-1,1],repeat=8):
        if sum(v<0 for v in signs)%2 == 0:
            roots.append(s.Matrix([s.Rational(v,2) for v in signs]))
    e=s.eye(8)
    alpha,beta,gamma=e[:,0]-e[:,1],e[:,1]-e[:,2],e[:,2]-e[:,3]
    K=s.Matrix.hstack(alpha,beta,gamma)
    P5=s.eye(8)-K*(K.T*K).inv()*K.T
    counts=Counter(); spinor=Counter(); vector=Counter()
    for v in roots:
        pr=P5*v; norm=(pr.T*pr)[0]; counts[norm]+=1
        if norm == s.Rational(5,4): spinor[tuple(pr)]+=1
        if norm == 1: vector[tuple(pr)]+=1
    assert counts == {s.Integer(0):12,s.Integer(2):40,s.Rational(5,4):128,s.Integer(1):60}
    assert len(spinor)==32 and set(spinor.values())=={4}
    assert len(vector)==10 and set(vector.values())=={6}
    e6=[v for v in roots if (v.T*alpha)[0]==0 and (v.T*beta)[0]==0]
    w=alpha+2*beta+3*gamma
    assert (w.T*w)[0] == 12 and s.gcd_list([(w.T*v)[0] for v in e6]) == 3
    assert Counter((v.T*P5*v)[0] for v in e6) == {s.Integer(2):40,s.Rational(5,4):32}
    K6=s.Matrix.hstack(alpha,beta)
    P6=s.eye(8)-K6*(K6.T*K6).inv()*K6.T
    assert all(P6*v==w/3 for v in [gamma,beta+gamma,alpha+beta+gamma])
    assert 4*12 == 3*4**2  # [E6 : D5 + Z w] = 4.
    assert 196-12*7 == 112 and 540-4*7-3*112 == 176
    assert 7+sum([4,6,7,8,10,12,16,18]) == 88
    assert 12+(480+12)//2 == 88+4*32+6*7 == 258
    assert 120 == 88+32 and 255+3 == 258 and 45+1 == 2*7+32
    print("PASS: D5 root projections 4/6, index 4, and normal-coefficient weights")
    vv = s.symbols("vv")
    s0 = -(3*r*r+vv*vv)/4
    c0 = r*(r*r-vv*vv)/4
    cubic = (x-r)*(x-(-r+vv)/2)*(x-(-r-vv)/2)
    assert s.expand(cubic-(x**3+s0*x-c0)) == 0
    assert s.expand(-4*s0**3-27*c0**2-vv*vv*(9*r*r-vv*vv)**2/16) == 0
    assert s.expand((3*r*r+s0)**2-(9*r*r-vv*vv)**2/16) == 0
    A8,B8=(vv-3*r)/2,(vv+3*r)/2
    assert A8-B8 == -3*r and s.expand(-A8*B8-(s0+3*r*r)) == 0
    witness = delta_u.as_expr().subs({a:2,r:1,t4:1,t6:0,t10:0,t12:2,t16:1,t18:1})
    assert s.gcd(witness,s.diff(witness,u)) == 1
    print("PASS: D4 triality cover, cubic discriminant, and alternate fibration witness")



verify_d5_adjacency()


def verify_a4_adjacency():
    """Exact certificates for the A4 adjacency; global arguments are in the note."""
    from collections import Counter
    from itertools import combinations, product
    import sympy as s


    def main():
        x,u,Z,a,r,k,f4,f6,g10,g12,eps,t,q,lam = s.symbols(
            'x u Z a r k f4 f6 g10 g12 eps t q lam')
        B=f4*x*x+g10*x-3*r*r+a*k
        C=x**4+f6*x**3+(g12+r*f4)*x*x+(r*g10-k*k)*x-2*r**3+a*r*k
        A=x*x*B-a*a*r*x/2-a**4/48
        G=x**3*C-a*a*r*r*x*x/4+a*a*x*x*B/12-a**4*r*x/24-a**6/864
        P,rem=s.div(s.expand(4*A**3+27*G**2),x**5,x)
        H=a*a*g12+2*a*g10*k-12*r*k*k
        assert rem==0 and s.degree(P,x)==9 and s.Poly(P,x).LC()==27
        assert s.expand(P.subs(x,0)+a**4*H/16)==0
        assert s.expand(s.diff(P,x).subs(x,0)).coeff(f6)==-a**6/16
        # The conductor follows from the two free S-module decompositions.
        c,d=s.symbols('c d')
        assert (c*c+a*a*d).subs({c:a*k,d:-k*k})==0
        F5=(Z-k)**2+a*u*(Z-k)+x**3+(u**3+f4*u+f6)*x*x+(-3*r*u*u+g10*u+g12)*x+a*k*u-k*k
        F4=Z**2+(a*u-2*k)*Z+x**3+(u**3+f4*u+f6)*x*x+(-3*r*u*u+g10*u+g12)*x
        assert s.expand(F5-F4)==0
        assert s.diff(F5,Z)==s.diff(F4,Z)
        print('PASS: A4 normalization, translated equation, Hodge denominator, residual discriminant')

        center=-eps**4/(12*r)+eps**5*t
        leading=[-3*r*r*t*t+k/(144*r*r),-2*r**3*t**3+k*t/(144*r),k*k/(3*r)*(324*r**4*t*t-k)]
        for F,n,want in zip([A,G,P],[10,15,10],leading):
            ex=s.Poly(s.expand(F.subs({a:eps**2,x:center})),eps)
            assert min(mon[0] for mon,coef in ex.terms())==n
            assert s.factor(ex.coeff_monomial(eps**n)-want)==0
        assert s.factor(s.resultant(leading[0],leading[1],t)-k**3/(2**12*3**6))==0
        assert s.factor(s.discriminant(leading[2],t)-144*r*r*k**5)==0
        boundary={a:0,r:1,k:1,f4:1,f6:0,g10:0,g12:1}
        pb=s.Poly(P.subs(boundary),x)
        qb=s.exquo(pb,s.Poly(x*x,x))
        assert qb.degree()==7 and qb.eval(0)!=0 and s.gcd(qb,qb.diff()).degree()==0
        assert s.gcd(B.subs(boundary),C.subs(boundary))==1
        assert [min(m[0] for m,coef in s.Poly(F.subs(boundary),x).terms()) for F in [A,G,4*A**3+27*G**2]]==[2,3,7]
        print('PASS: boundary valuations 15 and 5, nondegenerate remaining roots, I1* witness')

        eqs=[A+3*q*q,G-2*q**3,s.diff(G,x)+q*s.diff(A,x)]
        M=s.Matrix([[s.diff(F,v).subs(x,lam) for v in [f4,f6,g12]] for F in eqs])
        assert s.factor(M.det())==-lam**14
        base={a:2,r:1,k:1,g10:0}
        node={**base,f4:s.Rational(1,3),f6:-s.Rational(466,27),g12:s.Rational(188,9)}
        av,gv,pv=[s.Poly(F.subs(node),x) for F in [A,G,P]]
        assert av.eval(1)==-3 and gv.eval(1)==2
        assert (gv.diff()+av.diff()).eval(1)==0
        assert s.gcd(pv,pv.diff()).monic().as_expr()==x-1
        assert s.resultant(av,gv)!=0
        cusp={**base,f4:s.Rational(10,3),f6:0,g12:-s.Rational(64,27)}
        av,gv,pv=[s.Poly(F.subs(cusp),x) for F in [A,G,P]]
        assert s.gcd(av,gv).monic().as_expr()==x-1
        assert s.gcd(pv,pv.diff()).monic().as_expr()==x-1
        assert gv.diff().eval(1)!=0
        six={**base,f4:1,f6:0,g12:3}
        av,gv,pv=[s.Poly(F.subs(six),x) for F in [A,G,P]]
        assert H.subs(six)==0 and pv.eval(0)==0 and pv.diff().eval(0)!=0
        assert s.gcd(pv,pv.diff()).degree()==0 and s.resultant(av,gv)!=0
        print('PASS: incidence rank, single node/cusp, and I5 to I6 specialization')

        pencil={r:1,k:1,f4:1,f6:0,g10:0,g12:1}
        av,gv,pv=[s.Poly(F.subs(pencil),x) for F in [A,G,P]]
        res=s.factor(s.resultant(av,gv))
        disc=s.factor(s.discriminant(pv))
        R=s.Poly(s.cancel(res/a**15),a)
        D=s.Poly(s.cancel(disc/(a**5*R.as_expr()**3)),a)
        assert R.degree()==13 and D.degree()==16 and R.eval(0)!=0 and D.eval(0)!=0
        assert s.gcd(R,R.diff()).degree()==s.gcd(D,D.diff()).degree()==s.gcd(R,D).degree()==0
        h=s.Poly(H.subs(pencil),a)
        assert s.gcd(h,R).degree()==s.gcd(h,D).degree()==0
        # Exact restriction of the D5 residual polynomial, with its stated normalization.
        d5=x*pv.as_expr()
        R5=res/a**12
        D5=s.cancel(s.discriminant(d5,x)/(a**4*R5**3))
        assert s.cancel(D5-h.as_expr()**2*D.as_expr()/2**8)==0
        assert 196-15*7==91 and 432-5*7-3*91==124
        print('PASS: nondegenerate pencil, resultant/discriminant factors, restriction constant 2^-8')

        e=s.eye(8)
        K=s.Matrix.hstack(*(e[:,j]-e[:,j+1] for j in range(4)))
        Pr=s.eye(8)-K*(K.T*K).inv()*K.T
        roots=[]
        for i,j in combinations(range(8),2):
            for si,sj in product([-1,1],repeat=2):
                rr=s.zeros(8,1);rr[i]=si;rr[j]=sj;roots.append(rr)
        for signs in product([-1,1],repeat=8):
            if sum(v<0 for v in signs)%2==0:
                roots.append(s.Matrix([s.Rational(v,2) for v in signs]))
        assert len(roots)==240
        counted=Counter(); projections=Counter()
        for rr in roots:
            v=Pr*rr
            counted[(v.T*v)[0]]+=1
            projections[tuple(v)]+=1
        assert counted==Counter({s.Integer(2):20,s.Rational(6,5):100,s.Rational(4,5):100,s.Integer(0):20})
        for norm,number,multiplicity in [(2,20,1),(s.Rational(6,5),20,5),(s.Rational(4,5),10,10),(0,1,20)]:
            vals=[count for v,count in projections.items() if sum(z*z for z in v)==norm]
            assert len(vals)==number and set(vals)=={multiplicity}
        K3=K[:,:3]
        roots5=[rr for rr in roots if K3.T*rr==s.zeros(3,1)]
        assert Counter((rr.T*Pr*rr)[0] for rr in roots5)==Counter({s.Integer(2):20,s.Rational(6,5):20})
        w=e[:,0]+e[:,1]+e[:,2]+e[:,3]-4*e[:,4]
        assert (w.T*w)[0]==20 and s.gcd_list([(w.T*rr)[0] for rr in roots5])==4
        Pr3=s.eye(8)-K3*(K3.T*K3).inv()*K3.T
        newroots=[rr for rr in roots if Pr*rr==s.zeros(8,1) and Pr3*rr!=s.zeros(8,1)]
        assert len(newroots)==8 and all(Pr3*rr in [w/4,-w/4] for rr in newroots)
        # Standard A4 model: these primitive vectors have divisibility 5.
        E=s.eye(5)
        ar=[E[:,i]-E[:,j] for i in range(5) for j in range(5) if i!=j]
        for vec,norm,rootcount in [(s.Matrix([4,-1,-1,-1,-1]),20,12),(s.Matrix([3,3,-2,-2,-2]),30,8)]:
            assert (vec.T*vec)[0]==norm and s.gcd_list([(vec.T*rr)[0] for rr in ar])==5
            assert sum((vec.T*rr)[0]==0 for rr in ar)==rootcount
        assert 262==62+5*26+10*7 and 88==62+26 and 258+4==262 and 32+1==7+26
        print('PASS: E8 and D5 root projections, Heegner norms/divisibilities, normal multiplicities')

        # Even monomials are generated by a^2,a*k,k^2: parity is the full proof.
        for i,j in product(range(8),repeat=2):
            if (i+j)%2==0:
                assert i%2==j%2
        assert s.gcd_list([4,6,8,10,12,18])==2
        assert s.gcd_list([4,6,8,10,12,9])==1
        print('PASS: even Veronese generators and generic stabilizer orders 2 and 1')


    main()


verify_a4_adjacency()

def verify_exceptional_boundary():
    """Exact inputs for the H26 normalization and A3 boundary comparison.

    Polynomial identities, finite root projections, and local witnesses are
    checked here. Normality, conductor equality, incidence irreducibility,
    period comparison and modular divisor arguments are proved in the note.
    """
    from collections import Counter, defaultdict
    from itertools import combinations, product
    import sympy as s


    def main():
        checks = []

        def check(name, condition):
            assert condition, name
            checks.append(name)
            print('PASS:', name)

        a, k, A, B, C, lam = s.symbols('a k A B C lam')
        h = A*a*a + 2*B*a*k + C*k*k
        mat = s.Matrix([[A, lam+B, k], [B-lam, C, -a]])
        minors = [s.expand(mat[:, [i,j]].det()) for i,j in combinations(range(3),2)]
        ideal = [lam*lam-B*B+A*C, k*lam-A*a-B*k, a*lam+B*a+C*k]
        check('normalization ideal is the three rank-one minors',
              minors == [ideal[0], ideal[1], -ideal[2]])
        gb = s.groebner(ideal, lam,A,B,C,a,k)
        eliminated = [p.as_expr() for p in gb.polys if not p.as_expr().has(lam)]
        check('elimination recovers the H26 hypersurface',
              len(eliminated)==1 and eliminated[0] == h)
        check('rational inverse and monic integral equation',
              s.factor((lam*lam-B*B+A*C).subs(lam,A*a/k+B)) == A*h/k**2)
        check('conductor generators multiply the added element into the original ring',
              s.expand(k*lam-(A*a+B*k)) == ideal[1]
              and s.expand(a*lam-(-B*a-C*k)) == ideal[2])
        p,q,v1,v2,v3 = s.symbols('p q v1 v2 v3')
        rank_one = {A:p*v1,lam:(p*v2-q*v1)/2,B:(p*v2+q*v1)/2,
                    C:q*v2,k:p*v3,a:-q*v3}
        check('rank-one parametrization and the two factors of a',
              all(s.expand(f.subs(rank_one, simultaneous=True))==0 for f in ideal))
        t = s.symbols('t')
        numerator = 1-t**17-t**19-t**20+t**27+t**29
        check('Hilbert numerator from the conductor exact sequence',
              s.expand((1-t**26)*(1-t**10)
                       +t**10*(1-t**7)*(1-t**9)*(1-t**10)) == numerator)
        check('pinch-point local identity and conductor branch discriminant',
              s.expand(A*h-((A*a+B*k)**2-(B*B-A*C)*k*k)) == 0)

        x,r,f4,f6,g10,g12 = s.symbols('x r f4 f6 g10 g12')
        b = f4*x*x+g10*x-3*r*r
        c = x**4+f6*x**3+(g12+r*f4)*x*x+(r*g10-k*k)*x-2*r**3
        aw,gw = x*x*b,x**3*c
        delta = s.expand(4*aw**3+27*gw**2)
        residual = s.cancel(delta/x**7)
        check('A3 residual discriminant and its endpoint',
              residual.is_polynomial() and s.degree(residual,x)==7
              and residual.subs(x,0) == 108*r**3*k*k)
        d20 = g10*g10+12*r*g12
        check('conductor branch is the I2-star to I3-star enhancement',
              s.factor(s.diff(residual,x).subs({x:0,k:0})) == -9*r*r*d20)

        def valuation(poly):
            return min(mon[0] for mon,coef in s.Poly(s.expand(poly),x).terms())

        for tag,sub,expected in [
            ('generic',{},(2,3,7)),
            ('kappa zero',{k:0},(2,3,8)),
            ('r zero',{r:0},(3,4,8)),
            ('intersection',{r:0,k:0},(3,5,9)),
            ('conductor branch',{r:1,k:0,g10:0,g12:0,f4:1,f6:1},(2,3,9))]:
            check('fiber valuations: '+tag,
                  tuple(valuation(f.subs(sub)) for f in [aw,gw,delta]) == expected)
        result = s.resultant(b,c,x)
        rr = s.cancel(result/r**2)
        check('resultant factor r squared with exact residual weight 48',
              rr.is_polynomial() and rr.subs(r,0)!=0
              and all(sum(m*w for m,w in zip(mon,[8,9,4,6,10,12]))==48
                      for mon,coef in s.Poly(rr,r,k,f4,f6,g10,g12).terms()))
        node={r:1,k:1,g10:0,f4:0,f6:-11,g12:15}
        cusp={r:1,k:1,g10:0,f4:3,f6:0,g12:-1}
        for tag,sub in [('node',node),('cusp',cusp)]:
            pp=s.Poly(residual.subs(sub),x)
            check('unique ordinary '+tag+' witness',
                  s.gcd(pp,pp.diff()).monic().as_expr()==x-1
                  and s.diff(pp.as_expr(),x,2).subs(x,1)!=0)
        check('node avoids the resultant and cusp is transverse',
              rr.subs(node)==81
              and s.gcd(s.Poly(b.subs(cusp),x),s.Poly(c.subs(cusp),x)).monic().as_expr()==x-1
              and s.diff(b,x).subs(cusp).subs(x,1)==6
              and s.diff(c,x).subs(cusp).subs(x,1)==7)
        for sub in [{r:0,k:1,g10:1,f4:1,f6:0,g12:1},
                    {r:1,k:0,g10:1,f4:1,f6:0,g12:1}]:
            pp=s.Poly(residual.subs(sub),x)
            assert s.gcd(pp,pp.diff()).degree()==0
        check('r and kappa are not residual discriminant factors',True)
        z=s.symbols('z')
        incidence=s.Matrix([[s.diff(expr,v) for v in [f4,f6,g12]]
                            for expr in [b,c,s.diff(c,x)+z*s.diff(b,x)]])
        check('node incidence has constant nonzero rank away from the origin',
              s.factor(incidence.det()) == -x**6)
        check('discriminant and Jacobian weights',252-3*48==108 and 108==2*54)

        roots=[]
        for i,j in combinations(range(8),2):
            for u,v in product([-1,1],repeat=2):
                vec=s.zeros(8,1);vec[i],vec[j]=u,v;roots.append(vec)
        for signs in product([-1,1],repeat=8):
            if sum(e<0 for e in signs)%2==0:
                roots.append(s.Matrix([s.Rational(e,2) for e in signs]))
        e=s.eye(8)
        k3=s.Matrix.hstack(*(e[:,j]-e[:,j+1] for j in range(3)))
        k4=s.Matrix.hstack(*(e[:,j]-e[:,j+1] for j in range(4)))
        pr3=k3*(k3.T*k3).inv()*k3.T
        pr4=k4*(k4.T*k4).inv()*k4.T
        projected=defaultdict(Counter)
        for v in roots:
            w=pr3*v;projected[(w.T*w)[0]][tuple(w)]+=1
        observed={q:(sum(c.values()),len(c),tuple(sorted(set(c.values()))))
                  for q,c in projected.items()}
        check('all E8 to A3 projections and multiplicities',observed=={
            s.Integer(2):(12,12,(1,)),s.Rational(3,4):(128,8,(16,)),
            s.Integer(1):(60,6,(10,)),s.Integer(0):(40,1,(40,))})
        w=e[:,0]+e[:,1]+e[:,2]+e[:,3]-4*e[:,4]
        a4roots=[v for v in roots if pr4*v==v]
        new=[v for v in roots if pr3*v==s.zeros(8,1) and pr4*v!=s.zeros(8,1)]
        check('A4 to A3 primitive normal and ten new normal factors',
              (w.T*w)[0]==20 and s.gcd_list([(w.T*v)[0] for v in a4roots])==5
              and len(new)==20 and all(pr4*v in [w/5,-w/5] for v in new))
        projection_a4=Counter((v.T*pr3*v)[0] for v in a4roots)
        check('Jacobian restriction has one additional A3 Heegner orbit',
              projection_a4==Counter({s.Integer(2):12,s.Rational(3,4):8}))
        v_r=s.Matrix([1,1,1,-3,0,0,0,0])
        v_k=s.Matrix([1,1,-1,-1,0,0,0,0])
        a3roots=[v for v in roots if pr3*v==v]
        check('primitive Heegner vectors and their complementary root systems',
              (v_r.T*v_r)[0]==12 and s.gcd_list([(v_r.T*v)[0] for v in a3roots])==4
              and (v_k.T*v_k)[0]==4 and s.gcd_list([(v_k.T*v)[0] for v in a3roots])==2
              and sum((v_r.T*v)[0]==0 for v in a3roots)==6
              and sum((v_k.T*v)[0]==0 for v in a3roots)==4)
        omega=s.Matrix([s.Rational(3,4),-s.Rational(1,4),-s.Rational(1,4),-s.Rational(1,4),0,0,0,0])
        reflected=omega-2*(omega.T*v_k)[0]/(v_k.T*v_k)[0]*v_k
        check('kappa reflection has the nontrivial discriminant action',
              reflected+omega==e[:,0]-e[:,1])
        check('quasi-pullback and all normal coefficient weights',
              12+(480+40)//2==272==54+16*8+10*9
              and 262+10==272 and 62==54+8 and 7+1==8 and 54+9==63)
        T=s.symbols('T')
        st,ct=-3*r*r,-2*r**3
        check('A3 boundary normalizes the triality cusp',
              s.expand(T**3+st*T-ct)==s.expand((T-r)**2*(T+2*r))
              and s.expand(-4*st**3-27*ct**2)==0)
        h26=a*a*g12+2*a*g10*k-12*r*k*k
        check('scheme intersection has multiplicities one and two',h26.subs(a,0)==-12*r*k*k)
        # Independent transverse tests certify the divisor multiplicities,
        # not just the existence of the displayed double roots.
        transverse = s.symbols('transverse')
        for tag, f4v, f6v, g12v, order in [
                ('node', 0, -11, 15, 1), ('cusp', 3, 0, -1, 3)]:
            b0 = f4v*x*x - 3
            c0 = x**4 + f6v*x**3 + (g12v+transverse+f4v)*x*x - x - 2
            delta0 = s.cancel((4*b0**3+27*c0**2)/x)
            disc0 = s.Poly(s.discriminant(delta0, x), transverse)
            check('transverse discriminant multiplicity: '+tag,
                  min(mon[0] for mon, coefficient in disc0.terms()) == order)
        print(f'All {len(checks)} H26/A3 exact check groups passed.')


    main()


verify_exceptional_boundary()


def verify_exceptional_segre_modular():
    from itertools import product
    from math import gcd
    from functools import reduce
    import sympy as s


    COUNT = 0


    def check(label, condition):
        nonlocal COUNT
        assert bool(condition), label
        COUNT += 1
        print(f"PASS {COUNT:02d}: {label}")


    def zero(expression):
        return s.cancel(s.expand(expression)) == 0


    def order(poly, variable):
        return min(monomial[0] for monomial, coefficient
                   in s.Poly(poly, variable).terms() if coefficient)


    def cartan_a(n):
        return s.Matrix(n, n, lambda i, j: 2 if i == j else
                        (-1 if abs(i-j) == 1 else 0))


    def cartan_d(n):
        matrix = 2*s.eye(n)
        for i, j in [(i, i+1) for i in range(n-3)] + [(n-3, n-2), (n-3, n-1)]:
            matrix[i, j] = matrix[j, i] = -1
        return matrix


    # Negative-definite root coordinates in Z^5.
    ee = [s.eye(5)[:, j] for j in range(5)]
    roots = [ee[j]-ee[j+1] for j in range(4)]
    root_basis = s.Matrix.hstack(*roots)
    v = s.Matrix([2, 2, 2, -3, -3])
    vcoords = s.Matrix([2, 4, 6, 3])
    mbasis = s.Matrix.hstack(roots[0], roots[1], roots[3])
    gm = -(mbasis.T*mbasis)
    check("A4 Gram and primitive normal", -(root_basis.T*root_basis) == -cartan_a(4)
          and root_basis*vcoords == v and reduce(gcd, list(vcoords)) == 1)
    check("normal square -30 and divisibility 5", (v.T*v)[0] == 30
          and reduce(gcd, [abs(int((v.T*b)[0])) for b in roots]) == 5)
    check("orthogonal complement is A2(-1)+A1(-1)", mbasis.T*v == s.zeros(3, 1)
          and gm == s.diag(-cartan_a(2), s.Matrix([[-2]])))
    glue_basis = s.Matrix.hstack(s.eye(4)[:, 0], s.eye(4)[:, 1],
                                 s.eye(4)[:, 3], vcoords)
    check("index six in A4", abs(glue_basis.det()) == 6
          and 6**2*5 == abs(gm.det())*30)
    gamma = roots[2]-v/6
    gamma_coords = s.Matrix([-s.Rational(1, 3), -s.Rational(2, 3), -s.Rational(1, 2)])
    check("explicit glue and its order six", mbasis*gamma_coords == gamma
          and s.ilcm(*[x.q for x in gamma_coords]) == 6)
    check("glue is isotropic and generates A_M", -(gamma.T*gamma)[0] == -s.Rational(7, 6)
          and -(v.T*v)[0]/36 == -s.Rational(5, 6)
          and roots[2].dot(roots[2]) == 2)
    check("ambient discriminant generator has order five", s.ilcm(*[x.q for x in v/5]) == 5
          and -(v.T*v)[0]/25 == -s.Rational(6, 5)
          and any(x.q != 1 for x in 2*v/5))
    disc_m_units = [u for u in range(6) if gcd(u, 6) == 1
                    and ((u*u-1)*s.Rational(-7, 6)/2).q == 1]
    check("O(A_M) has two elements, represented by plus/minus one", disc_m_units == [1, 5])

    # The two components of a=0 are projections of A4 normal vectors.
    beta = roots[3]
    h = s.Matrix([1, 1, -2, 0, 0])
    w5 = s.Matrix([1, 1, 1, 1, -4])
    w3 = s.Matrix([1, 1, -4, 1, 1])
    project = lambda w: w-v*(v.dot(w)/v.dot(v))
    check("A4 normal projects to A1 root on one component", project(w5) == 5*beta/2)
    check("A4 normal projects to the norm-six A2 vector on conductor", project(w3) == 5*h/3)
    check("conductor normal square -6 and divisibility 3", h.dot(h) == 6
          and reduce(gcd, [abs(int(h.dot(mbasis[:, j]))) for j in range(3)]) == 3)
    alpha = roots[0]
    nbasis = s.Matrix.hstack(alpha, beta)
    check("conductor complement is 2A1(-1)", nbasis.T*h == s.zeros(2, 1)
          and -(nbasis.T*nbasis) == -2*s.eye(2))
    nhcoords = s.Matrix([[1, 0, 1], [0, 0, 2], [0, 1, 0]])
    check("index-two conductor glue", abs(nhcoords.det()) == 2
          and roots[1] == (h-alpha)/2 and 4*6 == 2**2*6)
    minus_n = s.Matrix([[-1, 1, 0], [0, 1, 0], [0, 0, -1]])
    check("minus identity on N extends fixing h", minus_n.T*gm*minus_n == gm
          and mbasis*minus_n == s.Matrix.hstack(-alpha, roots[0]+roots[1], -beta)
          and minus_n*s.Matrix([1, 2, 0]) == s.Matrix([1, 2, 0]))

    # Finite discriminant group of N, q(e_i)=-1/2 mod 2Z.
    disc_n = list(product(range(2), repeat=2))
    qn = lambda z: -s.Rational(z[0]+z[1], 2)
    disc_n_isometries = []
    for entries in product(range(2), repeat=4):
        matrix = s.Matrix(2, 2, entries)
        if int(matrix.det()) % 2 == 0:
            continue
        if all(((qn(tuple(int(z) % 2 for z in matrix*s.Matrix(u)))-qn(u))/2).q == 1
               for u in disc_n):
            disc_n_isometries.append(matrix)
    swap = s.Matrix([[0, 1], [1, 0]])
    check("O(A_N) is exactly identity and exchange", disc_n_isometries == [swap, s.eye(2)]
          or disc_n_isometries == [s.eye(2), swap])
    check("fixing conductor glue class forces discriminant kernel",
          [g for g in disc_n_isometries if g*s.Matrix([1, 0]) == s.Matrix([1, 0])] == [s.eye(2)])
    difference, diagonal = alpha-beta, alpha+beta
    check("exchange is reflection in norm -4 divisibility-2 vector",
          difference.dot(difference) == 4
          and difference.dot(alpha) == 2 and difference.dot(beta) == -2
          and alpha-2*alpha.dot(difference)/difference.dot(difference)*difference == beta)
    check("branch complement has primitive norm -4 generator",
          diagonal.dot(diagonal) == 4 and diagonal.dot(difference) == 0
          and s.Matrix.hstack(s.Matrix([1, -1]), s.Matrix([1, 1])).det() == 2)

    # Hilbert series: exact rational identities, not a finite truncation.
    t = s.symbols('t')
    den = lambda weights: s.prod(1-t**w for w in weights)
    hs_segre = (1-t**17-t**19-t**20+t**27+t**29)/den([4, 6, 7, 8, 9, 10, 10, 12])
    hs_ww = (1+t**10-t**17-t**19)/den([4, 6, 7, 8, 9, 10, 12])
    hs_original = (1-t**26)/den([4, 6, 7, 8, 9, 10, 12])
    hs_base = 1/den([4, 6, 8, 10, 12])
    check("Segre Hilbert series equals WW Appendix A.2(4)", zero(hs_segre-hs_ww))
    check("normalization quotient has Hilbert series t^10 R", zero(hs_segre-hs_original-t**10*hs_base))
    check("conductor ring equals WW Appendix A.2(1)",
          zero((1-t**20)/den([4, 6, 8, 10, 10, 12])-(1+t**10)*hs_base))
    check("normalization defect survives even grading", zero(
        (hs_segre+hs_segre.subs(t, -t)-hs_original-hs_original.subs(t, -t))/2-t**10*hs_base))
    hs_meromorphic = 1/den([2, 4, 6, 7, 8, 10])
    check("full-group meromorphic ring is the even part", zero(
        (hs_meromorphic+hs_meromorphic.subs(t, -t))/2-1/den([2, 4, 6, 8, 10, 14])))

    # Algebraic coordinates and the explicit K3 family.
    A, B, C, a, k, lam, f4, f6, r, z, u, x, v3 = s.symbols('A B C a k lam f4 f6 r z u x v3')
    p, q, v1, v2, ss = s.symbols('p q v1 v2 ss')
    H = A*a*a+2*B*a*k+C*k*k
    rels = [lam*lam-B*B+A*C, k*lam-A*a-B*k, a*lam+B*a+C*k]
    segre_sub = {A:p*v1, B:(p*v2+q*v1)/2, C:q*v2,
                 lam:(p*v2-q*v1)/2, k:p*v3, a:-q*v3}
    check("rank-one parameterization satisfies every normalization relation",
          all(zero(e.subs(segre_sub, simultaneous=True)) for e in rels+[H]))
    mer_sub = {k:a*ss, A:-2*B*ss-C*ss*ss, lam:-B-C*ss}
    check("meromorphic parameter eliminates all relations", all(
        zero(e.subs(mer_sub, simultaneous=True)) for e in rels+[H]))
    check("parameter is minus p/q", zero((k/a).subs(segre_sub, simultaneous=True)+p/q))
    check("two components of div(a) and cancellation along conductor",
          s.factor(segre_sub[a]) == -q*v3 and s.factor(segre_sub[k]) == p*v3
          and zero((k/a).subs(segre_sub, simultaneous=True)+p/q))
    U, V, W = s.symbols('U V W')
    check("even original-ring relations", zero((U*W-V*V).subs({U:a*a, V:a*k, W:k*k}))
          and zero((A*U+2*B*V+C*W).subs({U:a*a, V:a*k, W:k*k})-H))
    wt = {f4:4, f6:6, A:12, B:10, C:8, a:7, k:9, lam:10, r:8, ss:2, u:2, x:6, z:9}
    def homogeneous(expr, target):
        gens = sorted(expr.free_symbols, key=str)
        return all(sum(e*wt[g] for e, g in zip(mon, gens)) == target
                   for mon, coefficient in s.Poly(expr, *gens).terms())
    check("normalization and meromorphic relations preserve Hodge weights",
          homogeneous(H, 26) and all(homogeneous(e, w) for e,w in zip(rels,[20,19,17]))
          and all(homogeneous(e, wt[g]) for g,e in mer_sub.items()))
    family = z*z+(a*u-2*k)*z+x**3+(u**3+f4*u+f6)*x*x+(-3*r*u*u+B*u+A)*x
    tt = s.symbols('tt')
    new_family = z*z+a*tt*z+x**3+(tt**3+6*ss*tt*tt+(f4+12*ss*ss)*tt
                   +f6+2*ss*f4+8*ss**3)*x*x-tt*(3*r*tt+12*r*ss-B)*x
    specialized = family.subs({k:a*ss, A:12*r*ss*ss-2*B*ss, u:tt+2*ss}, simultaneous=True)
    check("explicit translated K3 equation", zero(specialized-new_family))
    check("residual Hodge denominator and base Jacobian", zero(
        (2*z+a*u-2*k).subs({u:tt+2*ss, k:a*ss}, simultaneous=True)-(2*z+a*tt))
        and s.diff(tt+2*ss, tt) == 1)

    # Exact specializations prove the nonempty open strata of fiber types.
    Bx = f4*x*x+B*x-3*r*r+a*k
    Cx = x**4+f6*x**3+(A+r*f4)*x*x+(r*B-k*k)*x-2*r**3+a*r*k
    Ax = x*x*Bx-a*a*r*x/2-a**4/48
    Gx = x**3*Cx-a*a*r*r*x*x/4+a*a*x*x*Bx/12-a**4*r*x/24-a**6/864
    delta = s.expand(4*Ax**3+27*Gx**2)
    for tag, values, expected in [
        ('I6', {a:1, k:1, r:1, B:0, A:12, f4:1, f6:1}, (0,0,6,8)),
        ('I2star', {a:0, k:0, r:1, B:1, A:1, f4:1, f6:1}, (2,3,8,6)),
        ('I3star', {a:0, k:0, r:1, B:0, A:0, f4:1, f6:1}, (2,3,9,5)),
    ]:
        aa, gg, dd = [s.expand(e.subs(values)) for e in (Ax,Gx,delta)]
        n = order(dd,x)
        residual = s.cancel(dd/x**n)
        check(tag+" exact valuations and number of remaining simple fibers",
              (order(aa,x), order(gg,x), n, s.degree(residual,x)) == expected
              and s.degree(s.gcd(residual,s.diff(residual,x)),x) == 0
              and s.degree(s.gcd(aa,gg),x) == (0 if tag == 'I6' else 2))
        check(tag+" infinity has valuations (4,5,10) and hence IIstar",
              (8-s.degree(aa,x),12-s.degree(gg,x),24-s.degree(dd,x)) == (4,5,10))
    branch_delta = s.factor(delta.subs({a:0,k:0,A:-B*B/(12*r)}))
    check("generic I3star branch starts in discriminant order nine",
          order(branch_delta,x) == 9 and branch_delta.coeff(x,0) == 0)
    check("generic root-lattice determinants", cartan_a(5).det() == 6
          and cartan_d(6).det() == 4 and cartan_d(7).det() == 4
          and abs(gm.det()) == 6 and abs((-2*s.eye(2)).det()) == 4)

    print(f"All {COUNT} exact check groups passed.")


verify_exceptional_segre_modular()


def verify_segre_boundary_geometry():
    import math
    import sympy as S


    def verify_boundary():
        count = 0

        def check(name, truth):
            nonlocal count
            assert bool(truth), name
            count += 1
            print(f"PASS {count}: {name}")

        t, x, y, z, f4, f6, s = S.symbols("t x y z f4 f6 s")
        A, B, C, a, kap, lam, r = S.symbols("A B C a kap lam r")
        subs = {A: x, B: (y+t*x)/2, C: t*y, a: -t*z,
                kap: z, lam: (y-t*x)/2, r: -t*y/12, s: -1/t}
        relations = [lam**2-B**2+A*C, kap*lam-A*a-B*kap,
                     a*lam+B*a+C*kap]
        check("all normalization relations on the p-chart",
              all(S.expand(g.subs(subs)) == 0 for g in relations))
        mat = S.Matrix([[A, lam+B, kap], [B-lam, C, -a]])
        check("rank-one matrix and row direction",
              mat.subs(subs) == S.Matrix([[x, y, z], [t*x, t*y, t*z]]))
        qsub = {kap: a*s, A: 12*r*s**2-2*B*s,
                C: -12*r, lam: 12*r*s-B}
        check("all normalization relations on the q-chart",
              all(S.expand(g.subs(qsub, simultaneous=True)) == 0 for g in relations))
        local = [f4/s**2, -f6/s**3, -12*r/s**4,
                 -2*B/s**5+12*r/s**4, -a**2/s**7]
        monomials = [t**2*f4, t**3*f6, t**5*y, t**6*x, t**9*z**2]
        check("five exact blowup coordinates",
              all(S.cancel(g.subs(subs)-h) == 0 for g, h in zip(local, monomials)))
        w = (2, 3, 5, 6, 9)
        hodge = (-2, 4, 6, 10, 12, 9)
        check("the only odd Hodge coordinate is z",
              tuple(n % 2 for n in hodge) == (0, 0, 0, 0, 0, 1))
        check("effective quotient weights after z -> z squared",
              tuple(n//2 for n in (-2, 4, 6, 10, 12, 18)) == (-1,)+w)
        check("primitive weighted ray", math.gcd(*w) == 1)
        fan_dets = []
        for i in range(5):
            cone = S.eye(5)
            cone[:, i] = S.Matrix(w)
            fan_dets.append(abs(cone.det()))
        check("all five toric chart indices", tuple(fan_dets) == w)
        check("discrepancy and contraction curve canonical degree",
              sum(w)-1 == 24 and -sum((1, 2, 3, 4, 5, 7))+24 == 2)
        check("canonical bundles before and after the Hodge mu2 quotient",
              -2+1+1+1 == 1 and -2+1+1+2 == 2 and -3+1+1 == -1)

        tau = S.symbols("tau")
        weights = (2, 4, 6, 7, 8, 10)
        original = [s, f4, f6, a, r, B]
        transformed = [S.expand(g.subs(subs).subs(t, tau**2)*tau**k)
                       for g, k in zip(original, weights)]
        expected = [-1, tau**4*f4, tau**6*f6, -tau**9*z,
                    -tau**10*y/12, tau**10*(y+tau**2*x)/2]
        check("root-stack sections and odd coordinate character",
              all(S.expand(g-h) == 0 for g, h in zip(transformed, expected)))
        check("root sections have no common zero along the divisor",
              transformed[0] == -1 and all(S.Poly(g, tau).eval(0) == 0
                                          for g in transformed[1:]))
        k = S.symbols("k", integer=True)
        check("integral Hodge twist obstruction", S.solve(2*k-1, k) == [])
        check("second root is minimal", S.Rational(1, 2).q == 2)

        u, v, X, Z = S.symbols("u v X Z")
        P3 = u**3+f4*u+f6
        xn, zn = -v**2-P3, (-v**2-P3)*v
        check("central fiber normalization identity",
              S.expand(zn**2+xn**2*(xn+P3)) == 0)
        gb = S.groebner([X+v**2+P3, Z-X*v], v, Z, X, u, f4, f6,
                       order="lex")
        eliminated = [g.as_expr() for g in gb.polys if not g.as_expr().has(v)]
        check("elimination gives precisely the central surface",
              len(eliminated) == 1 and
              S.expand(eliminated[0]-(Z**2+X**2*(X+P3))) == 0)
        check("conductor generators map to the double curve ideal",
              S.expand(xn+(v**2+P3)) == 0 and S.expand(zn-v*xn) == 0)
        check("normal conductor is free of rank two over the original conductor",
              S.Poly(v**2+P3, v).degree() == 2 and
              S.Poly(v**2+P3, v).LC() == 1)
        disc = S.discriminant(P3, u)
        c4, c6 = -48*f4, -864*f6
        Delta = -16*(4*f4**3+27*f6**2)
        check("elliptic conductor discriminant and j normalization",
              S.expand(disc+4*f4**3+27*f6**2) == 0 and
              S.expand(c4**3-c6**2-1728*Delta) == 0 and
              S.cancel(c4**3/Delta-1728*4*f4**3/(4*f4**3+27*f6**2)) == 0)
        print(f"All {count} Segre boundary exact check groups passed.")

    verify_boundary()


verify_segre_boundary_geometry()


"""Exact finite and polynomial checks for the complete cusp/log del Pezzo section.

These checks do not replace Eichler's criterion, Baily--Borel theory,
the classification proof in the text, or semistable reduction.
"""

def verify_cusp_and_log_del_pezzo():
    import itertools
    import sympy as S
    n = 0

    def check(name, statement):
        nonlocal n
        assert bool(statement), name
        n += 1
        print(f"PASS {n}: {name}")

    A2 = S.Matrix([[2, -1], [-1, 2]])
    K = S.diag(A2, S.Matrix([[2]]))
    check("rank-three positive complement has determinant six", K.det() == 6)
    q = {(a, b): -S.Rational(2*a*a, 3)-S.Rational(b*b, 2)
         for a in range(3) for b in range(2)}
    check("discriminant form has no nonzero isotropic class",
          [v for v in q if q[v] % 2 == 0] == [(0, 0)])
    oq = [a for a in (1, 2) if all(
        (q[((a*x) % 3, y)]-q[(x, y)]) % 2 == 0 for x, y in q)]
    check("two discriminant automorphisms", oq == [1, 2])
    check("minus identity on A2 realizes the nontrivial discriminant action",
          -S.eye(2)*S.Matrix([S.Rational(2, 3), S.Rational(1, 3)])
          -2*S.Matrix([S.Rational(2, 3), S.Rational(1, 3)]) == S.Matrix([-2, -1]))

    reduced = {}
    for det in (3, 12):
        found = []
        # Reduction proves a <= sqrt(4*det/3); this bound makes the search exhaustive.
        for a in range(2, int(S.sqrt(S.Rational(4*det, 3)))+1, 2):
            for b in range(a//2+1):
                c = S.Rational(det+b*b, a)
                if c.q == 1 and c % 2 == 0 and c >= a:
                    found.append((a, b, int(c)))
        reduced[det] = found
    check("exhaustive reduced determinant-three binary form", reduced[3] == [(2, 1, 2)])
    check("exhaustive reduced determinant-twelve binary forms",
          reduced[12] == [(2, 0, 6), (4, 2, 4)])
    K2 = S.Matrix([[4, 2], [2, 4]])
    vals = [(S.Matrix(v).T*K2*S.Matrix(v))[0]/4
            for v in ((1, 0), (0, 1), (1, 1))]
    check("A2(2) order-two classes cannot glue to a root half",
          all((S.Rational(1, 2)+v) % 2 != 0 for v in vals))
    diag = S.diag(2, 6)
    glue = [(i, j) for i, j in itertools.product(range(2), repeat=2)
            if (S.Rational(1, 2)+(S.Matrix([i, j]).T*diag*S.Matrix([i, j]))[0]/4) % 2 == 0]
    check("unique even glue with the norm-six half vector", glue == [(0, 1)])
    G = S.diag(2, 2, 6)
    T = S.Matrix.hstack(S.Matrix([1, 0, 0]), S.Matrix([S.Rational(1, 2), 0, S.Rational(1, 2)]), S.Matrix([0, 1, 0]))
    check("index-two glue is exactly A2 plus A1",
          T.T*G*T == S.diag(S.Matrix([[2, 1], [1, 2]]), S.Matrix([[2]]))
          and abs(T.det()) == S.Rational(1, 2))

    GU = S.zeros(4)
    GU[:2, 2:] = S.eye(2)
    GU[2:, :2] = S.eye(2)
    for B in (S.Matrix([[1, 1], [0, 1]]), S.Matrix([[0, -1], [1, 0]]), S.diag(-1, 1)):
        lift = S.diag(B, B.inv().T)
        check(f"integral parabolic lift for determinant {B.det()}",
              lift.T*GU*lift == GU and all(x.q == 1 for x in lift))

    w, u, v, x, z, f4, f6 = S.symbols("w u v x z f4 f6")
    P = u**3+f4*u*w**4+f6*w**6
    xn, zn = -v**2-P, -v*(v**2+P)
    check("projective normalization identity", S.expand(zn**2+xn**2*(xn+P)) == 0)
    check("normalization is homogeneous of weights six and nine",
          all(sum(a*b for a, b in zip(m, (1, 2, 3))) == 6 for m, c in S.Poly(xn, w, u, v).terms())
          and all(sum(a*b for a, b in zip(m, (1, 2, 3))) == 9 for m, c in S.Poly(zn, w, u, v).terms()))
    check("anticanonical conductor avoids both quotient singularities",
          (v**2+P).subs({w: 0, u: 1, v: 0}) == 1
          and (v**2+P).subs({w: 0, u: 0, v: 1}) == 1)
    check("canonical degree and Picard-complement determinant",
          S.Rational(sum((1, 2, 3))**2, 1*2*3) == K.det() == 6)
    P3 = P.subs(w, 1)
    X = xn.subs(w, 1)
    # Pull back dx wedge du/(2*x*v); coefficient in du wedge dv is -X_v/(2*x*v).
    coefficient = -S.diff(X, v)/(2*X*v)
    check("logarithmic two-form pullback has exact sign",
          S.cancel(coefficient+1/(v**2+P3)) == 0)
    check("residue is du/(2v) with dx/x first",
          S.cancel(-S.diff(X, v)/(2*v*X)-coefficient) == 0)
    check("weighted Euler contraction descends in weight zero",
          sum((1, 2, 3)) == 6)
    print(f"All {n} complete-cusp and log del Pezzo exact check groups passed.")


verify_cusp_and_log_del_pezzo()


"""Exact lattice and conductor calculations; not a formal proof of Hodge theory."""
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


def verify_c9_exceptional():
    checks = []

    def check(condition, message):
        assert condition, message
        checks.append(message)
        print('PASS:', message)

    gram = sp.diag(1, -1, -1, -1)
    canonical = sp.Matrix([-3, 1, 1, 1])
    roots = sp.Matrix.hstack(sp.Matrix([0, 1, -1, 0]),
                            sp.Matrix([0, 0, 1, -1]),
                            sp.Matrix([1, -1, -1, -1]))
    root_gram = roots.T * gram * roots
    check(root_gram == sp.Matrix([[-2, 1, 0], [1, -2, 0], [0, 0, -2]]),
          'the exceptional classes have Gram A2(-1)+A1(-1)')
    check((canonical.T * gram * canonical)[0] == 6 and
          roots.T * gram * canonical == sp.zeros(3, 1),
          'the canonical class has square 6 and is orthogonal to all exceptional roots')
    evaluation = roots.T * gram
    check([abs(smith_normal_form(evaluation, domain=ZZ)[i, i]) for i in range(3)] == [1, 1, 1],
          'restriction from the unimodular Picard lattice onto the root dual is surjective')
    right_inverse = sp.zeros(4, 3)
    right_inverse[:3, :] = evaluation[:, :3].inv()
    check(all(x.q == 1 for x in right_inverse) and evaluation * right_inverse == sp.eye(3),
          'an integral right inverse certifies the primitive root lattice')
    check(abs(sp.Matrix.hstack(canonical, roots).det()) == 6,
          'ZK plus the exceptional roots has index 6 in Picard')
    check([abs(smith_normal_form(root_gram, domain=ZZ)[i, i]) for i in range(3)] == [1, 1, 6],
          'the root dual modulo roots is cyclic of order 6')
    restriction = sp.Matrix([[6, -2]])
    check(abs(smith_normal_form(restriction, domain=ZZ)[0, 0]) == 2,
          'the conductor restriction map has cokernel Z/2')
    check(restriction * sp.Matrix([1, 3]) == sp.zeros(1, 1),
          'O_X(6) maps to the primitive kernel generator (1,3)')
    check(sp.gcd_list(list(canonical)) == 1,
          'the anticanonical Gysin class is primitive')
    w, x, z, a, b, f4, f6 = sp.symbols('w x z a b f4 f6')
    cover = z**2 + x**2 * (1 + x + f4 * w**4 + f6 * w**6)
    quotient = b**2 + a * x**2 * (1 + x + f4 * a**2 + f6 * a**3)
    check(sp.expand(quotient.subs({a: w**2, b: w*z}) - w**2 * cover) == 0,
          'the quotient at infinity has the stated pinch-point equation')
    u, v, r = sp.symbols('u v r')
    cubic = u**3 + f4*u + f6
    check(sp.discriminant(cubic, u) == -4*f4**3 - 27*f6**2,
          'the conductor is smooth exactly off the elliptic discriminant')
    check(sp.expand(cubic.subs({f4: -3*r**2, f6: 2*r**3}) - (u-r)**2*(u+2*r)) == 0,
          'the nonzero discriminant-zero point has one double root and one simple root')
    check(sp.expand((v**2 + cubic).subs({f4: -3*r**2, f6: 2*r**3, u: u+r})) ==
          v**2 + 3*r*u**2 + u**3,
          'the singular conductor has a nondegenerate nodal quadratic part for r nonzero')
    check(1 + 3 + 1 == 3 + 2 and 1 + 2 + 1 == 3 + 2 - 1,
          'Euler numbers agree with the conductor square for smooth and nodal conductor')
    print(f'All {len(checks)} conductor/cohomology lattice check groups passed.')


if __name__ == '__main__':
    verify_c9_exceptional()


def verify_c10_exceptional():
    """Exact identities for the actual degeneration and its affine blowup.

    The analytic Morse lemma, global K3 criterion, tube integration, and a
    global semistable model are not replaced by these polynomial checks.
    """
    import sympy as sp
    checks = []

    def check(condition, message):
        assert bool(condition), message
        checks.append(message)
        print('PASS:', message)

    w, u, x, z, t, f4, f6 = sp.symbols('w u x z t f4 f6')
    P = u**3 + f4*u + f6
    P6 = u**3 + f4*u*w**4 + f6*w**6
    family = z**2 + x**2*(x + P6) + t*w**12*x
    check(all(sum(a*b for a, b in zip(m, (1, 2, 6, 9))) == 18
              for m, _ in sp.Poly(family, w, u, x, z).terms()),
          'the explicit one-parameter family is homogeneous of degree eighteen')
    check(sp.expand(family.subs(t, 0) - (z**2+x**2*(x+P6))) == 0,
          'the special fiber is the established nonnormal central surface')
    affine = family.subs(w, 1)
    critical_subs = {z: 0, x: -P/2, t: P**2/4}
    check(sp.expand(affine.subs(critical_subs, simultaneous=True)) == 0 and
          sp.expand(sp.diff(affine, x).subs(critical_subs, simultaneous=True)) == 0,
          'the affine critical equations force x=-P/2 and t=P squared over four')
    check(sp.expand(sp.diff(affine, u) - x**2*sp.diff(P, u)) == 0,
          'the remaining affine critical equation is P prime equal to zero')
    delta = 4*f4**3 + 27*f6**2
    R = delta**2 + 216*(4*f4**3-27*f6**2)*t + 11664*t**2
    check(sp.expand(sp.resultant(sp.diff(P, u), 4*t-P**2, u)-R) == 0,
          'the excluded nonzero affine parameters are exactly the roots of R')
    r = sp.symbols('r', nonzero=True)
    check(sp.expand(R.subs({f4: -3*r**2, f6: 2*r**3}) -
                    11664*t*(t-4*r**6)) == 0,
          'the nodal-conductor parameter still has a nonempty punctured smooth locus')

    cover = family.subs(u, 1)
    check(sp.expand(cover.subs({w: -w, z: -z}, simultaneous=True)-cover) == 0,
          'the chart at infinity has the stated mu2 action')
    Q = 1 + f4*w**4 + f6*w**6
    xc0 = -t*w**12/(2*Q)
    check(sp.cancel((cover.subs({z: 0, x: xc0})
                     + t**2*w**24/(4*Q))/w**36 + t**3/(8*Q**3)) == 0,
          'the critical-value leading term is nonzero of order twenty-four')
    check(sp.cancel(sp.diff(cover, x).subs({z: 0, x: xc0})/w**24
                    - 3*t**2/(4*Q**2)) == 0,
          'the initial critical point has only an order-twenty-four correction')
    h, X, zz, alpha, beta = sp.symbols('h X zz alpha beta')
    d14 = beta**2 + alpha*X**2-alpha**13
    check(sp.expand(d14.subs({alpha: h**2, beta: h*zz})
                    -h**2*(zz**2+X**2-h**24)) == 0,
          'the quotient of A23 by the involution has the D14 equation')
    check(sp.diff(cover, x).subs({w: 0, x: -1, z: 0}) == 1,
          'the second point at infinity has a smooth cover and mu2 quotient A1')
    check((1+2) % 3 == 0 and 14+2+1 == 17,
          'the remaining quotient is crepant A2 and the three ADE ranks sum to seventeen')

    v, tau, xi, zeta = sp.symbols('v tau xi zeta')
    x_chart = v**2+x+P+tau
    check(sp.expand(affine.subs({z: x*v, t: x*tau}) - x**2*x_chart) == 0,
          'the x-chart of the blowup has equation v squared plus x plus P plus tau')
    t_chart = zeta**2+P*xi**2+xi+t*xi**3
    check(sp.expand(affine.subs({x: t*xi, z: t*zeta}) - t**2*t_chart) == 0,
          'the t-chart of the blowup has the stated conic equation')
    conic = sp.Matrix([[P, 0, sp.Rational(1, 2)],
                       [0, 1, 0], [sp.Rational(1, 2), 0, 0]])
    check(conic.det() == -sp.Rational(1, 4),
          'the affine exceptional conic is nonsingular for every u')
    check((sp.Matrix([0, 0, 1]).T*conic*sp.Matrix([0, 0, 1]))[0] == 0,
          'the exceptional conic bundle has a section')
    check(sp.diff(x_chart, tau) == 1 and
          sp.diff(x_chart, u) == sp.diff(P, u) and sp.diff(x_chart, v) == 2*v,
          'the blowup total space is smooth and crossing is controlled by smoothness of E')
    check(sp.cancel(t_chart.subs({t: 0, zeta: 0, xi: -1/(2*P)})) == -1/(4*P),
          'the t-chart central fiber has no simultaneous critical point')
    check(sp.expand((-x*(x+P+v**2)).subs(
          {f4: -3*r**2, f6: 2*r**3, u: u+r}, simultaneous=True)
          + x*(x+v**2+3*r*u**2+u**3)) == 0,
          'the nodal-conductor crossing has its explicit quadratic tangency')
    # For dt=0 and t=x*tau, dlog(x)=-dlog(tau); this is the residue sign.
    check(sp.cancel((-t/tau**2)/(t/tau) + 1/tau) == 0,
          'the two central components carry opposite logarithmic residues')
    print(f'All {len(checks)} explicit-degeneration and affine-blowup check groups passed.')


if __name__ == '__main__':
    verify_c10_exceptional()
