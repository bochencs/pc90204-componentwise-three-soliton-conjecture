#!/usr/bin/env python3
"""Offline exact checks for the finite computations in PROOF.md.
The argument for arbitrary dimensions, degrees and N is in the manuscript.
Run with Python 3.12 + SymPy, or add --lean to also check PC90204.lean.
"""
import sys
import subprocess
from pathlib import Path
from itertools import product, combinations
from math import prod
import sympy as S

def check(x, msg):
    if not x:
        raise ArithmeticError(msg)

def equal(x, y, msg):
    v = S.cancel(x-y)
    if v != 0:
        raise ArithmeticError(f"{msg}: difference {v}")

x, y, s, t, a, b, c, d, g, m, r, e = S.symbols("x y s t a b c d g m r e")
z = x*y
F = x**3-y
types = [x, x**3+2*y, x**2*(x**3-4*y),
         x*(x**3-4*y)*(x**3+2*y), (x**3-4*y)*(x**6+28*x**3*y+16*y**2),
         y, x**3+r*y]
def arguments(ps):
    # At N=3 the product of all pair sign multipliers is one.
    for signs in product((-1,1), repeat=3):
        signed = [(k*u,k*v) for k,(u,v) in zip(signs,ps)]
        yield [tuple(map(sum, zip(*signed)))] + [(u-w,v-h) for (u,v),(w,h) in combinations(signed,2)]

def ev(H,p):
    return H.xreplace({x:p[0], y:p[1]})

def normal_tests():
    # Dual numbers give just the first derivative. Triple 1,2,4.
    expected = [m, -2635*m-4608, -10415*m-54272, -5149555*m-31745536,
                -212534153035*m-1560667015168, m, (7360*m-2112)*r-1015*m+192]
    def jet(H,ps):
        fs=[S.Poly(ev(H,u),e) for u in ps]
        return prod(f.nth(0) for f in fs), sum(
            f.nth(1)*prod(h.nth(0) for j,h in enumerate(fs) if i!=j)
            for i,f in enumerate(fs))
    for H,want in zip(types,expected):
        total=0
        points=[(k,k**3+(e if k==1 else 0)) for k in (1,2,4)]
        for args in arguments(points):
            M,M1=jet(F,args)
            T,T1=jet(H,args)
            equal(M,-81*8**2*(1-4)*(1-16)*(4-16),"cubic product")
            total+=m*M1*T+M*T1
        reduced=S.rem(S.expand(total/2),r**2-7*r+1,r)
        primitive=S.Poly(reduced,m,r,domain=S.ZZ).primitive()[1].as_expr()
        equal(primitive,want,"cubic transverse derivative")
    points=[(k,S.Rational(1,k)+(e if k==1 else 0)) for k in (1,2,4)]
    half=sum(jet((z-1)**2*x**2*(z-3),args)[1] for args in arguments(points))/2
    equal(half,S.Rational(10969495627545,256),"double hyperbola")
    print("Transverse derivative tests passed for seven cubic rows and the double hyperbola")

def phase_tests():
    R=(s-t)/(s+t)
    J=(s**2-s*t+t**2)/(s**2+s*t+t**2)
    def phase(P,fun):
        return -ev(P,(s-t,fun(s)-fun(t)))/ev(P,(s+t,fun(s)+fun(t)))
    for H in [x**2*(a+b*z*(z-4)),z*(z-2),x**4*(z-2)*(z-4),x**6*(z-4)**2]:
        equal(phase((z-1)*H,lambda u:1/u),R**2*J,"centered phase")
    equal(phase(F*types[2],lambda u:u**3),R**2,"T5 phase")
    def pole(L):
        return L(s+t)*L(-s)*L(-t)+L(-s-t)*L(s)*L(t)
    q=pole(lambda u:(1+u)**2-1)
    w=pole(lambda u:(1+u)**3-(1+u))
    equal(q,2*s**2*t**2*(s+t)**2,"quadratic pole")
    equal(w,-6*s**2*t**2*(s+t)**2*(s**2+s*t+t**2-3),"cubic pole")
    W=(x**2-1)*y-x
    equal(phase(W*(a*x+b*y*(x*y-2)),lambda u:u/(u**2-1)), w.subs(t,-t)/w,"W pair")
    equal((s+t)**3*s**3*t**3*(1/(s+t)-1/s-1/t),
          -s**2*t**2*(s+t)**2*(s**2+s*t+t**2),"first correction")
    equal(S.diff((R**2*J).subs(t,1),s).subs(s,0),-6,"phase derivative")
    print("Centered, shifted and cubic phase identities passed")

def cubic_poles():
    def Y(u):
        return u**3+g*u/(u**2-1)
    P=((x**2-1)*F+g*x)*(x**3-4*y+d*x)
    lhs=ev(P,(s-t,Y(s)-Y(t)))*(s+t)**2+ev(P,(s+t,Y(s)+Y(t)))*(s-t)**2
    adj=S.cancel(lhs*(s**2-1)**2*(t**2-1)**2/(2*s**2*t**2*(s-t)**2*(s+t)**2))
    poly=S.Poly(adj,s,t)
    equal(poly.nth(4,4),6*d-18,"shifted pole leading")
    equal(poly.nth(4,2),-12*d-15*g+36,"shifted pole next")
    equal(poly.nth(4,2).subs(d,3),-15*g,"shifted pole obstruction")

    def primitive(h):
        return S.Poly(h,a,b,c,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()
    for label,H,sub,expected in [
        ("one",F**2,{a:0,b:0},[(274*a-185*b,32*c+891),(1027*a-701*b,15*c+704)]),
        ("seven",types[3]/x,{b:-4*a},[(4*a+b,753688*c-42951927),(4*a+b,1746645*c-205038838)])]:
        H=S.cancel(H)
        for ks,(l,q) in zip([(1,2,4),(1,3,5)],expected):
            # Scale each point by (T^-1,T^-3) and let e=T^-2.
            ps=[(k,k**3+e**2*S.Rational(1,k)) for k in ks]
            P=(x*F+e**2)*(H+e*(a*x**4+b*x*y)+e**2*c*x**2)
            residual=S.Poly(0,e)
            for args in arguments(ps):
                residual+=prod(S.Poly(ev(P,pt),e) for pt in args)
            equal(residual.nth(0),0,"zero order")
            second = residual.nth(2).subs(sub,simultaneous=True)
            for h,u in [(residual.nth(1),l),(second,q)]:
                v=primitive(h)
                check(v==u or v==-u,f"unexpected scaled coefficient {v}, expected {u} up to sign")
        eq1,eq2=[pair[0] for pair in expected]
        if label=="one":
            equal(S.det(S.Matrix([[p.coeff(a),p.coeff(b)] for p in (eq1,eq2)])),-2079,"rank two")
        else:
            for l in (eq1,eq2):
                equal(l.subs(sub),0,"line elimination")
        q1,q2=[pair[1] for pair in expected]
        check(S.gcd(q1,q2)==1,"inconsistent second equations")
        print(f"Row {label} forces incompatible c values", *[-q.subs(c,0)/q.coeff(c) for q in (q1,q2)])
    print("Both cubic pole exclusions passed using all eight signs")

def degrees():
    # Before D=14. The manuscript proves the tail by an inequality.
    for D in (6,8,10,12):
        permitted=set()
        for w,h in [(6,3),(4,3),(2,3),(2,1),(0,3),(-2,3),(-2,1),(-4,3),(-6,3)]:
            top=abs(w)+2*h
            if top>D: continue
            for M in range(1,D+1):
                if D-2*M>w: continue
                if (D-2*M==w)!=(D==top): continue
                permitted.add((M,w))
        triples=[tr for tr in product(permitted,repeat=3) if sum(M for M,_ in tr)<=D]
        if D<10:
            check(not triples,"infeasible small degrees")
        else:
            check(triples and all(sum(k==(3,D-6) for k in tr)>=2 for tr in triples),"two saturated directions")
    print("Multiplicity count passed for degrees 6, 8, 10 and 12")

if __name__=='__main__':
    if sys.argv[1:] not in ([],["--lean"]):
        raise SystemExit("usage: verify_pc90204.py [--lean]")
    normal_tests()
    phase_tests()
    cubic_poles()
    degrees()
    if "--lean" in sys.argv:
        sys.stdout.flush()
        subprocess.run(["/bin/sh","lean_run.sh"],cwd=Path(__file__).resolve().parent,check=True)
        print("Lean support lemmas passed")
    print("ALL VERIFICATION CHECKS PASSED")
