#!/usr/bin/env python3
"""Symbolic Gröbner-basis, unscaled Laurent, and multi-soliton sign-sum checks for PC-90204.

Run with `python3 -B hirota_all_orders_crosscheck.py` (assertions enabled). Recomputes
all transverse derivatives, cubic Gröbner bases, pole exclusions, and direct N-soliton
sign sums across plane, cylinder, and 3D dispersion models.
"""
import sys
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from random import Random
import sympy as S
from sympy.polys.rings import ring

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
x,y,s,t,a,b,c,d,g,m,r,e = S.symbols('x y s t a b c d g mu r e')
Q = S.Rational

def equal(left,right=0):
    z = S.cancel(left-right)
    if z != 0:
        raise AssertionError(z)

def sub(p,q):
    return tuple(v-w for v,w in zip(p,q))

def signed_terms(symbol,points):
    """Literal definition. No phase division and no simultaneous-sign reduction."""
    for signs in product([1,-1],repeat=len(points)):
        pts=[tuple(k*v for v in p) for k,p in zip(signs,points)]
        term=symbol(*(sum(col) for col in zip(*pts)))
        for i,j in combinations(range(len(points)),2):
            term *= signs[i]*signs[j]*symbol(*sub(pts[i],pts[j]))
        yield term

def sn(symbol,points):
    return sum(signed_terms(symbol,points))

def derivative(symbol,Y,degree):
    # Exact symmetric Lagrange differentiation on integer nodes [-h,h].
    # Only 3 symbol factors see the varied ordinate, so degree <= 3*degree.
    def f(k):
        return sn(symbol,[(i,Y(i)+(k if i==1 else 0)) for i in [1,2,4]])
    h=(3*degree+1)//2
    return sum(Q((-1)**(j-1)*comb(2*h,h-j),j*comb(2*h,h))*(f(j)-f(-j))
               for j in range(1,h+1))

def normal():
    dh=derivative(lambda u,v:u*u*(u*v-1)**2*(u*v-3),lambda k:Q(1,k),3)/2
    print('(4) half derivative',dh)
    equal(dh,Q(10969495627545,256))
    # Table 1 read in (u,c) coordinates, c=u^3-v, rather than (u,v).
    forms=[
      ('1', lambda u,w:u,0,m),
      ('3', lambda u,w:3*u**3-2*w,1,-2635*m-4608),
      ('5', lambda u,w:-3*u**5+4*u**2*w,1,-10415*m-54272),
      ('7', lambda u,w:-9*u**7+18*u**4*w-8*u*w*w,2,-5149555*m-31745536),
      ('9', lambda u,w:-135*u**9+360*u**6*w-288*u**3*w*w+64*w**3,3,
       -212534153035*m-1560667015168),
      ('I', lambda u,w:u**3-w,1,m),
      ('r', lambda u,w:(1+r)*u**3-r*w,1,(7360*m-2112)*r-1015*m+192)]
    cubic=lambda u,v:u**3-v
    vals=list(signed_terms(cubic,[(i,i**3) for i in [1,2,4]]))
    assert len(set(vals))==1 and vals[0]!=0
    M=vals[0]
    equal(M,-81*8**2*prod(i*i-j*j for i,j in combinations((1,2,4),2)))
    print('M',M)
    for name,H,j,want in forms:
        expr=H(x,x**3-y)
        equal(expr+H(-x,-x**3+y))
        assert H(x,0)!=0 and S.Poly(expr,x,y).degree(y)==j
        # The normalized derivative is affine in the exponent by the product rule.
        # Obtain it by interpolation on complete sums for exponents 1,3. Check 5 too.
        samples=[]
        for exponent in (1,3,5):
            def phi(u,v):
                z=cubic(u,v)
                return z**exponent*H(u,z)
            val=derivative(phi,lambda k:k**3,exponent+j)/(2*M**(exponent-1))
            samples.append(S.rem(S.expand(val),r**2-7*r+1,r))
        poly=S.expand(samples[0]+(m-1)*(samples[1]-samples[0])/2)
        equal(poly.subs(m,5),samples[2])
        content,pp=S.Poly(poly,m,r,domain=S.ZZ).primitive()
        equal(pp.as_expr(),want)
        print('(5)',name,'content',content,'primitive',pp.as_expr())
    assert S.Poly(r**2-7*r+1,r,domain=S.QQ).is_irreducible

def check_cubic_bases():
    # Extra test of [II] Proposition 6.10, (6.19), over QQ. Strip the common cubic.
    # Use all eight signs for the residual polynomial as well.
    for w in [3,5,7,9]:
        N=w//3
        B=S.symbols('b1:'+str(N+1))
        R,*coef=ring(' '.join(map(str,B)),S.QQ)
        def H(u,v):
            return R(u**w)+sum(f*u**(w-3*i)*(u**3-v)**i for i,f in enumerate(coef,1))
        eqs=[sn(H,[(u,u**3) for u in (1,i,j)]).as_expr()
             for i in range(2,8) for j in range(i+1,11)]
        assert len(eqs)==33
        basis=S.groebner(eqs,*B,domain=S.QQ,order='grevlex')
        z=B[0]
        expected={3:[(z+1)*(3*z+2)*(9*z*z+9*z+1)],5:[3*z+4],
                  7:[z+2,9*B[-1]-8],9:[3*z+8,15*B[min(1,N-1)]-32,135*B[-1]+64]}[w]
        assert basis==S.groebner(expected,*B,domain=S.QQ,order='grevlex')
        print('[II] 6.10 weight',w,'ideal generators',[S.factor(h) for h in basis])

def monomials():
    def low(j,W,parity):
        return {x**i*y**k for k in range(W) for i in range(W)
                if i+j*k<W and (i+k)%2==parity}
    assert low(2,4,0)=={1,x**2,x*y}
    assert low(3,5,1)=={x,x**3,y}
    assert low(3,3,1)=={x}
    assert low(3,4,0)=={1,x**2}
    assert low(3,6,0)=={1,x**2,x**4,x*y}
    # Additional stress on the two-weight maxima, in addition to the all-mu argument.
    for n in range(1,54,2):
        for W,top in [(3*n-3,{(0,n-1)}),(3*n+1,{(1,n),(0,n-1)}),(3*n+3,{(0,n+1)})]:
            S0=[(i,j) for j in range(W//3+1) for i in range(W-3*j+1) if (i+j)%2==0]
            mx=max(j-i for i,j in S0)
            assert set((i,j) for i,j in S0 if j-i==mx)==top
    print('Parity supports passed, plus two-weight stress through mu=53')
    # Two explicit degree drops, with fixed domain of multiplication (L=deg D+2).
    for f,J in [(x**5+y**2,3),(x**2+y**5,-1),(x*y**3+y**7,-1)]:
        mon=S.Poly(f,x,y)
        W=max(i+J*j for i,j in mon.monoms())
        D=sum(v*x**i*y**j*e**(W-i-J*j) for (i,j),v in mon.terms())
        L=mon.total_degree()+2
        assert S.Poly(D.subs(e,0),x,y).total_degree()<L-2
        basis=[x**i*y**j for i in range(L+1) for j in range(L+1-i)]
        cols=[S.Poly(D*q,x,y) for q in basis if S.total_degree(q)<=2]
        mat=S.Matrix([[p.coeff_monomial(v) for p in cols] for v in basis])
        assert all(mat.subs(e,k).rank()==6 for k in (0,1,-2))
        print('Lemma 1 example',D,'rank 6 at 0,1,-2')

B=(s-t)/(s+t)
J=(s*s-s*t+t*t)/(s*s+s*t+t*t)
def phase(P,h):
    den=P(s+t,h(s)+h(t))
    assert S.cancel(den)!=0
    return -P(s-t,h(s)-h(t))/den

def phase_tests():
    # Formula (2) as an identity in the ten independent argument values.
    # Use w=p+q+r, p-q, p-r, q-r etc, canonicalizing overall signs by evenness.
    vals={}
    def V(*point):
        key=tuple(point) if next(v for v in point if v)!=-1 else tuple(-v for v in point)
        if key not in vals:
            vals[key]=S.Symbol('p'+str(len(vals)))
        return vals[key]
    three=sn(V,[(1,0,0),(0,1,0),(0,0,1)])
    def pair(j):
        return V(1,j,1)*V(-1,0,1)*V(0,-j,1)+V(-1,-j,1)*V(1,0,1)*V(0,j,1)
    equal(three,2*(V(1,-1,0)*pair(1)+V(1,1,0)*pair(-1)))
    # (3) both orientations, both ends of row 2, general combination and repeated member.
    for H in [lambda u,z:z*(z-2),lambda u,z:u**2*(a+b*z*(z-4)),
              lambda u,z:u**2*(z-1)*(z-3),lambda u,z:u**4*(z-2)*(z-4),
              lambda u,z:u**6*(z-4)**2]:
        for coord in (0,1):
            equal(phase(lambda u,v:(u*v-1)*H((u,v)[coord],u*v),lambda z:1/z),B**2*J)
    def G(f):
        return S.expand(sum(f(1+k*(s+t))*f(1-k*s)*f(1-k*t) for k in [-1,1]))
    for f,expect in [(lambda z:z*z-1,2*s**2*t**2*(s+t)**2),
                 (lambda z:z**3-z,-6*s**2*t**2*(s+t)**2*(s*s+s*t+t*t-3))]:
        pol=G(f)
        equal(pol,expect)
        print('(7)',S.factor(pol))
    for k in range(2,10):
        p=S.Poly(G(lambda z:z**k+a*z**(k-2)-(a+1)*z**(k%2)),s,t)
        top=sum(v*s**i*t**j for (i,j),v in p.terms() if i+j==p.total_degree())
        equal(top,2*(s*t*(s+t))**k if k%2==0 else -2*k*(s*t*(s+t))**(k-1)*(s*s+s*t+t*t))
    print('(2), (3), (6) leading terms passed')
    cube=lambda z:z**3
    for term,want in [(lambda u,v:u**3-v,-B),(lambda u,v:u**2,B**2),
                      (lambda u,v:u**3-4*v,1/B)]:
        equal(-phase(term,cube),want)
    # 4.2. Obtain the denominator directly in the rational function field.
    def A(u,v):
        return ((u*u-1)*(u**3-v)+g*u)*(u**3-4*v+d*u)
    Y=lambda z:z**3+g*z/(z*z-1)
    equal((s*s-1)*(s**3-Y(s))+g*s)
    R=sum((s-h*t)**2*A(s+h*t,Y(s)+h*Y(t)) for h in [1,-1])
    n,den=S.fraction(S.cancel(R))
    equal(den,(s**2-1)**2*(t**2-1)**2)
    p=S.Poly(n,s,t).exquo(S.Poly(2*s*s*t*t*(s*s-t*t)**2,s,t,domain=S.ZZ[d,g]))
    row=[p.coeff_monomial(q) for q in [s**4*t**4,s**4*t**2]]
    assert row==[6*d-18,-12*d-15*g+36] and S.solve(row,[d,g])=={d:3,g:0}
    print('4.2 full obstruction',p.as_expr())

def cubic_laurent():
    # No use of u=T^-2 to form the symbol. Substitute unscaled points directly,
    # clearing the denominator T for each coordinate, and homogenize the
    # entire ordinary symbol to degree 10. The sum now has the multiplier T^40.
    # Read off T^78 and T^76 from this ordinary polynomial.
    R,T,_,_,_=ring('T,a,b,c',S.QQ)
    F=x**3-y
    for idx,H in enumerate([F*F,(x**3-4*y)*(x**3+2*y)]):
        P=(x*F+1)*(H+a*x**4+b*x*y+c*x**2)
        terms=[(i,j,R.from_expr(coef))
               for (i,j),coef in S.Poly(P,x,y).terms()]
        def homog(X,Y):
            return sum(q*X**i*Y**j*T**(10-i-j) for i,j,q in terms)
        linear,quadratic=[],[]
        for ks in [(1,2,4),(1,3,5)]:
            val=sn(homog,[(T**2*k,T**4*k**3+S.QQ(1,k)) for k in ks])
            assert val.degree(T)==78
            def coeff(z):
                return sum(S.Rational(v.numerator,v.denominator)*a**i*b**j*c**k
                          for (n,i,j,k),v in val.items() if n==z)
            linear.append(coeff(78))
            quadratic.append(coeff(76))
        def normalize(f):
            q=S.Poly(f,a,b,c,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1]
            return q.monic().clear_denoms(convert=True)[1].as_expr()
        L=list(map(normalize,linear))
        sublist=S.solve(L,[b,a],dict=True)
        assert len(sublist)==1
        reduced=[normalize(q.subs(sublist[0])) for q in quadratic]
        if idx==0:
            assert L==[274*a-185*b,1027*a-701*b]
            assert S.linear_eq_to_matrix(L,a,b)[0].det()==-2079
            assert reduced==[32*c+891,15*c+704]
        else:
            assert L==[4*a+b]*2 and sublist==[{b:-4*a}]
            assert reduced==[753688*c-42951927,1746645*c-205038838]
        assert S.gcd(*reduced)==1
        assert list(S.groebner(linear+quadratic,a,b,c,domain=S.QQ))==[1]
        for i in range(2):
            print('(8) row',2*idx+i+1,'linear',L[i],'raw quadratic',normalize(quadratic[i]),
                  'reduced',reduced[i])

def fixed_phase():
    h=lambda v:-v/(1+v*v)
    W=lambda u,v:(1+u*u)*v+u
    K=lambda u,v:a*u+b*v*(u*v+2)
    equal(h(s),h(1/s))
    equal(W(s,h(s)))
    equal(W(s-t,h(s)-h(t)),s*t*(s-t)*(s*s-s*t+t*t+3)/((1+s*s)*(1+t*t)))
    equal(phase(lambda u,v:W(u,v)*K(u,v),h),
          B**2*(s*s-s*t+t*t+3)/(s*s+s*t+t*t+3))
    equal(K(s+t,h(s)+h(t))/(s+t),K(s-t,h(s)-h(t))/(s-t))
    # Formal first variations at infinity and zero, treating the leading
    # functions as indeterminates. Multiply by t^(-m) at infinity with t=1/e.
    U,V=S.Function('U'),S.Function('V')
    Y=S.Symbol('Y')
    f=(1+s*e)**m*U(Y+h(1/e).cancel())+e*(1+s*e)**(m-1)*V(Y+h(1/e).cancel())
    coef=S.diff(f,e).subs(e,0).doit()
    equal(coef,m*s*U(Y)-U(Y).diff(Y)+V(Y))
    equal(coef-coef.subs(s,1/s),m*(s-1/s)*U(Y))
    f=U(Y+h(t))+S.diff(U(Y),Y).subs(Y,Y+h(t))/(s+t)
    first=S.diff(f,t).subs(t,0).doit()
    equal(first,(1+1/s**2)*(h(s)*U(Y).diff(Y,2)-U(Y).diff(Y)))
    n=S.Symbol('n',integer=True,nonnegative=True)
    equal(S.simplify((Y*S.diff(Y**n,Y,2)-S.diff(Y**n,Y))*Y),n*(n-2)*Y**n)
    # Independent finite linear-system cross-check through total degree 11.
    mons=[(i,q-i) for q in range(1,12,2) for i in range(q+1)]
    def row(u,v):
        return [(u-v)*(u+v)**i*(h(u)+h(v))**j-(u+v)*(u-v)**i*(h(u)-h(v))**j
                for i,j in mons]
    A=S.Matrix([row(S.Integer(i),S.Integer(j)) for i,j in combinations(range(1,14),2)])
    basis=[S.Matrix([S.Poly(z,x,y).nth(i,j) for i,j in mons]) for z in [x,y*(x*y+2)]]
    assert all((A*v).is_zero_matrix for v in basis)
    # A maximal minor nonzero modulo 65537 gives a lower bound over Q.
    from sympy.polys.matrices import DomainMatrix
    prime=65537
    mod=[[int(v.p)*pow(int(v.q),-1,prime)%prime for v in w] for w in A.tolist()]
    assert DomainMatrix.from_list(mod,S.GF(prime)).rank()==len(mons)-2
    print('5.2 jets',coef,first,'linear test',A.shape,'rank',len(mons)-2)

def degrees():
    # Generate possible degrees and weights by expanding the actual pure symbols.
    Z=x*y
    ys=[Z*(Z-2),x*x,x*x*Z*(Z-4),x**4*(Z-2)*(Z-4),x**6*(Z-4)**2]
    table=set()
    for q in ys:
        for P in [(Z-1)*q,(Z-1)*q.xreplace({x:y,y:x})]:
            p=S.Poly(P,x,y)
            weights={i-j for i,j in p.monoms()}
            assert len(weights)==1
            table.add((weights.pop(),p.total_degree()))
    print('(3) weight and degree',sorted(table))
    for d0 in [4,6,8,10,12,14,16,18]:
        possible=set()
        for w,D in table:
            if D>d0: continue
            lo=(d0-w)//2
            # A degree-d0 pure edge term pins M. Without it the bound is strict.
            for M in ([lo] if d0==D else range(lo+1,d0+1)):
                if M>=1: possible.add((M,w))
        triples=[z for z in combinations_with_replacement(sorted(possible),3)
                 if sum(i for i,_ in z)<=d0]
        print('degree',d0,'sorted feasible triples',triples)
        if d0 in [10,12]:
            assert triples and all(z.count((3,d0-6))>=2 for z in triples)
        elif d0>4:
            assert not triples
    U,V,H,drift,alpha,beta,qx,qy=S.symbols('U V H drift alpha beta qx qy')
    for D,roots,expected in [(10,[1,2,4],-7),(12,[1,4,4],-9)]:
        leading=x**(D-6)*prod(x*y-k*a for k in roots)
        coeff=S.Poly(leading,x,y).nth(D-4,2)
        equal(coeff,expected*a)
        M=D-3
        support=[(i,j) for i in range(D+1) for j in range(D+1-i)
                 if i-j<=D-6 and (i+j)%2==0]
        assert set(z for z in support if z[0]>=M-1)=={(M,3),(M-1,2),(M-1,4)}
        def jet(u,v):
            # All lower terms have an e^2 multiplier at least. Use a free
            # coefficient of e^2 in the ordinate to detect unwanted dependence.
            z=v+a*e+drift*e**2
            q=(1+u*e)**M*z**3+e*(1+u*e)**(M-1)*(coeff*z**2+H*z**4)
            equal(q.subs(e,0),v**3)
            equal(q.diff(e).subs(e,0),v**3*(M*u+H*v)+(3*a+coeff)*v**2)
            return q
        expr=sum(jet(k*(U+V),k*(s+t))*jet(-k*U,-k*s)*jet(-k*V,-k*t) for k in (1,-1))
        equal(expr.subs(e,0))
        G=S.factor(expr.diff(e).subs(e,0))
        equal(G,-2*(3*a+coeff)*s**2*t**2*(s+t)**2*(s*s+s*t+t*t))
        equal(G.subs(t,-t)/G,B**2*J)
        print('degree',D,'c',coeff,'first correction',G)
    def R(v,w):
        return ((v-w)/(v+w))**2*(v*v-v*w+w*w)/(v*v+v*w+w*w)
    p=a*e+drift*e**2
    q=alpha*qx+beta*qy
    diff=R(p,qy)-R(alpha+beta*e*p,e*q)
    equal(diff.subs(e,0))
    equal(diff.diff(e).subs(e,0),6*(q/alpha-a/qy))
    print('Two-projection comparison passed')

def direct():
    # Positive examples. y^2=x^2*(1+x^2) is rationally parametrized via z-1/z.
    parab=lambda x,y:x**4-y*y
    cubic=lambda x,y:(x**3-y)*(x**3+2*y)
    quint=lambda x,y:x*(x**5-y)
    hyp=lambda x,y:(x*y-1)*x**6*(x*y-4)**2
    exceptional=lambda x,y:(x*y-1)*(x*x+3*x*y+3*y*y)
    W=lambda x,y:((1+x*x)*y+x)*(x+y*(x*y+2))
    quart=lambda x,y:x**4+x*x-y*y
    odd=lambda x,y:x*(x**3-y**3+x+2*y)
    cone=lambda x,y,z:x*z-y*y
    kp=lambda x,y,z:x**4-4*x*z+3*y*y
    e6=lambda x,y,z:x**6-5*x**3*y-5*y*y+9*x*z
    e2=lambda x,y,z:x**3*y-3*x*x-y*z
    cyl=lambda x,y,z:z*(x**3-y)
    # First, rational checks over Q in characteristic zero.
    xs=list(map(S.Integer,[2,3,6,10,17]))
    exact=[(parab,[(u,u*u) for u in xs]),(cubic,[(u,u**3) for u in xs]),
           (hyp,[(u,1/u) for u in xs]),(exceptional,[(u,1/u) for u in xs]),
           (W,[(u,-u/(1+u*u)) for u in xs]),
           (quart,[((u-1/u)/2,(u**2-u**(-2))/4) for u in xs]),
           (cyl,[(u,u**3,u*u+3) for u in xs]),
           (cone,[(1,u,u*u) for u in xs]),
           (kp,[(u,u+1,(u**4+3*(u+1)**2)/(4*u)) for u in xs])]
    for fun,points in exact:
        assert all(fun(*p)==0 for p in points)
        for n in [3,4,5]:
            terms=list(signed_terms(fun,points[:n]))
            assert any(terms) and sum(terms)==0
    print('Characteristic zero:',3*len(exact),'exact S_N checks at N=3,4,5')
    rng=Random(90204)
    count=collisions=term_count=0
    for prime in [1009,10007]:
        assert S.isprime(prime)
        def inv(x):
            return pow(x,-1,prime)
        def draw():
            return rng.randrange(1,prime)
        def affine_cubic_points():
            # Enumerate x^3+x = y^3-2y for the centered, three-end odd cubic.
            values={}
            for j in range(1,prime):
                values.setdefault((j**3-2*j)%prime,[]).append(j)
            return [(i,j) for i in range(1,prime) for j in values.get((i**3+i)%prime,[])]
        choices=affine_cubic_points()
        def oddpt():
            return rng.choice(choices)
        def quadpt():
            u=draw()
            return ((u-inv(u))*inv(2)%prime,(u*u-inv(u)**2)*inv(4)%prime)
        def wpt():
            u=draw()
            while (1+u*u)%prime==0:
                u=draw()
            return (u,-u*inv(1+u*u)%prime)
        def graph(h):
            def pt():
                u=draw()
                return (u,h(u)%prime)
            return pt
        def surf(h):
            def pt():
                u,v=draw(),draw()
                return (u,v,h(u,v)%prime)
            return pt
        base=[('1-parabola',parab,graph(lambda u:u*u)),
              ('1-cubic',cubic,graph(lambda u:u**3)),
              ('1-quintic',quint,graph(lambda u:u**5)),
              ('2-high',hyp,graph(inv)),('2-exceptional',exceptional,graph(inv)),
              ('3-W',W,wpt),('4-quartic',quart,quadpt),('5-odd',odd,oddpt)]
        cases=base+[(key+'-cylinder',lambda x,y,z,f=f:f(x,y),
                     lambda gen=gen:gen()+(draw(),)) for key,f,gen in base]
        cases += [('5-flat-linear',cyl,lambda:base[1][2]()+(draw(),)),
                  ('3D-cone',cone,surf(lambda u,v:v*v*inv(u))),
                  ('3D-KP',kp,surf(lambda u,v:(u**4+3*v*v)*inv(4*u))),
                  ('3D-E6',e6,surf(lambda u,v:(5*v*v+5*u**3*v-u**6)*inv(9*u))),
                  ('3D-E2',e2,surf(lambda u,v:(u**3*v-3*u*u)*inv(v)))]
        for label,f,gen in cases:
            for trial in range(6):
                # Genuine cancellations required in the ordinary samples.
                for attempt in range(100):
                    pts=[gen() for _ in range(5)]
                    assert all(f(*z)%prime==0 for z in pts)
                    rows=[[v%prime for v in signed_terms(f,pts[:n])] for n in [3,4,5]]
                    assert all(sum(row)%prime==0 for row in rows),(label,prime,pts)
                    if all(all(row) for row in rows):
                        break
                else:
                    raise AssertionError('No generic sample '+label)
                count+=len(rows)
                term_count+=sum(map(len,rows))
                if trial==0:
                    for n in [3,4,5]:
                        assert sn(f,pts[:n-1]+pts[:1])%prime==0
                        collisions+=1
            print('F',prime,label,'6 generic and 1 repeated sample per N passed')
        # Negative controls, including an even cubic multiplicity, a parabolic
        # extra factor, a flat variable, and the wrong branch of a W solution.
        rep=lambda u,v:u*(u**3-v)**3
        pts=[(i,i**3) for i in [1,2,3,4]]
        assert sn(rep,pts[:3])%prime==0 and sn(rep,pts)%prime!=0
        print('Repeated factor control S3,S4 mod',prime,0,sn(rep,pts)%prime)
        def rank3(x,y,z):
            q=x*y+z*z
            return q*(q-1)*(q-2)
        controls=[
            ('extra parabola',lambda u,v:parab(u,v)*(u**4-4*v*v),base[0][2]),
            ('even mu',lambda u,v:(u**3-v)**2,base[1][2]),
            ('W flat',lambda u,v,w:((1+u*u)*v+u)*(u+w),lambda:wpt()+(draw(),)),
            ('W other',lambda u,v:((1+u*u)*v+u)*v*(u*v+2),graph(lambda u:-2*inv(u))),
            ('rank 3 off origin',rank3,lambda:(lambda u,v:(u,(1-v*v)*inv(u)%prime,v))(draw(),draw()))]
        for tag,f,gen in controls:
            pts=[gen() for _ in range(3)]
            assert all(f(*pt)%prime==0 for pt in pts)
            val=sn(f,pts)%prime
            assert val!=0,(tag,pts)
            print('Negative control',tag,pts,'S3',val)
    print('Accepted finite-field generic sums',count,'nonzero terms',term_count,'collision checks',collisions)

if __name__=='__main__':
    print('Python',sys.version.split()[0],'SymPy',S.__version__)
    normal()
    check_cubic_bases()
    monomials()
    phase_tests()
    cubic_laurent()
    fixed_phase()
    degrees()
    direct()
    print('ALL HIROTA CROSS-CHECKS PASSED')
