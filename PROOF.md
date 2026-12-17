# A reduction at infinity for the componentwise three-soliton conjecture

**PC-90204 · Nonlinear waves and Hirota bilinear equations**

## 1. Statement and proof structure

All polynomials and varieties are over $\mathbb C$. For $P\in\mathbb C[z_1,\ldots,z_s]$ and $N\ge 1$ put
$$
 S_N[P](p_1,\ldots,p_N)=
 \sum_{\sigma\in\{\pm1\}^N}P\left(\sum_i\sigma_i p_i\right)
 \prod_{i<j}\big[\sigma_i\sigma_j P(\sigma_i p_i-\sigma_j p_j)\big].
$$
Write 3SC for vanishing of $S_3$ on the cube of the specified set, and NSC for the corresponding $N$-fold identity. In the three-point expression the sign multipliers have product one. A simple factor has multiplicity one in the polynomial ring.

**Theorem.** Let $s\ge2$, $0\ne P$ be even under simultaneous negation, $P(0)=0$, and $C$ a simple irreducible factor of degree at least two. If 3SC holds on $V=V(C)$, NSC holds on $V$ for every $N\ge4$.

We prove the following stronger reduction in the plane, in linear coordinates (no translation). Under the hypotheses, at least one of these cases holds, up to nonzero scalar factors.

1. The curve is a polynomial graph through zero.
2. It is $xy=1$.
3. It is $W=(1+x^2)y+x=0$, and $P=W[\alpha x+\beta y(xy+2)]$.
4. $P=C$.
5. $C$ is odd, vanishes at zero and $P=\ell C$ for a homogeneous linear form $\ell$.

In particular **the only plane possibility missing the origin is a centered hyperbola**. We prove the list first. For a component missing zero in higher dimensions, its plane sections through one carefully chosen point reconstruct a single quadratic form. For cylinders it matters that the third case above has the same pair ratio for every cofactor in the displayed family.

The argument uses the proved results in [I–III] listed below. It needs no 3SC on any cofactor, no genericity assumption on the chosen factor beyond the hypotheses, and no assertion that the 3SC extends to a union of arbitrary components. In particular it avoids the mixed-triple problem in [III, §10.1].

### 1.1. Inputs from the literature

We record the precise prior results used so the reductions can be checked independently of the notation of those papers. We use the stated classification and all-orders theorems as prior results. The reductions from the general hypotheses to those results are proved below.

* [II, Corollary 9.19] gives the possible **edge directions** of the Newton polygon of a nonlinear irreducible plane factor carrying 3SC, even without simplicity. They are parallel to
  $$
  (1,0),(0,1),(1,1),(1,-1),(j,-1),(1,-j),\quad j=2,3,5.
  $$
  Here and below the hypotheses on $P$ are as in the theorem. This restriction can be used in any linear coordinates.
* We use the weighted classifications on a centered hyperbola [I, Theorem 9.14] and a cubic graph [II, Theorem 6.2, Table 1 and Proposition 6.10], including the cases of **arbitrary multiplicity**. Their needed forms are written out in §3. For growing branches we use [II, Theorem 9.6 and the paragraph on $m=2$ there], detailed in §4. These results concern the symbol on the given component, including its cofactor.
* [II, Corollary 9.3] settles polynomial graphs, also with extra variables, and forces a graph in this setting to pass through zero. [I, Theorem 9.15] settles even irreducible quadrics in any dimension. [II, Proposition 9.25] gives all orders and the common phase for the family in case 3. [III, Theorems 1.2 and 1.6] give all orders respectively for an irreducible even symbol and for the product of a nonlinear irreducible odd polynomial and a homogeneous linear form.
* [II, Theorem 3.1] handles homogeneous irreducible nonlinear components in any dimension. [III, Theorem 1.4(b)] gives all orders for nonhomogeneous simple components through zero with at least three essential variables, meaning the least number of linear forms in which their equation can be written. We do not invoke [III, Theorem 1.7(b)], which has a whole-variety hypothesis.

The Newton polygon here is the convex hull of the exponents with nonzero coefficients. A general point means one in a suitable dense Zariski open set. All linear changes used below preserve the hypotheses by simultaneous substitution in every argument of the sign sum.

The use of an affine asymptote to determine the phase, and the fixed-phase calculation for $W$, build on [P]. We include the details. Weighted limits, transverse differentiation on the cubic, and the degree count at centered ends build on [II, §§9.1–9.5]. The additional steps here include retaining the multiplicities of the limiting equation in the three argument blocks, excluding the two rational cubic pole configurations, using two forced phases in the three-direction case, and the reduction from an arbitrary displaced asymptote to a single graph.

## 2. Three preliminary observations

### 2.1. Keeping multiplicities in a limit

For an integral weight $\omega=(\omega_1,\omega_2)$, write $w(G)=\max\{\omega\cdot\alpha:[z^\alpha]G\ne0\}$, and $G^\omega$ for the sum of the terms attaining this maximum. In particular $(GH)^\omega=G^\omega H^\omega$, because the product of the highest parts is nonzero. Define the reduced equation
$$
 D=C \quad\text{if } C(-z)\sim C(z),\qquad
 D=C(z)C(-z)\quad\text{otherwise},
$$
where $\sim$ means proportional. It divides $P$. Negating one argument of $S_N$ multiplies it by $(-1)^{N-1}$ by reindexing that sign, so $S_3[P]$ vanishes on $V(D)^3$.

**Lemma 1.** In the polynomial ring on three separate plane arguments one has
$$
 S_3[P^\omega]\ \in
 (D^\omega(p_1),D^\omega(p_2),D^\omega(p_3)).
 \tag{1}
$$
Consequently, if $B^2\mid D^\omega$, then $S_3[P^\omega]$ and all its first partial derivatives vanish on $V(B)^3$.

**Proof.** Write $G_\epsilon(z)=\epsilon^{w(G)}G(\epsilon^{-\omega_1}z_1,\epsilon^{-\omega_2}z_2)$. Its coefficients are polynomials in $\epsilon$ and its value at zero parameter is $G^\omega$. For $\epsilon\ne0$ the simultaneous linear substitution gives vanishing of $S_3[P_\epsilon]$ on $V(D_\epsilon)^3$.

Let $U$ be the vector space of polynomials in one block of total degree at most $L$, with $L\ge\max(\deg D,3\deg P)$. Write $U_j$ for degree at most $j$. In $U$ the kernel of restriction to $V(D_\epsilon)$ is $E_\epsilon=D_\epsilon U_{L-\deg D}$ for $\epsilon\ne0$, since $D_\epsilon$ is squarefree, by the Nullstellensatz and additivity of degree. Choose a complement to $D^\omega U_{L-\deg D}$ in $U$. It remains complementary to $E_\epsilon$ near zero, by a basis determinant and injectivity of multiplication by every nonzero polynomial. Projection onto this complement along $E_\epsilon$ varies continuously up to zero. Functions in a basis of the complement are independent on $V(D_\epsilon)$ for nonzero small $\epsilon$, so their products on separate blocks are independent on its cube, by applying independence successively. Each momentum enters only the central value and two pair factors, so the degree bound on each block is $3\deg P$. Thus the tensor cube of the projection kills $S_3[P_\epsilon]\in U^{\otimes3}$. Passing to zero shows membership in the sum of the three tensor subspaces with a factor $D^\omega U_{L-\deg D}$, implying (1) even if the degree drops. Differentiating a representation in that ideal gives the last assertion. $\square$

This is stronger than simply restricting to the reduced limit in [II, Lemma 9.1]. In particular when $C$ and its negative are distinct, a sign-invariant factor common to their initial equations contributes at least twice.

### 2.2. Pair ratios and a third point

For an irreducible nonlinear plane curve write
$$
 A(p,q)=-P(p-q)/P(p+q).
$$
Both pair maps $V^2\to\mathbb C^2$ are dominant, since at smooth points with different tangent directions the differential has rank two. Such points exist, since constant tangent direction would make a fixed directional derivative of $C$ vanish along the curve, hence identically by degree, making the curve a line. Thus the quotient makes sense generically. All uses of $A$ below are rational identities. In particular, to evaluate along a possible exceptional locus one first clears denominators or uses a limit with nonzero leading denominator.

For any polynomial $H$ on the plane put
$$
 \mathcal F_H(p,q)=H(p+q)H(-p)H(-q)+H(-p-q)H(p)H(q).
$$
Fix the sign of the third point $r$ positive, which accounts for half the sum by simultaneous reversal. With $H(w)=P(r+w)$, the four terms of 3SC give
$$
 P(p-q)\mathcal F_H(p,q)+P(p+q)\mathcal F_H(p,-q)=0. \tag{2}
$$
We can rescale $H$ by any common scalar. If the first nonzero coefficient in an expansion of $\mathcal F_H(p,q)$ is $G(p,q)$, with the same expansion rule at $(p,-q)$, we get $A(p,q)=G(p,-q)/G(p,q)$. We will use this when both coefficients are generically nonzero.

### 2.3. Exhausting directions at infinity

Every distinct factor of the top ordinary homogeneous part $C_e$, $e=\deg C$, gives a direction. Take coordinates with this direction $y=0$, of multiplicity $k$ in $C_e$. For $x=T\to+\infty$, exactly $k$ roots of $C(T,y)$, counted with multiplicity, have $y/T\to0$. Indeed $T^{-e}C(T,Tv)\to C_e(1,v)$, with a zero of order $k$ at $v=0$. Apply the argument principle on a sufficiently small circle about zero. The roots are distinct for generic $T$ by separability and irreducibility.

For clarity, all the asymptotic tests can be made on subsequences. At a root with $y=o(T)$, $y\ne0$ for large $T$ since $y\nmid C$. Two terms of $C(T,y)$ have comparable maximal absolute size, as the largest must cancel against the others. On a subsequence their indices are fixed and their $y$-exponents differ. Hence $y/T^\lambda\to a\ne0$ on a further subsequence for a rational $\lambda<1$. In fact, comparability for exponents $(i,j),(i^\prime,j^\prime)$ bounds $|y|/|T|^\lambda$ above and below by positive constants for $\lambda=(i^\prime-i)/(j-j^\prime)$. The maximizing terms for the weight $(1,\lambda)$ form an edge, and their sum at $(1,a)$ is zero. The edge restriction in §1.1 gives exactly the following alternatives.
* If $0<\lambda<1$, exchanging coordinates gives a weighted graph factor $x^j-cy$, $j\in\{2,3,5\}$, $c\ne0$, for weights $(1,j)$. Indeed $\lambda=1/j$, and the initial form in the exchanged coordinates vanishes at $(a,1)$, hence on $(at,t^j)$.
* If $\lambda=0$, the direction has a displaced asymptote $y\to a\ne0$.
* If $\lambda<0$, then $\lambda=-1$ and $Ty\to a\ne0$. We call this a centered end. The initial equation for $(1,-1)$ contains $xy-a$, as follows by substituting $y=a/x$ in it.

If the Newton polygon is a segment and the whole segment maximizes, the same restriction follows directly from [II, Remark 9.20(i)]. Indeed a polynomial supported on that segment factors as a monomial times a product of binomials by factoring the univariate polynomial in the primitive Laurent monomial. Irreducibility leaves one binomial. For any unbounded sequence we can take a subsequential projective direction, choose coordinates as above, and use the large complex coordinate in place of $T$, choosing fractional powers along the sequence. We use the positive real choice only for convenience.

## 3. A simple root at each nonlinear limiting branch

### 3.1. Hyperbolas

Write
$$
 B(s,t)=\frac{s-t}{s+t},\quad
 J(s,t)=\frac{s^2-st+t^2}{s^2+st+t^2},\quad R(s,t)=B(s,t)^2J(s,t).
$$

**Lemma 2.** Suppose $\omega=(1,-1)$ and $xy-a\mid C^\omega$, $a\ne0$. Then $C(-z)\sim C(z)$, and $xy-a$ occurs once in $C^\omega$. There is only one nonzero such $a$ for this weight. On the scaled hyperbola $(s,a/s)$ the phase of $P^\omega$ is $R(s,t)$, also equal to $R(1/s,1/t)$.

**Proof.** Normalize $a=1$ by a linear scaling and set $z=xy$ for this calculation. By Lemma 1, $P^\omega$ satisfies 3SC on $z=1$. The symbol is even, nonzero, divisible by $z-1$, and has no constant monomial. The pure weights of [I, Theorem 9.14] give the following list up to scalars, together with the exchanged $x,y$ versions. The displayed linear combination must be nonzero.
$$
\begin{array}{c|l|c}
 w & P^\omega/(z-1)&\text{possible total degree of }P^\omega\\\hline
0 & z(z-2)&6\\
2 & x^2[\alpha+\beta z(z-4)]&4,\ 8\\
4 & x^4(z-2)(z-4)&10\\
6 & x^6(z-4)^2&12
\end{array} \tag{3}
$$
The exceptional family with quadratic cofactor $a_1x^2+b_1xy+c_1y^2$, $b_1^2=3a_1c_1$, contributes only the pure squares. Substituting a sum and a difference gives $z_\pm=2\pm(s/t+t/s)$. The two cofactor values have ratio $B^2$ in each row by $z_++z_-=4$ and $z_-/z_+=-B^2$. The negative ratio from $z-1$ is $J$. This also verifies invariance under inversion.

For a general $a$ use $z=xy/a$ in the table. In weight zero the only nonzero roots in $xy$ are $a,2a$, which determine $a$ uniquely as the distinguished root, since exchanging them cannot give the same pattern. In weights four and six the nonzero roots with multiplicities are respectively $a,2a,4a$ and $a,4a,4a$, again determining $a$ (for example by their sum). In weight two with $\beta\ne0$ the three roots of the polynomial part in $xy$, including zeros if present, sum to $5a$. With $\beta=0$ there is only one root. This proves uniqueness, also for the negative weights.

The only repeated occurrence of the distinguished factor in (3) is proportional, after normalization and possible exchange, to
$$
 H=x^2(z-1)^2(z-3).
$$
But at $p_i=(k_i,1/k_i)$, $k=(1,2,4)$, we have
$$
 \tfrac12\partial_{(p_1)_y}S_3[H]=10969495627545/256\ne0. \tag{4}
$$
Here and below the following explicit multiplication rule gives the numbers. For $\sigma_1=1,\ \sigma_2,\sigma_3=\pm1$, form the four arguments
$$
 u_0=p_1+\sigma_2p_2+\sigma_3p_3,\quad
 u_1=p_1-\sigma_2p_2,\quad u_2=p_1-\sigma_3p_3,\quad
 u_3=\sigma_2p_2-\sigma_3p_3.
$$
Sum $\sum_{j=0}^2 H_y(u_j)\prod_{i\ne j}H(u_i)$ over these four signs, with $H_y=x^3(z-1)(3z-7)$ for (4). An exchange simply exchanges the points and derivative used. Thus $D^\omega$ cannot have this factor twice by Lemma 1. If $C(-x,-y)\not\sim C(x,y)$ both reflected initial equations contain $xy-1$, contradicting that conclusion. This proves the lemma. $\square$

### 3.2. Cubic graphs

**Lemma 3.** Suppose $\omega=(1,3)$ and $F=x^3-y\mid C^\omega$. Then $C(-z)\sim C(z)$, and $F$ occurs once in $C^\omega$.

**Proof.** By Lemma 1 and the cited cubic classification,
$$
 P^\omega=\text{const}\cdot F^\mu T,\qquad \mu\ge1\ \text{odd}.
$$
The possible $T$'s are the seven rows below, with both roots of $r^2-7r+1=0$ allowed. To make the nonsingularity check explicit, take $p_i=(k_i,k_i^3)$, $k=(1,2,4)$, and use $u_i$ from §3.1. Write $\pi(G)=\prod_{i=0}^3G(u_i)$ and $\pi'(G)=\sum_{j=0}^2 G_y(u_j)\prod_{i\ne j}G(u_i)$. The product $\pi(F)$ is the same nonzero number
$$
 M=-81(k_1k_2k_3)^2\prod_{i<j}(k_i^2-k_j^2)
$$
for each sign, by the identities $(a+b+c)^3-a^3-b^3-c^3=3(a+b)(b+c)(c+a)$ and $(a-b)^3-a^3+b^3=-3ab(a-b)$. Consequently
$$
 \tfrac12\partial_{(p_1)_y} S_3[F^\mu T]
 =M^{\mu-1}\sum_{\sigma_2,\sigma_3}
 \left(\mu\pi'(F)\pi(T)+M\pi'(T)\right).
$$
Here is the sum on the right divided by its positive integer coefficient gcd, after reduction by $r^2=7r-1$. The formula involves just four terms per row and is also implemented in the accompanying checker.
$$
\begin{array}{c|l|l}
 &T&\text{primitive sum}\\\hline
1&x&\mu\\
3&x^3+2y&-2635\mu-4608\\
5&x^2(x^3-4y)&-10415\mu-54272\\
7&x(x^3-4y)(x^3+2y)&-5149555\mu-31745536\\
9&(x^3-4y)(x^6+28x^3y+16y^2)&-212534153035\mu-1560667015168\\
I&y&\mu\\
r&x^3+ry&(7360\mu-2112)r-1015\mu+192
\end{array} \tag{5}
$$
All entries are nonzero for positive integral $\mu$, using irrationality of $r$ in the last row. This is a one-argument version of the transverse test in [II, Lemma 9.4]. Lemma 1 therefore excludes $F^2\mid D^\omega$. Since $F$ changes sign under reflection the assertion follows. $\square$

## 4. Growing branches

Suppose the first alternative of §2.3 occurs. Normalize the graph factor to $x^j-y$. For $j=5$, [II, Theorem 9.6(b)] gives a polynomial graph. For $j=2$, [I, Theorem 9.17] on the limit gives $P^{(1,2)}\sim x^4-y^2$. The only lower terms of even positive total degree are $x^2,xy$. Completing the square by a shear leaves, up to scalar, $x^4-y^2+c x^2$. If $c=0$ the factors are graph equations through zero, and otherwise the polynomial is irreducible since $x^2(x^2+c)$ is not a square in $\mathbb C(x)$.

It remains to consider $j=3$. Use $F=x^3-y$, $\omega=(1,3)$. If there is a second distinct graph factor $x^3-cy$ with $c\ne0,1$ in $C^\omega$, [II, Theorem 9.6(c)] gives $P\sim C$. Otherwise all weighted homogeneous factors of $C^\omega$ apart from $F$ are powers of $x,y$, by factoring in $x^3,y$ after extracting the monomial. By the list in (5), Lemma 3 and $C^\omega\mid P^\omega$, the possibilities for $C^\omega$ are
$$
 F,\qquad yF,\qquad xF,\qquad x^2 F
$$
up to scalars. The first gives a polynomial graph, and the second gives $P\sim C$ by [II, Theorem 9.6(d)]. We exclude the other two. We first give the phase calculation needed here and later.

### 4.1. A displaced vertical asymptote

Suppose $x\to1,\ |y|\to\infty$ along a sequence on the curve. Write
$$
 P(x,y)=y^n L_0(x)+\text{lower powers of }y,\qquad b=\deg L_0,
 \quad L(s)=L_0(1+s).
$$
We normalize $L_0$ to be monic. It vanishes at 1 by division by $y^n$, and $L_0(-x)=(-1)^n L_0(x)$, so $b\ge2$ and the $x^{b-1}$ coefficient vanishes. In (2) take the third point on this sequence and divide $H$ by its $y$-coordinate to the power $n$. The limiting $H(w)$ is $L(w_x)$. Thus for $s=p_x,t=q_x$,
$$
 A(p,q)=\frac{G(s,-t)}{G(s,t)},\qquad
 G(s,t)=L(s+t)L(-s)L(-t)+L(-s-t)L(s)L(t). \tag{6}
$$
Indeed the leading coefficient in $t$ at degree $2b$ is $(-1)^b[L(-s)+L(s)]$, which cannot vanish identically. Otherwise $L_0$ would be odd about 1 and have parity about 0. The two reflections give period 4, impossible for a nonconstant polynomial. This verifies the division in (6).

Two special cases obtained by multiplication are
$$
\begin{array}{c|l}
 L_0(x)&G(s,t)\\\hline
 x^2-1&2s^2t^2(s+t)^2\\
 x^3-x&-6s^2t^2(s+t)^2(s^2+st+t^2-3).
\end{array} \tag{7}
$$
In addition $G(s,-t)/G(s,t)\to1$ for $t\to\infty$ with generic $s$ fixed. On scaling both $s,t$ by the same large number, the ratio tends to $B^b$ for $b$ even and to $B^{b-1}J$ for $b$ odd. In fact $L(s)=s^b+bs^{b-1}+\cdots$. For even $b$ the top of $G$ is $2[st(s+t)]^b$. For odd $b$ the degree $3b$ terms cancel, and the next part is
$$
 2b[st(s+t)]^b\left(\frac1{s+t}-\frac1s-\frac1t\right)
 =-2b[st(s+t)]^{b-1}(s^2+st+t^2).
$$
This calculation generalizes the vertical-pole argument of [P].

### 4.2. The initial equation $x^2 F$

Lemma 3 makes $C$ odd by its top weight. Thus after normalization it has the form
$$
 x^5+A_3x^3+A_1x-(x^2+h)y.
$$
Here $h\ne0$, since otherwise $x\mid C$. Scaling $x$ and $y$ with relative weights $1,3$ and shearing $y$ by a multiple of $x$ puts it in the form
$$
 C=(x^2-1)F+g x,\qquad g\ne0.
$$
Indeed normalize $h$ to $-1$, and remove the remaining cubic term using the shear. The inequality follows from irreducibility. We have $y=Y(x)=x^3+gx/(x^2-1)$.

Only row 5 of (5) has $x^2\mid T$. Normalize $P^\omega=F^\mu x^2(x^3-4y)$. Its weight $3\mu+5$ implies that the highest $y$-power is $\mu+1$, with coefficient of degree exactly two in $x$. Both poles $\pm1$ force its normalized coefficient $L_0=x^2-1$. By (6)–(7) the phase is $B^2$. Simultaneously taking the graph parameters $Ts,Tt$ to infinity, after scaling by weights $1,3$, gives the phase of $P^\omega$ on the cubic. Its value is $B^{\mu+1}$ because the ratios of difference to sum for $F,x^2,x^3-4y$ are $-B,B^2,B^{-1}$, respectively. Pair values are generically nonzero by dominance. Thus $\mu=1$.

Now $P/C$ is odd of weight at most three with top $x^3-4y$, so is $x^3-4y+d x$. The phase formula forces the following expression to vanish.
$$
 \frac{(s^2-1)^2(t^2-1)^2}{2s^2t^2(s-t)^2(s+t)^2}
 \left[(s+t)^2P(s-t,Y(s)-Y(t))+(s-t)^2P(s+t,Y(s)+Y(t))\right].
$$
Cancellation and multiplication give coefficients of $s^4t^4,s^4t^2$ respectively $6d-18,-12d-15g+36$. Hence $d=3$ and $g=0$, a contradiction.

### 4.3. The initial equation $xF$

Here $C$ is even by Lemma 3, so a shear and scaling give
$$
 C=xF+1,\qquad y=x^3+1/x.
$$
In fact the only lower terms were $x^2$ and a constant, the latter nonzero by irreducibility. Put $K=P/C$, which is even and $K(0)=0$. The possible rows of (5) are 1, 5 and 7. Normalize their scalars. In addition to $\omega=(1,3)$ consider $\eta=(-1,1)$, for which $C^\eta=1-xy$. Write $z=xy$ locally. Direct comparison gives
$$
\begin{array}{c|c|c|l}
 \text{row}&K^\omega&w_\omega(K)&K^\eta\ \text{up to scale}\\\hline
1&F^{\mu-1}&3\mu-3& y^{\mu-1}\\
5&F^{\mu-1}x(x^3-4y)&3\mu+1& y^{\mu-1}(z+k)\\
7&F^{\mu-1}(x^3-4y)(x^3+2y)&3\mu+3& y^{\mu+1}
\end{array}
$$
Indeed for $x^i y^j$ the two weights are $i+3j$ and $j-i$. In rows 1 and 7 the largest possible $j$ occurs as a pure power. In row 5, $j\le\mu$, and at $j=\mu$ evenness forces $i=1$, present with nonzero coefficient. The only other possible maximizer is $i=0,j=\mu-1$.

Compare with (3), swapping coordinates. A cofactor with a nonconstant linear polynomial in $z$ times the pure power is absent, excluding row 5. A pure power occurs only at exponent two. Thus the remaining cases are row 1 with $\mu=3$ and row 7 with $\mu=1$. In both,
$$
 K=H+a x^4+bxy+c x^2,\qquad
 H=F^2\quad\text{or}\quad H=(x^3-4y)(x^3+2y),
$$
by listing even weights below six and using $K(0)=0$.

Here is a two-triple certificate of impossibility. Scale the first coordinates to $T k_i$ and put $u=T^{-2}$. On extracting $T^{10}$ per symbol, the momenta and symbol become
$$
 (k_i,k_i^3+u^2/k_i),\qquad
 (xF+u^2)[H+u(a x^4+bxy)+u^2 c x^2].
$$
The resulting 3SC is a polynomial identity in $u$. The table gives the first coefficient and then the second coefficient **after imposing both first coefficients** in the corresponding case, up to nonzero rational multipliers.
$$
\begin{array}{c|c|l|l}
 H&k &[u]&[u^2]\\\hline
 F^2&(1,2,4)&274a-185b&32c+891\\
 F^2&(1,3,5)&1027a-701b&15c+704\\
 (x^3-4y)(x^3+2y)&(1,2,4)&4a+b&753688c-42951927\\
 (x^3-4y)(x^3+2y)&(1,3,5)&4a+b&1746645c-205038838
\end{array} \tag{8}
$$
For an explicit expansion rule, in each sign term each of the four arguments has form $(X,Y+u^2 Z)$, using the same signed combination of $k_i,k_i^3,1/k_i$, respectively. Use the three coefficients
$$
 f_0=XF H,\quad f_1=XF(aX^4+bXY),\quad
 f_2=(1-XZ)H+XF(cX^2+Z H_y)
$$
with $F,H,H_y$ evaluated at $(X,Y)$. In the fourfold product take one $f_1$ for the first coefficient, one $f_2$ or two $f_1$'s for the second, and $f_0$ elsewhere, and sum. In the first case the first equations have determinant $-2079$, hence $a=b=0$. In the second case, substituting $b=-4a$ makes the $a^2$ coefficients cancel. The two values required of $c$ in each case are distinct. This proves the exclusion and completes the growing-branch analysis.

## 5. Displaced asymptotes when there is no growing branch

Assume from now on that every direction has only the finite transverse limits of §2.3. First suppose there is a displaced asymptote. Take it to be $x=1$, so (6) applies. There must be a sequence with $x\to\infty$, because the projection is dominant (the equation in $y$ has positive degree for general $x$). It has, after passage to a subsequence, a direction different from vertical. Indeed a vertical sequence with $x$ unbounded would give a growing branch. Shear $y$ by a multiple of $x$ to make the new direction horizontal. This preserves $L_0(x)$.

The horizontal limit must be centered. Otherwise on that sequence $q=(T,a+o(1))$, $a\ne0$, writing $P=x^m U(y)+\cdots$ gives
$$
 A(p,q)\ \longrightarrow\ -U(a-p_y)/U(a+p_y)
$$
by evenness. But (6) gives limit one. This would make $U$ odd about $a$, contradicting its parity about zero and nonvanishing, by the same period argument as before. This is also the two-direction obstruction of [P].

Thus $q=(T,\rho/T+o(1/T))$, $\rho\ne0$. By Lemma 2 the curve is centrally symmetric. The phase on two points tending to this end with first coordinates $Ts,Tt$ tends to $R(s,t)$, by using $(1,-1)$ in the pair evaluations. To justify such simultaneous choices, $T^{-w(C)}C(Tx,y/T)\to C^{(1,-1)}(x,y)$ and $y=\rho/x$ is a simple root for fixed generic $x$. One can choose nearby roots separately at $x=s,t$ by continuity. The limiting denominator is generically nonzero. By §4.1 an even $b$ gives $B^b$, impossible because $J$ has zeros away from $s=\pm t$. An odd $b$ gives $B^{b-1}J$, so $b=3$. Hence $L_0(x)=x(x^2-1)$ and (6) becomes
$$
 A(p,q)=B(s,t)^2\frac{s^2-st+t^2-3}{s^2+st+t^2-3},
 \qquad s=p_x,\quad t=q_x. \tag{9}
$$

### 5.1. The fibers of the projection

We claim $\deg_y C=1$. Otherwise take two distinct local analytic roots $y_1(s),y_2(s)$ over an open disk of general $s$, possible by separability. If their difference were a constant $d\ne0$, the curve and its translate by $(0,d)$ would share infinitely many points and coincide by irreducibility. Iterating would give an infinite fiber over general $s$. By (9), with $p=(s,y_1(s)), q=(t,y_2(t))$, the polynomial value $P(p-q)$ has a zero of order at least two in $t-s$ at $t=s$. Indeed the displayed phase has this zero with denominator nonvanishing there for general $s$, and the identity after multiplication by $P(p+q)$ needs no division at the fiber. It follows that $P(0,y_1(s)-y_2(s))=0$, so $P(0,y)\equiv0$. Differentiation in $t$ gives $P_x(0,y_1(s)-y_2(s))=0$ since $P_y(0,y)\equiv0$. Hence $x^2\mid P$, impossible for the coefficient $L_0$.

It follows that $y=f(x)$ for an odd rational function, odd by central symmetry. Its reduced denominator divides $L_0(x)$, by taking leading $y$-coefficients in $P=CK$, and has both $1,-1$ as roots. A pole at zero would be simple, say $f(x)\sim a/x$. Scaling now at $x=0$ with $(-1,1)$ gives phase $R(s,t)$ at first coordinates $\epsilon s,\epsilon t$, by Lemma 2 and inversion invariance. Equation (9) instead gives $B^2$, impossible. Thus the denominator is $x^2-1$. As $f\to0$ at infinity and $f$ is odd, $f(x)=\lambda x/(x^2-1)$, $\lambda\ne0$. Scale the second coordinate and then both coordinates to obtain $W=(1+x^2)y+x=0$. More explicitly the old variables are $(ix,i\lambda y)$ in terms of these new ones. In them (9) has $+3$ in place of $-3$.

### 5.2. The fixed phase on $W$

We give the argument of [P, phase.md] for completeness. Put $h(s)=-s/(1+s^2)$, $p(s)=(s,h(s))$ and $P=WK$. The cofactor $K$ is odd. Directly,
$$
 W(p(s)-p(t))=
 \frac{st(s-t)(s^2-st+t^2+3)}{(1+s^2)(1+t^2)} .
$$
The sum version replaces $t$ by $-t$. Cancelling in the known phase gives
$$
 E(s+t,h(s)+h(t))=E(s-t,h(s)-h(t)),\qquad E(x,y)=K(x,y)/x .
$$
The left side is even in $t$. Expand $E=\sum_{j=-1}^m x^j U_j(y)$ with $U_m\ne0$. At infinity $h(t)=-1/t+O(t^{-3})$, so the leading exponent $m$ is even since $U_m(h(s))\not\equiv0$. Vanishing of the next coefficient gives
$$
 m s U_m(h(s))-U_m'(h(s))+U_{m-1}(h(s))=0 .
$$
Replacing $s$ by $1/s$ leaves $h(s)$ unchanged and gives $m=0$ by subtraction. Thus $K=xU(y)+U'(y)$. Vanishing of the linear coefficient at $t=0$, using $h'(0)=-1$, gives
$$
 -U'(h(s))-U''(h(s))/s-U'(h(s))/s^2=0 .
$$
So $yU''=U'$ identically and $U=\alpha+\beta y^2$ by comparing powers. This gives exactly case 3 in §1. Its sufficiency and phase are [II, Proposition 9.25].

## 6. Only centered ends

We are left with a curve for which every direction has only centered ends. Its top part $C_e$ is squarefree. Indeed for one direction $y=0$, the $k$ roots described in §2.3 admit a common subsequence along which all $Ty$ have finite nonzero limits. Each gives a root of $C^{(1,-1)}(1,z)$, necessarily the same one by Lemma 2. That root is simple since the initial polynomial is a monomial times a polynomial in $xy$, and the distinguished factor is simple. Uniform convergence of the scaled polynomials on a small circle about the root gives exactly one nearby root for large $T$. Thus $k=1$ for each direction. Also $C(-z)\sim C(z)$. If $e=2$, $C$ is even, with two different leading linear factors and nonzero constant term by irreducibility. This gives case 2.

Let $e\ge3$ and $d=\deg P$, even. For each of the $e$ directions take coordinates with that direction $y=0$. Let $M$ be the multiplicity of $y$ in the ordinary top part $P_d$ and $w=w_{(1,-1)}(P)$. Summed over directions, the multiplicities are at most $d$. The monomial $x^{d-M}y^M$ gives
$$
 d-2M\le w .
 \tag{10}
$$
Equality holds exactly when the total degree in the last column of (3) is $d$. Indeed a monomial of weight $w$ of total degree $d$ must have the least $y$-exponent in $P_d$, by (10). This is the directional degree count of [II, proof of Theorem 9.10 and Remark 9.12], with the equality cases retained.

* For $d\ge14$, (3) makes (10) strict with $w\le6$ even. Thus $2M\ge d-4$, whence $2d\ge3(d-4)$, impossible.
* For $d=6$, $w\le2$. Equality in (10) at $w=2$ is impossible by (3), so $M\ge3$. For $d=8$, $w\le2$ also gives $M\ge3$. Both contradict $\sum M\le d$.
* For $d=10$, either $w=4,M=3$ or $w\le2,M\ge5$. For $d=12$, either $w=6,M=3$ or $w\le4,M\ge5$. This follows from (3) and strictness whenever its degree is smaller than $d$. In each case at least two distinct directions must have $M=3,w=d-6$, since $3+5+5>12$.

Here is the obstruction in the last two degrees. Fix one such direction. Write $xy\to a\ne0$ at its end and normalize the coefficient of $x^{d-3}y^3$ to one. By the total degree and weight bounds, with $m=d-3$,
$$
 P(x,y)=x^m y^3+x^{m-1}(c y^2+h y^4)+\text{lower powers of }x,
$$
where $c=-7a$ for $d=10$ and $c=-9a$ for $d=12$. To see the support, $i+j\le d,\ i-j\le d-6$ imply $i\le d-3$, with $j=3$ at equality and $j=2,4$ one step below by parity. The $y^2$ coefficient comes from the sum of the three roots in (3) in the variable $xy$.

Take $r=(T,a/T+o(T^{-1}))$ on this end. Then
$$
 T^{-m} P(r+(u,v))=
 v^3\left[1+\frac{m u+(3a+c)/v+h v}{T}\right]+o(T^{-1})
$$
for generic offsets. In (2) the order-zero products cancel by oddness. At order $T^{-1}$ the linear terms in the bracket cancel since the three offsets in each product add to zero. With $s=p_y,t=q_y$ the first coefficient of $\mathcal F$ is
$$
 2(3a+c)(s+t)^3s^3t^3
 \left(\frac1{s+t}-\frac1s-\frac1t\right)
 =-2(3a+c)s^2t^2(s+t)^2(s^2+st+t^2).
$$
It is nonzero because $3a+c\ne0$. Thus $A(p,q)=R(p_y,q_y)$.

The second direction similarly gives $A(p,q)=R(L(p),L(q))$ with $L(x,y)=\alpha x+\beta y,\ \alpha\ne0$. Put $p=r$ above, keeping $q$ general. The expansion $R(v,1)=1-6v+O(v^2)$ at zero, symmetry and homogeneity give
$$
 \frac{a}{q_y}=\frac{L(q)}{\alpha}
$$
by comparing the $T^{-1}$ terms. These evaluations are valid after clearing denominators since the two explicit ratios are regular for large $T$ at fixed general $q$. This forces $V$ into the quadric $y L(x,y)=\alpha a$, contradicting $e\ge3$. This eliminates $d=10,12$.

Only $d=4$ remains since $e\ge3$. If $e=4$ the cofactor is constant. If $e=3$, central symmetry gives $C$ odd, so the linear cofactor is homogeneous by evenness. This finishes the list of §1 and proves the plane theorem by the all-orders inputs there.

## 7. Higher dimensions

### 7.1. Components away from zero

Suppose $C(0)\ne0$. Choose $p$ smooth on $V$, with
$$
 (P/C)(p)\ne0,\qquad l(p)\ne0,\qquad
 H|_{\ker l}\not\equiv0,\qquad
 l=DC(p),\quad H(v)=D^2C(p)[v,v].
 \tag{11}
$$
All three conditions hold on nonempty Zariski opens. The first uses simplicity. For the second, if the Euler derivative of $C$ vanished on $V$, it would be a constant multiple of $C$ by degree. Comparison of constant and top terms contradicts $C(0)\ne0$. For the third, on a smooth coordinate patch write the hypersurface as a holomorphic graph by the implicit function theorem. Twice differentiating the graph equation identifies the restricted Hessian with the Hessian of the graph function times a nonzero scalar at each point. If identically zero on all tangent spaces, the graph on a small ball is affine by integration, forcing $C$ to vanish on a hyperplane and have a linear factor. The condition is open since one can use a rational tangent basis wherever some partial derivative is nonzero. Irreducibility allows the simultaneous choice.

For any $v\in\ker l$ with $H(v)\ne0$, take the plane with coordinates $up+tv$. At $(1,0)$ the restricted symbol has nonzero $u$-derivative by (11). In particular the restriction of $C$ has exactly one irreducible factor through that point, and this factor is simple also in the restricted symbol. A linear factor through that point is impossible since the tangent line there is $p+tv$ and $H(v)\ne0$. The restricted symbol is even, vanishes at zero, and has 3SC on that factor since all its points lie on $V$. The factor misses zero. By the plane result it is a centered hyperbola.

Write its equation with constant $-1$. Passing through $(1,0)$ and having tangent $u=1$ forces the equation to be $u^2+\gamma t^2-1=0$. Twice differentiating $C(up+tv)$ on the solution $u=(1-\gamma t^2)^{1/2}$ near $u=1$ gives
$$
 \gamma=H(v)/l(p).
$$
Define a single quadratic form on the ambient space by the direct sum $\mathbb C p\oplus\ker l$,
$$
 Q(up+w)=u^2+H(w)/l(p).
$$
Its rank is at least two. The equation $Q-1$ is irreducible because a factorization into affine linear forms would have both constants nonzero, with proportional linear parts by cancellation of linear terms, giving rank one. On the dense open part of $Q=1$ where $H(w)\ne0$, choose $v=w,t=1$ in the plane result. Every such point belongs to $V$. This open set is nonempty by (11) and existence of square roots in $\mathbb C$. Consequently $C\sim Q-1$. Theorem 9.15 of [I] applies in the full ambient dimension and gives all orders.

### 7.2. Components through zero

Homogeneous components are settled by [II, Theorem 3.1]. Nonhomogeneous components through zero with at least three essential variables are settled by [III, Theorem 1.4(b)]. A nonlinear irreducible equation over $\mathbb C$ cannot have just one essential variable. In the remaining case write the variables as $(z,w)\in\mathbb C^2\times\mathbb C^{s-2}$ with $C=C(z)$. For a linear map $M:\mathbb C^2\to\mathbb C^{s-2}$ restrict $P$ to $P_M(z)=P(z,Mz)$. To see that $C(z)$ is simple for general $M$, choose $(z_0,w_0)$ on the cylinder with $z_0\ne0$ and $(P/C)(z_0,w_0)\ne0$, and vary $M$ with $Mz_0$ arbitrary. Nonvanishing there holds on a nonempty open. Also $\deg P_M=\deg P$ generically since the graphs cover all points with $z\ne0$. The component carries 3SC for $P_M$ by substitution.

For a polynomial graph we already have the ambient result [II, Corollary 9.3]. If $C$ is outside cases 1–3, the plane list gives either $\deg P=\deg C$, or $\deg P=\deg C+1$ with $C$ odd. The first gives an irreducible symbol up to scalar and the second gives a homogeneous linear cofactor in all variables, so [III, Theorems 1.2 and 1.6] apply. Case 2 misses zero.

Finally suppose $C=W$ in the coordinates of §5.2. The proof there forces the same phase for every general $P_M$. Equivalently, the phase is fixed for two general points of the cylinder, since for projected points $z,z'$ linearly independent there is a unique linear map taking $z,z'$ to arbitrary $w,w'$, and such pairs of projections form a dense open. For precision, after multiplication by the explicit phase denominator and by the pair sum value the identity is polynomial in $M$ at fixed general $z,z'$ and extends from general to all $M$. Hence
$$
 P(z-z',w-w')=-A(z,z')P(z+z',w+w').
$$
Fix $w+w'$ and vary $w-w'$ freely. It follows that $P(z-z',\cdot)$ is constant. The differences of general projected points are dense by §2.2, so every coefficient of a nonconstant monomial in the flat variables vanishes identically. Thus $P$ has no dependence on them. The planar identity for every $N$ now pulls back to the whole cylinder. This completes the proof. $\square$

## 8. Verification and references

The finite coefficient calculations are reproducible with `verify_pc90204.py` using exact SymPy polynomial and rational arithmetic (`(4)`, `(5)`, `(7)`, both rational cubic exclusions including `(8)`, the phase identities, and the finite degree cases of §6). Passing `--lean` compiles `PC90204.lean` under Lean 4.35.0 (`sh lean_run.sh`), verifying 19 exact integer/rational and phase/degree lemmas under standard axioms only, while `hirota_all_orders_crosscheck.py` independently recomputes the Gröbner bases, unscaled Laurent coefficients, and multi-soliton sign sums across all plane, cylinder, and higher-dimensional models.

**[I]** Shi Zhenhua, *Multiplicity and parity in Hirota's $N$-soliton conditions: the bilinear families $L\,(D_x^3+\Lambda)^{2n+1}$*, 3 November 2026, [arXiv:2611.04953v1](https://arxiv.org/pdf/2611.04953v1). In particular Conjecture 1.1 and Theorems 9.14, 9.15, 9.17.

**[II]** Shi Zhenhua, *Towards the componentwise three-soliton conjecture: cones, collisions, soft momenta and graphs*, 17 November 2026, [arXiv:2611.22194v1](https://arxiv.org/pdf/2611.22194v1). In particular Theorems 3.1, 6.2, 9.6, Corollaries 9.3, 9.19, Lemmas 9.1, 9.4, Remark 9.7, the proof of Theorem 9.10, Remark 9.12 and Proposition 9.25.

**[III]** Shi Zhenhua, *From the three-soliton condition to the $N$-soliton conditions for irreducible symbols and selected reducible families*, 13 December 2026, [arXiv:2612.20393v1](https://arxiv.org/pdf/2612.20393v1). In particular Theorems 1.2, 1.4, 1.6 and the discussion in §§1.5, 5.3(iii), 8.13.1, 9.4.2 and 10.

**[P]** Xinglang Zhang and Zhiqing Cui, [Physics Commons proposal 2148](https://github.com/OpenRSI-Foundation/physics-commons/issues/2148), accepted as PC-90204, and [pinned supporting notes](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/a9e98b1ad72752ae6ce7a0a84079e3d9e5461565/branches), 17 December 2026. The displaced-end obstruction, the vertical-end formula in the shallow-water setting, the second scaling and fixed-phase classification for $W$ are credited to these notes. §§4.1 and 5 rederive and adapt that material, including a reduction from general displaced asymptotes using the fibers of the projection. The present use of [I, Theorem 9.14] replaces the separate fusion step in those notes. Original proposal and notes under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

**Related priority record.** Henry Chan Jung, *Translated hyperbolas and Laurent tests for Hirota's three-soliton condition*, [doi:10.5281/zenodo.24983284](https://doi.org/10.5281/zenodo.24983284). Public abstract consulted for scope of earlier finite tests only.

