# An equal bilayer suffices for the screened ionic stack

## Theorem and argument

For the binary model in [PC-90404 (#3448)](https://github.com/OpenRSI-Foundation/physics-commons/issues/3448),
$$
 \boxed{\qquad I(h)=B(h)\quad\text{for every finite }h\ge\log 2.\qquad}
$$
If the optimal value is below $5/2$, a finite equal-width bilayer attains it. Its period is unique among equal-width minimizers. We make no uniqueness assertion for general stacks.

The envelope reduction and large-contrast estimates build on [Zhang and Cui's accompanying note](https://github.com/DelicateNorman/screened-ion-layers/blob/05dd070b0cd233b13887142cac0e81c60286b662/proof.md), especially §§4–13. The new step treats the lower-contrast range. Divide each cell's integrated supporting-line excess by its peak electric field, rather than its length. At any interior stationary cell, two support parameters are determined by its shape. For the small total support parameter forced by Jensen's inequality, a uniform derivative test proves **every stationary point of this normalized excess is a strict minimum**. A boundary test and connectedness then imply uniqueness of the contact. The proof includes a finite interval certificate of the derivative test. It uses no estimate of an optimizing period.

## 1. Supporting lines and arbitrary stacks

Write $e=2h$, $p=1/4$, $\chi=3/16$, and define
$$
 c(z)=\frac1{1+3e^z},\quad g(z)=\frac{4(e^z-1)}{1+3e^z},\quad
 G(z)=\tfrac{16}3\log((1+3e^z)/4)-4z,\quad
 \rho(z)=\frac{\chi}{c(z)(1-c(z))}.
$$
Thus $G'=g$, $g'(z)=16 e^z/(1+3e^z)^2>0$. Existence and uniqueness of the equilibrium follow by minimizing the periodic integral of $|u'|^2/2+G(u+(1-2s)h)$ in $H^1$: truncate to $[-h,h]$ for compactness and use strict convexity. Its Euler equation gives the required interface regularity. With both materials present, $-h<u<h$. For example $u+h\ge0$ solves a linear equation $-(u+h)''+a(x)(u+h)=-g(-2sh)$, with $a>0$ a divided difference and right side nonnegative and nonzero. Use the strong minimum principle, and apply the analogous argument to $h-u$. Thus $u''$ is strictly positive in a fast layer, strictly negative in a slow layer. Integrating the equation gives mean filling $p$.

Take the closed set of bilayer points $(f,R)$ where $f$ is the slow length fraction and $R$ the resistance per length, including limits and pure points $(0,1),(1,4)$. This is compact by the potential bound. The convex hull has a supporting line from below at $f=1/2$ on its lower boundary. Write this line
$$
 \ell(f)=(1-\alpha)(1-f)+(4-\beta)f,\quad
 m=3+\alpha-\beta,\qquad \alpha,\beta\ge0. \tag{1}
$$
The endpoint constraints give the signs. Split each half-and-half mixture by material and apply Jensen to the strictly convex function $r(c)=\chi/[c(1-c)]$. The two mean fillings sum to $1/2$, so twice the hull height at $1/2$ is at least $\min_{0<b<1/2}[r(b)+4r(1/2-b)]>4.71$. This extends to limits by compactness of the filling range for fixed $h$. For the last inequality the tangent to the displayed function at $1783/10000$ exceeds $4.71$ at both $0$ and $1/2$ by rational substitution. Hence
$$
                   \alpha+\beta<0.29 . \tag{2}
$$

We recall why a line below all bilayers also bounds every stack in this case. Solve
$$
 \rho(u+h)=A(u)+B(u)g(u+h),\qquad
 4\rho(u-h)-m=A(u)+B(u)g(u-h).
$$
First $A(u)\ge1-\alpha$. Indeed choosing fraction $g(u+h)/(g(u+h)-g(u-h))$ makes the average acceleration zero at $u$. As the period tends to zero the potential tends uniformly to this value by bounded second derivative and strict monotonicity of the averaged acceleration. Apply (1) to that limit. Second $B'(u)>0$. With $k=\exp h\ge2$ and $t=3\exp u$ the numerator after multiplication by $256kt^2(k^2-1)/3$ is
$$
 6k(k^2-4)t^4+[3k^4+(16m-27)k^2-12]t^3
 +[12k^4+(27-16m)k^2-3]t+6k(4k^2-1),
$$
positive even for $7/4\le m\le17/4$, which contains our range by (2).

Cut the potential at zero slopes, orienting each resulting monotone excursion from low to high. There are only finitely many cuts by the strict layer signs. Write $v=|u'|$ on an excursion with ends $a<b$. Integrating $B u''$ by parts yields integrated excess over the line
$$
 \int_a^b \left[\frac{A(u)-(1-\alpha)}{v(u)}-B'(u)v(u)\right]du .
$$
This decreases with $v>0$. Since $d(v^2)/du=2u''$ away from layer endpoints, the maximal speed is bounded by the square root of the smaller of
$$
 2(G(u+h)-G(a+h)),\qquad 2(G(u-h)-G(b-h)).
$$
The first strictly increases, the second strictly decreases. Their minimum is attainable by using fast material up to their intersection and slow thereafter. The endpoint zeros are simple, giving finite lengths. Reflecting gives a genuine bilayer by continuity of potential and slope. Its excess is nonnegative, proving the bound on each original excursion and hence on every stack. In particular it will suffice to find a contact of (1) with an equal bilayer or its limit.

## 2. Field coordinates for a bilayer

Index fast and slow by $i=+,-$ or $\sigma_i=+1,-1$. For $q\ge0$ put
$$
 F_i(q)=G(\sigma_i q),\quad g_i(q)=F_i'(q),\quad
 H(z)=(27e^z+6-e^{-z})/64,\quad
 L_+(q)=H(q),\quad L_-(q)=-4H(-q).
$$
Here $g_i(q)>0$ for $q>0$ and $\rho(z)-1=g(z)H(z)$. The two $L_i$ are increasing.

Uniqueness implies reflection symmetry about each layer center. Along the increasing half cell the slope rises from zero to $V>0$ at the switch and returns to zero. Denote the positive mismatch magnitudes there by $X_+=X$, $X_-=e-X$. Put $T=V^2/2$ and $E_i=F_i(X_i)$. At slope $tV$, $0\le t\le1$, the magnitudes $q_i(t)$ satisfy
$$
 F_i(q_i(t))=E_i-(1-t^2)T,\qquad
 0<X<e,\quad 0<T<\min(E_+,E_-). \tag{3}
$$
Conversely every such point gives a bilayer by integration from the centers and reflection. Its half lengths are $V\int_0^1 dt/g_i(q_i(t))$. Define a function of **energy** $w>0$ for each of the two prices $\alpha_+=\alpha,\alpha_-=\beta$,
$$
 h_i(w)=L_i(F_i^{-1}(w))+\frac{\alpha_i}{g_i(F_i^{-1}(w))}.
$$
The integrated excess on this half cell divided by $V$ is exactly
$$
 \Phi(X,T)=\sum_i\int_0^1 h_i(E_i-(1-t^2)T)\,dt . \tag{4}
$$
This follows by $g(z)\,dx=du'$ and the identity for $\rho-1$. Thus $\Phi\ge0$. It extends smoothly to $T=0$ over $0<X<e$.

If $\alpha+\beta=0$, the line equals the thick-layer limit $1+3f$, so the result follows. In fact for layer length $l$ the distance of the potential from that material's neutral value is bounded by $2h(e^{-\delta x}+e^{-\delta(l-x)})$ with $\delta^2=\min_{[-2h,2h]}g'>0$. Apply comparison to the difference from the constant equilibrium on each layer. Its integrated resistance correction is then uniformly bounded in $l$, which proves the thick limit. For $e\ge3.064$ we prove in §7 that every bilayer lies above this thick line. Hence §§3–6 treat only
$$
 1.386\le e\le3.064,\qquad 0<\alpha+\beta\le0.29 .
 \tag{5}
$$

## 3. The stationary-point test

In this section write $\langle b\rangle=\int_0^1 b(t)\,dt$ and $k(t)=1-t^2$. Derivatives of $h_i$ are in its energy argument, evaluated along (3). Write $g_i=g_i(X_i)$ when it has no explicit argument. At an interior stationary point (4) gives
$$
 g_+\langle h_+'\rangle=g_-\langle h_-'\rangle=c_0,\qquad
 \sum_i\langle k h_i'\rangle=0. \tag{6}
$$
Let $D_0=\sum_i1/g_i$, $\nu_i=(1/g_i)/D_0$. Define
$$
 K_i=\langle k h_i''\rangle,\quad M_i=\langle t^2 h_i''\rangle .
$$
The following tests will be proved uniformly in §§4–5.

1. In the interior, under (5)–(6) with $\alpha_i\ge0$, both prices are strictly positive and
$$
 c_0\ge0,\qquad K_i>0,\qquad M_i>0,\qquad
 \frac{c_0D_0}{T}\sum_i\frac{\nu_i^2}{K_i}<1 . \tag{7}
$$
2. At $T=0$ under (5) there is no point with $\Phi_X=0,\ \Phi_T\ge0$.

Here is why (7) suffices. In a variation let $\xi_+=dX,\xi_-=-dX$ and $\tau=dT$. The Hessian quadratic form is
$$
 \sum_i\left\langle h_i''(g_i\xi_i-k\tau)^2\right\rangle+
 \sum_i g_i'(X_i)\frac{c_0}{g_i}\xi_i^2 .
$$
Integrating $(tk h_i')'$ over $t$ and summing, (6) gives
$$
 \sum_i\langle t^2 k h_i''\rangle=c_0D_0/T .
$$
Therefore the Hessian equals
$$
 \sum_i K_i(g_i\xi_i-\tau)^2-\frac{c_0D_0}{T}\tau^2+
 \sum_i\left[g_i^2 M_i+g_i'(X_i)c_0/g_i\right]\xi_i^2 .
$$
The weighted sum $\sum_i\nu_i(g_i\xi_i-\tau)=-\tau$. Cauchy–Schwarz and (7) prove strict positive definiteness.

## 4. Bounded integrals and the price equations

Set $S_i=\sqrt{2E_i}$, $r_i=\sqrt{1-T/E_i}$, and when working on one side suppress its index. Thus $0<r\le1$ including the thin boundary. Define
$$
 w(t)=\sqrt{r^2+(1-r^2)t^2},\qquad s=S w(t)=\sqrt{2F(q(t))}.
$$
Use the following smooth functions of $s$ with $q=F^{-1}(s^2/2)$ and derivatives on the right in $q$,
$$
 p(s)=g(q)/s,\quad A(s)=L'(q)/p(s),\quad B(s)=g'(q)/p(s)^3 ,
$$
$$
 U(s)=\frac{L''(q)g(q)-L'(q)g'(q)}{p(s)^3},\quad
 J(s)=\frac{3g'(q)^2-g(q)g''(q)}{p(s)^5}.
$$
Use $p(0)=1$. These local symbols are unrelated to the neutral filling and coefficients in §1. In particular
$$
 h'=A(s)/s-\alpha_i B(s)/s^3,\qquad
 h''=U(s)/s^3+\alpha_i J(s)/s^5.
$$
Here $B,J>0$: as a polynomial in $g$ one has $g'=1-\sigma_i g/2-3g^2/16$, and $3g'^2-gg''=g'(3-\sigma_i g-3g^2/16)>0$ on the respective ranges $0\le g_+<4/3$, $0\le g_-<4$.

Use the moments
$$
 A_j=\left\langle t^j A(s)/w\right\rangle,\qquad
 B_j=\left\langle t^j r^2 B(s)/w^3\right\rangle\quad(j=0,2),\qquad m_i=B_2/B_0 ,
$$
$$
 U_0=\langle k r^2 U(s)/w^3\rangle,\qquad
 J_0=\langle k r^4 J(s)/w^5\rangle .
$$
Set $p_i=p(S_i)$ and $d_i=\alpha_i/(r_i^2 S_i^2)$. Equations (6) are equivalent to
$$
 c_0=\frac{\sum_i\nu_i p_i(A_2-m_i A_0)_i}{\sum_i\nu_i(1-m_i)},\qquad
 d_i=(A_0-c_0/p_i)_i/B_{0,i}. \tag{8}
$$
Indeed $g_i\langle h_i'\rangle=p_i(A_0-d_iB_0)$ and $\sum\langle h_i'\rangle=\sum\langle t^2 h_i'\rangle$. The function $B(s)/s^3$ decreases because its energy derivative is $-J(s)/s^5$, so $m_i\le1/3$. Further, the ratio of $A(s)/s$ to $B(s)/s^3$ is $L'(q)g(q)^2/g'(q)$. Up to the positive factor $1/64$ on the fast side and $4/64$ on the slow side this is
$$
 27(e^{\sigma_i q}-1)^2+(1-e^{-\sigma_i q})^2,
$$
increasing in $q$. Hence $A_2-m_i A_0\ge0$ by the nonnegative covariance of two increasing functions of $t$ under the $B$ weight. In particular $c_0\ge0$.

The tested quantities now reduce to
$$
 \widehat K_i=r_i^2 S_i^3 K_i=U_{0,i}+d_i J_{0,i},\qquad
 2TS_i M_i=A(S_i)-r_i^2 d_i B(S_i)-c_0/p_i, \tag{9}
$$
$$
 \frac{c_0D_0}{T}\sum_i\frac{\nu_i^2}{K_i}
    =\sum_i\frac{2c_0\nu_i r_i^2}{p_i(1-r_i^2)\widehat K_i}.
 \tag{10}
$$
For the second formula in (9) integrate $(t h_i')'$. At $T=0$ and $\Phi_X=0$ the common value $g_i h_i'$ would have to be nonpositive if $\Phi_T\ge0$. The prices would then have to satisfy $\alpha_i\ge S_i^2 A(S_i)/B(S_i)$. The right sides are exactly the prices produced by (8) at $r_i=1$, since its covariance numerator is then zero.

## 5. Uniform interval verification of (7)

The finite verifier [verify.py](verify.py) with [tabs.py](tabs.py) uses 156-bit Arb balls through python-flint. Run `python verify.py` with assertions enabled. It does not use sampled equilibria or any files from a search for good bilayers. We detail the finite test and all endpoint controls here.

**Boxes.** Cover $(X_+,X_-,r_+,r_-)$ by the product $[0,12551/4096]^2\times[0,1]^2$. The upper mismatch limit exceeds 3.064. Cut a box if $X_++X_-$ is outside (5) or if the two intervals for $S_i^2(1-r_i^2)$ are disjoint. Otherwise each side is bounded independently. Retaining the closed faces at $X_i=0$ or $r_i=0$ means all estimates must hold arbitrarily close to those faces from positive coordinates. Equations (8)–(10) themselves are used only for $S_i,r_i>0$.

**Coefficient tables.** Use mismatch bins $[j,j+1]/4096$. For $g(q)/q$ and $2F(q)/q^2$ use the left endpoint value (one at zero) plus a symmetric radius $2/(3\cdot4096)$ and $4/(9\cdot4096)$ respectively. Indeed $|g''|\le g'\le4/3$ by the explicit logistic derivative, and the two expressions are $\int_0^1 g'(qt)\,dt$ and $2\int_0^1(1-t)g'(qt)\,dt$. Divide the first by the square root of the second to enclose $p(s)$. Enclose the other coefficient functions on the full mismatch bin by the formulas of §4. The endpoint table of $\sqrt{2F(q)}$ has disjoint ordered balls. Binary search with outward endpoints collects every bin that can correspond to the argument $s$. A sparse table of interval hulls allows exact range coverage by two overlapping power-of-two blocks. The terminal bin extends past the domain so inward rounding at the top is unnecessary.

**Integrals.** Use $r$ endpoints on the grid of step $1/2048$ and $t$ bins of width $1/16,1/32$ or $1/128$ according to depth. On each $t$ bin evaluate the coefficient bounds at all possible $s=S w(t)$, using that $w$ increases in both $t$ and $r$. To avoid singular quadrature the following four cumulative weights are evaluated exactly as formulas, with $v=1-r^2$ and $b=t/w(t)$,
$$
 \begin{aligned}
 \int_0^t\frac{d\tau}{w(\tau)} &= P=\operatorname{arsinh}(t\sqrt v/r)/\sqrt v ,\\
 \int_0^t\frac{\tau^2d\tau}{w(\tau)} &=(tw-r^2P)/(2v),\\
 \int_0^t\frac{r^2d\tau}{w(\tau)^3} &= b,\\
 \int_0^t\frac{(1-\tau^2)r^4d\tau}{w(\tau)^5} &= b-b^3/3 .
 \end{aligned}
$$
These identities follow by differentiation. All four cumulative weights decrease in $r$ at fixed $t$. For the last two use $0\le b\le1$. At $r=1$ the four values are $t,t^3/3,t,t-t^3/3$. At $r\downarrow0$, for $t>0$ the last three limits are $t^2/2,1,2/3$ and all are zero at $t=0$. When the $r$ box touches zero we need only a lower bound on $A_0$, for which we use the first weight at the largest $r$ since its density decreases pointwise in $r$ and $A>0$. The other needed combination satisfies $r^2 A_0\le r\max A$ since $w\ge r$.

For each nonnegative integration weight, enclose its integral against the lower and upper coefficient step functions. For step values $a_j$ and cumulative masses $F_j$ at the right endpoints, the exact integral is $a_n F_n+\sum_{j<n}(a_j-a_{j+1})F_j$. This evaluates the interval bound without losing the cumulative information. Use the first two weights for $A_0,A_2$, the third for $B_0,B_2,U_0$ with respective coefficients $B,t^2 B,kU$, and the last for $J_0$ with coefficient $J$.

**Leaf tests.** Bound (8) from above for $c_0$ by using a lower bound for the subtracted $m_i A_0$ and the denominator lower bound $2/3$ or the computed one if larger. This gives a lower bound on each $d_i$. Test first whether
$$
 \sum_i \max(0,\underline d_i)\,r_i^2 S_i^2>0.29
$$
holds on the entire box. This excludes the prices in (5) also for the required prices at the thin boundary. If it fails, require $S_i>0$, $\underline d_i>0$ and $r_i^2<1$ on the box. For (9), bound $\widehat K_i$ from below with $\underline d_i$ since $J_0>0$. For the other sign use
$$
 A(S_i)-\frac{r_i^2 A_0 B(S_i)}{B_0}
    -\left(1-\frac{r_i^2 B(S_i)}{B_0}\right)c_0/p_i .
$$
The parenthesis is nonnegative since $B(s)/s^3$ decreases, so replacing $c_0$ by its upper bound is valid. Require both lower bounds to be strictly positive. Finally (10) with the same upper $c_0$ and lower $\widehat K_i$ must be strictly below one. In particular any box containing the thin boundary must pass the price exclusion or be excluded geometrically.

If undecided, bisect on the integer grid in a direction of largest index width, weighting the two $r$ widths by five and skipping indivisible widths. A failure with no further split aborts. The [Arb log](verify.log) records 8,317 splits with maximum depth 26. There were 837 sum cuts, 2,547 speed cuts, 2,590 price exclusions and 2,344 Hessian passes. Their sum is 8,318 leaves. This proves the two tests in §3. A second implementation [shape.cpp](shape.cpp) can optionally use the outward dyadic tables produced by running `python tabs.py` with IEEE binary64 strict arithmetic, compilation as C++17 with `-ffp-contract=off -fno-fast-math` and directed rounding by adjacent representables. The [cross-check log](shape.log) has no unresolved boxes. Only the Arb test is needed.


## 6. A unique supporting contact

Consider the case (5). The point of the convex hull with slow fraction $1/2$ on the supporting line is a finite convex combination of points from the compact set in §1. Every point in this combination with positive weight is a contact. We first show that some contact has an interior fraction. For any sequence with slow fraction tending to zero, integrating $g$ shows that the fast-phase average of $g_+$ tends to zero because the slow contribution is bounded by a constant times its fraction. Then $\rho-1=gH$ and boundedness at fixed $h$ give $R\to1$. Likewise the only point over $f=1$ is $(1,4)$. The two endpoints cannot both be contacts since $\alpha+\beta>0$. Hence an interior-fraction contact exists.

Take a sequence of bilayers converging to this contact, passing to a limit in $X,T$ on the closed region (3). If $X\to0$ then $T\to0$ and the slow mismatches converge uniformly to $e$ while fast ones vanish. The mean acceleration condition forces the slow fraction to zero, impossible. The other endpoint is symmetric. At $T\to\min(E_+,E_-)>0$ at least one half-length diverges, since $g_i(F_i^{-1}(w))\sim\sqrt{2w}$ as $w\downarrow0$. The total integrated excess over the pure-material line on the half cell is bounded because it equals $V\sum_i\langle L_i\rangle$. Thus the limiting point lies on $1+3f$, strictly higher than (1) at every interior fraction. At $T\to0$ with interior $X$, the ratio between the half-length and $V$ stays finite and positive. Contact would require $\Phi=0$ on the thin boundary and hence $\Phi_X=0,\Phi_T\ge0$, excluded by §3.

Every interior-fraction contact is therefore realized with $0<T<\min(E_+,E_-)$. As a minimum of $\Phi$, it obeys (6). By (7) both prices are strictly positive. This also excludes either pure contact. Moreover **all** stationary points of $\Phi$ in this domain are strict minima by §3, regardless of their value.

Here is the topology argument establishing uniqueness. Include $T=0$ in the domain and keep all its other inequalities strict. The resulting domain is path connected by paths down to the bottom boundary. Every sublevel set of $\Phi$ is compact there: as $X\to0$ or $e-X\to0$, the corresponding positive price term diverges uniformly, and as $T$ tends to the positive upper boundary the length divided by $V$ diverges on at least one side. The $L_i$ stay bounded. Consider the descent field
$$
 (\dot X,\dot T)=
 \big(-\Phi_X,\ \max(0,-\Phi_T)-T\max(0,\Phi_T)\big).
$$
This field is locally Lipschitz, with smooth $\Phi$ extending past the bottom boundary. It points inward or tangent there; $\dot T\ge-T\max(0,\Phi_T)$ prevents crossing. Its derivative of $\Phi$ is nonpositive and is strictly negative except at the interior critical points, since there are no constrained critical points on the bottom by §3. Solutions exist forward for all time by compactness of the sublevels. Each trajectory converges to a critical point: the nonempty compact connected limit set is invariant and has constant $\Phi$, so contains only critical points. There are finitely many such points in each compact sublevel by isolation, continuity and the boundary test. Each strict minimum attracts an open neighborhood by a small enclosing sphere with strictly higher boundary values and no other critical point inside. Continuous dependence then implies every basin is open. Disjoint nonempty open basins cannot partition a connected domain unless there is only one. This gives a unique critical point and in particular a unique contact.

Since every term in the convex combination above must be this same contact, its fraction is exactly $1/2$. Equations (3)–(4) give a unique pair of half lengths. The lower bound for arbitrary stacks in §1 now proves $I(h)=B(h)$, including the claimed uniqueness when the value is below $5/2$.

## 7. Large contrasts

We include a check of the large-contrast part to avoid relying on any numerical location of a transition. In (4) take both prices zero. For fixed $X_+,X_-$ the normalized excess decreases as $T$ increases, by the strict increase of $L_i$. It is thus sufficient to bound it at $T=\min(E_+,E_-)$. Denote that limiting integral by $J_e(X)$.

First take $e_0=3.064$. Let $X_0+Y_0=e_0$, $F_+(X_0)=F_-(Y_0)=V_0^2/2$; the split is unique by monotonicity. The [scalar check](large.py) gives $1.71<X_0<1.72$, $Y_0<1.35$, $V_0>1.4$, and
$$
 V_0 J_{e_0}(X_0)
   =\int_0^{X_0}\frac{H(q)g_+(q)}{\sqrt{2F_+(q)}}\,dq
     -4\int_0^{Y_0}\frac{H(-q)g_-(q)}{\sqrt{2F_-(q)}}\,dq
   >0.00063.
$$

We recall the switch comparison from the source note specialized to $e_0$. Write $Y=e_0-X$. For $X<X_0$, $T=F_+(X)$, and differentiation of (3) with respect to $X$ gives
$$
 q_+'=t^2g_+(X)/g_+(q_+),\qquad
 -q_-'=[g_-(Y)+(1-t^2)g_+(X)]/g_-(q_-).
$$
Concavity of $g_+$ gives $q_+\le tX$ by decrease of $F_+(X)/X^2$. Also $q_+'\le t$ since $2g_+'F_+\le g_+^2$ by integration, so $g_+/\sqrt{2F_+}$ decreases. The positive contribution to $J_{e_0}'$ is at most $\int_0^1 tH'(tX)\,dt$ since $H'$ increases on the positive axis. The negative contribution has magnitude at least
$$
 \frac{4\sqrt{108}}{64}\left(1+\frac{2g_+(X)}{3g_-(Y)}\right)
$$
by the arithmetic-geometric mean bound for $H'$. For $X\le1.08$ these contributions are respectively below $0.63$ and above $0.64$ in magnitude. For $1.08<X<X_0$ the positive term is below $0.73$ using $X<1.72$, and the negative magnitude exceeds $0.78$ using $Y<1.984$.

For $X>X_0$, $T=F_-(Y)$ and
$$
 q_+'=[g_+(X)+(1-t^2)g_-(Y)]/g_+(q_+),\qquad
 -q_-'=t^2g_-(Y)/g_-(q_-).
$$
Here $1\le g_-'(q)\le4/3$ on $[0,1.35]$, hence $2F_-\le g_-^2\le(4/3)2F_-$ by integrating against $2g_-$. Thus $|q_-'|\le\sqrt{4/3}\,t$. As $H'(-q)\le H'(0)$ there, the negative contribution has magnitude below $2H'(0)\sqrt{4/3}<1.02$. For $Y\le0.8$, $X>2.26$, so $F_+(q_+)\ge G(2.26)-G(-0.8)>G(1.5)$ and $q_+'\ge1$, giving a positive contribution above $1.8$. For $Y>0.8$ instead $q_+'\ge1+0.6(1-t^2)$ and $F_+(q_+)\ge t^2 V_0^2/2$. Since $F_+(q)\le q^2/2$, $q_+\ge1.4t$. The positive term is at least
$$
 \frac{27}{64}\int_0^1[e^{1.4t}+0.6(1-t^2)]\,dt>1.08 .
$$
These derivative estimates are justified on compact subintervals of each open branch: the side with the smaller endpoint energy has the displayed $O(t)$ derivative and the other side stays away from zero. Continuity now gives $J_{e_0}(X)\ge J_{e_0}(X_0)>0$.

For $e>e_0$ if one switch magnitude is below its reference value, decrease the other until the sum is $e_0$. The minimum energy does not change and the integral can only decrease. If both magnitudes are at least their reference values, both intermediate energies are at least $t^2 V_0^2/2$, so the integral is at least $J_{e_0}(X_0)$. This proves the thick-line bound for all $e\ge e_0$, and §1 with $m=3$ extends it to every stack. The thick equal-pair limit gives equality at $5/2$.

For reproducibility [large.py](large.py) brackets $X_0$ by monotone endpoint signs then uses 4,096 midpoint panels on each integral with 170-bit Arb balls. Here is the remainder bound. Write $M(q)=\int_0^1 g_i'(qt)\,dt$, $N(q)=2\int_0^1(1-t)g_i'(qt)\,dt$. Each integrand without the factor four is $H(\sigma_i q)M(q)/\sqrt{N(q)}$. For $0\le q\le2$, the logistic derivative gives $1/5\le g_i'\le4/3$ and $|g_i''|,|g_i'''|\le g_i'$. Absolute bounds for orders zero through two of $H(\sigma_i q),M,N,N^{-1/2}$ are respectively $(4,4,4),(4/3,2/3,4/9),(4/3,4/9,2/9),(3,3,10)$ by differentiation. The product rule gives second derivative below 160 in magnitude, so each integral error is at most $160\cdot 8/(24\cdot4096^2)$ before multiplication by its coefficient. The [log](large.log) records the certified comparison. All claims refer to the stated equilibrium and linear series-resistance model.

