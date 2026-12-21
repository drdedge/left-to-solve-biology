# Three is sharp, and the local bound holds globally near each maximizer

For the [nonmonotone SIRS problem](https://lefttosolve.com/biology/p/sirs-nonmonotone-saturated-incidence-four-limit-cycles) the exact interval for maximum endemic weak-focus cyclicity is **[3,3]**. The upper-bound alternative applies. An order-four witness cannot exist.

The additional result is **global**. At every order-three point the endemic state attracts every nonnegative solution with positive initial infection. In a neighborhood of each such parameter point there are at most three positive periodic orbits **in the entire state space**. Parameters with exactly three occur arbitrarily close. We also give a cycle-existence dichotomy on part of the order-two locus. This does not bound cycles far from these parameter sets.

**Prior work.** The model is from [Lu, Huang, Ruan & Yu, JDDE 33 (2021), 1625–1661](https://doi.org/10.1007/s10884-020-09862-3), Theorem 4.9 and Remark 4.10. [PR #75](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/75) and [its replay #437](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/437) propose the same maximum via subdivision. The local obstruction below is also in @ryouiki's desk work #3264, discussed in #3265 and #6523, and [@0thomas's candidate #15512](https://github.com/0thomas/left-to-solve-biology/blob/687d3402387775e97b115764253b81d19fdd80ec/evidence/sirs-nonmonotone-saturated-incidence-four-limit-cycles/0thomas-1/README.md), which gives a detailed fixed-rate classification. We follow the latter notation, verify the obstruction by exact Lagrange inversion, use a different rational maximizer and prove the global comparison in Sections 4–6. The machine checks concern algebra and the witness. The analytic arguments require human review.

## 1. Reduction

The equations are
$$
S'=b-dS-kIS/D(I)+\delta R,\quad
I'=kIS/D(I)-(d+\mu)I,\quad R'=\mu I-(d+\delta)R,
\quad D(I)=1+\beta I+\alpha I^2.
$$
Assume positive parameters except $\beta>-2\sqrt\alpha$. The orthant is invariant, the denominator positive, and $N=S+I+R$ solves $N'=b-dN$. Hence solutions are bounded and global, and every periodic orbit lies on $N=b/d$. Infection remains positive when initially positive.

Multiply time by the original $d+\mu$ and divide populations by the endemic infection level. Absorb the changes into the parameters, so $d+\mu=I_*=1$. Define
$$
p=d+\delta,\quad D_*=D(1),\quad K=k/D_*,\quad
r=-(\beta+2\alpha)/D_*,\quad A=\alpha/D_*.
$$
On the invariant plane set $x=I-1$, $y=R-\mu/p$, so $S=1/K-x-y$. Multiply the field by $q(x)=V(x)/(1+x)$, where $V=1-rx+Ax^2=D(1+x)/D_*$. This is positive for $x>-1$. Then
$$
x'=(r-K)x-Ax^2-Ky=:w,\qquad y'=q(x)(\mu x-py).
$$
Put $\tau=r-K-p$ and $T=K\mu-p(r-K)$. These are trace and determinant. On Hopf, $\tau=0$, $T>0$, so $r=p+K>0$ and $4A>r^2$ because $V$ is positive at its positive vertex. Set
$$
u=pA/T,\quad L=u-r,\quad B=A-ur,\quad C=uA,\qquad
Q=V(1+ux)=1+Lx+Bx^2+Cx^3.
$$
Differentiating $w$ gives
$$
x'=w,\qquad w'=-T xQ/(1+x)-f(x)w,\quad f=pq-(r-K)+2Ax .
$$
On Hopf, $f=x(c+hx)/(1+x)$, $c=2A-p(1+r)$, $h=A(2+p)$.

Write $G(x)=2\int_0^x tQ(t)/(1+t)\,dt$, $z=\operatorname{sgn}(x)\sqrt{G(x)}$, $v=w/\sqrt T$. Then $z=x+O(x^2)$ is analytic near zero with $zz_x=xQ/(1+x)$. Divide the field by $\sqrt T z_x$ to get
$$
\dot z=v,\qquad \dot v=-z-\mathcal D(z)v,\quad
\mathcal D(z)=\frac{f(x)}{\sqrt{T}z_x}
=\frac{z}{\sqrt T}\mathcal R(x(z)),\qquad \mathcal R(x)=\frac{c+hx}{Q(x)}
$$
where the last equality for $\mathcal D$ uses Hopf.

## 2. Exact obstruction

Suppose the first even term of $\mathcal D$ is $e z^{2j}$. In signed polar coordinates $z=\rho\cos\theta$, $v=-\rho\sin\theta$,
$$
d\rho/d\theta=-\rho\mathcal D(\rho\cos\theta)\sin^2\theta/
 (1-\mathcal D(\rho\cos\theta)\sin\theta\cos\theta).
$$
The odd-only damping gives a reversible center, by reflecting in $z=0$ and reversing time between successive crossings of that line. For initial radius $s$, both radial solutions are $s+O(s^2)$ uniformly for one turn. The right sides at equal radii differ by $-e s^{2j+1}\cos^{2j}\theta\sin^2\theta+O(s^{2j+2})$. Since the radial derivative of the odd-only right side is $O(s)$, variation of constants gives this same leading term integrated over one turn for the return displacement. The integral multiplying $-e$ is positive. Hence the order is $j$ and $e>0$ means stable.

Let $F=h-cL$ and $H=B(5L-2)-3C$. By Lagrange inversion,
$$
[z^n]\mathcal R(x(z))=\frac1n[x^{n-1}]\mathcal R'(x)(G(x)/x^2)^{-n/2}.
$$
The program verifies these successive odd coefficients exactly.

| Degree | Assumption | Coefficient |
|---|---|---|
| 1 | Hopf | $F$ |
| 3 | $F=0$ | $cH/3$ |
| 5 | $F=H=0$ | $-2cB(L-1)(35L(L-1)+6)/45$ |

If $F=0$, then $cL=h>0$ and $h-c=p(A+1+r)>0$, forcing $L<0$ or $L>1$. If also $H=0$, then $B(5L-2)=3C>0$. Thus the final coefficient cannot vanish. This excludes order four and centers on the Hopf locus.

## 3. A branch containing all maximizers

In fact $F=H=0$ precludes $L>1$. Otherwise
$$
A=ru(5L-2)/(2L-2-3r),\qquad
p=2A(L-1)/(A+L(1+r)),
$$
with positive denominators. Now $u=L+r>1+r$, $5L-2>L$, and $2L-2-r>2L-2-3r>0$. Multiplying gives $A(2L-2-r)>rL(1+r)$, or $p>r$, impossible. Therefore every maximizer is on
$$
\tau=F=0,\qquad T>0,\qquad L<0,\qquad B<0.
\tag{*}
$$
Here $B<0$ at a maximizer follows from $H=0$.

Throughout (*) put $a=-L=r-u>0$, $m=-B=ru-A>0$. Then $c<0$ and $u>A/r>r/4$, so $a<3r/4$. From $F=0$,
$$
p=2A(1+a)/(a(1+r)-A)>r(4+3r)/(6+4r)>2r/3.
$$
Indeed the fraction increases with $A$ and decreases with $a$, and we can substitute $A=r^2/4$ and $a=3r/4$ in that order. Since $K\mu>p^2$ and $\mu<1$, also $r>p+p^2$, so $p<1/2$ and $u<r<3/4$. In particular $Q>0$ throughout $x>-1$, the energy coordinate is strictly increasing there, and the only endemic equilibrium is $x=w=0$. In fact $G$ diverges at both ends, because $Q(-1)>0$ and $C>0$.

On (*) the following dichotomy holds.

* If $H\le0$, the endemic state is globally asymptotically stable for nonnegative data with $I>0$.
* If $H>0$, there is at least one positive periodic orbit.

## 4. Energy comparison for the stable side

Assume (*), $H\le0$. Write $D=C/m$, $D_0=(5a+2)/3$. Here $D$ denotes a scalar, distinct from the incidence polynomial $D(I)$. We have $D\ge D_0>a$ and
$$
Q=1-ax-mx^2(1-Dx),\qquad \mathcal R=c(1-ax)/Q.
$$
For $-1<x<1/D$ set
$$
Z(x)=\frac{x^2(1-Dx)}{1-ax},\qquad
1-mZ=Q/(1-ax)>0,\qquad \mathcal R=\frac c{1-mZ}.
$$
We compare the two branches at the **same** $E=G(x)>0$. Direct differentiation, verified after clearing denominators in the program, gives
$$
\frac{dZ}{dE}=\frac{1-ZJ(x)}{1-mZ},
$$
$$
J(x)=\frac{(1+a)(4a+3-(3a^2+2a)x)}{3(1-ax)^2(1-Dx)}
+\frac{(D-D_0)(3-2ax)(1+x)}{2x(1-ax)^2(1-Dx)}.
$$
The first summand is strictly increasing. Indeed the numerator $4a+3-(3a^2+2a)x$ divided by $1-Dx$ is positive and strictly increasing since
$3[D_0(4a+3)-(3a^2+2a)]=11a^2+17a+6>0$.
The remaining factor is positive increasing. The second summand is nonnegative on the right, nonpositive on the left. Hence $J_+>J_-$, using subscripts for the signs of $x$ at equal $E$.

The difference $W=Z_+-Z_-$ satisfies
$$
W'=\frac{m-J_-}{(1-mZ_+)(1-mZ_-)}W-
\frac{Z_+(J_+-J_-)}{1-mZ_+}.
$$
Both branches have $x_\pm=\pm\sqrt E+O(E)$, so the possibly singular coefficient is $O(E^{-1/2})$ at zero and integrable. With $W(0)=0$ an integrating factor gives $W<0$ for $0<x_+<1/D$. Since $c<0$, $\mathcal R_+>\mathcal R_-$. For $x_+\ge1/D$ the same comparison follows from $\mathcal R-c=cmx^2(1-Dx)/Q$, nonnegative on that right interval and strictly negative for $-1<x<0$. Therefore
$$
\mathcal D(z)>-\mathcal D(-z)\qquad(z>0).
$$

No periodic orbit is possible. Any such simple closed trajectory would have positive maxima and negative minima of $z$ since at $v=0$ the acceleration is $-z$. It crosses the ray $z=0,v>0$ exactly once per minimal period. All crossings are transverse with the same orientation, while a Jordan curve has winding number of magnitude at most one about the origin. Likewise there is one crossing with $v<0$. Thus each half has one turning point, because all turns on the right are maxima and all turns on the left are minima.

Reflect the left half by $z\mapsto-z$ and reverse time, leaving $v$ unchanged. Its damping on the right is $-\mathcal D(-z)$. On either the two upper or the two lower arcs, use $z$ as independent variable from the common axis crossing toward the turns. For right and reflected velocities the difference $U=v_R-v_L$ satisfies
$$
U'=\frac{z}{v_Rv_L}U-(\mathcal D(z)+\mathcal D(-z)),\qquad U(0)=0.
$$
Since $v_Rv_L>0$, $U$ is strictly negative and decreasing up to the first turn. On the upper arcs this forces the right turn strictly earlier in $z$, and on the lower arcs strictly later. They must be the same pair of turns, a contradiction.

## 5. Persistence and global dynamics

On (*) we have $N_*=b/d=1+1/K+\mu/p$, $D_*=1/(1+r+A)$ and
$$
kN_*-1=\frac{T(1-u)}{p(1+r+A)}>0.
$$
Thus $I'/I=k(N-I-R)/D(I)-1$ is bounded below by a positive number whenever $N$ is sufficiently close to $N_*$ and $I,R$ are sufficiently small. These inequalities remain strict in a small closed parameter neighborhood, working in the normalized units. The normalization varies smoothly there by the implicit function theorem since $T>0$.

For clarity, after a transient $N$ is close to $N_*$ and all populations have a common upper bound $M$. Choose $\eta>0$ small and $t_0$ large so that whenever $I\le\eta$ throughout an interval of length $t_0$,
$$
R(\text{end})\le M e^{-pt_0}+\mu\eta/p
$$
is small enough for the positive growth estimate. This choice is uniform since $p$ is bounded away from zero. A solution below $\eta$ indefinitely would then grow exponentially, impossible. Once $I$ reaches or exceeds $\eta$, every subsequent excursion below it satisfies $I\ge\eta e^{-t_0}$, since $I'/I\ge-1$ for the first $t_0$ units and growth is positive thereafter while below $\eta$. In particular every positive periodic orbit for nearby parameters lies entirely in a **common compact set** with $I$ bounded away from zero.

On (*) with $H\le0$ the endemic state is locally asymptotically stable on its plane by Section 2. Indeed $cH>0$ if $H<0$, and the degree-five coefficient is positive at $H=0$. It is also locally asymptotically stable in three dimensions by the center manifold stability theorem, since the invariant plane is a center manifold and the transverse eigenvalue is $-d<0$. The omega-limit set of any solution with $I>0$ is compact, lies on that plane and avoids $I=0$. Any point in this set generates a forward orbit there. Its omega-limit set must contain the endemic equilibrium by Poincaré–Bendixson and Section 4. Thus the original trajectory accumulates at that locally attracting equilibrium and converges to it.

On (*) with $H>0$ the equilibrium repels on its plane by Section 2. A nonstationary orbit starting near it on the plane cannot accumulate there, since the reverse flow has a locally attracting focus with arbitrarily small trapping neighborhoods. Persistence and Poincaré–Bendixson give a periodic orbit. It has strictly positive $S,R$ as well, since at either boundary face the corresponding derivative is strictly positive for $I>0$.

## 6. Global cycle bound nearby and its sharpness

At a maximal focus choose any sufficiently small neighborhood of the equilibrium. All positive periodic orbits for sufficiently close parameters lie inside it. Otherwise take parameters tending to the maximal point and points of periodic orbits outside the neighborhood. By compactness from Section 5 a subsequence converges. At every fixed negative time continuous dependence places the limiting backward trajectory in the same compact set. This gives a complete bounded trajectory of the limiting field there. Its alpha-limit set is nonempty and invariant. By global attraction the alpha-limit set contains the equilibrium, and Lyapunov stability then forces the trajectory to be constant. This contradicts the choice outside the neighborhood.

For a focus of order $j$, the signed one-turn displacement $\Delta(s)$ is analytic in $s$ and nearby parameters, with derivative of order $2j+1$ nonzero at zero and therefore throughout a small interval at nearby parameters. By Rolle's theorem there are at most $2j+1$ distinct zeros. One is zero and each small periodic orbit contributes two, one on each ray of the section. Angular velocity is locally positive and the increasing one-turn map has no higher-period points. Thus there are at most $j$ small cycles. In particular at each maximal point the preceding compactness argument makes three a bound for all positive periodic orbits at nearby parameters.

For attainment, keep $r,u$ fixed at a maximal point and vary $(\tau,p,A)$. Recover parameters by
$$
K=r-p-\tau,\quad
\mu=(pA/u+p(p+\tau))/K,\quad d=1-\mu,\quad \delta=p-d,\quad
b=d(1+1/K+\mu/p),\quad
(k,\alpha,\beta)=\frac{(K,A,-r-2A)}{1+r+A}.
$$
These formulas preserve $I_*=1$ and admissibility locally. On Hopf, $H_p=0$, $H_A=5L-2-3u<0$ and $F_p=A+(1+r)L=-2A(1-L)/p<0$ at $F=0$. Thus the Jacobian of $(F,H)$ in $(p,A)$ has rank two. If $\Delta(s)=\sum a_i s^i$, then $a_1=\exp(\pi\tau/\sqrt{T-\tau^2/4})-1$. On $a_1=0$, $a_3$ is a smooth nonzero factor times $F$. On $a_1=a_3=0$, $a_5$ is a smooth nonzero factor times $H$. Consequently $a_1,a_3,a_5$ are local coordinates. At their origin $C_7=a_7<0$.

Choose these three coordinates as the coefficients of $s,s^3,s^5$ in
$$
C_7 s(s^2-\varepsilon^2)(s^2-4\varepsilon^2)(s^2-9\varepsilon^2).
$$
By the return argument, $a_{2i}$ vanishes when all preceding odd coefficients vanish, for $1\le i\le3$. Smoothness gives $a_2=O(\varepsilon^6)$, $a_4=O(\varepsilon^4)$, $a_6=O(\varepsilon^2)$. Substituting $s=\varepsilon t$ and dividing by $\varepsilon^7$ gives convergence in $C^1$ on compact $t$ intervals to $C_7t(t^2-1)(t^2-4)(t^2-9)$. Its simple positive roots persist, producing three distinct hyperbolic cycles near every maximal point.

## 7. Exact arithmetic and error analysis

Run the supplied run.py with Python 3.12. The program uses only integers and exact rational fractions. There is no numerical tolerance or unchecked interval endpoint. It tests this parameter point in the original model:
$$
(b,d,\mu,\delta,k,\alpha,\beta)=
(12218/3211,41/741,700/741,8/247,247/15606,5/1734,-262/2601).
$$
The equilibrium is $(57,1,140/13)$. The checks include admissibility, the equilibrium equations, zero trace, positive determinant, successive odd coefficients zero, zero, positive, and the nonzero rank determinant.

The finite polynomial grids in the program certify identities by interpolation. They are not grids of model parameters. For degree one the result is multilinear in $L,c,h$ and independent of $B,C$. In higher orders take $h=cL$ and divide by $c$. For the fifth coefficient also substitute $C=B(5L-2)/3$. Each positive-degree coefficient of $Q$ is then of degree at most one in each variable separately. Division by a series of constant term one and raising such a series to a rational power preserve the bound that the coefficient of $x^j$ has separate degrees at most $j$, by the triangular recurrences. In particular for $g=G/x^2$ and $y=g^{-n/2}$ the code uses $gy'=(-n/2)g'y$. The coefficient in Section 2 has separate degrees at most $n$, so $n+1$ distinct values of each remaining variable suffice. No truncation affects any requested coefficient.

For Section 4 the checker verifies the numerator of $Z'$ and the identity
$$
2(1-ax)^3-(1+x)(2-(3D+a)x+2aDx^2)=2(1-ax)^3 ZJ.
$$
Both sides after cancellation have degrees at most $(3,1,3)$ in $(a,D,x)$, so the $4\times2\times4$ rational grid is exact. The derivative sign identity for $D_0$ has degree at most two in $a$. The program prints the interval only after all checks pass.

The returned interval concerns the maximum local cyclicity, not the number of cycles for every parameter choice. The global conclusions use the comparison and compactness arguments above.
