# A uniform linear layer bound for the periodic string problem

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90216, 17 December 2026

**Theorem.** Let $N\ge3$, $1/N^2<F<1/(N-1)^2$, and $0<\delta<1$. In the relaxation allowing all measurable mixtures of the two materials, **every global maximizer is a binary stack with fewer than $4200N$ layers**, up to null sets. In particular the original supremum over arbitrarily many finite layers is attained, and it suffices to search even counts between $2N$ and $4200N$.

This is a partial result. It gives a finite cap and attainment throughout the open interval, not the conjectured sharp cap $2N$. In particular, for each fixed $N$ the original assertion, including the universal quantifiers over contrast and dispersion in that interval, reduces to a sentence in the first-order theory of the reals. The bound is not intended for practical exhaustive computation.

The proposal [1] gives the fixed-moment formulation, a sharp arc comparison for binary stacks, and the minimum feasible count. Qian [2] proves existence and normality for the relaxed problem, extends the comparison and proves the sharp count near both ends. We use the normal switching condition, extend the arc argument to an auxiliary coefficient beyond the physical contrast range and exploit a constrained second variation at selected interfaces. In particular we do not assume that the switches are already discrete.

## 1. Normalize the period

Use $u=f''=(1-w)/\delta$ with $f$ periodic of mean zero and $w$ the density on a unit cell. In the relaxation $|u|\le1$, $\langle u\rangle=0$ and $a=\langle(f')^2\rangle=F/48$. The reduction in [1] (see also [2, Section 1] and [3, Remark 13.5]) reads
$$
r_1=-\delta^2 a,\qquad
r_2=2r_1^2-\delta^2\langle(4-\delta u)f^2\rangle .
$$
Put $t=x/\sqrt a$, $y(t)=f(x)/a$, $v=y'$, and keep the name $u=y''$ on the rescaled circle of length $L=1/\sqrt a=\sqrt{48/F}$. A bar denotes an average on this circle. Now $\bar y=0$, $\overline{v^2}=1$, and we minimize
$$
 I_\delta=\overline{(4-\delta u)y^2}
 =\overline{4y^2+2\delta yv^2}.
$$
Write $I_\theta$ for the same expression with a general coefficient $\theta$.

For clarity, existence follows by compactness: a feasible trial is given below, and the mean constraints and acceleration bound give uniform bounds and compactness in $C^1$ for fixed $L$. The acceleration bound passes to the limit, and the second expression is continuous. We work with any global minimizer.

By [2, Theorem 1, Section 2], in these variables there are constants $\lambda,\eta$ and a periodic $C^{1,1}$ switching function
$$
 \phi=p-\delta y^2+2\lambda y-\eta,\qquad
 p''=2(4-\delta u)y-2\delta,\qquad
 u=-\operatorname{sgn}\phi\quad\text{where }\phi\ne0 .
$$
Indeed divide the original switching function by $a^2$ and take $\lambda=\mu/a$ in the notation of [2]. The normality hypothesis holds since $F$ is not a reciprocal square. All control identities hold almost everywhere. In particular
$$
 \phi''=A+B u,\qquad
 A=8y-2\delta(1+v^2),\qquad B=2\lambda-4\delta y.                 \tag{1}
$$
We will need the sign of $B$ only in regions where simple convexity cannot already bound the number of switches.


## 2. An excess budget and an auxiliary contrast

We claim
$$
 I_\theta\ge24/5\quad(0\le\theta\le3/2),\qquad
 L(I_\delta-24/5)<125\quad\text{at a minimum}.                \tag{2}
$$
For the upper estimate take the repeated equal bilayer with $M=N-1$ repeats on the original unit circle and multiply its control by $M\sqrt F<1$. The unscaled bilayer repetition has energy $1/(48M^2)$, mean square of its corrector $(6/5)/(48M^2)^2$, and zero mean of $u f^2$ by sign reversal after a half cell. These also follow from the elementary traversal below. The trial is feasible and has normalized $I_\delta=(24/5)/(M^2 F)$. Hence
$$
 L(I_\delta-24/5)<\tfrac{24}5\sqrt{48}\, N\big((N/(N-1))^2-1\big)
 \le \tfrac{24}5\sqrt{48}\cdot15/4<125
$$
since the factor depending on $N$ is $2+3/M+1/M^2$.

For the lower estimate, write $L(I_\theta-24/5)$ as the integral of
$$
 V(y)+W(y)v^2,\qquad V(y)=4y^2-2\theta y+24/5,\quad W(y)=2\theta y-48/5.
$$
The integral on $\{v=0\}$ is nonnegative since $V>0$. On each component of $\{v\ne0\}$ orient time so $y$ increases from $m$ to $H$. The speed $s=|v|$ satisfies
$$
 s(y)^2\le s_0(y)^2=2\min(y-m,H-y)
$$
by integrating the acceleration bound from both ends. The arc contributes $\int_m^H (V/s+Ws)\,dy$; use compact subarcs then take limits, since the original integrand is bounded. The fastest traversal at $s_0$ has duration $T=2\sqrt{H-m}$. Write $b=(H+m)/2$, $\tau=T^2/12$, so $H=b+3\tau/2$ and $s_0^2\le3\tau$.


The average of the integrand under this traversal is
$$
 D=4b^2+2\theta b(\tau-1)+\tfrac{24}5(\tau-1)^2.
$$
Indeed on the first half $y=m+t^2/2$, $s_0=t$, and the other half reverses time and reflects height about $b$. Hence the mean height is $b$, the mean of $s_0^2$ is $\tau$, the height variance is $6\tau^2/5$, and the means of $ys_0^2$ and $(y-b)_+s_0^2$ are $b\tau$ and $3\tau^2/10$, respectively.

* If $\tau\le4$, replacing $s$ by $s_0$ cannot increase the arc cost. For $W\le0$ this is immediate. For $W>0$ we have $y>0$ and $V-Ws_0^2\ge V-12W\ge4y^2-39y+120>0$, so $V/s+Ws$ is decreasing throughout. Thus the contribution is at least $TD$, nonnegative by completing the square.
* If $\tau\ge4$, replacing $s$ by $s_0$ in the first term is favorable, while for the second we can lose at most
$$
 \int_m^H W_+ s_0\,dy \le T\left(2\theta\tau b_++\tfrac35\theta\tau^2\right).
$$
Here $W_+\le 2\theta(b_++(y-b)_+)$. Since $2\theta b(\tau-1)-2\theta\tau b_+\ge-2\theta |b|\tau$, the actual contribution divided by $T$ is at least
$$
 \left(\tfrac{24}5(3/4)^2-\theta^2/4-\tfrac35\theta\right)\tau^2
 \ \ge\ \tfrac{99}{80}\tau^2 .
$$
This already costs more than 125 on this one arc, as $(99/80)16\sqrt{48}>125$.

These bounds sum even for countably many arcs by absolute integrability. This proves (2); in particular every moving arc of a minimizer has $\tau<4$ and $v^2<12$ everywhere.

Integrate $\phi u\le0$ and use $\overline{yu}=-1$ and $\overline{pu}=\overline{p''y}$. This gives
$$
 0\ge\overline{\phi u}=8\overline{y^2}-3\delta\overline{u y^2}-2\lambda,
 \qquad \lambda\ge I_{3\delta/2}\ge24/5.                      \tag{3}
$$
This is the reason to allow the larger auxiliary coefficient.

We need one more consequence of the budget:
$$
 y\ge9/4\quad\Longrightarrow\quad v^2<15/2.                   \tag{4}
$$
If both $y\ge9/4$ and $v^2\ge15/2$ held, the arc would have $\tau\ge5/2$ and $H\ge y+v^2/2\ge6$. At $\theta=\delta$, for $\tau\ge16/5$ completing the square gives
$$
 TD\ge\sqrt{12\cdot16/5}\,(24/5-1/4)(11/5)^2>125 .
$$
For $5/2\le\tau\le16/5$ we have $b\ge 6-3\tau/2>0$. Discarding a nonnegative cross term gives
$$
 TD\ge \sqrt{30}\left[4(6-3\tau/2)^2+(24/5)(\tau-1)^2\right]>125
$$
since the quadratic has minimum $648/23$. Both alternatives contradict (2), proving (4).


## 3. A short-interval alternative

Put $h=1/100$. The Lipschitz constants of $A,B$ in (1) are at most 42 and 14 since $A'=(8-4\delta u)v$, $B'=-4\delta v$, $|v|<\sqrt{12}$. Consider any open interval of length at most $h$ (take minima over its closure).

If $B\le1/2$ somewhere, (3) gives $\delta y\ge91/40>9/4$ there. By (4), if $B\ge0$ at that point, $A-|B|>8(91/40)-17-1/2=7/10$. If $B<0$, then $A-|B|=A+B>4(91/40)+48/5-17>7/10$. Thus $A-|B|>0$ throughout the interval since $56h<7/10$. It follows that $\phi$ is strictly convex there and has at most two zeros.

Otherwise let $B_0=\min B>1/2$. Choose $\sigma\in\{1,-1\}$ with $\sigma A\ge0$ at the midpoint. Then $\sigma A\ge-21h$ on the interval. Write $\psi=\sigma\phi$. We have
$$
 \psi''\ge-(B_0+35h)\quad\text{a.e.},\qquad
 \psi''=\sigma A+B>0\quad\text{a.e. on }\{\psi<0\}.            \tag{5}
$$
In fact the latter bound is at least $B_0-21h$. Each component of $\{\psi<0\}$ is strictly convex in the sense that the function is strictly convex on it. Every endpoint interior to the interval has nonzero derivative: a tangent of slope zero there would put the whole component above zero. Call a zero of $\phi$ with nonzero derivative a **crossing**. Crossings are isolated. We have not excluded accumulations of distinct crossings.


## 4. Room for exact constraint corrections

Let $Z=\{\phi=0\}$. We have $\phi'=\phi''=0$ almost everywhere on $Z$ by the level-set derivative rule, applied twice. In fact $|u|<1$ almost everywhere there. On the part where $u=e$ with $e$ fixed at $+1$ or $-1$, we have $A+eB=0$ almost everywhere. Differentiating this level set gives $(8-6\delta e)v=0$ there almost everywhere, hence $v=0$ and then $u=v'=0$ almost everywhere on that part, a contradiction unless it is null.

Consider two-sided variations of the following kinds:

* A bounded control addition supported on $Z_j=Z\cap\{|u|\le1-1/j\}$ for some integer $j\ge2$.
* Moving a crossing by a small signed distance, leaving everything else fixed. By isolation this just moves a jump between opposite unit values. Its first variation in control is a point mass of weight (left value minus right value) times signed velocity.

Finite collections can be combined, using disjoint neighborhoods for distinct crossings. For first variation $w$ (a signed measure), the two linearized constraints, omitting the common normalization, are
$$
 \int dw=0,\qquad -2\int y\,dw=0.                           \tag{6}
$$
Indeed define the inverse second derivative on arbitrary inputs by subtracting their mean and returning the mean-zero periodic primitive of order two. Applied to $w$ it gives $g$ with $g''=w-L^{-1}\int dw$ in distribution notation; then $2\int v g'=-2\int y\,dw$.


**Rank claim.** These variations span both constraint coordinates. Let $D_0$ be the union of the closure of all crossings and the closed support of Lebesgue measure restricted to $Z$. Outside $D_0$ the control is locally constant almost everywhere, equal to $+1$ or $-1$. Indeed take a short interval disjoint from $D_0$. There are no crossings and its zero set has measure zero. In the strictly convex case any sign change would have a crossing (an interior zero with horizontal tangent is a minimum). In case (5) a negative component of $\psi$ cannot have an interior endpoint. This gives the assertion, and hence constancy almost everywhere on each complementary arc. In particular $D_0$ cannot be empty by the zero mean constraint.

If rank failed there would be a nontrivial linear combination of the constraints vanishing on all these variations. Its continuous density $\alpha+\beta y$ would vanish at every crossing and almost everywhere on every $Z_j$. Their union covers $Z$ up to a null set. Thus the density vanishes on $D_0$, forcing $\beta\ne0$ and $y$ constant on $D_0$. This set cannot be the entire circle since $\overline{v^2}=1$. On any complementary arc of length $d$ the acceleration is a single sign and endpoint heights agree. Therefore the two endpoint slopes have opposite signs and absolute value $d/2$. Each endpoint is isolated in $D_0$ since the height level is crossed there with nonzero slope. The next complementary arc must have the same length and opposite acceleration by continuity of $v$. Continuing around the circle yields equal alternating arcs, finitely many since $d>0$. If there are $2k$, then $1=\overline{v^2}=d^2/12$ and $L=2kd$ gives $F=1/k^2$, excluded. This proves the rank claim.

Thus any finite variation satisfying (6) can be corrected to an exactly feasible one with the same initial velocities. Include two independent constraint directions and use the ordinary implicit function theorem. To justify its use for moving jumps, the zero-mean inverse second derivative has a continuous periodic Green kernel with bounded piecewise linear first derivative (on $0<t<L$ use $t/2-t^2/(2L)-L/12$). Translating a point source is continuous for its image in $C^0\cap H^1$ by continuity and $L^2$ translation. Integration over the strip swept by an interface therefore gives a continuously differentiable map into that space. The two constraints are $C^1$ in all parameters, including the bounded additions. The corrections have derivative zero at the origin. No second differentiability of the corrected parameter curve is needed.

## 5. The constrained quadratic test

For a direction of Section 4 satisfying (6), write $m_i$ for its masses at the selected crossings $t_i$, and $g$ for its mean-zero primitive with $g''=w$. We claim
$$
 0\le \int\big[(4-2\delta u)g^2-\tfrac12 B(g')^2\big]\,dt
          +\tfrac14\sum_i|\phi'(t_i)|\,m_i^2 .                \tag{7}
$$
Take the corrected feasible family with parameter $s$. Let $d_s$ be the change in $y$, so $d_s=sg+o(s)$ in $C^0\cap H^1$. Expand the unaveraged Lagrangian $\int(4y^2+2\delta yv^2-\lambda v^2)$. Its change equals that of the objective times $L$ and is nonnegative. The linear part is exactly $\int\phi\,d_s''$ by two integrations by parts, (1) and the mean constraints. The quadratic part is the integral in (7) with $g$ replaced by $d_s$: integrate $4\delta v d_s d_s'$ by parts. The remainder $2\delta\int d_s(d_s')^2$ is $O(|s|^3)$.


For the linear part the bounded additions give zero because they are supported on $Z$. An interface displaced by $\Delta_i=s\alpha_i+o(s)$ contributes the signed integral
$$
 j_i\int_{t_i}^{t_i+\Delta_i}\phi(t)\,dt
 =j_i\phi'(t_i)\Delta_i^2/2+o(s^2),
$$
where $j_i$ is the left value of $u$ minus the right. Since $j_i=2\operatorname{sgn}\phi'(t_i)$ and $m_i=j_i\alpha_i$, division by $s^2$ gives exactly (7), including crossings used only for correction with $\alpha_i=0$.

**No positive-measure zero set.** In the strictly convex intervals the zero set is null. If $Z$ has positive measure, some interval of the second kind of Section 3 meets a $Z_j$ in positive measure. In local coordinates choose a nonzero bounded function $w$ supported there orthogonal to $1,t,t^2,y$. This is possible by using five disjoint subsets of positive measure. Then (6) holds. The primitive $g$ can be taken supported on the interval: integrate twice from its left endpoint with zero initial data; the first two moment conditions force zero terminal data, and the third gives zero mean. By Cauchy–Schwarz $\int g^2\le h^2\int(g')^2$. Thus (7) has right side at most $(6h^2-B_0/2)\int(g')^2<0$, impossible. Hence $Z$ is null and $u$ is binary almost everywhere.


## 6. Three pairs of crossings

Consider an interval of the second kind. Suppose $\{\psi<0\}$ has four or more distinct components there. Select any four in increasing order; they need not be consecutive. For $i=1,2,3$ let $a_i$ be the right end of the $i$th selected component and $b_i$ the left end of the next. All six points are interior crossings by (5). They bound three disjoint intervals of positive lengths $d_i=b_i-a_i$. Since $\psi'(a_i)>0>\psi'(b_i)$, integration of (5) gives
$$
 |\phi'(a_i)|+|\phi'(b_i)|\le(B_0+35h)d_i .
$$
This does not require a fixed sign between the endpoints.

Choose three real numbers $c_i$, not all zero, with
$$
 \sum c_i d_i=0,\qquad \sum c_i(y(a_i)-y(b_i))=0 .
$$
Put mass $c_i$ at $a_i$ and $-c_i$ at $b_i$. This satisfies (6). The primitive has $g'=\sum c_i{\bf1}_{(a_i,b_i)}$, which has mean zero. An antiderivative vanishing outside the short interval therefore exists, and subtracting its mean to get $g$ only decreases its squared integral. Consequently $\int g^2\le h^2\int(g')^2$ and $\int(g')^2=\sum c_i^2d_i>0$. The right side of (7) is at most
$$
 \left(6h^2-\tfrac{B_0}{2}+\tfrac{B_0+35h}{4}\right)\sum c_i^2d_i<0
$$
since $24h^2+35h<1/2<B_0$. This contradiction rules out four such components, including the possibility of arbitrarily many accumulating at a zero.


There are at most six crossings per open interval of length at most $h$, since each crossing bounds a negative component, and the strictly convex alternative gives at most two. The isolated crossings form a countable set. Partition the circle into $\lceil100L\rceil$ equal intervals, choosing the origin so no endpoint is a crossing. There are at most $6\lceil100L\rceil<4200N$ crossings, since $L<\sqrt{48}N$ and $N\ge3$. As $Z$ is null, $D_0$ is now precisely this finite set. Its complementary arcs are the layers, and mean zero enforces equal global phase fractions. Rescaling back proves the theorem.

**Finite reduction.** For any fixed even count the two sums of the positive widths must equal $1/2$. Integrating $f''=u$ twice gives polynomial formulas in the widths for the profiles on the layers: choose initial slope to make the integral of the derivative zero, then initial height to make the integral of $f$ zero. Both adjustments have denominator the total length, which is one. Both the moment and objective are polynomial after integrating each layer. Thus the existence of a $2N$-layer stack with no worse objective than every feasible stack below the cap is a real closed field formula for each fixed $N$. By the theorem this is equivalent to the desired optimality at that $N$, also when quantified over the stated $\delta,F$. This is a decidability statement for fixed $N$, not a test of all integers at once or a claim that quantifier elimination is inexpensive.

## Sources

1. X. Zhang and Z. Cui, [PC-90216 proposal #2055](https://github.com/OpenRSI-Foundation/physics-commons/issues/2055), [coefficients](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/32098e6932fb3f635768ecde96c95fb5543131f7/stack/coefficients.md), [gap and arc comparison](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/32098e6932fb3f635768ecde96c95fb5543131f7/stack/gap.md).
2. Q. Qian, [Commons solution #2293](https://github.com/OpenRSI-Foundation/physics-commons/issues/2293), [proof at e2efadc](https://github.com/QingyunQian/OpenProblemHunter/blob/e2efadcbabc7a4b5d81a59f1404bdf93dea7bca4/problems/PC-090216-acoustic-dispersion-boundaries/proof.md), especially Theorem 1 and Lemma 3.1.
3. L. Lóczi and D. I. Ketcheson, [An arbitrary-order effective medium equation for the one-dimensional linear wave equation with periodic coefficients](https://arxiv.org/pdf/2612.25594v1), Remark 13.5.
