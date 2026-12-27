# Contact windows and the strict neighbours of a target height

This note supports the paragraphs "Comparing zeros above and below a target height with contact windows (MODEL example)" in Section 30.9.4 of *Geometric Intuition for Quantum Computing*.

## 1. The contact window

Put the origin at the centre of the big cube of the central chair, $[-1,1]^3$ without its positive unit octant. The seven outer chairs are moved outwards by $\frac18$ along the two horizontal axes and not vertically. The central chair turns by the yaw $j$ about the vertical axis. The sweep of a route is monotone from $m-h_i$ to $m+h_i$ with $h_1=\arctan\frac{144}{745}$ and $h_2=\arctan\frac{65}{756}$. During the sweep the interiors must stay disjoint, and the marked bottom panel $[0,1]^2\times\{-1\}$ of the central chair must keep contact of positive area with the floor of the north-east notch, $[\frac18,\frac98]^2\times\{-1\}$.

**Claim 1.** Let $\cos\beta+\sin\beta=\frac98$, $0<\beta<\frac\pi4$. No interiors overlap at the yaw $j$ if and only if $j$ is within $\beta$ of a multiple of $\frac\pi2$. The one-turn sweep never passes. The two-turn sweep passes with contact if and only if $\lvert m\rvert\le\beta-h_2$ modulo $2\pi$.

*Proof.* In the slab $-1<z<0$ the central section is the full square $[-1,1]^2$, and each of the four outer chairs has the section $\{\frac18<\pm x,\pm y<\frac{17}8,\ \max(\pm x,\pm y)>\frac98\}$ in its quadrant. In the slab $0<z<1$ the central section is smaller and three such outer sections remain. There is no other slab with both. So only the full square counts.

Let $j\in[0,\frac\pi4]$ after folding, $A=\cos j+\sin j$, $D=\cos j-\sin j$. All coordinates of the turned square are at most $A$ in absolute value. If $A\le\frac98$, there is no overlap. Let $A>\frac98$. If $D>\frac18$, points of the open square near the vertex $(A,-D)$ (or its mirror image) lie in an open outer section. If $D\le\frac18$, the edge from $(A,-D)$ to $(-D,-A)$ meets the line of second coordinate $-\frac18$ at the first coordinate $(1-\frac18\cos j)/\sin j\ge\sqrt2-\frac18>\frac98$. Points of the open square slightly below lie in an open outer section.

The program shows $h_2<\beta<\min(h_1,2h_2)$. An interval of half-width $h_1$ does not fit into one of half-width $\beta$. For the two-turn route, $m$ is within $\beta-h_2<h_2$ of a multiple of $\frac\pi2$, so the sweep passes that multiple. At the three wrong multiples the panel lies in another quadrant and has no contact area with the floor. Near $0$ the square $[\frac14,\frac12]^2$ belongs to both surfaces for all $\lvert j\rvert\le\beta$, because $\tan\beta<\frac12$ and $\cos\beta+\sin\beta<2$. $\square$

So the window read out has the half-width $\beta-h_2$.

## 2. Five windows and the compatibility rule

For $p\in\{2,3,5,7,11\}$ the centre of the window is programmed as $\phi+m_p(\gamma)$ with $m_p(\gamma)=4\gamma\log p+s_p$. The report names the values of $3,5,7$ and gives those of $2,11$ as an unordered pair. A set of suspects, $\{2,5\}$ or $\{5,11\}$, is given and is the same for all explanations. An explanation consists of a height, an origin $\phi$, an assignment of the pair and at most one suspect whose value is arbitrary. All other values may be off by at most $e$.

Take two heights $x$ and $y$. Pair the values of the two explanations. Drop each pair in which one of the two values is declared arbitrary. For the pair of the prime $p$ under $x$ with the prime $r$ under $y$ put $\operatorname{res}=m_p(x)-m_r(y)$. A common report exists if and only if for some pairing and some choice of the arbitrary values all remaining residuals lie in a closed arc of length $4e$. Indeed two healthy values can meet if and only if the centres differ by at most $2e$, and the free difference of the origins moves the middle of the arc to 0. A dropped value can copy the healthy one.

Put

$$
D_*=\frac\pi{2\log(22/9)},\quad\delta=4D_*\log\tfrac{22}{21},\quad e_*=\frac\delta4,\quad x=\gamma,\quad y=\gamma-D_*-q,
$$

$a=4\log\frac73$, $b=4\log\frac{11}3$, $c=4\log\frac23$ and $u=4\gamma\log\frac2{11}+D_*b+s_2-s_{11}$.

**Claim 2.** Let $e=e_*$ and $\lvert q\rvert\le0.01$. For either set of suspects, $\gamma$ and $\gamma-D_*-q$ are compatible if and only if $q\ge0$ and $u\in[-\delta-bq,\delta+cq]$ modulo $2\pi$.

*Proof.* Here $4e_*=\delta<0.33$. Measure all residuals relative to that of the prime 3, which is never suspected. As $4D_*\log\frac{22}9=2\pi$, the prime 7, also never suspected, has the residual $-\delta+aq$ modulo $2\pi$. So $q\ge0$ is necessary: the two named residuals have the distance $\delta-aq$.

If 2 and 11 keep their own names in both explanations, the residual of 2 lies in $(-3,-2)$ and that of 11 in $(2,4)$ modulo $2\pi$. One of them is not suspected. It is farther than $\delta$ from 0. So the pair must be exchanged. The residual of 5 lies in $(3,4)$ and must be dropped too. This uses the arbitrary value of at least one explanation for the prime 5. The other explanation can declare the second suspect arbitrary, which drops one of the two exchanged pairs. Depending on which explanation does this, the remaining third residual is

$$
u+bq\qquad\text{or}\qquad-u+cq .
$$

Here $D_*(b+c)=2\pi$ was used for the second. Both cases are possible for both sets of suspects. Dropping only the prime 5 leaves both residuals and is a stronger condition.

Let $q\ge0$. The arcs of length $\delta$ that contain 0 and $-\delta+aq$ start between $-\delta$ and $-\delta+aq$. They cover $[-\delta,aq]$. So the condition is $u+bq\in[-\delta,aq]$ or $-u+cq\in[-\delta,aq]$, that is,

$$
u\in[-\delta-bq,(a-b)q]\cup[(c-a)q,\delta+cq].
$$

The two intervals overlap because $2a>b+c$, that is, $(7/3)^2>22/9$. $\square$

## 3. The nearest zeros on each side

Assume nothing beyond the classical Riemann hypothesis, which is frozen as `D5/S3/Zeros/GRH.riemannHypothesis`. Take the positive ordinates up to $T$ with multiplicity as anchors $\gamma$. Let $\gamma'$ be the largest ordinate strictly below $\gamma-D_*$, or the smallest one strictly above it.

J. E. Littlewood (*On the zeros of the Riemann zeta-function*, Proceedings of the Cambridge Philosophical Society 22 (1924), 295–318; original not checked for this note) proved under the Riemann hypothesis that the remainder of the zero-counting formula is $S(t)=O(\log t/\log\log t)$. The main term grows by about $\frac{h}{2\pi}\log t$ over a length $h$. So for a suitable constant $K$ each interval of length $K/\log\log t$ near a large height $t$ contains an ordinate, on each side of $\gamma-D_*$. Hence $q=\gamma-\gamma'-D_*$ tends to 0 as $\gamma\to\infty$. It is positive for the lower neighbour and negative for the upper one.

*Upper neighbour.* For all large anchors $-0.01\le q<0$, and by Claim 2 the two heights are not compatible.

*Lower neighbour.* The phase $u$ has the frequency $4\log\frac2{11}\ne0$ in $\gamma$. The frozen estimate `D5/S3/Weil/ZetaExplicit/LandauUniformCutoff.actual_cutoff_landau_envelope` gives $\sum_{0<\gamma\le T}e^{iku}=O_k(T)$ for every fixed $k\ne0$, and the number of ordinates is asymptotic to $\frac{T\log T}{2\pi}$. By Weyl's criterion $u$ becomes uniform on the circle. For each $\eta>0$ and all large anchors the arc of Claim 2 lies between $[-\delta+\eta,\delta-\eta]$ and $[-\delta-\eta,\delta+\eta]$. So the fraction of compatible anchors tends to

$$
\frac{2\delta}{2\pi}=\frac\delta\pi=10.4093\ldots\ \text{percent}.
$$

## 4. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/chair-contact-window-neighbours.py` tests the overlap condition at 420 exact rational yaws and encloses all constants. It also compares Claim 2 with a direct search over pairings and arbitrary values at synthetic heights (floating point).

First posted as a discussion comment on the book repository.
