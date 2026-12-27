# Copies of a direction from two touching cells

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on the cells of $323778$ and $323790$, which share an edge, and of $311049$ and $311055$, which share only the unit direction $e$. In both pairs every zero-padding probe allows the same answer within absolute error $1/1024$ after the last frame is erased, while the two ray minima lie on both sides of $1.75534$, respectively $1.80130$. One direction is drawn from the true cell's conditional Born law and $L$ pure copies along it are prepared; the least mean error of a joint measurement is of order $L^{-1/2}$ for the shared edge, of order $L^{-1}$ for the shared vertex when the source's Born density at $e$ is positive, and of order $L^{-2}$ when the source is the pure state along $-e$. With a fresh direction for every copy the error falls exponentially.

## Setting

Write $C=e^\gamma$, $h=\ln64$, $D(n)=\sigma(n)/n$, $R(n)=C\ln\ln n-D(n)$, $H(q)=2D(\operatorname{odd}q)$. The gates $(15,3,2)$, $(15,3,14)$, $(11,60,9)$, $(11,60,15)$ written from the sentinel $1$ give $323778=2\cdot3\cdot7\cdot13\cdot593$, $323790=2\cdot3\cdot5\cdot43\cdot251$, $311049=3^2\cdot17\cdot19\cdot107$ and $311055=3\cdot5\cdot89\cdot233$. The Klein64 cells, with unreduced integer vertices from the recursion of `../replay/first-frame-qubit-minimum.py`, are
$$\begin{aligned}
323778&:(64,28,19),(104,45,31),(48,21,14), & 323790&:(104,45,31),(120,52,35),(48,21,14),\\
311049&:(132,29,80),(79,17,48),(119,26,72), & 311055&:(131,28,80),(132,29,80),(105,23,64).
\end{aligned}$$
The first two share the edge spanned by $(104,45,31)$ and $(48,21,14)$; its normal $(-21,32,24)$ has dot products $8$ and $-16$ with the other two vertices. The last two share only $e\propto(132,29,80)$: the normal $(19,-12,-27)$ is orthogonal to $e$ and has dot products $1,5$ and $-7,-9$ with the other vertices.

## Arithmetic data

With 180-bit balls, each ray $k\mapsto R(64^kq)$ has its unique minimum at $k=1$: $(1.75528002,1.75528003)$ for $323778$, $(1.75540530,1.75540532)$ for $323790$, $(1.80126242,1.80126244)$ for $311049$, $(1.80132666,1.80132668)$ for $311055$. The values at $k=0$ exceed $2.05$ and $2.89$, and for $k\ge2$, $R(64^kq)\ge C\ln\ln(64^2q)-H(q)$, which exceeds $2.13$ and $2.16$. In each pair the two addresses have the same $2$-adic valuation, so
$$R(64^kq)-R(64^kp)=C\ln\frac{\ln q+kh}{\ln p+kh}-D(2^{a+6k})\big(D(\operatorname{odd}q)-D(\operatorname{odd}p)\big),$$
and $\sup_k|R(64^kq)-R(64^kp)|$ is below $0.000127045<2/1024$, respectively $0.000065405$. Readings with error $1/1024$ can therefore receive one common answer at every probe, and the answer carries no information about which cell is true.

## The experiment

The two cells have prior $1/2$. In each of $B$ independent groups a direction $\omega$ is drawn from the true cell's conditional Born law, density proportional to $1+r\cdot\omega$ for the source Bloch vector $r$, and $L$ copies of the pure state along $\omega$ are prepared; any joint measurement is allowed. Let $P^*$ be the least mean error. The Born mass of each cell is bounded below uniformly in $r$ (by $S^2/(16\pi^2)$ for a cell of area $S$, see Lemma 3).

## Theorem 1 (shared edge)

There are $a,A>0$ and $0<\eta<1$, uniform in $r$, with
$$\tfrac14(a/\sqrt L)^B\le P^*\le\min\{\eta^B,(A/\sqrt L)^B\}\qquad(B,L\ge1).$$

*Upper bound.* Let $\nu$ be the unit normal of the edge plane, measure $\nu\cdot\sigma$ on every copy and decide by the sign of the sum. Oriented towards the true side, each outcome has conditional mean $s=|\nu\cdot\omega|$. By Archimedes' theorem the area element is $ds\,d\phi$ about the axis $\nu$, so $s$ has a bounded density, uniformly in $r$. With $u=1/\sqrt L$ the Chernoff bound gives, per group,
$$\mathbb E\big[(\cosh u-s\sinh u)^L\big]\le e^{1/2}\,\mathbb E\,e^{-Ls\tanh u}\le\frac{e^{1/2}K}{L\tanh u}\le\frac A{\sqrt L},$$
and groups multiply. Measuring one copy per group and taking a small fixed $u$ gives $\cosh u-\mathbb E[s]\sinh u=\eta<1$, as $\mathbb E s>0$ is continuous and positive on the compact Bloch ball.

*Lower bound.* Choose a closed arc inside the common edge on which both conditional densities are bounded below; this is possible because $1+r\cdot\omega$ vanishes at most at one point, and by compactness finitely many arcs serve all $r$ with uniform constants. Reflection in the edge plane pairs the strip $0<s<d/\sqrt L$ beside the arc in one cell with its mirror in the other, for a small fixed $d\le1/2$. Both conditional laws dominate one reflection-paired sub-probability measure of mass at least $a_0/\sqrt L$. Mirror directions have $\omega\cdot\omega'=1-2s^2$, so $L$ copies have squared overlap $(1-s^2)^L\ge(1-d^2/L)^L\ge1-d^2$. For two pure states of squared overlap $F$, the Helstrom error $\frac12(1-\sqrt{1-F})$ is at least $F/4$. The error of a measurement is linear in the states, so the paired part alone forces $P^*\ge\frac14(a_0/\sqrt L)^B(1-d^2)^B$. $\square$

## Lemma 3 (Born mass of a small set)

For every measurable set of directions of area $S$ and every $r$, $\int(1+r\cdot\omega)\,d\Omega\ge S^2/(4\pi)$.

*Proof.* The integral is affine in $r$, so its minimum over the ball is at $r=0$, where it is $S\ge S^2/(4\pi)$, or at a pure state. For a pure state the cap of area $S$ centred at the dark point $-r$ minimises it; with $x=1-\cos\theta$ the cap gives $\int_0^{S/2\pi}x\cdot2\pi\,dx=S^2/(4\pi)$. $\square$

## Theorem 2 (shared vertex)

With $\alpha=1+r\cdot e$ there are $a,A>0$ and $0<\eta<1$, uniform in $r$, with
$$\tfrac14\big[a(\alpha/L+L^{-2})\big]^B\le P^*\le\min\big\{\eta^B,[A(\alpha/L+L^{-2})]^B\big\}.$$
For $B=1$ the error is of order $L^{-1}$ when $\alpha>0$, and of order $L^{-2}$ for the pure source along $-e$, where $\alpha=0$.

*Upper bound.* Let $\theta$ be the angle from $\omega$ to $e$. Both edges leaving $e$ in each cell point strictly into the open half-space of that cell, so $s=|\nu\cdot\omega|\ge c\theta$ on both cells. With $r_\perp$ the part of $r$ orthogonal to $e$, $|r_\perp|^2\le(1-r\cdot e)(1+r\cdot e)\le2\alpha$, hence $1+r\cdot\omega\le\alpha+\theta^2/2+\theta\sqrt{2\alpha}\le2\alpha+\theta^2$. The same test as before gives, per group,
$$e^{1/2}K\int_0^\pi e^{-c'\sqrt L\,\theta}(\alpha+\theta^2)\,\theta\,d\theta\le A(\alpha/L+L^{-2}),$$
and the one-copy test gives $\eta^B$.

*Lower bound.* Let $\varepsilon=d/\sqrt L$ with a small fixed $d\le1/2$. In each cell the directions within $\varepsilon$ of $e$ form a set of area $\asymp\varepsilon^2$. If $\alpha\ge K\varepsilon^2$ with $K$ large, $1+r\cdot\omega\ge\alpha-\sqrt{2\alpha}\,\varepsilon-\varepsilon^2/2\ge\alpha/2$ there, so its Born mass is $\gg\alpha\varepsilon^2$; otherwise Lemma 3 gives $\gg\varepsilon^4$. Either way the mass is at least $a_0(\alpha\varepsilon^2+\varepsilon^4)\ge a_0d^4(\alpha/L+L^{-2})$. Couple equal sub-masses of the two sets in any way: two directions within $2\varepsilon$ of each other give one-copy squared overlap at least $1-\varepsilon^2$, so $L$ copies give at least $1-d^2$, and the Helstrom bound finishes as before. $\square$

## What the program checks

`touching-cell-copies.py` needs python-flint 0.9.0, loads `../replay/robin-erasure-tomography.py` for the cell vertices and runs in under a second. It checks the addresses and factorizations, the shared edge and vertex and the separating normals, the unique ray minima at $k=1$ and their enclosures, the margins at $k=0$ and from $k=2$, the bounds on all probe differences (exact terms for $k<2000$ and a tail bound beyond), and the two elementary inequalities used in the lower bounds.
