# Waist routes read by zeta zeros: a finite window and the limit of high windows

Section 38.18.4 drives the six prime clocks with ordinates of zeta zeros and compares the two waist routes, once with equal orientation and once with one route reflected. This note proves the values for the zeros number 270 to 649, the sixth power law for high windows with the coefficient $463/3150$, and the laws for neighbouring zeros and for blocks of consecutive zeros. The program `waist-clock-windows.py` does the finite part with interval arithmetic and exact rational numbers.

## 1. The model

The addresses $h\in\{0,1\}^6$, the role $b(h)=h_1h_4+h_2h_5+h_3h_6\bmod2$ and the clock number $n(h)=\prod p_i^{h_i}$ with $p=(2,3,5,7,11,13)$ are as in the section. The doubled directions of the two end lines differ by $d$ turns. For the equally oriented waist routes with outer leg $\pi/8$, $t_2=\sin(\pi/8)$ and $t_1=(1-t_2)/(1+t_2)$,
$$d=\frac2\pi\,|\arctan t_1-\arctan t_2|=0.0346439895056\ldots,$$
and $d=\frac12$ if one route is reflected. Each of the two explanations chooses an ordinate $\gamma,\gamma'$ and its own mounting angle. The difference of the predictions at $h$ is
$$\delta_h=\frac{(\gamma'-\gamma)\log n(h)}\pi+d\,b(h)\pmod1.$$
Up to $f$ readings of each explanation may be replaced and $e$ known positions are erased, $q=2f+e$. Two reports of half-width $x$ can agree if and only if $64-q$ of the points $\delta_h$ lie in an arc of length $4x$, because the mountings shift all $\delta_h$ by a common amount. So the critical half-width is $W/4$, where $W$ is the shortest arc that contains $64-q$ of the points.

## 2. The zeros number 270 to 649

For $\gamma=\gamma'$ the points are $0$ (36 times) and $d$ (28 times). For $q\le27$ both values remain, so $W=d$.

*Equal orientation.* The program rounds all phases to multiples of $2^{-55}$, which changes every shortest arc by less than $4\cdot2^{-55}$. For all 72010 pairs of different zeros, 37 points never fit into an arc shorter than $d$ plus this error. So $W/4=d/4$ for all $0\le q\le27$.

*The reflected route.* For $q\le13$ every choice of the six phases leaves $W\ge\frac12$ (see `orthogonal-clock-fits.md`, Theorem 2), so $W/4=\frac18$. For $q=14$ the least value is attained only by the zeros 271 and 417, and for $q=27$ only by 364 and 413:
$$\tfrac14W=0.12180039224550\ldots\quad(q=14),\qquad\tfrac14W=0.07335126528322506340\ldots\quad(q=27).$$
These are evaluated again with intervals from the zeros, and the next pair is more than the rounding error away.

## 3. High windows

Draw two zeros independently and uniformly, counted with multiplicity, among those with ordinates in $[T,2T]$. Let $\theta_i=(\gamma'-\gamma)\log p_i/\pi\bmod1$.

**Equidistribution.** For $k\in\mathbb Z^6\setminus\{0\}$ put $Y=\prod p_i^{2k_i}\ne1$. The mean of $e^{2\pi ik\cdot\theta}$ is $|N^{-1}\sum_\gamma Y^{i\gamma}|^2$. By the Riemann hypothesis, which is proved, $Y^{i\gamma}=Y^{\rho}/\sqrt Y$, and Landau's formula (E. Landau, Math. Ann. 71 (1911), 548-564)
$$\sum_{0<\gamma\le T}Y^\rho=-\frac T{2\pi}\Lambda(Y)+O_Y(\log T)$$
for fixed $Y>1$ (and its complex conjugate for $Y<1$) shows that the mean tends to 0. So $\theta$ becomes uniformly distributed on the torus. The probability of a set whose boundary has measure zero converges to its volume.

**Theorem 1.** Let the routes have equal orientation and keep all 64 addresses. For report half-widths $\frac d4+\eta$ with $0\le4\eta<\frac d6$ the probability of agreement tends to
$$\frac{463}{3150}\,(4\eta)^6.$$

*Proof.* Put $a=4\eta$ and $W=d+a$. Agreement means that all $\theta\cdot h+d\,b(h)$ lie in an arc of length $W$. For each $i$ there are two addresses that differ only in the bit $i$ and whose roles change by $0$, by $+1$ or by $-1$: set the partner bit $i\pm3$ to 0, or set it to 1 and choose the other two pairs of bits so that the role starts at 0 or at 1. Two points of an arc of length $W$ have a circular distance of at most $W$, so $\|\theta_i\|,\|\theta_i+d\|,\|\theta_i-d\|\le W$. Lift $\theta_i$ to $[-W,W]$. Since $2W+d<1$, $\|\theta_i+d\|\le W$ forces $\theta_i+d\le W$, so $\theta_i\le a$, and in the same way $\theta_i\ge-a$.

Then two linear terms differ by at most $6a<d$, so all points of role 1 lie above all points of role 0, and all points lie in an interval of length $d+6a<\frac12$. The shortest arc is this interval, and its length is $d+\max\theta\cdot(y-x)$ over $b(x)=0$, $b(y)=1$. So agreement is equivalent to $\theta\in aP$ with
$$P=\{v\in\mathbb R^6:\ v\cdot(y-x)\le1\text{ for all }b(x)=0,\ b(y)=1\}.$$
The differences $y-x$ include all $\pm e_i$, so $P\subset[-1,1]^6$ and $aP$ does not wrap around the torus. The boundary of $P$ consists of finitely many pieces of hyperplanes. The program finds the 498 different vectors $y-x$, computes the 57 vertices of $P$ by the double description method with exact fractions, triangulates $P$ by pulling the vertices in a fixed order, and adds the volumes of the simplices. The result is $\operatorname{vol}P=\frac{463}{3150}$. $\square$

## 4. Neighbouring zeros and blocks of consecutive zeros

**Small height differences.** Let $g=\gamma'-\gamma$ and $|g|\log30030/\pi<\frac14$. For the reflected route the points of role 0 lie in $[0,\frac14)$ or $(-\frac14,0]$, those of role 1 in the same interval translated by $\frac12$. With $q\le27$ at most 36 points have one role, so an arc with $64-q\ge37$ points contains both groups and covers one of the two gaps between them. Its length is $\frac12+\frac{|g|}\pi\log\frac Mm$, where $M$ is the largest kept clock number of the upper group and $m$ the smallest kept one of the lower group. The best choice deletes the extreme clock numbers. For $q=27$ the least ratio is $\frac{39}{154}$, so
$$W=\tfrac12-\tfrac{|g|}\pi\log\tfrac{154}{39}.$$

**Neighbouring zeros in the finite window.** For the 379 differences of neighbouring zeros among number 270 to 649, 37 kept addresses and half-width $(d+a)/4$: with equal orientation no pair agrees for $a=0$ or $a=\frac1{256}$, with the reflected route 313 and 318 pairs agree. Here the program evaluates the exact shortest arcs, also for differences that are not small.

**Blocks.** Let $L=\log T$. Take a start $j$ such that the zeros $j,\dots,j+K$ lie in $[T,2T]$, and choose $r\in\{1,\dots,K\}$ uniformly. Put $H_T=2\pi K/L$. By the Riemann hypothesis Littlewood's bound $S(t)=O(\log t/\log\log t)$ holds; see E. Carneiro, V. Chandee and M. Milinovich, Math. Ann. 356 (2013), 939-968, https://doi.org/10.1007/s00208-012-0876-z, for the sharpest constant. Write $N(t)=M(t)+E(t)$ with the smooth main term $M$, $M'(t)=\frac1{2\pi}\log\frac t{2\pi}$, and $E(t)=O(L/\log L)$ on $[T,2T]$. The multiplicity of a zero is bounded in the same way.

*Bounded blocks.* For $r\le CL$ the difference $M(\gamma_{j+r})-M(\gamma_j)$ is $r+O(L/\log L)$, and $M'=\frac L{2\pi}+O(1)$. Hence
$$\gamma_{j+r}-\gamma_j=\frac{2\pi r}L+O_C\Bigl(\frac1{\log L}\Bigr)$$
uniformly in $j$ and $r$. If $H_T\to H\in(0,\infty)$, then $g=\gamma_{j+r}-\gamma_j$ becomes uniform on $[0,H]$, and $\theta$ has the image of this law under $g\mapsto(g\log p_i/\pi)_i$. If $H_T\to0$, then $\theta\to0$.

*Long blocks.* For $k\ne0$ put $\omega=2\sum k_i\log p_i\ne0$. With $a=\gamma_j$, $b=\gamma_{j+K}$ the sum $\sum_re^{i\omega(\gamma_{j+r}-\gamma_j)}$ equals $e^{-i\omega a}\int_a^be^{i\omega t}\,dN(t)$ up to $O(L/\log L)$ from the end points. Integration by parts gives $O_\omega(L)$ for the part with $M$, because $M'=O(L)$ and $M''=O(1/T)$, and $O\bigl((1+|\omega|(b-a))L/\log L\bigr)$ for the part with $E$. As $b-a=O((K+L/\log L)/L)$, the mean over $r$ is $O_\omega(L/K+1/\log L)$. So $\theta$ becomes uniform on the torus if and only if $K/L\to\infty$. If $K/L$ stays bounded along a sequence, the limit is carried by a curve of finite length.

**Example.** Take the reflected route, 37 kept addresses, the half-width $0.12$ and $H=\frac1{16}$. Then $|g|\log30030/\pi<\frac14$ on the whole block, and agreement means $W\le0.48$, that is $|g|\ge c=\pi/(50\log\frac{154}{39})=0.04574942974\ldots$ For a fixed start and one uniform offset the limit probability is $1-c/H=0.26800912402334105\ldots$ For two independent offsets in the same block $g$ is the difference of two independent uniform variables on $[0,H]$, and the probability is $(1-c/H)^2=0.071828890559758605\ldots$

First posted as discussion comments on the book repository.
