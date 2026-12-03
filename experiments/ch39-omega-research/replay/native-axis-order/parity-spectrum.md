# Which clock-error curves can come from rational starting rays?

The nominal triple-orthogonality event on a real projective quaternion ray has a finite set of incident cube-vertex pairs $(s,t)$ up to simultaneous reversal. Split these classes by the product of their six signs, and denote their counts by $n_+,n_-$. Let $F_x(A)$ be the limiting frequency of ordinates that remain successful for all additive displacements of magnitude at most $A$. The six-prime model gives
$$
F_x(A)=n_+P_+(A)+n_-P_-(A).
$$
Indeed each active address belongs to just one class. Crossing its first isolated boundary takes the address to an inactive one. The eroded address cells are therefore disjoint up to boundaries of Haar measure zero, even for a ray incident to many classes. Here $P_+,P_-$ are the previously calculated class frequencies. [Stable frequency formula and prime-phase input](robust-parity-density.md)

Consequently two noiseless limiting readings recover the **ordered** counts. The nominal reading gives $n=n_++n_-=128F_x(0)$. At any fixed $0<A\le\pi/(8\log13)$ one has
$$
n_+=\frac{F_x(A)-nP_-(A)}{P_+(A)-P_-(A)},\qquad n_-=n-n_+ .
$$
The denominator is $A^6\prod_p\log p/\pi^6$. An absolute error $\epsilon$ in the second reading, with the first known exactly, perturbs the inferred value of $n_+$ by at most $\epsilon/(P_+-P_-)$. Rounding recovers it when $2\epsilon<P_+-P_-$. The division amplifies observational error at small $A$.

**A mod-four obstruction.** If the starting ray has a rational representative then its rotation $O$ has rational entries. Write $O=M/d$ with $M$ integral and $d$ its least positive common denominator. If $d$ were even, every column would have square norm $d^2\equiv0\pmod4$. Three integer squares sum to zero modulo four only when all three are even squares, forcing every entry of $M$ even and contradicting minimality. Thus $d$ is odd. Each row and column has exactly one odd entry because its square norm is one modulo four. Write $s=\mathbf1-2a$, $t=\mathbf1-2b$ with binary column vectors $a,b$, and put $K=\mathbf1^TM\mathbf1$. The incidence relation $t^TMs=-d$ reduces modulo four to
$$
2(|a|+|b|)\equiv K+d\pmod4 .
$$
Every class seen by this rotation has the same parity $(-1)^{(K+d)/2}$. In particular, two measured counts that are both positive exclude all rational starting rays.

**The complete list.** Up to interchanging the two counts, all possibilities over the reals are
$$
(0,0),\ (0,1),\ (0,2),\ (1,1),\ (1,2),\ (0,6),\ (3,6),\ (0,12).
$$
Over the rationals the attainable entries in this list are exactly the five with a zero component. A quarter turn of either cube frame permutes two coordinates and changes the product of its three signs, so both orders of each unequal pair occur on the corresponding domain.

For exhaustiveness use the existing incidence spectrum and its independent left and right cube-rotation classification. With $N=2(n_++n_-)$ the only real totals are $0,2,4,6,12,18,24$. The cases $N=6,18,24$ are each single cube-frame orbits, on which the unordered parity counts are constant. The exact examples in the replay give $(1,2),(3,6),(0,12)$ respectively. A rotation with $N=12$ must share a body diagonal with the cube. Indeed the nonvertex two-hit-row or two-hit-column families have totals $4,6,18$, and the remaining no-shared-diagonal case has at most four hits. If $Ob=c$ for vertices $b,c$, the rows $\pm b$ give six hits and the columns $\pm c$ give six others. These two sets cannot intersect since $(Ob)\cdot(\pm c)=\pm3$. In the row of $b$ a target with $c\cdot t=-1$ differs from $c$ in two signs, so its three-sign product agrees with that of $c$. The same argument applies to the columns and to simultaneous reversal. All twelve therefore have one parity. At $N=2,4$, the possible splits follow from the total, and the witnesses below realize each. [Pinned real spectrum and orbit proof](https://github.com/the-omega-institute/trureturing-experiments/blob/1e9bf8b965ff49b10498124fb7f40b55e80b1914/experiments/ch39-omega-research/replay/native-axis-order/cube-incidence-spectrum.md)

The previous rational witnesses for $N=0,2,4,12,24$ supply all five pure cases. To see mixed parities directly, put $b=(-1,1,1)$, $a=(1,1,1)$ and $c=(0,(1+\sqrt5)/2,(1-\sqrt5)/2)$. Let $O_0$ take the ordered basis $(a,b,a\times b)$ to $(a,c,a\times c)$, and let $A(t)$ act by $v\mapsto qv\bar q/|q|^2$ for $q=(1,tb)$. The starting-ray convention $v\mapsto\bar xvx/|x|^2$ gives the same rotation by taking the conjugate projective lift of the full matrix. For $O_0A(t)$ the ordered pairs $(n_+,n_-)$ at $t=2,-\sqrt5,0$ are $(1,1),(2,1),(6,3)$ respectively. The isolated rays from the sixth-order comparison are themselves in one cube-frame orbit. With Hamilton basis element $k$, the integer identity $k(1,0,2,2)(1-k)=-(1,2,2,-3)$ gives a half turn and a quarter turn about the third axis on the two sides. The [strict identity and its six precursor roots](ReplayActiveGateFlip.lean) replay with 158 transitive declarations and zero axioms. The mod-four obstruction, real classification and error estimate above are analytical deductions. [Exact rational and quadratic-field witness enumeration](parity-spectrum.py)
