# Three labels attain the largest CPTP planar endpoint amplitude

Consider a simulator with one qubit and a retained classical label at the midpoint. The label is sampled independently of the input from fixed probabilities $p_j$. The maps $A_j,B_j$ are arbitrary CPTP qubit channels and both standalone calibrations average over these same probabilities. Both averages equal the completely depolarizing channel. This is a mathematical model for the midpoint composition question. [Two-step phase model](ch39-two-step-phase-memory.md) · [Chapter 39 composition question](https://github.com/the-omega-institute/trureturing-books/issues/8449)

Run the exact controls from the experiment repository root.

    python3 -IBS experiments/ch39-omega-research/replay/ch39-planar-midpoint-memory.py

 Write $\mathcal D$ for the completely depolarizing channel, $\Pi$ for the Bloch projection to the transverse $X,Y$ plane, and $R$ for the quarter turn about $Z$. The target unital channel has Bloch matrix $\eta R\Pi$.

Take the three transverse unit vectors
\[
 a_0=(1,0,0),\quad a_1=(-1/2,\sqrt3/2,0),\quad a_2=(-1/2,-\sqrt3/2,0)
\]
with equal probabilities, and fix any unit Bloch vector $b$. The branch $A_j$ measures the two outcomes along $a_j$ and prepares $\pm b$ with the outcome sign. The branch $B_j$ measures along $b$ and prepares $\pm Ra_j$. Both branch families are entanglement-breaking CPTP channels. Each standalone average is $\mathcal D$ because $\sum_j a_j=0$. Retaining the label gives an endpoint Bloch matrix
\[
 \frac13\sum_j (Ra_j)b^T b a_j^T=\frac12R\Pi .
\]
Its normalized Choi spectrum is $(1/2,1/4,1/4,0)$. The opposite Choi eigenvalue $(1-2\eta)/4$ shows that no CPTP target of this form has $\eta>1/2$. Mixing each $B_j$ with $\mathcal D$ by a factor $2\eta$ realizes all $\eta\in[0,1/2]$ with three or fewer labels and retains both reset calibrations.

With two labels, let $0<p\le1/2$ be the first probability and put $\kappa=p/(1-p)$. The second Bloch linear part of each standalone instrument is $-\kappa$ times the first because its average vanishes. Consequently the endpoint linear part is $\kappa M_B M_A$ for the two first-branch linear parts.

Write either linear part in signed singular coordinates as $\operatorname{diag}(s_1,s_2,t)$, where $s_1,s_2$ are the two largest singular values and the signed third value is $t$. The rotations are unitary changes of input and output frame. Nonnegativity of Bell-state expectations in the Choi matrices of the two branches gives
\[
 s_1+s_2\le 1+t,\qquad \kappa(s_1+s_2)\le1-\kappa t.
\]
Translation terms give zero in those Bell-state expectations, so this applies to nonunital branches. Summing gives $s_1+s_2\le1/(2p)$. A nonzero planar endpoint has rank two, so at least one of the two factors has rank two and satisfies the stronger sum bound $s_1+s_2\le1$. The two largest singular values have product at most one fourth of the square of their sum. Apply this also to the other factor and use submultiplicativity of the second exterior power to obtain
\[
 \eta \le \frac{\kappa}{8p}=\frac1{8(1-p)}\le\frac14 .
\]
For attainment at and below that bound, use two equally likely opposite transfers $A_\pm$ with Bloch matrices $\pm\Pi/2$ and $B_\pm$ with matrices $\pm 2\eta R\Pi$. At $0\le\eta\le1/4$ each is a unitary post-conjugation of a CPTP Pauli mixture. Both sums are zero and their endpoint product is $\eta R\Pi$. One label forces both branches to equal $\mathcal D$ and gives $\eta=0$.

Thus within this specified simulator class, an endpoint with $0<\eta\le1/4$ needs exactly two labels, and $1/4<\eta\le1/2$ needs exactly three. The $\eta=0$ target needs one. The three-direction construction uses exact real algebraic coefficients. It specifies an independent simulator via measurement and preparation and does not require the native inherited-lift Hopf phase law to implement the extremal amplitude.

## Unequal planar singular values

Work in the fixed-probability, one-qubit reset class of the current planar experiment. Let the target be unital with two nonzero singular values $x,y>0$ and third singular value zero. After unitary changes of Bloch frames, the target matrix is $\operatorname{diag}(x,y,0)$. Complete positivity is equivalent to $x+y\le1$ by the four Pauli Choi eigenvalues.

For a binary label with first probability $p\le1/2$, put $\kappa=p/(1-p)$. As in the planar experiment, the endpoint linear part is $\kappa M_B M_A$. Each factor's top-two singular sum is at most $1/(2p)$ and one factor has rank two with top-two sum at most one. Write the two largest singular values of $M_A,M_B$ as $a_1,a_2$ and $b_1,b_2$. The operator and exterior-power norm bounds give
\[
 \sigma_1(M_BM_A)\le a_1b_1,\qquad
 \sigma_1(M_BM_A)\sigma_2(M_BM_A)\le a_1a_2b_1b_2.
\]
Together with decreasing order these imply
\[
 \sqrt{\sigma_1(M_BM_A)}+\sqrt{\sigma_2(M_BM_A)}
 \le\sqrt{a_1b_1}+\sqrt{a_2b_2}.
\]
For a direct proof, write $A=\sqrt{a_1b_1}$, $B=\sqrt{a_2b_2}$, $t=\sqrt{\sigma_1}$ and $s=\sqrt{\sigma_2}$. The constraints are $t\le A$, $s\le t$, and $ts\le AB$. If $t\le\sqrt{AB}$, then $t+s\le2\sqrt{AB}\le A+B$. Otherwise $t+s\le t+AB/t$ and the latter is increasing for $t\ge\sqrt{AB}$, so its value is at most $A+B$. A zero $B$ is immediate. Cauchy–Schwarz and the two sum bounds now give $\sqrt{x}+\sqrt y\le \sqrt{\kappa/(2p)}\le1$. Conversely, when that condition holds, take two equally likely opposite branches with Bloch diagonals $(\sqrt x,\sqrt y,0)$ and its negative at both stages. Both branches are CPTP Pauli channels, each average is reset, and their matched composition gives $(x,y,0)$.

For the full feasible region let $t=x+y$ and $h=x/t$. In the plane take
\[
 a_0=(1,0),\quad a_\pm=(-h,\pm\sqrt{1-h^2}),\qquad
 p_0=\frac{h}{1+h},\quad p_\pm=\frac1{2(1+h)} .
\]
Their first moment is zero and their second moment is $\operatorname{diag}(h,1-h)$. With any fixed unit $b$, use the measure-and-prepare Bloch maps $A_j=b a_j^T$ and $B_j=t a_j b^T$. Both standalone averages are reset and their retained-label endpoint has the desired $(x,y,0)$ linear part. Thus three labels suffice in the full physical simplex and are necessary where $\sqrt{x}+\sqrt{y}>1$. A nonzero rank-one boundary has two labels by the same binary construction. The zero channel has one.

For a rational witness take $h=3/5$, so $\sqrt{1-h^2}=4/5$ and the weights are $(3/8,5/16,5/16)$. Then the boundary target $(3/5,2/5,0)$ and every entry in the three branch pairs can be rational. This is an anisotropic target in the simulator class. Native Hopf phase histories are a separate realization constraint.
