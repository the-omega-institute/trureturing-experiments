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
