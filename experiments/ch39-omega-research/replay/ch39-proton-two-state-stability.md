# Sharp quadratic amplification for a two-state hidden variable

Let $\mu$ be a mixture of two product laws on $N\ge2$ phases with weights $w,1-w$. Let $R$ rotate each measured phase by a third-turn and suppose that each one- and two-site marginal is within total variation $\epsilon$ of its simultaneous rotation. The optimal uniform coefficient $C_N$ in $\operatorname{TV}(\mu,R_*\mu)\le C_N\epsilon$ satisfies
$$
 \binom{N}{2}\le C_N\le 4N/3+12\sqrt3\,N(N-1).
$$
Thus the quadratic growth rate is sharp even with arbitrary site-dependent emissions and hidden weights. The numerical leading constant remains open. [General finite-mixture estimate](ch39-proton-hidden-stability.md)

Write $\|\cdot\|$ for the full variation norm, so the distance between probability laws is half the norm of their difference. At site $i$ let $U_i$ denote the marginal and $D_i=P_{1i}-P_{2i}$ the real signed contrast between the components. Put $\kappa=w(1-w)$. The two-site law is $U_i\otimes U_j+\kappa D_i\otimes D_j$. Its rotation changes by at most $2\epsilon$ in norm. The product of the two marginals changes by at most $4\epsilon$, hence
$$
 \kappa\|(I-R\otimes R)(D_i\otimes D_j)\|\le6\epsilon .
$$
Here $R$ also denotes pushforward of a measure on one site. On complex measures define $\Pi_b=(I+\omega^{-b}R+\omega^{-2b}R^2)/3$ for $\omega=e^{2\pi i/3}$ and $b=0,+1,-1$. Each projection contracts variation norm. For $b=0,+1$, projection onto charges $(+1,b)$ in the last inequality yields
$$
 \kappa\|\Pi_+D_i\|\|\Pi_b D_j\|\le 6\epsilon/\sqrt3 .
$$
Indeed the charged factor $1-\omega^{1+b}$ has modulus $\sqrt3$, and the variation norm of a product of complex measures is the product of the norms. This last identity follows by taking their polar decompositions with respect to the variation measures. The plus and minus parts of a real measure are conjugate. With $A=\Pi_0$ and $Q=I-A$ we obtain
$$
 \kappa\|QD_i\|\|D_j\|
 \le 2\kappa\|\Pi_+D_i\|\big(\|\Pi_0D_j\|+2\|\Pi_+D_j\|\big)
 \le12\sqrt3\,\epsilon .
$$
The estimate includes contrasts which are nearly or completely neutral. Also $\|QU_i\|\le4\epsilon/3$, by averaging the one-site shifts by one and two third-turns.

Independently symmetrize the site laws, one site at a time. In a telescoping difference, the other sites form products $L_1,L_2$ given each hidden value. These are probabilities, with $\|L_1-L_2\|\le\sum_{j\ne i}\|D_j\|$ by a second telescoping expansion and contraction of $A$. The term at $i$, up to tensor ordering, is exactly
$$
 QU_i\otimes(wL_1+(1-w)L_2)+\kappa QD_i\otimes(L_1-L_2).
$$
Sum its norm over the $N$ choices. This bounds $\|\mu-A^{\otimes N}\mu\|$ by the asserted upper coefficient times $\epsilon$. Since the independently symmetrized law is invariant under simultaneous rotation, the triangle inequality gives $\operatorname{TV}(\mu,R_*\mu)\le\|\mu-A^{\otimes N}\mu\|$. In particular exact pair and singleton symmetry here forces invariance under a separate third-turn at each site.

For the lower bound let a mark occur independently with probability $p$ at each site. Unmarked angles are uniform on an orbit of three points disjoint from the marked orbit of three points. Use two equally weighted hidden states. At a marked site the conditional probabilities on the marked orbit are $(1/3,1/3,1/3)\pm(1/3,-1/3,0)$. One mark has invariant law and two certain marks have discrepancy $1/3$, by direct summation of the nine probabilities. The mark pattern is observable and invariant. The largest discrepancy on one or two selected sites is therefore $p^2/3$. The contribution to global discrepancy from exactly two marks is $\binom N2 p^2(1-p)^{N-2}/3$. Letting $p$ decrease to zero gives the lower bound for each $N$. [Exact finite sums and mark-pattern comparison](ch39-proton-two-state-stability.py)
