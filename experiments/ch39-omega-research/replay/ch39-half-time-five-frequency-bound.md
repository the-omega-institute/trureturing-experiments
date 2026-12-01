# First-five frequency disagreement from a single half-time comparison

Let $a_1,a_2,\ldots$ be the positive ordinates of the nontrivial Riemann zeta zeros in increasing order with multiplicity. Draw three frequencies $(G,H,K)$ with a common marginal law on these ordinates. Their dependence is arbitrary. Independently draw $U$ uniformly on $[0,1/100]$. At a half-time split the direct phase is $GU$ and the two-leg phase is $(H+K)U/2$ in the same calibrated frame. Given these values, the rejection probability is $1-\kappa=(1-\cos(U(G-(H+K)/2)))/2$. Write $W$ for the population mean of $1-\kappa$. If $E$ is the event that at least one frequency is among $a_1,\ldots,a_5$ and the three frequencies are not all equal, then
$$
 \Pr(E)\le 123440\, W .
$$
This applies in particular to a common inverse-square ordinate law. At any repeated ordinate, equality of the numerical frequencies can hold for different original ordinal labels. The event uses frequency values. [Half-time phase comparison and common marginal](https://github.com/the-omega-institute/trureturing-books/blob/9aed1e8fe5b5948482ba1a05e24e3c43bfc78173/books/omega-unification/en/ch03-s04-s02-four-leg-orthogonal-routes.md#ou-shared-frequency-right-corner)

For a fixed triple $(g,h,k)$ write $d=g-(h+k)/2$. Its conditional mean rejection is $w(d)=(1-\operatorname{sinc}(d/100))/2$ with $\operatorname{sinc}(x)=\sin(x)/x$ and $\operatorname{sinc}(0)=1$. Use the following bounded potential on the ordinate values. The first sixteen values, multiplied by $10^9$, are given in increasing order of ordinate. The potential vanishes on subsequent ordinates.

| Ordinal indices | Numerators of the potential values |
|---|---|
| 1–4 | 16972051152, 10733718949, 6509611054, 3240796333 |
| 5–8 | 2000000000, 401732244, 188336891, 192635827 |
| 9–12 | 165471660, 57253927, 96913285, 96410950 |
| 13–16 | 0, 0, 1265982, 2238195 |

Set $N(g,h,k)=\mathbf 1_E+v(g)-(v(h)+v(k))/2$. Equality of the three marginal laws gives $\mathbb E N=\Pr(E)$. It suffices to show $N\le123440\,w(d)$ at every triple. For $g\ge a_{17}$ we have $v(g)=0$. If $E$ occurs, one leg has a first-five ordinate and hence potential at least $2$. The other leg has nonnegative potential. This gives $N\le0$ both on $E$ and on its complement.

For $g\le a_{16}$, interchange the legs if necessary so that $h\le k$. When $k\ge a_{65}$ we have
$$
 |d|\ \ge B=(a_1+a_{65})/2-a_{16}>26.6933,\qquad B<100.
$$
For every real $x$, $1-\operatorname{sinc}(x)\ge(19/120)\min(x^2,1)$. On $[0,1]$ this follows by bounding $\sin x$ above by $x-x^3/6+x^5/120$, on $[1,\pi]$ by monotonicity of sinc, and beyond $\pi$ by $|\operatorname{sinc}(x)|\le1/\pi$. Evenness covers negative arguments. Therefore $w(d)\ge (19/240)(B/100)^2$. With $N\le1+\max v$ the tail ratio is below $3187$.

It remains to check $g\le a_{16}$ and $h\le k\le a_{64}$. The exact integer test $2\cdot10^9N>0$ leaves 25,076 triples. At 192-bit precision Arb certifies a positive $w(d)$ for each of them. Their largest ratio $N/w(d)$ is $123439.802066141159438413\pm1.89\times10^{-19}$ at $(a_{12},a_8,a_{17})$, with the same value upon exchanging the legs. This is the maximum for the displayed potential. In particular, this triple is outside $E$ and does not by itself exhibit a coupling that attains the population bound.

A concrete coupling gives a lower bound on the best population multiplier. The certificate lists 97 triples with indices at most 115. Its integer matrix has one column per triple $(i,j,k)$ with entries $2e_i-e_j-e_k$. The one-dimensional nullspace has a strictly positive integer vector of counts. Normalize these counts and exchange the two legs with probability one half independently on each triple. The matrix identity makes the direct and the two leg marginals equal to the same finite law $\nu$. For this joint law the interval calculation gives
$$
 104977.4095665760543314 < \Pr(E)/W < 104977.4095665760543316.
$$
This ratio also occurs with the fixed inverse-square marginal $w_i=(S_2a_i^2)^{-1}$ under RH. Choose $0<\lambda<\min(1,\min_{i:\nu_i>0} w_i/\nu_i)$. Take the finite coupling with mass $\lambda$ and put mass $w_i-\lambda\nu_i$ on each diagonal triple $(a_i,a_i,a_i)$. This gives precisely the specified marginal on all three coordinates. Both $\Pr(E)$ and $W$ scale by $\lambda$ since the diagonal contributes zero to each. Consequently the best constant for that fixed marginal lies above $104977.4095665760543314$ and at most $123440$.

From the replay directory run `python3 ch39-half-time-five-frequency-bound.py` with python-flint 0.9.0. The certificate checks the zero counts between consecutive enclosed heights and verifies the finite maximum and infinite tail bound. [Interval certificate](ch39-half-time-five-frequency-bound.py)
