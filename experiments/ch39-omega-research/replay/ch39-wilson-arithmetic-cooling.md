# Sharp arithmetic-clock errors for the critical Wilson cooling family

Use the fixed 105-winding Wilson action, moving three-window phase regions and normalized phase Haar measure of Chapter 13. Count the positive zero heights with multiplicity, including one neutral-shell weight per counted height, and use a common inverse temperature for all heights and readings at a given cutoff. Take the candidate heights to be the positive zeta ordinates with common lowest height $\gamma_1$ and set the clock scale to $A=1$. For each **fixed** positive integer $j$, the cooling calculation gives the limiting readings
$$
 F_p(j)=1-pb_j,\qquad b_j=\frac{j^2}{\gamma_1^2+j^2},\qquad 0\le p\le1 .
$$
Finite critical offsets range over all interior $p$ by the chapter's logistic law. Subcritical escape and supercritical concentration at $\gamma_1$ give the endpoints. The same $p$ must serve every reading. [Cooling regimes and phase integrals](https://github.com/the-omega-institute/trureturing-books/blob/703162a79ca784f80de2730582df5ec8b2731700/books/omega-unification/en/ch13-winding-ladder-and-joint-vacuum.md) · [Proof of the critical-window law and monotonicity](https://github.com/the-omega-institute/trureturing-books/blob/703162a79ca784f80de2730582df5ec8b2731700/books/omega-unification/en/appendix-a-core-replay-certificates.md#sec-ou-appa-wilson-critical-window) · [Reference clock](https://github.com/the-omega-institute/trureturing-books/blob/703162a79ca784f80de2730582df5ec8b2731700/books/omega-unification/en/ch12-shared-arithmetic-clock.md#def-ou-ch12-shared-clock)

Under RH write $Z=\sum_n\gamma_n^{-2}=\xi''(1/2)/(2\xi(1/2))$ and $\mu_n=1/(Z\gamma_n^2)$, counting multiplicities. The centered $\xi$ product yields the reference and its required mixture weight
$$
 T_j=\frac{\xi'(1/2+j)}{2jZ\,\xi(1/2+j)}
 =\sum_n \mu_n\frac{\gamma_n^2}{\gamma_n^2+j^2},
 \qquad
 q_j=\frac{1-T_j}{b_j}=\sum_n\mu_n\,\frac{\gamma_1^2+j^2}{\gamma_n^2+j^2}.
$$
Each ratio in the last sum lies in $(0,1]$ and increases strictly with $j$ when $\gamma_n>\gamma_1$. Dominated convergence gives $q_j\uparrow1$. The signed error $F_p(j)-T_j=b_j(q_j-p)$ has magnitude $b_j|q_j-p|$.

**First seven readings.** Error at most $e$ on $1\le j\le J$ requires $p$ to lie in every interval $[q_j-e/b_j,q_j+e/b_j]$. For $i<j$, the two intervals meet exactly when $e\ge(q_j-q_i)/(1/b_i+1/b_j)$. On the real line pairwise intersection implies a common intersection, and one can choose its point in $[q_1,q_J]$. Thus the sharp error equals the largest pair requirement. For $J=7$ only $(4,7)$ attains this maximum. At the minimizing weight $p=0.3350641642487466\ldots$, readings 4 and 7 have opposite errors of equal magnitude $0.0005903118464091793\ldots$. The other five errors are strictly smaller.

**All fixed integer readings.** Since $b_j,q_j\to1$, the signed error tends to $1-p$. Any common bound $e$ must satisfy $p\ge1-e$. To meet all the upper bounds $p\le q_j+e/b_j$, it is therefore necessary that
$$
 e\ \ge\ e_*=\sup_{j\ge1}\frac{b_j(1-q_j)}{1+b_j}.
$$
At $p=1-e_*$ the negative errors have magnitude at most $e_*$ by these inequalities. Each positive error is at most $b_j(1-p)\le e_*$. For $j\ge65$ the terms in the supremum are less than $(1-q_{64})/2<0.186232$, since $b_j<1$ and $q_j$ increases. The certificate checks all first 64 terms and encloses their unique maximum at $j=25$. Consequently
$$
 e_*=0.2367359630710829702086\ldots,\qquad
 p_*=1-e_*=0.7632640369289170297914\ldots .
$$
The inequality at 25 and the limiting inequality at infinity force $p=p_*$, so the minimizer is unique. The signed error at 25 is $-e_*$ and the sequence tends to $+e_*$ as $j\to\infty$.

These values optimize the coordinatewise limiting family in the supremum norm. At each fixed finite height cutoff, the reading instead tends to zero as $j\to\infty$. Exchanging those two limits requires additional control. The calculation presupposes the chapter's neutral weights, common lowest height, specified action and phase integrals, and the choice $A=1$.

From the replay directory run `python3 ch39-wilson-arithmetic-cooling.py` with python-flint 0.9.0. The 256-bit Arb computation reuses the completed $\xi$ function from the arrival-time replay. [Minimax interval certificate](ch39-wilson-arithmetic-cooling.py) · [Completed xi evaluation](ch39-six-of-seven-arrival-times.py)
