# Three-point parity recovery on a cyclic clock

Let $p=4\cdot3^m$ with $m\ge1$, let $S\subseteq\mathbb Z/p$, and write $h=p/2$. Suppose exactly two or four sites of $S$ have no antipodal partner in $S$. The parity of the counts
$$
G_a(b)=\#\{i:i,i+a,i+b\in S,\ \ell_i\ne\ell_{i+a}\}
$$
over all shifts $a,b$ determines the binary labels $\ell$ on $S$ up to exchanging the two labels simultaneously.

If every antipodal crossing pair is known to have different labels, let $N$ be the number of components (pairs and singletons). The support alone selects $N-1$ of these reads whose parities suffice. Fewer binary reads cannot recover every one of the $2^{N-1}$ choices modulo exchange. On the calibrated native clock at $p=2916$, $S$ consists of three pairs and four singletons, so the exact number is six after the endpoint word has supplied $S$. A count in this clock is a count over the odd starting phase at microscopic offsets $(0,2a,2b)$, with first-to-second signed Gram deficit $4/7$ and first-to-third deficit in $\{0,4/7\}$. The first comparison tests different midpoints, so the second tests another midpoint. The prior decoder and the calibration constraints give the following fixed implementation and model. [Count decoder](https://github.com/the-omega-institute/trureturing-experiments/blob/3c899c4c84c5f3601cd9425d8778b0b67a1332d8/experiments/omega-waist-triple-period/midpoint-budget.md) · [Native clock](https://github.com/the-omega-institute/trureturing-experiments/blob/61c7a4fde7f579d42394f75d6441b0f7eebce221/experiments/omega-waist-triple-period/calibrated-clock.md#recovering-ten-crossing-midpoints-with-six-pair-readings)

## The transform identity

Put $q=3^m$, let $c=1_S$, and let $e$ be the difference in $\mathbb F_2$ of two rival labels, extended by zero outside $S$. Equality of their parity counts is equivalent to
$$
\sum_i c(i)\bigl(e(i+a)c(i+b)+c(i+a)e(i+b)\bigr)=0
$$
for every $a,b$. This expression rewrites the count with the unequal pair in positions two and three. Translating the start leaves the phase unchanged and changes the two relative offsets bijectively.

Use $\mathbb Z/p\simeq\mathbb Z/4\times\mathbb Z/q$. In a splitting field of the $q$-th roots over $\mathbb F_2$, fix a primitive root $\zeta$. Define $C_k(U)=\sum_{j,r}c(j,r)U^j\zeta^{kr}$, with $E_k$ defined using $e$. Transform in both shifts, using $(U,\zeta^k)$ and $(V,\zeta^l)$, respectively. Substituting the two shifted sites as independent summation variables gives the necessary identity
$$
C_{-k-l}((UV)^{-1})[E_k(U)C_l(V)+C_k(U)E_l(V)]=0
$$
in the ring with $U^4=V^4=1$. The prefactor comes from both negative translates of $i$. Put $t=U+1$ and $s=V+1$. Then $t^4=s^4=0$. A polynomial with nonzero constant term is a unit, by a finite geometric series in its nilpotent part.

## The two folded supports

A true antipodal pair has the same $r$ coordinate and two $j$ coordinates differing by two. Its constant and linear terms in $C_k(1+t)$ cancel. Fold the unpaired sites modulo $q$, adding their indicators in $\mathbb F_2$. If the fold is nonzero, its polynomial $P(X)$ of degree less than $q$ has weight two or four. The polynomial $\Phi_q(X)=1+X^{q/3}+X^{2q/3}$ is irreducible over $\mathbb F_2$. Indeed the degree of a primitive root is the length of its Frobenius orbit, which is the order of $2$ modulo $q$. This order is $2\cdot3^{m-1}$. For the lifting step, $2^{2\cdot3^{j-1}}=1+3^j u$ with $3\nmid u$ implies that cubing lifts the exact divisibility of the difference from 1 to $3^{j+1}$, by expansion. The induction starts with $2^2-1=3$. Any multiple of $\Phi_q$ of degree less than $q$ has three identical coefficient blocks and weight divisible by three. Thus $C_k(1)=P(\zeta^k)$ is nonzero for every primitive mode $k$ (that is, $3\nmid k$). When $l$ and $k+l$ are primitive, cancel the unit prefactor and set $V=1$. This gives $E_k(U)=\lambda_l C_k(U)$ for $\lambda_l=E_l(1)/C_l(1)$.

If the fold is zero, each $r$ can contain at most two unpaired sites, one in each parity class of $j$. Otherwise there would be a true antipodal pair among those sites. Consequently the unpaired sites occupy either one residue twice or two distinct residues twice. The coefficient of $t$ is respectively a single $\zeta^{kr_1}$ or $\zeta^{kr_1}+\zeta^{kr_2}$, nonzero at every primitive mode. In this case $C_k(1)=0$ at all modes. When $k+l$ is primitive, the prefactor is $(t+s+ts)$ times a unit, since $(UV)^{-1}+1=(UV)^{-1}(t+s+ts)$. Set $V=1$ after cancelling that unit. This gives $t C_k(U)E_l(1)=0$. For any $l$, one can choose $k$ with $k$ and $k+l$ primitive, because there are two nonzero classes modulo three and at most one is excluded. The $t^2$ coefficient then forces $E_l(1)=0$.

Write $c_{k,i},e_{k,i}$ for the coefficients of degree $i$ at $U=1+t$, and let $D_{ij}=e_{k,i}c_{l,j}+c_{k,i}e_{l,j}$. For primitive $l$ and $k+l$, the coefficients of $t^2s$ and $t^3s$ in the identity after unit cancellation give $D_{11}=D_{21}=0$. Use $k=l$ in the second equality to obtain $e_{l,2}=\lambda_l c_{l,2}$ for $\lambda_l=e_{l,1}/c_{l,1}$, since $2l$ is primitive. Therefore $D_{22}=0$ for the original $k,l$. The coefficient of $t^3s^2$ is $D_{31}+D_{22}+D_{21}$, so $D_{31}=0$. Together these equalities give $E_k=\lambda_l C_k$ in this case too.

## Excluding a translated difference

For $k,l$ in the same nonzero residue class modulo three, their sum is primitive and $C_k$ is nonzero. Thus the ratios are constant on each of those two classes, say $\lambda_1,\lambda_2$. If some $C_k$ with $3\mid k$ is nonzero, comparing it to both classes makes them equal. Otherwise $E_k$ and $C_k$ both vanish at every multiple of three. Frobenius squares the coefficients in the $U$ basis and doubles the odd frequency. In particular $\lambda_2=\lambda_1^2$ and $\lambda_1=\lambda_2^2$. If the two differ, they are the primitive cube roots $\zeta^{q/3}$ and $\zeta^{-q/3}$. Their multiplier on the two nonzero classes is exactly translation by $q/3$ or $-q/3$ in the odd coordinate. Vanishing at every $3k$ means the coefficient sum on each triple of residues $r,r+q/3,r+2q/3$, separately for each fixed $j$, is zero. This follows by Fourier inversion on the cyclic group of order $q/3$, which is odd. Every occupied triple has exactly two sites. Either translation introduces a site outside $S$, contrary to the support of $e$.

The equal ratio belongs to $\mathbb F_2$, and $E_k=\lambda_1 C_k$ now holds at all frequencies. Inverting in the odd coordinate gives $e=0$ or $e=c$, as required. The component-label form makes the parity equations affine over $\mathbb F_2$. Fixing one component label to zero gives a matrix of rank $N-1$. Its rows depend on $S$ alone, so a basis can be chosen before measurement. At most $2^d$ bit transcripts are possible with $d$ adaptive reads, proving necessity of at least $N-1$.

The support hypothesis matters. If there are only antipodal pairs and each pair has different labels, starts $i$ and $i+h$ make equal contributions and every parity count is zero. Six singletons also admit failure. At $p=12$ let $S=\{0,1,4,5,8,9\}$ and compare the zero labeling with the labeling that marks just $0,4$. These agree on every parity count. Indeed $c$ repeats at shift 4. For each of the two terms in the transform's time-domain expression, changing variables to the site bearing $e$ makes the other two factors constant on its residue class modulo 4. The two marked sites cancel within that residue class.

## Finite controls

Direct binary elimination exhausts all 960 supports with two and all 960 with four unpaired sites at $p=12$, finding rank $|S|-1$ for the unreduced site labels each time. The same check covers 1,000 seeded supports at each of $p=36,108,324,972,2916$, as well as period-2916 supports with zero or nonzero fold and no nonzero mode at a multiple of three. These finite controls cover the branch structure of the proof. The earlier Rust replay checks the six-query decoder and native cases separately.
