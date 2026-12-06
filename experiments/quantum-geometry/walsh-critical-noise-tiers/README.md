# Exact capacity boundaries for depolarized failure clocks

With independent flagged clock attempts and pure failure rays of overlap $0<c<1$, adjacent zero-noise capacities are strictly ordered under both joint and fixed side-first access. The optimal small-noise error has order $\delta^\ell$ throughout $C_{\ell+1}<k\le C_\ell$, including the upper endpoint. At equality, flag sectors with one fewer failure can restore the lost correct-spin probability while contributing wrong-spin leakage of the same order. [Research issue #1237](https://github.com/the-omega-institute/trureturing-experiments/issues/1237) · [Strict-threshold noise powers](../walsh-depolarizing-failures/README.md)

## Independent flags and strictly ordered capacities

Use the square-root failure instrument with $N$ independent attempts conditional on the original classical Walsh spin, and independent depolarization of each retained failed clock. Write $p\in(0,1)$ for the success probability and $q=1-p$ for the failure probability. The successful states have full rank. The two spin hypotheses are exchanged by a unitary involution preserving the flag sectors, as in the shear family. Once the specimen is pinched, the deterministic error is the worst-label trace distance to its eight whitening targets. Its required correct-spin flip probability $k=(1-\eta)/(2-\eta)$ can be selected via the specimen pinching strength $0<\eta<1$ independently of the supplied side-clock states.

For each access model, let $C_\ell$ be the maximum common correct-spin flip probability at zero depolarization using effects supported only on the wrong-spin subspaces with at least $\ell$ orthogonal failed factors. There are no supported effects in a sector with fewer than $\ell$ failures. The probability of exactly $m$ failures is $w_m=\binom Nm p^{N-m}q^m$. Processing the flags first preserves all outcome probabilities. In the fixed side-first model, two binary effects are compatible if they are the marginals of one four-outcome POVM. Such parent POVMs can be specified separately on each orthogonal flag sector and combined by direct sum. The joint model allows independent effects for the two measured spins. In both modes $C_0=1$, attained by flipping after either measured spin with probability one, and $C_{N+1}=0$. These capacities specify a constraint on flip probabilities. The calibrated channel uses the particular flip probability $k$.

For joint access the projection onto the allowed subspace attains the capacity. At zero noise, a failed factor projects onto the wrong-spin orthogonal ray with probability $1-c^2$ on the correct side state. Thus the count of orthogonal failed factors has distribution $\operatorname{Binomial}(N,q(1-c^2))$, and
$$
C_m^{\rm joint}-C_{m+1}^{\rm joint}
=\binom Nm [q(1-c^2)]^m[1-q(1-c^2)]^{N-m}>0 .
$$

For fixed side-first access, take a maximizing parent POVM for $C_{m+1}$. It has zero flip effects on sectors with exactly $m$ failures. In each such sector with $m\ge1$, add the two complement projectors on the failed factors, each with weight $1/(1+c^m)$ and tensored with the identity on the successes. The rays are $(f_{1-s}^{\perp})^{\otimes m}$ for measured spin $s$. Their overlap has modulus $c^m$, so the sum of their projectors has largest eigenvalue $1+c^m$. The two weighted effects and their positive inconclusive remainder form one POVM in that sector. Their conditional correct-spin probabilities at zero noise are $(1-c^2)^m/(1+c^m)$ for either spin. This gives
$$
C_m^{\rm first}-C_{m+1}^{\rm first}
\ge w_m\frac{(1-c^2)^m}{1+c^m}>0
\qquad(1\le m\le N).
$$
For $m=0$ extend the parent POVM with the outcome prescribing a flip for both measured spins on the all-success sector. This gives $C_0^{\rm first}-C_1^{\rm first}\ge p^N>0$.

## Endpoint calibration

Fix $1\le\ell\le N$ and take $k=C_\ell$ in one access model. Choose a maximizing symmetric pair and use the same effects at positive noise $\delta$. Their correct-spin probability $A(\delta)$ is common and satisfies $A(\delta)=k+O(\delta)$, since it is a polynomial in $\delta$ with fixed effects and finitely many attempts. Their wrong-spin flip probability is $O(\delta^\ell)$ because each contributing wrong-spin eigenvalue contains at least $\ell$ factors of $\delta/2$.

If $A(\delta)\ge k$, scale the main effects by $k/A(\delta)$. Otherwise add effects only on sectors with exactly $\ell-1$ failures. For $\ell\ge2$, use the compatible projectors from the strict-gap construction with a common scalar. Their unscaled correct-spin probability has a strictly positive limit and their wrong-spin probability is $O(\delta^{\ell-1})$. For $\ell=1$, the all-success sector gives positive correct-spin probability $p^N$ and wrong-spin probability of order one, using the shared both-flip outcome. In either case, scale this added procedure to give the missing correct-spin probability $k-A(\delta)=O(\delta)$. The factor is $O(\delta)$ and is at most one for sufficiently small positive $\delta$. Direct sum over the flags preserves compatibility. The total wrong-spin probability remains $O(\delta^\ell)$.

With the correct-spin flip calibrated to $k$, keep the measured spectator when retaining spin and replace it by a uniform spectator on a flip. As in the strict-threshold construction, wrong-spin flip probability $g$ then transfers mass $Qg$, where $Q=\eta/2$. The error is exactly $Qg$. The compactness lower bound from the strict-threshold result requires only $k>C_{\ell+1}$. An error $o(\delta^\ell)$ would force the limiting pair of effects onto the subspaces with at least $\ell+1$ orthogonal factors, while retaining correct-spin probability $k$. For fixed side-first access take the subsequence of parent POVMs before taking the marginals. Strictness of the capacity gap excludes this limit. Hence the endpoint also has optimal error $\Theta(\delta^\ell)$ as $\delta\downarrow0$.

## Two rational endpoint fixtures

Take the same-line shear family at $x^2=1/60$. The top Gram eigenvalue is $5/3$, the gap is $16/15$, and the retained instrument has $p=121/175$ and $c^2=31/256$. Set $N=2$ and $B=1-c^2=225/256$. For tier two, only the both-fail sector contributes. Its two supporting rays have overlap $c^2$. In joint access their weights can both be one. In fixed side-first access a shared both-flip effect has support in the intersection of the two distinct rays and hence vanishes. Symmetry and the largest eigenvalue $1+c^2$ of the sum of their projectors give the optimal common weight $1/(1+c^2)$. In each mode choose $k=q^2 t B^2$, where $t$ is this mode's optimal weight, and choose $\eta=(1-2k)/(1-k)$. These are distinct rational pinching strengths and their critical capacities are below $1/2$.

Under depolarization put $B_\delta=(1-\delta)B+\delta/2$. The both-fail effect gives correct-spin probability $q^2t B_\delta^2<k$ because $B>1/2$, and wrong-spin probability $q^2t(\delta/2)^2$. On each exactly-one-failure sector, apply the appropriate wrong-spin complement projector with common weight
$$
r(\delta)=\frac{k-q^2t B_\delta^2}{2pq B_\delta}.
$$
Its contribution to the correct flip probability, summed over the two patterns, is $2pq\,r(\delta)B_\delta$. Its contribution to the wrong flip probability is $2pq\,r(\delta)\delta/2$. When $r(\delta)\le1/2$ the pair is compatible in either access model. The repair thus gives exact correct-spin calibration and total wrong-spin probability of order $\delta^2$ in both fixtures. The capacity proof makes that power sharp.

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-critical-noise-tiers/walsh_critical_noise_tiers.py
~~~

The replay verifies the shear parameters and the two rational critical targets. It certifies that the repair weights are valid throughout $0<\delta\le1/100$. At three positive rational noise values it replays all eight output rows for both access modes.
