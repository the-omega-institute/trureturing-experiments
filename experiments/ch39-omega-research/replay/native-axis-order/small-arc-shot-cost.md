# Binary shots needed to measure the squared split of a small orthogonal arc

At one known length $0<L\le 1/4$, draw a hidden split $t$ from an unknown law on $[0,1]$. The target is $\theta=\mathbb E[m^2]$, with $m=t(1-t)$. Each shot consumes one freshly prepared endpoint copy and returns a single projective Bernoulli hit. A block retains its split and prepares new copies, conditionally independently given that split. Blocks draw independent splits and are completed sequentially. The split label is hidden, including during allocation. The experimenter can select a reference and a direct, reverse, or independently fair route using the preceding outcomes. A recorded or prescribed $t$ gives $m^2$ directly. A fully specified clock law also gives a theoretical mean accessible by quadrature. The cost below concerns an unknown hidden split law. [Clock, measurement and quartic identity](../ch39-native-axis-order-frame.md#两个原生参考给出四阶读数)

For a fixed sufficiently small absolute error (for example $1/512$) and success probability $3/4$, the worst-case numbers of copies as $L\downarrow0$ have the following orders. Each result uses a single length. The upper bounds are uniform over split laws, and a least-favourable law may depend on $L$. Constants may depend on the error and the fixed block size.

| Allowed reference and split preparation | Copies |
| --- | --- |
| Two Hurwitz references, fresh split for each shot | $\Theta(L^{-10})$ |
| Two Hurwitz references, at most a fixed $K\ge2$ shots on each split | $\Theta(L^{-8})$ |
| One Hurwitz reference, block size selectable up to order $L^{-4}$ | $\Theta(L^{-4})$ |
| Pure $k$ reference, fresh split for each shot | $\Theta(L^{-4})$ |

## Per-shot laws and confidence bounds

Set $c=\cos L$, $s=\sin L$, $z=\sin(Lt)\sin(L(1-t))$, and $Z=\sin^2(L/2)$. Then $0\le z\le Z\le L^2/4$. The direct hit against $U_\pm=(1\pm i\pm j+k)/2$ has probability $(c\pm s+2z)^2/4$, and the reverse hit has probability $b_\pm=(c\pm s)^2/4$. The fair-order probability is their average. Either ordered route against $k$ has probability $z^2$. Thus this last experiment uses its absolute hit probability. Its direct-minus-fair contrast is zero. Put $\theta_L=\mathbb E[z^2]/L^4$. The uniform geometric bound is $\theta_L\le\theta\le\theta_L+L^2/48$.

With fresh splits write $d_\pm=p_\pm-b_\pm$ for the direct hit mean minus its known reverse baseline. Set $a_+=(1-c/s)/2$, $a_-=(1+c/s)/2$. Then $a_+d_++a_-d_-=\mathbb E[z^2]$. With $n_+,n_-$ independent direct shots, substitute the sample means to get $\widehat\theta_L$. Hoeffding gives probability at least $1-\delta$ for the interval $[\widehat\theta_L-R,\widehat\theta_L+R+L^2/48]$, where
$$R=L^{-4}\sqrt{\tfrac12\log(2/\delta)(a_+^2/n_+ +a_-^2/n_-)}.$$
Allocation in proportion to $|a_\pm|$ minimizes this bound at fixed total, up to integer rounding. If baseline probabilities are measured in additional independent runs, their sample variances also enter. [Hoeffding’s inequality](https://doi.org/10.1080/01621459.1963.10500830)

For $N$ fresh $k$ shots the count is exactly binomial with success probability $L^4\theta_L$. An exact binomial confidence interval $[p_-,p_+]$ gives $[p_-/L^4,p_+/L^4+L^2/48]$ for $\theta$. Since $p\le L^4/16$, the sample proportion divided by $L^4$ has variance at most $1/(16NL^4)$. [Clopper–Pearson confidence limits](https://doi.org/10.1093/biomet/26.4.404)

## Several independent shots with a common split

Use the single direct $U_+$ arm and write $d=c+s$, $b=d^2/4$. For each split make two independent half-blocks of $r$ binary shots. Set $W_i=(\bar X_i-b)/(dL^2)$ and average $W_1W_2$ over independently drawn splits. Given $t$, each $W_i$ has mean $T=(z+z^2/d)/L^2$ and variance at most $v=1/(4rd^2L^4)$. Write $M=(1+L^2/(4d))/4$. Since $0\le T\le M$, the single-block second moment is at most $(M^2+v)^2$. The shared split is essential for obtaining the mean $\mathbb E[T^2]$. Independent splits in the two halves produce $(\mathbb E[T])^2$.

For $B$ blocks Chebyshev gives error at most $(M^2+v)/\sqrt{B\delta}$ with probability $1-\delta$ for $\mathbb E[T^2]$. To cover $\theta$, extend the resulting interval down by $L^2/(32d)+L^4/(256d^2)$ and up by $L^2/48$. This uses $0\le T^2-(z/L^2)^2\le ((1+L^2/(4d))^2-1)/16$. To obtain logarithmic confidence dependence, take the median of $j$ independent batches with at least $16(M^2+v)^2/e^2$ blocks each. The probability of error greater than $e$ for this statistical mean is at most $2^{-j}$ by Chebyshev and a binomial tail bound. For $r=1$ the fixed-accuracy cost is $O(L^{-8})$. Taking $r=\lceil L^{-4}\rceil$ bounds $v$ uniformly and costs $O(L^{-4})$ copies. This counts every copy in both half-blocks. The three error intervals above display the geometric error separately from counting noise.

## Lower bounds for the three split protocols

Every $z\in[0,Z]$ is attained by a physical split from $0\le t\le1/2$. Compare one law $P$ with $z=Z/2$ surely to a law $Q$ on $\{0,Z\}$ with
$$Q(Z)=\frac{2c+Z}{4(c+Z)}.$$
The laws match $\mathbb E[cz+z^2]$ exactly. Their first moments differ by $Z^2/(4(c+Z))$ and their second moments by $cZ^2/(4(c+Z))$ in absolute value. The gap in $\theta$ tends to $1/64$, since $Z/L^2\to1/4$, $z/L^2\to m$ uniformly and $Q(Z)\to1/2$.

For a fresh split, each direct hit probability therefore differs by $sZ^2/(4(c+Z))=O(L^5)$. A reverse hit has zero gap and a fair hit has half the direct gap. Each probability stays in a fixed compact subinterval of $(0,1)$. Hence the KL divergence per fresh shot is at most its chi-square divergence $O(L^{10})$. The adaptive chain rule and Pinsker’s inequality imply $\Omega(L^{-10})$ shots to distinguish the laws with both error probabilities at most $1/4$. An estimator accurate to $1/512$ for all split laws would distinguish them for all sufficiently small $L$.

For a sequential block of at most a fixed $K$ shots on one hidden split, each leaf probability conditional on $z$ is a product of at most $K$ quadratic functions of $z$. This includes adaptive choices since a fixed leaf specifies its preceding actions. The constant coefficient cancels, the linear term has a moment gap $O(Z^2)$, and higher terms have gaps $O_K(Z^2)$. With bounded coefficients and reference probabilities bounded away from zero and one, every reachable leaf has a probability bounded below by a positive constant depending only on $K$. Its probability gap is $O_K(Z^2)=O_K(L^4)$. Summing over at most $2^K$ leaves bounds each block KL by $O_K(L^8)$, even after conditioning on earlier blocks. Private randomization is handled by conditioning on the coins. This gives the fixed-block lower bound. The two-shot estimator supplies the upper bound for every fixed $K\ge2$.

For growing blocks, take two different deterministic splits strictly inside $(0,1/2)$ with $m^2$ values more than $1/256$ apart. Conditional re-preparations then produce ordinary Bernoulli trials. The Hurwitz probabilities differ by $O(L^2)$ and stay in the interior, giving per-copy KL $O(L^4)$. The pure $k$ probabilities are both of order $L^4$ and their absolute difference is $O(L^4)$, giving the same KL bound. This proves the matching lower bound even when each of these references can be chosen adaptively. [Adaptive change of measure](https://jmlr.org/papers/v17/kaufman16a.html)

The same argument distinguishes further calibrations. For a fixed hidden unknown split, $\sqrt{p_+}-d/2=z$ for the direct $U_+$ reading. The square root is uniformly Lipschitz on the allowed range after clipping the sample proportion to $[b,(d+2Z)^2/4]$. Measuring this one probability therefore attains $O(L^{-4})$ copies for fixed accuracy even without a second reference. For a general split law with an independently known exact $\mathbb E[z]$, one direct Hurwitz mean yields $\mathbb E[z^2]=p_+-b-d\mathbb E[z]$ and costs $O(L^{-8})$ fresh shots. A matching lower bound uses the same middle law and an equal mixture at $0,Z$, now with exactly equal first moments. Sharing an unobserved $t$ allows conditional independence of the shots. A common auxiliary random variable coupling their Bernoulli outcomes would specify an additional instrument.

## Exact rational check

Run `python3 small-arc-shot-cost.py` from this directory. Setting $\tan(L/2)=1/k$ keeps every probability rational. The certificate checks the cancelling moments and the gaps in all six arms. It enumerates the 216 deterministic two-shot policies (second action may depend on the first bit) on the same split. Between $k=64$ and $k=128$, the reciprocal chi-square ratios for the fresh Hurwitz, two-shot Hurwitz, and pure $k$ experiments are respectively 1046.2605, 261.4101 and 15.9897. The asymptotic lower bounds follow from the moment and likelihood estimates above. [Rational replay](small-arc-shot-cost.py)
