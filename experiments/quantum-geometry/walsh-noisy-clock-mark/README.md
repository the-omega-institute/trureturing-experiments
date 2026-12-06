# Nearest fixed channel with a noisy Walsh clock mark

The input is one of the eight partially pinched product Walsh states
$\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$ in the supplied common $\mathbb C^2\otimes\mathbb C^4$ representation. Here $a=(s,t)$ gives the spin and spectator labels. A separate classical bit $m$ equals $s$ with probability $r$, independently of the spectator and quantum input given $a$. A fixed CPTP map can depend on $m$. The output is averaged over the mark before comparison with the label-specific whitened state $\tau_a$. [Research issue #1055](https://github.com/the-omega-institute/trureturing-experiments/issues/1055) · [Effective states](../walsh-state-selected-clock/README.md)

Write $\lambda=1-\eta$, $k=2r-1$, and $b=\eta/8$. For $0<\eta<1$ and $1/2\le r\le1$, the exact minimum worst-label trace distance is

$$
g_{\eta,r}=\frac{3b\lambda^2(1-k)}{(1+\lambda)(\lambda+k)} .
$$

At $\eta=1$ every input and target is $I_8/8$, and the identity channel gives error zero for all marks. At $r=1/2$ the formula for $\eta<1$ is the unmarked gap $3\eta(1-\eta)/[8(2-\eta)]$. At $r=1$ the supplied bit permits exact deterministic whitening. The gap is strictly positive for $0<\eta<1$ and every $r<1$. [Unmarked benchmark](../walsh-clock-channel-gap/README.md)

## Reduction to symmetric stochastic channels

Walsh-basis dephasing fixes every $\tau_a$ and contracts trace distance, so applying it to the output can only improve a candidate. Since the inputs are diagonal in the same basis, a channel followed by dephasing is equivalent here to measuring the basis and then applying a stochastic matrix selected by $m$. Conversely, every such stochastic rule gives a CPTP measure-and-prepare channel.

Average each rule over a common spectator permutation and a common spin flip, acting on the preparation label, measurement outcome, and output label. The spin flip also flips the mark. Each transformed rule has the original errors permuted because the inputs, targets, and conditional mark probabilities respect these relabelings. Convexity of trace distance bounds the error of the averaged rule at each label by the original worst-label error. The resulting rule is invariant under spectator permutations and covariant under simultaneous spin and mark flip.

## Lower bound

For the symmetric rule with mark zero, let $x$ be the probability of retaining measured spin zero and $y$ the probability of retaining measured spin one. These probabilities are independent of the measured spectator by symmetry. The mark-one rule interchanges the roles of the spins. For a given true label, the original Walsh row has probability $\lambda$ at that label in addition to a white-noise mass $b$ at every outcome.

Let $M$ be the output probability of matching the true spin. The original spin masses are $P=1-\eta/2$ for the true spin and $Q=\eta/2$ for its opposite. Thus

$$
M=r[Px+Q(1-y)]+(1-r)[Py+Q(1-x)]
  =\frac12+\frac{\lambda(x+y-1)-k(y-x)}2 .
$$

Let $W$ be the probability of matching the true spin with a wrong spectator. The white-noise component of the output is uniform over spectators within each spin. Its total mass on matching-spin outcomes is $4b[r(x+1-y)+(1-r)(1-x+y)]$. Three quarters of that mass contributes to $W$, and the signal component contributes nonnegative mass. Therefore $W\ge 3b[1-k(y-x)]$.

The target has matching-spin mass $1/2$ and wrong-spectator weight $B=b/(1+\lambda)$ at each of the three matching-spin misses. Put $\delta=M-1/2$. Since $x+y-1=2y-1-(y-x)\le 1-(y-x)$, the formula for $M$ implies $(\lambda+k)(y-x)\le \lambda-2\delta$. Substituting this inequality gives

$$
W-3B \ge g_{\eta,r}+c\delta,\qquad
c=\frac{6bk}{\lambda+k}\in[0,3/4].
$$

The diagonal measurement effect with weight one on matching-spin misses and weight $c$ on opposite-spin outcomes has probability difference $W-3B-c\delta$ between the output and target. All effect weights are in $[0,1]$, so trace distance is at least that difference, which is at least $g_{\eta,r}$. The reduction transfers the bound to arbitrary marked CPTP rules.

## Attaining rule

Measure the common Walsh basis. If the measured spin differs from the mark, output the measured label. If it matches the mark, retain the measured label with probability $k/(\lambda+k)$. With the remaining probability, flip its spin and draw the output spectator uniformly from four values. This sets $y=1$ and $x=k/(\lambda+k)$, giving $M=1/2$.

The signal can reach matching-spin outcomes only by keeping the original label, so $W=3b[1-k(y-x)]$. The three wrong-spectator weights are equal by spectator covariance. The opposite-spin output is uniform over the four spectators because any signal reaching that spin was randomized and the white-noise contribution is uniform there. Consequently all four opposite-spin weights equal their target $1/8$. Within the matching spin the mass surplus $W-3B$ on the three misses equals the deficit on the correct label. The total variation distance, which equals trace distance for these diagonal states, is $W-3B=g_{\eta,r}$ for every label.

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-noisy-clock-mark/walsh_noisy_clock_mark.py
~~~

The replay reuses the exact input and whitening calculations from the one-copy experiment. It checks all eight attaining output rows and tests the lower-bound effect on the 16 vertices of the symmetric stochastic channel polytope at each interior sample. For each measured spin relative to mark zero, a vertex chooses between retaining and flipping the spin, and between retaining the spectator and drawing uniformly among the three wrong spectators. The replay covers five pinching strengths and five mark accuracies, including a random mark, a perfect mark, and full pinching. For example, at $\eta=4/7$, the gaps at $r=1/2$, $r=3/4$, and $r=1$ are $9/140$, $27/1820$, and zero.
