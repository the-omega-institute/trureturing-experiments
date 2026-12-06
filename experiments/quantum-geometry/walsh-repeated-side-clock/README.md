# Exact whitening with repeated side registers

Fix $0<\eta<1$ in the eight-label product Walsh model. A preparation supplies one pinched specimen $\rho_a=(1-\eta)|a\rangle\langle a|+\eta I_8/8$, where $a=(s,t)$ records the true spin and spectator label. The preparation also supplies $n$ independent copies of a full-rank state $\sigma_s$, giving joint input $\rho_a\otimes\sigma_s^{\otimes n}$. The two side states are distinct and satisfy $\sigma_1=U\sigma_0U^\dagger$ for a unitary involution $U$. A joint CP trace-nonincreasing success map must produce the unflagged balanced target $\tau_a$ exactly after normalization. [Research issue #1094](https://github.com/the-omega-institute/trureturing-experiments/issues/1094) · [Whitening targets](../walsh-state-selected-clock/README.md)

The maximum worst-label success $S_n$ converges to $\eta$. Its positive deficit $\eta-S_n$ has decay exponent $D(\sigma_0\Vert\sigma_1)$. A perfectly distinguishable side mark instead allows deterministic success one.

## Finite-copy optimum

Put $P=1-\eta/2$, $Q=\eta/2$, $L=P/Q$, $A=\sigma_0^{\otimes n}$, and $B=\sigma_1^{\otimes n}$. Write $V=U^{\otimes n}$, so that $VAV^\dagger=B$ and $VBV^\dagger=A$.

The full-rank reduction applies to these tensor-product states. Dephasing the output and averaging over simultaneous spectator permutations preserves exactness. Each retained specimen label has a success effect $F_j$ on the full side register, depending only on measured spin $j$. Full rank rules out all label changes. In particular, if an exact operation has positive success on each label, the reduction preserves at least the smallest success probability. [Reduction for arbitrary joint success operations](../walsh-quantum-side-clock/README.md)

Average this retaining instrument with its transform under the simultaneous specimen spin flip and conjugation by $V$ on the side register. The unnormalized output for each label becomes an average of two positive multiples of its target. Success becomes constant across all labels and is at least its original minimum. The resulting effects satisfy $F_1=VF_0V^\dagger$. Setting $F=F_0$, the exact spin balances for both true spins become the single equation
$$
\operatorname{Tr}(AF)=\operatorname{Tr}(BF)/L.
$$
The true-spin branch has accepted mass $P\operatorname{Tr}(AF)=Q\operatorname{Tr}(BF)$, equal to the opposite-spin branch. The multipliers are constant across spectators within each spin, so balance gives the target. Conversely, every effect $0\le F\le I$ satisfying the equation with positive trace implements this result by measuring the specimen basis, using $F$ or $VFV^\dagger$ according to the measured spin, and retaining the measured label on success. Hence
$$
S_n=\eta\max\{\operatorname{Tr}(BF):0\le F\le I,\ \operatorname{Tr}(AF)=\operatorname{Tr}(BF)/L\}.
$$
The maximum exists in finite dimensions. Define $S_n=0$ when the feasible set contains only the zero effect. Exact positive success is possible precisely when $\kappa^n\ge L^2$, with $\kappa$ the ratio of largest to smallest eigenvalue of $\sigma_1^{-1/2}\sigma_0\sigma_1^{-1/2}$. The generalized spectrum for $n$ copies is the product spectrum, so the one-copy feasibility criterion gives this threshold. Distinct trace-one full-rank states have $\kappa>1$. [Generalized-eigenvalue criterion](../walsh-carried-clock/README.md)

## Deficit exponent

Use the complement $E=I-F$ and write $c=1-1/L$. The relative deficit $d_n=(\eta-S_n)/\eta$ is the minimum $\operatorname{Tr}(BE)$ over effects $E$ satisfying
$$
\operatorname{Tr}(AE)-\operatorname{Tr}(BE)/L=c.
$$
Here $0<c<1$, so each such $E$ has $\operatorname{Tr}(AE)\ge c>0$. Full rank of $B$ and attainment of the minimum give $d_n>0$ for each finite $n$.

Let $\beta_n(p)$ denote the minimum $\operatorname{Tr}(BE)$ over effects with power $\operatorname{Tr}(AE)\ge p$. Then $\beta_n(c)\le d_n$. Fix any $p$ strictly between $c$ and one. Quantum Stein's lemma gives $\beta_n(p)\to0$, with exponent $D(\sigma_0\Vert\sigma_1)=\operatorname{Tr}\sigma_0(\log\sigma_0-\log\sigma_1)>0$. For all sufficiently large $n$, a minimizing test at power $p$ has
$\operatorname{Tr}(AE)-\operatorname{Tr}(BE)/L\ge p-\beta_n(p)/L\ge c$. Multiply that test by $c/[\operatorname{Tr}(AE)-\operatorname{Tr}(BE)/L]\le1$ to attain the exact constraint. Its type-II error can only decrease, so $d_n\le\beta_n(p)$ for all sufficiently large $n$. The two fixed-power Stein bounds therefore give
$$
\lim_{n\to\infty}-\frac1n\log(\eta-S_n)=D(\sigma_0\Vert\sigma_1).
$$
Logarithms are natural. [Hiai and Petz, direct bound](https://doi.org/10.1007/BF02100287) · [Ogawa and Nagaoka, Theorem 2](https://arxiv.org/abs/quant-ph/9906090)

A perfectly distinguishable mark supplies the true spin. Keep the measured label when it is on the opposite spin. When it is on the true spin, keep it with probability $1/(2P)$. With the remaining probability, flip spin and choose a uniform spectator. This balances the mass at $1/2$ per spin and produces the whitened conditional spectator distributions with unit success. [Deterministic perfect-mark benchmark](../walsh-noisy-clock-mark/README.md)

## Measuring the side register first at $\eta>2/3$

In this range $c<1/2$. Choose the fixed test power $p>2c$ in the construction above. For sufficiently large $n$, the rescaled complement $E$ then satisfies $E\le I/2$. The three effects $E$, $VEV^\dagger$, and $I-E-VEV^\dagger$ form a single POVM on the side register. After measuring the specimen, reject on the first side outcome for spin zero and on the second for spin one. The two accepting effects are $I-E$ and $I-VEV^\dagger$, so the success deficit is at most $\eta\beta_n(p)$. The joint optimum supplies the converse bound and yields the same exponent here.

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-repeated-side-clock/walsh_repeated_side_clock.py
~~~

Use $\eta=1/2$ and diagonal side states with probabilities $(2/3,1/3)$ and $(1/3,2/3)$. Their generalized ratio is $\kappa=4$, so the first feasible $n$ is two. The replay evaluates the binomial laws of the count of the first outcome. The complement constraint is a fractional allocation problem. A count with masses $a_k,b_k$ contributes $(a_k-b_k/L)e_k$ toward $c$ and costs $b_ke_k$, where $e_k\in[0,1]$. Fill the largest gain per unit cost first and randomize at the boundary. The replay checks optimality using the boundary gain-per-cost ratio: any other feasible allocation increases the weighted cost by moving mass away from a filled count or toward an empty count. It reconstructs the exact eight successful specimen rows and checks both finite-copy testing inequalities. At $n=2$ the optimum is $1/4$. The asymptotic exponent for this fixture is $(\log 2)/3$ by the Stein argument.
