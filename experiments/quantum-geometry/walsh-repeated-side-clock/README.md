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

## Measuring the side register first

Let $S_n^{\mathrm{first}}$ be the optimum when a single fixed POVM measures the side register before the specimen is read. It has the same deficit exponent for all $0<\eta<1$. The following construction gives one such POVM using only side-register operations.

Use $m=\lfloor\sqrt n\rfloor$ side copies to form a preliminary spin guess and use the remaining $d=n-m$ copies for a directed Stein test. On a single preliminary copy, guess zero on the positive spectral subspace of $\sigma_0-\sigma_1$ and guess one on the negative subspace. Split the kernel with a fair coin. Conjugation by $U$ exchanges the two effects, and the probability of a correct guess under either state is strictly above $1/2$ because the two states differ. Take the majority of the $m$ guesses and split ties fairly. Write $M_0,M_1$ for its two effects. They are exchanged by the preliminary copies' involution and have correct probability tending to one by the law of large numbers.

On the other $d$ copies choose a Stein test $T$ with fixed power $p>c$ for state zero, transporting it by $V_d=U^{\otimes d}$ for state one. Set $R_0=M_0\otimes T$ and $R_1=M_1\otimes V_dTV_d^\dagger$. They are exchanged by $V$, and $R_0+R_1\le I$ because $M_0+M_1=I$ and each data test is an effect. The probability $\operatorname{Tr}(AR_0)$ is at least $p(1-o(1))$. The probability $\operatorname{Tr}(BR_0)$ is at most $\beta_d(p)$, by independence of the two blocks. Therefore $\operatorname{Tr}(AR_0)-\operatorname{Tr}(BR_0)/L\ge c$ eventually. Scale both $R_j$ by the same factor in $(0,1]$ to enforce this equation at equality for $E_0$, with the scaled effects denoted by $E_0,E_1$.

The fixed first POVM is $\{E_0,E_1,I-E_0-E_1\}$. After reading the specimen, reject outcome $E_j$ if the measured spin is $j$. Its accepting effects are $I-E_0$ and $I-E_1$, so it achieves exact whitening with deficit at most $\eta\beta_d(p)$. Since $d/n\to1$, this bound and the joint optimum give
$$
\lim_{n\to\infty}-\frac1n\log(\eta-S_n^{\mathrm{first}})=D(\sigma_0\Vert\sigma_1).
$$
Finite-copy efficiencies can still differ, as they do for the full-rank qubits in the earlier example. [Joint and fixed-first efficiencies at one copy](../walsh-quantum-side-clock/README.md)

## Exact replay

Run from the repository root with Python 3.10 or later.

~~~sh
python3 experiments/quantum-geometry/walsh-repeated-side-clock/walsh_repeated_side_clock.py
~~~

Use $\eta=1/2$ and diagonal side states with probabilities $(2/3,1/3)$ and $(1/3,2/3)$. Their generalized ratio is $\kappa=4$, so the first feasible $n$ is two. The replay evaluates the binomial laws of the count of the first outcome. The complement constraint is a fractional allocation problem. A count with masses $a_k,b_k$ contributes $(a_k-b_k/L)e_k$ toward $c$ and costs $b_ke_k$, where $e_k\in[0,1]$. Fill the largest gain per unit cost first and randomize at the boundary. The replay checks optimality using the boundary gain-per-cost ratio: any other feasible allocation increases the weighted cost by moving mass away from a filled count or toward an empty count. It reconstructs the exact eight successful specimen rows and checks both finite-copy testing inequalities. At $n=2$ the optimum is $1/4$. With 9 preliminary copies and 55 test copies, the same fixture verifies positivity of the fixed first POVM, exact spin balance, and the eight normalized outputs. The asymptotic exponent for this fixture is $(\log 2)/3$ by the Stein argument.
