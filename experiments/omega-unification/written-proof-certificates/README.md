# Certificates used by written proofs of Omega Unification

Several written proofs in *Omega Unification* use finite computations. The programs here recompute them with exact integer and rational arithmetic, Arb balls, or numerical sampling followed by exact checks. Each section below states the setting, the claim and why the computed inequalities give it, so that it can be read without the book.

| Program | Place in the book | What it certifies | Checks |
| --- | --- | --- | ---: |
| [six-prime-clocks.py](six-prime-clocks.py) | Appendix D, *Prime-power weights at critical spectral bandwidth*: the six-prime cube and the discrimination of six-prime clocks | Least spacing of the 64 sums of $\pm(\log p)/\sqrt p$, and the three coefficients of the optimal success probability | 10 |
| [height-dependent-clock.py](height-dependent-clock.py) | Appendix G.8.1, height-dependent zero-clock preparations. The bounds on $F(a)$ and $\Delta_a$ also serve §15.5, signed redraw bias | $\Delta_a>1.0940$ at $a=(\log2)/3$ and the listed spectral mass | 7 |
| [prime-register-selection.py](prime-register-selection.py) | Appendix G.8.1, minimal stable selections of the six prime registers | Inverse constants $48$ and $20$, and common zeros of the symbols for $\{2,7\}$ and $\{2,3,5\}$ | 15 |
| [clairaut-holonomy-replay.py](clairaut-holonomy-replay.py) | Appendix G.10, *Common clocks and different transports on the minimal arc body* | Rational comparison rotations, exact order-sensitive Hopf images and one guarded integer replay | Four scales |

The interval calculation behind the two singular delays and the condition number of the zero-controlled tangent frame (Appendix G.8.1) is [tangent_frame_clock.py](../../ch39-omega-research/replay/route-readout-certificates/tangent_frame_clock.py) in the chapter 39 archive.

## Six-prime clocks

Let $b_p=(\log p)/\sqrt p$ for $p\in\{2,3,5,7,11,13\}$. The $64$ time addresses are $t_S=\log\prod_{p\in S}p$, one for each subset $S$. Let $B$ be the $64\times64$ matrix with entry $\Lambda(e^{|s|})e^{-|s|/2}$ at $s=t_S-t_{S'}\ne0$ and zero diagonal, where $\Lambda$ is the von Mangoldt function, extended by zero away from integers.

**Spectrum.** The ratio of the larger to the smaller of two subset products is an integral prime power exactly when the subsets differ by one prime $p$, and then it equals $p$. So $B=\sum_pb_pX_p$, where $X_p$ switches membership of $p$. The normalized Walsh vectors diagonalize all $X_p$ at once, and the eigenvalues of $B$ are the $64$ sums $\sum_p\epsilon_pb_p$ with $\epsilon_p=\pm1$. The program lists the $2016$ pairs of addresses. It finds $192$ prime-power ratios and $364$ distinct ratios.

**Enclosures.** With $y=(p-1)/(p+1)$, $\log p=2\sum_{k\ge0}y^{2k+1}/(2k+1)$. The first $140$ terms give a lower bound, and the omitted terms sum to at most $2y^{281}/(281(1-y^2))$. An integer square root of $p\cdot10^{80}$ brackets $\sqrt p$. All later steps add, multiply or negate rational intervals. Sorting the $64$ intervals shows that they are disjoint, so the least difference of neighbouring intervals encloses the least spacing:

$$
0.0064602246089990<\Delta<0.0064602246089991 .
$$

**Coefficients.** For $x\in\{-1,1\}^6$ let $e_k(x)=\sum_{|S|=k}\prod_{p\in S}b_px_p$. The program finds a definite sign of $e_2(x)$ at all $64$ vectors, $\min_x|e_2(x)|>0.0674954$, and encloses $C_k=\frac1{256}\sum_x\operatorname{sign}(e_2(x))e_k(x)$ for $k=2,4,6$ in the intervals stated in the book.

## Height-dependent clock

Let $\pm\gamma$ run over the ordinates of the nontrivial zeros of $\zeta$, counted with multiplicity, and give each pair the mass $2/[Z(1+\gamma^2)]$ with $Z=\xi'(3/2)/\xi(3/2)$. All zeros lie on the critical line, so these masses sum to one. Let $F(t)$ be the mean of $\cos(t\gamma)$ and $\Delta_a=1+F(2a)-2F(a)^2$.

The normalization is computed from

$$
\frac{\xi'}{\xi}(s)=\frac1s+\frac1{s-1}-\frac{\log\pi}2+\frac12\psi\!\left(\frac s2\right)+\frac{\zeta'}{\zeta}(s)
$$

at $s=3/2$, which uses no zero. The first $10000$ positive ordinates carry mass greater than $0.99416$. The remaining mass is therefore less than $0.00584$, and it bounds the absolute value of the remaining part of every cosine sum. Adding it as a two-sided error to the listed sums at $a$ and $2a$ gives $|F(a)|<0.144$ and $\Delta_a>1.0940$ for $a=(\log2)/3$. The first ordinate also gives $4/(10\gamma_1)^2<0.000201$.

The ordinates come either from Arb's isolation of the first $10000$ zeros or from [Odlyzko's table `zeros1`](https://www-users.cse.umn.edu/~odlyzko/zeta_tables/), read with radius $3\cdot10^{-9}$. The program checks the SHA-256 digest `3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632` of the table. Both inputs pass the same inequalities.

## Prime register selection

For a prime $p$ let $q=p^{-1/2}$ and $(T_{p,n}x)_j=\sum_{m\le n/j}mq^{m-1}x_{jm}$ on $\mathbb R^n$. A set $S$ of primes is called stable if $\|x\|_\infty\le C\max_{p\in S}\|T_{p,n}x\|_\infty$ holds with one constant $C$ for all $n$ and all differences $x$ of two probability vectors.

**Left filters.** Let $(U_jx)_i=x_{ij}$, with zero beyond the last index, so that $U_jU_m=U_{jm}$ and $T_{p,n}=\sum_mmq^{m-1}U_m$. For $P=\sum_{j\le4}c_jU_j/1000$ and $Q=\sum_{j\le4}d_jU_j/1000$ the maximum norm of $PT_{p,n}+QT_{s,n}-I$ is at most the sum of the absolute values of its $U_k$ coefficients. The program combines the coefficients exactly for $k\le80$. It bounds the rest by $\frac{|c_j|}{1000}\sum_{m>\lfloor80/j\rfloor}mq_p^{m-1}$ and the analogous terms in $d_j$, using $\sum_{m>N}mq^{m-1}=q^N(N+1-Nq)/(1-q)^2$. With the integer coefficients in the program the norm $D$ satisfies $D<0.943874$ for $(3,7)$ and $D<0.639427$ for $(5,7)$. Then $\|x\|_\infty\le\frac{\sum_j(|c_j|+|d_j|)}{1000(1-D)}\max(\|T_{p,n}x\|_\infty,\|T_{s,n}x\|_\infty)$, which gives the constants $48$ and $20$.

**Common zeros.** For a completely multiplicative $\chi$ with values $z$ at finitely many listed primes and zero at the others, put $B_p(z)=\sum_mmq^{m-1}\chi(m)$. For $\{2,7\}$ two of four coordinates vary, and for $\{2,3,5\}$ three of eight, each within $10^{-6}$ of the centre listed in the program. Let $A$ be the inverse of the central Jacobian, rounded to multiples of $2^{-80}$. The program evaluates $B$ at the centre and its Jacobian on the whole box with $160$ terms. The omitted terms are at most $\sum_{m>160}mq^{m-1}$ in $B$ and $\sum_{m>160}m^2q^{m-1}$ in a derivative, because $|\chi|\le1$ and the exponent of a prime in $m$ is at most $m$. For $G(z)=z-AB(z)$ it obtains a Lipschitz constant $L$ in the maximum norm and a central displacement $\delta$ with $\delta+10^{-6}L<10^{-6}$. So $G$ maps the box into itself and contracts it, and its fixed point satisfies $AB(z)=0$. Since $\det A\ne0$, this is a common zero of the symbols.

On both boxes $|\chi(p)|\le p^{-0.0001}$ at every prime, hence $|\chi(k)|\le k^{-0.0001}$. The truncation $x_j=\chi(j)$, $j\le n$, then has $x_1=1$ and outputs of size $O(n^{-0.0001})$. Spreading $-\sum_{j\le n}x_j$ over $n$ further entries makes the total zero, changes each output by $O(n^{-0.0001})$ and turns $x$ into a multiple of a difference of two probability vectors. So neither set is stable, and neither is any subset of them. The program checks that the subsets of $\{2,3,5,7,11,13\}$ containing none of $\{11\},\{13\},\{3,7\},\{5,7\}$ are exactly the subsets of $\{2,7\}$ and of $\{2,3,5\}$.

## Clairaut comparison holonomy

The script constructs two pairs of short forward one- and two-join paths with shared geometric data through numerical shooting. It then samples and reflects rational normals exactly. At each of four scales, integer comparisons verify regular-belt registration, nonparallel axes, traces strictly between two and three, and distinct meridional Hopf images for the two orders with equal Spin half-traces. At scale 0.08, the guarded commutator has 208 exact transitions with primes 19, 53, 59 and 61. The script checks each selected rule, exact coordinate divisibility, the final tangent action and the halt.

The continuous comparison paths are treated in the written proof. The shooting and scaled-gap comparisons use floating point. The exact certificate applies to the rational inverse-Gauss samples and the executed word.

## Running

Run from the repository root. `six-prime-clocks.py` uses only the Python standard library, and the other two need python-flint 0.9.0. The three prime programs print `PASS <n> checks`. The Clairaut replay uses the standard library and prints the transition and holonomy checks. Each exits with status 0 when its checks pass.

```sh
python3 experiments/omega-unification/written-proof-certificates/six-prime-clocks.py
python3 experiments/omega-unification/written-proof-certificates/height-dependent-clock.py
python3 experiments/omega-unification/written-proof-certificates/height-dependent-clock.py zeros1
python3 experiments/omega-unification/written-proof-certificates/prime-register-selection.py
python3 -B experiments/omega-unification/written-proof-certificates/clairaut-holonomy-replay.py
```

Without the table the height program computes the zeros itself, which takes about a minute and a half. The others finish in about a second.
