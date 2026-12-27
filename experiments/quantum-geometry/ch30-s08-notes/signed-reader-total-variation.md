# Two routes, a signed noisy reading and a two-bit label

This note supports the two paragraphs around the table of labels in section 30.8.3 of *Geometric Intuition for Quantum Computing* ("A signed reader"). It proves that the two report laws have minimum total variation $9/1024$ at the biased address weights and derives the leading term in the zero-clock model. The proofs are written by hand. The finite part is an exact integer certificate. This is not a Lean verification.

## Model

An address is $w=(a,b,c,d,e,f)\in\lbrace-1,1\rbrace^6$. Put $u_L=(1+ai+bj+ck)/2$, $u_R=(1+di+ej+fk)/2$ and $H_w(q)=u_Lq\bar u_R$. The markers are $v=(-3j+4k)/5$ and $Jv=(-4j-3k)/5$. The one-turn route has the center $\Re H_w(-v)$, the two-turn route the center $\Re H_w(Jv)$. The true label of $w$ is a pair of bits, the same for both routes. To define it, group the addresses by the pair $(20\Re H_w(v),20\Re H_w(Jv))$. Within each group sort them lexicographically with the negative sign first, and assign the labels $00,01,10,11$ in this order with the counts below.

| Pair | Counts for $00,01,10,11$ |
| --- | --- |
| $(-16,12)$ | $3,1,0,0$ |
| $(-14,-2)$ | $0,8,0,0$ |
| $(-12,-16)$ | $0,4,0,0$ |
| $(-2,14)$ | $8,0,0,0$ |
| $(0,0)$ | $1,3,8,4$ |
| $(2,-14)$ | $0,0,8,0$ |
| $(12,16)$ | $4,0,0,0$ |
| $(14,2)$ | $0,0,0,8$ |
| $(16,-12)$ | $0,0,0,4$ |

The left bit is the first digit of the label and the right bit the second.

Address $w$ has mass $\mu_t(w)=(1-te)/64$ with $0\le t\le1$. The value $t=0$ gives equal weights, and $t=1/16$ gives $17/1024$ for $e=-1$ and $15/1024$ for $e=+1$. A report is a label and a real number. For each route a possibly random mechanism, depending on the address, produces the report. The number differs from the center by at most $\epsilon$, where $7/20\le\epsilon<2/5$. Each label bit is flipped with some unconditional probability. Added over the two routes these probabilities are at most $10/64$ for the right bit and $4/64$ for the left bit.

**Theorem.** The least total variation between the two report laws is $9t/64$ for every $t\in[0,1]$. In particular it is $0$ for equal weights and $9/1024$ at $t=1/16$.

## Reduction to a transport problem

All centers are even multiples of $1/20$. Two error intervals of half-width $\epsilon$ meet when the centers differ by at most $2\epsilon\in[14/20,16/20)$, so exactly when they differ by at most $14/20$. Call two addresses *compatible* then. For labels $l,m$ let $\lvert l\oplus m\rvert$ be the number of different bits. Define the cost $c(w,w')=\lvert l_w\oplus l_{w'}\rvert$ for compatible pairs and $c(w,w')=2$ otherwise. Always $c\le2$.

*Necessity.* Let the laws have total variation $\tau$. Couple them so that the reports agree with probability $1-\tau$, and lift the coupling to addresses. Where the reports agree the addresses are compatible, and every bit in which their true labels differ was flipped on at least one side. So the expected cost on this part is at most $14/64$. The rest costs at most $2\tau$. Hence every pair of mechanisms gives a coupling of $\mu_t$ with itself of cost at most $14/64+2\tau$.

*Lower bound.* The program contains integer functions $L$ and $R$ on the pairs (center, label) with $L+R\le c$ for every pair. Their sums over the 64 addresses are $14$ with weight 1 and $-18$ with weight $e$. Every coupling therefore costs at least $\sum_w\mu_t(w)(L+R)(w)=(14+18t)/64$. Comparison gives $\tau\ge9t/64$.

At $t=1/16$, in units of $1/1024$: the completed cost is at least $242$, the budgets add up to $224$, and so at least $9$ units stay unmatched.

*Sufficiency.* A partial matching on compatible pairs with total mass $1-\tau$ and expected flips $r$ of the right bit and $l$ of the left bit can be realized when $r\le10/64$ and $l\le4/64$. On a matched pair both mechanisms report the midpoint of the centers, which is within $7/20\le\epsilon$ of each, and a common label. Each differing bit is flipped on one of the two sides, in any proportion. Unmatched mass reports the truth.

The program contains two integer matchings.

| address masses | total | matched | right flips | left flips |
| --- | ---: | ---: | ---: | ---: |
| $1$ | 64 | 64 | 10 | 4 |
| $1-e$ | 64 | 55 | 10 | 4 |

Take $1-t$ times the first and $t$ times the second and divide by 64. The address masses are $\mu_t$, the matched mass is $1-9t/64$, and the flips are $10/64$ and $4/64$. This attains the lower bound. At $t=1/16$ the mixture matches $1015$ of $1024$ units with $160$ right flips and $64$ left flips. $\square$

**Without the label.** Matching the two lists of centers in increasing order gives gaps of at most $14/20$, both for equal weights and for the weights $1-e$. Mixing the two matchings covers every $t\in[0,1]$. So if the label is erased the two laws of the number can coincide at the biased weights.

**After squaring.** At every address the magnitudes of the two centers differ by at most $12/20$. Each route can shift its number to a common magnitude, halfway between, with an error of at most $6/20<\epsilon$. The squared numbers then agree address by address, even with truthful labels. So the squared reports can have equal laws for every address law.

## The zero-clock model

Take the nontrivial zeros $\rho$ of the zeta function with $0<\Im\rho\le T$, counted with multiplicity. The frozen Lean theorem `D5/S3/Zeros/GRH.riemannHypothesis` proves the classical Riemann hypothesis, so $\rho=\frac12+i\gamma$ for each of them. Draw one of these ordinates $\gamma$ uniformly. Independently draw offsets $\delta$ on the six-torus with density $1+\cos(2\pi\delta_{11})$. The address consists of the signs of $\cos(\gamma\log p+2\pi\delta_p)$ for $p=2,3,5,7,11,13$, with $+1$ for the value zero.

Given $\gamma$, the five signs at $p\ne11$ are fair and independent of each other and of the sign $e$ at 11. With $\alpha=\gamma\log11$ and $\phi=\alpha+2\pi\delta_{11}$,

$$
\mathbb E(e\mid\gamma)=\frac1{2\pi}\int_0^{2\pi}\operatorname{sgn}(\cos\phi)\bigl(1+\cos(\phi-\alpha)\bigr)\,d\phi=\frac2\pi\cos\alpha .
$$

So the address law is exactly $\mu_{t}$ with

$$
t=t(T)=-\frac2{\pi N(T)}\sum_{0<\gamma\le T}\cos(\gamma\log11),
$$

where $N(T)$ is the number of ordinates. The frozen Lean theorem `D5/S3/Weil/ZetaExplicit/LandauFixed/Cutoff.actual_fixed_phase_tendsto`, Landau's formula at a fixed base, gives for the base 11

$$
\frac1T\sum_{0<\gamma\le T}e^{i\gamma\log11}\longrightarrow-\frac{\log11}{2\pi\sqrt{11}} .
$$

Together with $N(T)\sim T\log T/(2\pi)$ this yields $t(T)\sim2\log11/(\pi\sqrt{11}\log T)$, which is positive and below 1 for large $T$. By the theorem the least total variation is

$$
\frac{9t(T)}{64}\sim\frac{9\log11}{32\pi\sqrt{11}\,\log T}.
$$

These are statements about the exact laws. They say nothing about finite samples.

*Sources for this section.* Two frozen theorems of [trureturing](https://github.com/the-omega-institute/trureturing/tree/8ad6bb3e94bb5eb7db407d39bcaff411e14bf398/D5/S3) are used. `D5/S3/Zeros/GRH.riemannHypothesis` places every nontrivial zero on the critical line. `D5/S3/Weil/ZetaExplicit/LandauFixed/Cutoff.actual_fixed_phase_tendsto` gives the limit of the phase sum. It has no remaining premise about the zeros. The formula for the sum of $x^\rho$ goes back to E. Landau, "Über die Nullstellen der Zetafunktion", Mathematische Annalen 71 (1912), 548–564 (original not checked here). The asymptotic count $N(T)$ is the Riemann–von Mangoldt formula.

## Replay

~~~sh
python3 -B experiments/quantum-geometry/ch30-s08-notes/signed-reader-total-variation.py
~~~

Python standard library, integer arithmetic, below one second, 13 checks. The matchings and potentials were found with an integer programming solver. The program only verifies them. The analytic section has no numerical part.

First posted as a discussion comment on the book repository.
