# Real tables with one prescribed reading

Supports Appendix J.3.2, proof of `prop-seven-slot-irrational-counts`, last paragraph, and the table of the proposition: the number of real tables when the squared reading of anchor $i$ against column five is $r$.

## Setting

Keep the four original anchors of squared length $7884$ in the metric $\operatorname{diag}(1,7,7)$ (listed in [odd-prime-metric-obstructions.md](odd-prime-metric-obstructions.md)), with their six original signed inner products, and the seven-slot branch: three further unit columns $u_5,u_6,u_7$ with $\sum_{i\le4}a_ia_i^{\mathsf T}+\sum_m u_mu_m^{\mathsf T}=\frac73I$. A *real table* is the $7\times7$ array of squared unit inner products of such a configuration with labelled columns $5,6,7$.

In the basis $a_1,a_2,a_3$ let $Q$ be the Gram matrix, $v$ the coordinates of $a_4$, and
$$D=\tfrac73Q^{-1}-I-vv^{\mathsf T},\qquad H=D^{-1},\qquad U=Q-H .$$
The program checks that $D$ is positive definite with $\det D=(169/11)^2$.

**From tables to directions.** The columns $Z=(u_5,u_6,u_7)$ satisfy $ZZ^{\mathsf T}=D$ and hence $Z^{\mathsf T}HZ=I$. So the three directions are pairwise $H$-orthogonal and each satisfies $\ell^{\mathsf T}U\ell=0$ ($q$-norm equals $H$-norm). Conversely, let $\ell$ be a real direction with $\ell^{\mathsf T}U\ell=0$, and let $P$ be the plane $H$-orthogonal to $\ell$. The cone $U=0$ meets $P$ in two real lines exactly when the discriminant $B(\ell)=-\ell^{\mathsf T}H\operatorname{adj}(U)H\ell$ is positive. Take $u_5$ on $\ell$ and $u_6$ on one of these lines with $H(u_5)=H(u_6)=1$ (possible because $H$ is positive definite), and $u_7\in P$ with $H(u_7)=1$ and $H(u_6,u_7)=0$. Then $Z=(u_5,u_6,u_7)$ satisfies $Z^{\mathsf T}HZ=I$, so $ZZ^{\mathsf T}=D$. Also $Q(u_5)=Q(u_6)=1$, and $\sum_mQ(u_m)=\operatorname{tr}(QD)=7-3-v^{\mathsf T}Qv=3$ because $a_4$ is a unit vector; so $Q(u_7)=1$ and $u_7$ is the other null line in $P$. This is a configuration. The two lines in $P$ give the two orderings. By the recovery argument of [rational-four-cycle-tables.md](rational-four-cycle-tables.md), Section 1, different ordered directions give different tables. So real tables correspond to pairs (first direction, ordering of the other two).

## 1. The conic

The conic $\ell^{\mathsf T}U\ell=0$ has the rational point $p_0=(-91313,-109047,131877)/131877$, and projecting from it gives a quadratic parametrization $\ell(t)$ of all its points, the point $p_0$ at $t=\infty$. The program checks that $N(t)=\ell^{\mathsf T}Q\ell$ and $B(t)$ are quartics with positive leading coefficient, positive at $0$, and without real roots. Hence every real point of the conic has two real orderings, and every real first direction gives exactly two tables.

## 2. One reading

Let $L_i(t)=e_i^{\mathsf T}Q\ell(t)$ for $i\le3$ and $L_4=v^{\mathsf T}Q\ell(t)$. The squared reading of anchor $i$ against column five is $\phi_i=L_i^2/N$, a rational function of degree four on the conic. For $r\ge0$ the real tables with $\phi_i=r$ are twice the real roots of $L_i^2-rN$ in $\mathbf P^1(\mathbb R)$; negative $r$ gives none.

The critical values of $\phi_i$ other than $0$ are the roots of
$$R_i(r)=\operatorname{Res}_t\bigl(2L_i'N-L_iN',\;L_i^2-rN\bigr).$$
The program checks that $L_i$ is a quadratic coprime to $N$, that $2L_i'N-L_iN'$ has degree four, and that $R_i$ is a squarefree quartic with $R_i(0)\ne0$. So $\phi_i$ has four simple critical points away from its zeros and poles, with four distinct nonzero critical values, and at each of them the fibre has exactly one double point. A critical point with a real critical value is real, since its complex conjugate is a critical point with the same value. Sturm sequences show that $R_i$ has exactly two real roots $a_i<b_i$, isolated in $(A/10^5,(A+1)/10^5)$ and $(B/10^5,(B+1)/10^5)$:

| anchor $i$ | $A$ | $B$ | $r=0$ | $0<r<a_i$ | $r=a_i$ | $a_i<r<b_i$ | $r=b_i$ | $r>b_i$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 28543 | 85930 | 4 | 8 | 6 | 4 | 2 | 0 |
| 2 | 20598 | 80883 | 4 | 8 | 6 | 4 | 2 | 0 |
| 3 | 4022 | 23431 | 0 | 0 | 2 | 4 | 2 | 0 |
| 4 | 57854 | 99983 | 4 | 8 | 6 | 4 | 2 | 0 |

The number of real roots is constant on each open interval of $(0,\infty)$ between critical values, and the program counts it with a Sturm sequence at one rational point of each interval, where the level polynomial has degree four (no root at $t=\infty$). At a critical value the fibre has one real double point and otherwise simple points. Across it two real roots meet and become complex, so the neighbouring counts differ by two, and the number of distinct real points at the critical value is the larger count minus one, the average of the two. The column $r=0$ counts the real roots of $L_i$ directly, and the sample point above $b_i$ is halfway between $(B+1)/10^5$ and $1$; values above $1$ do not occur, since $\phi_i$ is the square of a cosine.

Since every table has two orderings, all counts are even.

## Program

[single-reading-real-fibres.py](single-reading-real-fibres.py) needs python-flint 0.9.0 for polynomial arithmetic over $\mathbb Q$; Sturm sequences are computed exactly in the program.

```sh
python experiments/quantum-geometry/appendix-j-tight-frames/single-reading-real-fibres.py
```

It runs in under a second and ends with `PASS 18 checks`.

First posted as a discussion comment on the book repository.
