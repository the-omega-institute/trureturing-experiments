# Three slots: the gradient condition of the second rung fails

**Later results.** [weight-ladder-slots.md](weight-ladder-slots.md) proves a criterion that does not need subadditivity and decides several of the cases that this note calls open.

This note is a supplement to [the note on the weight ladder](weight-ladder-subadditivity.md). It continues its Section 6 ("Where the lemma stops") and uses its notation: $0<c<1$, $D$ multiplies off-diagonal entries by $c$, $Q(M)=D(M)^2$, $\ell_k(M)=c^2\operatorname{Tr}M+(1-c^2)M_{kk}$, $p^{(k)}_n=\ell_k\circ Q^n$, $N^{(k)}_n=(p^{(k)}_n)^{1/2^n}$, and $C$ is the cone of real symmetric positive semidefinite (PSD) matrices.

Evidence tags are the same as in the main note. Here **[exact]** means exact rational arithmetic in `weight-ladder-three-slot-gradient-certificate.py` (standard library only; the default run takes under a minute and ends with `all checks passed`). No literature was consulted.

## 1. Question

For $d=3$, is $\Gamma_k(Y)=\nabla p^{(k)}_2(Y)$ PSD for every $Y\in Q(C)$? If it were, the squaring lemma applied to $F=(p^{(k)}_2)^{1/4}$ would make every piece $N^{(k)}_3$ convex, so $N_3$ would be subadditive on three slots.

The gradient has the closed form $\Gamma_k(Y)=D(\Omega A+A\Omega)$ with $A=D(Y)$, $\Omega=K\circ A^2$, $K_{jj}=2d_j$, $K_{jl}=c^2(d_j+d_l)$ and $d_j=c^2+(1-c^2)\delta_{jk}$.

## 2. Answer: no

**Witness [exact].** Take $c=\tfrac1{20}$ and

$$
X_0=\begin{pmatrix}1&-\tfrac{123751}{25\cdot10^{15}}&\tfrac{99}{20000}\\[2pt]-\tfrac{123751}{25\cdot10^{15}}&\tfrac{1}{5\cdot10^{8}}&\tfrac{1}{5\cdot10^{7}}\\[2pt]\tfrac{99}{20000}&\tfrac{1}{5\cdot10^{7}}&\tfrac{1}{40000}\end{pmatrix},
$$

which is $X_0=SM_0S$ with $S=\operatorname{diag}(1,10^{-9},1)$ and $D(M_0)=\begin{pmatrix}1&x&\tfrac{99}{400000}\\ x&2\cdot10^{9}&1\\ \tfrac{99}{400000}&1&\tfrac{1}{40000}\end{pmatrix}$ for $x=-0.000247502$. Let $Y=Q(X_0)$ and let $k$ be the first slot. The program checks the following.

1. $X_0\succ0$ (all pivots positive), so $Y$ lies in $Q(C)$.
2. The closed form of $\Gamma_k(Y)$ agrees entry by entry with the first-order Taylor coefficients of $p^{(k)}_2$ at $Y$.
3. $\det\Gamma_k(Y)\approx-2.4959\cdot10^{-54}<0$. For $v=(4813\cdot10^{-24},\,1,\,-\tfrac{3729}{5\cdot10^{17}})$ we get $v^{\mathsf T}\Gamma_k(Y)v\approx-1.6257\cdot10^{-42}<0$. The piece $k$ is the strictly largest piece at $Q^3(X_0)=Q^2(Y)$.

**Consequences [derivation].**

- *The lemma's hypothesis fails.* $\nabla F(Y)=\tfrac14(p^{(k)}_2)^{-3/4}\Gamma_k(Y)$ is not PSD at a point of $Q(C)$. So the squaring lemma does not reach $N_3$ on three slots.
- *$N_2$ is not monotone on $Q(C)$ for $d=3$, $c=\tfrac1{20}$.* $A_0=D(X_0)\succ0$, so $H\mapsto A_0D(H)+D(H)A_0$ is invertible. Hence $Q$ is a local diffeomorphism at $X_0$, and $Q(C)$ contains a neighbourhood of $Y$. Piece $k$ is strictly largest at $Y$ and $\tfrac{d}{dt}p^{(k)}_2(Y+tvv^{\mathsf T})|_{t=0}=v^{\mathsf T}\Gamma_kv<0$. So for small $t>0$ we have $Y\preceq Y+tvv^{\mathsf T}\in Q(C)$ and $N_2(Y+tvv^{\mathsf T})<N_2(Y)$. This is the three-slot analogue of witness W1, which needed four slots.
- *It is not a counterexample to subadditivity.* Check 4 shows $K=8p\nabla^2p-7\nabla p\nabla p^{\mathsf T}$ for $p=p^{(k)}_3$ at $X_0$. This is a positive multiple of the Hessian of $N^{(k)}_3$. The check gives $KX_0=0$ and positive pivots on a complement of $X_0$. So the Hessian is PSD with kernel $\operatorname{span}X_0$. Since piece $k$ is strictly largest there, $N_3$ is locally convex at $X_0$.

## 3. Where the failure lives

**The failure region is thin [exact].** Check 5 changes the single coupling $x$ from $-0.000247502$ to $-0.000247495$. Then $\Gamma_k(Q(X_1))\succ0$.

**Mechanism [float, with a symbolic limit].** Write $X=SMS$ with $S=\operatorname{diag}(1,h,1)$ and $M=\begin{pmatrix}1&s&b\\ s&1&t\\ b&t&r\end{pmatrix}\succeq0$. A sympy computation shows two things. First, $S^{-1}\Gamma_k(SMS)S^{-1}$ tends to a polynomial matrix $\tilde\Gamma(s,b,t,r,c)$ as $h\to0$. Second, the entries $\tilde\Gamma_{11},\tilde\Gamma_{13},\tilde\Gamma_{33}$ do not depend on $(s,t)$, $\tilde\Gamma_{12}$ and $\tilde\Gamma_{32}$ are linear in $(s,t)$, and $\tilde\Gamma_{22}$ is quadratic. This computation is not part of the archived program. So the Schur complement of the middle entry is a quadratic form $\Sigma(b,r,c)$ in $(s,t)$. Wherever $\Sigma$ is indefinite, $\Gamma_k(SMS)$ fails to be PSD for every small $h$ once $(s,t)$ lies in its negative cone.

Floating-point scans (mpmath) of $\Sigma$ found indefiniteness only for small $c$. On the grid $c\in\{0.2,0.3,0.5,0.7,0.9\}$, $r\in[10^{-6},0.3]$, $b/\sqrt r\in\{0.3,0.9,0.999\}$ nothing was found. A bisection at small $r$ with $b/\sqrt r$ near $1$ puts the threshold at $c\approx0.12$. The negative cone is narrow: the eigenvalue ratio of $\Sigma$ was between about $-10^{-4}$ and $-10^{-8}$ on the grid, and about $-2\cdot10^{-9}$ in the limit at the witness. On $Q(C)$ the $(1,3)$ block of the limit is a normalised square, which keeps $r$ small. At the witness $r\approx6.2\cdot10^{-8}$ and the $(1,3)$ correlation is $0.995$. So the configuration is one large slot, one small slot and one much smaller slot, with small $c$, strong correlation between the first and third slots and a finely tuned coupling of the smallest slot. Uniform random sampling does not reach it, which is consistent with the 3000 exact random points of the main note.

## 4. Exact sampling of the failure region [exact]

Check 7 draws random rational parameters with $c\in[0.010,0.110]$, a third-slot weight $(c/m)^2$, a $(1,3)$ correlation close to $1$ and a middle-slot scale $h\in\{10^{-8},\dots,10^{-11}\}$. It scans the coupling of the middle slot until $\det\Gamma_k(Q(X_0))<0$ holds exactly. At each such point it repeats the exact Hessian test of check 4.

- Default run: 206 parameter sets give 100 failure points with $c$ from $0.011$ to $0.110$. The Hessian of $N^{(k)}_3$ is PSD at all 100.
- `--samples N` collects $N$ points. With `--samples 600`, 1078 parameter sets gave 600 failure points, and the Hessian was PSD at all of them (exit code 0).
- An earlier exploratory run, which is not part of the archived program, gave 1567 exact failure points with the same outcome. It picked the coupling direction from the eigenvectors of $\Sigma$ (sympy).

None of the tested failure points is a convexity counterexample for $N_3$.

## 5. Status

| Statement | Status |
| --- | --- |
| $\nabla p^{(k)}_2\succeq0$ on $Q(C)$ for $d=3$ | false (witness above) |
| $N_2$ monotone on $Q(C)$ for $d=3$ | false at $c=\tfrac1{20}$ |
| $N_3$ subadditive on three slots | open; the squaring lemma cannot give it, and no counterexample was found |

A proof for three slots would have to use the Hessian term $\nabla^2F[AB+BA]$ in the second derivative. The squaring lemma discards that term and keeps only $2\operatorname{Tr}(\Omega B^2)$, which can be negative here. The two-slot question, whether $\nabla p^{(k)}_{n-1}\succeq0$ on $Q(C)$ for all $n$, was not worked on in this round.

## 6. Replay

From the repository root, with Python 3.10 or later and the standard library only:

~~~sh
python3 -B experiments/quantum-geometry/replay/weight-ladder-three-slot-gradient-certificate.py
python3 -B experiments/quantum-geometry/replay/weight-ladder-three-slot-gradient-certificate.py --samples 600
~~~

The first command takes under a minute and ends with `all checks passed`. The second collects six hundred failure points and takes a few minutes. Any discrepancy gives a nonzero exit status.

## 7. Review

A second reader recomputed the witness with a separately written sympy program in exact rational arithmetic: positive definiteness of $X_0$, the gradient of $p^{(k)}_2$ at $Y=Q(X_0)$ by symbolic differentiation, $\det\Gamma_k(Y)\approx-2.4959\cdot10^{-54}$, $v^{\mathsf T}\Gamma_k(Y)v\approx-1.6257\cdot10^{-42}$, the strict maximum of piece $k$ at $Q^3(X_0)$, the positive definite gradient at the neighbouring coupling, and $KX_0=0$ with a positive definite $5\times5$ complement. The floating-point scans and the symbolic limit of Section 3 were not rerun.
