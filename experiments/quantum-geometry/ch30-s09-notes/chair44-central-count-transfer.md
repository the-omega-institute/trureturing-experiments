# Undecided Chair44 histories sorted by their central count

This note supports the two paragraphs of Section 30.9.3 of *Geometric Intuition for Quantum Computing* that begin "Undecided prefixes of equal length can have different lattice indices" and "With the lattice index fixed, the number of frames read also has a testable distribution".

## 1. Setting

$L$ is the set of the 168 labels $(G,c)$: one of the 24 proper cube rotations $G$ and one of the seven cells $c\in\lbrace0,1\rbrace^3\setminus\lbrace(1,1,1)\rbrace$ of a chair. For $d\in\lbrace0,1\rbrace^3$ the section constructs a map $f_d:L\to L$. It sends the label of a coarse cell to the label of its child cell at offset $d$. The construction uses the eight child poses of Table 1 in I. Tsiokos, *arXiv:2609.19214v1* (2026). The program contains this table and rebuilds the maps. The table was compared with the author's certificate file `candidate_certificate.json` of the repository `ioannist/six-birds-tiles` at revision `d90313a717994936f254990f88d2624bbcce5bcd` (SHA-256 `44e9b3f6048497de02d1be72d0c80ddc94aaaf235382138c7468ffdbc5de5ff2`).

An address with the low digits $d_0,d_1,\dots,d_{k-1}$ leaves the candidate set $f_{d_0}f_{d_1}\cdots f_{d_{k-1}}(L)$. A frame reads two digits $u,v$. A history of $h$ frames is *undecided* if its candidate set has at least two elements. The empty history is undecided. The *central count* of a frame is $u\cdot v\in\lbrace0,1,2,3\rbrace$, and $k(w)$ is the sum over the frames of the history $w$. The weight of $w$ is $64^{-h}$. Let $a_k$ be the total weight of the undecided histories with $k(w)=k$ and

$$
C(z)=\sum_{k\ge0}a_kz^k .
$$

Reversing the digit string of a history is a bijection of the histories of $h$ frames. It turns the frame $(u,v)$ into $(v,u)$ and keeps the central count. So one may enumerate candidate sets by applying each new map from the left.

## 2. Seven classes

Starting from $L$, two maps per frame lead to 37 candidate sets with at least two elements. Merge sets whose numbers of transitions into each class agree for every central count. The coarsest partition of this kind has seven classes. In the table the entry in row $i$ and column $j$ is $M_{ij}(z)=\sum_kn_kz^k$, where $n_k$ is the number of frames with central count $k$ that lead from class $i$ to class $j$. Class 0 contains only $L$.

| | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0 | $3+z^3$ | $9+9z$ | $3+12z+3z^2$ | 6 | $6+3z+3z^2$ | $3z+3z^2$ |
| 1 | 0 | $3+z^3$ | $6+3z$ | $6+3z^2$ | 0 | 0 | 0 |
| 2 | 0 | 0 | $z^2$ | 0 | 0 | 0 | 0 |
| 3 | 0 | 0 | 0 | $z$ | 0 | 0 | 0 |
| 4 | 0 | 0 | 0 | 0 | $z^3$ | 0 | 0 |
| 5 | 0 | 0 | $4+2z$ | $2+4z$ | 3 | $2+z+z^2$ | $1+z+z^2$ |
| 6 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |

Let $F_i$ be the generating function of the histories that start in class $i$. Then $F_i=1+\frac1{64}\sum_jM_{ij}F_j$ and $C=F_0$. Apart from the diagonal the classes can be ordered so that transitions go only one way. So the system is solved by substitution, and $C$ is a rational function.

**Claim 1.** In lowest terms the denominator of $C$ is, up to a constant,

$$
(61-z^3)(64-z^3)(62-z-z^2)(64-z)(64-z^2),
$$

and $C(1)=221/105$.

The program solves the system with exact polynomials and removes the common factor. The value $C(1)$ is the mean number of frames that the section finds in another way.

All roots of the denominator are simple. The factors have the roots $61^{1/3}\approx3.94$ in modulus, then 4, then $R=(\sqrt{249}-1)/2\approx7.39$ and $-(\sqrt{249}+1)/2\approx-8.39$, then 64, then $\pm8$. No two factors share a root.

**Claim 2.** For $r=0,1,2$ and $j\to\infty$, $a_{3j+r}=A_r61^{-j}+B_r64^{-j}+O(R^{-(3j+r)})$ with

$$
(A_0,A_1,A_2)=\frac{(615938821952,\,24625238208,\,23649091008)}{459047197961},\qquad(B_0,B_1,B_2)=\Bigl(\frac{333}{3136},\frac1{196},\frac1{392}\Bigr).
$$

*Proof.* Partial fractions give

$$
C(z)=\frac{A_0+A_1z+A_2z^2}{1-z^3/61}+\frac{B_0+B_1z+B_2z^2}{1-z^3/64}+E(z),
$$

where the poles of $E$ are simple and have modulus at least $R$, with one pole on the circle of radius $R$. The numerators are determined modulo $z^3-61$ and $z^3-64$ and are computed by the program. The two fractions expand into geometric series in $z^3$. The coefficients of $E$ are $O(R^{-k})$. $\square$

**Poles in the variable $s$.** Put $z=2^{-s}$. The nearest poles $z^3=61$ give $s=-\frac13\log_261+\frac{2\pi i\ell}{3\log2}$ for integers $\ell$. The rightmost real singularity is $-\frac13\log_261$, and neighbouring poles on that line are $2\pi/(3\log2)$ apart.

## 3. The number of frames at a fixed central count

Fix $r$. Among the undecided histories with central count $k=3j+r$ choose one with probability proportional to its weight. Let $H$ be its number of frames.

**Claim 3.** As $j\to\infty$, $\mathbb EH=\frac{64}{61}j+O(1)$, $\operatorname{Var}H=\frac{192}{3721}j+O(1)$, and $(H-\frac{64}{61}j)/\sqrt{192j/3721}$ converges in law to the standard normal distribution.

*Proof.* Give each frame a further factor $y$ and put $b=y/64$. The generating functions satisfy $F_i=1+b\sum_jM_{ij}F_j$. Let $y$ be complex and close to 1. The diagonal entries give the factors

$$
1-b(3+z^3),\quad1-bz^3,\quad1-b(2+z+z^2),\quad1-bz,\quad1-bz^2,\quad1-b .
$$

The zeros in $z$ of the first factor satisfy $z^3=S(y)$ with $S(y)=(64-3y)/y$, so $S(1)=61$. At $y=1$ the zeros of all other factors have modulus at least 4. Fix $\varrho$ with $61^{1/3}<\varrho<4$. For $y$ in a small closed disc around 1, the zeros of the first factor stay inside $\lvert z\rvert<\varrho$, and those of the others stay outside with a positive distance.

Only class 1 carries the first factor. Rows 2 and 3 give $F_2=1/(1-bz^2)$ and $F_3=1/(1-bz)$, so

$$
F_1=\frac{1+b\bigl[(6+3z)F_2+(6+3z^2)F_3\bigr]}{1-b(3+z^3)},\qquad1-b(3+z^3)=(1-3b)\Bigl(1-\frac{z^3}{S(y)}\Bigr).
$$

Class 1 is entered from class 0 only, with the factor $b(3+z^3)$. This factor equals 1 when $z^3=S(y)$. The part of $C(z,y)$ with poles at $z^3=S(y)$ is therefore $(A_0(y)+A_1(y)z+A_2(y)z^2)/(1-z^3/S(y))$, where, modulo $z^3-S(y)$,

$$
A_0(y)+A_1(y)z+A_2(y)z^2=\frac1{64-3y}\Bigl[64+\frac{y(6+3z)}{1-yz^2/64}+\frac{y(6+3z^2)}{1-yz/64}\Bigr].
$$

The $A_r(y)$ are analytic near $y=1$, and $A_r(1)=A_r>0$. The rest of $C(z,y)$ is analytic for $\lvert z\rvert\le\varrho$ and bounded uniformly in $y$. By Cauchy's estimate, uniformly for $y$ in the disc,

$$
[z^{3j+r}]C(z,y)=A_r(y)S(y)^{-j}+O(\varrho^{-3j}).
$$

Dividing by the value at $y=1$ gives, on a smaller disc and for some $\eta<1$,

$$
\mathbb E\,y^H=\frac{A_r(y)}{A_r(1)}\Bigl(\frac{61y}{64-3y}\Bigr)^j\bigl(1+O(\eta^j)\bigr).
$$

The error term is analytic in $y$ and uniformly small. So it may be differentiated at $y=1$ after shrinking the disc once more. Put $g(t)=\log\frac{61e^t}{64-3e^t}$. Then

$$
g'(t)=\frac{64}{64-3e^t},\quad g'(0)=\frac{64}{61},\qquad g''(t)=\frac{192e^t}{(64-3e^t)^2},\quad g''(0)=\frac{192}{3721}.
$$

The logarithm of $\mathbb Ee^{tH}$ is $jg(t)+O(1)$ with derivatives $jg'(0)+O(1)$ and $jg''(0)+O(1)$ at 0. These are the mean and the variance. With $t=iu/\sqrt{192j/3721}$ the third-order term is $O(j^{-1/2})$. The characteristic function of the normalized variable tends to $e^{-u^2/2}$. Lévy's continuity theorem gives the limit law. $\square$

## 4. Checks

`python3 experiments/quantum-geometry/ch30-s09-notes/chair44-central-count-transfer.py` rebuilds the maps from the eight child poses and enumerates the 37 sets and the seven classes. It solves the system exactly and compares the weights $a_k$ for $k<330$ with Claim 2. It also computes the mean and the variance of $H$ at $j=499,500$ with 60 decimal digits.

First posted as three discussion comments on the book repository.
