# How spread out a real state can be in two Fourier-dual bases

A unit vector on $N$ cells has a list of $N$ probabilities, and its Fourier transform has another one. The purity of a list is the sum of its squares. It is $1$ if all weight sits in one place and $1/N$ if the weight is spread evenly. How large and how small can the sum of the two purities be? The largest value is $1+1/N$, and this note determines all vectors that reach it, for every finite abelian group. The smallest value $2/N$ needs a vector that is flat on both sides. With real amplitudes on $2^n$ cells such a vector exists only for even $n$. On eight cells the real minimum is $(9-3\sqrt2)/14$. A short sum of squares proves this and shows that exactly 64 lines reach it. For the other odd $n$ the note gives upper and lower bounds.

## 1. The question

[Section 38.19.3](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s19-observer-relative-time-rational-entropy-and-dual-relativity.md) of *Geometric Intuition for Quantum Computing* lets two observers read the same state $\psi\in\mathbb R^8$. The first uses the standard basis, the second the basis of the $8\times8$ Hadamard matrix $H$ with entries $(-1)^{u\cdot x}$. Let $\lVert\psi\rVert=1$ and write the density matrix $\psi\psi^\dagger$ (a column times its conjugate transpose) in the basis of one observer. Reading with strength $\eta$ multiplies its off-diagonal entries by $1-\eta$. The entropy $S$ of the reading, $S_1$ for the first and $S_2$ for the second observer, is $1$ minus the trace of the square of the resulting matrix. If $P$ is the sum of the squared diagonal entries, then the off-diagonal entries have squares that sum to $1-P$, so

$$
S=1-\bigl(P+(1-\eta)^2(1-P)\bigr)=\eta(2-\eta)(1-P).
$$

The two observers can disagree completely. For the first basis vector they read $0$ and $7/8$ at $\eta=1$, and for the uniform vector $7/8$ and $0$. The section shows that at $\eta=1$ the two readings always add up to at least $7/8$, with equality only for the vectors of the two bases. At the other end it reports $\frac{19+3\sqrt2}{14}\approx1.66019$ as the maximum over real amplitudes. It verifies this by a computation over finitely many sign classes and names one state that attains it. The vectors in the table are given up to a scalar factor.

| state on eight cells | $S_1$ | $S_2$ | $S_1+S_2$ at $\eta=1$ |
| --- | ---: | ---: | ---: |
| $(1,0,0,0,0,0,0,0)$ | 0 | 7/8 | 0.875 |
| $(1,1,1,1,1,1,1,1)$ | 7/8 | 0 | 0.875 |
| $(1,1,1,1,1,1,-1,-1)$ | 7/8 | 3/4 | 1.625 |
| $(1-2\sqrt2,1,1,1,1,1,1,1)$ | $\frac{19+3\sqrt2}{28}$ | $\frac{19+3\sqrt2}{28}$ | 1.66019 |
| $(1,\mathrm i)\otimes(1,\mathrm i)\otimes(1,\mathrm i)$ | 7/8 | 7/8 | 1.75 |

Three questions remain. Is there a proof of the maximum that can be read, and which states attain it? What happens for other groups than $\mathbb Z_2^3$? And what is the maximum over real states on $2^n$ cells?

## 2. Definitions and results

**Purities.** Let $G$ be a finite abelian group of order $N$, written additively, and $\widehat G$ the group of its characters $\chi\colon G\to U(1)$. For $\psi\in\mathbb C^G$ the Fourier transform is $\hat\psi(\chi)=N^{-1/2}\sum_x\psi(x)\overline{\chi(x)}$. It preserves the norm $\lVert\psi\rVert^2=\sum_x\lvert\psi(x)\rvert^2$. For $\psi\ne0$ put

$$
P(\psi)=\frac{\sum_x\lvert\psi(x)\rvert^4}{\lVert\psi\rVert^4},\qquad
\widehat P(\psi)=\frac{\sum_\chi\lvert\hat\psi(\chi)\rvert^4}{\lVert\psi\rVert^4},\qquad
f(\psi)=P(\psi)+\widehat P(\psi).
$$

Multiplying $\psi$ by a nonzero number changes none of these.

**The case $\mathbb Z_2^n$.** Let $d=2^n$. The characters are $\chi_u(x)=(-1)^{u\cdot x}$ with $u\in\mathbb F_2^n$, and $\hat\psi=H\psi/\sqrt d$. If $\psi$ is real, so is $\hat\psi$. In section 1, $S_1+S_2=\eta(2-\eta)(2-f(\psi))$. Let

$$
m(n)=\min\lbrace f(\psi):\psi\in\mathbb R^d,\ \psi\ne0\rbrace .
$$

The minimum exists because $f$ is continuous on the unit sphere. For $c,u\in\mathbb F_2^n$ define

$$
(X^c\psi)(x)=\psi(x+c),\qquad(Z^u\psi)(x)=(-1)^{u\cdot x}\psi(x).
$$

The transform of $X^c\psi$ at $v$ is $(-1)^{v\cdot c}\hat\psi(v)$, and the transform of $Z^u\psi$ at $v$ is $\hat\psi(v+u)$. So $X^c$ and $Z^u$ preserve $P$ and $\widehat P$. The transform applied twice is the identity, so $f(\hat\psi)=f(\psi)$.

**Matrices.** For a Hermitian matrix $\rho=(\rho_{x,y})_{x,y\in G}$ let $\hat\rho=U\rho U^\dagger$, where $U$ is the matrix of the Fourier transform and $\dagger$ denotes the conjugate transpose. Put $P(\rho)=\sum_x\rho_{x,x}^2$ and $\widehat P(\rho)=\sum_\chi\hat\rho_{\chi,\chi}^2$. If $\psi$ is a unit vector and $\rho=\psi\psi^\dagger$, that is $\rho_{x,y}=\psi(x)\overline{\psi(y)}$, then $P(\rho)=P(\psi)$, $\widehat P(\rho)=\widehat P(\psi)$ and $\mathrm{tr}(\rho^2)=1$. A density matrix is a positive semidefinite $\rho$ with trace $1$.

**Theorem 1.** Let $G$ be a finite abelian group of order $N$ and $\rho$ a Hermitian matrix on $\mathbb C^G$ with trace $1$, for example a density matrix. Then

$$
P(\rho)+\widehat P(\rho)\le\mathrm{tr}(\rho^2)+\frac1N .
$$

Equality holds exactly when $\rho_{x,y}$ depends only on $x-y$ for all $x\ne y$. In particular $f(\psi)\le1+\frac1N$ for every $\psi\ne0$ in $\mathbb C^G$.

- For $N\ge3$ equality $f(\psi)=1+\frac1N$ holds exactly for the nonzero multiples of the delta functions and of the characters.
- For $N=2$ equality holds exactly for the nonzero complex multiples of real vectors.
- For $N=1$ equality always holds.

**Theorem 2.** For every $\psi\ne0$ in $\mathbb C^G$, $f(\psi)\ge\frac2N$, with equality exactly when $\lvert\psi\rvert$ and $\lvert\hat\psi\rvert$ are both constant. A real $\psi$ attains the bound exactly when it is a nonzero multiple of a function $s\colon G\to\lbrace1,-1\rbrace$ for which $\lvert\hat s\rvert$ is constant. On $\mathbb Z_2^n$ such functions exist if and only if $n$ is even. So $2^nm(n)=2$ for even $n$. For $n=1$ every nonzero real vector has $f=\frac32$.

On $\mathbb Z_2^n$ the functions $s$ of Theorem 2 are called *bent*.

**Theorem 3.** Let $n=3$ and $m=\frac{9-3\sqrt2}{14}$. For $\psi\in\mathbb R^8$ let

$$
F(\psi)=\sum_x\psi_x^4+\sum_u\hat\psi_u^4-m\lVert\psi\rVert^4,\qquad \alpha=\frac98-m=\frac{27+12\sqrt2}{56}.
$$

(a) There are 56 explicit cubic forms $B_{c,z}$, indexed by the ordered pairs $c\ne z$ in $\mathbb F_2^3$ and defined in section 5, such that, as an identity of polynomials,

$$
\lVert\psi\rVert^2F(\psi)=\frac{\lVert\nabla F(\psi)\rVert^2}{16\alpha}+\frac{2\sqrt2-1}2\sum_{c\ne z}B_{c,z}(\psi)^2 .
$$

(b) Hence $f(\psi)\ge m$ for every real $\psi\ne0$, and $m(3)=m$. Equality holds exactly for the vectors $\lambda X^cZ^u\psi^\ast$ with $\lambda\in\mathbb R$, $\lambda\ne0$ and $c,u\in\mathbb F_2^3$, where

$$
\psi^\ast=(-b,a,a,a,a,a,a,a),\qquad a=\sqrt{\frac{4+\sqrt2}{56}},\qquad b=\sqrt{\frac{4-\sqrt2}8}=(2\sqrt2-1)a .
$$

These are 128 unit vectors on 64 lines. Moreover $\hat\psi^\ast=-\psi^\ast$.

(c) For every real unit vector, $f(\psi)-m\ge\lVert\nabla F(\psi)\rVert^2/(16\alpha)$.

(d) $F$ is not a sum of squares of quadratic forms.

By (d) the factor $\lVert\psi\rVert^2$ in (a) cannot simply be left out.

**Corollary 4.** Let $n=3$ and $0 < \eta < 2$.

- Over real states the maximum of $S_1+S_2$ is $\eta(2-\eta)\frac{19+3\sqrt2}{14}$. It is attained exactly on the 64 lines of Theorem 3.
- Over states that are multiples of a vector with rational coordinates the supremum is the same number, and it is not attained.
- Over complex states the maximum is $\frac74\eta(2-\eta)$. It is attained exactly by the states with constant modulus in both bases, for example $(1,\mathrm i)^{\otimes3}$. The minimum is $\frac78\eta(2-\eta)$, attained exactly by the multiples of the 16 vectors of the two bases.

**Theorem 5.** Let $n\ge3$ be odd, $d=2^n$ and $s=\sqrt d$.

(a) For $\rho\in\lbrace0,2\rbrace$ let $W_\rho$ be the largest integer below $s$ that is congruent to $\rho$ modulo $4$. Then

$$
d\,m(n)\ge2+\delta_n,\qquad
\delta_n=\min_{\rho\in\lbrace0,2\rbrace}\frac{(s-W_\rho)(W_\rho+4-s)}{s\,(2W_\rho+4)},\qquad
\delta_n\ge\frac2{d(\sqrt d+2)} .
$$

(b) $2^nm(n)$ does not increase along the odd numbers $n$. It satisfies

$$
2^{2k+1}m(2k+1)\le\frac{3\cdot2^k}{2^k+\lfloor2^k/3\rfloor}\quad(k\ge0),
$$

in particular $m(5)\le\frac3{40}$. The right-hand side tends to $\frac94$. Moreover $2^7m(7)\le2.22989$ and $2^nm(n)\le2.22092$ for all odd $n\ge9$.

| $n$ | lower bound for $2^nm(n)$ | upper bound for $2^nm(n)$ |
| ---: | ---: | ---: |
| 1 | 3 | 3 |
| 3 | $\frac{36-12\sqrt2}7=2.71849\ldots$ | $\frac{36-12\sqrt2}7$ |
| 5 | 2.027728 | 2.4 |
| 7 | 2.010050 | 2.22989 |
| 9 | 2.001948 | 2.22092 |
| 11 | 2.000609 | 2.22092 |
| even | 2 | 2 |

**What is open.** The value $m(n)$ is not known here for any odd $n\ge5$. Numerical minimisation suggests $m(5)=\frac3{40}$: the program runs 30 descents, and two larger searches with 3000 and 1077 random starts, which are not included here, also found nothing smaller. This is evidence, not a proof. Along the odd $n$ the numbers $2^nm(n)$ have a limit between $2$ and $2.22092$. It is open whether the limit is $2$.

## 3. The upper bound for every group

Let $\rho$ be Hermitian with trace $1$. For $t\in G$ put $A(t)=\sum_x\rho_{x+t,x}$. Then $A(0)=1$. For $\rho=\psi\psi^\dagger$ the number $A(t)=\sum_x\psi(x+t)\overline{\psi(x)}$ is an autocorrelation of $\psi$.

**Lemma 1.** $\widehat P(\rho)=\frac1N\sum_{t\in G}\lvert A(t)\rvert^2$.

*Proof.* By definition $\hat\rho_{\chi,\chi}=\frac1N\sum_{x,y}\overline{\chi(x)}\rho_{x,y}\chi(y)$. With $x=y+t$ this is $\frac1N\sum_tA(t)\overline{\chi(t)}$. It is a real number because $\hat\rho$ is Hermitian. Square its modulus and sum over $\chi$. Since $\sum_\chi\chi(g)$ is $N$ for $g=0$ and $0$ otherwise, $\sum_\chi\hat\rho_{\chi,\chi}^2=\frac1{N^2}\cdot N\sum_t\lvert A(t)\rvert^2$. ∎

*Proof of the inequality in Theorem 1.* Let $t\ne0$. The Cauchy–Schwarz inequality for the vector $(\rho_{x+t,x})_x$ and the all-ones vector gives

$$
\lvert A(t)\rvert^2\le N\sum_x\lvert\rho_{x+t,x}\rvert^2 . \tag{1}
$$

As $t$ runs over the nonzero elements and $x$ over $G$, the pair $(x+t,x)$ runs over all ordered pairs of different elements. Since $\mathrm{tr}(\rho^2)=\sum_{x,y}\lvert\rho_{x,y}\rvert^2$,

$$
\sum_{t\ne0}\lvert A(t)\rvert^2\le N\sum_{x\ne y}\lvert\rho_{x,y}\rvert^2=N\bigl(\mathrm{tr}(\rho^2)-P(\rho)\bigr).
$$

By Lemma 1, $\widehat P(\rho)\le\frac1N\bigl(1+N(\mathrm{tr}(\rho^2)-P(\rho))\bigr)=\mathrm{tr}(\rho^2)+\frac1N-P(\rho)$. ∎

*Proof of the equality cases.* Equality holds if and only if (1) is an equality for every $t\ne0$. This means that $\rho_{x+t,x}$ does not depend on $x$, which is the condition of the theorem. Now let $\rho=\psi\psi^\dagger$ with $\lVert\psi\rVert=1$. The condition says that for every $t\ne0$ there is a number $g(t)$ with

$$
\psi(x+t)\overline{\psi(x)}=g(t)\qquad\text{for all }x\in G. \tag{2}
$$

For $N=1$ there is no condition. For $N=2$ and $G=\lbrace0,1\rbrace$ condition (2) says $\psi(1)\overline{\psi(0)}=\psi(0)\overline{\psi(1)}$. So $\psi(1)\overline{\psi(0)}$ is real, which holds exactly when $\psi$ is a complex multiple of a real vector.

Let $N\ge3$. For a multiple of a delta function the left side of (2) is $0$. For $\psi=\lambda\chi$ it is $\lvert\lambda\rvert^2\chi(t)$. So these vectors satisfy (2). Conversely, let (2) hold and suppose that $\psi$ is not a multiple of a delta function.

1. *$\psi$ has no zero.* There are $a\ne b$ with $\psi(a)\ne0$ and $\psi(b)\ne0$. For $t=a-b$ we get $g(t)=\psi(a)\overline{\psi(b)}\ne0$, and (2) gives $\psi(x)\ne0$ for all $x$.
2. *$\lvert\psi\rvert$ is constant.* Since $N\ge3$ there are different nonzero elements $u,v$. By (2), for every $x$,
   $$
   \lvert\psi(x+u)\psi(x)\rvert=\lvert g(u)\rvert,\quad\lvert\psi(x+v)\psi(x)\rvert=\lvert g(v)\rvert,\quad\lvert\psi(x+u)\psi(x+v)\rvert=\lvert g(u-v)\rvert .
   $$
   Multiply the first two and divide by the third. This gives $\lvert\psi(x)\rvert^2=\lvert g(u)g(v)/g(u-v)\rvert$, which does not depend on $x$.
3. *The phases form a character.* Let $\chi(x)=\psi(x)/\psi(0)$. It has modulus $1$ and $\chi(0)=1$. For $t\ne0$ the quotient $\chi(x+t)/\chi(x)=\psi(x+t)\overline{\psi(x)}/\lvert\psi(x)\rvert^2$ does not depend on $x$ by (2) and step 2. At $x=0$ it is $\chi(t)$. So $\chi(x+t)=\chi(x)\chi(t)$, and $\psi=\psi(0)\chi$. ∎

*Remark.* The inequality is also Bessel's inequality: the diagonal parts of $\rho-\frac1NI$ in the two bases are orthogonal to each other. The book argues in this way. Equality then means that $\rho-\frac1NI$ is the sum of these two parts, which is another form of the condition in Theorem 1.

## 4. The lower bound $2/N$

*Proof of Theorem 2.* By the Cauchy–Schwarz inequality $\sum_x\lvert\psi(x)\rvert^4\ge\frac1N\lVert\psi\rVert^4$, with equality exactly when $\lvert\psi\rvert$ is constant. The same holds for $\hat\psi$. So $f\ge\frac2N$, with equality exactly when both moduli are constant. A real vector of constant modulus is $\lambda s$ with $s$ of values $\pm1$.

Let $G=\mathbb Z_2^n$ and let $s$ have values $\pm1$ and $\lvert\hat s\rvert$ constant. The numbers $W(u)=\sum_xs(x)(-1)^{u\cdot x}=\sqrt d\thinspace \hat s(u)$ are integers. Since $\sum_u\hat s(u)^2=d$, constancy gives $\hat s(u)^2=1$ and $W(u)^2=2^n$. So $n$ is even. Conversely, let $n=2k$ and $s(x,y)=(-1)^{x\cdot y}$ with $x,y\in\mathbb F_2^k$. Summing first over $y$ gives $W(u,v)=2^k(-1)^{u\cdot v}$.

For $n=1$ and $\psi=(x,y)$ we have $x^4+y^4+\frac14\bigl((x+y)^4+(x-y)^4\bigr)=\frac32(x^2+y^2)^2$. ∎

## 5. Eight cells: the sum of squares

Identify $\mathbb F_2^3$ with $\lbrace0,\dots,7\rbrace$, so that addition is the bitwise exclusive or. A *plane* is a set of four different points with sum $0$. There are 14 planes. They are the cosets of the seven subgroups of order $4$. A *line* is a set $\ell$ of three different nonzero points with sum $0$. The seven lines are the subgroups of order $4$ without the point $0$. Two different points $c,z$ lie in exactly three planes $\pi$, and a point lies in seven planes. For a set $T$ of points write $\psi^T=\prod_{x\in T}\psi_x$.

**Lemma 2.** As polynomials on $\mathbb R^8$,

$$
\sum_x\psi_x^4+\sum_u\hat\psi_u^4=\frac98\sum_x\psi_x^4+\frac34\sum_{x < y}\psi_x^2\psi_y^2+3\sum_\pi\psi^\pi .
$$

*Proof.* Expanding the fourth power and summing over $u$ gives

$$
\sum_u\hat\psi_u^4=\frac1{64}\sum_u\Bigl(\sum_x(-1)^{u\cdot x}\psi_x\Bigr)^4=\frac18\sum_{x_1+x_2+x_3+x_4=0}\psi_{x_1}\psi_{x_2}\psi_{x_3}\psi_{x_4}.
$$

The quadruples with sum $0$ are of three kinds: all four entries equal; two different points, each twice, in $6$ orders; the four points of a plane in $24$ orders. If exactly three entries are equal, or exactly two are equal and the other two are different, the sum is a sum of two different points and is not $0$. ∎

With $\beta=\frac34-2m=\frac{12\sqrt2-15}{28}$ we get

$$
F=\alpha\sum_x\psi_x^4+\beta\sum_{x < y}\psi_x^2\psi_y^2+3\sum_\pi\psi^\pi, \tag{3}
$$

$$
\frac{\partial F}{\partial\psi_c}=4\alpha\psi_c^3+2\beta\psi_c\sum_{z\ne c}\psi_z^2+3\sum_{\pi\ni c}\psi^{\pi\setminus c}. \tag{4}
$$

**The cubic forms.** For $c\ne z$ let

$$
S_{c,z}=\sum_{\pi\ni c,z}\psi^{\pi\setminus\lbrace c,z\rbrace},\qquad
E_{c,z}=\psi_c\psi_z^2+(\sqrt2-1)\,\psi_zS_{c,z},\qquad
B_{c,z}=E_{c,z}-\frac17\sum_{z'\ne c}E_{c,z'} .
$$

Here $S_{c,z}$ is a sum of three products of two variables, and $S_{c,z}=S_{z,c}$. Let $q_c=\frac1{4\alpha}\frac{\partial F}{\partial\psi_c}$. From (4),

$$
q_c=\psi_c^3+\kappa_1\psi_c\sum_{z\ne c}\psi_z^2+\kappa_2\sum_{\pi\ni c}\psi^{\pi\setminus c},\qquad
\kappa_1=\frac\beta{2\alpha}=\frac{8\sqrt2-11}7,\quad\kappa_2=\frac3{4\alpha}=\frac{18-8\sqrt2}7 .
$$

So the identity of Theorem 3(a) is

$$
\lVert\psi\rVert^2F=w_1\sum_cq_c^2+w_2\sum_{c\ne z}B_{c,z}^2,\qquad w_1=\alpha,\quad w_2=\frac{2\sqrt2-1}2 . \tag{5}
$$

*Proof of (5).* Both sides are forms of degree 6. The proof compares their coefficients. For each $c$ there are 15 cubic monomials to consider:

$$
O_c=\psi_c^3,\qquad Q_{c,y}=\psi_{c+y}^2\psi_c\ (y\ne0),\qquad L_{c,\ell}=\psi^{c+\ell}\ (\ell\text{ a line}).
$$

The planes that contain $c$ are the sets $\lbrace c\rbrace\cup(c+\ell)$. The planes that contain $c$ and $c+y$ are those with $y\in\ell$. Hence $\psi_{c+y}S_{c,c+y}=\sum_{\ell\ni y}L_{c,\ell}$. With $\lambda=\sqrt2-1$ this gives

- $q_c=O_c+\kappa_1\sum_yQ_{c,y}+\kappa_2\sum_\ell L_{c,\ell}$,
- $B_{c,c+y}=\sum_{y'}\bigl([y'=y]-\frac17\bigr)Q_{c,y'}+\lambda\sum_\ell\bigl([y\in\ell]-\frac37\bigr)L_{c,\ell}$,

where a bracket is $1$ if the condition holds and $0$ otherwise. In the second formula $\frac37$ appears because each line has three points.

*The Gram matrix.* For fixed $c$ sum the squares over $y$. A point lies on three lines, a line has three points, and two different lines have exactly one common point. So

$$
\sum_y\Bigl([y'=y]-\frac17\Bigr)\Bigl([y''=y]-\frac17\Bigr)=[y'=y'']-\frac17,
$$

$$
\sum_y\Bigl([y\in\ell]-\frac37\Bigr)\Bigl([y\in\ell']-\frac37\Bigr)=\lvert\ell\cap\ell'\rvert-\frac97,\qquad
\sum_y\Bigl([y'=y]-\frac17\Bigr)\Bigl([y\in\ell]-\frac37\Bigr)=[y'\in\ell]-\frac37 .
$$

Therefore $w_1q_c^2+w_2\sum_yB_{c,c+y}^2$ is a quadratic form in the 15 monomials. The coefficients of its symmetric matrix are the same for all $c$:

| entry | formula | value |
| --- | --- | --- |
| $A_1$: $O,O$ | $w_1$ | $\frac{27+12\sqrt2}{56}$ |
| $A_2$: $O,Q_y$ | $w_1\kappa_1$ | $\frac{12\sqrt2-15}{56}$ |
| $A_3$: $O,L_\ell$ | $w_1\kappa_2$ | $\frac34$ |
| $A_4$: $Q_y,Q_y$ | $w_1\kappa_1^2+\frac67w_2$ | $\frac{27+12\sqrt2}{56}$ |
| $A_5$: $Q_y,Q_{y'}$ with $y\ne y'$ | $w_1\kappa_1^2-\frac17w_2$ | $\frac{55-44\sqrt2}{56}$ |
| $A_6$: $L_\ell,L_\ell$ | $w_1\kappa_2^2+\frac{12}7w_2\lambda^2$ | $\frac{12\sqrt2-15}2$ |
| $A_7$: $L_\ell,L_{\ell'}$ with $\ell\ne\ell'$ | $w_1\kappa_2^2-\frac27w_2\lambda^2$ | $\frac{7-4\sqrt2}2$ |
| $A_8$: $Q_y,L_\ell$ with $y\in\ell$ | $w_1\kappa_1\kappa_2+\frac47w_2\lambda$ | $\frac14$ |
| $A_9$: $Q_y,L_\ell$ with $y\notin\ell$ | $w_1\kappa_1\kappa_2-\frac37w_2\lambda$ | $\frac{6\sqrt2-9}4$ |

The values follow from $w_1\kappa_1=\frac\beta2$, $w_1\kappa_2=\frac34$, $w_2\lambda=\frac{5-3\sqrt2}2$ and $w_2\lambda^2=\frac{8\sqrt2-11}2$.

*Which monomials occur.* For a monomial consider the set of the variables with odd exponent. For $O_c$ and $Q_{c,y}$ it is $\lbrace c\rbrace$, for $L_{c,\ell}$ it is $c+\ell$, and in each case the sum of its points is $c$. So for a product of two of the 15 monomials with the same $c$ the sum is $0$. On the left side of (5) the sets are empty or planes by (3), and the sum is again $0$. In a monomial of degree 6 the set has an even number of elements. It does not have two, because two different points do not have sum $0$. It does not have six, because the sum of all eight points is $0$ and the two missing points would have sum $0$. So it is empty or a plane. This leaves five types of monomials. In each type we count the ordered pairs of factors, for all $c$ together. The letters $x,y,z,w$ and $v$ denote different points.

1. $\psi_x^6$. Right: $O_xO_x$, giving $A_1$. Left: $\alpha$.
2. $\psi_x^4\psi_y^2$. Right: $O_x$ with $Q_{x,x+y}$ in two orders, and $Q_{y,x+y}$ with itself, giving $2A_2+A_4$. Left: $\alpha+\beta$.
3. $\psi_x^2\psi_y^2\psi_z^2$. Right: for each $c$ among $x,y,z$ the two different $Q_{c,\cdot}$ in two orders, and $L_{c,\ell}$ with itself for the single point $c=x+y+z$, giving $6A_5+A_6$. Left: $3\beta$.
4. $\psi_x^3\psi_y\psi_z\psi_w$ with $\pi=\lbrace x,y,z,w\rbrace$ a plane. Right: $O_x$ with $L_{x,\ell}$ for $x+\ell=\lbrace y,z,w\rbrace$ in two orders, and for each $c$ among $y,z,w$ the monomial $Q_{c,c+x}$ with $L_{c,\ell}$ for $c+\ell=\pi\setminus c$ in two orders. Here $c+x\in\ell$. This gives $2A_3+6A_8$. Left: $3$.
5. $\psi_v^2\psi^\pi$ with $\pi$ a plane and $v\notin\pi$. Right, first kind: for each of the four $c\in\pi$ the monomial $Q_{c,c+v}$ with $L_{c,\ell}$ for $c+\ell=\pi\setminus c$ in two orders. Here $c+v\notin\ell$. This gives $8A_9$. Right, second kind: $L_{c,\ell}$ with $L_{c,\ell'}$, $\ell\ne\ell'$. The common point of $\ell$ and $\ell'$ must be $p=c+v$, and the other four points must form $c+\pi$. This set does not contain $0$, so $c\notin\pi$. Hence $c$ is one of the three points different from $v$ in the plane complementary to $\pi$. For each such $c$ the nonzero point $p$ belongs to the subgroup of which $c+\pi$ is a coset, so $c+\pi$ splits into two pairs with sum $p$ in exactly one way. That gives exactly one pair $\lbrace\ell,\ell'\rbrace$ and two orders. This gives $6A_7$. Left: $3$.

No product of two of the 15 monomials is missing. Products $OO$ have exponents $(6)$; $OQ$ and $Q_yQ_y$ have $(4,2)$; $Q_yQ_{y'}$ and $L_\ell L_\ell$ have $(2,2,2)$; $OL$, and $QL$ with $y\in\ell$, have $(3,1,1,1)$; $QL$ with $y\notin\ell$, and $L_\ell L_{\ell'}$, have $(2,1,1,1,1)$. So (5) is equivalent to the five equations

$$
A_1=\alpha,\quad 2A_2+A_4=\alpha+\beta,\quad 6A_5+A_6=3\beta,\quad 2A_3+6A_8=3,\quad 6A_7+8A_9=3 .
$$

With the table, the left sides are $\frac{27+12\sqrt2}{56}$, $\frac{36\sqrt2-3}{56}$, $\frac{72\sqrt2-90}{56}$, $\frac32+\frac32$ and $(21-12\sqrt2)+(12\sqrt2-18)$. These are the right sides. ∎

*Proof of Theorem 3(c) and of the inequality in (b).* The numbers $w_1$ and $w_2$ are positive, so (5) gives $F\ge0$. For a unit vector $F(\psi)=f(\psi)-m$, and (5) gives (c). ∎

## 6. Eight cells: the minimisers

*$\psi^\ast$ attains the bound.* Let $r=2\sqrt2-1$ and $v=\psi^\ast/a=(-r,1,\dots,1)$. Then $r^2=9-4\sqrt2$, so $7a^2+b^2=(16-4\sqrt2)a^2=1$. For $u\ne0$ we have $\sum_{x\ne0}(-1)^{u\cdot x}=-1$, so $(Hv)_u=-r-1=-2\sqrt2$. Also $(Hv)_0=7-r=8-2\sqrt2=2\sqrt2\thinspace r$. Hence $Hv=-\sqrt8\thinspace v$ and $\hat\psi^\ast=-\psi^\ast$. It follows that

$$
f(\psi^\ast)=\frac{2(7+r^4)}{(7+r^2)^2}=\frac{2(120-72\sqrt2)}{(16-4\sqrt2)^2}=\frac{15-9\sqrt2}{18-8\sqrt2}=\frac{9-3\sqrt2}{14}=m .
$$

By section 2 all vectors $X^cZ^u\psi^\ast$ attain it too. The coordinate with the larger absolute value sits at $c$, and the other seven coordinates carry the signs of $\pm\chi_u$. Two different characters agree at four points and differ at four, so on seven points neither $\chi_u=\chi_{u'}$ nor $\chi_u=-\chi_{u'}$ is possible for $u\ne u'$. So the 128 vectors $\pm X^cZ^u\psi^\ast$ are different.

*There are no others.* Let $\psi$ be a unit vector with $f(\psi)=m$. By (5) all $q_c$ and all $B_{c,z}$ vanish at $\psi$. So the right side of (4) is $0$, and $E_{c,z}(\psi)$ has a value $e_c$ that does not depend on $z\ne c$.

*Step 1.* The number $\psi_cE_{c,z}=\psi_c^2\psi_z^2+(\sqrt2-1)\psi_c\psi_zS_{c,z}$ does not change if $c$ and $z$ are exchanged. So $\psi_ce_c=\psi_ze_z$ for all $c\ne z$. Let $K$ be the common value of the $\psi_ce_c$.

*Step 2.* Each plane through $c$ has three further points $z$. So $\sum_{z\ne c}\psi_zS_{c,z}=3\sum_{\pi\ni c}\psi^{\pi\setminus c}$. Sum $E_{c,z}=e_c$ over $z\ne c$ and use $\sum_{z\ne c}\psi_z^2=1-\psi_c^2$:

$$
3\sum_{\pi\ni c}\psi^{\pi\setminus c}=(\sqrt2+1)\bigl(7e_c-\psi_c(1-\psi_c^2)\bigr).
$$

Insert this into (4), which is $0$, and multiply by $\psi_c$. With $t_c=\psi_c^2$ we get

$$
(4\alpha-2\beta+\sqrt2+1)\,t_c^2+(2\beta-\sqrt2-1)\,t_c+7(\sqrt2+1)K=0 .
$$

Here $4\alpha-2\beta=3$ and $2\beta-\sqrt2-1=-\frac{29+2\sqrt2}{14}$. So the eight numbers $t_c$ are roots of one quadratic equation with leading coefficient $4+\sqrt2$. If two different values occur, their sum is

$$
\sigma=\frac{29+2\sqrt2}{14(4+\sqrt2)}=\frac{16-3\sqrt2}{28}\approx0.4199 .
$$

*Step 3.* If all $t_c$ are equal, they are $\frac18$ and $P(\psi)=\frac18$. Otherwise let the larger value $t_+$ occur $j$ times and the smaller value $t_-$ occur $8-j$ times, $1\le j\le7$. Then $t_++t_-=\sigma$ and $jt_++(8-j)t_-=1$, so $j\sigma+(8-2j)t_-=1$. For $j=4$ this would give $4\sigma=1$, which is false. For the other $j$ we find $t_-=\frac{1-j\sigma}{8-2j}$:

| $j$ | 1 | 2 | 3 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $t_-$ | 0.0967 | 0.0400 | −0.1299 | 0.5498 | 0.3799 | 0.3232 |
| $t_+$ | 0.3232 | 0.3799 | 0.5498 | −0.1299 | 0.0400 | 0.0967 |

Since $0\le t_- < t_+$, only $j=1$ and $j=2$ remain. For $j=1$ the values are $t_+=\frac{4-\sqrt2}8=b^2$ and $t_-=\frac{4+\sqrt2}{56}=a^2$. These are the values for $\psi^\ast$, and $\hat\psi^\ast=-\psi^\ast$, so $P(\psi)=\frac m2$. For $j=2$ they are $\frac{34-9\sqrt2}{56}$ and $\frac{3\sqrt2-2}{56}$, and $P(\psi)=\frac{173-81\sqrt2}{196}$. So

$$
P(\psi)\in\Bigl\lbrace\frac18,\ \frac m2,\ \frac{173-81\sqrt2}{196}\Bigr\rbrace,\qquad\text{numerically }0.125,\ 0.1699,\ 0.2982 .
$$

*Step 4.* The vector $\hat\psi$ is also a unit vector with $f(\hat\psi)=m$, so $\widehat P(\psi)$ lies in the same set. The sum of the two purities is $m\approx0.3398$. The six possible sums are $0.25$, $0.2949$, $2\cdot\frac m2=m$, $0.4232$, $0.4681$ and $0.5964$. So $P(\psi)=\widehat P(\psi)=\frac m2$, and both $\psi$ and $\hat\psi$ have $j=1$. Each has one coordinate of absolute value $b$ and seven of absolute value $a$.

*Step 5.* Let $c$ be the place of the large coordinate of $\psi$ and $u$ that of $\hat\psi$. By section 2 the vector $\varphi=Z^uX^c\psi$ and its transform have their large coordinates at $0$. Write $\varphi_0=\varepsilon b$ and $\varphi_x=s_xa$ for $x\ne0$ with signs $\varepsilon,s_x$. For $y\in\mathbb F_2^3$ put $T(y)=\sum_{x\ne0}s_x(-1)^{y\cdot x}$, an integer. Then $\sqrt8\thinspace \hat\varphi(y)=a(\varepsilon r+T(y))$. For $y\ne0$ the left side is $\pm\sqrt8\thinspace a$, so

$$
T(y)=\pm2\sqrt2-\varepsilon(2\sqrt2-1)=\varepsilon+(\pm1-\varepsilon)\,2\sqrt2 .
$$

This is an integer only if it equals $\varepsilon$. On the other hand $\sum_yT(y)=\sum_{x\ne0}s_x\sum_y(-1)^{y\cdot x}=0$, so $T(0)=-7\varepsilon$. Hence $s_x=-\varepsilon$ for all $x\ne0$, and $\varphi=-\varepsilon\psi^\ast$. Since $X^c$ and $Z^u$ are their own inverses, $\psi=-\varepsilon X^cZ^u\psi^\ast$. ∎

*Proof of Theorem 3(d).* Suppose $F=\sum_iq_i^2$ with quadratic forms $q_i$. Then every $q_i$ vanishes at the vectors $X^cZ^u\psi^\ast$. We show that a quadratic form $q(\psi)=\langle\psi,Q\psi\rangle$ with this property is $0$. Since $F$ is not $0$, this is a contradiction.

The transpose of $X^tZ^s$ is $(-1)^{s\cdot t}X^tZ^s$. The 64 matrices $X^tZ^s$ are a basis of the real $8\times8$ matrices, so the symmetric matrix $Q$ is a combination $\sum_{s\cdot t=0}k_{t,s}X^tZ^s$ of the 36 symmetric ones. From $Z^sX^c=(-1)^{s\cdot c}X^cZ^s$ we get

$$
q(X^cZ^u\psi^\ast)=\sum_{s\cdot t=0}(-1)^{s\cdot c+t\cdot u}\,k_{t,s}\,p_{t,s},\qquad p_{t,s}=\langle\psi^\ast,X^tZ^s\psi^\ast\rangle .
$$

If this is $0$ for all $c,u$, then all products $k_{t,s}p_{t,s}$ are $0$, because the characters of $\mathbb F_2^6$ are linearly independent. So it is enough that $p_{t,s}\ne0$ whenever $s\cdot t=0$. We have $p_{t,s}/a^2=\sum_x(-1)^{s\cdot(x+t)}v_xv_{x+t}$ with $v=(-r,1,\dots,1)$. For $t=0$ this is $7+r^2=16-4\sqrt2$ if $s=0$ and $r^2-1=8-4\sqrt2$ if $s\ne0$. For $t\ne0$ compare with the vector of all ones. The terms $x=0$ and $x=t$ both have sign $+1$ and change from $1$ to $-r$. So the sum is $8-2(1+r)=8-4\sqrt2$ if $s=0$ and $-2(1+r)=-4\sqrt2$ if $s\ne0$. None of these numbers is $0$. ∎

*Remark.* The operators $X^cZ^u$ also generate a famous set of 64 lines in $\mathbb C^8$ from a vector of the same shape. The orbit of $(-1+2\mathrm i,1,1,1,1,1,1,1)$ is the set of Hoggar lines, any two of which enclose the same angle. The 64 real lines of Theorem 3 do not have this property: the pairings above have different absolute values, and $p_{t,s}=0$ if $s\cdot t=1$.

*Proof of Corollary 4.* Since $\eta(2-\eta)>0$ and $S_1+S_2=\eta(2-\eta)(2-f)$, the first statement follows from Theorem 3 with $2-m=\frac{19+3\sqrt2}{14}$. By Lemma 2, $f$ takes rational values at rational vectors, while $m$ is irrational. So no rational vector attains $m$. Rational vectors are dense and $f$ is continuous away from $0$, so they come arbitrarily close. For complex vectors $\frac14\le f\le\frac98$, with the equality cases of Theorems 1 and 2. For $\psi=(1,\mathrm i)^{\otimes3}$ all coordinates have modulus $1$, and the transform is the tensor product of three copies of $(1+\mathrm i,1-\mathrm i)/\sqrt2$, whose coordinates also have modulus $1$. So $f(\psi)=\frac14$. ∎

A concrete rational approximation is $[q-2p:q:\dots:q]$, where $p/q$ is a continued fraction convergent of $\sqrt2$.

## 7. Odd $n$: the lower bound

**Lemma 3.** Let $n\ge2$ and let $s$ be a function on $\mathbb F_2^n$ with values $\pm1$. The numbers $W(u)=\sum_xs(x)(-1)^{u\cdot x}$ are even, and they are all congruent modulo $4$.

*Proof.* Let $D=\lbrace x:s(x)=-1\rbrace$ and $D_u=\lbrace x:u\cdot x=1\rbrace$. The sign $s(x)(-1)^{u\cdot x}$ is $-1$ exactly on the symmetric difference of $D$ and $D_u$. So $W(u)=2^n-2\bigl(\lvert D\rvert+\lvert D_u\rvert-2\lvert D\cap D_u\rvert\bigr)$. Since $\lvert D_u\rvert\in\lbrace0,2^{n-1}\rbrace$ is even, $W(u)\equiv2^n-2\lvert D\rvert$ modulo $4$. ∎

*Proof of $d\thinspace m(n)\ge2+\delta_n$.* Let $n\ge3$ be odd and $\psi$ a real unit vector. Put $\varepsilon_1=dP(\psi)-1$ and $\varepsilon_2=d\widehat P(\psi)-1$. Both are nonnegative and $df(\psi)-2=\varepsilon_1+\varepsilon_2$. Write $\mathbb E$ for the average over the $d$ points. The idea is to replace $\psi$ by its signs. If $\varepsilon_1$ is small, little is lost, but the transform of a sign vector cannot be flat.

*Step 1.* Let $a_x=\sqrt d\thinspace \lvert\psi_x\rvert$, let $\tau_x$ be the sign of $\psi_x$, with $\tau_x=1$ if $\psi_x=0$, and let $\varphi=\tau/\sqrt d$. Then $\mathbb Ea^2=1$. Since $\lvert a_x-1\rvert\le\lvert a_x-1\rvert(a_x+1)=\lvert a_x^2-1\rvert$,

$$
\lVert\psi-\varphi\rVert^2=\mathbb E(a-1)^2\le\mathbb E(a^2-1)^2=\mathbb Ea^4-1=\varepsilon_1 .
$$

*Step 2.* Let $b_u=\sqrt d\thinspace \lvert\hat\psi_u\rvert$ and $w_u=\sqrt d\thinspace \lvert\hat\varphi_u\rvert=\lvert W(u)\rvert/\sqrt d$ with $W(u)=\sum_x\tau_x(-1)^{u\cdot x}$. The transform preserves the norm, so $\mathbb E(b-w)^2\le\lVert\hat\psi-\hat\varphi\rVert^2\le\varepsilon_1$. As in step 1, $\mathbb E(b-1)^2\le\varepsilon_2$.

*Step 3.* By the triangle inequality $\sqrt{\mathbb E(w-1)^2}\le\sqrt{\varepsilon_1}+\sqrt{\varepsilon_2}\le\sqrt{2(\varepsilon_1+\varepsilon_2)}$. Since $\mathbb Ew^2=\lVert\varphi\rVert^2=1$,

$$
\varepsilon_1+\varepsilon_2\ge\frac12\mathbb E(w-1)^2=1-\mathbb Ew .
$$

*Step 4.* By Lemma 3 there is a $\rho\in\lbrace0,2\rbrace$ such that all $\lvert W(u)\rvert$ belong to $\lbrace W\ge0:W\equiv\rho\bmod4\rbrace$. Let $L$ be the piecewise linear function that agrees with $\sqrt t$ at the points $t=W^2/d$ for these $W$. It is concave, because the square root is. All values $w_u^2$ are among these points. By Jensen's inequality $\mathbb Ew=\mathbb EL(w^2)\le L(\mathbb Ew^2)=L(1)$.

*Step 5.* Since $n$ is odd, $d$ is not a square and $1$ is not one of the points. As in Theorem 5 let $s=\sqrt d$. For $n\ge3$ we have $s>2$, so $W_\rho\ge0$, and $1$ lies between $w_-^2$ and $w_+^2$ with $w_-=W_\rho/s$ and $w_+=(W_\rho+4)/s$. On this interval $L$ is the chord, so

$$
1-L(1)=1-w_--\frac{1-w_-^2}{w_++w_-}=\frac{(1-w_-)(w_+-1)}{w_++w_-}=\frac{(s-W_\rho)(W_\rho+4-s)}{s\,(2W_\rho+4)}\ge\delta_n .
$$

So $df(\psi)-2\ge\delta_n$ for every real unit vector. ∎

*Proof of $\delta_n\ge\frac2{d(\sqrt d+2)}$.* Fix $\rho$ and put $W=W_\rho$, $p=s-W$ and $q=W+4-s$. Then $p,q>0$ and $p+q=4$, so $p\ge2$ or $q\ge2$. The numbers $d$, $W^2$ and $(W+4)^2$ are divisible by $4$, and $d$ is not a square. So $d-W^2\ge4$ and $(W+4)^2-d\ge4$.

- Let $p\ge2$. Then $W+4=s+q\le s+2$, so $q=\frac{(W+4)^2-d}{W+4+s}\ge\frac4{2s+2}$ and $pq\ge\frac4{s+1}$. Also $2W+4\le2(s-2)+4=2s$. The term is at least $\frac4{(s+1)\cdot s\cdot2s}=\frac2{d(s+1)}$.
- Let $q\ge2$. Then $p=\frac{d-W^2}{s+W}\ge\frac4{2s}$ and $pq\ge\frac4s$. Also $2W+4\le2s+4$. The term is at least $\frac4{s\cdot s\thinspace (2s+4)}=\frac2{d(s+2)}$. ∎

This proves Theorem 5(a). For $n=1$ and $\rho=2$ the formula for $\delta_n$ makes no sense, because then $W_\rho=-2$. For $n=3$ the bound is $2.1161$, well below the exact value $2.7184\ldots$.

## 8. Odd $n$: upper bounds

**Lemma 4.** $m(n+2)\le\frac14m(n)$. So $2^nm(n)$ does not increase along the odd $n$.

*Proof.* Let $\omega=(1,1,1,-1)/2$. This is half a bent sign vector for $n=2$, so $P(\omega)=\widehat P(\omega)=\frac14$. The transform of $\psi\otimes\omega$ is $\hat\psi\otimes\hat\omega$, and the purity of a tensor product is the product of the purities. So $f(\psi\otimes\omega)=\frac14f(\psi)$. Take for $\psi$ a real vector with $f(\psi)=m(n)$. ∎

**Lemma 5.** Let $n=q+k$, $g\colon\mathbb F_2^q\to\mathbb R$ and $\mu\colon\mathbb F_2^q\to\mathbb F_2^k$. Put $\psi(y,t)=2^{-k/2}g(y)(-1)^{\mu(y)\cdot t}$ for $y\in\mathbb F_2^q$, $t\in\mathbb F_2^k$. For $w\in\mathbb F_2^k$ let $g_w$ be equal to $g$ on the fibre $\mu^{-1}(w)$ and $0$ elsewhere. Then $\hat\psi(u,w)=\hat g_w(u)$, and

$$
\lVert\psi\rVert=\lVert g\rVert,\qquad\sum\psi^4=2^{-k}\sum_yg(y)^4,\qquad\sum\hat\psi^4=\sum_w\sum_u\hat g_w(u)^4 .
$$

*Proof.* The sum $\sum_t(-1)^{(\mu(y)+w)\cdot t}$ is $2^k$ if $\mu(y)=w$ and $0$ otherwise. So $\hat\psi(u,w)=2^{-(q+k)/2}2^{-k/2}2^k\sum_{\mu(y)=w}g(y)(-1)^{u\cdot y}=\hat g_w(u)$. The other formulas are immediate. ∎

*Proof of the bound for $n=2k+1$.* Take $q=k+1$ and let $h=\lfloor2^k/3\rfloor$. In $\mathbb F_2^{k+1}$ choose $h$ different cosets of one subgroup of order $4$ (planes) and $2^k-h$ further points. For $k\le1$ we have $h=0$ and no plane is needed. For $k\ge2$ there are $2^{k-1}\ge h$ cosets, and there is room for the points because $4h+(2^k-h)=2^k+3h\le2^{k+1}$. Give the $2^k$ chosen sets different values of $\mu$. On each plane let $g$ be $\gamma$ times a bent sign pattern such as $(1,1,1,-1)$. On each single point let $g=\sqrt2\thinspace \gamma$. Put $g=0$ and $\mu=0$ elsewhere, which does not change the $g_w$.

For a plane, $\hat g_w(u)=\pm2\gamma\cdot2^{-q/2}$ for all $u$, so $\sum_u\hat g_w(u)^4=16\gamma^4\thinspace 2^{-q}$. For a point, $\hat g_w(u)=\pm\sqrt2\thinspace \gamma\thinspace 2^{-q/2}$, so $\sum_u\hat g_w(u)^4=4\gamma^4\thinspace 2^{-q}$. Let $e=2^k-h$. By Lemma 5,

$$
\sum\psi^4+\sum\hat\psi^4=2^{-k}\gamma^4(4h+4e)+2^{-k-1}\gamma^4(16h+4e)=6\cdot2^{-k}\gamma^4(2h+e),
$$

$$
\lVert\psi\rVert^2=4h\gamma^2+2e\gamma^2=2\gamma^2(2h+e).
$$

So $f(\psi)=\frac{3\cdot2^{-k}}{2(2h+e)}$, and $2h+e=2^k+h$ gives $2^{2k+1}f(\psi)=\frac{3\cdot2^k}{2^k+h}$. ∎

For $k=2$ there are one plane and three points, and the value is $\frac{12}5$, so $m(5)\le\frac1{32}\cdot\frac{12}5=\frac3{40}$. The numbers $32\thinspace \psi^2$ of this unit vector are $0$, $\frac45$, $\frac85$, and those of its transform are $\frac45$, $\frac85$. So $\psi$ and $\hat\psi$ attain the same value with different lists of weights, unlike for $n=3$. For $k=0$ and $k=1$ the value is $3$. That is optimal for $n=1$ but not for $n=3$. For $k=2,3,4,5$ it is $\frac{12}5,\frac{12}5,\frac{16}7,\frac{16}7$.

*The bounds for $n\ge7$.* The program contains two integer vectors, `CERT7` with 128 entries and `CERT9` with 512 entries. They were found by numerical minimisation and rounded. For them $2^nf$ is a rational number, which the program computes exactly and compares with $2.22989$ and $2.22092$. Lemma 4 extends the second bound to all odd $n\ge9$. The value $2.22092$ is below the limit $\frac94$ of the explicit family. So the family is not optimal. ∎

## 9. Literature and what is new

- The inequality of Theorem 1 is known. U. Larsen, *Superspace geometry: the exact uncertainty relationship between complementary aspects*, Journal of Physics A 23 (1990), 1041–1061, [doi:10.1088/0305-4470/23/7/013](https://doi.org/10.1088/0305-4470/23/7/013), bounds the sum of the purities of two observables in terms of the smallest angle between them. According to its abstract, on which this sentence relies, the bound for maximally incompatible observables is $1+\frac1N$ on pure states. S. Wu, S. Yu and K. Mølmer, *Entropic uncertainty relation for mutually unbiased bases*, Physical Review A 79 (2009), 022104, [doi:10.1103/PhysRevA.79.022104](https://doi.org/10.1103/PhysRevA.79.022104), [arXiv:0811.2298](https://arxiv.org/abs/0811.2298), prove it in Theorem 1 for any number of mutually unbiased bases and all density matrices. The standard basis and the basis of characters are such a pair. The book cites this theorem and derives the equality case for eight cells.
- Bent functions were introduced by O. S. Rothaus, *On "bent" functions*, Journal of Combinatorial Theory, Series A 20 (1976), 300–305, [doi:10.1016/0097-3165(76)90024-8](https://doi.org/10.1016/0097-3165(76)90024-8). That they need an even number of variables is the integrality argument repeated in section 4. Lemma 3 is a standard parity fact.
- Upper bounds for the sum of entropies in several bases are called certainty relations. Z. Puchała, Ł. Rudnicki, K. Chabuda, M. Paraniak and K. Życzkowski, *Certainty relations, mutual entanglement, and nondisplaceable manifolds*, Physical Review A 92 (2015), 032109, [doi:10.1103/PhysRevA.92.032109](https://doi.org/10.1103/PhysRevA.92.032109), [arXiv:1506.07709](https://arxiv.org/abs/1506.07709), point out that for two bases the bound over complex states is trivial, because some state is flat in both. Theorems 2, 3 and 5 show that for real amplitudes on $2^n$ cells, $n$ odd, the corresponding bound for purities is not trivial.
- The Hoggar lines are from S. G. Hoggar, *64 lines from a quaternionic polytope*, Geometriae Dedicata 69 (1998), 287–289, [doi:10.1023/A:1005009727232](https://doi.org/10.1023/A:1005009727232). The generating vector quoted in section 6 is equation (26) of B. C. Stacey, *Geometric and information-theoretic properties of the Hoggar lines*, [arXiv:1609.03075](https://arxiv.org/abs/1609.03075).
- For eight cells the value $\frac{19+3\sqrt2}{14}$, the maximising vector $[1-2\sqrt2:1:\dots:1]$, the fact that integer amplitudes do not reach it, and the complex value $\frac74$ are already in the [book](https://github.com/the-omega-institute/trureturing-books/blob/22b334f264b1183e96ff3a58799ca02dc5283899/books/quantum-geometry/en/ch38-s19-observer-relative-time-rational-entropy-and-dual-relativity.md). There maximality rests on a computation over sign classes.

This note adds the equality cases of Theorem 1 for every finite abelian group, for vectors and for matrices, which are elementary; the identity of Theorem 3(a), which turns the computation into a proof that can be checked by hand; the complete list of the real maximisers on eight cells; the gradient inequality; Theorem 3(d); and the bounds of Theorem 5. A short search found no source for these statements. No claim of priority is made.

*What is checked in Lean.* The identity behind the inequality of Theorem 1 is checked by the Lean kernel. [`purity_pythagoras_decomposition`](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/Tomography/PurityPythagorasDecomposition.lean#L323) states that for a density matrix $\rho$ and bases whose traceless diagonal parts are pairwise orthogonal, $\mathrm{tr}(\rho^2)-\frac1N$ equals the sum of all $(p_{l,j}-\frac1N)^2$ plus the squared norm of a remainder, where $p_{l,j}$ is the probability of outcome $j$ in basis $l$. For two bases this gives $P+\widehat P\le\mathrm{tr}(\rho^2)+\frac1N$ for density matrices. [`mutually_unbiased_diagonal_planes`](https://github.com/the-omega-institute/trureturing/blob/1590d03294793a9d482e37f543c1dd3b0af0b4e4/D5/S3/Quantum/Tomography/MutuallyUnbiasedDiagonalPlanes.lean#L333) states, for $N\ge2$, that two bases are mutually unbiased exactly when their traceless diagonal parts are orthogonal. The application to a group and its characters, the extension to Hermitian matrices of trace $1$ that are not positive, the equality cases and all other theorems of this note are written proofs and have not been checked by a proof assistant.

## 10. Finite checks

The program [fourier-purity-sum-extremes.py](fourier-purity-sum-extremes.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/fourier-purity-sum-extremes.py
```

It prints one line per check and ends with `67 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 3 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | 36 random Hermitian matrices of Gaussian integers on 12 groups with $N\le12$, exactly, with sums of roots of unity |
| Theorem 1 for matrices | all choices of the entries above the diagonal from $a+b\mathrm i$, $\lvert a\rvert,\lvert b\rvert\le1$, on $\mathbb Z_3$, and from $0,\pm1,\pm\mathrm i$ on $\mathbb Z_4$ and $\mathbb Z_2^2$; the equality cases are the predicted ones. The diagonal cancels from the inequality |
| Theorem 1 for vectors | all vectors with coordinates $a+b\mathrm i$, $\lvert a\rvert,\lvert b\rvert\le1$, on $\mathbb Z_3$, $\mathbb Z_4$, $\mathbb Z_2^2$, $\mathbb Z_5$; all vectors with coordinates $0,\pm1$ on $\mathbb Z_6$, $\mathbb Z_2^3$, $\mathbb Z_2\times\mathbb Z_4$; the set of equality cases is the predicted one. On $\mathbb Z_2$ all vectors with $\lvert a\rvert,\lvert b\rvert\le3$ |
| Theorem 2 | bent vectors for $n=2,4,6,8$; all sign vectors for $n=2,3,4$, with 8, 0 and 896 bent ones; the formula for $n=1$ |
| Lemma 2, Theorem 3(a) | the full expansion of both sides from the Hadamard matrix, all 1716 coefficients in $\mathbb Q(\sqrt2)$; the Gram matrix, the counting in cases 1 to 5 for every monomial and the five equations; both sides again at 300 random integer points without the polynomial code |
| Theorem 3(b) | the value $m$ at all 128 vectors; the quadratic equation, the roots and purities of step 3, the sums of step 4, all 256 sign choices of step 5 |
| Theorem 3(d) | the pairings $p_{t,s}$; independently, the rank 36 of the quadratic monomials on the 64 lines modulo a prime |
| Corollary 4 | the formula for $S$ on random states; twelve rational approximations; the state $(1,\mathrm i)^{\otimes3}$ |
| Lemma 3 | all sign vectors for $n=2,3,4$ |
| Theorem 5(a) | the chord formula and the bound $\delta_n\ge2/(d(\sqrt d+2))$ for all odd $3\le n\le201$; the decimals of $\delta_n$ for $n\le11$ |
| Lemmas 4 and 5 | 40 random integer cases each |
| Theorem 5(b) | the explicit family for $n=1,3,\dots,11$; the two integer vectors for $n=7,9$ |
| $m(5)$ | 30 descents in floating point arithmetic from random starting points; all end at $2^5f\ge\frac{12}5$ up to rounding |

All checks except the last are exact. The identity of Theorem 3(a) and the finite steps of section 6 are completely covered by the program, so for eight cells it gives a second verification of these steps. The two integer vectors are part of the proof of Theorem 5(b). The other checks test finite ranges, and the theorems for all groups and all $n$ rest on the proofs above. The last check says nothing about vectors that the descents did not find.
