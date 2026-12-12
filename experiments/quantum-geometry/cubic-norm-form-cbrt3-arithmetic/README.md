# The norm form of \(\mathbb Q(\sqrt[3]{3})\): unit, represented integers, ideal counts and a prime race

Book section [32.10](https://github.com/the-omega-institute/trureturing-books/blob/4af5c45f743d3637ed5331e6ce8096dc004a1667/books/quantum-geometry/en/ch32-s10-cubic-ternary-norm-3x3-confinement-and-lorentz-cone.md) works in the field \(\mathbb Q[x]/(3x^3-1)\) with norm \(a^3+\tfrac13b^3+\tfrac19c^3-abc\). Put \(\theta=\sqrt[3]{3}\). The root \(\alpha=\theta^2/3\) of \(3x^3-1\) gives \(a+b\alpha+c\alpha^2=a+\tfrac c3\theta+\tfrac b3\theta^2\), so in the basis \(1,\theta,\theta^2\) the same norm is
\[
 \mathrm{Nm}(x,y,z)=x^3+3y^3+9z^3-9xyz ,
\]
the norm form of the order \(\mathbb Z[\theta]\) of \(K=\mathbb Q(\theta)\). This folder records its arithmetic.

- **Proposition 1.** \(\mathbb Z[\theta]\) is the maximal order, the class number is one, and \(\varepsilon=4+3\theta+2\theta^2=(\theta^2-2)^{-1}\) is the fundamental unit.
- **Theorem 2.** For every \(n\ge1\) the equation \(\mathrm{Nm}(x,y,z)=n\) has exactly \(a(n)\) solutions in nonnegative integers outside the cone \(2x\le3y,\ 2y\le3z,\ 2z\le x\), where \(a(n)\) is the number of ideals of norm \(n\).
- **Proposition 3.** The Hessian of the norm form of \(\mathbb R^r\times\mathbb C^s\) has signature \((s+1,\,r+s-1)\) on \(N>0\). Its number of negative squares is Dirichlet's unit rank; it is Lorentzian exactly for real quadratic, complex cubic and totally complex quartic algebras.
- **Proposition 4.** For a commutative algebra, \(-\partial^2\log\lvert N\rvert(x)(u,v)=\operatorname{Tr}(x^{-1}u\cdot x^{-1}v)\). The logarithm carries this metric to the constant trace form, the flat coordinates are \(\log\lvert\sigma_v(x)\rvert\) and \(\arg\sigma_v(x)\), and the units act by translations of these coordinates.
- **Data.** The splitting law against the binary forms of discriminant \(-243\) for the primes below \(10^6\), the number of ideals of norm at most \(X\) for \(X\le10^6\), the values \(L(1,\varrho)\) and \(L(\tfrac12,\varrho)=0.797\ldots\) of \(L(s,\varrho)=\zeta_K(s)/\zeta(s)\), and the prime race of the cubic residue character of \(3\) up to \(10^8\).

## Field data

**Proposition 1.**

1. The ring of integers of \(K\) is \(\mathbb Z[\theta]\), and \(d_K=-243\).
2. The class number of \(K\) is one.
3. The units of \(K\) are \(\pm\varepsilon^k\) with \(\varepsilon=4+3\theta+2\theta^2=12.486916\ldots\), \(\varepsilon^{-1}=\theta^2-2\), \(\mathrm{Nm}(\varepsilon)=1\) and \(\log\varepsilon=2.524681\ldots\)

*Proof.* (1) The discriminant of \(x^3-3\) is \(-243=-3^5\), so the index of \(\mathbb Z[\theta]\) in the ring of integers is a power of \(3\). The polynomial is Eisenstein at \(3\), so the index is prime to \(3\).

(2) Every ideal class contains an integral ideal of norm at most \(\tfrac{3!}{3^3}\cdot\tfrac4\pi\cdot\sqrt{243}=4.41\ldots\) Modulo \(2\) the polynomial is \((x+1)(x^2+x+1)\), so \((2)=\mathfrak p_2\mathfrak q_2\) with norms \(2\) and \(4\), and \((3)=(\theta)^3\). The ideals of norm at most \(4\) are \((1)\), \(\mathfrak p_2\), \((\theta)\), \(\mathfrak p_2^2\), \(\mathfrak q_2\). Since \(\mathrm{Nm}(\theta-1)=2\), \(\mathfrak p_2=(\theta-1)\), and \(\mathfrak q_2=(2)(\theta-1)^{-1}\) is principal.

(3) \(K\) has one real and one complex place, so the units are \(\pm\eta_0^k\) for one unit \(\eta_0>1\). Let \(\omega=e^{2\pi i/3}\). Write \(\alpha_1\) for the real embedding of \(\alpha=x+y\theta+z\theta^2\) and \(\alpha_2=x+y\omega\theta+z\omega^2\theta^2\) for its complex embedding; then \(\mathrm{Nm}(\alpha)=\alpha_1\lvert\alpha_2\rvert^2\) and
\[
 3x=\alpha_1+2\operatorname{Re}\alpha_2,\qquad 3\theta y=\alpha_1+2\operatorname{Re}(\bar\omega\alpha_2),\qquad 3\theta^2z=\alpha_1+2\operatorname{Re}(\omega\alpha_2).
\]
A unit \(\eta\) with \(1<\eta_1<\varepsilon\) has norm \(1\) and \(\lvert\eta_2\rvert<1\), hence \(\lvert x\rvert\le4\), \(\lvert y\rvert\le3\), \(\lvert z\rvert\le2\). The elements of norm \(1\) in this box are \(\varepsilon^{-1}\), \(1\) and \(\varepsilon\). Hence \(\varepsilon\) is the least unit greater than \(1\). \(\square\)

The sign of \(\alpha_1\) is the sign of \(\mathrm{Nm}(\alpha)\), which the program uses to decide \(1<\eta_1<\varepsilon\) in integer arithmetic.

**Splitting of primes.** By Dedekind's theorem the primes above \(p\) correspond to the irreducible factors of \(x^3-3\) modulo \(p\).

| \(p\) | type | \(a(p^k)\) |
|---|---|---|
| \(3\) | ramified, \((3)=(\theta)^3\) | \(1\) |
| \(p\equiv2\pmod3\) | one prime of degree 1 and one of degree 2 | \(\lfloor k/2\rfloor+1\) |
| \(p\equiv1\pmod3\), \(3^{(p-1)/3}\equiv1\) | split into three primes | \(\binom{k+2}{2}\) |
| \(p\equiv1\pmod3\), \(3^{(p-1)/3}\not\equiv1\) | inert | \(1\) if \(3\mid k\), else \(0\) |

The number \(a(n)\) of ideals of norm \(n\) is multiplicative with these local values.

## Reduced solutions

Identify \((x,y,z)\) with \(x+y\theta+z\theta^2\) and let \(O=\{x,y,z\ge0\}\).

**Theorem 2.** Multiplication by \(\varepsilon\) maps \(O\) into itself, with image \(\varepsilon O=\{2x\le3y,\ 2y\le3z,\ 2z\le x\}\). Every \(\alpha\in\mathbb Z[\theta]\) with \(\mathrm{Nm}(\alpha)>0\) has exactly one associate \(\varepsilon^k\alpha\) in \(O\setminus\varepsilon O\). For every \(n\ge1\),
\[
 \#\{(x,y,z)\in\mathbb Z_{\ge0}^3:\ \mathrm{Nm}(x,y,z)=n,\ (x,y,z)\notin\varepsilon O\}=a(n).
\]

*Proof.* The products \(\varepsilon\cdot1=4+3\theta+2\theta^2\), \(\varepsilon\theta=6+4\theta+3\theta^2\), \(\varepsilon\theta^2=9+6\theta+4\theta^2\) have positive coordinates, so \(\varepsilon O\subset O\). Multiplication by \(\varepsilon^{-1}=\theta^2-2\) sends \((x,y,z)\) to \((3y-2x,\ 3z-2y,\ x-2z)\), which gives the inequalities of \(\varepsilon O\).

Let \(\mathrm{Nm}(\alpha)>0\), so \(\alpha_1>0\) and \(\alpha_2\ne0\). By the formulas in the proof of Proposition 1 the coordinates of \(\varepsilon^k\alpha\) are positive multiples of
\[
 \alpha_1\varepsilon^k+2\operatorname{Re}(u\,\alpha_2\varepsilon_2^k),\qquad u\in\{1,\bar\omega,\omega\},\qquad \lvert\varepsilon_2\rvert=\varepsilon^{-1/2}.
\]
For \(k\to+\infty\) all three are positive. The three real parts add up to zero and the least of them is at most \(-\tfrac12\lvert\alpha_2\rvert\varepsilon^{-k/2}\), so for \(k\to-\infty\) one coordinate is negative. The set \(\{k:\varepsilon^k\alpha\in O\}\) is closed under \(k\mapsto k+1\), hence it is \(\{k\ge k_0\}\), and \(\varepsilon^{k_0}\alpha\) is the unique associate in \(O\setminus\varepsilon O\).

By Proposition 1 every ideal of norm \(n\) is principal. Since \(\mathrm{Nm}(-1)=-1\) and \(\mathrm{Nm}(\varepsilon)=1\), its generators of norm \(n\) are the elements \(\varepsilon^k\alpha\) for one generator \(\alpha\). \(\square\)

**Corollary.** A positive integer \(n\) is a value of \(\mathrm{Nm}\) at integers if and only if every prime \(p\equiv1\pmod3\) for which \(3\) is not a cube modulo \(p\) divides \(n\) to a power divisible by \(3\). It is then a value at nonnegative integers. The negative values are the negatives of the positive ones.

**Size.** A solution in \(O\setminus\varepsilon O\) satisfies \(x+y\theta+z\theta^2<(C^2n)^{1/3}\) with \(C=2(\theta^2+2)\varepsilon=101.89\ldots\) Indeed, if \(\alpha_1\ge C\lvert\alpha_2\rvert\) the three inequalities of \(\varepsilon O\) follow from the coordinate formulas, each reducing to \(\alpha_1(3-2\theta)\ge\lvert\alpha_2\rvert(6+4\theta)\) or to \(\alpha_1(\theta^2-2)\ge\lvert\alpha_2\rvert(2\theta^2+4)\), and both ratios equal \(C\). So \(\alpha_1<C\lvert\alpha_2\rvert=C\sqrt{n/\alpha_1}\).

**Check.** For every \(n\le343\) the program lists the solutions in \(O\setminus\varepsilon O\) by exhaustion of a region containing \(x+y\theta+z\theta^2<153\) and compares their number with \(a(n)\) computed from the splitting table. The two agree for every \(n\). There are 350 reduced solutions, 204 represented integers, and at most 6 reduced solutions for one \(n\), attained at \(n=244,268,292\). The integers up to 60 without solution are 7, 13, 14, 19, 21, 26, 28, 31, 35, 37, 38, 39, 42, 43, 49, 52, 56, 57.

| \(p\) | type | reduced solutions \((x,y,z)\) |
|---|---|---|
| 2 | degrees 1, 2 | (2, 1, 1) |
| 3 | ramified | (0, 1, 0) |
| 5 | degrees 1, 2 | (2, 2, 1) |
| 11 | degrees 1, 2 | (2, 1, 0) |
| 17 | degrees 1, 2 | (2, 0, 1) |
| 23 | degrees 1, 2 | (8, 5, 4) |
| 29 | degrees 1, 2 | (5, 4, 2) |
| 41 | degrees 1, 2 | (5, 2, 2) |
| 47 | degrees 1, 2 | (2, 1, 2) |
| 53 | degrees 1, 2 | (2, 3, 2) |
| 59 | degrees 1, 2 | (11, 8, 6) |
| 61 | split | (1, 2, 2), (10, 8, 5), (13, 8, 6) |
| 67 | split | (4, 1, 0), (4, 1, 2), (4, 4, 3) |
| 71 | degrees 1, 2 | (14, 9, 6) |
| 73 | split | (1, 0, 2), (4, 0, 1), (10, 6, 5) |
| 83 | degrees 1, 2 | (8, 4, 3) |
| 89 | degrees 1, 2 | (2, 3, 0) |

## Primes and the forms of discriminant \(-243\)

The reduced primitive binary quadratic forms of discriminant \(-243\) are \(u^2+uv+61v^2\) and \(7u^2\pm3uv+9v^2\). For a prime \(p\equiv1\pmod3\), \(3\) is a cube modulo \(p\) if and only if \(4p=L^2+243M^2\), that is \(p=u^2+uv+61v^2\) with \(L=2u+v\), \(M=v\). This is a classical consequence of cubic reciprocity, stated in the article [Cubic reciprocity](https://en.wikipedia.org/wiki/Cubic_reciprocity). The remaining primes \(p\equiv1\pmod3\) are represented by \(7u^2+3uv+9v^2\).

The program checks for every prime below \(10^6\): split primes are represented by the first form and not by the second, inert primes by the second and not by the first, and the primes \(3\) and \(p\equiv2\pmod3\) by neither. There is no exception among 13,044 split, 26,187 inert and 39,266 primes \(p\equiv2\pmod3\). The inert primes below 200 are 7, 13, 19, 31, 37, 43, 79, 97, 109, 127, 139, 157, 163, 181, 199.

## Number of ideals of bounded norm

Let \(I_K(X)=\sum_{n\le X}a(n)\). By Theorem 2 it is the number of points of \(\mathbb Z_{\ge0}^3\setminus\varepsilon O\) with \(1\le\mathrm{Nm}\le X\). The class number formula gives \(I_K(X)\sim\rho X\) with
\[
 \rho=\frac{2\pi\log\varepsilon}{\sqrt{243}}=1.017615\ldots
\]

| \(X\) | \(I_K(X)\) | \(I_K(X)/X\) | \((I_K(X)-\rho X)/X^{1/3}\) |
|---|---|---|---|
| 64 | 66 | 1.031250 | +0.218 |
| \(10^3\) | 1,013 | 1.013000 | −0.461 |
| \(10^4\) | 10,192 | 1.019200 | +0.736 |
| \(10^5\) | 101,821 | 1.018210 | +1.283 |
| \(10^6\) | 1,017,744 | 1.017744 | +1.294 |

The maximum of \(\lvert I_K(X)-\rho X\rvert/X^{1/3}\) over \(10^3\le X\le10^6\) is 2.985, at \(X=34947\). The counts are exact; \(\rho\) is evaluated in floating point.

**The function \(L(s,\varrho)=\zeta_K(s)/\zeta(s)\).** Its coefficients \(b(n)\) are multiplicative with \(b(3^k)=0\) for \(k\ge1\), \(b(p^k)=k+1\) for split \(p\), \(b(p^k)=1,-1,0\) for \(k\equiv0,1,2\pmod3\) and inert \(p\), and \(b(p^k)=1,0\) for even and odd \(k\) and \(p\equiv2\pmod3\); \(a=1*b\). The functional equations of \(\zeta_K\) and \(\zeta\) give
\[
 \Lambda(s)=\Bigl(\frac{\sqrt{243}}{2\pi}\Bigr)^{s}\Gamma(s)\,L(s,\varrho)=\Lambda(1-s),
\]
equivalently \(\vartheta(1/t)=t\,\vartheta(t)\) for \(\vartheta(t)=\sum_nb(n)e^{-2\pi nt/\sqrt{243}}\). With \(c=2\pi/\sqrt{243}\) this yields the rapidly convergent series
\[
 L(1,\varrho)=\sum_nb(n)\Bigl(\frac{e^{-cn}}{n}+c\,E_1(cn)\Bigr),\qquad L(\tfrac12,\varrho)=2\sum_n\frac{b(n)}{\sqrt n}\operatorname{erfc}\sqrt{cn}.
\]
In floating point with 400 terms the program finds \(\vartheta(1/t)/(t\vartheta(t))=1\) within \(10^{-12}\) at \(t=0.6,1,1.3,2\); \(L(1,\varrho)=1.0176145615001\), equal to \(\rho\) within \(10^{-12}\), which checks the class number formula with class number one and regulator \(\log\varepsilon\); and \(L(\tfrac12,\varrho)=0.7972813154\).

Since \(\zeta_K(s)=\zeta(s)L(s,\varrho)\) with the two-dimensional representation \(\varrho\) of the Galois group \(S_3\) of the normal closure, this is a divisor problem of degree three. It is the counterpart for \(K\) of the three-fold divisor problem of the book section, where the conjectured exponent of the remainder is \(\tfrac13\). The bound \(I_K(X)=\rho X+O(X^{43/96+\epsilon})\) for cubic fields is due to [Müller](https://doi.org/10.1007/BF01318682).

## Prime race

Let \(r(p)\) be the number of roots of \(x^3\equiv3\pmod p\) and
\[
 S(x)=\sum_{p\le x}(r(p)-1)\log p .
\]
For \(p\ne3\), \(r(p)-1\) is the character of \(\varrho\) at the Frobenius class: \(2\) for split, \(-1\) for inert and \(0\) for \(p\equiv2\pmod3\).

| \(x\) | \(S(x)/\sqrt x\) | split | inert | \(p\equiv2\pmod3\) | \(2\cdot\text{split}-\text{inert}\) |
|---|---|---|---|---|---|
| \(10^3\) | +0.2165 | 26 | 54 | 87 | −2 |
| \(3\cdot10^3\) | −1.6804 | 64 | 143 | 222 | −15 |
| \(10^4\) | −2.9932 | 191 | 420 | 617 | −38 |
| \(3\cdot10^4\) | +2.2409 | 547 | 1,063 | 1,634 | +31 |
| \(10^5\) | −1.0236 | 1,582 | 3,202 | 4,807 | −38 |
| \(3\cdot10^5\) | −0.4839 | 4,312 | 8,658 | 13,026 | −34 |
| \(10^6\) | −1.1289 | 13,044 | 26,187 | 39,266 | −99 |
| \(3\cdot10^6\) | −0.4903 | 36,084 | 72,255 | 108,476 | −87 |
| \(10^7\) | −0.3855 | 110,695 | 221,499 | 332,384 | −109 |
| \(3\cdot10^7\) | −2.2737 | 309,318 | 619,421 | 929,119 | −785 |
| \(10^8\) | −1.0694 | 959,949 | 1,920,568 | 2,880,937 | −670 |

On \([10^3,10^8]\) the logarithmic mean of \(S(x)/\sqrt x\) is \(-1.0735\), its minimum is \(-4.6319\) and its maximum is \(+2.2414\). The column for \(p\equiv2\pmod3\) includes \(2\). The prime counts are exact and the sums of logarithms are floating point.

**Conditional expectation.** Assume the Riemann hypothesis for \(L(s,\varrho)\) and let \(m\) be its order of vanishing at \(s=\tfrac12\). The explicit formula gives \(\sum_{p^k\le x}\chi_\varrho(\mathrm{Frob}_p^k)\log p=-\sum_\gamma x^{1/2+i\gamma}/(\tfrac12+i\gamma)+O(\log x)\), the sum over the zeros \(\tfrac12+i\gamma\) being taken with multiplicity and in symmetric order. The prime squares contribute \(\sum_{p\le\sqrt x}\chi_\varrho(\mathrm{Frob}_p^2)\log p\sim\sqrt x\), because the mean of \(\chi_\varrho(g^2)\) over \(S_3\) is \((2+3\cdot2-2)/6=1\). Hence
\[
 \frac{S(x)}{\sqrt x}=-1-2m-\sum_{\gamma\ne0}\frac{x^{i\gamma}}{\tfrac12+i\gamma}+o(1),
\]
and the logarithmic mean of \(S(x)/\sqrt x\) tends to \(-1-2m\). Since \(L(\tfrac12,\varrho)=0.797\ldots\ne0\), \(m=0\) and the limit is \(-1\). The computed mean on \([10^3,10^8]\) is \(-1.0735\). The function \(L(s,\varrho)\) is the Hecke \(L\)-function of a cubic ring class character of \(\mathbb Q(\sqrt{-3})\). The hypothesis used here concerns this function; it is a different statement from the Riemann hypothesis for \(\zeta(s)\) and for Dirichlet \(L\)-functions.

## Hessian signature and the unit rank

**Proposition 3.** Let \(A=\mathbb R^r\times\mathbb C^s\), \(n=r+2s\ge2\), with norm \(N(a,w)=\prod_ia_i\prod_j\lvert w_j\rvert^2\). At every point with \(N>0\) the Hessian \(\partial^2N\) has signature \((s+1,\ r+s-1)\), and at every point with \(N<0\) it has signature \((r+s-1,\ s+1)\).

*Proof.* Write \(w_j=p_j+iq_j\) and \(T=\sum_ia_i+2\sum_jp_j\). The quadratic part of \(N(1+v)=\prod_i(1+a_i)\prod_j(1+2p_j+p_j^2+q_j^2)\) is
\[
 e_2(v)=\tfrac12T^2-\tfrac12\sum_ia_i^2-\sum_jp_j^2+\sum_jq_j^2 .
\]
With \(c=(a_1,\dots,a_r,\sqrt2p_1,\dots,\sqrt2p_s)\) and \(\mu=(1,\dots,1,\sqrt2,\dots,\sqrt2)\), \(\lvert\mu\rvert^2=n\), the first three terms are \(\tfrac12(\langle c,\mu\rangle^2-\lvert c\rvert^2)\): positive on the line \(\mathbb R\mu\) and negative definite on its orthogonal complement. So \(\partial^2N(1)=2e_2\) has signature \((s+1,r+s-1)\). For \(N(x)\ne0\), multiplication \(M_x\) by \(x\) is invertible and \(N(xy)=N(x)N(y)\) gives \(\partial^2N(x)(M_xv,M_xv)=N(x)\,\partial^2N(1)(v,v)\). \(\square\)

At the point \(1\) the negative directions are \(\{q=0,\ T=0\}\), the tangent space of the group of elements with positive real coordinates and norm one. For a number field \(K\) with \(K\otimes\mathbb R\cong A\) the absolute values of the units form a lattice of full rank in this group, by Dirichlet's unit theorem, so the number of negative squares equals the rank \(r+s-1\) of the unit group. The \(s\) positive directions \(q_j\) are the rotations and the last positive direction is radial.

**Corollary.** \(\partial^2N\) has exactly one negative direction on \(N>0\) if and only if \(r+s=2\): for \(\mathbb R^2\) with signature \((1,1)\), for \(\mathbb R\times\mathbb C\) with signature \((2,1)\), and for \(\mathbb C^2\) with signature \((3,1)\). These are the algebras of unit rank one.

The form \(\mathrm{Nm}\) and the circulant form \(x_1^3+x_2^3+x_3^3-3x_1x_2x_3\) of the book section are norm forms of algebras with \(K\otimes\mathbb R\cong\mathbb R\times\mathbb C\), which accounts for the Hessian of signature \((2,1)\) recorded there. The program checks the signature of \(\partial^2\mathrm{Nm}\) at the 728 nonzero integer points with coordinates of absolute value at most 4. The folder [`flat-log-hessian-classification`](../flat-log-hessian-classification/README.md) checks the law for eleven algebras of degree two to five, and [`hesse-nonic-flat-log-hessian`](../hesse-nonic-flat-log-hessian/README.md) relates \(\mathrm{Nm}\) to the flat logarithmic Hessian metric of the dual Hesse nonic.

## Logarithmic coordinates and the action of the units

**Proposition 4.** Let \(A\) be a commutative real algebra of finite dimension with unit, with norm \(N(x)=\det M_x\) and trace \(\operatorname{Tr}(x)=\operatorname{tr}M_x\), where \(M_x\) is the multiplication by \(x\). At every invertible \(x\),
\[
 -\partial^2\log\lvert N\rvert\,(x)(u,v)=\operatorname{Tr}\bigl(x^{-1}u\cdot x^{-1}v\bigr).
\]

*Proof.* \(\partial_u\log\lvert\det M_x\rvert=\operatorname{tr}(M_x^{-1}M_u)=\operatorname{Tr}(x^{-1}u)\), because \(M_x^{-1}M_u=M_{x^{-1}u}\), and the derivative of \(x^{-1}u\) in the direction \(v\) is \(-x^{-2}uv\). \(\square\)

**Corollary.** Let \(A=\mathbb R^r\times\mathbb C^s\) and \(g=-\partial^2\log\lvert N\rvert\) on the set \(N\ne0\), and write \(w_j=e^{\rho_j+i\theta_j}\).

1. The map \(x\mapsto(\log\lvert a_i\rvert,\ \rho_j+i\theta_j)\), defined locally, is an isometry of \(g\) onto the constant form \(\operatorname{Tr}(t^2)\) on \(A\):
\[
 g=\sum_i\bigl(d\log\lvert a_i\rvert\bigr)^2+2\sum_j\bigl(d\rho_j^2-d\theta_j^2\bigr).
\]
The metric \(g\) is flat of signature \((r+s,\,s)\), with flat coordinates \(\log\lvert a_i\rvert\), \(\rho_j\), \(\theta_j\).
2. Multiplication by an invertible element \(c\) is an isometry of \(g\). In the flat coordinates it is the translation by the image of \(c\).
3. The hypersurfaces \(N=\text{const}\) are the hyperplanes \(\sum_i\log\lvert a_i\rvert+2\sum_j\rho_j=\text{const}\) of the flat coordinates. The map \(t\mapsto\exp t\), \(\operatorname{Tr}t=0\), parametrises the component of \(N=1\) through \(1\), and \(\partial_a\partial_b\exp t=e_ae_b\exp t\) for a basis \(e_a\) of the elements of trace zero.

*Proof.* The derivative of the map of statement 1 in the direction \(u\) is \(x^{-1}u\), so by Proposition 4 it pulls the form \(\operatorname{Tr}(t^2)=\sum_it_i^2+2\sum_j\operatorname{Re}(t_j^2)\) back to \(g\). The map sends products to sums, and \(N(\exp t)=e^{\operatorname{Tr}t}\); the group \(\exp\{\operatorname{Tr}t=0\}\) is the set of points of \(N=1\) with positive real coordinates \(a_i\). \(\square\)

For a number field \(K\) with \(K\otimes\mathbb R\cong A\), let \(\sigma_v\) run over the \(r\) real embeddings and one embedding from each of the \(s\) complex pairs, so that the flat coordinates of \(x\) are \(\log\lvert\sigma_v(x)\rvert\) for all \(v\) and \(\arg\sigma_v(x)\) for the complex \(v\). The units act on the metric \(g\) of the norm form by translations of the flat coordinates. The vectors \((\log\lvert\sigma_v(\eta)\rvert)_v\) of the units \(\eta\) form the lattice of Dirichlet's unit theorem, of rank \(r+s-1\), in the hyperplane of statement 3; the negative squares of \(\partial^2N\) in Proposition 3 are the directions of this hyperplane with \(\theta=0\). The metric \(g\) restricted to \(N=1\) has signature \((r+s-1,\,s)\).

*The field \(\mathbb Q(\theta)\).* In the coordinates \(\log\lvert\alpha_1\rvert\), \(\log\lvert\alpha_2\rvert\), \(\arg\alpha_2\) the metric of \(\mathrm{Nm}\) is \((d\log\lvert\alpha_1\rvert)^2+2(d\log\lvert\alpha_2\rvert)^2-2(d\arg\alpha_2)^2\), and the fundamental unit acts as the translation by
\[
 \bigl(\log\varepsilon,\ -\tfrac12\log\varepsilon,\ \arg\varepsilon_2\bigr)=(2.524681,\ -1.262341,\ 2.606662).
\]
The integer points of the surface \(\mathrm{Nm}=1\) are the units \(\varepsilon^k\), one orbit of this translation. The program checks the identity of Proposition 4 in the form \(\mathrm{Nm}^2\cdot g(\theta^i,\theta^j)=\operatorname{Tr}(\operatorname{adj}(x)^2\theta^{i+j})\), with \(\operatorname{adj}(x)=\mathrm{Nm}(x)\,x^{-1}\), at the 342 nonzero integer points with coordinates of absolute value at most 3.

*The circulant form.* For \(A=\mathbb R[R]/(R^3-1)\), with norm \(x_1^3+x_2^3+x_3^3-3x_1x_2x_3\), the elements \(R\) and \(R^2\) span the trace-zero elements, and \(r(u,v)=\exp(uR+vR^2)\) satisfies
\[
 r_{uv}=r,\qquad r_{uu}=r_v,\qquad r_{vv}=r_u .
\]
The second derivatives \(r_{uu}\) and \(r_{vv}\) are tangent and \(r_{uv}\) is the position vector, so \(u,v\) are asymptotic coordinates of the surface \(x_1^3+x_2^3+x_3^3-3x_1x_2x_3=1\). The determinant \(\det(r_u,r_v,r)=N(r)\det(R,R^2,1)\) and the coefficients of the three equations are constant, so the position vector satisfies the two conditions that characterise the affine normal up to a constant factor, and the surface is a proper affine sphere. In the description of affine spheres by the equations \(r_{uv}=hr\), \(r_{uu}=\tfrac{h_u}{h}r_u+\tfrac ahr_v\), \(r_{vv}=\tfrac{h_v}{h}r_v+\tfrac bhr_u\) and Tzitzéica's equation \((\log h)_{uv}=h-ab/h^2\), this is the constant solution \(h=a=b=1\).

**Remark (matrix algebras).** For \(A=M_n(\mathbb R)\) and \(N=\det\) the computation of Proposition 4 gives \(-\partial^2\log\lvert\det\rvert(x)(u,v)=\operatorname{tr}(x^{-1}u\,x^{-1}v)\), the bi-invariant metric of \(GL_n(\mathbb R)\). On left-invariant fields its Levi-Civita connection is \(\nabla_XY=\tfrac12[X,Y]\), so \(R(X,Y)Z=\nabla_X\nabla_YZ-\nabla_Y\nabla_XZ-\nabla_{[X,Y]}Z=-\tfrac14[[X,Y],Z]\), which vanishes identically only for \(n=1\). The program confirms that the metric of the determinant of \(2\times2\) matrices fails the symmetry test of flatness at 30 of 36 pairs at the point \((1,2,3,5)\). For \(n\ge2\) the Hessian \(\partial^2\det(1)=2e_2\), \(e_2(v)=\tfrac12((\operatorname{tr}v)^2-\operatorname{tr}v^2)\), takes the value \(n(n-1)c^2+\lVert a\rVert^2-\lVert s\rVert^2\), with Frobenius norms, at \(v=c\cdot1+a+s\) with \(a\) antisymmetric and \(s\) symmetric of trace zero, so its signature is \((\tfrac12n(n-1)+1,\ \tfrac12n(n+1)-1)\); the program checks \(n=2,3\). No \(n\ge2\) gives exactly one negative direction: the Lorentzian cases of the Corollary to Proposition 3 belong to the commutative algebras of unit rank one.

## Literature and scope

Proposition 1, the splitting table, the class number formula and the law for the forms of discriminant \(-243\) are classical; they are proved or checked here for completeness. Theorem 2 and Proposition 3 were derived here, and no literature search was made for them. Proposition 4 and its Corollary restate the logarithmic embedding of the unit theorem for the metric \(-\partial^2\log\lvert N\rvert\); no literature search was made for this formulation. The description of affine spheres by Tzitzéica's equation is recalled from the literature without opening a source. Müller's bound was taken from a web search summary of the review of the paper, and the cubic reciprocity statement from the cited article; the paper itself was not read. The conditional mean of the prime race follows the method of Rubinstein and Sarnak for Dirichlet characters, extended to Artin \(L\)-functions in the thesis of N. Ng and, for dihedral groups, in [Bailleul](https://arxiv.org/abs/2001.06671); these were not read beyond search summaries, and the derivation above is self-contained apart from the explicit formula. The values \(L(1,\varrho)\) and \(L(\tfrac12,\varrho)\) are floating-point evaluations with a truncation error below \(10^{-60}\); no interval arithmetic was used.

## Replay

The program uses the Python standard library only and takes about 7 s and 130 MB on a laptop. Parts A to D, F and H are exact integer or rational computations, except for the constant \(\rho\) and the translation vector of \(\varepsilon\) in part H; part E sums floating-point logarithms and part G is floating point. Its assertions cover the tables and counts above and it ends with `all checks passed`.

~~~sh
python3 -B ch32-cubic-norm-form-cbrt3-arithmetic.py
~~~
