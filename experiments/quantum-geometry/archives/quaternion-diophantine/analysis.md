# §23.5 quaternion norm spheres, ramification and norm-one traces

Throughout, $H_{a,b}$ has $i^2=a,\ j^2=b,\ k=ij=-ji$. Conjugation negates the pure coordinates, so the reduced trace is $2x_0$ and the reduced norm is $x_0^2-a x_1^2-b x_2^2+abx_3^2$. The Hamilton case $a=b=-1$ identifies norm with squared Euclidean length.

## Lipschitz and Hurwitz spheres

In doubled coordinates, the two Hurwitz cosets have all coordinates even or all odd. Each coordinate of a point of norm at most 24 has absolute value at most $\lfloor\sqrt{96}\rfloor=9$ in this representation. The first doubled coordinate is exactly the reduced trace. The resulting multiplicities for $n=1,2,3,4$ are

| Norm | Lipschitz trace → multiplicity | Hurwitz trace → multiplicity |
|---:|---|---|
| 1 | −2→1, 0→6, 2→1 | −2→1, −1→8, 0→6, 1→8, 2→1 |
| 2 | −2→6, 0→12, 2→6 | −2→6, 0→12, 2→6 |
| 3 | −2→12, 0→8, 2→12 | −3→8, −2→12, −1→24, 0→8, 1→24, 2→12, 3→8 |
| 4 | −4→1, −2→8, 0→6, 2→8, 4→1 | −4→1, −2→8, 0→6, 2→8, 4→1 |

An odd square is $1\bmod 8$, so the sum of four odd squares is $4\bmod 8$. Division by four gives an odd norm for the half-integer coset. Jacobi's four-square theorem gives $r_4(n)=8\sum_{d\mid n,\ 4\nmid d}d$. In particular, writing $n=2^s m$ with $m$ odd gives $8\sigma(m)$ for $s=0$ and $24\sigma(m)$ for $s\ge1$. [Voight, equation (1.4.2)](https://api.crossref.org/works/10.1007/978-3-030-56694-4)

Multiplication on the right by $1+i$ maps $(w,x,y,z)$ to $(w-x,w+x,y+z,z-y)$, doubles the norm and gives integral coordinates on both cosets. For an integral point of norm $2n$ the sum of its coordinates is even. The two coordinate pairs therefore have the same parity of pair sum. The inverse map, which halves the appropriate pairwise sums and differences, lands in the same Hurwitz coset in all four coordinates. This gives a bijection and $r_{\mathcal H}(n)=r_4(2n)=24\sigma_{\rm odd}(n)$ for every positive $n$. The Hurwitz-to-Lipschitz ratio is $3$ at odd norms and $1$ at even norms.

The Lipschitz units are $\{\pm1,\pm i,\pm j,\pm k\}\cong Q_8$. The Hurwitz units also include the 16 independent sign choices $(\pm1\pm i\pm j\pm k)/2$. The element $(-1+i+j+k)/2$ has order three and its conjugation cycles the three quaternion axes. It normalizes $Q_8$, giving $Q_8\rtimes C_3$, the binary tetrahedral group $2T$. The Hurwitz ring has basis $1,i,j,h$ with $h=(1+i+j+k)/2$. The unit set is closed under multiplication as verified in Suite 2, and its integer span is the Hurwitz lattice, so this lattice is an order. Its trace pairing with conjugation has Gram matrix twice the Euclidean Gram matrix. Its determinant is $2^4(1/2)^2=4$, giving reduced discriminant 2. This equals the algebra discriminant, so the order is maximal. [Voight, §§11.2–11.3](https://api.crossref.org/works/10.1007/978-3-030-56694-4) · [Conway and Smith](https://api.crossref.org/works/10.1201/9781439864180)

For a real point let $d_j\in[0,1/2]$ be the distance of its $j$-th coordinate to the nearest integer. The squared distances to the integer and half-integer cosets are $A=\sum_j d_j^2$ and $B=\sum_j(1/2-d_j)^2$. Since $d^2+(1/2-d)^2\le1/4$, we have $\min(A,B)\le(A+B)/2\le1/2$. At $(1/2,1/2,0,0)$, both distances squared equal $1/2$. Its eight closest points are $0,1,i,1+i$ and $(1+i\pm j\pm k)/2$. In the Lipschitz lattice $A\le1$ with equality at $h$. Taking dividend $1+i+j+k$ and divisor 2 makes every Lipschitz remainder have norm at least 4, the norm of the divisor. Choosing nearest Hurwitz quotients gives remainders of norm at most half the norm of the divisor, on either side by multiplicativity.

The map $(w,x,y,z)\mapsto(w+x,w-x,y+z,y-z)$ scales length by $\sqrt2$ and identifies the Hurwitz lattice with $D_4=\{u\in\mathbb Z^4:\sum u_j\equiv0\bmod2\}$. Indeed its inverse halves paired sums and differences, and the even-sum condition ensures common parity. Thus the Hurwitz covolume is $2/(\sqrt2)^4=1/2$ in Euclidean coordinates, and the Lipschitz covolume is 1. Both have shortest nonzero length 1 because the integral norm is at least 1 for nonzero points and is attained at 1. The four-ball volume is $\pi^2r^4/2$. At packing radius $1/2$ each ball has volume $\pi^2/32$. Dividing by the respective covolumes gives $\Delta(\mathcal H)=\pi^2/16\approx0.616850$ and $\Delta(\mathcal L)=\pi^2/32\approx0.308425$, ratio exactly $2$. Uniform scaling preserves density, so $\pi^2/16$ also gives the $D_4$ density. The covering radii are $\sqrt{1/2}\approx0.707107$ and $1$.

## Hilbert symbols, splitting and mass

For $a=p^m u,\ b=p^n v$ with $u,v$ local units, the odd-prime symbol is
$$
(a,b)_p=(-1)^{mn(p-1)/2}\left(\frac{u}{p}\right)^n\left(\frac{v}{p}\right)^m,
$$
where the Legendre symbols are evaluated on the mod-$p$ reductions of the local units $u,v$. At two it is $(-1)^e$ with $e=(u-1)(v-1)/4+m(v^2-1)/8+n(u^2-1)/8$ read modulo $2$. At the real place it is $-1$ exactly when $a,b<0$. For every odd prime $p$ with $v_p(a)=v_p(b)=0$ (equivalently $p\nmid ab$ when $a,b\in\mathbb Z\setminus\{0\}$), the odd-prime formula evaluates to $+1$. Hilbert reciprocity follows by bilinearity on rational squareclasses from the generator pairs $-1,2,$ and positive odd primes. For distinct odd primes $p,q$, the two odd-place factors multiply to the dyadic factor by quadratic reciprocity. Pairing $p$ with $-1$ or $2$ gives the two supplementary laws. Pairing $p$ with itself gives identical signs at $p$ and 2. The pair $(-1,-1)$ gives two negative signs at 2 and infinity, and the pairs $(-1,2)$ and $(2,2)$ give all positive signs. These cases give product $+1$ and even ramification cardinality. The reduced discriminant is the product of finite ramified primes. [Serre, Chapter III](https://api.crossref.org/works/10.1007/978-1-4684-9884-4) · [Voight, §§12.4 and 14.2](https://api.crossref.org/works/10.1007/978-3-030-56694-4)

| $(a,b)$ | $\infty$ | $2$ | Odd primes dividing $ab$ | Ramified places | $D_{a,b}$ |
|---|:---:|:---:|:---|:---|---:|
| $(-1,-1)$ | − | − | | $2,\infty$ | 2 |
| $(-1,-3)$ | − | + | $3:-$ | $3,\infty$ | 3 |
| $(-2,-5)$ | − | + | $5:-$ | $5,\infty$ | 5 |
| $(2,3)$ | + | − | $3:-$ | $2,3$ | 6 |
| $(2,5)$ | + | − | $5:-$ | $2,5$ | 10 |
| $(3,7)$ | + | − | $3:+,\ 7:-$ | $2,7$ | 14 |
| $(3,5)$ | + | + | $3:-,\ 5:-$ | $3,5$ | 15 |
| $(5,7)$ | + | + | $5:-,\ 7:-$ | $5,7$ | 35 |
| $(5,13)$ | + | + | $5:-,\ 13:-$ | $5,13$ | 65 |
| $(2,7)$ | + | + | $7:+$ | $\emptyset$ | 1 |
| $(3,13)$ | + | + | $3:+,\ 13:+$ | $\emptyset$ | 1 |
| $(5,11)$ | + | + | $5:+,\ 11:+$ | $\emptyset$ | 1 |
| $(2,11)$ | + | − | $11:-$ | $2,11$ | 22 |

For each of the 17 finite ramified places in the table, an independent congruence count uses $M=p^2$ at odd $p$ and $M=16$ at 2. It counts both pairs of the norm form by residue and convolves opposite residues, counting all $M^4$ quadruples with multiplicity. Restricting all four coordinates to multiples of $p$ gives the nonprimitive count. The difference is zero at every place. A nonzero norm-zero vector over $\mathbb Q_p$ could be scaled to a primitive integral vector and would reduce to one of those forbidden residue classes. This proves anisotropy at each tested place independently of the Hilbert formula.

For each split row let $c=3,4,4$ respectively, so $c^2=a+b$ and $(c,1,1,0)$ is a primitive norm zero. Send $i$ to $I=\left(\begin{smallmatrix}0&a\\1&0\end{smallmatrix}\right)$ and $j$ to $J=\left(\begin{smallmatrix}c&-a\\1&-c\end{smallmatrix}\right)$. Multiplication gives $I^2=aE,\ J^2=(c^2-a)E=bE,\ IJ=-JI$. In row-major coordinates the columns $E,I,J,IJ$ have determinant $4ab$, proving bijectivity. The image of $x_0+x_1i+x_2j+x_3k$ has entries $x_0+cx_2+ax_3,\ ax_1-ax_2-acx_3,\ x_1+x_2+cx_3,\ x_0-cx_2-ax_3$. Thus its trace is $2x_0$ and its determinant expands to the reduced norm.

The Eichler mass for a definite maximal order is $\sum_{[I]}1/|\mathcal O_L(I)^\times/\{\pm1\}|=\prod_{p\mid D}(p-1)/12$, namely $1/12,1/6,1/3$ at $D=2,3,5$. For $D=2$ take the 24 Hurwitz units. For $D=3$ put $u=j$, and for $D=5$ put $u=(i+k)/2$, so $u^2=-3$ in each case. The six-element subgroup generated by $(1+u)/2$ consists of $\pm1$ and $(\pm1\pm u)/2$. For $D=3$, $i^2=-1$ and $iui^{-1}=-u$, so adjoining $i$ doubles the order to 12. Suite 2 checks multiplication closure and norm one for all three finite groups. Any such group $G$ sits in a maximal order by taking the left order of the full lattice $\sum_{g\in G}g\Lambda_0$ for any full lattice $\Lambda_0$, then enlarging to a maximal order. [Voight, Theorem 25.3.15 and Table 25.4.4](https://api.crossref.org/works/10.1007/978-3-030-56694-4)

Table 25.4.4 gives class number one for the maximal orders at these discriminants. The principal class contribution therefore equals the entire mass and gives the full unit counts $24,12,6$. [Voight, Table 25.4.4](https://api.crossref.org/works/10.1007/978-3-030-56694-4)

## The rational Cayley chart and local trace integrality

For pure $v$ let $N=N(v)$. Then $v^2=-N$, so $(1-v)(1+v)=1+N$ and
$$
\alpha=(1+v)(1-v)^{-1}=\frac{1-N+2v}{1+N},
\qquad \operatorname{Nrd}(\alpha)=\frac{(1-N)^2+4N}{(1+N)^2}=1,
\qquad \operatorname{Trd}(\alpha)=\frac{2(1-N)}{1+N}.
$$
For a norm-one element with $\alpha+1$ invertible, $v=(\alpha-1)(\alpha+1)^{-1}$ is pure since $\bar\alpha=\alpha^{-1}$. This is the chart with $\operatorname{Trd}\alpha\ne -2$, as $\operatorname{Nrd}(\alpha+1)=2+\operatorname{Trd}\alpha$. In a division algebra its complement consists of $-1$, since any norm-one element of trace $-2$ satisfies $(\alpha+1)^2=0$. The four rational algebras in the grid have division completions, hence are themselves division algebras and $1+N(v)=\operatorname{Nrd}(1-v)\ne0$ for every rational pure $v$.

If the algebra is division at $p$, a norm-one element of trace $t$ satisfies $X^2-tX+1$. If $v_p(t)<0$, then $1-4/t^2$ is a square by Hensel's lemma at the starting point $1$ for $f(X)=X^2-(1-4/t^2)$. Indeed $v_p(f(1))=2v_p(2)-2v_p(t)>2v_p(2)$. The discriminant $t^2(1-4/t^2)$ is a nonzero square, so the polynomial has two distinct roots in $\mathbb Q_p$. Since the algebra has no zero divisors, $\alpha$ equals one of those scalar roots, whereas a scalar norm-one element has trace $\pm2$. Thus $v_p(t)\ge0$, including $t=0$ under the convention $v_p(0)=+\infty$. [Poonen, Lemma 2.1](https://api.crossref.org/works/10.1353/ajm.0.0057)

At an unramified prime $\ell$, use the split matrix $\operatorname{diag}(\ell^{-k},\ell^k)$ for any $k\ge1$. It has determinant one, its trace has valuation $-k$, and adding the identity gives an invertible matrix. Its inverse Cayley parameter is a local pure quaternion. Rational pure quaternions are dense in the local pure-coordinate space. The chart condition and trace valuation persist in an open neighborhood, so this gives rational parameters with the same pole at $\ell$. For the specified primes and orders Suite 3 instead finds explicit small integer parameters by increasing sup norm. At $\ell=2$ it measures the valuation of the numerator $4-2d$ as well as of $d=1+N$. In $H_{3,5}$, the triples $(1,1,1),(0,0,1),(1,3,1)$ give traces $-3/2,-7/4,-17/8$ and hence poles of orders $1,2,3$. The CSV records all 36 witnesses, exact norm-one coordinates, trace fractions and both ramified valuations.

Each of the four algebras has 1,331 valid integer triples, 729 valid half-grid triples and 2,197 valid third-grid triples. The two rational grids use intervals $[-2,2]$ with steps $1/2$ and $1/3$. All 17,028 grid entries across the four algebras satisfy norm one and the local inequalities. For each grid and each ramified prime, the minimum observed valuation is 0. Grid counts are per sweep, including points shared by different grids.

## Localizations and sieve proportions

For each $p$, $\mathbb Z_{(p)}=\{r/s:\gcd(r,s)=1,\ p\nmid s\}$. The intersection over the four base algebras is the intersection over their union $\{2,3,5,7\}$, so it consists of rationals with reduced denominator coprime to 210. It equals the localization at the multiplicative set generated by primes at least 11. Adding only $H_{5,13}$ gives a locked-prime set $\{2,3,5,7,13\}$, with denominator coprime to 2730. Adding $H_{2,11}$ as well gives the set of all primes at most 13, with denominator coprime to 30030. Here $(2/11)=-1$ by the second supplement and the dyadic exponent is $(11^2-1)/8=15$. The five-algebra family $H_{2,3},H_{2,5},H_{3,7},H_{2,11},H_{5,13}$ already suffices for this last union.

For any finite set $F$ of locked primes and $M=\prod_{p\in F}p$, the Chinese remainder theorem gives $\prod_{p\in F}(p-1)$ admissible integer denominator classes modulo $M$. Their proportion is $\varphi(M)/M=\prod_{p\in F}(1-1/p)$. Thus $48/210=8/35\approx0.228571$ and $5760/30030=192/1001\approx0.191808$. Adding only $H_{5,13}$ to the base family gives $96/455$. Suite 3 gives the progressive proportions for $P=2,3,5,7,11,13,17,19,23,29$ as exact rationals and Arb intervals.

For each individual algebra $H_{a,b}$, its norm-one trace set $S_{a,b}$ lies in its own finite-prime localization intersection $\bigcap_{p\in\Delta_{a,b}\setminus\{\infty\}}\mathbb Z_{(p)}$ (for instance, the $H_{2,3}$ trace $-6/5$ lies in $\mathbb Z_{(2)}\cap\mathbb Z_{(3)}$ while having a pole at $5$). In the real-split case ($\infty\notin\Delta_{a,b}$), Poonen's Lemma 2.5 identifies that single algebra's intersection $\bigcap_{p\in\Delta_{a,b}}\mathbb Z_{(p)}$ with the sum of two traces from the same algebra $S_{a,b}$ shifted by one of $0,\dots,2309$, and Koenigsmann's Proposition 6 identifies it with the sumset $S_{a,b}+S_{a,b}$. Intersecting these per-algebra trace-sum subrings across a finite family $\mathcal F$ yields $\bigcap_{p\in\bigcup_{(a,b)\in\mathcal F}(\Delta_{a,b}\setminus\{\infty\})}\mathbb Z_{(p)}$. The local inequalities and explicit poles concern individual traces. Daans gives a universal definition of $\mathbb Z$ in $\mathbb Q$ with ten quantifiers. [Poonen](https://api.crossref.org/works/10.1353/ajm.0.0057) · [Koenigsmann](https://arxiv.org/abs/1011.3424) · [Daans](https://arxiv.org/abs/2301.02107)
