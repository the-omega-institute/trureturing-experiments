# One raw Robin reading of a record that lost frames at both ends

Supports §30.12.1 of *Geometric Intuition for Quantum Computing*: the paragraph on a record whose $t-s$ middle frames are complete while $s$ frames are missing in total at the two ends, in unknown proportion. It states that for fixed $s$ one raw reading $R(q)$ identifies every parent with $m(q)\le\tau$ and separates $m(q)\le\tau/2$ from $m(q)\ge2\tau$; that a budget $s_*(t)\to\infty$ can be computed from $t$ with the same conclusion in polynomial time; that this budget covers $\lfloor\exp(M/(\ln M)^2)\rfloor$ frames for $M=\ln\ln(t\ln64)$; and the numbers of the example $332640$.

## Setting

Notation as in [erased-window-readers.md](erased-window-readers.md): layer $t$, $Y=t\ln64$, $C=e^\gamma$, $D(n)=\sigma(n)/n$, $H(n)=2D(\operatorname{odd}n)$, $\Phi(n)=\prod_{p\mid n}p/(p-1)$, $R(n)=C\ln\ln n-D(n)$, $m(q)=\inf_kR(64^kq)$. We use its Lemma 1 ($C\ln Y-H(q)\le m(q)\le C\ln Y-H(q)+O(\ln Y/Y)$), Lemma 2 ($H(q)H(q')=H(g)H(l)$ for the odd gcd and lcm, $gl<4e^{2Y}$) and Lemma 3(a) ($H(n)\le\Phi(2n)\le C\ln\ln(2n)+O(1)$). The raw reading is a rational number within $\delta$ of $R(q)$, the reading at $k=0$. Since $v_2(q)$ is unknown, we only use $H(q)/2\le D(q)\le H(q)$.

The visible middle has $n=t-s$ frames with value $w$ (leading zeros allowed). If $j$ frames are missing in front, with value $a<64^j$, and $r=s-j$ at the end, with value $b<64^r$, the parent is
$$q=(64^j+a)\,64^{n+r}+w\,64^r+b .$$
There are at most $(s+1)64^s$ descriptions.

## Lemma 1 (eliminating the visible frames)

For two descriptions with $r_1\ge r_2$,
$$q_1-64^{r_1-r_2}q_2=E:=A\,64^{n+r_1}-B,\qquad A=64^{j_1}+a_1-64^{j_2}-a_2,\quad B=64^{r_1-r_2}b_2-b_1,$$
so the odd gcd $g$ of $q_1,q_2$ divides $E$. If $E=0$ then $q_1=q_2$, because both lie in $[64^t,2\cdot64^t)$. If exactly one of $A,B$ is zero, $g$ divides the other, which is bounded in terms of $s$.

*Proof.* The terms with $w$ cancel. If $A=B=0$ then the sentinel intervals $[64^j,2\cdot64^j)$ force $j_1=j_2$, so $r_1=r_2$ and $b_1=b_2$. $\square$

## Lemma 2 (fixed coefficients)

Fix integers $A,B\ne0$ and let $d\to\infty$. Then $\Phi(2\operatorname{odd}(A\,64^d-B))=o(\ln d)$.

*Proof.* If $B/A=\pm2^c$, then for $6d>c$ we have $E=A2^c(2^{6d-c}\mp1)$ with $A2^c=\pm B$, so the odd part of $E$ divides $\operatorname{odd}(AB)\,(2^{2(6d-c)}-1)$. Erdős proved $\sigma(2^m-1)/(2^m-1)<c_1\ln\ln m$ ([Erdős 1971](https://www.renyi.hu/~p_erdos/1971-14.pdf)), and $n/\varphi(n)\le\zeta(2)\sigma(n)/n$, so $\Phi(2\operatorname{odd}E)=O(\ln\ln d)$.

Otherwise there is an odd prime $p$ with $v=v_p(B/A)\ne0$. Choose an odd prime $\ell\ne p$ with $\ell\nmid v$, and put $K=\mathbb Q(\zeta_\ell,2^{1/\ell})$, $L=K((B/A)^{1/\ell})$. $K$ is unramified at $p$, so a prime of $K$ above $p$ has valuation $v$ on $B/A$, not a multiple of $\ell$; by Kummer theory $[L:K]=\ell$. $L$ is the splitting field of $(X^\ell-2)(X^\ell-B/A)$, hence Galois over $\mathbb Q$, and $\operatorname{Gal}(L/K)\setminus\{1\}$ is a union of conjugacy classes because $\operatorname{Gal}(L/K)$ is normal. By Chebotarev's theorem the primes $P$ with Frobenius in this set have positive density $(\ell-1)/[L:\mathbb Q]$. For such $P\nmid AB$, $P$ splits completely in $K$, so $2$ is an $\ell$-th power modulo $P$, while $B/A$ is not; hence $P\nmid A\,64^d-B$ for every $d$. Their reciprocals diverge, so for each $\varepsilon>0$ there is a finite set $F$ of them with $\prod_F(1-1/P)<\varepsilon$. Then
$$\Phi(2\operatorname{odd}E)=\Phi\Big(2\operatorname{odd}E\prod_FP\Big)\prod_F\Big(1-\frac1P\Big)\le\varepsilon\,C\ln d+O_{A,B,F}(1). \qquad\square$$

## Theorem 3 (a fixed number of lost frames)

Fix $s\ge1$, $\delta>0$, $\tau>0$. For all large $t$: there is at most one completion $c$ with $H(c)\ge C\ln Y-\tau$; every actual parent with $m(q)\le\tau$ is that completion; one raw reading decides whether the actual parent is $c$; and the reader that outputs the side of $m(c)$ when the reading is within $\delta$ of $R(c)$, and the high side otherwise, is correct on both promises $m(q)\le\tau/2$ and $m(q)\ge2\tau$.

*Proof.* There are finitely many coefficient pairs $(A,B)$, and $n+r_1=t+O(s)$, so Lemmas 1 and 2 give $H(g)\le\Phi(2g)=o(\ln Y)$ uniformly over all pairs of distinct completions. If $H(c)\ge C\ln Y-\tau$, then for every other completion $q'$, $H(q')=H(g)H(l)/H(c)\le o(\ln Y)\,(C\ln Y+O(1))/(C\ln Y-\tau)=o(\ln Y)$. This gives uniqueness, and with Lemma 1 every $q$ with $m(q)\le\tau$ has $H(q)\ge C\ln Y-\tau$. If the actual $q\ne c$, then
$$R(q)-R(c)\ge D(c)-D(q)-\frac{C\ln2}Y\ge\frac{H(c)}2-H(q)-o(1)\ge\frac C2\ln Y-o(\ln Y)>2\delta,$$
so the reading is not within $\delta$ of $R(c)$. Hence the reader answers from $m(c)$ only when $c$ is the actual parent, and otherwise the parent has $m>\tau$, which under the promise means $m\ge2\tau$. $\square$

## Theorem 4 (a budget computed from $t$)

Put $Z=(6t+2)^2$. For $1\le s\le\lfloor\log_{64}t\rfloor$ form every nonzero $E$ of Lemma 1, and set, with $b$ the bit length of $|E|$,
$$U(E)=2\prod_{\substack{3\le p\le Z\\ p\mid E}}\frac p{p-1}\Big(\frac Z{Z-1}\Big)^b .$$
Let $s_*(t)$ be the largest $S$ such that every $E$ of every $s\le S$ satisfies $U(E)\le\operatorname{bitlength}(t)/32$ ($s_*=0$ if $s=1$ fails). Then $s_*(t)\to\infty$, and for $s\le s_*(t)$ and large $t$ the reader of Theorem 3 is correct. Computing $s_*(t)$, the candidates and the decision takes time polynomial in the bit lengths of the record and the reading.

*Proof.* $|E|$ has fewer than $b$ prime factors above $Z$, each with $p/(p-1)<Z/(Z-1)$, so $H(g)\le\Phi(2\operatorname{odd}E)\le U(E)$. Since $b=O(t)$, the last factor is $1+O(1/t)$, and Lemma 2 gives $U(E)=o(\ln t)$ for each fixed $s$; as $\operatorname{bitlength}(t)/32\sim\ln t/(32\ln2)$, every fixed $s$ passes for large $t$, so $s_*(t)\to\infty$. For $s\le s_*$ the proof of Theorem 3 runs with $H(q')\le(1+o(1))\operatorname{bitlength}(t)/32\approx0.045\ln t$ against $H(c)/2\ge(C/2)\ln Y-O(1)\approx0.89\ln t$. For the algorithm, $(s+1)64^s=O(t\log t)$ descriptions arise, each $E$ has $O(t)$ bits, and trial division up to $Z$ is polynomial. For a completion, trial division to $Z$ gives the exact contribution of the primes up to $Z$ to $H$, and the larger primes change it by a factor in $[1,(Z/(Z-1))^b]=[1,1+O(1/t)]$. So $H$, $R$ and $m(c)=\min_k(C\ln(\ln c+k\ln64)-\beta_{a+6k}H(c))$ are known to within $O(\ln t/t)$, which is enough for a fixed promise gap and a fixed $\delta$; replacing the set $\{H\ge C\ln Y-\tau\}$ by the completions whose upper bound reaches $C\ln Y-\tau$ only changes $\tau$ by $o(1)$. $\square$

## Theorem 5 (an explicit range)

Let $M=\ln\ln Y$ and $S=S(t)\ge1$ with $\ln(S+2)\ln\ln(S+3)=o(M)$. Then $s_*(t)\ge S(t)$ for all large $t$. For example $S=\lfloor\exp(M/(\ln M)^2)\rfloor$.

*Proof.* We show $\Phi(2\operatorname{odd}E)=o(\ln Y)$ uniformly over all $E$ with $s\le S$; then $U(E)\le\Phi(2\operatorname{odd}E)(1+O(1/t))$ passes the threshold. Here $|A|,|B|\le e^{O(S)}$ and $E=A\,64^{t+O(S)}-B$. If $AB=0$, $\Phi(2\operatorname{odd}E)\le\Phi(2|AB|)=O(\ln(S+2))$. If $B/A=\pm2^c$, the first case of Lemma 2 gives $O(\ln(S+2)\ln\ln t)$. Both are $o(\ln Y)$ because $\ln(S+2)=o(M)$.

Otherwise fix an odd prime $p$ with $v=v_p(B/A)\ne0$, so $|v|=O(S)$, and put $\mathcal D=\max(D_0,\ln(S+2))$ with a large constant $D_0$. For a large fixed $c$, the interval $[c\mathcal D,2c\mathcal D]$ contains $\gg\mathcal D/\ln\mathcal D$ odd primes $\ell\ne p$ with $\ell\nmid v$, since at most $\ln|v|/\ln(c\mathcal D)=O(\mathcal D/\ln\mathcal D)$ of them divide $v$, with a constant independent of $c$. For each such $\ell$ form $K_\ell,L_\ell$ as in Lemma 2 and the set $\mathcal P_\ell$ of primes with Frobenius in $\operatorname{Gal}(L_\ell/K_\ell)\setminus\{1\}$; none of them divides $E$ once $P>|AB|$. Here $n_L=[L_\ell:\mathbb Q]=\ell^2(\ell-1)=O(\mathcal D^3)$ and the density of $\mathcal P_\ell$ is $1/\ell^2$.

*Discriminants.* With $B/A=\beta/\alpha$ in lowest terms, $L_\ell$ has the $\mathbb Q$-basis $\zeta_\ell^i2^{j/\ell}\theta^k$ ($i<\ell-1$, $j,k<\ell$) of algebraic integers, $\theta=(\beta\alpha^{\ell-1})^{1/\ell}$, all of whose conjugates have modulus at most $2e^{O(\ell S)}$. Hadamard's inequality bounds the discriminant of this basis, so $\ln\Delta_L=O(n_L(\ln n_L+\ell S))$. The same holds for $\mathbb Q(\zeta_m,2^{1/m})$ with $m=\ell\ell'$, of degree $m\varphi(m)$.

*Counting.* Let $X_0=\exp(\sqrt{\ln Y})$; it exceeds $|AB|$. For $x\ge X_0$ the condition $\ln x\ge10n_L(\ln\Delta_L)^2$ of Theorem 1.3 of [Lagarias and Odlyzko (1977)](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf#page=5) holds, since $n_L(\ln\Delta_L)^2=O(\mathcal D^{11}S^2)=(\ln Y)^{o(1)}$. That theorem bounds the error of $\pi_C(x)$ for each class by $\frac{|C|}{|G|}\operatorname{Li}(x^{\beta_0})+c_3x\exp(-c_4n_L^{-1/2}(\ln x)^{1/2})$, where $\beta_0$ is the possible simple real zero of $\zeta_L$ in $\sigma\ge1-(4\ln\Delta_L)^{-1}$. The second term is $o(x/(\mathcal D^{10}\ln x))$ on $[X_0,Y]$ because $(\ln x)/n_L\ge(\ln Y)^{1/2-o(1)}$. For $\beta_0$: $L_\ell/\mathbb Q(\zeta_\ell)$ is abelian of exponent $\ell$, so $\zeta_L=\zeta_{\mathbb Q(\zeta_\ell)}\prod_{\chi\ne1}L(s,\chi)$ with entire Hecke $L$-functions; the nontrivial $\chi$ have odd order and pair with $\bar\chi\ne\chi$, and $L(\sigma,\bar\chi)=\overline{L(\sigma,\chi)}$ for real $\sigma$, so their real zeros have even total multiplicity (the argument of [Stark 1974](https://doi.org/10.1007/BF01405166), §3). A simple real zero of $\zeta_L$ is therefore a simple zero of $\zeta_{\mathbb Q(\zeta_\ell)}$ in the wider region $\sigma\ge1-(4\ln\ell^{\ell-2})^{-1}$, and Theorem 1.4 of Lagarias and Odlyzko for this normal field ($m=4$, $\Delta=\ell^{\ell-2}$, $\Delta^{1/n}<\ell$) gives $1-\beta_0\gg1/(\ell\ln\ell)$. So $x^{\beta_0-1}\le\exp(-c\sqrt{\ln Y}/(\mathcal D\ln\mathcal D))=o(\mathcal D^{-10})$. Summing over the classes, $\#\{P\in\mathcal P_\ell:P\le x\}\ge c_2x/(\mathcal D^2\ln x)$ for $x\in[X_0,Y]$ and large $t$.

A prime in $\mathcal P_\ell\cap\mathcal P_{\ell'}$ splits completely in $\mathbb Q(\zeta_m,2^{1/m})$: it is $\equiv1\pmod m$ and $2$ is both an $\ell$-th and an $\ell'$-th power, hence an $m$-th power. This field has degree $m\varphi(m)\asymp\mathcal D^4$, and the same theorem, with the exceptional term bounded by the main term, gives at most $O(x/(\mathcal D^4\ln x))$ such primes up to $x$. Bonferroni's inequality over $\lfloor\eta\mathcal D/\ln\mathcal D\rfloor$ of these $\ell$, with $\eta$ small enough that the pairwise term is at most half of the single term, gives at least $c_3x/(\mathcal D\ln\mathcal D\ln x)$ primes up to $x$ in $\bigcup_\ell\mathcal P_\ell$, for every $x\in[X_0,Y]$.

*Conclusion.* Partial summation gives $\sum_{P\in\bigcup\mathcal P_\ell,\ X_0\le P\le Y}1/P\ge c_3(M/2)/(\mathcal D\ln\mathcal D)-1\to\infty$, because $\mathcal D\ln\mathcal D=o(M)$. Multiplying these primes into $2\operatorname{odd}E$ adds at most $\vartheta(Y)=O(Y)$ to its logarithm, so $\Phi$ of the product is at most $C\ln Y+O(1)$, and removing them multiplies $\Phi$ by $\prod(1-1/P)\to0$. This is uniform in all coefficient pairs with $s\le S$. For bounded $S$ Lemma 2 suffices. $\square$

## The example $332640$

The gates $17\mid13\mid32$ give $q=332640$ with $R(q)=0.16521747213\ldots$. If only $17\mid13$ is seen and one frame is lost at an unknown end, there are $128$ distinct parents; the nearest raw reading belongs to $332670$, at distance more than $1.77600358$. If only $13\mid32$ is seen, there are again $128$, and the nearest is $455520$, at distance more than $0.96836080$. The rational reading $169/1024$ is within $1/1024$ of $R(332640)$ and farther than $1/1024$ from every other parent in both lists.

As a concrete instance of Lemma 2, losing one frame gives the coefficient pair of $125\cdot64^d-50$. The $59$ odd primes $P\le619$ for which $2/5$ is a quadratic nonresidue (the first are $7,11,17,19$) divide none of these numbers, because $64^d$ is a square, and $\prod(1-1/P)\in(0.48950073,0.48950074)$.

## What the program checks

`edge-erasure-readers.py` needs python-flint 0.9.0 and runs in under a second. It checks the example with 180-bit balls (the two lists of $128$ parents, the nearest alternatives and their distances, uniqueness of the nearest, and the reading $169/1024$), the elimination identity of Lemma 1 for several descriptions and visible words, and the $59$ primes with their product and their non-division of $125\cdot64^d-50$ for $d<1238$.
