# What one fixed axis reveals about the 64 gates

This note supports four passages of [section 38.18](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing*: the calibration by a pose with small denominator, the least number of preparations with one directed axis, the two tests for the Clifford divide, and the best input for one or two signed readings. The results are written proofs. The program `gates-seen-along-one-axis.py` checks the finite parts and, for the preparations, searches all adaptive strategies.

## 0. Notation

$u_s=(1+s_1i+s_2j+s_3k)/2$ for a sign triple $s$, and $R_s$ is the rotation $v\mapsto u_sv\bar u_s$. Every $R_s$ permutes the coordinate axes cyclically without a fixed axis, up to signs, and $u_s^3=-1$. The gate $H_{ab}$ is $q\mapsto u_aq\bar u_b$. The Hopf reading of $q$ along $i$ is $qi\bar q$. Put $F(q)=\langle i,qi\bar q\rangle$. For $q=w+xi+yj+zk$ this is $w^2+x^2-y^2-z^2$. The *Clifford divide* is the set $F=0$ on the unit sphere.

## 1. Calibration by a rational pose

A known gate is repeated on a known pose, which is a rotation $C$ about $i$ with $C j=cj+sk$, $c^2+s^2=1$. After $n$ beats with $n\equiv1$ and $n\equiv2\pmod3$ the readings are $v_1=R_LCR_R^{-1}i$ and $v_2=R_L^2CR_Ri$. A weighted sum has the form $Z=Uv_1+Vv_2$ with weights $U,V\ge0$.

**Proposition 1.** Let $d=v_1\cdot v_2$ and $|d|<1$. The pair $(W,\mathcal T)=(U+V,U-V)$ is recovered from $Z$ with a worst Euclidean amplification $\sqrt{2/(1-|d|)}$. Over the 64 gates $d$ takes the values $c^2,-c^2,s^2,-s^2$, 16 times each. So the worst gate has the amplification $G(c,s)=\sqrt2/\min(|c|,|s|)$, and for $cs=0$ some gate is singular.

*Proof.* $Z=W\frac{v_1+v_2}2+\mathcal T\frac{v_1-v_2}2$. The two columns are orthogonal with squared lengths $\frac{1+d}2,\frac{1-d}2$. Projecting on them and dividing by the squared length amplifies an error along the shorter column by the reciprocal of its length. For $U,V>0$ a small error along that column produces another admissible pair, so no decoder does better. A rotation of $u_s$ maps $(i,j,k)$ to $(s_3j,s_1k,s_2i)$ if $s_1s_2s_3=1$ and to $(-s_2k,-s_3i,-s_1j)$ if $s_1s_2s_3=-1$. Insert this. If $L$ and $R$ have the same product of signs, $d=L_1R_1c^2$, otherwise $d=L_1R_1s^2$. Finally $1-c^2=s^2$. $\square$

Let $c,s$ be rational and let $\mathcal D$ be their least common denominator.

**Proposition 2.** Start with $(m,\delta)=(1,1)$ and repeat $(m,\delta)\mapsto(3m+4\delta,2m+3\delta)$. For $\delta\ge5$ and $\delta\le H<2m+3\delta$ the least value of $G$ among all rational $(c,s)$ with $\mathcal D\le H$ is

$$
\frac{2\sqrt2\,\delta}{m-1}.
$$

It is attained exactly by $\bigl(\frac{m-1}{2\delta},\frac{m+1}{2\delta}\bigr)$, up to order and signs. For $1\le H<5$ only $cs=0$ is possible. As $H$ grows the least value tends to $2$, which would require $|c|=|s|$.

*Proof.* Write $\lbrace|c|,|s|\rbrace=\lbrace x/\mathcal D,y/\mathcal D\rbrace$ with $x\le y$, $M=x+y$, $e=y-x$. Then $2\mathcal D^2-M^2=e^2$, and the smaller coordinate is $\frac12(\sigma-\sqrt{2-\sigma^2})$ with $\sigma=M/\mathcal D$. It increases with $\sigma$ on $[1,\sqrt2]$. So we look for the largest $\sigma$. The recursion preserves $m^2-2\delta^2=-1$. The sum of the squares of the consecutive integers $\frac{m-1}2,\frac{m+1}2$ is $\frac{m^2+1}2=\delta^2$, so $\sigma=m/\delta$ occurs with denominator $\delta$. Suppose $\frac m\delta<\frac M{\mathcal D}<\sqrt2$. Put $\ell=(m,\delta)$ and $r=(m+2\delta,m+\delta)$. Then $r_1^2-2r_2^2=1$, so the slope $r_1/r_2$ is above $\sqrt2$, and $\det(\ell,r)=m^2-2\delta^2=-1$. So $(M,\mathcal D)=k\ell+nr$ with integers $k,n\ge1$. Since $\ell_2+2r_2=2m+3\delta>H$, we get $n=1$. The form $2Y^2-X^2$ has the value $1$ at $\ell$, $-1$ at $r$, and the bilinear value $2\delta(m+\delta)-m(m+2\delta)=1$. So

$$
e^2=2\mathcal D^2-M^2=k^2+2k-1 ,
$$

which lies strictly between $k^2$ and $(k+1)^2$. This is impossible. Equality of slopes determines the two coordinates. The limit holds because $m/\delta\to\sqrt2$. $\square$

The first pairs are $(7,5),(41,29),(239,169)$. For $H=5,\dots,28$ the value is $\frac{5\sqrt2}3$, attained by the ray $2+i$. For $H=29$ it is $\frac{29\sqrt2}{20}$, attained by $7+3i$.

## 2. How many preparations are needed with one directed axis

An unknown gate word is reset and repeated. Each time we choose an input $Q$ from the 12 rotations of the tetrahedral group $T$ and read the whole vector $RQx$. Here $R\in T$ is the left rotation of the word and $x$ is the directed coordinate axis to which its right rotation pulls back $i$. Let $V\subset T$ be the group of the half turns about the axes, and let $K$ be the cyclic rotation of the axes.

**Proposition 3.** One beat gives 32 different functions $Q\mapsto RQx$, two beats give 72. A deterministic adaptive strategy that identifies the function needs 4 readings in the worst case for one beat and 5 for two beats. These numbers are sufficient. If each reported vector may have a Euclidean error at most $r$, identification with these numbers is still possible for $r<\sqrt2/2$. For $r\ge\sqrt2/2$ it is impossible with any number of native preparations.

*Proof.* For one beat $R$ is one of the eight elements of $T\setminus V$ and $x\in\lbrace\pm j,\pm k\rbrace$. For two beats $R$ is any element of $T$ and $x$ any of the six directed axes. Different pairs give different functions, because $RQx=R'Q x'$ for all $Q\in V$ forces $x'=\pm x$, and then the three cosets of $V$ determine all three signs of $R$ relative to $x$.

Write $x=\sigma e_i$ with $i\in\mathbb Z/3$ and $R=EK^\rho$, where $E$ is a diagonal sign matrix of determinant 1. An input in the coset $K^\kappa V$ gives a vector along the axis $b+\kappa$ with $b=i+\rho$. The first reading therefore reveals $b$. The sign of a reading along the axis $a$ is $\sigma E_a$ times a sign that depends on the input and on $i$ only. For fixed $i$ the three signs $\sigma E_a$ take all $8$ combinations. Hence the reading of a coset that was not used before gives a sign that can be anything, for every remaining candidate $i$. If one coset is never used, one sign stays unknown. So all three cosets must be used. A repeated coset gives one new bit, which depends only on $i$ and the inputs. For two beats all three values of $i$ are compatible with every $b$, and one bit cannot always separate three values. So at least two repeated readings are needed in the worst case, $5$ in total. The inputs $1,K,K^2$ and the half turns about two different axes suffice: the comparison of the half turn about the axis $n$ with the input $1$ tells whether $i=n$. For one beat $i$ and $\rho$ are restricted to two values each. If $b$ leaves both values of $i$ open, one repetition is needed, so the worst case is 4, and one half turn separates the two values.

The six possible reports have mutual distances $\sqrt2$ or $2$. For $r<\sqrt2/2$ the nearest axis is the true one. Two functions with different $b$ give orthogonal vectors for every input. Their midpoint has distance $\sqrt2/2$ from both, and any strategy may receive it every time. Functions with different $b$ exist in both cases. $\square$

The program confirms the numbers 4 and 5 by a search through all adaptive strategies.

## 3. Passing the Clifford divide twice

Put $v_s=\bar u_siu_s$. This is one of $\pm j,\pm k$, and each occurs for two of the eight triples. We have $F(H_{ab}q)=\langle v_a,qv_b\bar q\rangle$. So the reading after a gate is, up to sign, an entry of the $2\times2$ block of the rotation matrix of $q$ that belongs to $j,k$, and each of the four entries belongs to 16 gates.

**Proposition 4.** For each gate the inputs with $F(q)=0=F(H_{ab}q)$ form four great circles, which meet in eight points, two at a time and at right angles. Let $q=(\cos\sigma,\sin\sigma,\cos\tau,\sin\tau)/\sqrt2$ be a known input on the divide. The number of gates with $F(H_{ab}q)=0$ is $0$, $32$ or $48$ if none, one or both of $\sigma+\tau,\sigma-\tau$ are multiples of $\pi/2$.

*Proof.* Rotations about $i$ on both sides preserve $F$ and move $v_a,v_b$ to $j$. The entry for $(j,j)$ is $w^2-x^2+y^2-z^2$. Together with $w^2+x^2=y^2+z^2$ this gives $w^2=z^2$ and $x^2=y^2$, four planes through the origin. Two of them, say $z=\pm w,y=x$, meet in the line $w=z=0$, and the planes are orthogonal to each other modulo this line. The planes $z=w,y=x$ and $z=-w,y=-x$ meet only in $0$. So there are $4$ lines, 8 points. For the second claim, the block is

$$
\begin{pmatrix}\cos(\sigma+\tau)\\\sin(\sigma+\tau)\end{pmatrix}\begin{pmatrix}\cos(\sigma-\tau)&-\sin(\sigma-\tau)\end{pmatrix}.
$$

It has no zero entry, two zero entries or three zero entries in the three cases. $\square$

So an input that passes twice leaves at least 32 gates open even if it is known. If only the two passing flags are known, all 64 gates remain possible.

## 4. Signed readings of a known input on the divide

Apply the same unknown gate twice and record $F(H_{ab}q)$ and $F(H_{ab}^2q)$. Since $H_{ab}^3$ is the identity, more repetitions give nothing new. Let $p\ge r\ge1$ be the quotients of the larger by the smaller absolute component of the two unit vectors in Proposition 4, larger quotient first, and $\Delta=((1+p^2)(1+r^2))^{-1/2}$. The absolute entries of the block are $\Delta pr,\Delta p,\Delta r,\Delta$.

**Proposition 5.** (a) If these four numbers are positive and different, the two readings show exactly 16 patterns, each for 4 gates. The smallest distance of two patterns in the maximum norm is $\Delta\min(2,p-r,p(r-1))$. Over all inputs its maximum is reached at $r=\frac{\sqrt{17}-1}2$, $p=r+2$. The two readings then determine the pattern if both errors are below

$$
\sqrt{\frac2{57+9\sqrt{17}}}\approx0.14578131,
$$

and this bound is sharp.

(b) The first reading alone shows 8 values, each for 8 gates. Its smallest gap is $\Delta\min(2,r-1,p-r)$. The maximum is reached at $p=3,r=2$, and the sharp error bound is $\frac1{10\sqrt2}$.

*Proof.* The second gate power has the vectors $v'_s=\bar u_s^2iu_s^2=u_si\bar u_s$ on each side. For each $s$ one of $v_s,v'_s$ is $\pm j$ and the other $\pm k$. For either order all four sign pairs occur, once each. So the two readings are complementary entries of the block, that is entries in different rows and columns, each with a sign. For a fixed first entry and two fixed product signs, the four left sign pairs each determine one right sign pair. This gives $4\cdot4=16$ patterns with 4 gates each.

Divide by $\Delta$. The absolute pairs are $(pr,1),(1,pr),(p,r),(r,p)$. For equal absolute pairs the distance is $2$ or more, with equality after changing the sign of an entry $1$. For different absolute pairs equal signs are closest, and the distances are $pr-1$, $p-r$, $p(r-1)$, $r(p-1)$. The first is at least the second and the fourth at least the third. This is the formula. For fixed $r>1$ the terms $\Delta(p-r)$ and $\Delta p(r-1)$ increase with $p$ and $2\Delta$ decreases. So the best $p$ is $\max(r+2,\frac2{r-1})$, and the value is $2\Delta$. The two terms are equal at $r_\ast=\frac{\sqrt{17}-1}2<2$. For $r>r_\ast$ both $r$ and $p=r+2$ increase, so $\Delta$ decreases. For $1<r<r_\ast$ we have $p=\frac2{r-1}$ and

$$
\frac{d}{dr}\log\frac1{\Delta^2}=\frac{2r}{1+r^2}-\frac8{(r-1)((r-1)^2+4)}<1-\frac85<0 ,
$$

so $\Delta$ increases. At $r_\ast$ we get $(1+p^2)(1+r^2)=\frac{57+9\sqrt{17}}2$. The error bound is half the distance, that is $\Delta$. At this error the midpoint of two closest patterns is a common report. Every pair $p\ge r\ge1$ occurs, since $\sigma\pm\tau$ are free.

For (b) the values are $\pm\Delta\lbrace1,r,p,pr\rbrace$ with the gaps $2,r-1,p-r,p(r-1)$, and the last is at least the second. For a given minimum $\mu=\min(2,r-1,p-r)$ we have $r\ge1+\mu$ and $p\ge1+2\mu$. So the gap is at most

$$
\frac\mu{\sqrt{(\mu^2+2\mu+2)(4\mu^2+4\mu+2)}}=\bigl(4\xi^2+12\xi+10\bigr)^{-1/2},\qquad\xi=\mu+\frac1\mu\ge2 .
$$

The maximum $1/\sqrt{50}$ is reached for $\mu=1$. Half of it is the error bound. $\square$

The two optimal bounds have the quotient $20/\sqrt{57+9\sqrt{17}}\approx2.062$. For $p=3,r=2$ the formula in (a) gives $\Delta\min(2,1,3)=\Delta$, the same gap as in (b).

First posted as discussion comments on the book repository.
