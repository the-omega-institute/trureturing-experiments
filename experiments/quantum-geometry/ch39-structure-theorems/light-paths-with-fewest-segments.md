# How many light segments does an integer displacement need?

An integer displacement in space-time with even squared proper time can be laid end to end from integer light segments. How many segments are needed? This note shows that three always suffice. Displacements of squared proper time zero need one. All others need two or three, and a test on divisors decides which. In terms of a light clock: every such worldline can be replaced by a light path with at most two reflections.

Two families can be read off at once. If the squared proper time is a sum of two squares, two segments suffice. If all four coordinates are odd, three are needed, for example for $(3;1,1,1)$. In general the squared proper time does not decide: $(8;1,0,-7)$ and $(4;1,0,1)$ both have squared proper time 14, and they need two and three segments.

The question comes from [Section 39.20.2](https://github.com/the-omega-institute/trureturing-books/blob/e22ddf536be1e19489a086063aa8823e2acd1623/books/quantum-geometry/en/ch39-s50-let-there-be-light-chiral-wave-time-observer-and-indras-net-omnipresence.md) of *Geometric Intuition for Quantum Computing*, which proves that parity is the only obstruction to a path of light segments in three space dimensions. The companion note [In which dimensions is parity the only obstruction to a path of light segments?](sums-of-integer-null-vectors.md) varies the dimension. Here the dimension stays three and the number of segments is counted.

## 0. Statement

Write $q(t,x)=t^2-|x|^2$ on $\mathbb Z^4$, and $B(v,w)=v_0w_0-v_1w_1-v_2w_2-v_3w_3$, so that $q(v)=B(v,v)$.

- A **future null segment** is an integer vector $n$ with $q(n)=0$ and $n_0>0$.
- Let $v$ satisfy $v_0>0$, $q(v)\ge 0$ and $q(v)$ even. Then $N(v)$ is the least $k$ such that $v=n_1+\dots+n_k$ with future null segments $n_j$.
- Put $D=q(v)/2$.
- $S_2$ is the set of nonnegative integers that are sums of two squares. Equivalently, $m\in S_2$ when every prime $p\equiv 3\pmod 4$ divides $m$ to an even power.

**Theorem.** Let $v\in\mathbb Z^4$ with $v_0>0$, $q(v)\ge 0$ and $q(v)$ even.

1. **(A)** $N(v)$ is defined and $N(v)\le 3$. More precisely, $N(v)=1$ if $q(v)=0$, and $N(v)\in\lbrace 2,3\rbrace$ if $q(v)>0$.
2. **(Two-segment criterion.)** Suppose $q(v)>0$. Then $N(v)=2$ if and only if some *primitive* future null vector $n$ has $B(v,n)\mid D$.
3. **(B)** If $q(v)>0$ and $D\in S_2$, then $N(v)=2$. Note that $q\in S_2\iff D\in S_2$.
4. **(C)** If $v\equiv(1,1,1,1)\pmod 2$, then $q(v)\equiv 6\pmod 8$ and $N(v)=3$. In particular $N(3,1,1,1)=3$.
5. **(D)**
   - $\mathrm{O}^+(3,1;\mathbb Z)$ equals the group of isometries of the even sublattice $L_0=\lbrace q\text{ even}\rbrace$ that preserve the future cone. Under $L_0\cong\mathrm{Herm}_2(\mathbb Z[i])$ it consists exactly of the maps $K\mapsto gKg^\ast$ and $K\mapsto g\bar Kg^\ast$ with $g\in\mathrm{GL}_2(\mathbb Z[i])$, and $N$ is constant on its orbits.
   - The orbits with $N=2$ are exactly the orbits of vectors with $q>0$ that contain a vector $(t,x)$ with $(t-x_1)\mid (t^2-|x|^2)/2$. Equivalently, the attached Hermitian form $K_v$ primitively represents a divisor of $\det K_v=D$. Equivalently, $K_v=P\thinspace\mathrm{diag}(c_1,c_2)\thinspace P^*$ with $P\in M_2(\mathbb Z[i])$ and $c_1,c_2\in\mathbb Z_{>0}$.
   - Explicitly:
     - (i) If $D\in S_2$, every orbit with $q=2D$ has $N=2$.
     - (ii) Every orbit meeting $v\equiv(1,1,1,1)\pmod 2$ has $N=3$.
     - (iii) Suppose $D$ is squarefree and all its prime factors are $\equiv 3\pmod 4$. Then $N(v)=2$ if and only if $K_v\simeq\mathrm{diag}(d,D/d)$ for some $d\mid D$, that is, $v$ lies in the orbit of $(d+D/d,\thinspace d,\thinspace 0,\thinspace -D/d)$.
     - (iv) $N=2$ is determined neither by $q$ nor by the pair ($q$, $v \bmod 2$). For example, $q(8,1,0,-7)=q(4,1,0,1)=14$, both vectors are $\equiv(0,1,0,1)\pmod 2$, and $N(8,1,0,-7)=2$ while $N(4,1,0,1)=3$.
     - (v) $N=2$ is not even determined by the genus of $K_v$, that is, by its behaviour at every prime (Proposition 13).

The engine of (A) and (B) is the following lattice statement.

**Theorem H.** Let $n\le 3$ and let $M\in\mathrm{Herm}_n(\mathbb Z[i])$ be positive definite with $\det M\in S_2$. Then $M=RR^*$ for some $R\in M_n(\mathbb Z[i])$.

**Corollary (strengthening of A).** Every positive definite $K\in\mathrm{Herm}_2(\mathbb Z[i])$ is a sum of three Hermitian squares: $K=\sum_{j=1}^3\psi_j\psi_j^*$ with $\psi_j\in\mathbb Z[i]^2$. In other words, the Hermitian lattice $I_3$ over $\mathbb Z[i]$ represents every positive definite binary Hermitian lattice.

Section 8 lists what remains open. The corollary is a known theorem of Kim and Park; Section 9 compares the proofs.

---

## 1. The Hermitian model

Let $L_0=\lbrace v\in\mathbb Z^4: q(v)\text{ even}\rbrace$. Since $x^2\equiv x\pmod 2$, we have $q(v)\equiv v_0+v_1+v_2+v_3\pmod 2$, so $L_0$ is the index-2 sublattice where the coordinate sum is even.

For $K=\begin{pmatrix}a&b\\ \bar b&d\end{pmatrix}\in\mathrm{Herm}_2(\mathbb Z[i])$ with $b=b_1+ib_2$, put
$$\Phi(K)=(a+d+b_1+b_2,\enspace a+b_1+b_2,\enspace b_2-b_1,\enspace -(d+b_1+b_2)).$$

**Lemma 1.** $\Phi:\mathrm{Herm}_2(\mathbb Z[i])\to L_0$ is a $\mathbb Z$-linear bijection with $q(\Phi(K))=2\det K$. Consequently, for $2\times 2$ matrices,
$$B(\Phi K,\Phi K')=\operatorname{tr}(\operatorname{adj}(K)\thinspace K'),\qquad \det(K+K')-\det K-\det K'=\operatorname{tr}(\operatorname{adj}(K)K').$$

*Proof.*

- The coordinate sum of $\Phi(K)$ is $2a+2b_2$, which is even, so $\Phi(K)\in L_0$.
- The inverse is $a=t+x_3$, $d=t-x_1$, $b_1=(x_1-x_2-t-x_3)/2$, $b_2=(x_1+x_2-t-x_3)/2$. Both $b_1$ and $b_2$ are integers exactly when $t+x_1+x_2+x_3$ is even.
- For the identity $q(\Phi K)=2\det K$, put $g=\begin{pmatrix}1&0\\1&1+i\end{pmatrix}$. A direct computation shows that $gKg^*=\begin{pmatrix}t+x_3&x_1+ix_2\\x_1-ix_2&t-x_3\end{pmatrix}$ where $(t,x)=\Phi(K)$. Taking determinants gives $2\det K=|\det g|^2\det K=t^2-|x|^2$.
- The pairing formula follows by polarization.
- Part 1 of the program checks all of this on boxes. $\square$

**Lemma 2 (null vectors).**

- (a) Every integer null vector lies in $L_0$.
- (b) The future null segments are exactly the vectors $\Phi(c\thinspace\varphi\varphi^*)$ with $c\in\mathbb Z_{>0}$ and $\varphi\in\mathbb Z[i]^2$ primitive (entries generating the unit ideal).
- (c) Such a vector is primitive in $\mathbb Z^4$ if and only if $c=1$.

*Proof.*

- (a) $q=0$ is even.
- (b), forward direction. Let $n$ be a future null segment and $K=\Phi^{-1}(n)$. Then $\det K=0$, so $K$ has rank $\le 1$; it is nonzero because $n\ne 0$.
  - First, $K$ is positive semidefinite. A nonzero Hermitian matrix of rank 1 is $\pm$ a PSD one. For PSD $K\ne 0$, the time coordinate is $a+d+b_1+b_2\ge a+d-\sqrt2|b|\ge a+d-\sqrt2\sqrt{ad}>0$, using $|b_1+b_2|\le\sqrt2|b|$ and $|b|^2\le ad$. Since $n_0>0$, the sign is $+$.
  - Next, the image of $K$ is a line in $\mathbb Q(i)^2$, and $\mathbb Z[i]$ is a PID. So the line meets $\mathbb Z[i]^2$ in $\mathbb Z[i]\varphi$ with $\varphi$ primitive, and $K=c\varphi\varphi^*$ with $c\in\mathbb Q_{>0}$.
  - Finally, choose $\psi$ with $\psi^*\varphi=1$ (Bézout). Then $c=\psi^*K\psi\in\mathbb Z$.
- (b), reverse direction. Every $c\varphi\varphi^*$ is integral, PSD and of rank one, so its image is a future null segment.
- (c) Suppose $\Phi(\varphi\varphi^*)/m\in\mathbb Z^4$ with $m>1$. It is null, so by (a) it lies in $L_0$, and therefore $\varphi\varphi^*/m$ is integral. Then $1/m=\psi^*(\varphi\varphi^*/m)\psi\in\mathbb Z$, which is impossible. $\square$

**Lemma 3.** If $v_0>0$ and $q(v)>0$ is even, then $K_v:=\Phi^{-1}(v)$ is positive definite with $\det K_v=D$.

*Proof.* $\det K_v=D>0$, so $K_v$ is definite. If it were negative definite, the bound in Lemma 2 applied to $-K_v$ would give $v_0<0$. $\square$

**Corollary 4.** By linearity of $\Phi$ and Lemma 2, $N(v)$ is the least $k$ such that
$$K_v=\sum_{j=1}^k c_j\varphi_j\varphi_j^*=P\thinspace\mathrm{diag}(c_1,\dots,c_k)\thinspace P^*,$$
where $P$ is the $2\times k$ matrix with columns $\varphi_j$. Since every $c\varphi\varphi^*$ is a single segment, the columns need not be primitive and the $c_j$ can be absorbed. Thus $N(v)\le k$ if and only if $K_v=P\thinspace\mathrm{diag}(c)P^*$ for some $P\in M_{2\times k}(\mathbb Z[i])$ and $c\in\mathbb Z_{>0}^k$. When $q(v)=0$, $v$ is itself a segment and $N(v)=1$. When $q(v)>0$, $N(v)\ge 2$, because a single segment has $q=0$.

## 2. The two-segment criterion

**Proposition 5.** Let $v_0>0$ and $q(v)=2D>0$. The following are equivalent.

- (a) $N(v)=2$.
- (b) There is a future null segment $n$ with $B(v,n)=D$.
- (c) There is a primitive future null $\ell$ with $B(v,\ell)\mid D$.
- (d) $K_v$ primitively represents a positive divisor of $D$, that is, $K_v[\varphi]=\varphi^*K_v\varphi\mid D$ for some primitive $\varphi$.

*Proof.*

- (a)⇒(c). Write $v=c_1\ell_1+c_2\ell_2$ with $\ell_j$ primitive. Then $2D=q(v)=2c_1c_2B(\ell_1,\ell_2)$, so $B(v,\ell_1)=c_2B(\ell_1,\ell_2)$ divides $D$.
- (c)⇒(b). Let $k=B(v,\ell)$, which is $>0$ because both vectors are future and $v$ is timelike. Put $c=D/k\in\mathbb Z_{>0}$ and $n=c\ell$.
- (b)⇒(a). We have $q(v-n)=2D-2B(v,n)=0$ and $v-n\neq 0$. Also $B(v,v-n)=2D-D=D>0$. For a future timelike $v$, a nonzero null $w$ is future exactly when $B(v,w)>0$ (reverse Cauchy–Schwarz). So $v=n+(v-n)$ is a sum of two segments.
- (c)⇔(d). By Lemma 1, $B(v,\Phi(\varphi\varphi^*))=\varphi^*\operatorname{adj}(K_v)\varphi$. Let $J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$. Then $\operatorname{adj}K=JK^{\mathsf T}J^{\mathsf T}$, hence $\operatorname{adj}(K)[\varphi]=K[\overline{J^{\mathsf T}\varphi}]$, and $\varphi\mapsto\overline{J^{\mathsf T}\varphi}$ permutes primitive vectors. By Lemma 2(c), primitive future nulls are exactly the $\Phi(\varphi\varphi^*)$ with $\varphi$ primitive. $\square$

The search in (c) is finite: $\ell_0<v_0$, because the complementary segment has positive time component. So $N$ is decidable by a bounded search.

The proof of (b)⇒(a) also gives the general identity $\det(K-c\psi\psi^*)=\det K-c\thinspace\operatorname{adj}(K)[\psi]$.

## 3. Parity

**Lemma 6.** If $\ell=(a,y)$ is a primitive future null vector, then $\ell\equiv(1,e_i)\pmod 2$ for some $i$. That is, $a$ is odd and exactly one $y_i$ is odd.

*Proof.* Suppose $a$ is even. Then $y_1^2+y_2^2+y_3^2\equiv 0\pmod 4$, which forces all $y_i$ to be even, so $\ell\equiv 0\pmod 2$ and $\ell$ is not primitive. Hence $a$ is odd and $a^2\equiv 1\pmod 8$. A sum of three squares is $\equiv 1\pmod 8$ only when exactly one term is odd: with two odd terms it is $\equiv 2\pmod 4$, and with three it is $\equiv 3\pmod 8$. $\square$

**Proposition 7.** If $v\equiv(1,1,1,1)\pmod 2$ with $v_0>0$ and $q(v)\ge 0$, then $q(v)\equiv 6\pmod 8$ and $N(v)=3$.

*Proof.*

- $q\equiv 1-3=-2\pmod 8$. So $q>0$ and $D=q/2$ is odd.
- By Lemma 6, $B(v,\ell)\equiv 1\cdot 1-1\cdot 1\equiv 0\pmod 2$ for every primitive future null $\ell$. An even number cannot divide the odd number $D$, so Proposition 5(c) fails and $N(v)\ge 3$.
- Theorem A (Section 5) gives $N(v)\le 3$.

For $(3,1,1,1)$ no theorem is needed: $(3,1,1,1)=(1,1,0,0)+(1,0,1,0)+(1,0,0,1)$. $\square$

In Hermitian terms, $(3,1,1,1)\leftrightarrow K=\begin{pmatrix}4&-2-i\\-2+i&2\end{pmatrix}$, which is an even form (both diagonal entries even) with odd determinant 3.

## 4. Binary and ternary Hermitian lattices over $\mathbb Z[i]$

In this section $h(x,y)=x^*My$ denotes the Hermitian form of a positive definite $M\in\mathrm{Herm}_n(\mathbb Q(i))$ on a $\mathbb Z[i]$-lattice $L$, and $h(x)=h(x,x)$. The determinant $\det L$ is the determinant of a Gram matrix; it is well defined because $|\det U|^2=1$ for $U\in\mathrm{GL}_n(\mathbb Z[i])$. If $x\in L$ and $L'$ is the orthogonal projection of $L$ to $x^\perp$, then $\det L'=\det L/h(x)$ when $x$ is primitive in $L$ (Schur complement in a basis starting with $x$).

**Lemma 8 (binary reduction).** Every binary positive definite Hermitian $\mathbb Z[i]$-lattice $L$, integral or not, has a basis with Gram matrix $\begin{pmatrix}\alpha&\beta\\\bar\beta&\delta\end{pmatrix}$ where:

- $\alpha=\min L$ and $\delta\ge\alpha$;
- $|\operatorname{Re}(\beta/\alpha)|\le\frac12$ and $|\operatorname{Im}(\beta/\alpha)|\le\frac12$.

Hence $|\beta|^2\le\alpha^2/2$ and $\det L\ge\alpha^2/2$, that is, $(\min L)^2\le 2\det L$.

*Proof.* Take $z_1$ of minimal norm. It is primitive, so it extends to a basis $z_1,z_2$ (PID). Replacing $z_2$ by $z_2-cz_1$ changes $\beta$ to $\beta-c\alpha$; choose $c\in\mathbb Z[i]$ nearest to $\beta/\alpha$. Then $\delta\ge\alpha$ by minimality, and $\det=\alpha\delta-|\beta|^2\ge\alpha^2-\alpha^2/2$. $\square$

**Lemma 9 (unimodular lattices of rank $\le 3$).** Every positive definite integral Hermitian $\mathbb Z[i]$-lattice of rank $n\le 3$ and determinant 1 is isometric to $I_n$.

*Proof.* It suffices to find a vector $x$ with $h(x)=1$. Then $L=\mathbb Z[i]x\perp L_1$ with $L_1=\lbrace y-h(x,y)x\rbrace$, which is integral, unimodular and of rank $n-1$, and we induct. Rank 1: $h=m|x|^2$ with $m=1$.

- **Rank 2.** By Lemma 8, $(\min L)^2\le 2$, so $\min L=1$.
- **Rank 3.** Let $m=\min L$ be attained at $x$ (primitive), and let $L'$ be the projection of $L$ to $x^\perp$, so $\det L'=1/m$.
  - **Bound on $\min L'$.** Take $y\in L$ with projection $y'\ne 0$. Write $y=y'+tx$ with $t\in\mathbb Q(i)$, and replace $y$ by $y-cx$ ($c\in\mathbb Z[i]$) so that $|t|^2\le\frac12$. Then $m\le h(y)=h(y')+|t|^2m\le h(y')+m/2$. Hence $\min L'\ge m/2$.
  - **Bound on $m$.** Lemma 8 for $L'$ gives $(m/2)^2\le 2/m$, so $m^3\le 8$ and $m\in\lbrace 1,2\rbrace$.
  - **Excluding $m=2$.** Suppose $m=2$. Then $\min L'\ge 1$ and $(\min L')^2\le 2\cdot\frac12$, so $\min L'=1$ and $\det L'=\frac12$.
    - In a reduced basis $z_1,z_2$ of $L'$ (Lemma 8): $\alpha=1$, $\delta\ge1$, $|\beta|^2\le\frac12$ and $\delta-|\beta|^2=\frac12$. This forces $\delta=1$ and $|\beta|^2=\frac12$, so $\beta=(\pm1\pm i)/2$, since $|\operatorname{Re}\beta|,|\operatorname{Im}\beta|\le\frac12$.
    - Lift $z_k$ to $y_k=z_k+t_kx\in L$ with $|t_k|^2\le\frac12$. Then $2\le h(y_k)=1+2|t_k|^2$, so $|t_k|^2=\frac12$.
    - Integrality of $h(x,y_k)=2t_k$ gives $2t_k\in\mathbb Z[i]$ with $|2t_k|^2=2$, so $2t_k=\varepsilon_k(1+i)$ for units $\varepsilon_k$.
    - Then $h(y_1,y_2)=\beta+2\bar t_1t_2=\beta+\bar\varepsilon_1\varepsilon_2(1-i)(1+i)/2=\beta+\bar\varepsilon_1\varepsilon_2\in\beta+\mathbb Z[i]$. This is not a Gaussian integer, contradicting integrality.
  - Hence $m=1$. $\square$

**Lemma 10 (descent).** Let $M\in\mathrm{Herm}_n(\mathbb Z[i])$ be positive definite, $D=\det M$, and $\pi$ a Gaussian prime with $N(\pi)\mid D$. Then there are $U\in\mathrm{GL}_n(\mathbb Z[i])$ and a positive definite $M'\in\mathrm{Herm}_n(\mathbb Z[i])$ with $\det M'=D/N(\pi)$ and
$$M=U^{-*}\thinspace\Delta\thinspace M'\thinspace\Delta^*\thinspace U^{-1},\qquad \Delta=\mathrm{diag}(1,\dots,1,\bar\pi).$$

*Proof.*

- **Step 1: find $w$.** We need a primitive $w\in\mathbb Z[i]^n$ with $Mw\equiv 0\pmod\pi$ and $N(\pi)\mid w^*Mw$. Since $\pi\mid D=\det M$, the reduction $\bar M$ over the field $F=\mathbb Z[i]/\pi$ has a nonzero kernel $W$.
  - **$\pi$ split or ramified** ($N(\pi)=p\equiv1\pmod 4$, or $N(\pi)=2$). Take any $\bar w\in W\setminus 0$. Then $w^*Mw$ is an integer divisible by $\pi$, hence by $\bar\pi$ as well, hence by $N(\pi)$. (For $\pi=1+i$: an integer divisible by $1+i$ is even.)
  - **$\pi=p\equiv 3\pmod 4$ inert, $\dim W=1$.** Take a lift and make it primitive as in the last bullet; this keeps it in the kernel mod $p$. In a basis whose last vector is this primitive lift $w$, the reduction of the Gram matrix is $\mathrm{diag}(\bar A,0)$ with $\operatorname{rank}\bar A=n-1$. So the Gram matrix is $\begin{pmatrix}A&b\\b^*&\delta\end{pmatrix}$ with $p\mid b$, $p\mid\delta$ and $\det A\not\equiv0\pmod p$. Then $D=\delta\det A-b^*\operatorname{adj}(A)b\equiv\delta\det A\pmod{p^2}$. Since $p^2=N(\pi)\mid D$, we get $p^2\mid\delta=w^*Mw$.
  - **$\pi=p$ inert, $\dim W\ge 2$.** For lifts $w_1,w_2$ of elements of $W$, the expression $\bar h(w_1,w_2)=w_1^*Mw_2/p\bmod p$ is well defined, because $Mw_k\equiv0$ and $p\mid w_1^*Mz$ when $Mw_1\equiv0$. It is a Hermitian form on $W$ over $\mathbb F_{p^2}/\mathbb F_p$. On a 2-dimensional subspace with Gram matrix $\begin{pmatrix}a&b\\\bar b&d\end{pmatrix}$: either $a=0$, or $\bar h(xe_1+e_2)=aN(x+b/a)+(d-N(b)/a)$, which vanishes for a suitable $x$ because the norm $\mathbb F_{p^2}\to\mathbb F_p$ is surjective. So there is $\bar w\ne0$ with $p^2\mid w^*Mw$.
  - **Making $w$ primitive.** Write $w=cw_0$ with $w_0$ primitive. Then $\pi\nmid c$ because $\bar w\ne 0$, so $Mw_0\equiv 0\pmod\pi$. In the split and ramified cases the divisibility of $w_0^*Mw_0$ follows as before. In the inert case $p\nmid N(c)$, so $p^2\mid w_0^*Mw_0=w^*Mw/N(c)$.
- **Step 2: change basis.** Let $U$ have last column $w_0$ (it exists because $\mathbb Z[i]$ is a PID), and put $G=U^*MU$. The last column $U^*Mw_0$ of $G$ is $\equiv0\pmod\pi$, and $N(\pi)\mid G_{nn}$.
- **Step 3: divide.** With $E=\mathrm{diag}(1,\dots,1,1/\pi)$, the matrix $M'=E^*GE$ has entries $G_{kn}/\pi$, $G_{nk}/\bar\pi$, $G_{nn}/N(\pi)$ in the last row and column, so $M'$ is integral. Moreover $\det M'=D/N(\pi)$ and $M=U^{-*}E^{-*}M'E^{-1}U^{-1}$ with $E^{-*}=\Delta$. $\square$

**Proof of Theorem H.** Induct on $D=\det M$; $D=1$ is Lemma 9. For $D>1$ pick a prime $p\mid D$.

- If $p=2$ or $p\equiv1\pmod 4$, let $\pi$ be a Gaussian prime of norm $p$.
- If $p\equiv 3\pmod 4$, then $v_p(D)\ge 2$ because $D\in S_2$; let $\pi=p$, so $N(\pi)=p^2\mid D$.

Lemma 10 gives $M'$ with $\det M'=D/N(\pi)\in S_2$. By induction $M'=R'R'^*$, and then $M=RR^*$ with $R=U^{-*}\Delta R'$. $\square$

The proof is constructive. Part 5 of the program runs it with exact Gaussian-integer arithmetic and verifies $RR^*=M$ on every instance it treats.

## 5. Proofs of A and B

**B.** Let $q(v)>0$ with $D\in S_2$. By Lemma 3 and Theorem H ($n=2$), $K_v=RR^*=\psi_1\psi_1^*+\psi_2\psi_2^*$, where $\psi_1,\psi_2$ are the columns of $R$. Both columns are nonzero: if one vanished, $K_v$ would have rank 1, but $\det K_v=D\ne 0$. By Corollary 4, $N(v)\le 2$, and $N(v)\ge 2$ since $q>0$. For the equivalence $q\in S_2\iff D\in S_2$: $q=2D$, and the factor 2 does not change membership in $S_2$. $\square$

**A.** If $q(v)=0$, then $N(v)=1$. Otherwise $K=K_v$ is positive definite (Lemma 3). The ternary form $M=K\oplus\langle D\rangle$ has $\det M=D^2\in S_2$, so by Theorem H ($n=3$) $M=RR^*$. Let $P$ be the first two rows of $R$. The upper-left block of $RR^*$ is $PP^*=K$, so $K=\sum_{j=1}^3\psi_j\psi_j^*$ with $\psi_j$ the columns of $P$. Discard zero columns and apply Corollary 4: $N(v)\le 3$. $\square$

Alternatively one can use $K\oplus\langle s\rangle$, where $s$ is the product of the primes $p\equiv3\pmod 4$ with $v_p(D)$ odd; its determinant $Ds$ lies in $S_2$.

The decomposition is explicit. For $v=(3,1,1,1)$ it returns three segments. For $v=(4,0,1,3)$, criterion 5(c) with $\ell=(1,0,0,1)$ gives $B(v,\ell)=1\mid 3$, so $v=3(1,0,0,1)+(1,0,1,0)$ and $N=2$.

## 6. Orbits

**Lemma 11.** Every isometry of $L_0$ extends to an isometry of $\mathbb Z^{3,1}$. Hence $\mathrm{O}^+(3,1;\mathbb Z)=\mathrm{O}^+(L_0)$, where $\mathrm O^+$ denotes the isometries preserving the future cone.

*Proof.*

- $L_0$ is even and contains $2\mathbb Z^4$ and all $e_j\pm e_k$. So $L_0^\#=\lbrace w\in\tfrac12\mathbb Z^4:\text{all coordinates congruent mod }\mathbb Z\rbrace =\mathbb Z^4+\mathbb Zh$ with $h=(\tfrac12,\tfrac12,\tfrac12,\tfrac12)$.
- $L_0^\#/L_0$ has order 4, with classes $0$, $e_1$, $h$ and $h+e_1$. The discriminant form $q\bmod 2\mathbb Z$ takes the values $0,1,\tfrac32,\tfrac32$ on them.
- An isometry of $L_0$ induces an automorphism of the discriminant form. It therefore fixes the unique class with value 1, namely $e_1+L_0$, and so it preserves $L_0\cup(e_1+L_0)=\mathbb Z^4$. $\square$

**Consequences.**

- For $g\in\mathrm{GL}_2(\mathbb Z[i])$, the map $K\mapsto gKg^*$ preserves $\det$ and positive semidefiniteness. Via $\Phi$ it is therefore an element of $\mathrm O^+(L_0)=\mathrm O^+(3,1;\mathbb Z)$. So is $K\mapsto\bar K$.
- $\mathrm O^+(3,1;\mathbb Z)$ permutes the future null segments, so $N$ is constant on its orbits.
- $\mathrm{GL}_2(\mathbb Z[i])$ acts transitively on primitive $\varphi$ (a primitive vector extends to a basis). By Lemma 2(c), $\mathrm O^+(3,1;\mathbb Z)$ is therefore transitive on primitive future null vectors.

**Theorem D.** Let $v_0>0$ and $q(v)=2D>0$.

1. $N(v)=2$ if and only if the orbit $\mathrm O^+(3,1;\mathbb Z)\thinspace v$ contains a vector $(t,x)$ with $(t-x_1)\mid (t^2-|x|^2)/2$.
2. Equivalently, $K_v$ is $\mathrm{GL}_2(\mathbb Z[i])$-equivalent to $\begin{pmatrix}d&\beta\\\bar\beta&(D+N(\beta))/d\end{pmatrix}$ with $d\mid D$ and $d\mid N(\beta)$.
3. Equivalently, $K_v=P\thinspace\mathrm{diag}(c_1,c_2)P^*$ with $P\in M_2(\mathbb Z[i])$ and $c_1,c_2\in\mathbb Z_{>0}$.

*Proof.*

- Part 1: by transitivity, move the primitive $\ell$ of Proposition 5(c) to $\ell_0=(1,1,0,0)=\Phi(E_{11})$; then $B(v,\ell_0)=t-x_1$.
- Part 2: move the primitive $\varphi$ of 5(d) to $e_1$; then $K_v\simeq\begin{pmatrix}d&\beta\\\bar\beta&e\end{pmatrix}$ with $de-N(\beta)=D$.
- Part 3 is Corollary 4. $\square$

**Explicit cases.**

- (i) If $D\in S_2$, then $N=2$ for every orbit (Theorem B).
- (ii) If $v\equiv(1,1,1,1)\pmod 2$, then $N=3$ (Proposition 7). Note that $v\bmod 2$ is an orbit invariant only up to the action of $\mathrm O^+$ on $L_0/2\mathbb Z^4$; the proposition concerns the vector itself, and $N$ is constant along its orbit.
- (iii) **$D$ squarefree with all primes $\equiv 3\pmod 4$.** Let $d\mid D$ be primitively represented, so $K\simeq\begin{pmatrix}d&\beta\\\bar\beta&e\end{pmatrix}$ with $d\mid N(\beta)=\beta\bar\beta$. Every prime $p\mid d$ is inert in $\mathbb Z[i]$, so $p\mid\beta$. Since $d$ is squarefree, $d\mid\beta$. The base change $e_2\mapsto e_2-(\beta/d)e_1$ then gives $K\simeq\mathrm{diag}(d,D/d)$, and the converse is clear. So $N(v)=2$ if and only if $v$ lies in the orbit of $\Phi(\mathrm{diag}(d,D/d))=(d+D/d,\thinspace d,\thinspace 0,\thinspace -D/d)=d(1,1,0,0)+(D/d)(1,0,0,-1)$ for some $d\mid D$.
  - For $D=p$ prime, exactly the orbit of $(p+1,1,0,-p)$ has $N=2$.
  - The number of classes with $\det=p$ grows with $p$. A lower bound comes from the number of distinct theta series up to $2p$ among reduced forms: 3 for $p=7$, 5 for $p=19$, 8 for $p=31$ and 16 for $p=83$ (Part 7 of the program). In each case exactly one class has $N=2$, so most classes have $N=3$.
- (iv) **Not a function of $q$ or of $(q,v\bmod 2)$.**
  - $q=6$: $N(3,1,1,1)=3$ and $N(4,0,1,3)=2$.
  - $q=14$: $(8,1,0,-7)\leftrightarrow\mathrm{diag}(1,7)$ has $N=2$. $(4,1,0,1)\leftrightarrow\begin{pmatrix}5&-2-2i\\-2+2i&3\end{pmatrix}$ has $N=3$. Both vectors are $\equiv(0,1,0,1)\pmod 2$.
  - Hand check of $N(4,1,0,1)=3$. Here $D=7$, so one would need a primitive $\ell$ with $\ell_0\le3$ and $B(v,\ell)\in\lbrace1,7\rbrace$. Primitive nulls of time 1 give $B\in\lbrace 3,4,5\rbrace$. There are none of time 2. Those of time 3 are the signed permutations of $(3;1,2,2)$ and give $B\ge 12-4=8$.
- **Every even $q>0$ has an $N=2$ orbit**: $(D+1,1,0,-D)=(1,1,0,0)+D(1,0,0,-1)$.

**Proposition 12 (the whole group).** Under $\Phi$ the group $\mathrm O^+(3,1;\mathbb Z)$ consists exactly of the maps $K\mapsto gKg^\ast$ and $K\mapsto g\bar Kg^\ast$ with $g\in\mathrm{GL}_2(\mathbb Z[i])$. So two vectors lie in one orbit exactly when their forms are equivalent under these maps.

*Proof.* All these maps lie in $\mathrm O^+(3,1;\mathbb Z)$ by the consequences of Lemma 11, and they form a group. It remains to generate $\mathrm O^+(3,1;\mathbb Z)$ by maps of this kind.

- **Generators.** For $r$ with $q(r)\in\lbrace-1,-2\rbrace$ let $\sigma_r(v)=v-\frac{2B(v,r)}{q(r)}r$ be the reflection in $r$. Take $r_1=e_1-e_2$, $r_2=e_2-e_3$, $r_3=e_3$ and $r_4=e_0-e_1-e_2-e_3$. The first three reflections generate the signed permutations of the space coordinates. Let $h\in\mathrm O^+(3,1;\mathbb Z)$ and $w=h(e_0)$, so $q(w)=1$ and $w_0\ge1$. By signed permutations we may assume $w_1,w_2,w_3\le0$. Then $\sigma_{r_4}$ changes $w_0$ to $2w_0-(|w_1|+|w_2|+|w_3|)$. If $w_0>1$, at least two $w_j$ are nonzero, because $w_0^2-x^2=1$ has no integer solution with $w_0>1$. So $(|w_1|+|w_2|+|w_3|)^2\ge w_1^2+w_2^2+w_3^2+2=w_0^2+1$, and $\sigma_{r_4}$ strictly lowers $w_0$. The new value is positive because reflections in vectors of negative norm preserve the future cone. After finitely many steps $w=e_0$. The elements that fix $e_0$ are the signed permutations. Hence the four reflections generate the group.
- **Each generator has the required form.** $\sigma_{r_k}$ corresponds to $K\mapsto g_k\bar Kg_k^\ast$ with

$$
g_1=\begin{pmatrix}-1&0\\1&1\end{pmatrix},\quad g_2=\begin{pmatrix}-1&i\\0&-1\end{pmatrix},\quad g_3=\begin{pmatrix}-1&-1+i\\0&-i\end{pmatrix},\quad g_4=\begin{pmatrix}-1&0\\-2i&-1\end{pmatrix}.
$$

  Both sides are $\mathbb Z$-linear in $K$, so it is enough to compare them on the basis $\begin{pmatrix}1&0\\0&0\end{pmatrix},\begin{pmatrix}0&0\\0&1\end{pmatrix},\begin{pmatrix}0&1\\1&0\end{pmatrix},\begin{pmatrix}0&i\\-i&0\end{pmatrix}$. Part 8 of the program does this exactly. $\square$

**Proposition 13 (local data do not decide).** Let $K_1=\mathrm{diag}(1,7)$ and $K_2=\begin{pmatrix}3&-1-i\\-1+i&3\end{pmatrix}$, so that $\Phi(K_1)=(8,1,0,-7)$ and $\Phi(K_2)=(4,1,0,-1)$. The two forms are isometric over $\mathbb Z_p[i]$ for every prime $p$, but $N(8,1,0,-7)=2$ and $N(4,1,0,-1)=3$.

*Proof.* Put

$$
S_3=\begin{pmatrix}-4-2i&-1\\2-3i&1+i\end{pmatrix},\qquad S_5=\begin{pmatrix}-8-2i&-1\\1-2i&3-i\end{pmatrix}.
$$

Then $S_3K_1S_3^\ast=9K_2$ with $\det S_3=-9i$, and $S_5K_1S_5^\ast=25K_2$ with $\det S_5=-25$ (checked exactly in Part 8). So $T_3=S_3/3$ satisfies $T_3K_1T_3^\ast=K_2$ and has determinant $-i$. It lies in $\mathrm{GL}_2(\mathbb Z_p[i])$ for every $p\ne3$. In the same way $S_5/5$ lies in $\mathrm{GL}_2(\mathbb Z_p[i])$ for every $p\ne5$. Every prime is covered. The form $K_1$ represents $1$ primitively, so $N(8,1,0,-7)=2$. The reflection of the third space coordinate maps $(4,1,0,-1)$ to $(4,1,0,1)$, for which $N=3$ was shown in (iv). $\square$

## 7. What was computed

The program [light-paths-with-fewest-segments.py](light-paths-with-fewest-segments.py) uses exact integer arithmetic. Floating-point numbers only bound the ranges of searches, with a margin.

- Part 1: $\Phi$, its inverse and the identity for $gKg^\ast$ on the boxes $|a|,|d|,|b_k|\le3$ and $|v_k|\le5$.
- Part 2: brute force over all 2588 vectors with $q>0$ even and $1\le t\le8$, against the sets of sums of one, two and three null vectors. The largest $N$ is 3. The criteria (b), (c) and (d) of Proposition 5 agree with the brute force on every vector, and so do B and the family with four odd coordinates.
- Part 3: the four values $N(3,1,1,1)=3$, $N(4,0,1,3)=2$, $N(8,1,0,-7)=2$ and $N(4,1,0,1)=3$.
- Part 4: all even vectors with $q>0$ and $t\le28$ up to signs and permutations. There are 9101, and 3988 of them need three segments.
- Part 5: the descent of Theorem H. It is run in rank 2 for all 605 reduced forms with $D\le60$ and $D\in S_2$, and in rank 3 for all reduced forms with $D\le30$ and five larger vectors. Every run checks $RR^\ast=M$ and that the columns give future null vectors with sum $v$.
- Part 6: for squarefree $D\le150$ with all primes $\equiv3\pmod4$ (1544 reduced forms), every primitively represented divisor splits off orthogonally, and $N=2$ holds exactly for the diagonal forms.
- Part 7: the theta series behind the class counts in (iii).
- Part 8: the four reflections of Proposition 12 and the two matrices of Proposition 13.

A second reader compared the criterion with separate programs for all 11859 even vectors with $q\ge0$ and $t\le30$ up to signs and permutations: 93 need one segment, 6556 two and 5210 three. That reader also searched directly for the matrix $R$ of Theorem H, without the descent, for all 750 reduced binary forms with $D\le150$, $D\in S_2$, and for 13105 ternary forms.

## 8. What remains open

- A closed description of the orbits with $N=2$ for general $D$. By Proposition 13 it cannot use the genus alone.
- The exact number of classes with $\det=p$. The counts in (iii) are lower bounds.

## 9. Literature

- The identification of $\mathbb Z^{3,1}$ (more precisely of $L_0$) with integral binary Hermitian forms over $\mathbb Z[i]$, with $\mathrm{PSL}_2(\mathbb Z[i])$ acting, is the classical Picard–Bianchi picture of hyperbolic 3-space (see Elstrodt–Grunewald–Mennicke, *Groups Acting on Hyperbolic Space*, Springer 1998).
- The corollary is a known theorem. M.-H. Kim and P.-S. Park, "2-universal Hermitian lattices over imaginary quadratic fields", [arXiv:0810.1342](https://arxiv.org/abs/0810.1342), Theorem 2, prove that $\langle1,1,1\rangle$ over $\mathbb Q(\sqrt{-1})$ represents every positive definite binary Hermitian lattice. Their proof combines class number one with results on local representations. The descent of Section 4 is an elementary and constructive alternative. Theorem H itself, with square $R$ and the condition $\det M\in S_2$, was not found stated in this form. The search was short, and no priority is claimed.
- Theorem H is the Hermitian analogue of the theorems of Mordell and Ko on positive definite integral quadratic forms as sums of squares of linear forms (L. J. Mordell, Quart. J. Math. Oxford 1 (1930); Chao Ko, Quart. J. Math. Oxford 8 (1937)).
- The generation of $\mathrm O^+(3,1;\mathbb Z)$ by four reflections is due to Vinberg. The proof above is the usual descent.
- The book cites A. Schild, Canad. J. Math. 1 (1949) 29–47, with an appendix by Coxeter, for the existence of null decompositions. That paper was not compared with the statements here.
