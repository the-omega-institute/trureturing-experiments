# Prime queries with wrong answers, and decoding a height by sorting

This note supports the passages of [section 38.18.4](https://github.com/the-omega-institute/trureturing-books/blob/f04267c2f5d621fd8e78449435de9baca3a35388/books/quantum-geometry/en/ch38-s18-taiji-clifford-hopf-and-sixty-four-hexagram-fractran-gates.md) of *Geometric Intuition for Quantum Computing* on the shortest prime queries, the phase window, sorted decoding, phase bands that cross a sorting boundary, branch bits, a reference exposure, two exposures with one gate, and the sign of an ordered cross product. The results are written proofs. They treat the height as a continuous variable. The program `prime-queries-and-sorted-decoding.py` checks the gate tables exactly and the formulas numerically.

## 0. The model

The 64 gates are the addresses $N\mid30030$ of the [note on address bits](route-address-bits.md), with $x_p=1$ for $p\nmid N$. For the input $e^{i\phi/2}$ the optical reading of a gate $g$ is the unit vector

$$
v_g(\phi)=\cos\phi\;w_g+\sin\phi\;m_g,
$$

where $n=u_ai\bar u_a$, $w_g=u_a\bar u_b\,i\,u_b\bar u_a$ and $m_g=n\times w_g$. The ordered pair $(w_g,m_g)$ is the *frame* of $g$. It consists of two signed coordinate axes. There are 16 frames, each for four gates, and every frame lies in the plane of $e_1,e_2$ or of $e_1,e_3$. The optical error has Euclidean norm at most $\eta$.

A *fixed query* asks $k_p$ times whether $p\mid N$, for $p=2,3,5,7,11,13$. At most $r$ of all answers may be wrong. Two gates can give the same wrong answers if and only if the Hamming distance of their correct answers is at most $2r$. Such pairs are called *compatible*. For two gates put

$$
M=\begin{pmatrix}w\cdot w'&w\cdot m'\\m\cdot w'&m\cdot m'\end{pmatrix}.
$$

It has at most one non-zero entry in each row and column, and its entries are $0,\pm1$. The gates have the same frame if and only if $M$ is the identity.

## 1. The shortest queries

**Proposition 1.** The four gates of each frame can be told apart in spite of $r$ wrong answers if and only if all their answer words have mutual distances at least $2r+1$. The smallest number of queries is $3r+2$. In the order $(2,3,5,7,11,13)$ the shortest queries are exactly $(0,0,0,\cdot,\cdot,\cdot)$ with a permutation of $(r,r+1,r+1)$, and $(1,0,0,r+1,r,r)$.

*Proof.* One yes–no answer separates at most 4 of the 6 pairs of a frame. So $4n\ge6(2r+1)$ and $n\ge3r+2$. The differences of addresses with the same frame are, in the order of the primes, the eight vectors

$$
000101,\;000110,\;101011,\;101101,\;101110,\;110011,\;110101,\;110110 .
$$

Write the numbers of queries as $(x,y,z,a,b,c)$ and $m=2r+1$. The conditions are equivalent to $a+b\ge m$, $a+c\ge m$ and $x+\min(y,z)+b+c\ge m$, since the others follow from the first two. Add them: $2(a+b+c)+x+\min(y,z)\ge6r+3$. If the total is $3r+2$, then $2(a+b+c)=6r+4-2(x+y+z)$ and so $x+2y+2z-\min(y,z)\le1$. This gives $y=z=0$ and $x\le1$. For $x=1$ all inequalities are equalities, and $b=c=r$, $a=r+1$. For $x=0$ we have $a+b+c=3r+2$ and all pair sums are at least $2r+1$, so each number is at most $r+1$. These are the permutations of $(r,r+1,r+1)$. All four queries satisfy the conditions. $\square$

**Compatible frames.** For each of the four queries the counts are $k=rk^1+k^0$. For a difference $\delta$ of addresses, the condition $k\cdot\delta\le2r$ does not depend on $r$ for $r\ge2$, because $k^1\cdot\delta\in\lbrace0,1,2,3\rbrace$ and $0\le k^0\cdot\delta\le2$. The program lists the matrices $M$ of all compatible pairs for $r=0,1,2$. So the following facts hold for every $r\ge0$ and each of the four queries.

- (F1) No compatible pair of different gates has the same frame. So $M$ is never the identity.
- (F2) There are compatible pairs with $M$ equal to each of the four matrices with a single entry $\pm1$ on the diagonal, and with $M=\begin{pmatrix}1&0\\0&-1\end{pmatrix}$. For the last matrix the answer words can even be equal.
- (F3) There are compatible pairs with $M=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ and with its negative. For the former the smallest distance of the answer words is exactly $r$.
- (F4) There are pairs with equal answer words whose $M$ has the single non-zero entry $m\cdot w'=1$. Their addresses differ only at the prime $3$ or only at the prime $5$.

**One known phase.** Let $c=\cos\phi$, $s=\sin\phi$, $cs\ne0$, $|c|\ne|s|$. By (F1)–(F3) the inner product of two compatible readings is at most $\max(c^2,s^2,2|cs|)$, since $c^2-s^2$ and the other cases are smaller, and each value occurs. So the least squared distance is

$$
2\min\bigl(c^2,s^2,(|c|-|s|)^2\bigr)>0 .
$$

Two compatible gates are confused by an error of half the least distance, and by no smaller error.

## 2. The phase known only up to a window

**Proposition 2.** Let the phase lie in $[\ell,u]\subset[0,\frac\pi4]$, and let the two gates of a compatible pair have arbitrary phases in this window. The least distance of the two readings is $\sqrt2\min(\sin\ell,\cos u-\sin u)$. So the sharp optical error radius is $\min(\sin\ell,\cos u-\sin u)/\sqrt2$.

*Proof.* The inner product of the readings is

$$
M_{11}\cos\phi\cos\phi'+M_{12}\cos\phi\sin\phi'+M_{21}\sin\phi\cos\phi'+M_{22}\sin\phi\sin\phi',
$$

and all products of cosine and sine are non-negative. Let $M_{11}=1$. By (F1) $M_{22}\le0$, so the value is at most $\cos^2\ell$, and the squared distance is at least $2\sin^2\ell$. If $M_{11}\le0$ and $M_{12}=M_{21}=0$, the value is at most $\sin^2u\le\sin2u$. In all other cases it is at most $\cos\phi\sin\phi'+\sin\phi\cos\phi'=\sin(\phi+\phi')\le\sin2u$, and the squared distance is at least $2-2\sin2u=2(\cos u-\sin u)^2$. Both bounds are attained at $\phi=\phi'=\ell$ and $\phi=\phi'=u$ by (F2) and (F3). $\square$

If the window has a fixed width $\Delta$ and may be moved, $\sin\ell$ increases and $\cos u-\sin u$ decreases with $\ell$. The best position makes them equal: $\sin\ell=\cos(\ell+\Delta)-\sin(\ell+\Delta)$, that is

$$
\tan\ell=\frac{\cos\Delta-\sin\Delta}{1+\cos\Delta+\sin\Delta}.
$$

## 3. Sorted decoding of the height

Let $S$ sort the absolute values of the three coordinates in decreasing order. By the rearrangement inequality $\|S(a)-S(b)\|\le\|a-b\|$. If $\phi\in[0,\frac\pi4]$, then $S(v_g(\phi))=(\cos\phi,\sin\phi,0)$ for all gates.

Let $\phi(t)=2\arctan\frac1{2t}+\alpha$ stay in $[0,\frac\pi4]$ for $T\le t\le2T$. Put $\delta=2\arcsin(\min(1,\eta))$. The distance of $(\cos\phi,\sin\phi)$ and $(\cos\phi',\sin\phi')$ is at most $2\eta$ if and only if $|\phi-\phi'|\le\delta$.

**Proposition 3.** The smallest possible worst-case error of the height is half the largest $|t-t'|$ with $|\phi(t)-\phi(t')|\le\delta$, for every $\eta$. It is attained by the midpoint of the set of heights that are compatible with the sorted reading.

*Proof.* Two heights compatible with the same sorted reading have clean sorted readings at distance at most $2\eta$. So the midpoint has at most the stated error. Conversely, for two such heights and one and the same gate, the midpoint of the two readings is a common report, and the answer words are equal. Any estimate is wrong by at least half the difference for one of them. $\square$

The shift $\alpha$ does not matter, so this is the value for a single known curve. The noise may be so large that the gate is not determined.

## 4. A band that crosses a sorting boundary

Let the boundary be $0$ and the band be in $[-\frac\pi4,\frac\pi4]$, or let the boundary be $\frac\pi4$ and the band be in $[0,\frac\pi2]$. The band crosses it at the height $t_0$. Put $\theta(t)=2\arctan\frac1{2t}$, $\theta_0=\theta(t_0)$, $A=\theta(T)-\theta_0$, $B=\theta_0-\theta(2T)$, $L(u)=\theta^{-1}(\theta_0+u)$ for $0\le u\le A$ and $R(v)=\theta^{-1}(\theta_0-v)$ for $0\le v\le B$. Let $z(t)=\theta(t)-\theta_0$ be the signed deviation.

**Reflection.** For boundary $0$ and $M=\operatorname{diag}(1,-1)$, and for boundary $\frac\pi4$ and $M=\begin{pmatrix}0&1\\1&0\end{pmatrix}$, the inner product of the two readings is $\cos(z+z')$. For the same gate it is $\cos(z-z')$. By (F2) and (F3) both are compatible. The sorted reading depends only on $|z|$, and two sorted readings have the angle $||z|-|z'||$. So two heights can share a complete observation if and only if $|z-z'|\le\delta$ or $|z+z'|\le\delta$.

**Proposition 4.** The smallest possible worst-case error of the height is

$$
\tfrac12\max\Bigl\lbrace R(\min(B,A+\delta))-L(\min(A,B+\delta)),\;R(B)-R(\max(0,B-\delta))\Bigr\rbrace .
$$

*Proof.* As in Proposition 3 the error is half the largest difference of two heights that can share an observation. For heights $L(u),R(v)$ on different sides the condition is $|u-v|\le\delta$, since $|u+v|\le\delta$ is stronger. $R$ increases and $L$ decreases, and $v=\min(B,A+\delta)$, $u=\min(A,B+\delta)$ are the largest admissible values and are admissible together. This is the first term. The function $\theta^{-1}(x)=\frac12\cot\frac x2$ is decreasing and convex. So among pairs on the late side the difference is largest at the end $v=B$. This is the second term. On the early side it is largest for the pair $u=0$ and $u=\min(A,\delta)$. This pair is $L(u),R(0)$ and is contained in the first term. $\square$

For $A,B>0$ the first term is positive even at $\eta=0$.

**Branch bits.** Append $m$ repeated bits that tell on which side of $t_0$ the height lies. All answers share the budget of $r$ errors.

**Proposition 5.** At $\eta=0$ the smallest $m$ that removes all ambiguity of the height is $2r+1$ for boundary $0$ and $r+1$ for boundary $\frac\pi4$. If $m\ge2r+1$, the sharp error for every $\eta$ is the larger one of the errors of the two sides decoded separately.

*Proof.* At $\eta=0$ different heights with the same reading have $z'=-z\ne0$. For boundary $0$ the readings of a pair with $M=\operatorname{diag}(1,-1)$ agree, and the answer words can be equal by (F2). The $m$ bits must then differ in more than $2r$ places. For boundary $\frac\pi4$ let $\phi=\frac\pi4+u$, $\phi'=\frac\pi4-u$. The width of the band $\theta(T)-\theta(2T)$ is at most $2(\arctan\sqrt2-\arctan\frac1{\sqrt2})<0.68$, so $\phi<\frac\pi2$ and $\cos\phi,\sin\phi$ are different and not zero. The readings agree only if $w'=m$ and $m'=w$. By (F3) the answer words have the least distance $r$, and we need $r+m>2r$. If $m\ge2r+1$, the bits determine the side, and on one side the sorted reading determines $|z|$ as in Proposition 3. $\square$

**Proposition 6.** Let the boundary be $\frac\pi4$, $r\ge1$ and $r+1\le m\le2r$. Put $f(x)=\cos(\frac\pi4-x)$ and $\eta_\ast=\sqrt{(1-f(A)f(B))/2}$. For $\eta<\eta_\ast$ the sharp error is that of Proposition 3, half the largest $|t-t'|$ with $|z(t)-z(t')|\le\delta$. For $\eta\ge\eta_\ast$ it is $T/2$.

*Proof.* Two heights on different sides need gates whose answer words have a distance at most $2r-m\le r-1$. By (F3) $M_{12}=M_{21}=1$ is excluded. Let $\phi=\frac\pi4+u$ and $\phi'=\frac\pi4-v$. If $M_{11}=1$ or $M_{22}=1$, the inner product is at most $\cos\phi\cos\phi'+\sin\phi\sin\phi'=\cos(u+v)$. Otherwise it is at most $\max(\sin\phi\cos\phi',\cos\phi\sin\phi')=\sin\phi\cos\phi'=f(u)f(v)$. By (F4) this value occurs with equal answer words. So the largest inner product is $\max(\cos(u+v),f(u)f(v))$. The function $f$ increases on $[0,\frac\pi4]$. For $\eta<\eta_\ast$ the second value would need $2-2f(u)f(v)\le4\eta^2<2-2f(A)f(B)$, which is impossible. So only the condition $u+v=|z-z'|\le\delta$ remains, and on one side the sorted reading gives the same condition. At $\eta\ge\eta_\ast$ the two ends $T$ and $2T$ of the band can share an observation, and the error is $T/2$, the largest possible value for an optimal decoder. $\square$

## 5. A reference exposure

Now the actual deviation is $z(t)+\beta$ with an unknown offset $|\beta|\le\epsilon$. All possible values stay in the two sectors. A reference exposure uses a known gate and a known nominal phase and has the same $\beta$, and its possible phases stay in one sector. The errors are at most $\eta$ and $\eta_{\rm ref}$, with the angles $\delta$ and $\delta_{\rm ref}=2\arcsin(\min(1,\eta_{\rm ref}))$.

**Proposition 7.** Two heights $t,s$ can share the complete observation if and only if

$$
|z(t)-z(s)|\le\delta+\min(2\epsilon,\delta_{\rm ref})\quad\text{or}\quad|z(t)+z(s)|\le\delta+2\epsilon .
$$

*Proof.* Let the offsets be $\beta,\beta'$. The reference reports can agree if and only if $|\beta-\beta'|\le\delta_{\rm ref}$. The target reports can agree if and only if $|z(t)-z(s)+\beta-\beta'|\le\delta$ or $|z(t)+z(s)+\beta+\beta'|\le\delta$, by the section on reflection. In the first case $\beta-\beta'$ takes exactly the values with $|\beta-\beta'|\le\min(2\epsilon,\delta_{\rm ref})$. In the second case $\beta+\beta'$ takes all values up to $2\epsilon$ in absolute value, already with $\beta=\beta'$, which the reference does not restrict. $\square$

## 6. Two exposures of one gate

Let the boundary be $\frac\pi4$ with a known calibration. The same gate is exposed at $\phi-a$ and $\phi+a$, $0<a<\frac\pi4$, and all these phases lie in $[0,\frac\pi2]$. Let $V_\pm$ be the readings, $v=\cos\phi\,w+\sin\phi\,m$ and $t=-\sin\phi\,w+\cos\phi\,m$. Then

$$
\mathsf A=\frac{V_++V_-}{\sqrt2}=\sqrt2\cos a\;v,\qquad \mathsf B=\frac{V_+-V_-}{\sqrt2}=\sqrt2\sin a\;t .
$$

The report is $(\mathsf A,\lambda\mathsf B)$, $0\le\lambda\le1$, with a joint error of norm at most $\eta$. Put $L^2=\cos^2a+\lambda^2\sin^2a$ and $K=\cos^2a-\lambda^2\sin^2a$.

**Proposition 8.** Over compatible gates (including equal ones) the least squared distance of two reports with the deviations $z,z'$ is

$$
4\bigl[L^2-\max\lbrace L^2\cos(z-z'),\;K\cos(z+z')\rbrace\bigr].
$$

Reports with exchanged axes first become confusable at $\eta=\sqrt2\,\lambda\sin a$. Below this value the sharp error of the height is that of Proposition 3 with $\eta/(\sqrt2L)$ in place of $\eta$.

*Proof.* Each report has the squared norm $2L^2$. So the squared distance is $4L^2-2E$ with

$$
E=\mathsf A\cdot\mathsf A'+\lambda^2\mathsf B\cdot\mathsf B'=\tfrac{1+\lambda^2}2(V_+\cdot V_+'+V_-\cdot V_-')+\tfrac{1-\lambda^2}2(V_+\cdot V_-'+V_-\cdot V_+').
$$

All coefficients of $V_\pm$ along $w,m$ are non-negative. So $E=\sum_{ij}M_{ij}E_{ij}$ with $E_{ij}\ge0$. Since $M$ is a signed partial permutation, $E\le\max(E_{11}+E_{22},E_{12}+E_{21})$. The first sum is the value for equal frames, $v\cdot v'=t\cdot t'=\cos(z-z')$, that is $2L^2\cos(z-z')$. The second is the value for exchanged axes, $v\cdot v'=\cos(z+z')$ and $t\cdot t'=-\cos(z+z')$, that is $2K\cos(z+z')$. Both occur, by (F3). The second one gives a squared distance of at least $4(L^2-K)=8\lambda^2\sin^2a$, with equality at $z'=-z$. If $4\eta^2$ is smaller, only equal frames remain, and $4L^2(1-\cos(z-z'))\le4\eta^2$ means $2\sin\frac{|z-z'|}2\le2\cdot\frac\eta{\sqrt2L}$. $\square$

For $\lambda=1$ and a nominal band of width $\Delta$ around $\frac\pi4$ the largest admissible $a$ is $\frac\pi4-\frac\Delta2$, and the radius is $\sqrt2\sin(\frac\pi4-\frac\Delta2)=\sqrt{1-\sin\Delta}$.

## 7. The sign of the ordered cross product

Suppose the instrument also gives the exact sign of $\nu\cdot(\mathsf A\times\lambda\mathsf B)$ for a fixed unit normal $\nu$, with $\lambda>0$. Put $\kappa_1=\sqrt2\cos a$ and $\kappa_2=\sqrt2\lambda\sin a$, so the columns are $\kappa_1v,\kappa_2t$ and $\kappa_1\ge\kappa_2$.

**Proposition 9.** (a) The smallest perturbation of the two columns, in the joint Euclidean norm, for which the sign is undefined is the smaller singular value of the two columns projected to the plane orthogonal to $\nu$.

(b) Let the band of $\phi$ contain $\frac\pi4$, and let $\varsigma$ be the smallest distance of its points from $0$ and $\frac\pi2$. For the worst gate and the worst phase, $\nu=(0,1,1)/\sqrt2$ is a best normal. Its radius $\varrho$ satisfies

$$
\varrho^2=\tfrac12\Bigl(\tau-\sqrt{\tau^2-2\kappa_1^2\kappa_2^2}\Bigr),\qquad\tau=\kappa_1^2\bigl(1-\tfrac12\sin^2\varsigma\bigr)+\kappa_2^2\bigl(1-\tfrac12\cos^2\varsigma\bigr).
$$

(c) For $a=\sigma/T$ with fixed $\sigma,\lambda$, and the band of the heights $[T,2T]$ around $\frac\pi4$, $\varrho=\dfrac{2\lambda\sigma}{\sqrt3\,T}+O(T^{-2})$.

*Proof.* (a) The triple product vanishes if and only if the projected columns are linearly dependent. The distance of a matrix with two columns to the matrices of rank at most one is its smaller singular value, in the norm of the entries. The component of the perturbation along $\nu$ does not help.

(b) Let $\varrho^2$ be a squared radius below $\kappa_2^2$. The Gram matrix of the projected columns is $\operatorname{diag}(\kappa_1^2,\kappa_2^2)-pp^{\mathsf T}$ with $p=(\kappa_1\nu\cdot v,\kappa_2\nu\cdot t)$. It is at least $\varrho^2$ if and only if

$$
\mathcal U(\nu\cdot v)^2+\mathcal V(\nu\cdot t)^2\le1,\qquad\mathcal U=\frac{\kappa_1^2}{\kappa_1^2-\varrho^2}\le\mathcal V=\frac{\kappa_2^2}{\kappa_2^2-\varrho^2}.
$$

The frames lie in the planes $(e_1,e_2)$ and $(e_1,e_3)$. For any $\nu$ one of these planes contains a projection $\nu'$ of $\nu$ with $|\nu'|^2\ge\frac12$, since $\nu_2^2+\nu_3^2\le1$ leaves $\min(\nu_2^2,\nu_3^2)\le\frac12$. In this plane all sign choices and both orders of the axes occur. The program confirms this. So we may choose $v$ at any angle $\pm\phi$ or $\pm(\frac\pi2-\phi)$ from an axis, with $\phi$ in the band. The band, together with its reflection, covers $[\varsigma,\frac\pi2-\varsigma]$, because it contains $\frac\pi4$ and is an interval. By signs let $\nu'$ have the angle $\xi\in[0,\frac\pi2]$ to $e_1$. We can make the angle between $v$ and $\nu'$ equal to $\xi+\phi'$ with any $\phi'\in[\varsigma,\frac\pi2-\varsigma]$. If $\xi$ is in this interval, take $\phi'=\frac\pi2-\xi$. If $\xi<\varsigma$, take $\phi'=\frac\pi2-\varsigma$, and if $\xi>\frac\pi2-\varsigma$, take $\phi'=\varsigma$. In all cases $(\nu'\cdot t)^2\ge|\nu'|^2\cos^2\varsigma$. Since $\mathcal V\ge\mathcal U$, the left side is at least $\frac12(\mathcal U\sin^2\varsigma+\mathcal V\cos^2\varsigma)$. For $\nu=(0,1,1)/\sqrt2$ both projections have $|\nu'|^2=\frac12$ and are parallel to $e_2$ or $e_3$, so the largest left side equals this number. Hence no normal allows a larger $\varrho$. For this normal and the worst frame the Gram matrix has the trace $\tau$ and the determinant $\kappa_1^2\kappa_2^2(1-|\nu'|^2)=\frac12\kappa_1^2\kappa_2^2$.

(c) The width of the band is $O(1/T)$, so $\varsigma=\frac\pi4+O(1/T)$. We have $\kappa_1^2\to2$ and $\kappa_2^2=2\lambda^2\sigma^2/T^2+O(T^{-4})$. So $\varrho^2=\frac{\kappa_1^2\kappa_2^2}{2\tau}(1+O(\kappa_2^2))=\frac{\kappa_2^2}{2\cdot\frac34}(1+O(1/T))=\frac{4\lambda^2\sigma^2}{3T^2}(1+O(1/T))$. $\square$

If the second column is divided by its length $\kappa_2$ to a unit tangent vector, an error of this column grows by the factor $1/(\sqrt2\,\lambda\sin a)$.

First posted as discussion comments on the book repository.
