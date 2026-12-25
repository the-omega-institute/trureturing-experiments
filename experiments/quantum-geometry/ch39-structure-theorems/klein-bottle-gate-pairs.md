# Pairs of gates with the Klein-bottle relation: how many there are, which ones lift, and how many up to conjugation

Take two quantum gates $A$ and $B$ with $ABA^{-1}=B^{-1}$, where $A$ exchanges two factors of a product of groups and $B$ does not. This is the defining relation of the fundamental group of the Klein bottle, so such a pair describes parallel transport around a Klein bottle. This note counts these pairs for every finite group. The answer is simple. After one free choice, the pair is the same thing as two *commuting* elements of one factor. The same description decides which pairs keep the relation exactly when signs are restored, and it gives the number of conjugacy classes of pairs before and after the signs are restored. The question comes from the book *Geometric Intuition for Quantum Computing*, which treats one case, the group of the 24 unit Hurwitz quaternions. There the formulas return the numbers 576, 504, 72, 2016, 14, 11, 44 and 32 of the book. For every other finite group of unit quaternions that contains $-1$ they give a closed table.

## 1. The question

[Section 39.11](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s41-octarcon-klein64-master-blueprint-and-holographic-dissector.md) of the book studies gates that act on a quaternion $q$ by

$$
T_{u,v}(q)=uq\overline v,\qquad C(q)=\overline q,
$$

where $u,v$ lie in the group $H$ of the 24 unit Hurwitz quaternions (the binary tetrahedral group $2T$). Since $CT_{u,v}C=T_{v,u}$, the map $C$ exchanges the two factors, and $T_{-1,-1}$ is the identity. So the gates form the group $((H\times H)/\lbrace\pm(1,1)\rbrace)\rtimes C_2$. If gates are considered only up to sign, $H$ is replaced by the rotation group $K=H/\lbrace\pm1\rbrace$ of the tetrahedron, which is the alternating group $A_4$.

The section counts the pairs $(A,B)$ with $A$ in the coset of $C$, $B$ in the coset of the identity and $ABA^{-1}=B^{-1}$. Up to sign there are 576 pairs. Of these, 504 come from pairs that satisfy the relation exactly and 72 satisfy it only up to a sign. There are 2016 exact pairs. Up to conjugation there are 14 or 11 classes up to sign and 44 or 32 exact classes. The first number of each couple is for conjugation by products of the $T_{u,v}$ and the second for conjugation by the whole group. An exact class lies over a class up to sign, and the numbers of classes with 0, 2 and 4 classes above them are $(2,2,10)$ and $(2,2,7)$. The book derives these numbers for this one group, by going through its conjugacy classes and centralizers and by a finite computation checked in Lean. The total 576 happens to equal the order of the exact gate group.

Three questions arise.

- Is there a formula behind these numbers that holds for every group $H$ and every central subgroup in place of $\lbrace\pm1\rbrace$?
- What exactly prevents a pair from lifting, and what does the obstruction look like on other nonorientable surfaces?
- Is it an accident that the number 576 of pairs up to sign is the order of the exact gate group?

The theorems of Section 3 answer them.

## 2. Definitions

**Groups.** For a finite group $G$ let $\mathrm{cl}G$ be the set of its conjugacy classes. A sum over $g\in\mathrm{cl}G$ takes one representative $g$ from each class. Let $k(G)$ be the number of classes and $r(G)$ the number of *real* classes, those with $C=C^{-1}$. $C_G(g)$ is the centralizer of $g$, and $[g,h]=ghg^{-1}h^{-1}$. $\mathrm{Irr}G$ is the set of irreducible complex characters. $C_n$ is cyclic of order $n$, $D_n$ is dihedral of order $2n$, $V_4=D_2$, $\mathrm{Dic}_n$ is dicyclic of order $4n$, and $Q_8=\mathrm{Dic}_2$ is the quaternion group. $2T,2O,2I$ are the binary tetrahedral, octahedral and icosahedral groups of orders 24, 48 and 120.

**Wreath products.** For a group $K$ and a set $X$ the group $K\wr_X\mathrm{Sym}X$ consists of the pairs $(f,s)$ with $f:X\to K$ and $s\in\mathrm{Sym}X$, with the product

$$
(f,s)(g,t)=(f\cdot(g\circ s^{-1}),st).
$$

For $X=\lbrace1,2\rbrace$ write $(u,v)$ for a function with values $u,v$ and $\sigma$ for the swap. Then $\sigma(u,v)\sigma^{-1}=(v,u)$, and the group is $K\wr C_2$.

**Data.** Throughout, $H$ is a finite group, $Z\le H$ is a central subgroup, $K=H/Z$ and

$$
\Delta_Z=\lbrace(t,t):t\in Z\rbrace,\qquad G_Z=\bigl((H\times H)/\Delta_Z\bigr)\rtimes C_2,
$$

where $C_2=\lbrace1,\sigma\rbrace$ swaps the factors. The elements of $(H\times H)/\Delta_Z$ are written $[u,v]$. $G_Z$ maps onto $K\wr C_2$ with kernel $(Z\times Z)/\Delta_Z\cong Z$. For $H=2T$ and $Z=\lbrace\pm1\rbrace$ it is the gate group of the book. An element is *even* if it lies in the coset of the identity of $C_2$ and *odd* otherwise.

**Pairs.** A *projective pair* is $(A,B)$ in $K\wr C_2$ with $A$ odd, $B$ even and $ABA^{-1}=B^{-1}$. A *signed pair* is the same thing in $G_Z$. A projective pair is *liftable* if it is the image of a signed pair, and *blocked* otherwise. Two pairs are in the same *even class* if an even element conjugates one to the other, and in the same *full class* if some element of the whole group does. The entries $A,B$ are part of the data. Pairs that generate the same subgroup count separately.

**Surface groups.** $\pi_{\mathrm{Kl}}=\langle a,b\mid aba^{-1}=b^{-1}\rangle$ is the fundamental group of the Klein bottle. For $k\ge1$ the group of the closed nonorientable surface $N_k$ is $\pi_k=\langle a_1,\dots,a_k\mid a_1^2\cdots a_k^2\rangle$. The map $w$ to $C_2$ is $w(a)=\sigma$, $w(b)=1$ on $\pi_{\mathrm{Kl}}$ and $w(a_i)=\sigma$ on $\pi_k$. Projective pairs are the homomorphisms $\pi_{\mathrm{Kl}}\to K\wr C_2$ over $w$, and signed pairs are the homomorphisms $\pi_{\mathrm{Kl}}\to G_Z$ over $w$.

**Notation for $Z$.** $Z^2=\lbrace t^2:t\in Z\rbrace$ and $Z[2]=\lbrace t\in Z:t^2=1\rbrace$.

## 3. Results

**Theorem 1 (homomorphisms into a wreath product).** Let $\pi$ and $K$ be arbitrary groups, $X$ a transitive left $\pi$-set with action $\theta:\pi\to\mathrm{Sym}X$, $x_0\in X$ and $S$ the stabilizer of $x_0$. Let $\mathrm{Hom}_\theta$ be the set of homomorphisms $\varphi:\pi\to K\wr_X\mathrm{Sym}X$ with second component $\theta$. Write $\varphi(\gamma)=(f_\gamma,\theta(\gamma))$ and $\rho_\varphi(s)=f_s(x_0)$ for $s\in S$. Choose $r_x\in\pi$ with $r_xx_0=x$ and $r_{x_0}=1$.

- (a) $\rho_\varphi:S\to K$ is a homomorphism, and $\varphi\mapsto(\rho_\varphi,(f_{r_x}(x))_{x\ne x_0})$ is a bijection of $\mathrm{Hom}_\theta$ onto $\mathrm{Hom}(S,K)\times K^{X\setminus\lbrace x_0\rbrace}$. If $K$, $X$ and $\mathrm{Hom}(S,K)$ are finite, then $\lvert\mathrm{Hom}_\theta\rvert=\lvert K\rvert^{\lvert X\rvert-1}\lvert\mathrm{Hom}(S,K)\rvert$.
- (b) $\varphi\mapsto\rho_\varphi$ induces a bijection $\mathrm{Hom}_\theta/K^X\to\mathrm{Hom}(S,K)/K$. The stabilizer of $\varphi$ in $K^X$ is isomorphic to $C_K(\rho_\varphi(S))$ through $g\mapsto g(x_0)$.
- (c) Let $\theta(\pi)\le\Gamma\le\mathrm{Sym}X$ and let $C_\Gamma$ be the centralizer of $\theta(\pi)$ in $\Gamma$. The classes of $\mathrm{Hom}_\theta$ under $K\wr_X\Gamma$ are the orbits of $C_\Gamma$ on $\mathrm{Hom}(S,K)/K$. Here $s\in C_\Gamma$ acts by $[\rho]\mapsto[\rho\circ c_n^{-1}]$, where $n\in N_\pi(S)$ satisfies $nx_0=s^{-1}x_0$ and $c_n(y)=nyn^{-1}$. For $\Gamma=\mathrm{Sym}X$ all of $N_\pi(S)/S$ occurs. If $S$ is normal, $X=D=\pi/S$ and $\Gamma=D$ acts by left translation, only the centre $Z(D)$ occurs.
- (d) Let $H\to K$ be a surjective homomorphism. Then $\varphi$ lifts to a homomorphism $\pi\to H\wr_X\mathrm{Sym}X$ over $\theta$ if and only if $\rho_\varphi$ lifts to a homomorphism $S\to H$.

**Theorem 2 (projective pairs).** Write $A=(x,y)\sigma$ and $B=(u,v)$ with entries in $K$, and put $P=xy$, $Q=u$.

- (a) $(A,B)$ is a projective pair if and only if $v=x^{-1}u^{-1}x$ and $PQ=QP$. So the projective pairs correspond to the triples $(x;P,Q)$ with $PQ=QP$, and there are $\lvert K\rvert^2k(K)$ of them.
- (b) Two projective pairs are in the same even class if and only if their pairs $(P,Q)$ are simultaneously conjugate in $K$. All commuting pairs occur. The number of even classes is

$$
R(K)=\sum_{g\in\mathrm{cl}K}k(C_K(g))=\frac{\lvert\mathrm{Hom}(\mathbb Z^3,K)\rvert}{\lvert K\rvert},
$$

  the number of simple modules of the Drinfeld double $D(K)$ over $\mathbb C$.
- (c) The full classes are the orbits of $(P,Q)\mapsto(P,Q^{-1})$ on the even classes. Their number is $\frac12\sum_{g\in\mathrm{cl}K}\bigl(k(C_K(g))+r(C_K(g))\bigr)$.

**Theorem 3 (obstruction on every closed nonorientable surface).** Let $\varphi:\pi_k\to K\wr C_2$ be a homomorphism over $w$. Lift $\varphi(a_i)$ to $(x_i,y_i)\sigma$ with $x_i,y_i\in H$ and put

$$
p=x_1y_1\cdots x_ky_k,\qquad q=y_1x_1\cdots y_kx_k,\qquad\tau(\varphi)=pq^{-1}.
$$

Then $p,q\in Z$, and $\tau(\varphi)$ does not depend on the lifts.

- (a) These are equivalent: $\tau(\varphi)=1$; $\varphi$ lifts to $H\wr C_2$; $\varphi$ lifts to $G_Z$; $\rho_\varphi:\ker w\to K$ lifts to $H$. If they hold, $\varphi$ has exactly $\lvert Z\rvert^k$ lifts to $G_Z$.
- (b) For $\chi\in\mathrm{Irr}H$ let $\omega_\chi:Z\to\mathbb C^\times$ be the character by which $Z$ acts. For every $t\in Z$

$$
\lvert\lbrace\varphi:\tau(\varphi)=t\rbrace\rvert=\frac{\lvert K\rvert^{2k-2}}{\lvert Z\rvert}\sum_{\chi\in\mathrm{Irr}H}\omega_\chi(t)\chi(1)^{4-2k}.
$$

  So there are $\lvert K\rvert^{2k-2}\sum_{\chi\in\mathrm{Irr}K}\chi(1)^{4-2k}$ homomorphisms $\pi_k\to K\wr C_2$ over $w$, and $\lvert Z\rvert^{k-1}\lvert K\rvert^{2k-2}\sum_{\chi\in\mathrm{Irr}H}\chi(1)^{4-2k}$ homomorphisms $\pi_k\to G_Z$ over $w$.

**Theorem 4 (signed pairs).** Let $(A,B)$ be a projective pair with data $(P,Q)$ as in Theorem 2, and let $h,u\in H$ lift $P,Q$. Put $\kappa(P,Q)=[h,u]$. This is an element of $Z$ and does not depend on the lifts. If the pair is regarded as a homomorphism $\varphi$ of $\pi_2\cong\pi_{\mathrm{Kl}}$, then $\kappa(P,Q)=\tau(\varphi)^{-1}$.

- (a) $(A,B)$ is liftable if and only if $\kappa(P,Q)=1$. In that case all $\lvert Z\rvert^2$ lifts of $(A,B)$ are signed pairs. Otherwise none is.
- (b) For $t\in Z$ the number of projective pairs with $\kappa(P,Q)=t$ is $\frac{\lvert K\rvert^2}{\lvert Z\rvert}\lvert\lbrace C\in\mathrm{cl}H:tC=C\rbrace\rvert$. So $\lvert K\rvert^2k(H)/\lvert Z\rvert$ pairs are liftable, $\lvert K\rvert^2\bigl(k(K)-k(H)/\lvert Z\rvert\bigr)$ are blocked, and there are $\lvert H\rvert^2k(H)/\lvert Z\rvert$ signed pairs.
- (c) Let $M$ be the set of $H$-orbits, under simultaneous conjugation, on $\lbrace(hZ^2,uZ[2]):h,u\in H,[h,u]=1\rbrace$, and $N=\lvert M\rvert$. The number of even classes of signed pairs is $\lvert Z:Z^2\rvert N$.
- (d) For $s\in Z$ the map $j_s:[hZ^2,uZ[2]]\mapsto[hZ^2,su^{-1}Z[2]]$ is an involution of $M$. The number of its fixed points depends only on $sZ^2$, and the number of full classes of signed pairs is

$$
\frac12\sum_{s\in Z/Z^2}\bigl(N+\lvert\mathrm{Fix}(j_s)\rvert\bigr).
$$

- (e) If $Z$ has exponent at most 2, the numbers in (c) and (d) are

$$
\lvert Z\rvert\sum_{h\in\mathrm{cl}H}k\bigl(C_H(h)/Z\bigr)\qquad\text{and}\qquad\frac{\lvert Z\rvert}2\sum_{h\in\mathrm{cl}H}\Bigl(k\bigl(C_H(h)/Z\bigr)+r\bigl(C_H(h)/Z\bigr)\Bigr).
$$

  If $\lvert Z\rvert$ is odd, the number in (c) is $\sum_{h\in\mathrm{cl}H}k(C_H(h)/Z)$.

**Theorem 5 (a central involution).** Let $Z=\langle z\rangle$ have order 2.

- (a) The number of blocked pairs is $\frac12\lvert K\rvert^2f$, where $f=2k(K)-k(H)$ is the number of conjugacy classes $C$ of $H$ with $zC=C$. No pair is blocked if and only if $k(H)=2k(K)$, if and only if $z$ is not a commutator $[g,h]$ in $H$. For a finite group $H$ of unit quaternions with $z=-1$ this holds if and only if $H$ has no subgroup isomorphic to $Q_8$.
- (b) Let $h,u$ lift $P,Q$. The number of even signed classes over the even projective class of $(P,Q)$ is

  0 if $[h,u]=z$;

  2 if $[h,u]=1$ and some $g\in H$ satisfies $[g,h]=z$ and $gug^{-1}\in uZ$;

  4 in all other cases.

  For full classes the same holds with the condition $gug^{-1}\in uZ\cup u^{-1}Z$ in place of $gug^{-1}\in uZ$.
- (c) As many even projective classes have 0 signed classes above them as have 2. If this number is $\beta$, there are $4R(K)-6\beta$ even signed classes and $R(K)-\beta$ liftable even projective classes. For full classes the balance can fail. For $H=\mathrm{Dic}_4$ there are 6 full classes with 0 and 7 with 2 signed classes above them.

**Theorem 6 (when the number of projective pairs is the order of the group).** The number of projective pairs equals $\lvert G_Z\rvert$ if and only if $k(K)=2\lvert Z\rvert$. For $\lvert Z\rvert=2$ this means $k(K)=4$, and then $K$ is isomorphic to $C_4$, $V_4$, $D_5$ or $A_4$. All four occur, for $H=C_8,Q_8,\mathrm{Dic}_5,2T$ with $z=-1$.

**Theorem 7 (finite groups of unit quaternions).** Let $H$ be a finite group of unit quaternions with $z=-1\in H$, $Z=\lbrace\pm1\rbrace$, and let $K=H/Z$ be its image in the rotation group $SO(3)$. An *axis* of $K$ is a line fixed by a nontrivial rotation in $K$, and its order $m\ge2$ is the number of rotations in $K$ that fix each of its points. It is *reversible* if an element of $K$ reverses its direction. In the sums below each conjugacy class of axes counts once. Put $\varepsilon=1$ for reversible axes and $\varepsilon=2$ for the others, and $r_m=1$ for odd $m$, $r_m=2$ for even $m$. Then

$$
k(K)=1+\sum_{\mathrm{rev}}\lfloor m/2\rfloor+\sum_{\mathrm{nonrev}}(m-1),\qquad k(H)=2+\sum\varepsilon(m-1),
$$

$$
r(K)=1+\sum_{\mathrm{rev}}\lfloor m/2\rfloor+\lvert\lbrace\text{nonreversible classes with }m\text{ even}\rbrace\rvert,
$$

and $f$ is the number of classes of reversible axes of even order. The four numbers of classes are

$$
\text{projective, even:}\quad k(K)+\sum_{\mathrm{nonrev}}m(m-1)+\sum_{\mathrm{rev},m\text{ odd}}\frac{m(m-1)}2+\sum_{\mathrm{rev},m\text{ even}}\frac{m^2-m+6}2,
$$

$$
\text{projective, full:}\quad\frac12\Bigl(k(K)+r(K)+\sum_{\mathrm{nonrev}}(m-1)(m+r_m)+\sum_{\mathrm{rev},m\text{ odd}}\frac{m^2-1}2+\sum_{\mathrm{rev},m\text{ even}}\frac{m^2+2m+8}2\Bigr),
$$

$$
\text{signed, even:}\quad4k(K)+2\sum\varepsilon m(m-1),\qquad\text{signed, full:}\quad2\bigl(k(K)+r(K)\bigr)+\sum\varepsilon(m-1)(m+r_m).
$$

This gives the following complete table, because the finite groups of unit quaternions that contain $-1$ are, up to conjugation, those in its first column.

| $H$ | $K$ | projective pairs | liftable | blocked | signed pairs |
| --- | --- | --- | --- | --- | --- |
| $C_{2n}$, $n\ge1$ | $C_n$ | $n^3$ | $n^3$ | $0$ | $4n^3$ |
| $\mathrm{Dic}_n$, $n\ge3$ odd | $D_n$ | $2n^2(n+3)$ | $2n^2(n+3)$ | $0$ | $8n^2(n+3)$ |
| $\mathrm{Dic}_n$, $n\ge2$ even | $D_n$ | $2n^2(n+6)$ | $2n^2(n+3)$ | $6n^2$ | $8n^2(n+3)$ |
| $2T$ | $A_4$ | $576$ | $504$ | $72$ | $2016$ |
| $2O$ | $S_4$ | $2880$ | $2304$ | $576$ | $9216$ |
| $2I$ | $A_5$ | $18000$ | $16200$ | $1800$ | $64800$ |

| $H$ | projective classes, even | projective classes, full | signed classes, even | signed classes, full |
| --- | --- | --- | --- | --- |
| $C_{2n}$, $n\ge1$ | $n^2$ | $\frac12n(n+r_n)$ | $4n^2$ | $2n(n+r_n)$ |
| $\mathrm{Dic}_n$, $n\ge3$ odd | $\frac12(n^2+7)$ | $\frac14(n^2+2n+13)$ | $2(n^2+7)$ | $n^2+2n+13$ |
| $\mathrm{Dic}_n$, $n\ge2$ even | $\frac12(n^2+28)$ | $\frac14(n^2+4n+52)$ | $2(n^2+10)$ | $n^2+3n+18$ |
| $2T$ | $14$ | $11$ | $44$ | $32$ |
| $2O$ | $21$ | $19$ | $60$ | $50$ |
| $2I$ | $22$ | $17$ | $76$ | $56$ |

**The example of the book.** For $H=2T$ the relevant data are $k(K)=4$, $k(H)=7$, $\lvert K\rvert=12$, $\lvert Z\rvert=2$. Theorem 2 gives $144\cdot4=576$ pairs, Theorem 4 gives $144\cdot7/2=504$ liftable ones and $576\cdot7/2=2016$ signed pairs. The only class of $2T$ with $-C=C$ is $\lbrace\pm i,\pm j,\pm k\rbrace$, so $f=1$ and $\frac12\cdot144\cdot1=72$ pairs are blocked. The centralizers in $A_4$ are $A_4,V_4,C_3,C_3$, so $R(A_4)=4+4+3+3=14$. Theorem 5(c) with $44=4\cdot14-6\beta$ gives $\beta=2$, that is 2 blocked even classes, 2 classes with 2 lifts and 10 with 4. Finally, $576=\lvert G_Z\rvert$ is the case $k(A_4)=4$ of Theorem 6.

## 4. Proof of Theorem 1

Put $c(\gamma,x)=f_\gamma(\gamma x)$. The product rule gives $f_{\gamma\delta}(y)=f_\gamma(y)f_\delta(\gamma^{-1}y)$. With $y=\gamma\delta x$ this reads

$$
c(\gamma\delta,x)=c(\gamma,\delta x)c(\delta,x).\qquad(1)
$$

So $\mathrm{Hom}_\theta$ is the set of functions $c:\pi\times X\to K$ that satisfy (1).

*(a)* For $s,s'\in S$, (1) with $x=x_0$ gives $c(ss',x_0)=c(s,x_0)c(s',x_0)$, and $c(s,x_0)=f_s(x_0)=\rho_\varphi(s)$. So $\rho_\varphi$ is a homomorphism. Put $m(x)=c(r_x,x_0)=f_{r_x}(x)$. From (1), $c(1,x_0)=c(1,x_0)^2$, so $m(x_0)=1$. For $\gamma\in\pi$ and $x\in X$ the element $s=r_{\gamma x}^{-1}\gamma r_x$ lies in $S$, and $\gamma r_x=r_{\gamma x}s$. Evaluate $c(\cdot,x_0)$ on both sides by (1). This gives $c(\gamma,x)m(x)=m(\gamma x)\rho_\varphi(s)$, that is

$$
c(\gamma,x)=m(\gamma x)\rho_\varphi\bigl(r_{\gamma x}^{-1}\gamma r_x\bigr)m(x)^{-1}.\qquad(2)
$$

So $(\rho_\varphi,m)$ determines $\varphi$. Conversely, let $\rho\in\mathrm{Hom}(S,K)$ and $m:X\to K$ with $m(x_0)=1$ be given, and define $c$ by (2). Since $r_{\gamma\delta x}^{-1}\gamma\delta r_x=(r_{\gamma\delta x}^{-1}\gamma r_{\delta x})(r_{\delta x}^{-1}\delta r_x)$, equation (1) holds. Also $c(s,x_0)=\rho(s)$ and $c(r_x,x_0)=m(x)\rho(1)=m(x)$, so $c$ has the prescribed data. The count follows.

*(b)* One computes $(g,1)(f,t)(g,1)^{-1}=(g\cdot f\cdot(g\circ t^{-1})^{-1},t)$. So conjugation by $g\in K^X$ replaces $c(\gamma,x)$ by $g(\gamma x)c(\gamma,x)g(x)^{-1}$. In the coordinates of (a) this is

$$
(\rho,m)\mapsto\bigl(g(x_0)\rho g(x_0)^{-1},x\mapsto g(x)m(x)g(x_0)^{-1}\bigr).
$$

Given $g(x_0)$, the values $g(x)$ for $x\ne x_0$ can be chosen to reach any $m$. Hence two pairs $(\rho,m)$ are in one orbit exactly when their first entries are conjugate. The pair is fixed exactly when $g(x_0)$ centralizes $\rho(S)$ and $g(x)=m(x)g(x_0)m(x)^{-1}$ for all $x$. This proves the claim about stabilizers.

*(c)* The homomorphism $(g,s)\varphi(g,s)^{-1}$ has second component $s\theta s^{-1}$. This is $\theta$ if and only if $s\in C_\Gamma$. So only elements with $s\in C_\Gamma$ relate two members of $\mathrm{Hom}_\theta$, and by (b) only the conjugation by $(1,s)$ matters for classes. Let $s\in C_\Gamma$ and choose $n\in\pi$ with $nx_0=s^{-1}x_0$. Since $s^{-1}$ commutes with $\theta(\pi)$, this point has stabilizer $S$. Its stabilizer is also $nSn^{-1}$, so $n\in N_\pi(S)$. From $(1,s)(f,t)(1,s)^{-1}=(f\circ s^{-1},sts^{-1})$ the new homomorphism on $S$ is $\rho'(y)=f_y(s^{-1}x_0)=f_y(nx_0)$. As $y\in S$ fixes $nx_0$, this is $c(y,nx_0)$. From (1),

$$
c(y,nx_0)c(n,x_0)=c(yn,x_0)=c(n\cdot n^{-1}yn,x_0)=c(n,x_0)\rho(n^{-1}yn).
$$

So $\rho'$ is conjugate to $\rho\circ c_n^{-1}$. If $\Gamma=\mathrm{Sym}X$ and $n\in N_\pi(S)$, the map $\gamma x_0\mapsto\gamma nx_0$ is a well-defined permutation that commutes with $\theta(\pi)$, and its inverse realizes $n$. If $\Gamma=D$ acts on $X=D$ by left translation, the translation by $d$ commutes with all left translations exactly when $d\in Z(D)$.

*(d)* The coordinates in (a), with the same $r_x$, are compatible with $H\to K$. If $\hat\varphi$ lifts $\varphi$, then $\rho_{\hat\varphi}$ lifts $\rho_\varphi$. If $\hat\rho$ lifts $\rho_\varphi$, lift each $m(x)$ to $\hat m(x)\in H$ with $\hat m(x_0)=1$. The homomorphism with data $(\hat\rho,\hat m)$ lifts $\varphi$. ∎

*Remark.* In (c) the group $\Gamma$ matters. Let $\pi$ be free on two generators, $S$ the kernel of a surjection onto $D=S_3$ and $K=C_2$. Then there are 128 classes under $K\wr_DD$ and 32 under $K\wr_D\mathrm{Sym}(D)$.

## 5. Proof of Theorem 2

**Lemma 1.** Every element of $\pi_{\mathrm{Kl}}$ is $b^ma^n$ for unique integers $m,n$, and $\ker w$ is free abelian on $a^2$ and $b$.

*Proof.* The relation gives $ab^{\pm1}=b^{\mp1}a$ and $a^{-1}b^{\pm1}=b^{\mp1}a^{-1}$, so every element has this form. The semidirect product $\mathbb Z\rtimes\mathbb Z$ in which the second generator acts by $-1$ satisfies the relation, and $b^ma^n$ maps to $(m,n)$ there. So $m,n$ are unique. $\ker w$ consists of the elements with $n$ even, and $a^2$ commutes with $b$. ∎

*(a)* We have $ABA^{-1}=(xvx^{-1},yuy^{-1})$ and $B^{-1}=(u^{-1},v^{-1})$. The first entries agree if and only if $v=x^{-1}u^{-1}x$. Then the second condition is $yuy^{-1}=x^{-1}ux$, that is $[xy,u]=1$. Given $(x;P,Q)$ put $y=x^{-1}P$. For fixed $Q$ the elements $P$ commuting with it number $\lvert C_K(Q)\rvert$, and $\sum_Q\lvert C_K(Q)\rvert=\sum_{C\in\mathrm{cl}K}\lvert C\rvert\cdot\lvert K\rvert/\lvert C\rvert=\lvert K\rvert k(K)$. There are $\lvert K\rvert$ choices of $x$.

*(b)* Apply Theorem 1(b) to $\pi=\pi_{\mathrm{Kl}}$, $X=\lbrace1,2\rbrace$, $x_0=1$ and $S=\ker w=\langle a^2,b\rangle$. Since $A^2=(xy,yx)$, the restriction $\rho_\varphi$ sends $a^2$ to $P$ and $b$ to $Q$. To count classes, conjugate $P$ to its representative $g$. The remaining freedom is $C_K(g)$ acting on $Q\in C_K(g)$ by conjugation. This gives the first formula. The second is the Burnside orbit count, since $\lvert K\rvert$ times the number of orbits is the number of triples $(P,Q,g)$ of pairwise commuting elements.

A module over $D(K)$ is a vector space $V=\bigoplus_{g\in K}V_g$ with an action of $K$ such that $kV_g=V_{kgk^{-1}}$. It is the direct sum of its parts over the classes of $K$. On the part over the class of $g$ the functor $V\mapsto V_g$ is an equivalence with the category of $\mathbb C[C_K(g)]$-modules, with induction from $C_K(g)$ to $K$ as inverse. So the simple modules are indexed by $g\in\mathrm{cl}K$ and an irreducible representation of $C_K(g)$, and their number is $R(K)$.

*(c)* Apply Theorem 1(c) with $\Gamma=C_2=\mathrm{Sym}X$, which centralizes itself, and $n=a$. The swap acts by $\rho\mapsto\rho\circ c_a^{-1}$, and $a^{-1}a^2a=a^2$, $a^{-1}ba=b^{-1}$. So it sends the class of $(P,Q)$ to that of $(P,Q^{-1})$. It fixes the class of $(g,Q)$ if and only if some $c\in C_K(g)$ has $cQc^{-1}=Q^{-1}$, that is, if the class of $Q$ in $C_K(g)$ is real. An involution on $N$ points with $F$ fixed points has $(N+F)/2$ orbits. ∎

## 6. Proof of Theorem 3

Since $((x,y)\sigma)^2=(xy,yx)$ and $\varphi$ respects the relator, $p$ and $q$ map to $1$ in $K$. So $p,q\in Z$. Replacing $x_i,y_i$ by $s_ix_i,r_iy_i$ with $s_i,r_i\in Z$ multiplies both $p$ and $q$ by $\prod s_ir_i$. So $\tau(\varphi)$ depends only on $\varphi$.

*(a)* $\varphi$ lifts to $H\wr C_2$ if and only if some choice has $p=q=1$. This forces $\tau(\varphi)=1$. Conversely, if $p=q$, replace $x_1$ by $p^{-1}x_1$, and both products become 1. $\varphi$ lifts to $G_Z$ if and only if some choice has $(p,q)\in\Delta_Z$, that is $p=q$. The equivalence with the last condition is Theorem 1(d). If $\tau(\varphi)=1$, every choice of lifts of the $k$ elements $\varphi(a_i)$ to $G_Z$ satisfies the relator, and each element has $\lvert(Z\times Z)/\Delta_Z\rvert=\lvert Z\rvert$ lifts.

*(b)* We use two facts about an irreducible representation $\rho$ of $H$ with character $\chi$. First, $\sum_{x\in H}x^{-1}hx$ acts by the scalar $\lvert H\rvert\chi(h)/\chi(1)$, because it commutes with $H$ and has trace $\lvert H\rvert\chi(h)$. Second,

$$
\sum_{gg'=c}\chi(g)\chi(g')=\frac{\lvert H\rvert}{\chi(1)}\chi(c).\qquad(3)
$$

Indeed $\sum_g\chi(g)\rho(g^{-1})$ commutes with $\rho(H)$ and has trace $\sum_g\lvert\chi(g)\rvert^2=\lvert H\rvert$, so it is the scalar $\lvert H\rvert/\chi(1)$. Multiply by $\rho(c)$ and take the trace.

For $p,q\in Z$ let $N(p,q)$ be the number of $(x_i,y_i)_{i\le k}$ in $H^{2k}$ with $\prod x_iy_i=p$ and $\prod y_ix_i=q$. Substitute $h_i=x_iy_i$, so $y_ix_i=x_i^{-1}h_ix_i$. For fixed $(h_i)$ the number of $(x_i)$ with $\prod x_i^{-1}h_ix_i=q$ is the coefficient of $q$ in $T=\prod_i\sum_{x\in H}x^{-1}h_ix\in\mathbb C[H]$. The coefficient of $q$ in $T$ is $\lvert H\rvert^{-1}$ times the trace of $q^{-1}T$ in the regular representation, which is

$$
\frac1{\lvert H\rvert}\sum_\chi\chi(1)^2\omega_\chi(q)^{-1}\prod_{i=1}^k\frac{\lvert H\rvert\chi(h_i)}{\chi(1)}.
$$

Sum over all $(h_i)$ with $\prod h_i=p$. By (3) and induction $\sum\prod_i\chi(h_i)=(\lvert H\rvert/\chi(1))^{k-1}\chi(1)\omega_\chi(p)$. Hence

$$
N(p,q)=\lvert H\rvert^{2k-2}\sum_{\chi\in\mathrm{Irr}H}\chi(1)^{4-2k}\omega_\chi(pq^{-1}).\qquad(4)
$$

A homomorphism $\varphi$ with $\tau(\varphi)=t$ has $\lvert Z\rvert^{2k}$ choices of $(x_i,y_i)$, and each has one of the $\lvert Z\rvert$ values $(p,q)$ with $pq^{-1}=t$. So the number wanted is $\lvert Z\rvert N(t,1)/\lvert Z\rvert^{2k}$, which is the formula of the theorem. Summing over $t$ kills every $\chi$ with $\omega_\chi\ne1$ and multiplies the others by $\lvert Z\rvert$. The remaining $\chi$ are the characters of $K$. The last count is $\lvert Z\rvert^k$ times the case $t=1$. ∎

*Remark.* $\ker w$ is the fundamental group of the orientation double cover of $N_k$, an orientable surface of genus $k-1$. So the count for $K\wr C_2$ also follows from Theorem 1(a) and the classical number $\lvert K\rvert^{2g-1}\sum_\chi\chi(1)^{2-2g}$ of homomorphisms from the group of an orientable surface of genus $g$ to $K$.

## 7. Proof of Theorem 4

*(a)* The lifts $h,u$ are determined up to factors in $Z$, so $[h,u]$ is well defined. It lies in $Z$ because $P$ and $Q$ commute. Lift $A,B$ to $(x,y)\sigma$ and $(u,v)$ with entries in $H$ and $h=xy$. Then $xvx^{-1}=\alpha u^{-1}$ and $yuy^{-1}=\beta v^{-1}$ with $\alpha,\beta\in Z$. The first equation gives $v=\alpha x^{-1}u^{-1}x$. The second becomes $yuy^{-1}=\beta\alpha^{-1}x^{-1}ux$, that is

$$
[h,u]=\beta\alpha^{-1}.
$$

The relation $ABA^{-1}=B^{-1}$ in $G_Z$ says $(\alpha,\beta)\in\Delta_Z$, that is $\alpha=\beta$, that is $[h,u]=1$. This condition is the same for all lifts, and $A$ and $B$ have $\lvert Z\rvert$ lifts each.

*Relation to $\tau$.* Put $a_1=a$ and $a_2=a^{-1}b$. Then $a_1^2a_2^2=aba^{-1}b$, so this is an isomorphism $\pi_2\cong\pi_{\mathrm{Kl}}$ compatible with $w$. The element $a^{-1}b$ lifts to $(y^{-1}v,x^{-1}u)\sigma$. So $p=xy\cdot y^{-1}vx^{-1}u=\alpha$ and $q=yx\cdot x^{-1}uy^{-1}v=\beta$, and $\tau(\varphi)=\alpha\beta^{-1}=\kappa(P,Q)^{-1}$.

*(b)* Let $C$ be the class of $u\in H$. The equation $huh^{-1}=tu$ has a solution $h$ if and only if $tC=C$, and then the solutions form a coset of $C_H(u)$, which has $\lvert H\rvert/\lvert C\rvert$ elements. So $\lvert\lbrace(h,u)\in H^2:[h,u]=t\rbrace\rvert=\lvert H\rvert\cdot\lvert\lbrace C:tC=C\rbrace\rvert$. Divide by $\lvert Z\rvert^2$ to count pairs $(P,Q)$, multiply by the $\lvert K\rvert$ choices of $x$, and use $\lvert H\rvert=\lvert K\rvert\lvert Z\rvert$. For $t=1$ this gives the liftable pairs. Subtract from $\lvert K\rvert^2k(K)$ to get the blocked ones, and multiply the liftable ones by $\lvert Z\rvert^2$ to get the signed pairs.

*(c)* By the computation in (a) the map

$$
(x,h,u,s)\mapsto A=[x,x^{-1}h]\sigma,\quad B=[u,sx^{-1}u^{-1}x]
$$

sends $\lbrace(x,h,u,s)\in H^3\times Z:[h,u]=1\rbrace$ onto the signed pairs. The other representatives of the cosets of $\Delta_Z$ are $(tx,ty)$ and $(ru,rv)$ with $t,r\in Z$. In coordinates these changes are $(x,h,u,s)\mapsto(tx,t^2h,u,s)$ and $(x,h,u,s)\mapsto(x,h,ru,r^2s)$, the second because $rv=s'x^{-1}(ru)^{-1}x$ gives $s'=r^2s$. Conjugation by $[g,g']$ replaces $x,h,u$ by $gxg'^{-1},ghg^{-1},gug^{-1}$ and fixes $s$. So the even classes are the orbits of $H\times H\times Z\times Z$ on the quadruples. The factor $g'$ alone moves $x$ transitively, so these are the orbits of the stabilizer of $x=1$ on the triples $(h,u,s)$. The stabilizer consists of the elements with $g'=tg$. So the even classes are the orbits of $H\times Z\times Z$ on $\lbrace(h,u,s):[h,u]=1\rbrace$ under

$$
(g,t,r)\cdot(h,u,s)=(t^2ghg^{-1},r\cdot gug^{-1},r^2s).\qquad(5)
$$

The coset $sZ^2$ is invariant, and $r$ can be used to move $s$ to a chosen representative of it. What remains is $r\in Z[2]$, $t\in Z$ and $g\in H$, that is $H$ acting on the pairs $(hZ^2,uZ[2])$. So the even classes correspond to the pairs $(s,\mu)$ with $s\in Z/Z^2$ and $\mu\in M$.

*(d)* The map $j_s$ is well defined because $s(\epsilon u)^{-1}=\epsilon su^{-1}$ for $\epsilon\in Z[2]$, because $h$ commutes with $su^{-1}$, and because $s$ is central. It is an involution since $s(su^{-1})^{-1}=u$. For $r\in Z$ the bijection $[hZ^2,uZ[2]]\mapsto[hZ^2,ruZ[2]]$ of $M$ carries $j_s$ to $j_{r^2s}$, because $r^2s(ru)^{-1}=r\cdot su^{-1}$. So the number of fixed points depends only on $sZ^2$.

An odd element of $G_Z$ is an even element times $A$. So the full class of $(A,B)$ is the union of the even classes of $(A,B)$ and of $A(A,B)A^{-1}=(A,B^{-1})$. The coordinates of $B^{-1}=[u^{-1},v^{-1}]$ are $u^{-1}$ and the element $s'$ with $v^{-1}=s'x^{-1}ux$, so $s'=s^{-1}$. Hence conjugation by $A$ sends the class of $(h,u,s)$ to that of $(h,u^{-1},s^{-1})$. Apply (5) with $r=s$. The result is $(h,su^{-1},s)$. So in the description of (c) conjugation by $A$ is $(s,\mu)\mapsto(s,j_s\mu)$, and for each $s$ there are $(N+\lvert\mathrm{Fix}(j_s)\rvert)/2$ orbits.

*(e)* If $Z$ has exponent at most 2, then $Z^2=1$ and $Z[2]=Z$. For each $h\in\mathrm{cl}H$ the orbits in $M$ over $h$ are the orbits of $C_H(h)$ on $C_H(h)/Z$ by conjugation, that is the classes of the group $C_H(h)/Z$. Moreover $j_s$ is $[h,uZ]\mapsto[h,u^{-1}Z]$ for all $s$, and it fixes a class if and only if the class of $uZ$ in $C_H(h)/Z$ is real. If $\lvert Z\rvert$ is odd, then $Z^2=Z$ and $Z[2]=1$. For each $u\in\mathrm{cl}H$ the orbits over $u$ are the orbits of $C_H(u)$ on $C_H(u)/Z$, and there are $k(C_H(u)/Z)$ of them. ∎

*Remark (representations).* The number of classes $C$ with $tC=C$ is the trace of the map $f\mapsto f^t$, $f^t(h)=f(th)$, on the class functions of $H$. In the basis of irreducible characters it is $\sum_\chi\omega_\chi(t)$. So Theorem 4(b) is the case $k=2$ of Theorem 3(b). For $\lvert Z\rvert=2$ let $k_+$ and $k_-$ be the numbers of irreducible representations in which $z$ acts by $+1$ and by $-1$. Then $\lvert K\rvert^2(k_++k_-)/2$ pairs are liftable and $\lvert K\rvert^2(k_+-k_-)/2$ are blocked. For $2T$ these numbers are $k_+=4$ and $k_-=3$.

## 8. Proof of Theorem 5

*(a)* Put $t=z$ in Theorem 4(b) and compare with the number of blocked pairs there. This gives the formula and $f=2k(K)-k(H)$. A class $C$ with $zC=C$ exists if and only if $gug^{-1}=zu$ for some $g,u\in H$, that is $[g,u]=z$. If a group of unit quaternions contains $Q_8$, then $-1=[i,j]$ for two of its elements. Conversely let $g,u$ be unit quaternions with $gu=-ug$. From $gug^{-1}=-u$ the real part of $u$ is 0, and likewise that of $g$. So $g^2=u^2=-1$ and $gu=-ug$, and $\langle g,u\rangle\cong Q_8$.

*(b)* If $[h,u]=z$, there is no signed pair above by Theorem 4(a). Let $[h,u]=1$. By (5) with $t^2=r^2=1$ the even signed classes are the $H$-orbits of the triples $(h',uZ,s)$. Those over the class of $(P,Q)$ have a representative whose image is exactly $(P,Q)$, so they are represented by $h'\in\lbrace h,zh\rbrace$ and $s\in\lbrace1,z\rbrace$ with the given $uZ$. The entry $s$ is invariant. The triples with $h$ and $zh$ are equivalent if and only if some $g\in H$ has $ghg^{-1}=zh$ and $gug^{-1}\in uZ$. This leaves $1\cdot2$ or $2\cdot2$ classes. For full classes the additional identification is $(h',uZ,s)\sim(h',u^{-1}Z,s)$ by the proof of Theorem 4(d), which gives the modified condition.

*(c)* For $\alpha\in\mathrm{Hom}(\mathbb Z^3,K)$ define $\omega_\alpha(v,w)=[\widetilde{\alpha(v)},\widetilde{\alpha(w)}]\in Z\cong\mathbb F_2$ with arbitrary lifts to $H$. Commutators that lie in the centre are multiplicative in each argument. So $\omega_\alpha$ is an alternating bilinear form on $\mathbb Z^3$, and it factors through $\mathbb F_2^3$. The group $GL_3(\mathbb Z)$ acts on $\mathrm{Hom}(\mathbb Z^3,K)$ by precomposition and on the forms accordingly. Elementary matrices generate $GL_3(\mathbb F_2)=SL_3(\mathbb F_2)$ and lift to $\mathbb Z$, so $GL_3(\mathbb Z)\to GL_3(\mathbb F_2)$ is onto. A nonzero alternating form $\omega$ on $\mathbb F_2^3$ has a basis $e,e',r$ with $\omega(e,e')=1$ and $r$ in its one-dimensional radical. Hence $GL_3(\mathbb F_2)$ permutes the seven nonzero forms transitively, and each of them is $\omega_\alpha$ for the same number $n$ of homomorphisms $\alpha$.

Write $\alpha$ as a triple $(P,Q,g)$ of commuting elements, and $\omega(P,Q)$ and so on for the values of $\omega_\alpha$ on the basis. By the Burnside orbit count, the number of $K$-classes in a $K$-invariant set $Y$ of commuting pairs is $\lvert K\rvert^{-1}$ times the number of commuting triples $(P,Q,g)$ with $(P,Q)\in Y$.

- The blocked pairs are those with $\omega(P,Q)=1$. Four of the seven forms qualify, so there are $4n/\lvert K\rvert$ blocked classes.
- An element $g\in H$ with $[g,h]=z$ and $gug^{-1}\in uZ$ is a lift of an element $\bar g\in C_K(P)\cap C_K(Q)$ with $\omega(P,\bar g)=1$. By (b) the pairs with two signed classes above them are those with $\omega(P,Q)=0$ for which the homomorphism $\bar g\mapsto\omega(P,\bar g)$ on $C_K(P)\cap C_K(Q)$ is not zero. Then it equals 1 on exactly half of the group. So the number of triples over these pairs is twice the number of triples with $\omega(P,Q)=0$ and $\omega(P,g)=1$. The value $\omega(Q,g)$ is free, so two forms qualify, and there are $2\cdot2n/\lvert K\rvert$ classes with two signed classes above them.

Both numbers are $\beta=4n/\lvert K\rvert$. The number of even signed classes is $2\beta+4(R(K)-2\beta)=4R(K)-6\beta$. For $\mathrm{Dic}_4$ the numbers 6 and 7 for full classes come from listing the classes, which the program does. They agree with the table in Theorem 7. There are $\frac14(16+16+52)=21$ full projective classes, and $2\cdot7+4\cdot(21-6-7)=46=16+12+18$ full signed classes. ∎

## 9. Proof of Theorem 6

$\lvert G_Z\rvert=2\lvert H\rvert^2/\lvert Z\rvert=2\lvert Z\rvert\lvert K\rvert^2$, and there are $\lvert K\rvert^2k(K)$ projective pairs. This proves the first statement. For $\lvert Z\rvert\ne2$ the condition $k(K)=4$ is not the right one. Let $H=\langle a,b\mid a^8=b^2=1,bab^{-1}=a^5\rangle$ and let $Z=\langle a^2\rangle$ be its centre, of order 4. Then $K=V_4$ has 4 classes, but there are 64 projective pairs and $\lvert G_Z\rvert=128$.

Now let $\lvert Z\rvert=2$. $C_4$ and $V_4$ have four classes. $D_5$ has the class of the identity, two classes of rotations and one of reflections. $A_4$ has the identity, the three double transpositions and two classes of four 3-cycles. The four quotients $H/\lbrace\pm1\rbrace$ are $C_8/C_2=C_4$, $Q_8/C_2=V_4$, $\mathrm{Dic}_5/C_2=D_5$ and $2T/C_2=A_4$.

Conversely let $G$ be a finite group with $k(G)=4$, and let $n_1\ge n_2\ge n_3\ge n_4$ be the orders of the centralizers of representatives of the classes. Then $n_1=\lvert G\rvert$ is a multiple of each $n_i$, all $n_i\ge2$, and the class equation reads $\sum1/n_i=1$.

*Case $n_4=2$.* Let $\lvert C_G(g)\rvert=2$. Since $\lvert G\rvert\ge4$, $g\ne1$. So $C_G(g)=\langle g\rangle$, and $g$ is an involution. Let $T$ be a Sylow 2-subgroup containing $g$. Its centre is nontrivial and lies in $C_G(g)$, so it is $\langle g\rangle$. Hence $T\le C_G(g)$ and $\lvert T\rvert=2$, and $\lvert G\rvert=2m$ with $m$ odd. In the regular representation $g$ is a product of $m$ transpositions, an odd permutation. So the elements acting by even permutations form a normal subgroup $N$ of order $m$. No nontrivial element of $N$ commutes with $g$, so $n\mapsto n^{-1}(gng^{-1})$ is injective on $N$, hence onto. An element $y=n^{-1}(gng^{-1})$ satisfies $gyg^{-1}=(gng^{-1})^{-1}n=y^{-1}$. So $g$ inverts every element of $N$, and $N$ is abelian. The classes of $G$ are $\lbrace1\rbrace$, the $(m-1)/2$ pairs $\lbrace y,y^{-1}\rbrace$, and $Ng$, which is one class because $n^{-1}gn=n^{-1}(gng^{-1})g$ runs through $Ng$. So $4=k(G)=(m+3)/2$, $m=5$, and $G\cong D_5$.

*Case $n_4\ge4$.* Then the sum is at most 1, with equality only if all $n_i=4$. So $\lvert G\rvert=4$ and $G$ is $C_4$ or $V_4$.

*Case $n_4=3$.* Then $1/n_1+1/n_2+1/n_3=2/3$, so $3\le n_3\le4$. For $n_3=3$ we get $1/n_1+1/n_2=1/3$ with $4\le n_2\le6$, and the solutions are $(n_1,n_2)=(12,4)$ and $(6,6)$. For $n_3=4$ we get $1/n_1+1/n_2=5/12$ with $4\le n_2\le24/5$, and the solution is $(6,4)$. This one is impossible because $4$ does not divide $6=\lvert G\rvert$.

For $(6,6,3,3)$ we have $\lvert G\rvert=6$ and a centre of order 2. So the quotient by the centre is cyclic, $G$ is abelian, and $k(G)=6$, a contradiction. For $(12,4,3,3)$ we have $\lvert G\rvert=12$ and two classes of 4 elements each with centralizers of order 3. These eight elements are nontrivial elements of their own centralizers, so they have order 3. Hence $G$ has more than one Sylow 3-subgroup, so it has four, and each is its own normalizer. $G$ permutes them by conjugation. The kernel lies in the intersection of the normalizers, which is trivial. So $G$ is a subgroup of index 2 in $S_4$. It contains all squares, therefore all 3-cycles, and $G\cong A_4$. ∎

## 10. Proof of Theorem 7

A quaternion $h\ne\pm1$ in $H$ is $\cos\alpha+n\sin\alpha$ with a unit vector $n$. Its centralizer in the group of all unit quaternions is the circle $T_n=\lbrace\cos\beta+n\sin\beta\rbrace$. So $C_H(h)=H\cap T_n$ is cyclic of order $2m$, where $m$ is the order of the axis $\mathbb Rn$, and $C_H(h)/Z\cong C_m$. An element of $H$ that conjugates one element of $(H\cap T_n)\setminus\lbrace\pm1\rbrace$ into $T_n$ preserves the line $\mathbb Rn$, and it fixes $T_n$ pointwise or inverts it. So a class of axes contributes $2m-2$ classes to $\mathrm{cl}H$ if the axis is not reversible, one for each element of $(H\cap T_n)\setminus\lbrace\pm1\rbrace$. It contributes half as many if the axis is reversible, because none of these elements equals its inverse. This gives $k(H)$. The elements $\pm1$ have $C_H(h)/Z=K$, and Theorem 4(e) gives

$$
2\Bigl(2k(K)+\sum\varepsilon(m-1)m\Bigr)\qquad\text{and}\qquad2\bigl(k(K)+r(K)\bigr)+\sum\varepsilon(m-1)(m+r_m),
$$

since $k(C_m)=m$ and $r(C_m)=r_m$.

In $K$ an axis of order $m$ has $m-1$ nontrivial rotations $g$. Each is conjugate only to itself or, if the axis is reversible, also to $g^{-1}$. This gives $k(K)$ and $r(K)$. If $g$ is not a half-turn, an element commuting with $g$ preserves the direction of the axis, so $C_K(g)\cong C_m$. If $g$ is a half-turn, $C_K(g)$ is the stabilizer of the axis. This is $C_m$ if the axis is not reversible, and the dihedral group $D_m$ if it is. Here $m$ is even, and $k(D_m)=r(D_m)=(m+6)/2$. Insert this in Theorem 2. A reversible axis of odd order contributes $(m-1)/2$ terms $k(C_m)=m$ to $R(K)$. One of even order contributes $(m-2)/2$ such terms and one term $(m+6)/2$, together $(m^2-m+6)/2$. For real classes replace $k(C_m)=m$ by $r_m$ and add. This gives the two projective formulas.

By Theorem 5(a), $f=2k(K)-k(H)=\sum_{\mathrm{rev}}(2\lfloor m/2\rfloor-(m-1))$, and a summand is 1 for even $m$ and 0 for odd $m$.

The rows of the table follow from the axes of the finite rotation groups. $C_n$ with $n\ge2$ has one axis, of order $n$ and not reversible. $D_n$ with $n$ odd has a reversible axis of order $n$ and one class of $n$ axes of order 2, not reversible because the stabilizer has order 2. $D_n$ with $n$ even has an axis of order $n$ and two classes of $n/2$ axes of order 2, all reversible. $A_4$ has reversible axes of order 2 and nonreversible ones of order 3. $S_4$ has axes of orders 4, 3 and 2, and $A_5$ has axes of orders 5, 3 and 2, one class each and all reversible. The numbers of pairs are those of Theorems 2 and 4 with these values of $k(K)$ and $k(H)$. ∎

## 11. Scope

- Pairs are counted as marked pairs. Counting the subgroups they generate, or identifying pairs related by an automorphism of $\pi_{\mathrm{Kl}}$, is a different problem.
- Conjugation here is by elements of $K\wr C_2$ or $G_Z$. The book also counts classes under a larger group of orthogonal changes of frame that preserve the gate group. That count is not covered.
- Theorem 5(b) and (c) are for $\lvert Z\rvert=2$. For other central subgroups Theorem 4 gives the total number of signed classes but not the distribution over the projective classes.
- For $N_k$ with $k\ge3$ only the numbers of homomorphisms are given. Classes under $K\times K$ are again $\mathrm{Hom}(\ker w,K)/K$ by Theorem 1, and no closed formula for their number is stated here.
- The word "gate" refers to the finite groups above. No statement is made about noise or implementation.

## 12. Literature and what is new

- Theorem 1(a) and (b) are the nonabelian Shapiro lemma in degree one. See J. Stix, *Trading degree for dimension in the section conjecture: the non-abelian Shapiro lemma*, Math. J. Okayama Univ. 52 (2010), 29–43, [arXiv:0902.1653](https://arxiv.org/abs/0902.1653), Proposition 8. Remark 9 there points to earlier versions for wreath products, namely D. F. Holt, *Embeddings of group extensions into wreath products*, Quart. J. Math. Oxford (2) 29 (1978), 463–468, Theorem 4, and C. Parker and M. Quick, *Maximal complements in wreath products*, J. Algebra 266 (2003), 320–337, Theorem 2.6.
- H. Tamanoi, *Generalized orbifold Euler characteristics of symmetric orbifolds and covering spaces*, Algebr. Geom. Topol. 3 (2003), 791–856, [arXiv:math/0309133](https://arxiv.org/abs/math/0309133), is the closest earlier work. Theorem 3-6 there describes the classes of homomorphisms into $K\wr_X\mathrm{Sym}X$ by the action of $N_\pi(S)$, Theorem 4-2 the centralizers, and Theorem 5-11 gives a generating function for the number of homomorphisms from the group of the Klein bottle to the groups $K\wr\mathrm{Sym}(n)$. So Theorem 1(a) to (c) for the full symmetric group, and the count and the class description of projective pairs in Theorem 2, are special cases of known results or close to them. The proofs are included to make the note self-contained.
- The count in Theorem 1(a) for finite abelian $K$ is Lemma 4 in J.-C. Schlage-Puchta, *Homomorphisms from a finite group into wreath products*, [arXiv:1105.1301](https://arxiv.org/abs/1105.1301). It is quoted there from T. Müller and J.-C. Schlage-Puchta, *Classification and statistics of finite index subgroups in free products*, Adv. Math. 188 (2004), 1–50, Proposition 1.
- Character sums for the number of homomorphisms from surface groups go back to Frobenius. A version with projective representations, which is the setting of $\tau$, is in V. Turaev, *Dijkgraaf–Witten invariants of surfaces and projective representations of groups*, J. Geom. Phys. 57 (2007), 2419–2430, [arXiv:0706.0160](https://arxiv.org/abs/0706.0160), Theorem 1.2 for orientable and Theorem 4.1 for nonorientable surfaces.
- The Drinfeld double of a finite group and its modules were introduced in this form by R. Dijkgraaf, V. Pasquier and P. Roche, *Quasi Hopf algebras, group cohomology and orbifold models*, Nucl. Phys. B Proc. Suppl. 18B (1991), 60–72, [doi:10.1016/0920-5632(91)90123-V](https://doi.org/10.1016/0920-5632%2891%2990123-V).
- The number $\lvert K\rvert k(K)$ of commuting pairs, the list of groups with four conjugacy classes and the list of finite groups of unit quaternions are classical. The first two are proved above. The third is used only to say that the table in Theorem 7 is complete.
- For $H=2T$ the book already contains the following: the criterion of Theorem 4(a), which it states for all unit quaternions $x,y,u,v$, the normal form $(h,uZ,s)$ of a signed pair, the count of classes by centralizers, and the reason why a class has 0, 2 or 4 signed classes above it. The proofs of Theorems 2, 4 and 5(b) extend these arguments to all $H$ and $Z$. The criterion and the numbers are checked in Lean at a [fixed commit](https://github.com/the-omega-institute/trureturing/tree/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega). [`loop_iff`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/Klein64KleinLoopLifts.lean) is the criterion, and `fixed_frame_counts` in the same file gives 576, 504, 72. [`projective_marked_orbit_count`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/Klein64ProjectiveMarkedOrbits.lean) gives 14 and 11, [`signed_marked_orbit_count`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/Klein64MarkedOrbits.lean) gives 44 and 32, and [`marked_lift_fibers`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Quantum/AURICOmega/Klein64/MarkedLiftFibers.lean) gives $(2,2,10)$ and $(2,2,7)$.

The following statements were not found in these sources: the counts of liftable and blocked pairs through classes with $tC=C$ for general $H$ and $Z$, the numbers of signed classes for every central $Z$, the criterion for 0, 2 or 4 signed classes for general $H$ and its balance $4R(K)-6\beta$, the equivalence in Theorem 6 with the four groups, and the formulas of Theorem 7 by rotation axes. The search was short, and no claim of priority is made. The theorems of this note are written proofs. They are not machine-checked.

## 13. Finite checks

The program [klein-bottle-gate-pairs.py](klein-bottle-gate-pairs.py) uses only the Python standard library and reads no files. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/klein-bottle-gate-pairs.py
```

It prints one line per check and ends with `323 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 6 seconds of processor time.

The groups $2T,2O,2I$ are built from exact quaternions with coordinates in $\mathbb Q(\sqrt2)$ or $\mathbb Q(\sqrt5)$. For each pair $(H,Z)$ the program goes through all pairs $(A,B)$ of an odd and an even element of $K\wr C_2$ and of $G_Z$, keeps those with $ABA^{-1}=B^{-1}$, and closes them under conjugation by generators. The formulas are evaluated separately, from conjugacy classes and centralizers in $H$ and $K$. No floating-point numbers are used.

| Statement | Range checked |
| --- | --- |
| Theorems 2, 4, 5 and the first part of Theorem 6, by enumeration of all pairs | $\lvert Z\rvert=2$: $2T$, $2O$, $2I$, $C_{2n}$ for $n\le7$, $\mathrm{Dic}_n$ for $2\le n\le9$, and 14 pairs $(H,z)$ with $H$ not a group of unit quaternions |
| Theorems 2 and 4, by enumeration of all pairs | 11 pairs $(H,Z)$ with $\lvert Z\rvert=1,3,4,6,8$, among them the group of order 27 and exponent 3 with $\lvert Z\rvert=3$ |
| Theorem 7, formulas and table against the enumeration | $2T$, $2O$, $2I$, $C_{2n}$ for $n\le7$, $\mathrm{Dic}_n$ for $2\le n\le9$ |
| Theorem 7, table against classes and centralizers | $C_{2n}$ and $\mathrm{Dic}_n$ for $10\le n\le30$ |
| Theorem 7, table against the formulas by axes | $C_{2n}$ and $\mathrm{Dic}_n$ for $2\le n<200$ |
| Theorem 3(b) and equation (4), by counting solutions | six groups $H$, $k\le3$ or $k\le4$ |
| Theorem 3(a), all homomorphisms and all their lifts | six groups $H$, $k\le2$ or $k\le3$ |
| Theorem 1(a) to (c), all homomorphisms | eight cases with $\lvert X\rvert\le6$, four of them with $S$ not normal, two with $D=S_3$ |
| Theorem 1(d) | three cases |
| the seven forms in the proof of Theorem 5(c) | $2T$, $2O$, $2I$, $\mathrm{Dic}_4$, $D_4$ |
| class equations in the proof of Theorem 6 | $n_4\in\lbrace3,4\rbrace$, $n_2\le12$, $n_1<200$, which contains all solutions |

For $H=2T$ and $k=3$ there are 64512 homomorphisms $\pi_3\to K\wr C_2$ over $w$. Of these, 40032 lift and 24480 do not.

The checks cover finitely many groups. The statements for all $H$ and $Z$, for infinite $\pi$ and $K$ in Theorem 1, for all $k$ in Theorem 3 and for all $n$ in Theorem 7 rest on the proofs. The program does not test the interpretation as a Klein bottle or the classification of the finite groups of unit quaternions.
