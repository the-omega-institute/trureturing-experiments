# Which readings of a two-layer word survive a change of centre

A two-layer word of the book is a pair $(x,y)$ of six-bit nodes, $4096$ words in all. Section 39.20 lets every node serve as a centre through 64 local charts and 64 three-phase rotations, and Section 39.19 splits the twelve bits of a word into a visible pixel of three bits and nine hidden bits, whose number of 1s is called the load. It compares two words with the same pixel: $4032$, of load $0$, and $2751$, of load $9$, whose refresh counts (Section 1) differ by $10:1$. This note classifies all readings of two-layer words that do not change when the centre is changed, for every affine re-centring group at once: such a reading is a function of the difference $x\oplus y$ that is constant on the orbits of the linear part. For the 64 rotations there are exactly 22 classes, the diagonal and one class per ray of $\mathbb F_4^3$, and $1+(4^n-1)/3$ classes with $n$ axes. The load is not such a reading. Its exact distribution is computed on every class, and on every class of every group that contains the translations its mean is $9/2$. The rotation about node 21 is the only element of the rotation group that carries $4032$ to $2751$, so under that group the two words are one configuration seen from two centres, and the $10:1$ ratio depends on the chart. Under the 64 charts alone the two words stay in different classes, but the load still depends on the chart. When axis phases and axis permutations are added, the surviving readings are exactly the functions of the number of axes on which the two layers differ.

## 1. The question

*Geometric Intuition for Quantum Computing* fixes a six-bit node $w=(p_x+2n_x)+4(p_y+2n_y)+16(p_z+2n_z)$, with a past frame $\mathbf p$ and a current frame $\mathbf n$, and a two-layer word $h=64w_{\rm out}+w_{\rm in}$ (formula (39.19.1)). Section 39.19.1 calls $\pi_{\rm pix}(h)=\mathbf n_{\rm out}$ the visible pixel and the Hamming weight $\ell_9(h)$ of the remaining nine bits $\eta_9(h)=(\mathbf p_{\rm out}\oplus\mathbf n_{\rm out},\mathbf p_{\rm in},\mathbf n_{\rm in})$ the load. At budget $B$ a word completes $N_{\rm ref}(B,h)=\lfloor B/(1+\ell_9(h))\rfloor$ refreshes. Formula (39.19.2) compares the vacuum $4032=(63,0)$, of load $0$, with the matter word $2751=(42,63)$, of load $9$. Both show the pixel $(1,1,1)$, and at $B=10$ they complete $10$ and $1$ refreshes. The book presents these numbers as exact computations and reads the ratio $10:1$ as a model of gravitational time dilation.

Section 39.20.3 states that no node is privileged and calls this the homogeneity of the 64 nodes under XOR translation. Formula (39.20.8) defines for every node $a$ the chart $T_a(w)=w\oplus(a\oplus42)$, which moves $a$ to the node $42$, called the throat, and the conjugated three-phase rotation $\mathcal R_{\omega,a}=T_a\circ\mathcal R_{\omega,42}\circ T_a$, whose only fixed point is $a$. The model (39.20.7) of Section 39.20.2 carries the whole atlas $\lbrace T_a,\mathcal R_{\omega,a}\rbrace_{a=0}^{63}$. The rotation $\mathcal R_{\omega,42}$ is the map $\mathcal R_{42}$ of formula (38.53.3).

The book does not apply the re-centring of Section 39.20 to the words of Section 39.19: Section 39.20 proves facts about single nodes, and Section 39.19 computes the loads of single words. This raises three questions.

1. Which readings of a two-layer word are unchanged under every change of centre? The answer depends on which maps count as changes of centre, so the question is asked for every affine group of re-centrings.
2. Is the load such a reading? If not, what does it look like on each class of words that a change of centre cannot separate?
3. Are $4032$ and $2751$ different configurations, or one configuration seen from two centres? Which contrasts between them survive?

The answers are Theorems A to F in Section 3. The definitions are those of the book at commit [`a30b1708`](https://github.com/the-omega-institute/trureturing-books/tree/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry). Formulas (38.53.3), (39.19.1), (39.19.2), (39.20.7) and (39.20.8) are the same in the English and Chinese editions.

## 2. Definitions

**Nodes and digits.** A node is $w\in\lbrace0,\dots,63\rbrace$, written $w=\sum_{k=0}^{2}4^kw_k$ with base-4 digits $w_k=p_k+2n_k\in\lbrace0,1,2,3\rbrace$. The index $k=0,1,2$ runs over the axes $x,y,z$. For a digit $v$, $\lvert v\rvert$ is its number of 1-bits, so $\lvert0\rvert=0$, $\lvert1\rvert=\lvert2\rvert=1$ and $\lvert3\rvert=2$.

**The field.** Let $\mathbb F_4=\mathbb F_2[X]/(X^2+X+1)$ and let $\omega$ be the class of $X$, so that $\omega^2=\omega+1$ and $\omega^3=1$. The digit $b_0+2b_1$ is identified with $b_0+b_1\omega$, so the digits $0,1,2,3$ are $0,1,\omega,\omega^2$. Bitwise XOR of digits is addition of the coefficient vectors $(b_0,b_1)$, which is addition in $\mathbb F_4$. So $V=\lbrace0,\dots,63\rbrace$ with XOR is the vector space $\mathbb F_4^3$, and $w\oplus w'=w+w'=w-w'$. Scalars act digitwise. With $n$ axes, $V_n=\lbrace0,\dots,4^n-1\rbrace=\mathbb F_4^n$ in the same way.

**The book's maps.** Formula (38.53.3) sets $\mu=(0,2,3,1)$, that is $\mu(0)=0$, $\mu(1)=2$, $\mu(2)=3$, $\mu(3)=1$, then $r_2(m)=\mu(m\oplus2)\oplus2$ on a digit and $\mathcal R_{42}(u)=\sum_k4^kr_2(u_k)$. Formula (39.20.8) sets $T_a(w)=w\oplus a\oplus42$ and $\mathcal R_{\omega,a}=T_a\circ\mathcal R_{42}\circ T_a$; for $a=42$ the chart $T_{42}$ is the identity, so $\mathcal R_{\omega,42}=\mathcal R_{42}$. With $n$ axes, replace $42$ by the word $c_n$ whose digits are all $2$ and let $r_2$ act on all $n$ digits. Write $\mathbf 1$ for the word whose digits are all $1$; for $n=3$ it is $21$.

**Two-layer words.** A word is $h=64w_{\rm out}+w_{\rm in}\in\lbrace0,\dots,4095\rbrace$, written $h=(x,y)$ with $x=w_{\rm out}$ and $y=w_{\rm in}$. For example $4032=(63,0)$, $2751=(42,63)$, $1407=(21,63)$, and the word $42$ is $(0,42)$. The pixel is $\pi_{\rm pix}(h)=\mathbf n_{\rm out}\in\lbrace0,1\rbrace^3$ and the load is $\ell_9(h)=\operatorname{wt}(\eta_9(h))$, as in Section 1. On axis $k$, $p_k\oplus n_k=1$ exactly when the digit is $1$ or $2$. Therefore

$$
\ell_9(x,y)=\sum_{k=0}^{2}\lambda(x_k,y_k),\qquad \lambda(u,v)=[u\in\lbrace1,2\rbrace]+\lvert v\rvert . \tag{2.1}
$$

With $n$ axes the load is $\ell(x,y)=\sum_{k<n}\lambda(x_k,y_k)$, with values $0,\dots,3n$. The refresh count is $N_{\rm ref}(B,h)=\lfloor B/(1+\ell_9(h))\rfloor$ for an integer budget $B\ge1$.

**Differences.** For a word $(x,y)$ put $d=x+y=x\oplus y$. For $d\in V$ let

- $s(d)=\lvert\lbrace k:d_k\in\lbrace1,2\rbrace\rbrace\rvert$, the number of axes on which the two layers differ in exactly one of their two bits;
- $\operatorname{supp}(d)=\lbrace k:d_k\ne0\rbrace$ and $m(d)=\lvert\operatorname{supp}(d)\rvert$, the number of axes on which the two layers differ;
- $a,b,c$ the numbers of digits of $d$ equal to $1,2,3$, so that $m=a+b+c$ and $s=a+b$.

**Rays.** For $d\ne0$ the ray of $d$ is the line $\mathbb F_4d=\lbrace0,d,\omega d,\omega^2d\rbrace$, and $L^\times=L\setminus\lbrace0\rbrace$. The nonzero vectors of $\mathbb F_4^3$ fall into $(4^3-1)/3=21$ rays, the points of the projective plane over $\mathbb F_4$. The ray of $(1,1,1)$ is $L_\ast=\lbrace0,21,42,63\rbrace$, and $O_{L_\ast}$ below is the orbit of the words whose difference is $21$, $42$ or $63$.

**Actions and readings.** A map $g$ of the nodes acts on words by the same map on both layers, $g\cdot(x,y)=(g(x),g(y))$. Both layers are nodes from the same set of 64, and a change of centre relabels these nodes. A *reading* is a function $f$ on the 4096 words. It is *invariant* under a set $S$ of maps if $f(g\cdot h)=f(h)$ for all $g\in S$ and all words $h$. If $S$ generates a finite group, invariance under $S$ is the same as invariance under that group, because every element of a finite group is a product of generators ($g^{-1}=g^{\operatorname{ord}g-1}$). So it is the same as being constant on the orbits of that group.

**Groups.** For a group $H$ of additive automorphisms of $V$ put $A_H=\lbrace w\mapsto\varphi(w)+t:\varphi\in H,\ t\in V\rbrace$. The maps used below are:

- the translations $\tau_t(w)=w+t$;
- the rotation group $A$, generated by the 64 maps $\mathcal R_{\omega,a}$;
- the axis phases $\rho_k$, which multiply digit $k$ by $\omega$ and leave the other digits alone;
- the axis permutations $P_\pi$, with $(P_\pi w)_k=w_{\pi(k)}$ for $\pi\in S_3$;
- the group $D\cong(\mathbb F_4^{\times})^3$ of diagonal matrices with entries in $\mathbb F_4^{\times}$, of order 27, and the group $M=D\rtimes S_3$ of monomial matrices with entries in $\mathbb F_4^{\times}$, of order 162.

## 3. Results

**Theorem A (orbits of affine re-centring groups).** Let $V$ be a finite abelian group, $H$ a group of additive automorphisms of $V$, and let $A_H$ act on $V\times V$ by the same map on both coordinates.

1. $(x,y)$ and $(x',y')$ lie in one $A_H$-orbit if and only if $y-x$ and $y'-x'$ lie in one $H$-orbit on $V$. The orbit of $(x,y)$ has $\lvert V\rvert\cdot\lvert H(y-x)\rvert$ elements.
2. A reading is $A_H$-invariant if and only if $f(x,y)=F(y-x)$ for an $H$-invariant function $F$ on $V$. If $2V=0$, every invariant reading is symmetric under exchanging the two layers.

For $V=\mathbb F_4^3$:

- (i) $A=\lbrace w\mapsto\omega^jw+t\rbrace=A_{\langle\omega\rangle}\cong V\rtimes C_3$, of order 192. The atlas $\lbrace T_a,\mathcal R_{\omega,a}\rbrace$ of (39.20.7) generates the same group. Its 22 orbits on words are the diagonal $\lbrace(x,x)\rbrace$, of 64 words, and for each of the 21 rays $L$ the orbit $O_L=\lbrace(x,y):x+y\in L^\times\rbrace$, of 192 words. With $n$ axes the rotations generate $\lbrace w\mapsto\omega^jw+t\rbrace$ on $\mathbb F_4^n$, with $1+(4^n-1)/3$ orbits.
- (ii) The charts $T_a$ are exactly the 64 translations and generate no other map. They give 64 classes of 64 words, indexed by $d=x+y$.
- (iii) The rotations together with the axis phases generate $A_D$, of order 1728, with 8 classes indexed by $\operatorname{supp}(d)$, of $64\cdot3^{\lvert\operatorname{supp}(d)\rvert}$ words.
- (iv) Adding the axis permutations gives $A_M\cong V\rtimes((\mathbb F_4^{\times})^3\rtimes S_3)$, of order 10368, with 4 classes $C_m$ indexed by $m=m(x+y)$, of $64\binom3m3^m=64,576,1728,1728$ words.
- (v) The independent translations $(x,y)\mapsto(x+s,y+t)$ of the two layers act transitively on the 4096 words.

**Theorem B (the load on one translation class).** For every $d\in V$, with $s=s(d)$,

$$
\sum_{x\in V}t^{\ell_9(x,\,x+d)}=t^{s}(3+t^2)^{s}(1+3t^2)^{3-s}.
$$

On the class $\lbrace(x,x+d):x\in V\rbrace$ the load therefore takes exactly the values $s,s+2,s+4,s+6$, its mean is $9/2$, and $\ell_9\equiv s\pmod2$. With $n$ axes the generating function is $t^s(3+t^2)^s(1+3t^2)^{n-s}$, the values are $s,s+2,\dots,s+2n$ and the mean is $3n/2$.

**Theorem C (the load on the 22 orbits of $A$).** On the diagonal the generating function of the load is $(1+3t^2)^3=1+9t^2+27t^4+27t^6$, so its values are exactly $0,2,4,6$. Let $L$ be a ray, let $d\in L^\times$ have digit counts $a,b,c$ and $m=a+b+c$, and let $S_L$ be the multiset $\lbrace a+b,\ a+c,\ b+c\rbrace$. These three numbers are $s(d)$, $s(\omega d)$ and $s(\omega^2d)$, and the multiset does not depend on the choice of $d$ on $L$. On $O_L$:

1. the generating function of the load is $\sum_{s\in S_L}t^s(3+t^2)^s(1+3t^2)^{3-s}$, summed over the multiset;
2. the set of values is $\bigcup_{s\in S_L}\lbrace s,s+2,s+4,s+6\rbrace$;
3. the minimum is $m-\max(a,b,c)$ and the maximum is $6+m-\min(a,b,c)$.

Exactly one orbit has minimum $0$ and maximum $9$, the orbit $O_{L_\ast}$ of the ray of $(1,1,1)$, and its values are $\lbrace0,2,3,4,5,6,7,9\rbrace$. No orbit takes all ten values $0,\dots,9$. With $n$ axes, parts 1 to 3 hold with $(1+3t^2)^{3-s}$ replaced by $(1+3t^2)^{n-s}$, the value sets $\lbrace s,s+2,\dots,s+2n\rbrace$ and the maximum $2n+m-\min(a,b,c)$, and the diagonal takes the values $0,2,\dots,2n$.

The 21 rays fall into six types:

| $m$ | $S_L$ | rays | minimum | maximum | values |
| ---: | --- | ---: | ---: | ---: | --- |
| 1 | $\lbrace1,1,0\rbrace$ | 3 | 0 | 7 | $0,\dots,7$ |
| 2 | $\lbrace2,2,0\rbrace$ | 3 | 0 | 8 | $0,2,4,6,8$ |
| 2 | $\lbrace2,1,1\rbrace$ | 6 | 1 | 8 | $1,\dots,8$ |
| 3 | $\lbrace3,3,0\rbrace$ | 1 | 0 | 9 | $0,2,3,4,5,6,7,9$ |
| 3 | $\lbrace3,2,1\rbrace$ | 6 | 1 | 9 | $1,\dots,9$ |
| 3 | $\lbrace2,2,2\rbrace$ | 2 | 2 | 8 | $2,4,6,8$ |

On the 15 rays of the first, second, third, fourth and sixth rows at least two of the three entries of $S_L$ coincide; in the sixth row all three do. There the sum in part 1 must count each entry as often as it occurs; with repeats dropped it would cover 128 words, or 64 in the sixth row, instead of 192.

**Theorem D (the words 4032 and 2751).**

1. $\mathcal R_{\omega,21}(63)=42$ and $\mathcal R_{\omega,21}(0)=63$, so $\mathcal R_{\omega,21}$ maps $4032=(63,0)$ to $2751=(42,63)$. Both words have pixel $(1,1,1)$, and their loads are $0$ and $9$.
2. $\mathcal R_{\omega,21}$ is the only element of $A$ that maps $4032$ to $2751$. It has order 3 and cycles $4032\to2751\to42\to4032$, with loads $0,9,3$. Applied once and twice to both words it turns the pair $(4032,2751)$ into $(2751,42)$ and $(42,4032)$. The refresh counts of these three pairs at $B=10$ are $(10,1)$, $(1,2)$ and $(2,10)$.
3. The orbit $O_{L_\ast}$ of $4032$ has the load distribution $1,0,9,54,27,54,27,18,0,2$ for the loads $0,\dots,9$. In it, $4032$ is the only word of load $0$, and $1407$ and $2751$ are the only words of load $9$.
4. The identity is the only element of $A$ that preserves $\ell_9$. The pixel is not $A$-invariant either: its stabiliser in $A$ consists of the 8 translations by vectors whose digits all lie in $\lbrace0,1\rbrace$.

**Theorem E (axis phases and permutations, and the budget rule).** Under $A_M$ the load on the class $C_m$ has minimum $0$, maximum $6+m$ and mean $9/2$. Its values are $\lbrace0,2,4,6\rbrace$ for $m=0$ and $\lbrace0,1,\dots,6+m\rbrace$ for $m\ge1$. Both $4032$ and $2751$ lie in $C_3$. Now replace the load in the book's budget rule by the invariant number $m$, so that a refresh costs $1+m$ and a word of $C_m$ completes $N_m(B)=\lfloor B/(1+m)\rfloor$ refreshes. The costs $1+m$ of the four classes have ratio at most $4$, with equality only between $m=3$ and $m=0$. For the refresh counts:

- at $B=10$ they are $10,5,3,2$, with largest ratio $5$;
- for every $B\ge4$ the largest ratio $N_i(B)/N_j(B)$ is $N_0(B)/N_3(B)=B/\lfloor B/4\rfloor=4+(B\bmod4)/\lfloor B/4\rfloor$;
- hence it is at most $7$, with equality only at $B=7$, and it is at most $4$ if and only if $4\mid B$, in which case it equals $4$;
- all four quotients $B/(1+m)$ are integers if and only if $12\mid B$;
- for $B\le3$ the class $m=3$ has $N_3(B)=0$.

**Theorem F (what survives every group that contains the translations).** Let $\Gamma$ be any group of permutations of the 4096 words that contains the 64 diagonal translations $(x,y)\mapsto(x+t,y+t)$. Then $\ell_9$ has mean $9/2$ on every $\Gamma$-orbit; equivalently, $\lvert\Gamma\rvert^{-1}\sum_{g\in\Gamma}\ell_9(g\cdot h)=9/2$ for every word $h$. Under the translations alone, $4032$ (with $d=63$, $s=0$) and $2751$ (with $d=21$, $s=3$) lie in different classes, whose load sets are $\lbrace0,2,4,6\rbrace$ and $\lbrace3,5,7,9\rbrace$.

## 4. The rotations are affine maps

**Lemma 1.** On a digit, $\mu$ is multiplication by $\omega$ and $r_2(m)=\omega m+1$. Hence $\mathcal R_{42}(u)=\omega u+\mathbf 1$ and

$$
\mathcal R_{\omega,a}(w)=\omega w+\omega^2a\qquad(a,w\in V). \tag{4.1}
$$

The same holds with $n$ axes, with $c_n$ in place of $42$. In particular $\operatorname{Fix}(\mathcal R_{\omega,a})=\lbrace a\rbrace$.

*Proof.* $(b_0+b_1\omega)\omega=b_0\omega+b_1\omega^2=b_1+(b_0+b_1)\omega$, because $\omega^2=1+\omega$. On a digit $p+2n$ this is $(p,n)\mapsto(n,p\oplus n)$, which sends $1\mapsto2\mapsto3\mapsto1$ and fixes $0$; this is $\mu$. The digit $2$ is $\omega$, so $r_2(m)=\omega+\omega(m+\omega)=\omega m+\omega+\omega^2=\omega m+1$. Hence $\mathcal R_{42}(u)=\omega u+\mathbf 1$, and also $\mathcal R_{42}(u)=c+\omega(u+c)$ with $c=42$, because $c+\omega c=(\omega+\omega^2)\mathbf 1=\mathbf 1$. Now $T_a(w)=w+a+c$, so

$$
\mathcal R_{\omega,a}(w)=T_a\bigl(c+\omega(w+a+c+c)\bigr)=c+\omega(w+a)+a+c=\omega w+(1+\omega)a=\omega w+\omega^2a .
$$

Finally $\omega w+\omega^2a=w$ means $(1+\omega)w=\omega^2a$, that is $\omega^2w=\omega^2a$, so $w=a$. Nothing here depends on the number of axes. $\square$

For $j\in\mathbb Z/3$ and $t\in V$ put $g_{j,t}(w)=\omega^jw+t$. Composition is

$$
g_{i,s}\circ g_{j,t}=g_{i+j,\ \omega^it+s}. \tag{4.2}
$$

**Lemma 2.**

1. $A=\lbrace g_{j,t}\rbrace$, a group of order $3\lvert V\rvert$ isomorphic to $V\rtimes C_3$, where $C_3$ acts by multiplication by $\omega$. It is generated already by $\mathcal R_{\omega,0}$ together with the $\mathcal R_{\omega,a}$ for $a$ in any $\mathbb F_2$-basis of $V$.
2. The charts $T_a$ are exactly the translations, and the group they generate is the translation group. The atlas $\lbrace T_a,\mathcal R_{\omega,a}\rbrace$ generates $A$.
3. The rotations together with the axis phases generate $A_D$, of order $27\cdot64=1728$. Adding the axis permutations gives $A_M$, of order $162\cdot64=10368$.

*Proof.* (1) By (4.2) the set $\lbrace g_{j,t}\rbrace$ is closed under composition and contains the identity $g_{0,0}$, so it is a finite group. Distinct pairs give distinct maps, because $g_{j,t}(0)=t$ and $g_{j,t}(e)-t=\omega^je$ for $e=(1,0,\dots,0)$, and $1,\omega,\omega^2$ are distinct. By (4.1), $\mathcal R_{\omega,a}=g_{1,\omega^2a}$, so every rotation lies in the set. Conversely $\mathcal R_{\omega,0}=g_{1,0}$ has inverse $g_{2,0}$, and $\mathcal R_{\omega,a}\circ\mathcal R_{\omega,0}^{-1}=g_{1,\omega^2a}\circ g_{2,0}=g_{0,\omega^2a}$ is the translation by $\omega^2a$. As $a$ runs over an $\mathbb F_2$-basis of $V$, so does $\omega^2a$, because multiplication by $\omega^2$ is an additive bijection. So these translations generate all translations, and $g_{j,t}=g_{0,t}\circ g_{1,0}^{j}$ is generated. The translations are the kernel of $g_{j,t}\mapsto j$, the maps $g_{j,0}$ form a complement isomorphic to $C_3$, and $g_{j,0}\circ g_{0,t}\circ g_{j,0}^{-1}=g_{0,\omega^jt}$.

(2) $T_a$ is the translation by $a+42$, which runs over $V$ as $a$ does. Translations compose to translations. So the charts generate the translation group, and with the rotations they generate $A$ by part 1.

(3) Each rotation is $w\mapsto(\omega I)w+t$ with $\omega I\in D$, and each $\rho_k$ is a diagonal matrix in $D$. So the generated group lies in $A_D$. It contains all translations by part 1, and the $\rho_k$ generate $D\cong C_3^3$. So it contains every map $w\mapsto\varphi(w)+t$ with $\varphi\in D$, and it equals $A_D$. The same argument applies to $A_M$, because the permutation matrices of a transposition and a 3-cycle generate $S_3$ and $M=D\rtimes S_3$. The orders are $\lvert H\rvert\cdot\lvert V\rvert$ by the argument of part 1. $\square$

An axis phase about another centre, $w\mapsto a+\rho_k(w+a)$, is $\rho_k$ followed by a translation, so it lies in $A_D$ as well.

## 5. Proof of Theorem A

(1) $A_H$ is a group of order $\lvert H\rvert\lvert V\rvert$, by the argument of Lemma 2(1). Let $g(w)=\varphi(w)+t$. Then $g(y)-g(x)=\varphi(y-x)$, so the $H$-orbit of the difference does not change along an orbit. Conversely, suppose $y'-x'=\varphi(y-x)$ with $\varphi\in H$. Put $g(w)=\varphi(w)+x'-\varphi(x)$, an element of $A_H$. Then $g(x)=x'$ and $g(y)=x'+\varphi(y-x)=y'$. So the orbit of $(x,y)$ is $\lbrace(x',y'):y'-x'\in H(y-x)\rbrace$. In this set $x'$ is arbitrary and $y'$ is determined by $x'$ and the difference, which gives $\lvert V\rvert\cdot\lvert H(y-x)\rvert$ elements.

(2) The invariant readings are the functions that are constant on orbits. By part 1 the orbits are the fibres of $(x,y)\mapsto H(y-x)$, so the invariant readings are the functions $F(y-x)$ with $F$ constant on $H$-orbits. If $2V=0$ then $x-y=-(y-x)=y-x$, so $f(y,x)=f(x,y)$.

Now let $V=\mathbb F_4^3$. Part (i): by Lemma 2, $A=A_H$ with $H=\langle\omega\rangle=\lbrace1,\omega,\omega^2\rbrace$ acting by scalars. The $H$-orbit of $0$ is $\lbrace0\rbrace$, which gives the diagonal. For $d\ne0$ the orbit is $\lbrace d,\omega d,\omega^2d\rbrace=L^\times$ for the ray $L$ of $d$, and it has 3 elements, because $\omega^jd=d$ with $d_k\ne0$ forces $\omega^j=1$. These sets partition $V\setminus\lbrace0\rbrace$ into $(4^3-1)/3=21$ classes. So there are $22$ orbits, of sizes $64$ and $64\cdot3=192$. With $n$ axes the same argument gives $1+(4^n-1)/3$ orbits. Part (ii): by Lemma 2(2) the group is $A_{\lbrace1\rbrace}$, whose orbits on $V$ are points. Part (iii): $D$ scales each coordinate independently, and $\mathbb F_4^{\times}$ acts transitively on $\mathbb F_4\setminus\lbrace0\rbrace$, so the $D$-orbit of $d$ is the set of vectors with the support of $d$. It has $3^{\lvert\operatorname{supp}d\rvert}$ elements, and there are $2^3=8$ supports. Part (iv): $M$ preserves the size of the support. It is transitive on the vectors with support size $m$: permute the support of $d$ onto that of $d'$, then rescale each coordinate of the support by $d'_k/d_k$. There are $\binom3m3^m$ such vectors. Part (v): the map $(x,y)\mapsto(x+s,y+t)$ sends $(0,0)$ to $(s,t)$, which is arbitrary. $\square$

## 6. Proof of Theorem B

**Lemma 3 (one axis).** For $e\in\mathbb F_4$ the multiset $\lbrace\lambda(u,u+e):u\in\mathbb F_4\rbrace$ is $\lbrace1,1,1,3\rbrace$ if $e\in\lbrace1,2\rbrace$ and $\lbrace0,2,2,2\rbrace$ if $e\in\lbrace0,3\rbrace$.

*Proof.* List the pairs $(u,u+e)$ with their values $\lambda(u,v)=[u\in\lbrace1,2\rbrace]+\lvert v\rvert$:

- $e=0$: $(0,0)\mapsto0$, $(1,1)\mapsto2$, $(2,2)\mapsto2$, $(3,3)\mapsto2$;
- $e=1$: $(0,1)\mapsto1$, $(1,0)\mapsto1$, $(2,3)\mapsto3$, $(3,2)\mapsto1$;
- $e=2$: $(0,2)\mapsto1$, $(1,3)\mapsto3$, $(2,0)\mapsto1$, $(3,1)\mapsto1$;
- $e=3$: $(0,3)\mapsto2$, $(1,2)\mapsto2$, $(2,1)\mapsto2$, $(3,0)\mapsto0$. $\square$

*Proof of Theorem B.* As $x$ runs over $V$, its digits $x_0,x_1,x_2$ run independently over $\mathbb F_4$, and by (2.1) the load of $(x,x+d)$ is a sum over the axes of $\lambda(x_k,x_k+d_k)$. So the generating function factors as $\prod_k\sum_{u\in\mathbb F_4}t^{\lambda(u,u+d_k)}$. By Lemma 3 a factor is $3t+t^3=t(3+t^2)$ when $d_k\in\lbrace1,2\rbrace$, which happens on $s$ axes, and $1+3t^2$ otherwise.

Substituting $q=t^2$, the generating function is $t^s$ times $(3+q)^s(1+3q)^{3-s}$. This is a product of polynomials with all coefficients positive, so it has degree $3$ in $q$ and all four coefficients positive. Hence the values are exactly $s,s+2,s+4,s+6$, and every value is congruent to $s$ modulo $2$. Each factor divided by $4$ is the distribution of one axis, with mean $(1+1+1+3)/4=(0+2+2+2)/4=3/2$. The digits are independent and uniform, and means add, so the mean is $3\cdot3/2=9/2$. With $n$ axes the same argument gives $t^s(3+t^2)^s(1+3t^2)^{n-s}$, the values $s,s+2,\dots,s+2n$ and the mean $3n/2$. $\square$

## 7. Proof of Theorem C

The diagonal is the translation class of $d=0$, with $s=0$, so Theorem B gives $(1+3t^2)^3=1+9t^2+27t^4+27t^6$.

Let $d\in L^\times$. By Theorem A(i), $O_L$ is the disjoint union of the three translation classes of $d$, $\omega d$ and $\omega^2d$. By Lemma 1, multiplication by $\omega$ acts on each digit as $1\mapsto2\mapsto3\mapsto1$. So $(\omega d)_k\in\lbrace1,2\rbrace$ exactly when $d_k\in\lbrace3,1\rbrace$, and $(\omega^2d)_k\in\lbrace1,2\rbrace$ exactly when $d_k\in\lbrace2,3\rbrace$. The three values of $s$ are therefore $s(d)=a+b$, $s(\omega d)=a+c$ and $s(\omega^2d)=b+c$. Replacing $d$ by $\omega d$ changes the counts $(a,b,c)$ into $(c,a,b)$, a cyclic shift, which leaves the multiset $S_L$ unchanged.

Parts 1 and 2 follow from Theorem B by adding the three classes, each counted once; a value of $s$ that occurs for two or three of the classes contributes that many times. For part 3, $\min S_L=m-\max(a,b,c)$ and $\max S_L=m-\min(a,b,c)$. The least value on the class of $s$ is $s$ and the greatest is $s+6$, so the minimum on $O_L$ is $m-\max(a,b,c)$ and the maximum is $6+m-\min(a,b,c)$. With $n$ axes, $6$ becomes $2n$.

*The orbit with minimum $0$ and maximum $9$.* Minimum $0$ requires $0\in S_L$, so two of $a,b,c$ vanish. Then $S_L=\lbrace m,m,0\rbrace$, and maximum $9$ requires $6+m=9$, so $m=3$. Thus all three digits of $d$ are nonzero and equal, $d\in\lbrace21,42,63\rbrace$, which is the single ray $L_\ast$. Its multiset is $\lbrace3,3,0\rbrace$, and part 2 gives the values $\lbrace0,2,4,6\rbrace\cup\lbrace3,5,7,9\rbrace$.

*No orbit takes all ten values.* By Theorem B a value $v$ occurs on the class of $s$ only if $s\le v\le s+6$ and $s\equiv v\pmod2$, where $0\le s\le3$. So $v=0$ needs $s=0$, $v=1$ needs $s=1$, $v=8$ needs $s=2$ and $v=9$ needs $s=3$. An orbit of a ray offers at most three values of $s$, and the diagonal offers only $s=0$.

*The table.* Normalise the first nonzero digit of $d$ to $1$; every ray contains exactly one such $d$. For $m=1$ the three rays $(1,0,0)$, $(0,1,0)$, $(0,0,1)$ have $(a,b,c)=(1,0,0)$ and $S_L=\lbrace1,1,0\rbrace$. For $m=2$ each of the three pairs of axes carries the rays with digits $(1,1)$, $(1,2)$ and $(1,3)$; the first has $S_L=\lbrace2,2,0\rbrace$ and the other two have $S_L=\lbrace2,1,1\rbrace$. For $m=3$ the rays are $(1,y,z)$ with $y,z\in\lbrace1,2,3\rbrace$: $(1,1,1)$ has $S_L=\lbrace3,3,0\rbrace$, $(1,2,3)$ and $(1,3,2)$ have $(a,b,c)=(1,1,1)$ and $S_L=\lbrace2,2,2\rbrace$, and the remaining six have $\lbrace a,b,c\rbrace=\lbrace2,1,0\rbrace$ and $S_L=\lbrace3,2,1\rbrace$. That gives $3+3+6+1+6+2=21$ rays. The columns follow from parts 2 and 3. In every row except $\lbrace3,2,1\rbrace$ at least two entries of $S_L$ coincide, which gives the $3+3+6+1+2=15$ rays on which repeats matter. $\square$

## 8. Proof of Theorem D

(1) By (4.1), $\mathcal R_{\omega,21}(w)=\omega w+\omega^2\cdot21$. In digits $21=(1,1,1)$, so $\omega^2\cdot21=(3,3,3)=63$ and $\omega\cdot63=(1,1,1)=21$. Hence $\mathcal R_{\omega,21}(63)=21+63=42$ and $\mathcal R_{\omega,21}(0)=63$. Since $4032=64\cdot63+0$ and $2751=64\cdot42+63$, the rotation maps the first word to the second. The digit $3$ has bits $(p,n)=(1,1)$ and the digit $2$ has $(0,1)$, so the outer nodes $63$ and $42$ both have $\mathbf n_{\rm out}=(1,1,1)$. By (2.1), $\ell_9(63,0)=3\lambda(3,0)=0$ and $\ell_9(42,63)=3\lambda(2,3)=3(1+2)=9$.

(2) $A$ acts freely on each orbit $O_L$. Indeed, if $g_{j,t}$ fixes $(x,y)$ with $d=y-x\ne0$, then $\omega^jd=d$, so $\omega^j=1$ by comparing a nonzero coordinate, hence $j=0$ and then $t=0$. Since $\lvert O_L\rvert=192=\lvert A\rvert$, exactly one element of $A$ maps a given word of $O_L$ to a given other one. Both words lie in $O_{L_\ast}$, because their differences are $63$ and $42\oplus63=21$. So $\mathcal R_{\omega,21}$ is the unique element mapping $4032$ to $2751$. As $g_{1,t}$ with $t=63$, it satisfies $g_{1,t}^3=g_{0,(1+\omega+\omega^2)t}=g_{0,0}$ by (4.2), because $1+\omega+\omega^2=0$; it is not the identity, so it has order 3. Next, $\mathcal R_{\omega,21}(42)=\omega\cdot(2,2,2)+63=63+63=0$, so $\mathcal R_{\omega,21}\cdot(42,63)=(0,42)$, which is the word $42$, and $\mathcal R_{\omega,21}\cdot(0,42)=(63,0)=4032$. The load of $(0,42)$ is $3\lambda(0,2)=3$. The refresh counts at $B=10$ are $\lfloor10/1\rfloor=10$, $\lfloor10/10\rfloor=1$ and $\lfloor10/4\rfloor=2$.

(3) Theorem C gives $S_{L_\ast}=\lbrace3,3,0\rbrace$. Now $2t^3(3+t^2)^3=54t^3+54t^5+18t^7+2t^9$ and $(1+3t^2)^3=1+9t^2+27t^4+27t^6$, and their sum has the stated coefficients. A word of load $0$ in $O_{L_\ast}$ lies in the class with $s=0$, which is $d=63$, and needs $\lambda(x_k,x_k+3)=0$ on every axis. By Lemma 3 this forces $(x_k,y_k)=(3,0)$, so the word is $(63,0)=4032$. A word of load $9$ lies in a class with $s=3$, which is $d=21$ or $d=42$, and needs $\lambda=3$ on every axis. For $d=21$ Lemma 3 forces $(x_k,y_k)=(2,3)$, giving $(42,63)=2751$. For $d=42$ it forces $(1,3)$, giving $(21,63)=1407$.

(4) A word has load $0$ exactly when every axis has $\lambda(x_k,y_k)=0$, that is $y_k=0$ and $x_k\in\lbrace0,3\rbrace$. So the load-0 words are the 8 words $(x,0)$ with $x\in\lbrace0,3\rbrace^3$. An element $g_{j,t}$ that preserves $\ell_9$ permutes them. Since $g_{j,t}\cdot(x,0)=(\omega^jx+t,t)$, this forces $t=0$. Then $g_{j,0}\cdot(63,0)=(\omega^j\cdot63,0)$, and $\omega\cdot3=1$ and $\omega^2\cdot3=2$ lie outside $\lbrace0,3\rbrace$, so $j=0$.

The pixel depends only on the outer layer, so $g$ preserves the pixel of every word exactly when $\mathbf n(g(x))=\mathbf n(x)$ for every node $x$. Let $g=g_{j,t}$. Taking $x=0$ shows that $\mathbf n(t)=0$, so every digit of $t$ lies in $\lbrace0,1\rbrace$. Taking $x=(1,0,0)$, digit $0$ of $g(x)$ is $\omega^j+t_0$. For $j=1$ it is $\omega+t_0\in\lbrace2,3\rbrace$ and for $j=2$ it is $\omega^2+t_0\in\lbrace3,2\rbrace$; both have $n=1\ne\mathbf n(x)_0=0$. So $j=0$. Conversely, a translation by a vector with digits in $\lbrace0,1\rbrace$ changes only past bits, so it preserves every pixel. By contrast, translation by $63$ lies in $A$ and maps $4032$ to $(0,63)$, whose pixel is $(0,0,0)$. $\square$

## 9. Proof of Theorem E

By Theorem A(iv) the class $C_m$ is the union of the translation classes of all $d$ with $m(d)=m$, each of 64 words. Among these $d$ the number $s(d)$ takes every value $0,\dots,m$: put a digit $1$ on $i$ of the $m$ support axes and a digit $3$ on the others to get $s=i$. By Theorem B each translation class has mean $9/2$, and all have the same size, so $C_m$ has mean $9/2$. Its value set is $\bigcup_{s=0}^{m}\lbrace s,s+2,s+4,s+6\rbrace$. For $m=0$ this is $\lbrace0,2,4,6\rbrace$. For $m\ge1$, $s=0$ gives the even values up to $6$ and $s=1$ the odd values up to $7$, and $s=v-6$ gives each $v$ with $8\le v\le6+m$. So the values are $0,\dots,6+m$, with minimum $0$ and maximum $6+m$. The words $4032$ and $2751$ have $d=63=(3,3,3)$ and $d=21=(1,1,1)$, both with $m=3$.

The costs are $1,2,3,4$, so any ratio is at most $4/1$, with equality only for $m=3$ against $m=0$. For the refresh counts, $N_m(B)=\lfloor B/(1+m)\rfloor$ does not increase with $m$. Let $B\ge4$. Then $N_3(B)=\lfloor B/4\rfloor\ge1$, so every ratio is defined, and $N_i/N_j\le N_0/N_3$ because $N_i\le N_0=B$ and $N_j\ge N_3$. Write $B=4q+r$ with $q\ge1$ and $0\le r\le3$. Then $N_0/N_3=(4q+r)/q=4+r/q$. This is at most $4+3/1=7$, with equality exactly when $r=3$ and $q=1$, that is $B=7$. It is at most $4$ exactly when $r=0$, and then it equals $4$. For example $B=4,8,16$ give the counts $(4,2,1,1)$, $(8,4,2,2)$ and $(16,8,5,4)$, each with largest ratio $4$. All four quotients $B/1,\dots,B/4$ are integers exactly when $B$ is divisible by $\operatorname{lcm}(1,2,3,4)=12$. For $B\le3$, $\lfloor B/4\rfloor=0$. At $B=10$ the counts are $10,5,3,2$, and the largest ratio is $10/2=5=4+2/2$. $\square$

## 10. Proof of Theorem F

Each $\Gamma$-orbit is a union of orbits of the subgroup of diagonal translations, and these are the translation classes $\lbrace(x,x+d)\rbrace$ of Theorem A(ii). Each has 64 words and mean $9/2$ by Theorem B, so every $\Gamma$-orbit has mean $9/2$. For a word $h$, the map $g\mapsto g\cdot h$ from $\Gamma$ onto the orbit $\Gamma h$ has fibres of size $\lvert\Gamma_h\rvert$, the order of the stabiliser, and $\lvert\Gamma\rvert=\lvert\Gamma_h\rvert\lvert\Gamma h\rvert$. So the average of $\ell_9(g\cdot h)$ over $g\in\Gamma$ is the mean over $\Gamma h$, which is $9/2$. Under translations alone the classes are indexed by $d$ (Theorem A(ii)), and $d(4032)=63\ne21=d(2751)$. Since $s(63)=0$ and $s(21)=3$, Theorem B gives the two load sets. $\square$

## 11. What survives a change of centre

The theorems say which contrasts between $4032$ and $2751$ survive, depending on which maps count as changes of centre.

1. **The atlas of (39.20.7), or any group containing it.** The atlas generates the rotation group $A$ (Lemma 2). Under $A$ the two words are one configuration seen from two centres. The rotation $\mathcal R_{\omega,21}$ about node $21$, whose only fixed point is $21$, carries one to the other, and no other element of $A$ does. Every $A$-invariant reading, cost or budget rule takes the same value on both, so any such contrast between them is $1:1$. The ratio $10:1$ belongs to a chart. Inside the single orbit $O_{L_\ast}$ the load takes the values $0,2,3,4,5,6,7,9$, and applying $\mathcal R_{\omega,21}$ to both words turns $10:1$ into $1:2$ and then into $1:5$ (Theorem D). Invariant contrasts exist only between different orbits. For example the reading $1+9[x\ne y]$ is a function of $d$ and separates the diagonal from all other words at $10:1$. If axis phases and permutations are also allowed, the invariant readings are exactly the functions of $m$, and both words have $m=3$.
2. **The charts $T_a$ alone.** These are the translations. The two words lie in different classes, because their differences are $63$ and $21$. The load is still not invariant: on the class of $4032$ it takes the values $0,2,4,6$, and on the class of $2751$ the values $3,5,7,9$. What survives are the functions of $d$. Among them are the parity of the load (even against odd), its least value over the class ($0$ against $3$, so the costs $1+\ell$ are $1$ against $4$), its greatest value ($6$ against $9$) and its mean ($9/2$ for both).
3. **Independent centres on the two layers.** Every word is equivalent to every other, and only constant readings survive.

In all three cases the load is not invariant: only the identity of $A$ preserves it (Theorem D), and averaging it over any group that contains the translations gives the constant $9/2$ (Theorem F). A contrast in load between two words becomes a property of the words only after a centre has been fixed. The theorems do not decide which group the book intends as its change of centre. Its text names XOR translation, which is case 2, while the model (39.20.7) also contains the three-phase rotations, which is case 1. The theorems state what survives under each choice.

## 12. Literature and what is new

- Theorem A is the standard description of the orbits of an affine group $V\rtimes H$ on ordered pairs, its orbitals: they correspond to the orbits of the linear part $H$ on $V$, so the rank of $V\rtimes H$ is the number of $H$-orbits on $V$. For orbitals and rank see J. D. Dixon and B. Mortimer, *Permutation Groups*, Graduate Texts in Mathematics 163, Springer, 1996, [doi:10.1007/978-1-4612-0731-3](https://doi.org/10.1007/978-1-4612-0731-3). The resulting partitions of $V\times V$ by differences are translation association schemes. The case of the monomial group is the Hamming scheme $H(3,4)$; for Hamming schemes see P. Delsarte, *An algebraic approach to the association schemes of coding theory*, Philips Research Reports Supplements 10 (1973). Theorem A(iv) says that the subgroup $A_M$, of index 8 in the automorphism group $S_4\wr S_3$ of the Hamming graph $H(3,4)$, is already transitive on the pairs at each distance. For the distance-transitivity of Hamming graphs see A. E. Brouwer, A. M. Cohen and A. Neumaier, *Distance-Regular Graphs*, Springer, 1989, [doi:10.1007/978-3-642-74341-2](https://doi.org/10.1007/978-3-642-74341-2).
- The count of 21 rays is the number $4^2+4+1$ of points of the projective plane over $\mathbb F_4$. It is checked by the Lean kernel as the frozen declaration [`natCard_projectivization`](https://github.com/the-omega-institute/trureturing/blob/5529badad6e3d832099e228b824b3e9f517ae448/D5/S3/Combinatorics/FunctionalBatch/ProjectiveOrbit.lean#L121), which gives $\sum_{i<\dim V}q^i$ points for a vector space $V$ over a field with $q$ elements. Section 38.53.1 of the book cites it for the 21 three-element orbits of $\mathcal R_{42}$, and Section 39.20.3 uses the same number for its three-phase rays.
- The factorisation of the generating function in Theorem B over the coordinates is the usual product formula for weight enumerators of additive weights; no claim is made for it.
- The book computes the loads of the individual words $4032$ and $2751$ in Section 39.19.1 and proves facts about single nodes in Section 39.20.3. It does not treat the action of the atlas on pairs of layers, or the load under that action.

New here, as far as a limited search found, are the load statements specific to the book's encoding: Theorems B to F, the exact distribution on every orbit, the identification of $\mathcal R_{\omega,21}$ as the unique re-centring from $4032$ to $2751$, the trivial stabiliser of the load, the stabiliser of the pixel, and the formula for the budget ratios. They are elementary consequences of Theorem A and Lemma 3, and no claim of priority is made. None of Theorems A to F is checked by the Lean kernel; the written proofs above are the evidence.

## 13. Finite checks

The program [recentring-orbits-and-nine-bit-load.py](recentring-orbits-and-nine-bit-load.py) uses only the Python standard library, reads no files and uses one fixed random seed. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/recentring-orbits-and-nine-bit-load.py
```

It prints one line per check, `ok   <claim>` or `FAIL <claim>: got ..., expected ...`, and ends with `127 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 5 seconds of processor time.

The program codes the book's maps $\mu$, $r_2$, $\mathcal R_{42}$, $T_a$ and $\mathcal R_{\omega,a}$ and the load $\operatorname{wt}(\eta_9)$ literally from (38.53.3), (39.19.1) and (39.20.8), and it builds $\mathbb F_4$ separately from $X^2=X+1$. The groups $A$, $A_D$ and $A_M$ and the translation group are listed completely by closure under their generators. Orbits on words are computed by applying generators to all 4096 words, or to all $4^{2n}$ pairs for $n$ axes.

| Statement | Range checked |
| --- | --- |
| Lemma 1 | $\mu$ is multiplication by $\omega$ and $(p,n)\mapsto(n,p\oplus n)$; $r_2$ is $0\to1\to3\to0$; $\operatorname{Fix}\mathcal R_{42}=\lbrace42\rbrace$ and $\mathcal R_{42}^3=\mathrm{id}$; (4.1) for all 4096 pairs $(a,w)$; $\operatorname{Fix}\mathcal R_{\omega,a}=\lbrace a\rbrace$ for all $a$; (2.1) and $(\pi_{\rm pix},\eta_9)$ bijective on all 4096 words |
| Lemma 2 | $\lvert A\rvert=192$ and $A=\lbrace\omega^jw+t\rbrace$; $\mathcal R_{\omega,a}\mathcal R_{\omega,0}^{-1}=\tau_{\omega^2a}$ for all $a$; the charts generate exactly the translations; the atlas, and $\mathcal R_{\omega,0}$ with the six basis translations, generate $A$; $A_D$ and $A_M$ listed completely (1728 and 10368 maps) and compared with $\lbrace\varphi w+t\rbrace$; for $n=2$, $\mathcal R_{\omega,0}$ and the basis rotations generate all 48 maps |
| Theorem A | for the translations, $A$, $A_D$, $A_M$ and the group generated by $A$ and the digitwise Frobenius map $x\mapsto x^2$ (an additive map that is not $\mathbb F_4$-linear; 15 orbits): orbits equal the fibres of the $H$-orbit of $x+y$, counts, sizes $64\lvert Hd\rvert$, symmetry under exchanging layers; the 21 rays; the classes of (ii) to (v); $1+(4^n-1)/3$ orbits for $n=1,2,3,4$ |
| Theorem B | Lemma 3; generating function, value sets, mean and parity for all 64 $d$; generating function and mean for all $d$ with $n=1,2,4$ |
| Theorem C | the diagonal; for all 21 rays $S_L$, the cyclic shift of $(a,b,c)$, the distribution as a multiset sum, value set, minimum and maximum; the 15 rays on which repeats matter; the six rows of the table; the unique orbit with range $0$ to $9$; no orbit with ten values; for $n=1,\dots,4$ the minimum, maximum, value sets, diagonal values and mean on every orbit |
| Theorem D | all of parts 1 to 4 by search over the 192 elements of $A$ and the 4096 words, including freeness on all 21 ray orbits, the 8 load-0 words, the trivial stabiliser of $\ell_9$ and the 8-element stabiliser of the pixel; the book's values $N_{\rm ref}(10,4032)=10$ and $N_{\rm ref}(10,2751)=1$ |
| Theorem E | minimum, maximum, value sets and mean on the four classes of $A_M$; the cost ratios; the counts at $B=10$; the formula for the largest ratio and its consequences for $4\le B\le20000$; exact quotients for $1\le B\le20000$; $N_3=0$ for $B\le3$ |
| Theorem F | the classes of $4032$ and $2751$ under translations; mean $9/2$ on every orbit of the five groups of the Theorem A row and of the independent translations; the average over $A$ for all 4096 words; a seeded sample of 30 groups generated by the translations and a random involution of the words |

The checks do not cover Theorem A beyond the groups listed, Theorems B and C for more than four axes, the budget formula for $B>20000$, or Theorem F for groups other than those listed and the 30 sampled ones. The theorems are proved above in general, and the checks only test them.
