# Holonomy of a network of 64-state cells whose centres move

A cell has 64 states, six bits read as three digits in the field $\mathbb F_4$. At every tick each cell of a network turns its state by a third of a turn about a centre of its own, and the centres may change from cell to cell and from tick to tick. Carry a state around a closed path in space and time. The map that results is the *holonomy* of the path. This note proves that it is always a translation, whatever the centres are, as long as time itself is not closed into a circle. It also gives the vector: the field strength on a space-time square between the cells $i$ and $j$ is the translation by $\omega(a_i+a_j)$. The holonomy group is an explicit span of at most 64 translations, so moving centres alone never give non-abelian curvature. The same holds for every affine gate, provided that cells which are ticked together use the same linear part. It fails for the NAND gate. Two neighbours that run the *same* gate word with a NAND digit about two suitably chosen constant centres already have non-commuting holonomies after two ticks, and for seven gate words the holonomies can generate all even permutations of the 64 states. That all even permutations occur for these words, and after how many ticks, rests on an exact finite computation. All other statements of the theorems have written proofs. No effective action and no continuum limit is derived here.

## 1. The question

All links to the book point to one fixed version.

[Section 39.20](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch39-s50-let-there-be-light-chiral-wave-time-observer-and-indras-net-omnipresence.md) of *Geometric Intuition for Quantum Computing* gives each of the 64 states $a$ of a cell the role of a centre. Formula (39.20.8) defines the chart $T_a(w)=w\oplus(a\oplus42)$, which moves $a$ to the state 42, and the rotation $\mathcal R_{\omega,a}=T_a\circ\mathcal R_{\omega,42}\circ T_a$, whose only fixed state is $a$. The third item of the open problem at the end of the section lets neighbouring cells carry centres $a_i(t)$ that change with time. It asks for the discrete field strength and an effective action that come from composing the chart changes $T_{a_j}\circ T_{a_i}^{-1}$ with the rotations $\mathcal R_{\omega,a_i}$, and it calls the expected curvature non-abelian. For a single cell the section settles the matter. For the gluing of neighbouring cells it leaves the question open.

[Section 38.53](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s53-pure-binary-12bit-feistel-dynamics-3plus3plus6-dof-and-observer-gauge-bills.md) supplies the other steps a cell can make. A gate word chooses for each of three axes one of four gates: 0, 1, a copy of the neighbouring bit, or NAND (formula (38.53.2)).

This raises three questions.

1. What is the holonomy of a closed path when every cell rotates about its own moving centre?
2. Can it be non-abelian?
3. What changes when the cells run other gate words about moving centres?

**The transport rule.** The book does not fix how a state passes from cell to cell, and the answer depends on it. The rule used here compares the states of neighbouring cells as they are and lets each cell act about its own centre. In the local chart $T_{a_i(t)}$ this reads: every cell runs the same rotation $\mathcal R_{\omega,42}$, a spatial link is the chart change $T_{a_j(t)}T_{a_i(t)}^{-1}$, and a temporal link is $\mathcal R_{\omega,42}$ followed by the chart change $T_{a_i(t+1)}T_{a_i(t)}^{-1}$. The other reading applies $\mathcal R_{\omega,a_i}$ to the local address itself. It is treated in the note [Chart transitions, gated phases and their holonomy group](../chart-transition-holonomy-group.md), Theorem 3: under that rule the centres disappear from all gauge-invariant quantities and only a net count of rotations modulo 3 remains. Example 1 of the same note computes one space-time square for the rule used here.

## 2. Definitions

**States.** A state is $w=(p,n)$ with $p,n\in\mathbb F_2^3$. The three axes are numbered $0,1,2$ and indices are read modulo 3. As a number, $w=\sum_k4^k(p_k+2n_k)$, so the base-4 digit $k$ of $w$ is $p_k+2n_k$. The digits $0,1,2,3$ are the elements $0,1,\omega,\omega^2$ of $\mathbb F_4$, where $\omega^2=\omega+1$ and $\omega^3=1$. So the set of states is $V=\mathbb F_4^3=\mathbb F_2^6$, addition is bitwise XOR, and

$$
\omega(p,n)=(n,\ p+n),\qquad 1+\omega+\omega^2=0 .
$$

Write $\tau_v(w)=w+v$ for the translation by $v$, $e_0,e_1,e_2$ for the unit vectors of $\mathbb F_2^3$ and $\mathbf 1=(1,1,1)$. In these terms $42=(0,\mathbf 1)$. Maps are composed from right to left.

**Rotations and charts.** $T_a=\tau_{a+42}$, and

$$
\mathcal R_{\omega,a}(w)=a+\omega(w+a)=\omega w+\omega^2a. \tag{2.1}
$$

The second form holds because $1+\omega=\omega^2$. For $a=42$ this is the digitwise map $0\to1\to3\to0$, $2\to2$ of formula (38.53.3), and $T_a\mathcal R_{\omega,42}T_a(w)=42+\omega(w+a)+a+42=\mathcal R_{\omega,a}(w)$, which is (39.20.8).

**Gate words.** A gate word is $u=(u_0,u_1,u_2)$ with codes $u_k\in\lbrace0,1,2,3\rbrace$, also written as the number $u_0+4u_1+16u_2$. Its *gate step* is

$$
\Phi_u(p,n)=\bigl(n,\ p+F(n,u)\bigr),\qquad F_k(n,u)=0,\ \ 1,\ \ n_{k+1},\ \ 1+n_{k+1}n_{k+2}\quad\text{for }u_k=0,1,2,3 .
$$

Code 3 is the NAND gate. The *wave* of Section 39.20 is $\Phi_{42}$, the word with all codes 2. It is linear, $\Phi_{42}(p,n)=(n,p+Sn)$ with the cyclic shift $(Sn)_k=n_{k+1}$. $\Phi_u$ is affine if and only if no code of $u$ is 3.

**Carrying a step to a centre.** By the recipe (39.20.8), a cell with centre $a$ that runs the word $u$ in its own chart makes the step

$$
\Phi_u^{[c]}=\tau_c\,\Phi_u\,\tau_c\qquad\text{with the offset}\quad c=a+42 .
$$

The offset is 0 for the centre 42. *The centre and the fixed state of a step are different things.* $\mathcal R_{\omega,a}$ fixes the state $a$. The wave $\Phi_{42}$ fixes the state 0, so a wave with centre $a$ fixes $c=a+42$.

**Network, steps, holonomy.** $\Gamma$ is a connected graph of cells, finite or infinite. Time runs through the slices $0,1,\dots,T$, and there are $T$ ticks $t=0,\dots,T-1$. A *node* is a pair $(i,t)$. *Spatial links* join $(i,t)$ and $(j,t)$ for an edge $ij$ of $\Gamma$, *temporal links* join $(i,t)$ and $(i,t+1)$. A *schedule* gives a permutation $P_i(t)$ of the states, the *step* of cell $i$ at tick $t$, for each cell and tick. The spatial links carry the identity and the link from $(i,t)$ to $(i,t+1)$ carries $P_i(t)$. A link traversed backwards carries the inverse. The *holonomy* of a closed walk is the composition of its links, the first link applied first. $\mathrm{Hol}(o,t_0)$ is the group of the holonomies of all closed walks that start at $(o,t_0)$. The *plaquette* of $i,j$ at tick $t$ is the walk

```text
 (i,t+1) <---- 1 ---- (j,t+1)
    |                    ^
    | P_i(t)^-1          | P_j(t)          holonomy  P_i(t)^-1 P_j(t)
    v                    |
  (i,t) ----- 1 ----> (j,t)
```

We read $(\lvert\Gamma\rvert-1)T$ as $0$ if $T=0$ and as $\infty$ if $\Gamma$ is infinite and $T\ge1$.

**Local charts.** With charts $g_x$ at the nodes, the link $U$ from $x$ to $y$ becomes $g_yUg_x^{-1}$. The inner charts cancel along a walk, so the holonomy at $x$ becomes $g_x\thinspace \mathrm{hol}\thinspace g_x^{-1}$. For $g_{(i,t)}=T_{a_i(t)}$ the links become those of Section 1. All these charts are translations, and translations commute. So *a holonomy that is a translation is the same translation in both descriptions*, and a holonomy that is not a translation is not one in the other description either. From now on everything is computed without charts.

A *gauge transformation* is a family $g_x$ of permutations acting on links in the same way.

**Largest holonomy group.** Let $\mathcal S$ be a set of permitted steps that generates a finite group $\langle\mathcal S\rangle$. $N_{\mathcal S}$ is the normal closure of $\lbrace x^{-1}y:x,y\in\mathcal S\rbrace$ in $\langle\mathcal S\rangle$, the smallest normal subgroup of $\langle\mathcal S\rangle$ that contains these elements. By Theorem A it is the largest holonomy group that steps in $\mathcal S$ can produce. For a constant word $u$ with free centres the permitted steps are $\mathcal S=\lbrace\Phi_u^{[c]}:c\in V\rbrace$.

## 3. Results

**Theorem A (the mechanism; standard).** Let the steps $P_i(t)$ be arbitrary elements of a group $G$. Fix a base $(o,t_0)$, put $B_{t_0}=1$ and $B_{t+1}=P_o(t)B_t$ for $0\le t<T$, which also determines $B_t$ for $t<t_0$. Define the *lassos*

$$
h_i(t)=B_{t+1}^{-1}P_i(t)B_t=B_t^{-1}P_o(t)^{-1}P_i(t)B_t . \tag{3.1}
$$

1. $\mathrm{Hol}(o,t_0)$ is generated by the elements $h_i(t)$ with $i\ne o$ and $0\le t<T$. Loops inside one time slice have trivial holonomy. Non-abelian holonomy needs $(\lvert\Gamma\rvert-1)T\ge2$.
2. Let $N$ be a normal subgroup of $G$. All holonomies lie in $N$ if and only if at every tick $t<T$ all steps $P_i(t)$, $i\in\Gamma$, lie in one coset of $N$.
3. If all steps lie in a subset $\mathcal S$ of a finite group, then $\mathrm{Hol}(o,t_0)\subseteq N_{\mathcal S}$. On every connected $\Gamma$ with at least two cells some $T$ and some schedule with steps in $\mathcal S$ give $\mathrm{Hol}(o,0)=N_{\mathcal S}$. The quotient $\langle\mathcal S\rangle/N_{\mathcal S}$ is cyclic, generated by the common image of the elements of $\mathcal S$.

**Theorem B (rotations about moving centres).** Let $P_i(t)=\mathcal R_{\omega,a_i(t)}$ with arbitrary centres $a_i(t)$.

1. The holonomy of a closed walk at $(o,t_0)$ is the translation by $\sum\omega^{1+t_0-t}(a_o(t)+a_i(t))$. The sum runs over the temporal links of the walk, taken by cell $i$ at tick $t$ in either direction.
2. The plaquette of $i,j$ at tick $t$ is the translation by $\omega(a_i(t)+a_j(t))$. It is trivial if and only if $a_i(t)=a_j(t)$.
3. $\mathrm{Hol}(o,t_0)$ consists of the translations by the $\mathbb F_2$-span $W$ of the vectors

   $$
   \omega^{1+t_0-t}\bigl(a_i(t)+a_j(t)\bigr),\qquad ij\ \text{an edge of }\Gamma,\quad 0\le t\le T-1 . \tag{3.2}
   $$

   It is elementary abelian of order at most $2^{\min(6,(\lvert\Gamma\rvert-1)T)}$. The centres of the last slice $t=T$ do not enter.
4. Every subspace of $V$ of dimension at most $(\lvert\Gamma\rvert-1)T$ occurs as $W$.
5. If the centres do not depend on time and $T\ge2$, then $W$ is the $\mathbb F_4$-span of the differences $a_i+a_j$, and the order is $1$, $4$, $16$ or $64$.
6. Two centre schedules $a,a'$ are related by a gauge transformation with values in the translations if and only if $a_i(t)+a'_i(t)$ is independent of $i$ for every $t<T$, and also if and only if all their plaquettes agree. For finite $\Gamma$ there are exactly $64^{(\lvert\Gamma\rvert-1)T}$ classes.
7. Let time be a circle instead, with slices $t\in\mathbb Z/T$ and $T\ge1$. If $3\mid T$, all holonomies are translations. If $3\nmid T$, let $W'$ be the $\mathbb F_4$-span of the vectors (3.2). The holonomy group then has order $3\lvert W'\rvert$, it contains rotations about a centre, and it is abelian if and only if all plaquettes are trivial.

**Theorem C (affine steps).** Let $V$ be any abelian group and $P_i(t)=\tau_{c_i(t)}M_i(t)$ with $M_i(t)\in\mathrm{Aut}(V)$, the *linear part*.

1. A plaquette is a translation if and only if its two cells have the same linear part at that tick.
2. All holonomies are translations if and only if at every tick $t<T$ all cells have the same linear part $M(t)$.
3. In that case put $\ell_{t_0}=1$ and $\ell_{t+1}=M(t)\ell_t$. The holonomy group consists of the translations by the subgroup generated by the elements $\ell_{t+1}^{-1}(c_i(t)-c_j(t))$, $ij$ an edge, $t<T$.
4. Let $V$ be an elementary abelian 2-group and $P$ a permutation of $V$. The steps $\tau_cP\tau_c$, $c\in V$, give only translation holonomies on all networks if and only if $P$ is affine.
5. Unequal linear parts are necessary for non-abelian holonomy of affine steps and not sufficient. Let $\Gamma$ consist of two cells, one running the word 0 and the other the word 2 at every tick, both with centre 42. Then the holonomy group is $\lbrace1,h_0,h_1,h_0h_1\rbrace\cong C_2\times C_2$ for all $T\ge2$, and only its identity is a translation.

**Theorem D (gate words about moving centres).**

1. (*Plaquettes.*) Let two neighbours run $u$ with offset $c=(r,s)$ and $u'$ with offset $c'=(r',s')$. Their plaquette is a translation if and only if (i) $u$ and $u'$ have code 2 on the same axes and code 3 on the same axes, and (ii) on every axis $k$ with code 3, $r$ and $r'$ agree in the bits $k+1$ and $k+2$.
2. (*One common word per tick.*) Let all cells run the same word $u(t)$ at tick $t$, for any fixed sequence $u(0),\dots,u(T-1)$, and let only the centres be free. All holonomies are translations for all choices of centres if and only if $\lvert\Gamma\rvert=1$ or no $u(t)$ has a code 3. All holonomy groups are abelian for all choices of centres if and only if $(\lvert\Gamma\rvert-1)T\le1$ or no $u(t)$ has a code 3.
3. (*Explicit examples for a constant word $u$ with $u_k=3$.*)
   - Two cells, two ticks, *constant* centres 42 and 14, 56, 35 for $k=0,1,2$: $h_0$ and $h_1$ do not commute.
   - Three cells, one tick, offsets $0$, $(e_{k+1},e_{k+1})$, $(0,e_{k+2})$: the two lassos do not commute.

   Both sizes are the least possible by Theorem A.
4. (*Constant word without code 3.*) The largest holonomy group consists of the translations by $\mathrm{im}(1+M)$, $M$ the linear part of $\Phi_u$. Its order is $2^{3+\kappa}$, where $\kappa$ is the number of codes 2.
5. (*Constant word with all codes in $\lbrace2,3\rbrace$, not 42; seven words.*) The largest holonomy group is $\mathrm{Alt}(64)$, all even permutations of the states. Two cells with constant centres reach it after 4 ticks if at least two codes are 3, and after 6 ticks if one code is 3. With constant centres and two cells, fewer ticks do not suffice. (*Finite computation, except for the inclusion in $\mathrm{Alt}(64)$.*)
6. (*Rotation after a common word.*) Let $P_i(t)=\mathcal R_{\omega,a_i(t)}\circ\Phi_u$. If $u$ has no code 3, all holonomies are translations. If $u$ has a code 3, one tick always gives an abelian group. For two cells with constant centres $a,b$, put $\omega(a+b)=(y',y'')$. Then $h_0$ and $h_1$ commute if and only if

   $$
   y'_{k+1}y''_{k+2}+y'_{k+2}y''_{k+1}=0\quad\text{for all axes }k\text{ with }u_k=3 .
   $$

   For every $u$ with a code 3 and every $a$ some centres $b$ violate this. For $u=63$ and $a=42$ the centre $b=54$ does.
7. Whatever gate words, rotations and centres the cells use, varying with cell and tick, every holonomy is an even permutation. So $\mathrm{Alt}(64)$ is the largest holonomy group the atlas can have.
8. (*A word that turns by itself.*) Let all cells carry the word $u(t+1)=\mathcal R_{\omega,42}(u(t))$, as in formula (38.53.4) with $\Delta=0$, starting from $u$, and let $\lvert\Gamma\rvert\ge2$ and $T\ge3$. All holonomies are translations for all choices of centres if and only if $u=42$. All holonomy groups are abelian for all choices of centres if and only if $u=42$. For $T=2$ both hold if and only if no code of $u$ is 1 or 3.

**Theorem E (largest holonomy groups for mixed affine steps).** Each item names a set $\mathcal S$ of permitted steps and gives $N_{\mathcal S}$. Here $V=\mathbb F_2^2\oplus\mathbb F_4^2$ is the decomposition explained in Section 8, and $\mathrm{SL}_2(4)$ acts trivially on the first summand and naturally on the second.

1. Rotations about all centres together with the wave: $V\rtimes\mathrm{SL}_2(4)$, of order $3840$. Carrying the wave to all centres as well changes nothing.
2. One rotation $\mathcal R_{\omega,a}$ and one wave $\tau_c\Phi_{42}\tau_c$, which fixes the state $c$. Put $a+c=(p,n)$. The largest group is $N_U\times N_E$. Here $N_U$ is trivial if $p$ and $n$ both have an even number of ones and has order 4 otherwise. $N_E\cong\mathrm{SL}_2(4)$ if $p+n\in\lbrace0,\mathbf 1\rbrace$, and $N_E\cong\mathbb F_4^2\rtimes\mathrm{SL}_2(4)$ otherwise. The orders $60,240,960,3840$ occur for $4,12,12,36$ of the 64 values of $a+c$. If both steps fix the same state, the group is $\mathrm{SL}_2(4)\cong\mathrm{Alt}(5)$, of order 60. If a rotation about $a$ is combined with the word 42 carried to the same centre $a$, then $c=a+42$ and the order is 240.
3. The words 0 and 42, both with centre 42: the dihedral group of order 30. Two cells reach it in two ticks.
4. All 27 words without code 3, with centre 42: the full affine group $\mathrm{AGL}_6(2)$, of order $1290157424640$.

**Computation (no written proof).** For the 30 words that contain a code 3 and also a code 0 or 1, all centres permitted, the exact orders of the largest holonomy groups are as follows. That these groups are not abelian is proved in Theorem D.3.

| word | number of words | order |
| --- | ---: | ---: |
| one code 3, no code 2 | 12 | $256=2^8$ |
| $u_k=3$, $u_{k+1}=2$, $u_{k+2}\in\lbrace0,1\rbrace$ | 6 | $1024=2^{10}$ |
| $u_k=3$, $u_{k+2}=2$, $u_{k+1}\in\lbrace0,1\rbrace$ | 6 | $165888=2^{11}3^4$ |
| two codes 3, one code 0 or 1 | 6 | $21233664=2^{18}3^4$ |

**What this says about question 2.** The curvature of the rotations with moving centres is abelian. Among the cells of the book non-abelian curvature needs at least one of two things. Either two cells ticked together make affine steps with different linear parts, which is not yet sufficient (C.5). Or some step contains the NAND gate, and then the same word in all cells is enough if the centres differ in a suitable way (D.3). So the plausible rule "non-abelian curvature requires neighbouring cells to run different gate words" is true for affine words and false for words with a NAND digit.

## 4. Proof of Theorem A

*Part 1.* A spatial link at time $t$ carries $1=B_t\thinspace 1\thinspace B_t^{-1}$. The link from $(i,t)$ to $(i,t+1)$ carries $P_i(t)=B_{t+1}h_i(t)B_t^{-1}$, and its reverse $B_th_i(t)^{-1}B_{t+1}^{-1}$. Along a walk the factors $B$ at the intermediate nodes cancel, because $B$ depends on time only, and $B_{t_0}=1$ at both ends. So a closed walk whose temporal links are taken in order by the cells $i_1,\dots,i_m$ at the ticks $t_1,\dots,t_m$ with directions $\varepsilon_r=\pm1$ (up, down) has the holonomy

$$
h_{i_m}(t_m)^{\varepsilon_m}\cdots h_{i_1}(t_1)^{\varepsilon_1}. \tag{4.1}
$$

Since $h_o(t)=1$, the holonomy group lies in the group generated by the $h_i(t)$ with $i\ne o$. Conversely $h_i(t)$ is the holonomy of the following closed walk. Go along the time line of $o$ from $(o,t_0)$ to $(o,t)$, then in the slice $t$ to $(i,t)$, up to $(i,t+1)$, back in the slice $t+1$ to $(o,t+1)$, down to $(o,t)$, and return to $(o,t_0)$ along the time line of $o$. The only temporal link of this walk not taken by $o$ is the one from $(i,t)$, taken upwards. A loop inside one slice has no temporal link. There are $(\lvert\Gamma\rvert-1)T$ generators, and one element generates a cyclic group.

*Part 2.* By part 1 the first condition says $h_i(t)\in N$ for all $i$ and $t<T$. As $N$ is normal, (3.1) turns this into $P_o(t)^{-1}P_i(t)\in N$, that is $P_i(t)N=P_o(t)N$.

*Part 3.* All elements of $\mathcal S$ have the same image modulo $N_{\mathcal S}$. This gives the last sentence and, by part 2 with $G=\langle\mathcal S\rangle$ and $N=N_{\mathcal S}$, the inclusion. For the equality choose a cell $j\ne o$. In a finite group every element of $\langle\mathcal S\rangle$ is a product of elements of $\mathcal S$ without inverses. List all triples $(g,x,y)\in\langle\mathcal S\rangle\times\mathcal S\times\mathcal S$. Let $o$ run steps of $\mathcal S$ until $B_t=g$ for the first triple. At that tick let $o$ make the step $x$ and $j$ the step $y$. Continue with $o$ until $B_t$ is the $g$ of the second triple, and so on. At all other ticks and in all other cells copy the step of $o$. The lassos of $j$ then include all $g^{-1}x^{-1}yg$, and these generate $N_{\mathcal S}$. $\square$

## 5. Proof of Theorem B

By (2.1), $\mathcal R_{\omega,a}^{-1}(w)=\omega^2w+\omega a$. Hence

$$
\mathcal R_{\omega,a}^{-1}\mathcal R_{\omega,b}(w)=\omega^2(\omega w+\omega^2b)+\omega a=w+\omega(a+b). \tag{5.1}
$$

This is part 2, because multiplication by $\omega$ is injective.

*Parts 1 and 3.* $B_t$ is affine with linear part $\omega^{t-t_0}$. If $B$ is an affine bijection with linear part $\ell$, then $B^{-1}\tau_vB=\tau_{\ell^{-1}v}$. So (3.1) and (5.1) give

$$
h_i(t)=\tau_{v_i(t)},\qquad v_i(t)=\omega^{1+t_0-t}\bigl(a_o(t)+a_i(t)\bigr). \tag{5.2}
$$

Part 1 is now (4.1); the directions do not matter because $-v=v$. By Theorem A.1 the group consists of the translations by the span of the $v_i(t)$. For fixed $t$ the vectors $a_o+a_i$, $i\in\Gamma$, and the vectors $a_i+a_j$, $ij$ an edge, have the same span: $a_i+a_j=(a_o+a_i)+(a_o+a_j)$, and $a_o+a_i$ is the sum of the edge differences along a path from $o$ to $i$. This gives (3.2). The number of generators is $(\lvert\Gamma\rvert-1)T$ and $\dim_{\mathbb F_2}V=6$.

*Part 4.* Given vectors $x_{i,t}$ for $i\ne o$, $t<T$, put $a_o=0$ and $a_i(t)=\omega^{t-t_0-1}x_{i,t}$. Then $v_i(t)=x_{i,t}$. Choose the $x_{i,t}$ so that they span the given subspace.

*Part 5.* Put $d=a_i+a_j$. The exponent $1+t_0-t$ takes two consecutive values $m,m+1$, and $\omega^md+\omega^{m+1}d=\omega^{m+2}d$. So all multiples $\omega^kd$ lie in $W$. Conversely the generators (3.2) are $\mathbb F_4$-multiples of differences. A subspace of $\mathbb F_4^3$ has $4^\rho$ elements with $0\le\rho\le3$.

*Part 6.* A translation-valued gauge transformation conjugates holonomies at a node by a translation and so does not change them. Hence equivalent schedules have equal plaquettes. By (5.1) equal plaquettes mean $a_i(t)+a_j(t)=a'_i(t)+a'_j(t)$ on all edges for $t<T$. As $\Gamma$ is connected, $a_i(t)+a'_i(t)=\delta(t)$ is then independent of $i$. Conversely, given such $\delta$, put $\gamma(0)=0$, $\gamma(t+1)=\omega\gamma(t)+\omega^2\delta(t)$. The gauge transformation $g_{(i,t)}=\tau_{\gamma(t)}$ leaves the spatial links trivial, and

$$
\tau_{\gamma(t+1)}\mathcal R_{\omega,a}\tau_{\gamma(t)}(w)=\omega w+\omega\gamma(t)+\omega^2a+\gamma(t+1)=\omega w+\omega^2(a+\delta(t))=\mathcal R_{\omega,a+\delta(t)}(w).
$$

So it carries $a$ to $a'$. The classes correspond to the families $v_i(t)$, $i\ne o$, $t<T$, of vectors in $V$, and every family occurs by part 4.

*Part 7.* Take the base time 0, $B_0=1$, $B_{t+1}=P_o(t)B_t$ for $t\le T-1$ and $Q=B_T$. The link of cell $i$ that closes the circle goes from slice $T-1$ to slice 0 and carries $P_i(T-1)=B_Th_i(T-1)B_{T-1}^{-1}$. In the frame $B_0,\dots,B_{T-1}$ it is $Q\thinspace h_i(T-1)$, and all other links are as before. So the holonomy group is generated by $Q$ and the $h_i(t)$, $0\le t<T$. $Q$ is affine with linear part $\omega^T$. If $3\mid T$, all generators are translations. If $3\nmid T$, conjugation by $Q$ sends $\tau_v$ to $\tau_{\omega^Tv}$, so the group contains $\tau_v$ for all $v\in W'$. These translations form a normal subgroup, and the quotient is generated by the image of $Q$. $Q$ is a rotation $w\mapsto\omega^{\pm1}w+q$. It has a fixed state, because $1+\omega^{\pm1}\ne0$, and order 3, and $Q^{\pm1}$ is not a translation. So the order is $3\lvert W'\rvert$. If all plaquettes are trivial, the group is $\langle Q\rangle$. Otherwise some $v_i(t)=v\ne0$ and $Q\tau_vQ^{-1}=\tau_{\omega^Tv}\ne\tau_v$. $\square$

*Remarks.* In part 3 the range $t\le T-1$ matters. With one slice ($T=0$) and two cells with centres 0 and 1 all holonomies are trivial, although $\omega(0+1)=2\ne0$. Part 7 shows that the abelian statement needs an open time interval or a period divisible by 3. No proof in this section uses that there are three axes: for $V=\mathbb F_4^m$ replace 6 by $2m$ and 64 by $4^m$.

## 6. Proof of Theorem C

*Part 1.* $P_i^{-1}P_j(w)=M_i^{-1}(M_jw+c_j-c_i)$ has the linear part $M_i^{-1}M_j$. *Part 2* is Theorem A.2 with $G=V\rtimes\mathrm{Aut}(V)$ and $N$ the normal subgroup of translations, whose cosets are the linear parts. *Part 3.* $B_t$ has linear part $\ell_t$, and $P_o(t)^{-1}P_i(t)$ is the translation by $M(t)^{-1}(c_i(t)-c_o(t))$. So $h_i(t)$ is the translation by $\ell_t^{-1}M(t)^{-1}(c_i(t)-c_o(t))=\ell_{t+1}^{-1}(c_i(t)-c_o(t))$. Pass from $o$ to edges as in Section 5.

*Part 4.* If $P$ is affine, all $\tau_cP\tau_c$ have the same linear part, and part 2 applies. Conversely take two cells and one tick. For all $a,b$ the map $(\tau_aP\tau_a)^{-1}\tau_bP\tau_b=\tau_a\thinspace P^{-1}\tau_{a+b}P\thinspace \tau_b$ is a translation. So for every $c$ there is $v(c)$ with $P^{-1}\tau_cP=\tau_{v(c)}$, that is

$$
P(x+v(c))=P(x)+c\qquad(x,c\in V).
$$

The map $v$ is an injective homomorphism, because $c\mapsto P^{-1}\tau_cP$ is one. Take $x=0$: $P(v(c))=P(0)+c$. For $y\in V$ put $c=P(y)+P(0)$. Then $P(v(c))=P(y)$, so $v(c)=y$. Hence $v$ is bijective and $P(y)=P(0)+v^{-1}(y)$ is affine.

*Part 5.* Necessity is part 2. Let $o$ run $\Phi_0$, the exchange of $p$ and $n$, and let $j$ run $\Phi_u$ with $u=(2,0,0)$. Then $h_0=\Phi_0^{-1}\Phi_u$ adds $n_1$ to $p_0$ and changes nothing else. Conjugating by $\Phi_0$ exchanges the roles of $p$ and $n$: $h_1=\Phi_0^{-1}h_0\Phi_0$ adds $p_1$ to $n_0$, then $h_2=h_0$, and so on. $h_0$ changes $p_0$ and reads $n_1$, while $h_1$ changes $n_0$ and reads $p_1$. So they commute, both have order 2, and the group is as stated. Its three other elements are linear maps different from the identity, so they are not translations. $\square$

## 7. Proof of Theorem D

**Lemma 1.** Let $c=(r,s)$, $c'=(r',s')$ and $\delta=r+s+r'+s'$. Then

$$
\bigl(\Phi_u^{[c]}\bigr)^{-1}\Phi_{u'}^{[c']}(p,n)=\bigl(p+\lambda(n),\ n+\delta\bigr),\qquad \lambda(n)=\delta+F(n+s',u')+F(n+s'+r+r',u).
$$

*Proof.* From the definition $\Phi_u^{[c]}(p,n)=(n+r+s,\ p+r+s+F(n+s,u))$. The inverse is $(p',n')\mapsto(n'+r+s+F(p'+r,u),\ p'+r+s)$, because $n=p'+r+s$ gives $n+s=p'+r$. Apply it to $p'=n+r'+s'$, $n'=p+r'+s'+F(n+s',u')$. $\square$

*Part 1.* The plaquette is a translation if and only if $\lambda$ is constant. With $m=n+s'$ and $q=r+r'$ this says that $F(m,u')+F(m+q,u)$ does not depend on $m$. Look at the component $k$. If both codes are 0 or 1, it is constant. If both are 2, it is $q_{k+1}$. If both are 3, it is

$$
q_{k+2}m_{k+1}+q_{k+1}m_{k+2}+q_{k+1}q_{k+2},
$$

which is constant if and only if $q_{k+1}=q_{k+2}=0$. If one code is 0 or 1 and the other is 2 or 3, it is a constant plus a nonconstant polynomial of degree 1 or 2 in the bits of $m$. If the codes are 2 and 3, it contains the monomial $m_{k+1}m_{k+2}$. A multilinear polynomial over $\mathbb F_2$ with a nonconstant monomial is not a constant function. $\square$

**Two identities.** The bits $p$ enter $\Phi_v$ additively, so $\Phi_v\tau_{(b,0)}=\tau_{(0,b)}\Phi_v$ for every word $v$ and every $b\in\mathbb F_2^3$. Hence

$$
\Phi_v^{[(b,0)]}\,\Phi_v^{-1}=\tau_{(b,b)},\qquad \Phi_v^{-1}\,\Phi_v^{[(0,b)]}=\tau_{(b,b)}. \tag{7.1}
$$

For the first, $\tau_{(b,0)}\Phi_v\tau_{(b,0)}\Phi_v^{-1}=\tau_{(b,0)}\tau_{(0,b)}$. For the second, $\Phi_v^{-1}\tau_{(0,b)}\Phi_v\tau_{(0,b)}=\tau_{(b,0)}\tau_{(0,b)}$.

*Part 3, three cells.* Let the base cell have offset 0. For the offset $(e_{k+1},e_{k+1})$ Lemma 1 gives $\delta=0$ and the lasso

$$
f(p,n)=(p+\lambda(n),n),\qquad \lambda(n)=F(n+e_{k+1},u)+F(n,u),\qquad \lambda_k(n)=n_{k+2}. \tag{7.2}
$$

For the offset $(0,e_{k+2})$ the lasso is $g=\tau_{(e_{k+2},e_{k+2})}$ by (7.1). The bit $p_k$ of $fg(p,n)$ is $p_k+n_{k+2}+1$ and that of $gf(p,n)$ is $p_k+n_{k+2}$. So $fg$ and $gf$ differ at every state.

*Part 3, two cells.* Write $F(n)$ for $F(n,u)$ and $P=\Phi_u$. Let $o$ have offset 0 and $j$ the offset $(e_{k+1},e_{k+2})$, and put $\delta=e_{k+1}+e_{k+2}$. By Lemma 1

$$
h_0(p,n)=(p+\lambda(n),\ n+\delta),\qquad \lambda(n)=\delta+F(n+e_{k+2})+F(n+\delta).
$$

As the steps do not depend on time, $h_1=P^{-1}h_0P$. Put $q=p+F(n)$. Then $P(p,n)=(n,q)$, $h_0(n,q)=(n+\lambda(q),q+\delta)$, and the second component of $P^{-1}(p',n')$ is $p'$. So the second component of $h_1(p,n)$ is $n+\lambda(p+F(n))$. Therefore the second components of $h_1h_0(p,n)$ and $h_0h_1(p,n)$ are $n+\delta+\lambda(q')$ and $n+\delta+\lambda(q)$ with

$$
q'=p+\lambda(n)+F(n+\delta)=q+\delta+F(n)+F(n+e_{k+2}).
$$

The three indices $k,k+1,k+2$ are distinct, so $\delta_k=0$, and since $u_k=3$

$$
\lambda_k(m)=m_{k+1}(m_{k+2}+1)+(m_{k+1}+1)(m_{k+2}+1)=m_{k+2}+1 .
$$

So the bits $n_k$ of $h_1h_0(p,n)$ and $h_0h_1(p,n)$ differ by $(q+q')_{k+2}=1+F_{k+2}(n)+F_{k+2}(n+e_{k+2})$. The component $F_{k+2}$ depends only on the bits $n_{k+3}=n_k$ and $n_{k+4}=n_{k+1}$, whatever the code $u_{k+2}$ is. So the last two terms cancel and the difference is 1 at every state. As a number, the offset $(e_{k+1},e_{k+2})$ is $4^{k+1}+2\cdot4^{k+2}$ with exponents modulo 3, that is $36,18,9$ for $k=0,1,2$. Adding 42 gives the centres $14,56,35$. $\square$

*Part 2.* If no $u(t)$ has a code 3, all cells have the same linear part at every tick, and Theorem C.2 applies. If $\lvert\Gamma\rvert=1$ there is no lasso, and if $(\lvert\Gamma\rvert-1)T\le1$ the group is cyclic. Now let $\lvert\Gamma\rvert\ge2$ and let $w=u(t_1)$ have code 3 on the axis $k$. By part 1 a plaquette at tick $t_1$ is not a translation if the offsets of its cells differ in the bit $r_{k+1}$. This proves the first statement. For the second let $(\lvert\Gamma\rvert-1)T\ge2$.

*At least three cells.* Use the three-cell example at tick $t_1$, with base $(o,t_1)$, and offset 0 everywhere else. Holonomy groups at different base points are conjugate.

*At least two cells and two ticks, $t_1\ge1$.* Let $v=u(t_1-1)$. All offsets are 0 except that a cell $j\ne o$ has the offset $(e_{k+2},0)$ at tick $t_1-1$ and $(e_{k+1},e_{k+1})$ at tick $t_1$. Conjugated by $B_{t_1}$, the lassos $h_j(t_1-1)$ and $h_j(t_1)$ become

$$
P_j(t_1-1)P_o(t_1-1)^{-1}=\Phi_v^{[(e_{k+2},0)]}\Phi_v^{-1}=\tau_{(e_{k+2},e_{k+2})},\qquad P_o(t_1)^{-1}P_j(t_1)=f
$$

with $f$ from (7.2) for the word $w$. These are the maps $g$ and $f$ of the three-cell example, and they do not commute.

*At least two cells and two ticks, $t_1=0$.* Let the offsets be 0 except for $(0,e_{k+1})$ at tick 0 and $(0,e_{k+2})$ at tick 1 in the cell $j$. With base $(o,0)$ and (7.1), $h_j(0)=\tau_{(e_{k+1},e_{k+1})}$ and $h_j(1)=\Phi_w^{-1}\tau_{(e_{k+2},e_{k+2})}\Phi_w$, whatever the word at tick 1 is. The second map sends $(p,n)$ to $(p+F(n,w)+e_{k+2}+F(n+e_{k+2},w),\ n+e_{k+2})$. Its bit $p_k$ is $p_k+n_{k+1}$. Composing with $h_j(0)$ before or after changes this to $p_k+n_{k+1}+1$ or leaves it. So the two products differ at every state. $\square$

*Part 4.* Write $\Phi_u=\tau_{v_0}M$ with $M(p,n)=(n,p+Cn)$, where $(Cn)_k=n_{k+1}$ if $u_k=2$ and $0$ otherwise. Then $\Phi_u^{[c]}=\tau_{(1+M)c}\Phi_u$, and $(\Phi_u^{[c]})^{-1}\Phi_u^{[c']}$ is the translation by $M^{-1}(1+M)(c+c')$. These vectors form $M^{-1}(1+M)V=\mathrm{im}(1+M)$, since $M$ commutes with $1+M$. This subspace is stable under $M$, so $N_{\mathcal S}$ is the group of its translations. The kernel of $1+M$ is given by $p=n$ and $Cn=0$. The $\kappa$ nonzero rows of $C$ are different unit vectors, so the kernel has dimension $3-\kappa$ and the image has dimension $3+\kappa$. $\square$

*Part 6.* If $u$ has no code 3, all steps are affine with the linear part of $\omega\Phi_u$, and Theorem C.2 applies. In general put $P=\mathcal R_{\omega,a}\Phi_u$ and $x=\omega^2(a+b)$. By (2.1) $\mathcal R_{\omega,b}=\tau_x\mathcal R_{\omega,a}$, so a cell with centre $b$ makes the step $\tau_xP$, and its lasso is $P^{-1}\tau_xP$. With one tick all lassos lie in the abelian group $P^{-1}\lbrace\tau_v\rbrace P$. For two cells and constant centres $h_0=P^{-1}\tau_xP$ and $h_1=P^{-1}h_0P$. Conjugation by $P$ shows that $h_0$ and $h_1$ commute if and only if $\tau_x$ and $h_0$ commute. Since $\mathcal R_{\omega,a}^{-1}\tau_x\mathcal R_{\omega,a}=\tau_{\omega^{-1}x}$, we have $h_0=\Phi_u^{-1}\tau_y\Phi_u$ with $y=\omega(a+b)=(y',y'')$, that is

$$
h_0(p,n)=\bigl(p+y''+F(n)+F(n+y'),\ n+y'\bigr),\qquad x=\omega y=(y'',\ y'+y'').
$$

So $h_0$ commutes with $\tau_x$ if and only if $F(n)+F(n+y')$ does not change when $n$ is replaced by $n+y'+y''$. In other words, the second difference of $F$ in the directions $y'$ and $z=y'+y''$ vanishes. On an axis with code 0, 1 or 2 it vanishes because $F_k$ has degree at most 1. On an axis $k$ with code 3 it is the constant $y'_{k+1}z_{k+2}+y'_{k+2}z_{k+1}=y'_{k+1}y''_{k+2}+y'_{k+2}y''_{k+1}$. It is 1 for $y'=e_{k+1}$, $y''=e_{k+2}$, and for given $a$ the vector $y=\omega(a+b)$ takes every value. For $a=42$ and $b=54$, $a+b=28=(e_1+e_2,e_1)$ and $\omega(a+b)=(e_1,e_2)$, which gives 1 for $k=0$. $\square$

*Part 7.* A translation by $v\ne0$ is a product of 32 disjoint transpositions. $\mathcal R_{\omega,a}$ has order 3. $\Phi_u$ is the map $(p,n)\mapsto(p+F(n,u),n)$ followed by the exchange of $p$ and $n$. The first map moves, for each $n$ with $F(n,u)\ne0$, all eight values of $p$ in four transpositions. The exchange is a product of three maps, each exchanging $p_k$ and $n_k$ and made of 16 transpositions. So all steps are even, and so are all holonomies. $\square$

*Part 5 (finite computation).* The inclusion in $\mathrm{Alt}(64)$ is part 7. For the lower bound take two cells with centres 42 and $a_j$ and the constant word $u$. By Theorem A.1 the lassos $h_0,\dots,h_{T-1}$ with $h_0=\Phi_u^{-1}\Phi_u^{[a_j+42]}$ and $h_{t+1}=\Phi_u^{-1}h_t\Phi_u$ generate the holonomy group at $(o,0)$. By C. Jordan's theorem a primitive permutation group of finite degree that contains a 3-cycle contains the alternating group. The program checks on the 64 states that the group is transitive, that for every $b\ne0$ the smallest block containing $0$ and $b$ is the whole set, so that the group is primitive, and that the power stated in the table is a 3-cycle.

| word $(u_0,u_1,u_2)$ | centres | $T$ | element | exponent that gives a 3-cycle |
| --- | --- | ---: | --- | ---: |
| $(3,3,3)=63$ | 42, 14 | 4 | $h_2h_3h_1h_0$ | 68 |
| $(2,3,3)$, $(3,3,2)$, $(3,2,3)$ | 42 and 45, 27, 54 | 4 | $h_3h_1h_1h_0$ | 940 |
| $(2,2,3)$, $(2,3,2)$, $(3,2,2)$ | 42 and 45, 27, 54 | 6 | $h_5h_1h_0$ | 59 |

Independently of Jordan's theorem, an exact Schreier–Sims computation of all seven groups returns the order $64!/2$. Conjugation by a translation shows that for two cells with constant centres only the difference of the centres matters. The same computation for all 63 differences shows that $T-1$ ticks never suffice for two cells. It was carried out for the words $(3,3,3)$, $(2,3,3)$ and $(2,2,3)$. The other four words follow by a cyclic relabelling of the axes, which carries $\Phi_u$ to the step of the shifted word. For $u=63$ and the centres 42 and 14 the orders for $T=1,2,3$ are $4$, $128$ and $214627159308600708325504450560$. $\square$

*Part 8.* $\mathcal R_{\omega,42}$ sends every digit along $0\to1\to3\to0$ and fixes 2. The word 42 therefore stays, and it has no code 3. In any other word some digit differs from 2 and equals 3 at one of the ticks $0,1,2$. For $T=2$ a code 3 occurs at tick 0 or 1 if and only if $u$ has a digit 3 or 1. Since $(\lvert\Gamma\rvert-1)T\ge2$, part 2 gives all statements. $\square$

## 8. Proof of Theorem E

**The decomposition.** Let $E\subset\mathbb F_2^3$ be the space of vectors with an even number of ones. Then $\mathbb F_2^3=\langle\mathbf 1\rangle\oplus E$, and $x=\lvert x\rvert\mathbf 1+x_E$ with $x_E=x+\lvert x\rvert\mathbf 1$, where $\lvert x\rvert$ is the number of ones modulo 2. The shift $S$ is the identity on $\langle\mathbf 1\rangle$. On $E$ it satisfies $S^2+S+1=0$, because $x+Sx+S^2x=\lvert x\rvert\mathbf 1$. So $E$ is a one-dimensional space over $\mathbb F_4$ on which $S$ acts as multiplication by an element $\theta\in\mathbb F_4\setminus\mathbb F_2$. With the two components $p$ and $n$ we get $V=U\oplus\mathbb F_4^2$, $U=\mathbb F_2^2$. The linear part $L=\omega$ of all rotations and the wave $M=\Phi_{42}$ respect this decomposition:

$$
L=M=\begin{pmatrix}0&1\cr1&1\end{pmatrix}\ \text{on }U,\qquad L=\begin{pmatrix}0&1\cr1&1\end{pmatrix},\quad M=\begin{pmatrix}0&1\cr1&\theta\end{pmatrix}\ \text{on }\mathbb F_4^2 .
$$

**Lemma 2.** On $\mathbb F_4^2$ the maps $L$ and $M$ generate $\mathrm{SL}_2(4)$, and the normal closure of $K=L^{-1}M$ in this group is the whole group. $L$, $M$ and $K$ have the orders 3, 5 and 2.

*Proof.* Both matrices have determinant 1. $L^2+L+1=0$ gives $L^3=1$. The characteristic polynomial $x^2+\theta x+1$ of $M$ has no root in $\mathbb F_4$, since a root $z$ would give $\theta=z+z^{-1}\in\lbrace0,1\rbrace$. So its roots are $\lambda,\lambda^4\in\mathbb F_{16}$ with $\lambda^5=1\ne\lambda$, and $M$ has order 5. Moreover

$$
K=L^{-1}M=\begin{pmatrix}1&1\cr1&0\end{pmatrix}\begin{pmatrix}0&1\cr1&\theta\end{pmatrix}=\begin{pmatrix}1&1+\theta\cr0&1\end{pmatrix}
$$

has order 2. So the order of $\langle L,M\rangle$ is divisible by 30. $\mathrm{SL}_2(4)\cong\mathrm{Alt}(5)$ has order 60 and is simple, so it has no subgroup of index 2, and $\langle L,M\rangle=\mathrm{SL}_2(4)$. The normal closure of $K\ne1$ is everything by simplicity. $\square$

On $V$ the wave has order $\mathrm{lcm}(3,5)=15$.

*Part 1.* $N_{\mathcal S}$ contains all $\mathcal R_{\omega,a}^{-1}\mathcal R_{\omega,b}$, hence all translations. Modulo translations it is the normal closure of $L^{-1}M$ in $\langle L,M\rangle$. This group is trivial on $U$ and equal to $\mathrm{SL}_2(4)$ on $\mathbb F_4^2$ by Lemma 2. The order is $64\cdot60$. Waves with other centres have the linear part $M$ too, so permitting them changes nothing. $\square$

*Part 2.* Conjugate by $\tau_a$. The two steps become $L$ and $W(w)=Mw+(1+M)d$ with $d=a+c=(p,n)$. All maps respect $V=U\oplus\mathbb F_4^2$. Let $d_U=(\lvert p\rvert,\lvert n\rvert)$ and $d_E=(p_E,n_E)$ be the components of $d$, and let $N_U$, $N_E$ be the images of $N_{\mathcal S}$ on the two summands. They are the normal closures of $L^{-1}W$ in the images of $\langle L,W\rangle$.

*On $U$* the map $L^{-1}W$ is the translation by $L^{-1}(1+L)d_U$. The map $1+L$ is invertible on $U$, and $L$ permutes the three nonzero vectors of $U$ cyclically. So $N_U$ is trivial if $d_U=0$ and consists of all four translations otherwise.

*On $\mathbb F_4^2$* the linear parts of $N_E$ form $\mathrm{SL}_2(4)$ by Lemma 2. The translations in $N_E$ are those by a subgroup of $\mathbb F_4^2$ that is stable under $\mathrm{SL}_2(4)$. This group is transitive on the nonzero vectors, so the subgroup is $0$ or everything. Let $W_E$ be the action of $W$. The square of $L^{-1}W_E(w)=Kw+L^{-1}(1+M)d_E$ is the translation by

$$
(1+K)L^{-1}(1+M)d_E=\begin{pmatrix}0&1+\theta\cr0&0\end{pmatrix}\begin{pmatrix}0&\theta\cr1&1\end{pmatrix}\begin{pmatrix}p_E\cr n_E\end{pmatrix}=\bigl((1+\theta)(p_E+n_E),\ 0\bigr).
$$

If $p_E\ne n_E$, this is a nonzero translation in $N_E$. Then $N_E$ contains all 16 translations and $N_E=\mathbb F_4^2\rtimes\mathrm{SL}_2(4)$, of order 960. If $p_E=n_E$, then $(L^{-1}W_E)^2=1$. Also $L^3=1$, and $W_E^5=1$, because $1+M$ is invertible on $\mathbb F_4^2$, so that $W_E$ is conjugate to $M$ by a translation. So $\langle L,W_E\rangle$ is a quotient of the group $\langle x,y\mid x^3=y^5=(x^{-1}y)^2=1\rangle$, the rotation group of the icosahedron, of order 60. It maps onto $\mathrm{SL}_2(4)$, of order 60 as well. Hence $\langle L,W_E\rangle\cong\mathrm{SL}_2(4)$, and $N_E$, which maps onto $\mathrm{SL}_2(4)$, is the same group. The condition $p_E=n_E$ says $(p+n)_E=0$, that is $p+n\in\lbrace0,\mathbf 1\rbrace$.

*Product.* $N_{\mathcal S}$ is a subgroup of $N_U\times N_E$ that maps onto both factors. $N_U$ is abelian. $N_E$ is perfect: $\mathrm{SL}_2(4)$ is, and in $\mathbb F_4^2\rtimes\mathrm{SL}_2(4)$ the commutators of a translation with linear maps give all translations by $(1+g)v$, which span $\mathbb F_4^2$. So the two factors have no common nontrivial quotient, and by Goursat's lemma $N_{\mathcal S}=N_U\times N_E$.

*Counting.* $p+n\in\lbrace0,\mathbf 1\rbrace$ holds for 16 of the 64 pairs. Among them $p$ and $n$ both have an even number of ones for the four pairs with $p=n\in E$; for $p+n=\mathbf 1$ the parities differ. Of the 16 pairs in $E\times E$ the other 12 have $p+n\notin\lbrace0,\mathbf 1\rbrace$. This gives $4,12,12,36$. Equal fixed states mean $a+c=0$. Equal centres mean $a+c=42=(0,\mathbf 1)$, so $N_U$ has order 4 and $N_E$ order 60. $\square$

*Part 3.* $X=\Phi_0$ exchanges $p$ and $n$, and $XMX(p,n)=(n+Sp,p)=M^{-1}(p,n)$. As $M$ has order 15, $\langle X,M\rangle$ is dihedral of order 30. $XM$ is a reflection, and in a dihedral group of order $2\cdot15$ all reflections are conjugate and generate the group. Let $o$ run $X$ and $j$ run $M$. Then $h_0=XM$, $h_1=X(XM)X=MX$ and $h_0h_1^{-1}=XM\cdot XM^{-1}=M^{-2}$, which generates $\langle M\rangle$. So two ticks suffice. $\square$

*Part 4.* $N_{\mathcal S}$ contains $\Phi_0^{-1}\Phi_u:(p,n)\mapsto(p+F(n,u),n)$ and its conjugate $(p,n)\mapsto(p,n+F(p,u))$ by $\Phi_0$. Words with one nonzero code give the four kinds of maps $p_k\mathrel{+}=1$, $n_k\mathrel{+}=1$, $p_k\mathrel{+}=n_{k+1}$ and $n_k\mathrel{+}=p_{k+1}$. The last two kinds run along the directed 6-cycle

$$
p_0\leftarrow n_1\leftarrow p_2\leftarrow n_0\leftarrow p_1\leftarrow n_2\leftarrow p_0
$$

through all six coordinates. For three different coordinates $x,y,z$ the commutator of $x\mathrel{+}=y$ and $y\mathrel{+}=z$ is $x\mathrel{+}=z$. So $N_{\mathcal S}$ contains all additions $x\mathrel{+}=y$ with $x\ne y$. These elementary matrices generate $\mathrm{GL}_6(2)$, and with the translations they generate $\mathrm{AGL}_6(2)$, of order $64\prod_{i=0}^{5}(64-2^i)$. All steps are affine, so $N_{\mathcal S}$ is not larger. $\square$

## 9. Literature and what is new

- *The mechanism.* Theorem A is the passage to the temporal gauge of lattice gauge theory, in which the links along the time line of one cell are made trivial. See K. G. Wilson, *Confinement of quarks*, Physical Review D 10 (1974), 2445–2459, [doi:10.1103/PhysRevD.10.2445](https://doi.org/10.1103/PhysRevD.10.2445), for holonomies on a lattice; F. J. Wegner, *Duality in generalized Ising models and phase transitions without local order parameters*, Journal of Mathematical Physics 12 (1971), 2259–2272, [doi:10.1063/1.1665530](https://doi.org/10.1063/1.1665530), for the group with two elements; and M. Creutz, *Gauge fixing, the transfer matrix, and confinement on a lattice*, Physical Review D 15 (1977), 1128–1136, [doi:10.1103/PhysRevD.15.1128](https://doi.org/10.1103/PhysRevD.15.1128), for the temporal gauge. In combinatorics a graph with group elements on its edges is a gain graph: T. Zaslavsky, *Biased graphs. I. Bias, balance, and gains*, Journal of Combinatorial Theory, Series B 47 (1989), 32–52, [doi:10.1016/0095-8956(89)90063-4](https://doi.org/10.1016/0095-8956(89)90063-4). No novelty is claimed for Theorem A.
- *Cellular automata and gauge fields.* P. Arrighi, G. Di Molfetta and N. Eon construct cellular automata that are invariant under a given local symmetry, *Non-abelian gauge-invariant cellular automata*, Theory and Practice of Natural Computing, Lecture Notes in Computer Science 11934, Springer, 2019, 211–221, [doi:10.1007/978-3-030-34500-6_15](https://doi.org/10.1007/978-3-030-34500-6_15), and *Gauge-invariance in cellular automata*, Natural Computing 22 (2023), 587–599, [doi:10.1007/s11047-022-09879-1](https://doi.org/10.1007/s11047-022-09879-1). Here the steps are given and the question is which holonomies they have.
- *Classical group theory.* That the affine maps are exactly the permutations that normalise the translations (behind C.4) is the case of an elementary abelian group of the description of the holomorph as the normaliser of a regular representation. Jordan's theorem is Theorem 13.3 of H. Wielandt, *Finite Permutation Groups*, Academic Press, 1964; it goes back to C. Jordan, *Théorèmes sur les groupes primitifs*, Journal de Mathématiques Pures et Appliquées (2) 16 (1871), 383–408. For cycles of any length see G. A. Jones, *Primitive permutation groups containing a cycle*, Bulletin of the Australian Mathematical Society 89 (2014), 159–165, [doi:10.1017/S000497271300049X](https://doi.org/10.1017/S000497271300049X). The presentation of the icosahedral group is in H. S. M. Coxeter and W. O. J. Moser, *Generators and Relations for Discrete Groups*, Springer, 4th edition 1980, [doi:10.1007/978-3-662-21943-0](https://doi.org/10.1007/978-3-662-21943-0). Goursat's lemma is from É. Goursat, *Sur les substitutions orthogonales et les divisions régulières de l'espace*, Annales scientifiques de l'École normale supérieure (3) 6 (1889), 9–102, [doi:10.24033/asens.317](https://doi.org/10.24033/asens.317). The Schreier–Sims method is described in Á. Seress, *Permutation group algorithms*, Cambridge University Press, 2003, [doi:10.1017/CBO9780511546549](https://doi.org/10.1017/CBO9780511546549).
- *Alternating groups from reversible rounds.* That simple reversible rounds generate alternating groups was shown for other families by D. Coppersmith and E. Grossman (1975) and by S. Even and O. Goldreich (1983); full references are in the note on Feistel cells named next.

Neighbouring notes in this repository:

- [Chart transitions, gated phases and their holonomy group](../chart-transition-holonomy-group.md) determines the group of order 192 generated by all charts and rotations. It shows that a holonomy with net rotation count 0 modulo 3 is a translation, computes one plaquette for the transport rule used here (its Example 1, our B.2), and counts flat connections on periodic lattices.
- [The permutations a reversible Feistel cell reaches](feistel-cell-groups.md) finds the group that *one* cell with centre 42 reaches with freely chosen words: $\mathrm{AGL}_6(2)$ without NAND, $\mathrm{Alt}(64)$ with it.
- [The two reversible learning gates](learning-gates-and-shift-coupled-groups.md) finds the group generated by one rotation about $a$ and the wave, of order 180, 720, 2880 or 11520. The groups in E.2 are normal subgroups of index 3 in these groups, with cyclic quotient as in Theorem A.3. Lemma 2 is contained there.
- [Which readings of a two-layer word survive a change of centre](recentring-orbits-and-nine-bit-load.md) applies the rotations to pairs of states and does not treat networks.

New relative to these notes are: the loop formula and the holonomy group for arbitrary centre schedules, with its realisation, its invariants and the case of periodic time (Theorem B, apart from B.2); the criteria for affine steps applied to this atlas (Theorem C); the whole of Theorem D, in particular that the same NAND word in all cells can give non-abelian holonomy, and for seven words the largest possible holonomy, when only the centres differ; and the groups of Theorem E. Theorem B is an elementary computation once Theorem A is known. A short literature search found no source for the statements about this cell. The search was limited, and no claim of priority is made.

## 10. Finite checks

The program [holonomy-with-moving-centres.py](holonomy-with-moving-centres.py) uses only the Python standard library, reads no files and uses a fixed random seed. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/holonomy-with-moving-centres.py
```

It prints one line per check and ends with `80 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 5 seconds of processor time. Group orders are computed with a deterministic Schreier–Sims algorithm in which every Schreier generator is sifted, so they are exact.

| Statement | Range checked |
| --- | --- |
| conventions | (38.53.3) and (39.20.8) for all states and centres; the local temporal link; order and cycles of the wave; affine words; the formula for $\Phi_u^{[c]}$, all 64 words and offsets |
| Theorem A | 300 random networks with steps in $S_4$: generators from a random spanning tree of space-time against $h_i(t)$, and part 2 for $N=\mathrm{Alt}(4)$; part 3 for 60 random subsets of $S_4$, two cells and 400 ticks |
| Theorem B | all $64^2$ plaquettes; 400 random networks with 1 to 5 cells and 0 to 5 ticks, 3200 random closed walks, with and without charts; all 2825 subspaces; all $64^2$ pairs of constant differences; 500 random gauge transformations; periodic time for $T=1,\dots,9$, 540 schedules |
| Theorem C | parts 1 to 3 on 300 random schedules with linear parts in $\mathrm{GL}_6(2)$; part 4 for all 40320 permutations of $\mathbb F_2^3$; part 5 for $T\le6$ |
| Theorem D | part 1 for all $64^3$ triples (word, word, difference of offsets), which is every case up to conjugation by a translation, and 4000 random cases of Lemma 1; the examples of parts 2 and 3 for all words and axes, 3072 and 48 cases; part 4 for all 27 words; part 5 as described in Section 7; part 6 for all 37 words with a code 3 and all $64^2$ pairs of centres; part 7 for all steps; part 8 for all 64 words and $T\le3$ |
| Theorem E | part 1; part 2 for all 64 values of $a+c$ and three values of $a$; the order 240 for all 64 equal centres; parts 3 and 4 |
| computation | the 30 orders of the table at the end of Section 3 |

The checks do not cover networks with more than five cells, more than nine ticks (apart from the schedules of 400 ticks used for A.3), or other fields. In the "if" direction of D.8 they test random centres only. The "if" direction of D.2 is a case of Theorem C.2, which is tested on random schedules, and it is not checked separately. The theorems are proved above in general, and these checks only test them. Two statements rest on the computation alone: the lower bound and the least number of ticks in D.5, and the 30 orders in the table of Section 3.

## 11. What remains open

- *Effective action and continuum limit.* The open problem of Section 39.20 also asks for a macroscopic effective action. Nothing here addresses it. A dynamics for the centres $a_i(t)$ is not given in the book, and none is assumed here.
- *Which transport rule the model should use.* Section 1 names two rules. The results hold for the one stated there.
- *Mixed affine schedules.* For affine cells with different linear parts, Theorem C gives a necessary condition for non-abelian holonomy and Theorem E the largest groups for some sets of steps. A closed criterion for exactly which schedules are non-abelian is not given, beyond the finite test that the generators $h_i(t)$ commute.
- *Structure of the 30 mixed groups.* The orders in the table of Section 3 are computed. A description of these groups by hand is missing, and so is a proof of D.5 without a finite computation.
