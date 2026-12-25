# Relabellings and time reversal in networks of Feistel cells

A 12-bit reversible cell has three axes. In a network every cell reads the public words of its neighbours, and on the way the axes are permuted. For the cube of eight cells in the book the permutations do not commute. This note determines which relabellings of cells and axes commute with the dynamics of such a network, if the controls are relabelled together with the cells. For the cube they form a group of order 24, and it takes each of the 24 pairs of a cell and an axis to every other in exactly one way. The rotation that turns the axes of all cells the same way is lost. A staggered rotation survives, which turns half of the cells one way and the other half the other way. What decides is a sign: in a connected network the axes of all cells can be rotated in place exactly when every closed walk passes an even number of transpositions. The second half of the note is about time. Running the network backwards is the same as running it forwards with the private digits turning the other way. As long as the controls are constant in time, an observer who sees only the public words can notice the difference, in every network.

## 1. The question

[Section 38.53.1](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s53-pure-binary-12bit-feistel-dynamics-3plus3plus6-dof-and-observer-gauge-bills.md#sec-ch38-53-1) of *Geometric Intuition for Quantum Computing* defines a cell with two public words $p,n$ of three bits and a private word $u$ of three digits. One tick is $(p,n,u)\mapsto(n, p\oplus F(n,u)\oplus E, R(u\oplus\Delta))$ (equation (38.53.4)), with a field $E$ from outside and a control $\Delta$. [Section 38.54.1](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch38-s54-multi-observer-96bit-reversible-simulation-firewalls-and-throat-drivers.md#sec-ch38-54-1) puts eight cells at the corners of a cube. A cell reads its three neighbours through the permutations $\sigma_{XY}$, $\sigma_{YZ}$ and $\rho_L$ of the axes (equation (38.54.1)). The section observes that $\sigma_{XY}\sigma_{YZ}\ne\sigma_{YZ}\sigma_{XY}$ and that this breaks "isotropic scalar addition".

Two questions follow.

- *Space.* Are the axes $X$, $Y$, $Z$ of this world really different? In other words, which relabellings of the cells and the axes turn the dynamics into itself, for this coupling and for others?
- *Time.* Both sections give an exact inverse of the step. For a cell whose private word stands still, Section 38.53.1 shows that exchanging $p$ and $n$ reverses the motion, and [Section 39.20.1](https://github.com/the-omega-institute/trureturing-books/blob/0a5dcc433a79076bedeed9a59acae2f78b3d1adf/books/quantum-geometry/en/ch39-s50-let-there-be-light-chiral-wave-time-observer-and-indras-net-omnipresence.md#sec-ch39-50-1) uses this for the word 42. What is the reversed motion when the private words turn? Can the reversed public history be a history of the same machine?

Short answers for the cube of the book:

- There are 24 symmetries. They act simply transitively on the 24 pairs (cell, axis). So no axis is distinguished, although the three couplings do not commute.
- The reversed motion is the motion of the same network in which the private digits turn $0\to3\to1\to0$ instead of $0\to1\to3\to0$, with suitably changed controls.
- The reversed public history of the world with all bits 0 is not a public history of the machine, whatever constant control is applied.

## 2. Definitions

**Words.** Let $\mathbb B=\lbrace0,1\rbrace$, and let $\oplus$ be addition of bits without carry. The *axes* are the elements $k$ of $\mathbb Z/3$. A public word is $b=(b_0,b_1,b_2)\in\mathbb B^3$, also written as the number $b_0+2b_1+4b_2$ from 0 to 7. Let $e_0,e_1,e_2$ be the unit words 1, 2, 4. A private word $u=m_0+4m_1+16m_2$ from 0 to 63 has the digits $m_k\in\lbrace0,1,2,3\rbrace$. A digit is a pair of bits, so $\oplus$ acts on private words digit by digit.

**The cell.** The *reading* of a digit $m$ on two bits $x,y$ is

```math
\gamma(0;x,y)=0,\qquad\gamma(1;x,y)=1,\qquad\gamma(2;x,y)=x,\qquad\gamma(3;x,y)=1-xy ,
```

and $F(n,u)\in\mathbb B^3$ is the word with $F(n,u)_k=\gamma(m_k;n_{k+1},n_{k+2})$. Let $r$ be the permutation $0\mapsto1\mapsto3\mapsto0$, $2\mapsto2$ of the digits, and let $R$ apply $r$ to all three digits. Then $R^3=1$. The state of a cell is $(p,n,u)$. With a *field* $E\in\mathbb B^3$ and a *control* $\Delta$, one tick of a cell is

$$
\Phi_{E,\Delta}(p,n,u)=(n, p\oplus F(n,u)\oplus E, R(u\oplus\Delta)).
$$

This is equation (38.53.4), with $R=\mathcal R_{42}$.

**Permutations of the axes.** $S_3$ is the group of permutations of $\mathbb Z/3$. An element $\tau$ moves the bit or digit at place $k$ to place $\tau(k)$. So $(\tau b)_{\tau(k)}=b_k$ and $\tau e_k=e_{\tau(k)}$. It acts on a state by $\tau(p,n,u)=(\tau p,\tau n,\tau u)$. Let $\rho(k)=k+1$ and $\sigma=(0\ 1)$. The *rotations* are the elements of $C_3=\lbrace1,\rho,\rho^2\rbrace$, and they have sign $+1$. The other three elements are the transpositions, with sign $-1$. In this notation $\sigma_{XY}=\sigma=(0\ 1)$, $\sigma_{YZ}=(1\ 2)$ and $\rho_L=\rho$.

**Networks.** A *network* is a nonempty set $V$ of cells with a symmetric relation $\sim$ of adjacency, such that no cell is adjacent to itself and every cell has finitely many neighbours. $V$ may be infinite. For every ordered pair of adjacent cells $i,j$ there is a *label* $s_{ij}\in S_3$. We do not assume $s_{ij}=s_{ji}$. The network is *regular* if all cells have the same number of neighbours. A *world* $W$ gives every cell $i$ a state $(p_i,n_i,u_i)$. A *control* $c$ gives every cell a private word $c_i$. One tick of the network is

$$
\Psi_c(W)_i=\Phi_{E_i(W),c_i}(p_i,n_i,u_i),\qquad E_i(W)=\bigoplus_{j\sim i}s_{ij}n_j .
$$

$E_i(W)$ depends only on the public words, and for a public configuration $\nu=(\nu_i)$ we also write $E_i(\nu)$. $\Psi_c$ is a bijection of the worlds, as Section 10 shows.

**The cube of the book.** The cells are $i=i_x+2i_y+4i_z$ with $i_x,i_y,i_z\in\mathbb B$. Every cell $i$ has the neighbours $i\oplus1$, $i\oplus2$, $i\oplus4$, with the labels $\sigma_{XY}$, $\sigma_{YZ}$, $\rho_L$. This is equation (38.54.1). The *free cell* is the network with one cell.

**Product networks.** Let $D$ be a finite nonempty set of *directions*. For $d\in D$ let $\Lambda_d$ be $\mathbb Z$ or $\mathbb Z/L_d$ with $L_d\ge2$, and put $L_d=\infty$ if $\Lambda_d=\mathbb Z$. The cells are the elements $x=(x_d)$ of $\Lambda=\prod_d\Lambda_d$, and $x$ is adjacent to $x+e_d$ and $x-e_d$ for every $d$, where $e_d$ is the unit vector. If $L_d=2$, these are the same cell. There is one label $s_d$ for every direction, and $s_{xy}=s_d$ if $y=x\pm e_d$. Examples are grids $\mathbb Z^m$, tori, and the cube with $L_d=2$ for three directions.

**Relabellings.** A *relabelling* $g=(\pi,\tau)$ consists of a bijection $\pi$ of $V$ and a permutation $\tau_i\in S_3$ for every cell. It moves the state of cell $i$ to cell $\pi(i)$ and permutes its axes by $\tau_i$:

$$
(gW)_{\pi(i)}=\tau_iW_i,\qquad(gc)_{\pi(i)}=\tau_ic_i,\qquad(g\nu)_{\pi(i)}=\tau_i\nu_i .
$$

It also moves the *wire* $(i,k)$, that is, axis $k$ of cell $i$, to $(\pi(i),\tau_i(k))$. A relabelling is a *symmetry* of the network if for every control $c$ there is a control $c'$ with $g\Psi_c=\Psi_{c'}g$. The symmetries form a group $G$ (Theorem A). Let $G_0$ be the subgroup of the symmetries with $\pi=1$. They turn the axes and leave the cells in place. The *uniform rotation* has $\pi=1$ and $\tau_i=\rho$ for all $i$.

**Signs and balance.** The sign of a walk $i_0,i_1,\dots,i_m$ of successively adjacent cells is the product of the signs of the labels $s_{i_0i_1},\dots,s_{i_{m-1}i_m}$. The network is *balanced* if every closed walk has sign $+1$. The walks $i,j,i$ are included, so in a balanced network $s_{ij}$ and $s_{ji}$ have the same sign.

**Histories.** Let the control $c$ be constant in time. The *public history* of a world $W$ under $c$ is the family $n_t(W)$, $t\in\mathbb Z$, of the public configurations $n$ of the worlds $\Psi_c^t(W)$. Since $p$ at time $t$ is $n$ at time $t-1$, it contains all public words. We write $n_{i,t}$ for the word of cell $i$. The public history of a state of the free cell is also called its *public path*. The *reversal* of a public history $n_t$ is the sequence $n_{-t}$.

## 3. Results

**Theorem A (which relabellings are symmetries).** Let $g=(\pi,\tau)$ be a relabelling of a network. The following are equivalent.

1. There are controls $c,c'$ with $g\Psi_c=\Psi_{c'}g$.
2. $g\Psi_c=\Psi_{gc}g$ for every control $c$.
3. Every $\tau_i$ is a rotation, $\pi$ is an automorphism of the graph $(V,\sim)$, and $\tau_is_{ij}\tau_j^{-1}=s_{\pi(i)\pi(j)}$ for every ordered pair of adjacent cells.

In 1 necessarily $c'=gc$. The symmetries form a group.

So a relabelling that works for one control works for all. The uniform rotation is a symmetry if and only if all labels are rotations.

**Theorem B (rotations in place).** Let the network be connected.

1. If it is balanced, there is a function $\theta:V\to\lbrace1,-1\rbrace$ such that $s_{ij}$ has the sign $\theta(i)\theta(j)$ for all adjacent $i,j$. It is unique up to a common factor $-1$, and $G_0$ consists of the three relabellings $(1,(t^{\theta(i)})_{i\in V})$ with $t\in C_3$. If $t\ne1$, this symmetry satisfies $g\Psi_c=\Psi_cg$ with the same control on both sides if and only if all $c_i$ lie in $\lbrace0,21,42,63\rbrace$.
2. If it is not balanced, $G_0$ is trivial.
3. A product network is balanced if and only if every direction whose label is a transposition is infinite or has even length. Then $\theta(x)=\prod(-1)^{x_d}$, with the product over the directions whose label is a transposition.

So all $6^3=216$ choices of three labels on the cube, and all labels on $\mathbb Z^m$, admit a rotation in place other than 1. On a torus with a transposition along a direction of odd length there is none.

For Theorem C write a label as $s_d=\rho^{c_d}$ if it is a rotation and as $s_d=\rho^{c_d}\sigma$ if it is a transposition, with $c_d\in\mathbb Z/3$. Then $(0\ 1)$, $(0\ 2)$, $(1\ 2)$ have $c_d=0,1,2$. Call $d$ *even* in the first case and *odd* in the second.

**Theorem C (all symmetries of product networks).** Consider a product network without a direction of length 4.

1. The automorphisms of the graph are the maps $x\mapsto\varepsilon Px+a$. Here $a\in\Lambda$, $P$ is a permutation of $D$ with $L_{P(d)}=L_d$ for all $d$, $\varepsilon$ is a family of signs $\varepsilon_d$, and $(\varepsilon Px)_{P(d)}=\varepsilon_dx_d$.
2. Let $\mathcal P(s)$ be the set of all permutations $P$ of $D$ with $L_{P(d)}=L_d$ for all $d$ and with the following three properties. $P(d)$ is even if and only if $d$ is even. $s_{P(d)}=s_d$ for all even $d$. The difference $c_{P(d)}-c_d$ has the same value $\delta_P$ for all odd $d$. If there are no odd directions, put $\delta_P=0$. Then $G$ consists of the relabellings

$$
\pi(x)=\varepsilon Px+a,\qquad\tau_x=\rho^{2\delta_P+b\theta(x)}
$$

with $P\in\mathcal P(s)$, any $a$ and $\varepsilon$, and any $b\in\mathbb Z/3$ if the network is balanced. If it is not balanced, there is no $\theta$, and the term $b\theta(x)$ is left out.

3. If all lengths are finite, then

$$
\lvert G\rvert=\lvert\Lambda\rvert\cdot2^{q}\cdot\lvert\mathcal P(s)\rvert\cdot\lvert G_0\rvert,
$$

where $q$ is the number of directions with $L_d\ge3$ and $\lvert G_0\rvert$ is 3 or 1.

4. A direction of length 4 with label $s_d$ may be replaced by two directions of length 2 with the same label $s_d$. This gives an isomorphic network. So parts 1 to 3 determine $G$ for every product network.

**Theorem D (the 216 couplings of the cube).** For the cube with labels $s_1,s_2,s_3$ we have $\lvert G\rvert=24\lvert\mathcal P(s)\rvert$. The orders 24, 48, 72 and 144 occur for 114, 90, 6 and 6 of the 216 choices of labels.

**Theorem E (the cube of the book).** Let $\theta(i)=(-1)^{i_x+i_y}$. So $\theta=1$ on the cells 0, 3, 4, 7 and $\theta=-1$ on the cells 1, 2, 5, 6. For $a\in\mathbb B^3$ and $t\in C_3$ let $g_{a,t}$ be the relabelling with $\pi(i)=i\oplus a$ and $\tau_i=t^{\theta(i)}$.

1. $G=\lbrace g_{a,t}\rbrace$ has 24 elements, and $g_{a,t}g_{b,u}=g_{a\oplus b, t'u}$ with $t'=t^{\theta(b)}$.
2. $G$ is the semidirect product of the normal subgroup $\lbrace g_{0,t}\rbrace\cong C_3$ and the group $\lbrace g_{a,1}\rbrace\cong(\mathbb Z/2)^3$. It is also the direct product of $\lbrace g_{a,t}:a\in\lbrace0,1\rbrace\rbrace\cong S_3$ and the centre $\lbrace g_{a,1}:a\in\lbrace0,3,4,7\rbrace\rbrace\cong(\mathbb Z/2)^2$.
3. There are 1, 15, 2 and 6 elements of order 1, 2, 3 and 6. Those of order 3 are the *staggered rotation* $g_{0,\rho}$, which turns the axes by $k\mapsto k+1$ in the cells 0, 3, 4, 7 and by $k\mapsto k-1$ in the cells 1, 2, 5, 6, and its inverse.
4. For any two wires there is exactly one element of $G$ that takes the first to the second.
5. The uniform rotation is not a symmetry. Under control 0, start from the world in which cell 1 has $n=1$ and everything else is 0. If one tick is followed by the uniform rotation, cell 0 has the public word 4. In the other order it has the public word 1.

**Theorem F (reversal turns the private digits the other way).** Let $\Psi_c^\flat$ be the tick of the same network with $R^{-1}$ in place of $R$. Let $\beta$ be the map

$$
\beta(W)_i=(p_i\oplus F(n_i,u_i)\oplus E_i(W), n_i, u_i).
$$

For every network and every control, $\beta^2=1$ and

$$
\beta\Psi_c^{-1}\beta=\Psi^\flat_{Mc},\qquad(Mc)_i=R(c_i)\oplus R(0)=R(c_i)\oplus21 .
$$

Hence, if $W_{t+1}=\Psi_{c_t}(W_t)$ for all $t$, with controls that may change in time, then $\beta(W_t)=\Psi^\flat_{Mc_t}(\beta(W_{t+1}))$. Since $\beta$ does not change $n$, the reversed public histories of a network are exactly the public histories of the network whose digits turn $0\to3\to1\to0$.

**Theorem G (the reversal is visible from outside).** Take any network with any labels. Let $W_0$ be the world in which every cell has the state $(0,0,0)$, and let $n_t$ be its public history under control 0.

1. All words $n_{i,t}$ are 0 or 7. At the times $t=-3,\dots,3$ the word of a cell with an even number of neighbours is $7,7,0,0,0,7,0$, and that of a cell with an odd number of neighbours is $0,7,0,0,0,7,7$.
2. For no control $c''$ that is constant in time is the reversal $n_{-t}$ a public history of $\Psi_{c''}$.
3. The same holds for $gn_{-t}$, for every relabelling $g=(\pi,\tau)$ for which $\pi$ is an automorphism of the graph, and in a regular network for every relabelling $g$.

So there are no map $T$ of the worlds, no constant control $c''$ and no such $g$ for which the public history of $T(W)$ under $c''$ is $g n_{-t}(W)$ for all $W$, where $n_t(W)$ is the public history under control 0. In particular no map $T$ of the 4096 states of the free cell, bijective or not, reverses all public paths, even up to a permutation of the axes.

**Theorem H (controls that change in time).**

1. For every network and every sequence $(\nu_t)_{t\in\mathbb Z}$ of public configurations there are a world and controls $c_t$ whose public history is $\nu_t$. So a control that may depend on the history can produce any reversed history.
2. Suppose instead that one sequence $(c_t)_{t\in\mathbb Z}$ of controls has to serve for all worlds. For the free cell there are no map $T$ of the states, no such sequence and no $\tau\in S_3$ for which the public history of $T(W)$ under $(c_t)$ is $\tau n_{-t}(W)$ for all $W$. For the cube of the book the same holds with a symmetry $g\in G$ in place of $\tau$. Here $n_t(W)$ is the public history under control 0.
3. (Computer-assisted.) The statement for the cube holds for every product network.

## 4. What this says about Chapter 38

**Space.** The inequality $\sigma_{XY}\sigma_{YZ}\ne\sigma_{YZ}\sigma_{XY}$ of Section 38.54.1 is correct. Rotations commute with one another, so labels that do not commute always include a transposition, and by Theorem A the uniform rotation is then not a symmetry. In this narrow sense the coupling breaks isotropy. It does not make the axes different. If all controls are 0, a symmetry carries every history to a history. So whatever can happen on one of the 24 wires can happen in the same way on each of the others, in a relabelled world. With other controls this holds if the control is relabelled together with the world. For one fixed control $c$ only the symmetries with $gc=c$ remain. If $c_0=1$ and all other $c_i$ are 0, this is only the identity: the condition forces $a=0$, and then $t$ has to fix axis 0.

Whether the axes can be turned in place is decided by the signs along closed walks, and commuting labels do not help. Take three cells in a triangle with the label $(0\ 1)$ on all three edges. All labels are equal, so they commute, but the triangle has sign $-1$. By Theorem B its axes cannot be turned in place. Theorem A gives more. For every permutation $\pi$ of the cells, condition 3 says $\tau_i=\sigma\tau_j\sigma^{-1}=\tau_j^{-1}$ for all pairs $i\ne j$. Going around the triangle gives $\tau_i=\tau_i^{-1}$, so $\tau_i=1$. So the six symmetries of the triangle permute the cells and leave every axis alone.

**Time.** In one tick the exchange of $p$ and $n$ and the addition of $F\oplus E$ are involutions, and they cause no direction of time. Theorem F says that, apart from the change of the controls from $c$ to $Mc$, the reversed machine differs from the original only in the sense in which the private digits turn around 42. If the private words stand still, nothing is left of the difference (Section 11, Corollary). This is the situation of the counting argument in Section 38.53.1 and of the light wave in Section 39.20.1. Theorem G says that under constant controls the difference is visible in the public words of every network.

These are statements about the finite machine. They do not decide anything about physical space or time.

## 5. Permutations of the axes

**Lemma 1.**

1. Every $\tau\in S_3$ respects $\oplus$ on public and private words, and $R\tau=\tau R$ on private words.
2. For $\tau\in S_3$ the identity $F(\tau n,\tau u)=\tau F(n,u)$ holds for all $n,u$ if and only if $\tau$ is a rotation.
3. For $s\in S_3$ and $t\in C_3$ the element $sts^{-1}$ is $t$ if $s$ is a rotation, and $t^{-1}$ if $s$ is a transposition.
4. Let $\mu$ be the permutation $0\mapsto0$, $1\mapsto2\mapsto3\mapsto1$ of the digits, and let $M$ apply $\mu$ to all digits. Then $M$ respects $\oplus$, $M^3=1$, and $R(u)=M(u)\oplus21$.
5. For every private word $e$ the map $U(u)=R(u\oplus e)$ satisfies $U^3=1$, and it has exactly one fixed point.

*Proof.* 1. $\tau$ only moves bits or digits, and $R$ treats all digits alike.

2. Let $\tau=\rho^a$. Then $(\tau n)_k=n_{k-a}$, and the digit of $\tau u$ at place $k$ is $m_{k-a}$. So

$$
F(\tau n,\tau u)_k=\gamma(m_{k-a};n_{k-a+1},n_{k-a+2})=F(n,u)_{k-a}=(\tau F(n,u))_k .
$$

Conversely, let the identity hold. Fix $k$ and let $u$ have the digit 2 at place $k$ and the digit 0 elsewhere. Then $F(n,u)=n_{k+1}e_k$, so $\tau F(n,u)=n_{k+1}e_{\tau(k)}$. The word $\tau u$ has the digit 2 at place $\tau(k)$, so $F(\tau n,\tau u)=(\tau n)_{\tau(k)+1}e_{\tau(k)}$. Now $(\tau n)_{\tau(k)+1}$ is the bit of $n$ at the place $\tau^{-1}(\tau(k)+1)$. Equality for all $n$ gives $\tau^{-1}(\tau(k)+1)=k+1$, that is, $\tau(k+1)=\tau(k)+1$. Since this holds for all $k$, $\tau$ is a rotation.

3. $C_3$ is commutative. Moreover $\sigma\rho\sigma^{-1}$ sends $0\mapsto2$, $1\mapsto0$, $2\mapsto1$, so it is $\rho^{-1}$. Every transposition is $\rho^c\sigma$ for some $c$.

4. We have $\mu(1)\oplus\mu(2)=2\oplus3=1=\mu(3)$, so $\mu$ respects $\oplus$. It is a 3-cycle on 1, 2, 3. The values of $\mu(m)\oplus1$ for $m=0,1,2,3$ are $1,3,2,0$, and these are the values of $r$. The word 21 has all digits 1.

5. For every digit $x$ we have $\mu^2(x)\oplus\mu(x)\oplus x=0$, because for $x\ne0$ these are the three digits 1, 2, 3. So $M^2(w)\oplus M(w)\oplus w=0$ for every word $w$. With $w=M(e)\oplus21$ we have $U(u)=M(u)\oplus w$, and therefore $U^3(u)=M^3(u)\oplus M^2(w)\oplus M(w)\oplus w=u$. A fixed point satisfies $u\oplus M(u)=w$. By the identity above $u\oplus M(u)=M^2(u)$, and $M^2$ is bijective. ∎

## 6. Proof of Theorem A

We compare the states of cell $\pi(i)$ in $g\Psi_c(W)$ and in $\Psi_{c'}(gW)$, using Lemma 1(1).

- The first public word is $\tau_in_i$ in both.
- The private words are $\tau_iR(u_i\oplus c_i)=R(\tau_iu_i\oplus\tau_ic_i)$ and $R(\tau_iu_i\oplus c'_{\pi(i)})$. Since $R$ is bijective, they agree for all $W$ if and only if $c'_{\pi(i)}=\tau_ic_i$. So $c'=gc$.
- The second public words agree for all $W$ if and only if

$$
F(\tau_in_i,\tau_iu_i)\oplus\tau_iF(n_i,u_i)=\tau_iE_i(W)\oplus E_{\pi(i)}(gW)\quad\text{for all }W. \tag{1}
$$

The word of cell $\pi(j)$ in $gW$ is $\tau_jn_j$, and every neighbour of $\pi(i)$ is $\pi(j)$ for exactly one $j$. So the right side of (1) is the sum over all $j\ne i$ of

$$
\lambda_{ij}(n_j)=[j\sim i]\ \tau_is_{ij}n_j\ \oplus\ [\pi(j)\sim\pi(i)]\ s_{\pi(i)\pi(j)}\tau_jn_j ,
$$

where a bracket is 1 if the statement in it is true and 0 otherwise. The cell $i$ itself does not occur, since no cell is adjacent to itself. Only finitely many terms are not 0.

*1 implies 3.* Take $n_j=0$ for all $j\ne i$. Then the right side of (1) is 0, and by Lemma 1(2) $\tau_i$ is a rotation. By the same lemma the left side of (1) is then 0 for all worlds. Fix $j\ne i$ and take worlds in which only $n_j$ differs from 0. This gives $\lambda_{ij}(v)=0$ for all $v\in\mathbb B^3$. If only one of $j\sim i$ and $\pi(j)\sim\pi(i)$ held, $\lambda_{ij}(e_0)$ would be a unit word and not 0. So $\pi$ is an automorphism of the graph. If $j\sim i$, then $\tau_is_{ij}e_k=s_{\pi(i)\pi(j)}\tau_je_k$ for all $k$. Since $\tau e_k=e_{\tau(k)}$, this is the equation $\tau_is_{ij}=s_{\pi(i)\pi(j)}\tau_j$ in $S_3$.

*3 implies 2.* The first two items hold with $c'=gc$. In (1) the left side is 0 by Lemma 1(2), and all $\lambda_{ij}$ are 0 by the conditions in 3.

*2 implies 1.* This is clear.

If $g$ and $h$ are symmetries, then $gh\Psi_c=g\Psi_{hc}h=\Psi_{ghc}gh$. From $g\Psi_{g^{-1}c}=\Psi_cg$ we get $g^{-1}\Psi_c=\Psi_{g^{-1}c}g^{-1}$. So the symmetries form a group.

For the uniform rotation condition 3 says that $\rho s_{ij}\rho^{-1}=s_{ij}$. By Lemma 1(3), applied to $t=\rho$, this holds if and only if $s_{ij}$ is a rotation. ∎

## 7. Proof of Theorem B

Let $\epsilon_{ij}$ be the sign of $s_{ij}$. By Theorem A, $(1,\tau)$ is a symmetry if and only if all $\tau_i$ are rotations and $\tau_i=s_{ij}\tau_js_{ij}^{-1}$ for all adjacent $i,j$. By Lemma 1(3) the second condition is

$$
\tau_i=\tau_j^{\epsilon_{ij}}\quad\text{for all adjacent }i,j. \tag{2}
$$

Suppose that (2) has a solution that is not trivial. The network is connected, so by (2) no $\tau_i$ is 1. Fix a cell $o$ and let $t=\tau_o$. The rotations other than 1 are $t$ and $t^{-1}$, which are different. So $\tau_i=t^{\theta(i)}$ with a unique sign $\theta(i)$, and (2) becomes $\theta(i)=\epsilon_{ij}\theta(j)$. Along a closed walk from $i_0$ this gives $\theta(i_0)=\epsilon\theta(i_0)$, where $\epsilon$ is the sign of the walk. So $\epsilon=1$, and the network is balanced. This proves part 2.

Conversely let the network be balanced. Let $\theta(i)$ be the sign of a walk from $o$ to $i$. If $w$ and $w'$ are two such walks, then $w$ followed by the reverse of $w'$ is closed. In a balanced network the reverse of $w'$ has the same sign as $w'$, because $\epsilon_{ij}=\epsilon_{ji}$. So $w$ and $w'$ have the same sign, and $\theta$ is well defined. If $j\sim i$, a walk to $j$ can be prolonged to $i$, so $\theta(i)=\theta(j)\epsilon_{ij}$. Hence $\epsilon_{ij}=\theta(i)\theta(j)$, and $\tau_i=t^{\theta(i)}$ solves (2) for every $t\in C_3$. By connectedness a solution of (2) is determined by $\tau_o$, and $\tau_o$ has only three possible values. So the solutions of (2) are exactly these three. In the same way a function with $\epsilon_{ij}=\theta(i)\theta(j)$ is determined by $\theta(o)$, so it is unique up to a common factor $-1$.

By Theorem A, $g\Psi_c=\Psi_cg$ if and only if $gc=c$. For $g=(1,(t^{\theta(i)}))$ with $t\ne1$ this means that every $c_i$ is fixed by a rotation $\ne1$, so its three digits are equal. The words with this property are 0, 21, 42 and 63.

Part 3. If every direction with a transposition is infinite or has even length, the function $\theta(x)=\prod(-1)^{x_d}$ in the statement is well defined, and $\theta(x)\theta(x\pm e_d)$ is the sign of $s_d$. Then the sign of a closed walk from $i_0$ is $\theta(i_0)\theta(i_0)=1$. If some direction $d$ with a transposition has odd length $L_d$, the closed walk $x,x+e_d,\dots,x+L_de_d=x$ has sign $(-1)^{L_d}=-1$. ∎

Only signs enter in part 3. So it also holds if the label is $s_d$ in one orientation of an edge and $s_d^{-1}$ in the other.

## 8. Proof of Theorems C and D

**Lemma 2.** In a product network without a direction of length 4 consider a cycle of four different cells. Its steps are, in this order, $\eta e_d$, $\eta'e_{d'}$, $-\eta e_d$, $-\eta'e_{d'}$ with $d\ne d'$ and signs $\eta,\eta'$.

*Proof.* For every direction the signed sum of the steps in this direction is 0 in $\Lambda_d$. A direction with a single step would give $\pm1\ne0$. So either all four steps have the same direction, or two directions have two steps each.

Suppose that all steps have direction $d$. Two successive steps do not lead back to the cell before them. So $L_d\ne2$, and successive steps have the same sign. Then the sum is $\pm4$, and this is 0 only if $L_d$ divides 4. Since $L_d\ge3$, we get $L_d=4$, which is excluded.

So there are two steps of direction $d$ and two of direction $d'$. The two steps of direction $d$ add up to 0. If $L_d\ge3$, they have opposite signs, since $\pm2\ne0$. If $L_d=2$, we may write them with opposite signs, since $e_d=-e_d$. So in both cases the second undoes the first. If they were successive, the walk would return to a cell already visited. So the directions alternate. ∎

*Proof of Theorem C(1).* An edge has the direction $d$ if its ends differ in the coordinate $d$. By Lemma 2,

- two different edges at one cell lie on a common 4-cycle if and only if they have different directions;
- opposite edges of a 4-cycle have the same direction.

Call two edges *related* if they are opposite in a 4-cycle, or if they are different edges at one cell and lie on no common 4-cycle. Related edges have the same direction. Conversely all edges of direction $d$ are connected by a chain of related edges: the edge from $x$ to $x+e_d$ is opposite to the edge from $x+e_{d'}$ to $x+e_{d'}+e_d$, and if $L_d\ge3$ it is related to the edge from $x+e_d$ to $x+2e_d$. An automorphism $\pi$ preserves this relation, and so does its inverse. So there is a permutation $P$ of $D$ such that $\pi$ maps the edges of direction $d$ onto those of direction $P(d)$. The edges of direction $d$ form disjoint cycles of length $L_d$, or single edges if $L_d=2$, or infinite paths. So $L_{P(d)}=L_d$.

Let $L_d\ge3$. At every cell $x$ there is a sign $\varepsilon_d(x)$ with $\pi(x+e_d)=\pi(x)+\varepsilon_d(x)e_{P(d)}$, and then $\pi(x-e_d)=\pi(x)-\varepsilon_d(x)e_{P(d)}$, because the two edges of direction $d$ at $x$ go to different edges. Applied at $x+e_d$, the second formula gives $\varepsilon_d(x+e_d)=\varepsilon_d(x)$. For $d'\ne d$ the 4-cycle $x,x+e_d,x+e_d+e_{d'},x+e_{d'}$ goes to a 4-cycle. By Lemma 2 its two steps of direction $P(d)$ are opposite, so $\varepsilon_d(x+e_{d'})=\varepsilon_d(x)$. Hence $\varepsilon_d$ is constant. For $L_d=2$ put $\varepsilon_d=1$. Now $\pi(x\pm e_d)=\pi(x)\pm\varepsilon_de_{P(d)}$ for all $x$ and $d$, and with $a=\pi(0)$ this gives $\pi(x)=\varepsilon Px+a$. Clearly all these maps are automorphisms. ∎

*Proof of Theorem C(2).* Let $g=(\pi,\tau)$ be a relabelling. By Theorem A and part 1 we may assume $\pi(x)=\varepsilon Px+a$ with $L_{P(d)}=L_d$, and $\tau_x=\rho^{\alpha_x}$ with $\alpha_x\in\mathbb Z/3$. An edge of direction $d$ goes to an edge of direction $P(d)$. So $g$ is a symmetry if and only if

$$
\rho^{\alpha_x}s_d\rho^{-\alpha_y}=s_{P(d)}\quad\text{for all }d\text{ and all }x,y\text{ with }y=x\pm e_d. \tag{3}
$$

The sign of the left side is the sign of $s_d$. So $P(d)$ is even if and only if $d$ is.

*Even $d$.* Here (3) says $\alpha_x-\alpha_y+c_d=c_{P(d)}$. The same holds with $x$ and $y$ exchanged. The sum of the two equations is $2(c_{P(d)}-c_d)=0$ in $\mathbb Z/3$. So $s_{P(d)}=s_d$ and $\alpha_x=\alpha_y$.

*Odd $d$.* By Lemma 1(3), $\sigma\rho^{-\alpha}=\rho^\alpha\sigma$. So (3) says $\alpha_x+\alpha_y=\delta_d$ with $\delta_d=c_{P(d)}-c_d$. Let $d,d'$ be two odd directions. Take the four equations for the edges of a square $x,x+e_d,x+e_d+e_{d'},x+e_{d'}$ and add them with alternating signs. All $\alpha$ cancel, and $2(\delta_d-\delta_{d'})=0$ remains. So $\delta_d=\delta_{d'}$.

This shows that $P\in\mathcal P(s)$ and that (3) is equivalent to

$$
\alpha_x=\alpha_{x\pm e_d}\text{ for even }d,\qquad\alpha_x+\alpha_{x\pm e_d}=\delta_P\text{ for odd }d. \tag{4}
$$

Conversely let $P\in\mathcal P(s)$. Then (3) is equivalent to (4), and the constant family $\alpha_x=2\delta_P$ solves (4), because $4\delta_P=\delta_P$ in $\mathbb Z/3$. The difference of two solutions of (4) solves (4) with 0 in place of $\delta_P$. These are the exponents of the elements of $G_0$, since they are the solutions for $P=1$. By Theorem B they are $b\theta(x)$ with $b\in\mathbb Z/3$ in the balanced case, and otherwise only 0. A product network is connected, so Theorem B applies. ∎

*Proof of Theorem C(3).* $a=\pi(0)$ and $\varepsilon_de_{P(d)}=\pi(e_d)-a$ are determined by $\pi$. So the maps $\pi$ in part 2 correspond one to one to the triples of $a$, $P\in\mathcal P(s)$ and the signs $\varepsilon_d$ with $L_d\ge3$. For each of them there are $\lvert G_0\rvert$ families $\tau$. ∎

*Proof of Theorem C(4).* The bijection $0,1,2,3\mapsto00,01,11,10$ from $\mathbb Z/4$ to $(\mathbb Z/2)^2$ takes the four edges of the cycle to the four edges of the square, and all these edges have the label $s_d$. ∎

*Proof of Theorem D.* All lengths are 2, so $\lvert\Lambda\rvert=8$ and $q=0$. By Theorem B(3) the network is balanced. So $\lvert G\rvert=8\cdot\lvert\mathcal P(s)\rvert\cdot3$. The set $\mathcal P(s)$ depends on the number of odd directions as follows.

| Odd directions | Labels | $\lvert\mathcal P(s)\rvert$ | Number of couplings |
| ---: | --- | ---: | ---: |
| 0 | all three equal | 6 | 3 |
| 0 | exactly two equal | 2 | 18 |
| 0 | all different | 1 | 6 |
| 1 | the two even labels equal | 2 | 27 |
| 1 | the two even labels different | 1 | 54 |
| 2 | the two odd labels equal | 2 | 27 |
| 2 | the two odd labels different | 1 | 54 |
| 3 | all three equal | 6 | 3 |
| 3 | exactly two equal | 2 | 18 |
| 3 | all different | 3 | 6 |

With 0 odd directions, $\mathcal P(s)$ consists of the permutations that preserve the labels. With 1 odd direction, $P$ fixes it, and the two even directions may be exchanged only if their labels are equal. With 2 odd directions $d,d'$, $P$ fixes the even one. An exchange of $d$ and $d'$ requires $c_{d'}-c_d=c_d-c_{d'}$, so $c_d=c_{d'}$. With 3 odd directions the condition is $c_{P(d)}=c_d+\delta$ for all $d$. If $c$ takes one value, then $\delta=0$ and every $P$ is allowed. If $c$ takes three values, there is exactly one $P$ for every $\delta$. If one value occurs twice and one once, the shift by $\delta$ has to preserve these multiplicities, so $\delta=0$, and $P$ may exchange the two directions with the same value.

So $\lvert\mathcal P(s)\rvert=1$ for $6+54+54=114$ couplings, 2 for $18+27+27+18=90$, 3 for 6, and 6 for $3+3=6$. ∎

## 9. Proof of Theorem E

1. The labels are $(0\ 1)$, $(1\ 2)$ and $\rho$. So the first two directions are odd, with $c_d=0$ and $c_d=2$. The label $\rho$ is even. By the table $\mathcal P(s)=\lbrace1\rbrace$ and $\delta_P=0$. By Theorem C the symmetries are $\pi(i)=i\oplus a$ with $\tau_i=\rho^{b\theta(i)}$, and these are the $g_{a,t}$ with $t=\rho^b$. In the product $g_{a,t}g_{b,u}$ the cell $i$ goes to $i\oplus a\oplus b$, and its axes are permuted by

$$
t^{\theta(i\oplus b)}u^{\theta(i)}=(t^{\theta(b)}u)^{\theta(i)},
$$

because $\theta(i\oplus b)=\theta(i)\theta(b)$.

2. By the product formula $g_{a,1}g_{0,u}g_{a,1}=g_{0,v}$ with $v=u^{\theta(a)}$. So the group of the $g_{0,t}$ is normal. It meets the group of the $g_{a,1}$ only in 1, and together they generate $G$. Let $K$ be the set of the $g_{a,1}$ with $a\in\lbrace0,3,4,7\rbrace$. Here $\theta(a)=1$, and so $g_{a,1}g_{b,u}=g_{a\oplus b,u}=g_{b,u}g_{a,1}$. Hence $K$ is contained in the centre. The group $\lbrace g_{a,t}:a\in\lbrace0,1\rbrace\rbrace$ has 6 elements and is not commutative, since $g_{1,1}g_{0,\rho}=g_{1,\rho}$ and $g_{0,\rho}g_{1,1}=g_{1,\rho^{-1}}$. So it is isomorphic to $S_3$. It meets $K$ only in 1, and $6\cdot4=24$. So $G$ is the direct product of the two, and since $S_3$ has trivial centre, $K$ is the whole centre.

3. If $\theta(a)=-1$, then $g_{a,t}^2=g_{0,1}$. These 12 elements have order 2. If $\theta(a)=1$, then $g_{a,t}^m=g_{ma,t^m}$, where $ma$ is $a$ for odd $m$ and 0 for even $m$. For $a=0$ this gives one element of order 1 and two of order 3. For the three other $a$ it gives one element of order 2 and two of order 6 each. The total is 1, $12+3=15$, 2 and 6.

4. $g_{a,t}$ with $t=\rho^b$ takes the wire $(0,0)$ to $(a,b)$. So the 24 elements take $(0,0)$ to the 24 different wires. If $(i,k)=h(0,0)$, the elements $gh^{-1}$ with $g\in G$ take $(i,k)$ to the 24 wires, each once.

5. In the given world the field at cell 0 is $\sigma_{XY}e_0=e_1$. Since all private digits are 0, cell 0 has the public word $n=2$ after the tick, and $\rho$ makes it 4. In the other order cell 1 first gets the word $\rho e_0=e_1$. Then the field at cell 0 is $\sigma_{XY}e_1=e_0$, and the public word is 1. ∎

## 10. Proof of Theorem F

Let $J$ exchange $p$ and $n$ in all cells, and let $U_c$ replace every $u_i$ by $R(u_i\oplus c_i)$. Then

$$
\Psi_c=U_cJ\beta ,
$$

because $\beta$ adds $F(n_i,u_i)\oplus E_i(W)$ to $p_i$, then $J$ exchanges the two public words, and $U_c$ turns the private word. The map $\beta$ does not change any $n_i$ or $u_i$. So it does not change $F(n_i,u_i)$ and $E_i(W)$ either, and $\beta^2=1$. Also $J^2=1$ and $JU_c=U_cJ$. In particular $\Psi_c$ is a bijection. We get $\Psi_c^{-1}=\beta JU_c^{-1}$ and

$$
\beta\Psi_c^{-1}\beta=JU_c^{-1}\beta=U_c^{-1}J\beta .
$$

By Lemma 1(4), $R^{-1}(v)=M^{-1}(v\oplus21)$. So $U_c^{-1}$ replaces $u_i$ by

$$
R^{-1}(u_i)\oplus c_i=M^{-1}(u_i\oplus21\oplus M(c_i))=R^{-1}(u_i\oplus M(c_i)).
$$

This is $U_c$ with $R^{-1}$ in place of $R$ and $M(c)$ in place of $c$. So $U_c^{-1}J\beta=\Psi^\flat_{Mc}$. By Lemma 1(4), $M(c_i)=R(c_i)\oplus21$.

If $W_{t+1}=\Psi_{c_t}(W_t)$, then $\beta(W_t)=\beta\Psi_{c_t}^{-1}\beta(\beta(W_{t+1}))=\Psi^\flat_{Mc_t}(\beta(W_{t+1}))$. Since $M$ and $\beta$ are bijective, every history of the network with $R^{-1}$ arises in this way. ∎

## 11. Proof of Theorem G

For a constant control $c$ let $U_i(u)=R(u\oplus c_i)$. By Lemma 1(5), $U_i^3=1$.

**Lemma 3.** A sequence $(\nu_t)_{t\in\mathbb Z}$ of public configurations is a public history under the constant control $c$ if and only if there are private words $u_i$ with

$$
\nu_{i,t+1}=\nu_{i,t-1}\oplus F(\nu_{i,t},U_i^t(u_i))\oplus E_i(\nu_t)\quad\text{for all }i\text{ and }t\in\mathbb Z. \tag{5}
$$

In this case it is the history of the world with $p_i=\nu_{i,-1}$, $n_i=\nu_{i,0}$ and these $u_i$.

*Proof.* Along a history, $p$ at time $t$ is $n$ at time $t-1$, and the private word at time $t$ is $U_i^t(u_i)$, also for negative $t$. So the rule for $n$ is (5). Conversely (5) determines the whole sequence from $\nu_{-1}$, $\nu_0$ and the $u_i$, forwards and backwards. The history of the given world satisfies (5) with the same data. So the two sequences agree. ∎

**Lemma 4 (the couplings cancel).** Let $n_t$ be the public history of a world with private words $u_i$ under the constant control $c$. Let $c''$ be another constant control, and $U''_i(u)=R(u\oplus c''_i)$. The reversal $n_{-t}$ is a public history under $c''$ if and only if for every cell $i$ there is a private word $u''_i$ with

$$
F(n_{i,t},(U''_i)^{-t}(u''_i))=F(n_{i,t},U_i^t(u_i))\quad\text{for all }t\in\mathbb Z. \tag{6}
$$

*Proof.* Let $r_t=n_{-t}$. By Lemma 3, $r_t$ is a history under $c''$ if and only if there are $u''_i$ with $r_{i,t+1}\oplus r_{i,t-1}\oplus E_i(r_t)=F(r_{i,t},(U''_i)^t(u''_i))$ for all $i,t$. The left side is $n_{i,-t-1}\oplus n_{i,-t+1}\oplus E_i(n_{-t})$. By (5) at time $-t$ this is $F(n_{i,-t},U_i^{-t}(u_i))$. Replace $t$ by $-t$. ∎

**Corollary.** If every $u_i$ is the fixed point of $U_i$, the reversal of the history is a history under the same control. One takes $c''=c$ and $u''_i=u_i$. ∎

*Proof of Theorem G(1).* The private word of every cell at time $t$ is $R^t(0)$. This is $0,21,63$ for $t\equiv0,1,2$ modulo 3, and all its digits are equal. For $n\in\lbrace0,7\rbrace$ and a word $u$ with equal digits, all three bits of $F(n,u)$ are equal. Every permutation of the axes fixes the words 0 and 7. So $E_i(\nu)$ is 0 or 7 if all $\nu_j$ are. By (5), used in both directions of time, all $n_{i,t}$ are 0 or 7.

We use $F(0,0)=0$, $F(n,21)=7$ for all $n$, and $F(0,63)=7$. Let $\omega_i$ be 7 if $i$ has an odd number of neighbours and 0 otherwise. If all cells have the public word 7, then $E_i=\omega_i$. Now $n_{i,-1}=n_{i,0}=0$, and (5) gives

- $n_{i,1}=n_{i,-1}\oplus F(0,0)=0$;
- $n_{i,2}=n_{i,0}\oplus F(0,21)=7$;
- $n_{i,3}=n_{i,1}\oplus F(7,63)\oplus\omega_i=\omega_i$, since $F(7,63)=0$;
- $n_{i,-2}=n_{i,0}\oplus F(0,63)=7$, from $t=-1$;
- $n_{i,-3}=n_{i,-1}\oplus F(7,21)\oplus\omega_i=7\oplus\omega_i$, from $t=-2$.

*Proof of Theorem G(2).* We show that (6) fails at every single cell $i$, for $U_i=R$, $u_i=0$ and all $c''_i$, $u''_i$. Look at one axis. By part 1 the three bits of $n_{i,t}$ are equal. Let $x_t$ be this bit. So the bit of $F(n_{i,t},w)$ on the axis is $\gamma(m;x_t,x_t)$, where $m$ is the digit of $w$ on the axis. Let $a$ be the digit of $u''_i$ and $e$ the digit of $c''_i$ on this axis, and let $f(x)=r(x\oplus e)$. By Lemma 1(5), $f^3=1$. Write $\gamma(m;x)=\gamma(m;x,x)$. Then (6) says

$$
\gamma(f^{-t}(a);x_t)=\gamma(r^t(0);x_t)\quad\text{for all }t. \tag{7}
$$

The values are

| $m$ | 0 | 1 | 2 | 3 |
| --- | --- | --- | --- | --- |
| $\gamma(m;0)$ | 0 | 1 | 0 | 1 |
| $\gamma(m;1)$ | 0 | 1 | 1 | 0 |

By part 1, $x_t=0,0,0,1$ for $t=-1,0,1,2$. So (7) requires

- for $t=0$: $\gamma(a;0)=\gamma(0;0)=0$, so $a\in\lbrace0,2\rbrace$;
- for $t=1$: $\gamma(f^{-1}(a);0)=\gamma(1;0)=1$, so $f^{-1}(a)\in\lbrace1,3\rbrace$;
- for $t=-1$: $\gamma(f(a);0)=\gamma(3;0)=1$, so $f(a)\in\lbrace1,3\rbrace$;
- for $t=2$: $f^{-2}(a)=f(a)$ and $\gamma(f(a);1)=\gamma(3;1)=0$, so $f(a)\in\lbrace0,3\rbrace$.

Hence $f(a)=3$. If $f^{-1}(a)$ were also 3, then $f$ would fix 3 and $a=3$, which is excluded. So $f^{-1}(a)=1$, and $f(3)=f^2(a)=f^{-1}(a)=1$. Now $f(3)=r(3\oplus e)=1$ means $3\oplus e=0$, so $e=3$. Then $a=f(1)=r(1\oplus3)=r(2)=2$.

For $t\equiv0$ modulo 3, (7) now says $\gamma(2;x_t)=\gamma(0;x_t)$, that is, $x_t=0$. But by part 1 the word $n_{i,-3}$ is 7 if $i$ has an even number of neighbours, and $n_{i,3}$ is 7 if the number is odd. So (7) fails for $t=-3$ or for $t=3$. By Lemma 4 the reversal is not a history.

*Proof of Theorem G(3).* Let $g=(\pi,\tau)$ and $r_t=n_{-t}$. Since every $\tau_i$ fixes 0 and 7, the word of $gr_t$ in the cell $\pi(i)$ is $r_{i,t}$. Suppose that $\pi$ is an automorphism. $E_{\pi(i)}(gr_t)$ is 7 if the number of neighbours of $\pi(i)$ with the word 7 is odd, and 0 otherwise. These neighbours are the $\pi(j)$ with $j\sim i$ and $r_{j,t}=7$. So $E_{\pi(i)}(gr_t)=E_i(r_t)$. The proof of Lemma 4 now shows that (5) for $gr_t$ at the cell $\pi(i)$, with the control $c''_{\pi(i)}$, is (6) at the cell $i$ with this control. By part 2 it cannot be satisfied.

In a regular network all cells of $W_0$ have the same state at time 0. By part 1 all public words are 0 or 7 at all times. If all cells have the same state at some time, they all have the same number of neighbours with the word 7, both at this time and one tick earlier, where the public words were the present $p_i$. So the fields of all cells are equal in both ticks, and the cells have the same state one tick later and one tick earlier. So $r_t$ is the same word 0 or 7 in all cells, and $gr_t=r_t$ for every relabelling $g$.

If a map $T$ as in the last statement existed, the history of $T(W_0)$ would be $gr_t$. The free cell is a regular network, and its relabellings are the elements of $S_3$. ∎

The free cell shows what the obstruction is about. The tick $\Phi_{0,0}$ is a permutation of 4096 states, and every permutation of a finite set is conjugate to its inverse. So there is a bijection $T$ that turns the motion of the states backwards. Theorem G says that no such $T$ leaves the public word $n$ of every state unchanged.

## 12. Proof of Theorem H

*Part 1.* The readings of the digits 0 and 1 are the constants 0 and 1. So for all $i,t$ there is a private word $w_{i,t}$ with digits 0 and 1 and with

$$
F(\nu_{i,t},w_{i,t})=\nu_{i,t+1}\oplus\nu_{i,t-1}\oplus E_i(\nu_t).
$$

Let $c_{i,t}=R^{-1}(w_{i,t+1})\oplus w_{i,t}$. Then $R(w_{i,t}\oplus c_{i,t})=w_{i,t+1}$. So the world with $p_i=\nu_{i,-1}$, $n_i=\nu_{i,0}$, $u_i=w_{i,0}$ at time 0 has the private words $w_{i,t}$ and the public words $\nu_{i,t}$ at all times.

*Preparation for parts 2 and 3.* By Theorem A a symmetry $h$ takes a history with controls $c_t$ to a history with controls $hc_t$. Suppose that $T$, $(c_t)$ and a symmetry $g$ satisfy the requirement. Then $g^{-1}T$ and $(g^{-1}c_t)$ satisfy it with $g=1$. So we may assume $g=1$. For the free cell the rotations are symmetries, and every element of $S_3$ is $h$ or $h(1\ 2)$ with a rotation $h$. In the same way we may assume $\tau=1$ or $\tau=(1\ 2)$.

Take two worlds $W$ and $W'$. Fix a cell and let $a_t$ and $b_t$ be its private words along the histories of $T(W)$ and $T(W')$. By Lemma 1(4) both satisfy $a_{t+1}=R(a_t\oplus c_t)=M(a_t)\oplus M(c_t)\oplus21$ with the same $c_t$. So

$$
a_t\oplus b_t=M^t(a_0\oplus b_0)\quad\text{for all }t. \tag{8}
$$

The controls have disappeared. On the other hand the public words of the two histories are prescribed, and this restricts the digits of $a_t$ and $b_t$.

*Part 2.* Let $W$ have the state $(0,0,0)$ in every cell, and let $W'$ have the state $(0,0,1)$ in every cell. So the private word of $W'$ has the digits $1,0,0$. In the free cell the field is 0. In the cube, equal public words $n=(n_0,n_1,n_2)$ in all cells give the same field in all cells,

$$
\sigma_{XY}n\oplus\sigma_{YZ}n\oplus\rho n=(n_0\oplus n_1\oplus n_2, n_2, n_2),
$$

so all cells remain in equal states. The field is 0 for $n=0$, 7 for $n=7$ and 6 for $n=6$. The digits of the private words are, for $t\equiv0,1,2$ modulo 3, $(0,0,0),(1,1,1),(3,3,3)$ in $W$ and $(1,0,0),(3,1,1),(0,3,3)$ in $W'$. With the rule $n_{t-1}=n_{t+1}\oplus F(n_t,u_t)\oplus E$ one finds the following public words of every cell.

| $t$ | $-5$ | $-4$ | $-3$ | $-2$ | $-1$ | $0$ | $1$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| free cell, $W$ | | 7 | 7 | 7 | 0 | 0 | 0 |
| free cell, $W'$ | | 7 | 6 | 6 | 0 | 0 | 1 |
| cube, $W$ | 7 | 7 | 0 | 7 | 0 | 0 | 0 |
| cube, $W'$ | 7 | 7 | 0 | 6 | 0 | 0 | 1 |

Let $m_t=n_{-t}$ be the reversed words. The words 0, 1, 6, 7 are fixed by $(1\ 2)$. So for the free cell the two cases $\tau=1$ and $\tau=(1\ 2)$ prescribe the same public words at these times. The private word $w$ at time $t$ of a history with public words $m_t$ satisfies $F(m_t,w)=m_{t+1}\oplus m_{t-1}\oplus E$. For the digit on axis 0 this gives the following conditions. The bits $y,z$ are the bits of $m_t$ on the axes 1 and 2, and $v$ is the bit of $m_{t+1}\oplus m_{t-1}\oplus E$ on axis 0.

| Time $t$ | | $y,z$ | $v$ for $W$ | digit of $a_t$ | $v$ for $W'$ | digit of $b_t$ |
| ---: | --- | --- | ---: | --- | ---: | --- |
| 0 | both networks | 0, 0 | 0 | 0 or 2 | 1 | 1 or 3 |
| 1 | both networks | 0, 0 | 1 | 1 or 3 | 0 | 0 or 2 |
| 3 | free cell | 1, 1 | 0 | 0 or 3 | 1 | 1 or 2 |
| 4 | cube | 1, 1 | 0 | 0 or 3 | 0 | 0 or 3 |

Let $\delta$ be the digit of $a_0\oplus b_0$ on axis 0. The row $t=0$ gives $\delta\in\lbrace1,3\rbrace$. By (8) the row $t=1$ gives $\mu(\delta)\in\lbrace1,3\rbrace$. Since $\mu(1)=2$ and $\mu(3)=1$, we have $\delta=3$. For the free cell the row $t=3$ gives $\mu^3(\delta)=\delta\in\lbrace1,2\rbrace$. For the cube the row $t=4$ gives $\mu^4(\delta)=\mu(\delta)\in\lbrace0,3\rbrace$, but $\mu(3)=1$. Both are contradictions.

*Part 3.* Consider a product network, and let $S$ be the set of the elements of $S_3$ that occur as labels of an odd number of directions of length 2. If all cells have the same public word $n$, a direction of length at least 3 contributes $s_dn\oplus s_dn=0$ to the field, and a direction of length 2 contributes $s_dn$. So all cells have the field $L_S(n)=\bigoplus_{s\in S}sn$, and they stay in equal states. The single cell with this field therefore describes all worlds with equal states. For such a cell let $W$ be the state $(0,0,0)$, and let $W'$ be $(0,0,1)$ or $(0,0,2)$. As in part 2, the reversed public words of $W$ and $W'$ restrict the digits of $a_t$ and $b_t$ on every axis to sets $A_t$ and $B_t$, which are periodic in $t$. By (8) the digit $\delta$ of $a_0\oplus b_0$ has to satisfy $\mu^t(\delta)\in\lbrace x\oplus y:x\in A_t,y\in B_t\rbrace$ for all $t$. The program goes through the 64 subsets $S$ of $S_3$. For each of them it finds an axis on which no $\delta$ satisfies these conditions, for 62 subsets with $W'=(0,0,1)$ and for the other two with $W'=(0,0,2)$. This finite check is the only part of the proof that uses the computer. ∎

## 13. Literature and what is new

Sources marked † were not consulted. They are cited for well-known results or as quoted in the source named with them.

- **Balance.** F. Harary, *On the notion of balance of a signed graph*, Michigan Math. J. 2 (1953), 143–146, [doi:10.1307/mmj/1028989917](https://doi.org/10.1307/mmj/1028989917)†, proved that all cycles of a signed graph are positive if and only if the vertices split into two sets, one of which may be empty, such that the negative edges are exactly those between the sets. T. Zaslavsky, *Six signed Petersen graphs, and their automorphisms*, Discrete Math. 312 (2012), 1558–1583, [doi:10.1016/j.disc.2011.12.010](https://doi.org/10.1016/j.disc.2011.12.010), [arXiv:1303.3347](https://arxiv.org/abs/1303.3347), quotes this as Proposition 2.1. The existence of $\theta$ in Theorem B is this theorem, applied to the signs of the labels. The short proof is included because the labels here may differ in the two orientations of an edge.
- **Switching.** Section 8.1 of the same paper studies automorphisms of a graph combined with a sign change at every vertex that restore a given signature. Condition 3 of Theorem A is the analogue for labels in $S_3$, with the changes at the vertices restricted to $C_3$. Graphs with labels in an arbitrary group are the gain graphs of T. Zaslavsky, *Biased graphs. I. Bias, balance, and gains*, J. Combin. Theory Ser. B 47 (1989), 32–52, [doi:10.1016/0095-8956(89)90063-4](https://doi.org/10.1016/0095-8956(89)90063-4)†.
- **Automorphisms of products.** Theorem C(1) is a special case of the description of the automorphisms of a Cartesian product of graphs by automorphisms and exchanges of its prime factors: G. Sabidussi, *Graph multiplication*, Math. Z. 72 (1959/60), 446–457, [doi:10.1007/BF01162967](https://doi.org/10.1007/BF01162967)†; D. J. Miller, *The automorphism group of a product of graphs*, Proc. Amer. Math. Soc. 25 (1970), 24–28, [doi:10.1090/S0002-9939-1970-0262116-3](https://doi.org/10.1090/S0002-9939-1970-0262116-3)†; R. Hammack, W. Imrich and S. Klavžar, *Handbook of Product Graphs*, 2nd ed., CRC Press, 2011, [doi:10.1201/b10959](https://doi.org/10.1201/b10959)†. That a cycle of length 4 is not prime is the reason for its special role.
- **Symmetric networks.** M. Golubitsky and I. Stewart, *Nonlinear dynamics of networks: the groupoid formalism*, Bull. Amer. Math. Soc. 43 (2006), 305–364, [doi:10.1090/S0273-0979-06-01108-6](https://doi.org/10.1090/S0273-0979-06-01108-6)†, is a survey of networks of coupled cells in continuous time and of their symmetries.
- **Reversal.** The factorisation of a reversible second-order step into involutions is standard for reversible cellular automata: T. Toffoli and N. Margolus, *Invertible cellular automata: a review*, Physica D 45 (1990), 229–253, [doi:10.1016/0167-2789(90)90185-R](https://doi.org/10.1016/0167-2789(90)90185-R)†. A survey of maps that are conjugate to their inverses by an involution is J. S. W. Lamb and J. A. G. Roberts, *Time-reversal symmetry in dynamical systems: a survey*, Physica D 112 (1998), 1–39, [doi:10.1016/S0167-2789(97)00199-1](https://doi.org/10.1016/S0167-2789(97)00199-1)†. Section 38.53.1 of the book uses J. A. G. Roberts and F. Vivaldi, *Signature of time-reversal symmetry in polynomial automorphisms over finite fields*, Nonlinearity 18 (2005), 2171–2192, [doi:10.1088/0951-7715/18/5/015](https://doi.org/10.1088/0951-7715/18/5/015)†, for a cell with a constant private word.
- **This repository.** [What the outside learns about the private word of a Feistel cell](feistel-cell-private-word-observability.md) studies what the public words reveal about $u$. Its Theorem A(3) says that no map except the identity preserves the public words and commutes with the cell for all fields. The maps here move the public words. [The permutations a reversible Feistel cell reaches](../ch39-structure-theorems/feistel-cell-groups.md) determines the groups generated by the ticks themselves.

What this note adds are the statements about the networks of the book: the criterion of Theorem A, the reduction of rotations in place to balance, the complete groups in Theorems C to E, the identity of Theorem F with the change of the controls, and the obstructions in Theorems G and H. We found no source for them. The arguments are elementary, the search was short, and no priority is claimed. No machine-checked version is cited.

The following points are not settled here.

- Theorem G(3) covers relabellings whose cell map is an automorphism, and all relabellings of regular networks. What about other bijections of the cells of an irregular network?
- Does Theorem H(2) hold for networks that are not product networks?
- Is there a description of the 415 states of the free cell in Section 14 that does not list them?

## 14. Finite checks

The program [feistel-network-relabelling-symmetry-and-reversal.py](feistel-network-relabelling-symmetry-and-reversal.py) uses only the Python standard library and exact integer arithmetic and reads no files. Its random choices come from fixed seeds. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/feistel-network-relabelling-symmetry-and-reversal.py
```

It prints `ok   <claim>` or `FAIL <claim>: got ..., expected ...` for every check and ends with `96 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 25 seconds of processor time.

The groups are found by a search with condition 3 of Theorem A and then compared with the formulas. The condition itself is tested against the definition of a symmetry, on worlds and controls drawn at random.

| Statement | Range checked |
| --- | --- |
| Section 2 | $\Phi_{E,\Delta}$ and its inverse (38.53.4) for all 512 pairs $(E,\Delta)$ and all 4096 states |
| Lemma 1 | all cases |
| Theorem A | all relabellings of 12 networks with at most 3 cells, 200 random relabellings of the cube, all on random worlds |
| Theorem B | parts 1 and 2 for 150 random connected networks with 2 to 7 cells, half of them with labels that depend on the orientation, over all families of rotations; part 3 for 5328 cases, namely all labels on tori with one direction of length 2 to 7, two of length 2 to 6 or three of length 2 to 3, with $s_d$ or $s_d^{-1}$ in the backward orientation; finite boxes of $\mathbb Z^m$; the triangle of Section 4 |
| Theorem C | all automorphisms of 24 tori with lengths up to 8 and at most 36 cells, and $G$ for 514 couplings on them, namely all for one or two directions and 8 drawn at random for each torus with three; for the 348 couplings without a direction of length 4 the elements are compared one by one with the formula of part 2 |
| Theorem D | all 216 couplings, and the ten rows of the table |
| Theorem E | all relabellings of the cube, and every statement of parts 1 to 5; the stabiliser of the control of Section 4 |
| Theorem F | one cell with all $512\cdot4096$ cases; 150 random networks and the cube on random worlds; the paths of all 4096 states of the free cell for 40 ticks |
| Theorem G | the words at the times $-3,\dots,3$ and the failure of (6) at every cell for all $64\cdot64$ pairs $(c''_i,u''_i)$, on 40 random networks; Lemma 4 on 48 random worlds; the cube; 36 relabellings of irregular networks |
| Theorem H | part 1 on 20 random networks for 30 ticks; both tables of part 2; for the free cell also a direct search over all digits of the words at the times 0 to 3 and of the controls at the times 0 to 2; the 64 subsets of part 3 |

The computation does not test Theorem A for infinite networks or for all worlds, or Theorem C for infinite directions and more than 36 cells. These rest on the proofs. Only Theorem H(3) uses the computer in its proof.

The following results for the free cell with field 0 were computed only. They are not proved here. A public path is *reversible* if its reversal is again the public path of some state.

| Question | States out of 4096 |
| --- | ---: |
| reversible with control 0 on both sides | 415 |
| the reversal under control 0 is a path under some constant control | 523 |
| the reversal, followed by a fixed rotation of the axes, is a path (control 0) | 415 |
| the reversal, followed by a fixed transposition of the axes, is a path (control 0) | 175 |
| reversible with the same constant control $\Delta$ on both sides, largest number, only for $\Delta=63$ | 934 |
| reversible with the same constant control $\Delta$ on both sides, smallest number, only for $\Delta=21$ | 64 |

The 415 states include all 64 states with $u=42$, in agreement with the corollary in Section 11. The state $(0,0,0)$ belongs neither to the 415 nor to the 523 states, in agreement with Theorem G. In the cube the public history of $W_0$ has period 12, with the words $0,0,7,7,0,0,7,7,7,0,7,0$ in every cell.
