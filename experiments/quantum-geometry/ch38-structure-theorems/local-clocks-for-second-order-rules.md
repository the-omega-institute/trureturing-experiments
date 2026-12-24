# Local clocks for second-order reversible rules

Eight cells sit at the corners of a cube and are updated together, tick by tick. Each cell remembers its last public word, and this is what makes the common step reversible. This note shows that the same memory makes the common tick unnecessary. One extra bit per cell, or one counter modulo 3, lets every cell decide on its own when to move, and the cells reproduce the synchronous history exactly. Between any two of the resulting time slices the evolution is a bijection. The slices have one restriction, that neighbours may be at most one tick apart. The note also computes what happens when a cell runs two ticks ahead: how many worlds then share the same slice, and whether the cell left behind can still go on.

## 1. The question

[Section 38.54](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s54-multi-observer-96bit-reversible-simulation-firewalls-and-throat-drivers.md) of *Geometric Intuition for Quantum Computing* couples eight 12-bit cells to a reversible world of 96 bits. A cell holds a previous word $p$, a current word $n$ of three bits each, and an inner word $u$ of six bits. One tick of a single cell is the map $\Phi_{E,\Delta}$ of equation (38.53.4) in [Section 38.53](https://github.com/the-omega-institute/trureturing-books/blob/982d5796ec3c73eae6b7b03d9cbbb35c5d4ff9b7/books/quantum-geometry/en/ch38-s53-pure-binary-12bit-feistel-dynamics-3plus3plus6-dof-and-observer-gauge-bills.md),

$$
\Phi_{E,\Delta}(p,n,u)=\bigl(n, p\oplus\mathbf F_3(n,u)\oplus E, \mathcal R_{42}(u\oplus\Delta)\bigr),
$$

where $\Delta$ is the control of the cell and the flux $E$ is computed from the current words of the three neighbours by equation (38.54.1). The world step $\Psi_{\mathbf c}$ of equation (38.54.2) updates all eight cells at once. Item 3 of the problem box in §38.54.4 (`prob-ch38-multi-observer-continuum-lorentz-and-horizon-scaling`) asks for a purely local handshake protocol without a global tick that "preserves exact bijectivity across arbitrary admissible spacelike foliations", and lists this as open.

Short answers.

- Such a protocol exists on every finite graph and for every rule that archives the current word in the slot of the previous word. No bijectivity is needed for exactness. If the cell maps are bijective, all slices in which neighbours are at most one tick apart are related by bijections.
- If one cell is two ticks ahead of some neighbours and all other pairs of neighbours are at most one tick apart, the slice of the 96-bit world belongs to 8 worlds, 2 worlds or 1 world, depending on which neighbours were overtaken. So the bound of one tick is the largest uniform bound with bijective slices, but it is not true that every larger lead destroys information.
- In the 96-bit world a cell that has been overtaken in this way can never compute its next state from its own memory and that of its neighbours, even when the slice as a whole still contains it.

The other two items of the problem box are not touched. That the slices describe spacelike surfaces of a relativistic world is an interpretation. Nothing here depends on it.

The same cell is studied under the global tick in the neighbouring notes on [its private word](feistel-cell-private-word-observability.md) and on [the groups it generates](../ch39-structure-theorems/feistel-cell-groups.md). They contain no local clocks.

## 2. Definitions

**Network.** $\Gamma=(V,\mathcal E)$ is a finite simple graph with at least one vertex. $N(i)$ is the set of neighbours of $i$, $N[i]=N(i)\cup\lbrace i\rbrace$, and $d(i,l)$ is the distance. Cell $i\in V$ has a set $S_i$ of states, a set $A_i$ of *frames* and two maps $n_i,p_i:S_i\to A_i$, the *current* and the *previous* frame. For every $i$ and every $t\in\mathbb N=\lbrace0,1,\dots\rbrace$ there is an update

$$
f_{i,t}:S_i\times\prod_{j\in N(i)}A_j\to S_i .
$$

Controls are part of the index $t$: cell $i$ uses its own control stream in order. All statements hold for every control sequence. Two conditions are used.

- (Arch) $p_i(f_{i,t}(x,a))=n_i(x)$ for all $x,a$. The update archives the current frame.
- (Bij) For fixed $a$ the map $x\mapsto f_{i,t}(x,a)$ is a bijection of $S_i$.

(Arch) is assumed throughout, (Bij) only where it is mentioned.

**Synchronous history.** A *world* is an element $W$ of $\mathcal S=\prod_iS_i$. Put $W(0)=W$ and $W(t+1)=\Psi_t(W(t))$ with $\Psi_t(W)_i=f_{i,t}(W_i,(n_j(W_j))_{j\in N(i)})$. Write $x_i(t)=n_i(W(t)_i)$ for $t\ge0$ and $x_i(-1)=p_i(W_i)$. By (Arch), $p_i(W(t)_i)=x_i(t-1)$ for all $t\ge0$. So a cell at tick $k$ stores the frames $x_i(k-1)$ and $x_i(k)$.

**Slices.** For a *tick vector* $k\in\mathbb N^V$ the *slice map* is $X_k:\mathcal S\to\mathcal S$, $X_k(W)_i=W(k_i)_i$. The *slack* of an edge $\lbrace u,v\rbrace$ is $\lvert k_u-k_v\rvert$. The vector is *slack-one* if every edge has slack at most 1. Let $O$ be an orientation of $\Gamma$, that is, a choice of one direction $u\to v$ for every edge. It is *acyclic* if it has no directed cycle. $k$ is *$O$-admissible* if $k_u-k_v\in\lbrace0,1\rbrace$ for every $u\to v$. Put $\mathrm{out}(i)=\lbrace j:i\to j\rbrace$ and $\mathrm{in}(i)=\lbrace j:j\to i\rbrace$. $e_i$ is the unit vector and $k\le k'$ is meant in every coordinate.

**What a cell needs.** To go from tick $t$ to tick $t+1$, cell $i$ needs the frames $x_j(t)$ of its neighbours.

| tick of the neighbour $j$ | $t-1$ or less | $t$ | $t+1$ | $t+2$ or more |
| --- | --- | --- | --- | --- |
| where $x_j(t)$ is | not made yet | in the slot $n$ | in the slot $p$ | overwritten |

**Protocols.** Every cell has a register, initially 0. In a *firing* of cell $i$ it reads a tuple $a$ from its neighbours, its state $X_i$ becomes $f_{i,k_i}(X_i,a)$, where $k_i$ is the number of its earlier firings, and its register is increased by 1. An *enabling rule* says which cells may fire, and an arbitrary scheduler picks one of them at each step. The vector $k$ is used in the analysis. A cell itself sees the registers.

- *Phase bit* $P_O$, for an acyclic orientation $O$. The register is $b_i\in\mathbb Z/2$. Cell $i$ may fire iff $b_j=b_i$ for all $j\in\mathrm{out}(i)$ and $b_j\ne b_i$ for all $j\in\mathrm{in}(i)$. It reads $a_j=n_j(X_j)$ on $\mathrm{out}(i)$ and $a_j=p_j(X_j)$ on $\mathrm{in}(i)$.
- *Counter* $P_3$. The register is $c_i\in\mathbb Z/3$. Cell $i$ may fire iff $c_j\ne c_i-1$ for all $j\in N(i)$, that is, iff no neighbour is one count behind. It reads $a_j=n_j(X_j)$ if $c_j=c_i$ and $a_j=p_j(X_j)$ if $c_j=c_i+1$.

A cell that may fire is called *enabled*. With a *horizon* $T$ cells at tick $T$ stop.

**The 96-bit world.** $\Gamma$ is the cube on $\lbrace0,\dots,7\rbrace$ with $i$ adjacent to $i\oplus1$, $i\oplus2$, $i\oplus4$ (the $X$, $Y$ and $Z$ neighbour). $S_i=\lbrace0,\dots,7\rbrace^2\times\lbrace0,\dots,63\rbrace$ with states $(p,n,u)$, and $f_{i,t}(H,a)=\Phi_{E_i(a),\Delta^{(i)}(t)}(H)$ with

$$
E_i(a)=\sigma_{XY}(a_{i\oplus1})\oplus\sigma_{YZ}(a_{i\oplus2})\oplus\rho_L(a_{i\oplus4}).
$$

Here $\sigma_{XY}(b_0,b_1,b_2)=(b_1,b_0,b_2)$, $\sigma_{YZ}(b_0,b_1,b_2)=(b_0,b_2,b_1)$ and $\rho_L(b_0,b_1,b_2)=(b_2,b_0,b_1)$. (Arch) is the first component of $\Phi$. (Bij) holds because $u$, then $n$, then $p$ can be read off the image, as in the inverse formula of (38.53.4).

**Leapfrog networks.** For Theorems C and D let $A=\mathbb F_2^d$ with $d\ge1$ be the set of frames of every cell, $S_i=A\times A\times U_i$ with states $(p,n,u)$, and

$$
f_{i,t}((p,n,u),a)=\Bigl(n, p+F_{i,t}(n,u)+\sum_{m\in N(i)}L_{i,m}a_m, R_{i,t}(u)\Bigr)
$$

with nonempty sets $U_i$, arbitrary functions $F_{i,t}:A\times U_i\to A$, bijections $R_{i,t}$ of $U_i$ and invertible linear maps $L_{i,m}$ of $A$. Then (Arch) and (Bij) hold. The 96-bit world is the case $d=3$, where $L_{i,m}$ is $\sigma_{XY}$, $\sigma_{YZ}$ or $\rho_L$ according to the axis of the edge. If $u_i(s)$ is the inner word of cell $i$ at tick $s$, the synchronous history is described by

$$
x_i(s+1)+x_i(s-1)=F_{i,s}(x_i(s),u_i(s))+\sum_{m\in N(i)}L_{i,m}x_m(s)\qquad(s\ge0) \tag{1}
$$

and $u_i(s+1)=R_{i,s}(u_i(s))$. For given controls the inner word at one tick determines the inner words of this cell at all ticks.

## 3. Results

**Theorem A (phase bit).** Let $O$ be acyclic. For every initial world $W$, every control sequence and every scheduler, $P_O$ has the following properties.

- (i) Every reachable tick vector is $O$-admissible.
- (ii) Some cell is always enabled. With a horizon $T$ the only terminal state has $k=(T,\dots,T)$.
- (iii) Two enabled cells are never adjacent.
- (iv) The configuration is $X_k(W)$. So every cell runs through its synchronous history, and the configuration depends only on $k$.
- (v) The reachable tick vectors are exactly the $O$-admissible ones. If $k\le k'$ are admissible, $k'$ is reachable from $k$.
- (vi) Assume (Bij). For every admissible $k$ the slice map $X_k$ is a bijection of $\mathcal S$. Every execution from $k$ to $k'$ induces the map $X_{k'}\circ X_k^{-1}$. It is a composition of single-cell bijections, and each is inverted by inverting $f_{i,t}(\cdot,a)$ with the same $a$, read from the same slots. Two admissible vectors that are not comparable are joined through their coordinatewise maximum.
- (vii) Assume (Bij) and $k_i\ge1$. Then $k-e_i$ is admissible iff $b_j\ne b_i$ on $\mathrm{out}(i)$ and $b_j=b_i$ on $\mathrm{in}(i)$. So the backward run is the phase-bit protocol of the reversed orientation for the reversed network, in which $n$ and $p$ are exchanged, $f_{i,t}(\cdot,a)$ is replaced by its inverse, the controls are read backwards and tick 0 is the horizon.
- (viii) Let $\Gamma$ be connected. Without a horizon every cell fires infinitely often in every infinite execution. Let $D(x,y)$ be the least number of edges walked against their direction on a path from $x$ to $y$. While cell $i$ stays at tick $\tau$, the other cells fire at most $\sum_l(D(i,l)+D(l,i))\le\sum_ld(i,l)$ times in total. The first bound is attained if $\tau\ge\max_lD(l,i)$.

**Theorem B (counter modulo 3).** For every $W$, every control sequence and every scheduler, $P_3$ has the following properties.

- (i) The configuration is $X_k(W)$, and $k$ is slack-one.
- (ii) Some cell is always enabled. With a horizon $T$ the only terminal state has $k=(T,\dots,T)$.
- (iii) The reachable tick vectors are exactly the slack-one vectors. These are the union, over all acyclic orientations $O$, of the $O$-admissible vectors. If $k\le k'$ are slack-one, $k'$ is reachable from $k$.
- (iv) Adjacent cells can be enabled together, and then they have equal ticks. Any set of enabled cells may fire in one common step, with the same result as firing them one after the other in any order. If all ticks are equal to $t$, firing all cells is the synchronous step $\Psi_t$.
- (v) A(vi) holds with "slack-one" in place of "admissible". Assume (Bij) and $k_i\ge1$. Then $k-e_i$ is slack-one iff no neighbour is one count ahead. The backward step of $i$ reads $p$ from a neighbour at the same count and $n$ from a neighbour one behind.
- (vi) Let $\Gamma$ be connected. Then every cell fires infinitely often in every infinite execution without horizon. While cell $i$ stays at tick $\tau$, the others fire at most $\sum_l2d(i,l)$ times, and this is attained if $\tau\ge\max_ld(i,l)$.

**Theorem C (slack two).** Let $k$ be a tick vector of a leapfrog network with all slacks at most 2 and at least one equal to 2. Assume that there is a tick $t$ such that every edge of slack 2 joins a cell at $t$ to a cell at $t+2$. Let $D$ be the set of cells at $t$ that have a neighbour at $t+2$, and $U$ the set of cells at $t+2$ that have a neighbour at $t$. The cells of $D$ are called *lagging*. For $z\in A^U$ and $y\in A^D$ put

$$
(Pz)_l=\sum_{m\in U\cap N(l)}L_{l,m}z_m\quad(l\in D),\qquad(Qy)_m=\sum_{l\in D\cap N(m)}L_{m,l}y_l\quad(m\in U),
$$

and $\delta=\dim\ker(1+QP)=\dim\ker(1+PQ)$, where 1 is the identity map. A *fibre* of $X_k$ is the set of all worlds with a given slice.

1. Every nonempty fibre of $X_k$ has exactly $2^\delta$ elements, and $X_k$ is a bijection iff $\delta=0$.
2. The next state $W(t+1)_l$ of a lagging cell $l$ is a function of the slice $X_k(W)$ iff $(Pz)_l=0$ for all $z\in\ker(1+QP)$. If $D$ or $U$ has only one element, $W\mapsto W(t+1)_l$ is injective on every fibre, so in this case the next state is a function of the slice iff $\delta=0$.
3. If $X_k(W)=X_k(W')$ and $W\ne W'$, then $X_{k'}(W)\ne X_{k'}(W')$ for every slack-one $k'$.

The function in part 2 may depend on $k$ and on the controls.

**Exits.** Let $j\in V$, let $I$ be a nonempty set of neighbours of $j$ and $t\ge0$. $k$ is a *forward exit* at $(j,I,t)$ if $k_j=t+2$, $k_i=t$ for $i\in I$, and all edges that do not join $j$ to $I$ have slack at most 1. It is a *backward exit* if instead $k_j=t$ and $k_i=t+2$ for $i\in I$. In a forward exit $D=I$ and $U=\lbrace j\rbrace$, in a backward exit $D=\lbrace j\rbrace$ and $U=I$. In both cases

$$
\delta=\delta(j,I)=\dim\ker\Bigl(1+\sum_{i\in I}L_{j,i}L_{i,j}\Bigr). \tag{2}
$$

If one cell of a slack-one vector moves one tick forward or back and the result is not slack-one, the result is an exit. Indeed only edges at the moved cell $j$ change, each by one, so $j$ is two ticks away from some neighbours, all on the same side.

**Corollary C.** Let all couplings $L_{i,m}$ be permutations of the $d$ coordinates.

1. For $\lvert I\rvert=1$ the number $\delta$ is the number of cycles of the permutation $L_{j,i}L_{i,j}$, so $\delta\ge1$.
2. If $\Gamma$ has an edge, slack one is the largest uniform bound with bijective slices. All slices with slacks at most 1 are bijections, and some slice with slacks at most 2 is not injective.
3. For the 96-bit world, with $I$ named by the axes of the overtaken neighbours:

| $I$ | matrix in (2) | $\delta$ | worlds with the same slice |
| --- | --- | --- | --- |
| $X$ or $Y$ | $1+1=0$ | 3 | 8 |
| $Z$ | $1+\rho_L^2$ | 1 | 2 |
| $X,Y$ | $1$ | 0 | 1 |
| $X,Z$ or $Y,Z$ | $\rho_L^2$ | 0 | 1 |
| $X,Y,Z$ | $1+\rho_L^2$ | 1 | 2 |

Part 2 is false for general couplings. Section 7.1 has a network in which all slices with slack 2 are bijections.

**Theorem D (an overtaken cell cannot continue locally).** Let $k$ be an exit at $(j,I,t)$ with $\delta=0$ in a leapfrog network, let $i$ be a lagging cell, and fix the controls. For $w\in V$ put $C_w=\sum_{l\in I\cap N(w)}L_{j,l}L_{l,w}$. The next state $W(t+1)_i$ is not a function of the stored states $X_k(W)_l$, $l\in N[i]$, if one of the following holds.

- (a) The exit is forward, and there is a cell $i'\in I\setminus N[i]$ all of whose neighbours have ticks at least $t$.
- (b) The exit is forward, and there is a cell $w\notin N[i]\cup N[j]$ with $k_w\in\lbrace t,t+1\rbrace$ and $C_w\ne0$.
- (c) The exit is backward, so $i=j$, and there is a cell $w\notin N[j]$ with $k_w\in\lbrace t+1,t+2\rbrace$ and $C_w\ne0$.

**Corollary D.** In the 96-bit world, at every exit, forward or backward, and for every control sequence, no lagging cell can compute its next state from the states stored in its closed neighbourhood. If one or three neighbours were overtaken, the whole slice does not determine it. If two were overtaken, the whole slice determines it, but the closed neighbourhood does not.

**Proposition E (reads at different moments).** In both protocols a cell may read its neighbours one at a time. A read returns register, $n$ and $p$ of one neighbour, and it is kept if the enabling test for this neighbour is passed at that moment. When a read has been kept for each neighbour, the cell updates its state and register in one step, at any later moment. All configurations are the same as with atomic firing.

**Proposition F (two counter values do not suffice).** Let $\Gamma$ be an edge $\lbrace u,v\rbrace$. Consider a protocol in which each of the two cells decides whether it is enabled from the parities of $k_u$ and $k_v$ only. Suppose that it is safe (all reachable vectors are slack-one) and live (some cell is always enabled). Then it does not reach both a vector with $k_u>k_v$ and one with $k_v>k_u$.

So the phase bit needs its orientation, and the modulus 3 in Theorem B cannot be replaced by 2.

*Remark (acyclicity is needed).* If $O$ has a directed cycle, no cell of the cycle ever fires in $P_O$. Before the first of them fires, all their bits are 0. This cell has an in-neighbour on the cycle with the same bit, so it is not enabled.

## 4. Moves and paths

Say that cell $l$ *may move* at $\kappa\in\mathbb N^V$ if $\kappa_m\in\lbrace\kappa_l,\kappa_l+1\rbrace$ for all $m\in N(l)$. In this case let $G=G_{l,\kappa}:\mathcal S\to\mathcal S$ change only the state of cell $l$, by

$$
G(X)_l=f_{l,\kappa_l}(X_l,a(X)),\qquad a(X)_m=\begin{cases}n_m(X_m)&\kappa_m=\kappa_l\\p_m(X_m)&\kappa_m=\kappa_l+1.\end{cases}
$$

**Lemma 1.** Let $l$ move at $\kappa$ as above.

1. $G\circ X_\kappa=X_{\kappa+e_l}$.
2. Assume (Bij). Then $G$ is a bijection. Its inverse replaces $Y_l$ by $f_{l,\kappa_l}(\cdot,a(Y))^{-1}(Y_l)$ and leaves the other cells unchanged.

*Proof.* (1) Put $\tau=\kappa_l$ and $X=X_\kappa(W)$. If $\kappa_m=\tau$, then $a(X)_m=n_m(W(\tau)_m)=x_m(\tau)$. If $\kappa_m=\tau+1$, then $a(X)_m=p_m(W(\tau+1)_m)=x_m(\tau)$ by (Arch). So $G(X)_l=f_{l,\tau}(W(\tau)_l,(x_m(\tau))_m)=W(\tau+1)_l$. (2) $a(X)$ does not depend on $X_l$, because $l\notin N(l)$. So $a(G(X))=a(X)$, and the stated map is a two-sided inverse. ∎

A move of $l$ from tick $s$ to $s+1$, or back, reads from the neighbours the frames with index $s$ and no others. This remark is used in Section 8.

**Lemma 2.** Let $E\subseteq V$. Let $k\le k'$ agree on $E$, and let every edge with an end outside $E$ have slack at most 1 in $k$ and in $k'$. Then $k'$ is reached from $k$ by moves of cells outside $E$. All vectors on the way have the same properties.

*Proof.* Let $k\ne k'$. Among the cells with $k_l<k'_l$ choose one with $k_l$ minimal. Then $l\notin E$. Let $m\in N(l)$. If $k_m=k_l-1$, then $k'_m\ge k'_l-1\ge k_l>k_m$. So $m$ also has $k_m<k'_m$, with a smaller tick, a contradiction. Hence $k_m\in\lbrace k_l,k_l+1\rbrace$. So $l$ may move, and afterwards the edge $\lbrace l,m\rbrace$ still has slack at most 1. Now use induction on $\sum(k'_i-k_i)$. ∎

If two vectors agree on $E$ and have slack at most 1 on every edge with an end outside $E$, then the same is true of their maximum and of their minimum, because $\lvert\max(a,a')-\max(b,b')\rvert\le\max(\lvert a-b\rvert,\lvert a'-b'\rvert)$, and likewise for $\min$.

**Lemma 3.** Assume (Bij). Let $k,k'$ agree on $E$ and have slack at most 1 on every edge with an end outside $E$. Then $X_{k'}=B\circ X_k$ for a bijection $B$ of $\mathcal S$ that is composed of maps $G$ and $G^{-1}$ of cells outside $E$. In particular $X_k$ and $X_{k'}$ have the same fibres.

*Proof.* By Lemma 2 there are paths of moves from $k$ and from $k'$ to their maximum. Apply Lemma 1. ∎

## 5. Proof of Theorem A

(i), (iv). Induction on the number of firings. At the start $k=0$ and $X=W$. Let $k$ be admissible with $b\equiv k$ modulo 2 and $X=X_k(W)$. For $j\in\mathrm{out}(i)$ we have $k_i-k_j\in\lbrace0,1\rbrace$, so $b_j=b_i$ means $k_j=k_i$. For $j\in\mathrm{in}(i)$ we have $k_j-k_i\in\lbrace0,1\rbrace$, so $b_j\ne b_i$ means $k_j=k_i+1$. Hence

> cell $i$ is enabled iff $k_j=k_i$ on $\mathrm{out}(i)$ and $k_j=k_i+1$ on $\mathrm{in}(i)$.  (3)

So $i$ may move at $k$ in the sense of Section 4, and the reads of $P_O$ are those of $G_{i,k}$. By Lemma 1 the new configuration is $X_{k+e_i}(W)$. The difference on an edge $i\to j$ becomes 1 and on an edge $j\to i$ it becomes 0. So $k+e_i$ is admissible.

(iii) If $u\to v$ and both are enabled, (3) gives $k_v=k_u$ and $k_u=k_v+1$.

(v) Let $k\le k'$ be admissible and different. Let $M$ be the set of cells with $k_i<k'_i$ and $k_i$ minimal among these, and let $\mu$ be this minimum. Since $O$ is acyclic, some $i\in M$ has no in-neighbour in $M$. Let $j\in\mathrm{out}(i)$. If $k_j=k_i-1$, then $k'_j\ge k'_i-1\ge k_i>k_j$, which contradicts the minimality of $\mu$. So $k_j=k_i$. Let $j\in\mathrm{in}(i)$. If $k_j=k_i$, then $k'_j\ge k'_i>k_i=k_j$, so $j\in M$, a contradiction. So $k_j=k_i+1$. By (3) $i$ is enabled, and $k+e_i\le k'$ is admissible. Induction gives the path from $k$ to $k'$. With $k=0$ every admissible vector is reached.

(ii) For an admissible $k$ apply the argument of (v) with $k'=(T,\dots,T)$, where $T>\max k_i$ if there is no horizon. It gives an enabled cell with $k_i < T$ unless $k=k'$.

(vi) By (v) and (iv) $X_k$ is a composition of maps $G$, so it is a bijection by Lemma 1. Let $B$ be the map induced by an execution from $k$ to $k'$. Then $B\circ X_k=X_{k'}$ by Lemma 1, and $X_k$ is bijective, so $B=X_{k'}\circ X_k^{-1}$. The maximum of two admissible vectors is admissible, because for $u\to v$ both $k_v\le k_u\le k_v+1$ and $k'_v\le k'_u\le k'_v+1$ are preserved by taking maxima. So two admissible vectors are joined by forward moves to the maximum and backward moves from there.

(vii) Let $k$ be admissible and $k_i\ge1$. $k-e_i$ is admissible iff $k_j=k_i-1$ on $\mathrm{out}(i)$ and $k_j=k_i$ on $\mathrm{in}(i)$. By admissibility of $k$ this is the stated condition on the bits. In the reversed orientation $\mathrm{in}(i)$ and $\mathrm{out}(i)$ are exchanged, so it is the enabling rule of that protocol. The backward step inverts $G_{i,k-e_i}$, which by Lemma 1 reads $n$ on $\mathrm{out}(i)$ (the neighbour is at $k_i-1$) and $p$ on $\mathrm{in}(i)$ (the neighbour is at $k_i$). These are the reads of the reversed protocol after exchanging the names of $n$ and $p$. The reversed network satisfies (Arch): if $y=f_{i,t}(x,a)$, then $n_i(x)=p_i(y)$. The condition $k_i\ge1$ is not implied by the bits. For an edge $0\to1$ and $k=(0,0)$ the bits alone would let cell 1 step back to $-1$.

(viii) For an edge $u\to v$ admissibility says $k_v\le k_u$ and $k_u\le k_v+1$. So along a walk the tick grows at most by 1 on an edge walked against its direction, and does not grow on the others. Hence $k_l\le k_i+D(i,l)$ and $k_i\le k_l+D(l,i)$. While $k_i=\tau$, the tick of $l$ stays between $\tau-D(l,i)$ and $\tau+D(i,l)$ and never decreases. This is the first bound. The walk back along a shortest path costs $d(i,l)$ minus the cost of the way there, so $D(i,l)+D(l,i)\le d(i,l)$. By the first bound no cell waits forever in an infinite execution, since some cell fires at each step.

For the sharpness let $k^-_l=\tau-D(l,i)$ and $k^+_l=\tau+D(i,l)$. For $u\to v$ the triangle inequality gives $D(u,i)\le D(v,i)\le1+D(u,i)$ and $D(i,v)\le D(i,u)\le D(i,v)+1$. So both vectors are admissible, and $k^-\ge0$ if $\tau\ge\max_lD(l,i)$. They agree at $i$, and $k^-\le k^+$. By (v) an execution leads from 0 to $k^-$ and on to $k^+$. In its second part $i$ does not fire and the others fire $\sum_l(D(i,l)+D(l,i))$ times. ∎

## 6. Proof of Theorem B and Proposition E

*Theorem B.* Let $k$ be slack-one, $c\equiv k$ modulo 3 and $X=X_k(W)$. The differences $-1,0,1$ are distinct modulo 3. So $c_j\ne c_i-1$ means $k_j\in\lbrace k_i,k_i+1\rbrace$, and

> cell $i$ is enabled iff it may move at $k$, and its reads are those of $G_{i,k}$.  (4)

By Lemma 1 the new configuration is $X_{k+e_i}(W)$, and $k+e_i$ is slack-one. This proves (i) for single firings.

(iv) At the start all counts are equal and all cells are enabled, so adjacent cells can be enabled together. If $i,j$ are adjacent and enabled, (4) gives $k_j\ge k_i$ and $k_i\ge k_j$. Let $B$ be a set of enabled cells and fire its cells one after the other in some order. After $l\in B$ has fired, a neighbour $m\in B$ sees $l$ one count ahead, so $m$ remains enabled. It then reads $p_l$ of the new state of $l$, which by (Arch) is $n_l$ of the old state. This is what it would read in a common step. Cells of $B$ that are not adjacent do not influence each other. So the common step has the same result, and (i) holds for common steps too. If all ticks are $t$, all reads are current frames of the old configuration, and firing all cells is $\Psi_t$.

(ii), (iii). A cell with minimal tick is enabled by (4). Lemma 2 with $E=\varnothing$ shows that $k'$ is reached from $k\le k'$ if both are slack-one. With $k=0$ this gives all slack-one vectors, and with $k'=(T,\dots,T)$ it gives an enabled cell below the horizon unless $k=k'$. Let $k$ be slack-one. Number the vertices, and orient an edge from $u$ to $v$ if $k_u>k_v$, or if $k_u=k_v$ and $u$ has the smaller number. This orientation comes from a linear order, so it is acyclic, and $k$ is admissible for it. Conversely every admissible vector is slack-one.

(v) The first part is proved as A(vi), with Lemma 2. If $k$ is slack-one, $k-e_i$ is slack-one iff no $k_j$ equals $k_i+1$. The backward step inverts $G_{i,k-e_i}$, which reads $n$ from neighbours at $k_i-1$ and $p$ from neighbours at $k_i$.

(vi) Slack one gives $\lvert k_l-k_i\rvert\le d(i,l)$, and the bound follows as before. The vectors $\tau\pm d(i,l)$ are slack-one and are joined by (iii). ∎

*Proposition E.* Order an execution by its updates, and assume that all updates so far had the result of atomic firings. So $k$ is admissible or slack-one, and $X=X_k(W)$. Let $k_i=\tau$, and let a read of $j$ be kept while $i$ is at tick $\tau$. By (3) or (4) $k_j\in\lbrace\tau,\tau+1\rbrace$ at this moment, and the value read is $x_j(\tau)$. The tick of $j$ never decreases, and it is at most $\tau+1$ as long as $k_i=\tau$. So the test for $j$ would be passed at every later moment before the update of $i$. For $P_O$ this holds because $k_j$ cannot change: it is at most $k_i$ for $j\in\mathrm{out}(i)$ and at most $k_i+1$ for $j\in\mathrm{in}(i)$. When $i$ updates, all tests are passed, so $i$ is enabled, and the kept tuple is $(x_j(\tau))_j$, the one that an atomic firing uses. ∎

## 7. Proof of Theorem C and Corollary C, and three examples

*Theorem C.* Let $k,t,D,U$ be as in the theorem, and let $\kappa$ be $t$ on $D$, $t+2$ on $U$ and $t+1$ elsewhere. In $k$ and in $\kappa$ every edge with an end outside $D\cup U$ has slack at most 1, and the vectors agree on $D\cup U$. By Lemma 3 $X_k$ and $X_\kappa$ have the same fibres. The next state of a lagging cell does not refer to $k$. So for parts 1 and 2 we may replace $k$ by $\kappa$. For part 1 note that $X_k=B\circ X_\kappa$ with $B$ bijective.

By Theorem B(v) the map $W\mapsto W(t+1)$ is a bijection. The world $W(t+1)$ consists of the frames $x_l(t),x_l(t+1)$ and the inner words of all cells. The slice $Y=X_\kappa(W)$ shows all inner words and the following frames.

| cell | shown by the slice | not shown |
| --- | --- | --- |
| $l\in D$, at $t$ | $x_l(t-1)$, $x_l(t)$ | $y_l=x_l(t+1)$ |
| $m\in U$, at $t+2$ | $x_m(t+1)$, $x_m(t+2)$ | $z_m=x_m(t)$ |
| other cells, at $t+1$ | $x(t)$, $x(t+1)$ | |

By (1) for $l\in D$ at $s=t$ and for $m\in U$ at $s=t+1$, a world $W$ has the slice $Y$ iff $W(t+1)$ contains the shown frames with index $t$ or $t+1$ and the inner words that belong to the shown ones, and

$$
y_l=\alpha_l+\sum_{m\in U\cap N(l)}L_{l,m}z_m\quad(l\in D),\qquad z_m=\beta_m+\sum_{l\in D\cap N(m)}L_{m,l}y_l\quad(m\in U). \tag{5}
$$

Here $\alpha_l$ is the sum of $x_l(t-1)$, $F_{l,t}(x_l(t),u_l(t))$ and the terms $L_{l,m}x_m(t)$ with $m\in N(l)\setminus U$. $\beta_m$ is the sum of $x_m(t+2)$, $F_{m,t+1}(x_m(t+1),u_m(t+1))$ and the terms $L_{m,l}x_l(t+1)$ with $l\in N(m)\setminus D$. All these frames are shown by the slice, also those of neighbours inside $D$ or inside $U$. So $\alpha$ and $\beta$ are functions of $Y$. The system (5) is $y=\alpha+Pz$, $z=\beta+Qy$, or

$$
(1+QP)z=\beta+Q\alpha,\qquad y=\alpha+Pz .
$$

If $Y$ is a slice, the solutions form a coset of $\ker(1+QP)$, which has $2^\delta$ elements. If $\delta=0$, there is exactly one solution for every $Y\in\mathcal S$, so $X_\kappa$ is a bijection. If $\delta>0$, it is not injective. The kernels of $1+QP$ and $1+PQ$ have the same dimension. If $z=QPz$, then $Pz=PQ(Pz)$, so $P$ maps the first kernel into the second, and $Q$ is the inverse map. This proves part 1.

The next state of $l\in D$ is $(x_l(t),y_l,u_l(t+1))$. On a fibre only $y_l=\alpha_l+(Pz)_l$ varies, and $z$ runs through a coset of $\ker(1+QP)$. So the next state is constant on the fibres iff $(Pz)_l=0$ on the kernel. If $U=\lbrace j\rbrace$, then $(Pz)_l=L_{l,j}z_j$ is injective in $z$, and every $l\in D$ is adjacent to $j$. If $D=\lbrace j\rbrace$ and $z=QPz$ with $(Pz)_j=0$, then $Pz=0$ and $z=0$. So $z\mapsto(Pz)_j$ is injective on the kernel. In both cases different worlds of a fibre have different next states of $l$. This proves part 2. Part 3 holds because $X_{k'}$ is a bijection by Theorem B(v). ∎

For an exit with $U=\lbrace j\rbrace$ the map $QP$ on $A$ is $\sum_{i\in I}L_{j,i}L_{i,j}$, and for $D=\lbrace j\rbrace$ this is $PQ$. That is (2).

*Corollary C.* (1) $L=L_{j,i}L_{i,j}$ permutes the coordinates. A vector is fixed by $L$ iff it is constant on the cycles of $L$. So $\ker(1+L)$ has dimension equal to the number of cycles. (2) The first claim is Theorem B(v). For the second take an edge $\lbrace i,j\rbrace$ and the forward exit with $k_j=2$, $k_i=0$ and all other ticks 1. (3) Both ends of an edge of the cube use the same coordinate permutation, so $L_{j,i}L_{i,j}$ is $\sigma_{XY}^2=1$, $\sigma_{YZ}^2=1$ or $\rho_L^2$. The matrices in the table follow. $\rho_L^2$ is a 3-cycle, so $\ker(1+\rho_L^2)=\lbrace000,111\rbrace$. ∎

For the book, Theorem C also covers slices in which several cells run ahead at the same level. If all four cells with $x$-coordinate 1 are two ticks ahead of the others, then $QP=1$ on $A^4$, so $\delta=12$ and 4096 worlds share each slice.

### 7.1 A coupling for which slack two loses nothing

Let $\Gamma$ be one edge $\lbrace0,1\rbrace$, $d=3$, $L_{0,1}=1$ and $L_{1,0}$ the multiplication by $\omega$ in $\mathbb F_8=\mathbb F_2[\omega]/(\omega^3+\omega+1)$. For $k=(t,t+2)$ and $k=(t+2,t)$ the matrix in (2) is the multiplication by $1+\omega\ne0$. So all slices with slack 2 are bijections, whatever the gates $F_{i,t}$ are. The lagging cell can compute its next state from the two stored cells, which are its closed neighbourhood. So the condition on the couplings in Corollary C cannot be dropped, and Theorem D needs a hypothesis such as (a), (b) or (c).

### 7.2 Slack three depends on the gates

Let $\Gamma$ be one edge $\lbrace0,1\rbrace$ with mutually inverse couplings $L_{0,1}=L$, $L_{1,0}=L^{-1}$. For an $X$- or $Y$-edge of the book $L=L^{-1}=\sigma$. Take $k=(t,t+3)$ with $t\ge0$. The slice shows $x_0(t-1),x_0(t),x_1(t+2),x_1(t+3)$. Put $y=x_0(t+1)$ and $z=x_1(t+1)$. Write $F_{i,s}$ for $F_{i,s}(\cdot,u_i(s))$. Equation (1) gives, for cell 0 at $t$ and for cell 1 at $t+2$,

$$
x_1(t)=L^{-1}(y+c),\qquad x_0(t+2)=L(z+c'),
$$

where $c=x_0(t-1)+F_{0,t}(x_0(t))$ and $c'=x_1(t+3)+F_{1,t+2}(x_1(t+2))$ can be read off the slice. For cell 1 at $t+1$ and cell 0 at $t+1$ it gives

$$
x_1(t+2)+L^{-1}(y+c)=F_{1,t+1}(z)+L^{-1}y,\qquad L(z+c')+x_0(t)=F_{0,t+1}(y)+Lz .
$$

The terms with $y$ on the left and $z$ on the right cancel, and what remains is

$$
F_{1,t+1}(z)=x_1(t+2)+L^{-1}c,\qquad F_{0,t+1}(y)=x_0(t)+Lc' .
$$

So the fibre is the product of a fibre of $F_{0,t+1}$ and a fibre of $F_{1,t+1}$. Its size depends on the gates and on the slice. For $d=3$ it is 64 with two constant gates and 1 with two bijective gates. It can also vary within one slice map. The gate of the book with NAND on all three axes sends the four words with at most one 1 to 111 and is injective on the other four words. So Theorem C has no version with a constant $2^\delta$ for slack 3.

### 7.3 One level is needed

The hypothesis of Theorem C that all edges of slack 2 lie at the same level $t$ cannot be dropped either. For the path of three cells with $d=2$, identity couplings, the tick vector $(0,2,4)$ and a choice of random gates, the program finds fibres of different sizes in one slice map.

## 8. Proof of Theorem D and Corollary D

*Theorem D.* Let $E=\lbrace j\rbrace\cup I$. Let $\ell=t$ for a forward exit and $\ell=t+1$ for a backward exit. Let $\kappa$ agree with $k$ on $E$, and outside $E$ let $\kappa_m$ be the number in $\lbrace\ell,\ell+1\rbrace$ closest to $k_m$.

*$\kappa$ is an exit at $(j,I,t)$ too.* Replacing two numbers by the closest ones in $\lbrace\ell,\ell+1\rbrace$ does not increase their distance. So edges outside $E$ are fine. A cell of $I$ has tick $t=\ell$ in a forward exit and $t+2=\ell+1$ in a backward exit, so its edges to cells outside $E$ are fine for the same reason. Let $m\in N(j)\setminus I$. If the exit is forward, $k_m\ge t+1$, so $\kappa_m=t+1$ and $k_j=t+2$. If it is backward, $k_m\le t+1$, so $\kappa_m=t+1$ and $k_j=t$.

*The changed slice.* Fix a world $W$ and put $Y=X_k(W)$. Let $Y'$ arise from $Y$ by adding $x\ne0$ to one stored frame of one cell $q\notin N[i]$, namely

- in case (a) to $x_{i'}(t-1)$, the previous frame of $q=i'$,
- in case (b) to $x_w(t)$, the current or the previous frame of $q=w$, as $k_w$ is $t$ or $t+1$,
- in case (c) to $x_w(t+1)$, the current or the previous frame of $q=w$, as $k_w$ is $t+1$ or $t+2$.

In (b) and (c) choose $x$ with $C_wx\ne0$. Since $\delta=0$, $X_k$ is a bijection, so $Y'=X_k(W')$ for a world $W'$. The slices $Y$ and $Y'$ agree on $N[i]$. We show that $W(t+1)_i\ne W'(t+1)_i$.

*From $k$ to $\kappa$.* By Lemma 2, go from $k$ up to $\max(k,\kappa)$ and then down to $\kappa$ by moves of cells outside $E$. On the way up a cell moves from a tick $s$ to $s+1\le\ell$, on the way down from $s+1$ to $s\ge\ell+1$. So all moves have $s\le\ell-1$ or $s\ge\ell+1$, and by Section 4 a move reads only frames with index $s$ from the neighbours. In (b) and (c) the changed frame has index $\ell$, and it is never read. The cell $w$ itself does not move, because $\kappa_w=k_w$. In (a) the changed frame has index $\ell-1$. It is read only by a neighbour of $i'$ that moves from $t-1$ to $t$, and there is none, since all neighbours of $i'$ have ticks at least $t$. Since $i'\in E$, it does not move. So all moves act on the two configurations in the same way, and $X_\kappa(W)$ and $X_\kappa(W')$ differ exactly in the same stored frame, by $x$.

*Forward exits.* Write $\Delta(\cdot)$ for the sum of the values in $W$ and in $W'$, and $y=\Delta(x_j(t))$. Let $l\in I$. Its neighbours other than $j$ have $\kappa_m\in\lbrace t,t+1\rbrace$, so the slice at $\kappa$ shows $x_m(t)$. A neighbour $m\notin I$ of $j$ has $\kappa_m=t+1$, so the slice shows $x_m(t+1)$, and $m\ne q$. Equation (1) for $l$ at $s=t$ gives

$$
\Delta(x_l(t+1))=L_{l,j}y+\varepsilon_l,\qquad\varepsilon_l=\begin{cases}x&\text{in case (a) if }l=i'\\L_{l,w}x&\text{in case (b) if }w\in N(l)\\0&\text{otherwise.}\end{cases}
$$

Equation (1) for $j$ at $s=t+1$, where $x_j(t+1)$ and $x_j(t+2)$ are shown and equal, gives $y=\sum_{l\in I}L_{j,l}\Delta(x_l(t+1))$. Together

$$
\Bigl(1+\sum_{l\in I}L_{j,l}L_{l,j}\Bigr)y=\sum_{l\in I}L_{j,l}\varepsilon_l=\begin{cases}L_{j,i'}x&\text{in case (a)}\\C_wx&\text{in case (b).}\end{cases}
$$

The right-hand side is not 0, so $y\ne0$. Since $i\ne i'$, respectively $w\notin N(i)$, we have $\varepsilon_i=0$ and $\Delta(x_i(t+1))=L_{i,j}y\ne0$. So the next states of $i$ differ.

*Backward exits.* Now $i=j$ and $y=\Delta(x_j(t+1))$. Let $l\in I$. Its neighbours other than $j$ have $\kappa_m\in\lbrace t+1,t+2\rbrace$, so the slice shows $x_m(t+1)$. A neighbour $m\notin I$ of $j$ has $\kappa_m=t+1$, so the slice shows $x_m(t)$, and $m\ne w$. Equation (1) for $l$ at $s=t+1$ gives $\Delta(x_l(t))=L_{l,j}y+L_{l,w}x$ if $w\in N(l)$ and $L_{l,j}y$ otherwise. Equation (1) for $j$ at $s=t$ gives $y=\sum_{l\in I}L_{j,l}\Delta(x_l(t))$. So $(1+\sum_lL_{j,l}L_{l,j})y=C_wx\ne0$ and $y\ne0$. ∎

*Corollary D.* If $\lvert I\rvert$ is 1 or 3, then $\delta>0$ by Corollary C, and Theorem C(2) applies. Let $I=\lbrace j\oplus a,j\oplus b\rbrace$, where $a,b,c$ are the numbers $1,2,4$ in some order. Then $\delta=0$.

Let the exit be forward and $i=j\oplus a$. Take $w=j\oplus b\oplus c$. It differs from $j\oplus a$ in three coordinates and from $j$ in two, so $w\notin N[i]\cup N[j]$. The only cell of $I$ adjacent to $w$ is $j\oplus b$, so $C_w$ is a product of two invertible maps. $w$ is adjacent to $j\oplus b$, which is at $t$, so $k_w\le t+1$. It is adjacent to $j\oplus c$, which is at $t+1$ or higher, so $k_w\ge t$. Now (b) applies.

Let the exit be backward. Take $w=j\oplus a\oplus c$. The only cell of $I$ adjacent to $w$ is $j\oplus a$, and $C_w$ is again invertible. $w$ is adjacent to $j\oplus a$, which is at $t+2$, so $k_w\ge t+1$. It is adjacent to $j\oplus c$, which is at $t+1$ or lower, so $k_w\le t+2$. Now (c) applies. ∎

## 9. Proof of Proposition F

The two parities differ at every slack-one vector with $k_u\ne k_v$. Suppose that a vector with $k_u=k_v+1$ and $k_u\equiv a$ modulo 2 is reached. By safety $u$ is not enabled there. So $u$ is disabled whenever its own parity is $a$ and the other parity is $1-a$. By liveness $v$ is enabled there, so $v$ is enabled whenever its own parity is $1-a$ and the other is $a$. When $v$ fires, the state $(m,m)$ with $m\equiv a$ is reached. Suppose that $v$ is enabled at $(m,m)$. Then $(m,m+1)$ is reachable, where $v$ has parity $1-a$ and $u$ has parity $a$. So $v$ is enabled there although it is ahead, against safety. Hence $v$ is disabled at $(m,m)$, and by liveness $u$ is enabled and fires. In the state $(m+1,m)$ $u$ is ahead with parity $1-a$, so by safety $u$ is also disabled when its own parity is $1-a$ and the other is $a$.

So $u$ is disabled whenever the parities differ. At a reachable vector with $k_v=k_u+1$ the cell $v$ is disabled by safety and $u$ is disabled by what was shown, against liveness. ∎

## 10. The 96-bit world without a global tick

All theorems apply to Section 38.54, for every initial world among the $2^{96}$ and every control sequence.

- **One bit per cell.** Orient the cube, for instance from corners with an even to corners with an odd number of ones, or from the smaller to the larger number. With eight extra bits the cells run through the synchronous history of (38.54.2) in any order the bits allow. While one cell waits, the other seven fire at most 12 times in total. For both orientations $D(i,l)+D(l,i)=d(i,l)$, and these distances add up to $3+6+3=12$. In the orientation by number an edge is walked against its direction when a 1 becomes a 0, so $D(i,l)$ counts the ones of $i$ that are not ones of $l$. In the even-to-odd orientation the directions alternate along every path, so $D(i,l)$ is $d(i,l)/2$, rounded down if $i$ is even and up if $i$ is odd, where the parity of a corner is that of its number of ones.
- **One counter modulo 3 per cell.** It reaches all slack-one slices, and only these. While one cell waits, the others fire at most 24 times.
- **Bijective slices.** For any two slack-one tick vectors $k,k'$ the passage from the slice at $k$ to the slice at $k'$ is a bijection of $\lbrace0,\dots,4095\rbrace^8$. It is composed of maps $\Phi_{E,\Delta}$ and $\Phi_{E,\Delta}^{-1}$ of single cells, and $E$ is always read from slots of the three neighbours that this map does not change.
- **One mechanism.** The slot $p'=n$, which makes (38.54.2) invertible, is also the buffer that lets neighbours be one tick apart.
- **Beyond one tick.** The table in Corollary C and Corollary D describe what happens when a cell overtakes neighbours by two ticks.

This answers item 3 of the problem box as a mathematical question, with "admissible" slices in the sense that adjacent cells are at most one tick apart.

## 11. Literature and what is new

The use of a counter modulo 3 together with a stored previous state is known.

- K. Nakamura, *Asynchronous cellular automata and their computational ability*, Systems, Computers, Controls 5 (1974), no. 5, 58–66, and *Synchronous to asynchronous transformation of polyautomata*, Journal of Computer and System Sciences 23 (1981), 22–37, [doi:10.1016/0022-0000(81)90003-9](https://doi.org/10.1016/0022-0000%2881%2990003-9). Wacker and Worsch and Nehaniv (both below) credit the method for cellular automata to the first paper. According to Nehaniv it sketches a proof that no deadlock occurs. The second paper treats the same transformation, to judge by its title. Neither was consulted for this note.
- P. Gács, *Deterministic computations whose history is independent of the order of asynchronous updating*, [arXiv:cs/0101026](https://arxiv.org/abs/cs/0101026) (2001). The proof of Theorem 3.1, which is presented as a known result, contains the rule $P_3$ with the fields Cur, Prev and Age, called the "marching soldiers" scheme, and shows that it is locally commutative, so that the history of each cell does not depend on the order. Remark 3.2 observes that only the communicated part of the previous state has to be stored.
- S. Wacker and Th. Worsch, *Phase space invertible asynchronous cellular automata*, EPTCS 90 (2012), 236–254, [doi:10.4204/EPTCS.90.19](https://doi.org/10.4204/EPTCS.90.19), [arXiv:1208.2765](https://arxiv.org/abs/1208.2765). Section 4 has the same rule and its backward version, with an additional test that the stored previous state is legal. Theorem 7 states that the constructions for two mutually inverse synchronous automata are inverse to each other. So the substance of Theorem B(i), of the independence of the order and of the backward rule in B(v) is known.
- C. L. Nehaniv, *Asynchronous automata networks can emulate any synchronous automata network*, International Journal of Algebra and Computation 14 (2004), 719–739, [doi:10.1142/S0218196704002043](https://doi.org/10.1142/S0218196704002043). The corresponding result for networks on graphs, with proofs of freedom from deadlock and of exactness. Each node stores its current state, its previous state and a counter modulo 3. One synchronous update there takes three counts, while in $P_3$ it takes one.
- V. C. Barbosa and E. Gafni, *Concurrency in heavily loaded neighborhood-constrained systems*, ACM Transactions on Programming Languages and Systems 11 (1989), 562–584, [doi:10.1145/69558.69560](https://doi.org/10.1145/69558.69560). Scheduling by edge reversal: in an acyclic orientation the sinks operate and then reverse their edges. The rule $P_O$ is of this kind. Point each edge at the end that may move next. Then the enabled cells are the sinks, and firing a cell reverses its edges. The bit stores this moving orientation.
- J.-M. Couvreur, N. Francez and M. G. Gouda, *Asynchronous unison*, Proceedings of the 12th International Conference on Distributed Computing Systems (1992), 486–493, [doi:10.1109/ICDCS.1992.235005](https://doi.org/10.1109/ICDCS.1992.235005), and B. Awerbuch, *Complexity of network synchronization*, Journal of the ACM 32 (1985), 804–823, [doi:10.1145/4221.4227](https://doi.org/10.1145/4221.4227). Local clocks and synchronisers in distributed computing.
- T. Toffoli and N. Margolus, *Invertible cellular automata: a review*, Physica D 45 (1990), 229–253, [doi:10.1016/0167-2789(90)90185-R](https://doi.org/10.1016/0167-2789%2890%2990185-R). Second-order reversible rules.
- P. Arrighi, M. Costes, G. Dowek and L. Maignan, *Space-time deterministic graph rewriting*, [arXiv:2404.05838](https://arxiv.org/abs/2404.05838) (2024), and P. Arrighi, M. Costes and L. Maignan, *Space-time reversible graph rewriting*, [arXiv:2510.03296](https://arxiv.org/abs/2510.03296) (2025). A general framework for asynchronous rewriting in which events do not depend on the order, and in which nearby spacelike cuts determine each other. It uses a graph of dependencies instead of counters.

The following is specific to this note.

- For a rule that satisfies (Arch), the stored previous state is already part of the cell. So one bit, or one counter modulo 3, is the only additional memory, no legality test is needed, and in the reversible case *all* slack-one slices are bijective images of the initial world.
- The exact waiting bound in Theorem A(viii).
- The size $2^\delta$ of the fibres when neighbours are two ticks apart at one level, with the table for the cube, the criterion for the next state of a lagging cell, and the examples in Section 7 that bound the validity of the formula.
- Theorem D and Corollary D on local decoding.

No source for these statements was found. The search was limited, and no priority is claimed. The proofs are elementary. Proposition F is a small finite fact about two cells and is included for completeness.

## 12. Finite checks

The proofs above do not use a computer. The only statements that rest on computation are the example in Section 7.3 and the numbers after the table. The program tests the theorems directly on the definitions of Section 2. It needs only the Python standard library, reads no files and uses its own pseudo-random numbers, so its output is always the same. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch38-structure-theorems/local-clocks-for-second-order-rules.py
```

It prints one line per check and ends with `52 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 25 seconds of processor time.

| Statement | Range checked |
| --- | --- |
| the cell (38.53.4) | (Arch), the inverse formula and bijectivity on all $512\cdot4096$ transitions; the light cone (38.54.4) |
| Theorems A(i)–(vi), B(i)–(v) | all 75 labelled graphs with 1 to 4 vertices, all acyclic orientations and $P_3$, one random network with (Bij) and one without, all worlds, complete search over tick vectors up to horizon 3 (2 for four vertices): 37128 firings and 35266 choices of a set of enabled cells that fire together |
| 96-bit world | 400 runs of 10 ticks forward and back with random worlds, controls and schedules, compared with the synchronous history after each step; as a control of the test, 20 further runs that read the wrong slot all end in a wrong world |
| A(v), B(iii) on the cube | with ticks 0 to 3 there are 111 admissible vectors for the even-to-odd orientation, 95 for the orientation by number, 1238 slack-one vectors, and exactly these are reached |
| A(vii), B(v) | 7336 backward steps on 600 random graphs with up to 5 vertices |
| A(viii), B(vi) | longest waiting times on all connected graphs with 2 to 4 vertices, 1842 cases with orientation; in 192 of them the bound for the bit is smaller than $\sum_ld(i,l)$ |
| Proposition E | 400 random runs with separate reads |
| Theorem C | 8 graphs with 2 to 5 vertices in 9 settings, $d\le3$, random gates, couplings and maps of the inner words, all worlds and all vectors of the stated form with least tick 0 or 1 up to horizon 3 or 4: 2288 vectors |
| Theorem C, cube | every exit up to translation of the cube and of time (45, 29 or 45 vectors for each set $I$ with one, two or three elements and each direction), one random slice each, by complete search with the gates of the book; 351 sampled vectors with ticks 0, 1, 2, in 242 of which several cells are ahead |
| Theorem D | the changes used in the proof, for all exits of the cube with two overtaken neighbours and all $x\ne0$ (1827 slices); cases (a), (b), (c) on 5 small graphs |
| Section 7 | 7.1 all worlds up to tick 5; 7.2 six pairs of random gates of the book, all worlds; 7.3 one network |
| Proposition F | all 256 pairs of enabling rules modulo 2: two are safe and live, and neither reaches both orders |

The following results are computed, not proved.

- Of the 6561 tick vectors of the cube with ticks in $\lbrace0,1,2\rbrace$, 743 are slack-one. The other 5818 satisfy the hypothesis of Theorem C. For these $\delta$ takes the values 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12 with the frequencies 1776, 1320, 388, 1472, 376, 64, 352, 16, 2, 48, 4.
- For $k=(3,0,1,1,1,1,1,1)$ on the cube, with an edge of slack 3, random slices have fibres whose sizes are not all powers of 2.
- Of the $4^9$ pairs of enabling rules on one edge that see both counters modulo 3, 729 are safe and live, and 601 of these reach both orders.

The checks do not cover larger graphs, other schedulers than random ones on the cube, or more than one random slice for each exit of the cube. For these the proofs are the only evidence.

## 13. What is not settled

- **Larger leads.** For vectors with slack 3, or with edges of slack 2 at different levels, the size of a fibre depends on the gates and on the slice (Sections 7.2 and 7.3). There is no general formula here, and it is not decided for which such vectors the slices of the 96-bit world are bijections.
- **Local decoding on general graphs.** Theorem D gives sufficient conditions. When none of (a), (b), (c) holds, the lagging cell may or may not be able to decode its next state. In Section 7.1 it can.
- **Speed.** The bounds in A(viii) and B(vi) count firings. The time that the protocols need under a random scheduler is not studied.
- **Physics.** The reading of slack-one slices as spacelike surfaces, continuum Lorentz symmetry and the thermodynamic questions in items 1 and 2 of the problem box lie outside these theorems.
