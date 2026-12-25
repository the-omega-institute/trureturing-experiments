# Towers of nested tiles: free bodies and one remembered corner

Stack square tiles on top of each other without end, upwards and downwards, and require that one row of each tile, its window, be the summary of the tile directly below it: entry $j$ of the window is a fixed readout $q$ applied to row $j$ of the lower tile. This note describes all such towers, for every alphabet, every tile size and every readout. The other rows of each tile, its body, can be chosen freely. Apart from the bodies, a tower carries only one letter per layer, the corner cell of the window, and that letter obeys a recursion driven by the bodies. From this follow exact formulas for the number of towers over a given sequence of bodies, for the number of periodic towers and for the number of finite stacks that occur. For the readout AND, which defines the nested 64-bit tiles of the book, 63 of the 64 bits of a tile are fixed by two bodies, and the last bit records whether the tile two layers down is completely full. A companion result characterises when the one-to-two scale law of the book holds between two adjacent layers, and shows that its hypothesis cannot hold at every layer of a nonzero tower.

## 1. The question

[Section 39.16](https://github.com/the-omega-institute/trureturing-books/blob/a30b17083510b838393d29c577143d399642d50c/books/quantum-geometry/en/ch39-s46-discrete-infinitely-nested-unit-cell-universe-gr-qm-selfref-synthesis.md) of *Geometric Intuition for Quantum Computing* models space as a tile of $4\times4\times4$ voxels, a 64-bit word, nested in a larger tile without end. The eight voxels of the block $[2,4)^3$, bits $42,43,46,47,58,59,62,63$, form the window of the tile. The word $\mathsf{PEXT}_{42}(w)$ reads the window, and $\mathsf{Coarsen}_\forall(w)$ is the 8-bit word whose bit $j$ says that octant $j$ of $w$ is full. Equation (39.16.1) defines the space

$$
\Omega_\infty=\bigl\lbrace(w_k)_{k\in\mathbb Z}\in\mathrm{u64}^{\mathbb Z}:\ \mathsf{PEXT}_{42}(w_k)=\mathsf{Coarsen}_\forall(w_{k-1})\ \text{for all }k\bigr\rbrace
$$

of two-sided towers, and the section proves that it is nonempty, because every 8-bit word is the summary of some tile. Equation (39.16.2) states that one step of the voxel dilation on the parent matches two steps on the child, for the 256 pairs of a parent that is empty outside its window and a child obtained by inflating that window. The section notes that the law fails for other children, with the child $\mathtt{0x330032}$ under the parent $0$.

This raises the following questions.

1. What does $\Omega_\infty$ look like? How many towers lie over a given sequence of bodies, how many are periodic, and how much of a tile is fixed by the layers below it?
2. Which of these answers depend on the octant geometry and on AND, and which hold for every readout?
3. For which pairs of adjacent layers does the scale law of (39.16.2) hold, and can its hypothesis hold along a whole tower?

The answers: a tower is a free sequence of bodies plus one letter per layer obeying a recursion (Theorem 1). For AND, the extra letter is the corner bit 63, and it says whether the tile two layers down is full. So there are exactly two towers over every body sequence that is full below some layer and one tower over every other body sequence (Theorem 3). The scale law holds between two layers for all step counts exactly when a distance identity holds, and its hypothesis forces the zero tower if it holds at every layer (Proposition 4).

## 2. Definitions

**Tiles and readouts.** Let $A$ be a finite nonempty set, the *alphabet*, let $I$ be a finite set with $m\ge1$ elements, let $i_0\in I$, and put $I'=I\setminus\lbrace i_0\rbrace$. A *readout* is an arbitrary map $q:A^I\to A$. A *tile* is a map $w:I\times I\to A$, with rows $w(i,\cdot)\in A^I$. The row $w(i_0,\cdot)$ is the *window*, the restriction of $w$ to $I'\times I$ is the *body*, and the cell $(i_0,i_0)$ is the *corner*. Let $B=A^{I'\times I}$ be the set of bodies and $N=\lvert B\rvert=\lvert A\rvert^{m(m-1)}$. For $m=1$ there is exactly one body, the empty one, and $N=1$. The *coarse word* of a tile is $\rho(w)\in A^I$, $\rho(w)(j)=q(w(j,\cdot))$.

**Towers.** A *tower* is a sequence $w=(w_k)_{k\in\mathbb Z}$ of tiles with

$$
w_{k+1}(i_0,j)=q\bigl(w_k(j,\cdot)\bigr)\qquad\text{for all }k\in\mathbb Z,\ j\in I, \tag{T}
$$

that is, the window of each layer is the coarse word of the layer below. The set $\Omega=\Omega_q$ of towers is a closed subset of the compact space $(A^{I\times I})^{\mathbb Z}$ and is invariant under the *layer shift* $(\sigma w)_k=w_{k+1}$. The map $\beta:\Omega\to B^{\mathbb Z}$ sends a tower to its sequence $b=(b_k)$ of bodies. It is continuous and commutes with the shifts. The *fibre* over $b$ is $\beta^{-1}(b)$.

**The reduced recursion.** For a body $b$ let $g_b:A\to A$ be $g_b(a)=q(u)$, where $u(i_0)=a$ and $u(j)=q(b(j,\cdot))$ for $j\ne i_0$. For a word $u=(u_1,\dots,u_n)$ of bodies put $g_u=g_{u_n}\circ\dots\circ g_{u_1}$; the lowest layer $u_1$ acts first. The *rank* of $u$ is $\lvert g_u(A)\rvert$. Let $M$ be the $A\times A$ matrix with $M_{a,a'}=\lvert\lbrace b\in B:g_b(a)=a'\rbrace\rvert$; every row of $M$ sums to $N$.

**Symbolic dynamics.** A *conjugacy* is a homeomorphism that commutes with the shifts. The *full shift on $R$ symbols* is $\lbrace1,\dots,R\rbrace^{\mathbb Z}$ with the left shift. The *edge shift* of a matrix $M$ with nonnegative integer entries is the space of bi-infinite paths in the directed graph with vertex set $A$ and $M_{a,a'}$ edges from $a$ to $a'$. The *zeta function* of $\Omega$ is $\exp\bigl(\sum_{n\ge1}p_nz^n/n\bigr)$, where $p_n$ is the number of towers with $\sigma^nw=w$. The *word count* $W_L$, $L\ge1$, is the number of stacks $(w_1,\dots,w_L)$ that occur as $L$ consecutive layers of some tower, and the *entropy* is $\lim_L\frac1L\log W_L$. A set of body sequences is a *dense $G_\delta$* if it is a countable intersection of dense open subsets of $B^{\mathbb Z}$; *independent uniform bodies* means the product of the uniform measures on $B$.

**The book's instance.** $A=\lbrace0,1\rbrace$, $q=\mathrm{AND}$, $I=\lbrace0,1\rbrace^3$ coded as $0,\dots,7$, $m=8$, $i_0=7$ and $N=2^{56}$. With $\mathrm{off}=(0,1,4,5,16,17,20,21)$, the cell $w(j,v)$ is bit $2\mathrm{off}_j+\mathrm{off}_v$ of a 64-bit word. If bit $x+4y+16z$ is the voxel $(x,y,z)$, then row $j$ is the octant of the tile at the corner $2J$, where $J\in\lbrace0,1\rbrace^3$ is the binary form of $j$, and the readout of row $j$ is bit $j$ of $\mathsf{Coarsen}_\forall$. Row $7$ consists of bits $42+\mathrm{off}_v$, which are the window bits listed above, and cell $(7,j)$ is bit $j$ of $\mathsf{PEXT}_{42}$. So (T) is the defining condition of $\Omega_\infty$ in (39.16.1). The corner is bit $42+21=63$, the voxel $(3,3,3)$.

**The voxel geometry of the scale law.** Fix $d\ge1$, let $T=\lbrace0,1,2,3\rbrace^d$, $I=\lbrace0,1\rbrace^d$ and $i_0=(1,\dots,1)$, and identify the cell $(i,v)$ of a tile with the voxel $2i+v\in T$. Then row $J$ is the octant $\mathrm{Oct}(J)=\lbrace2J+v:v\in I\rbrace$, and the window cell $(i_0,J)$ is the voxel $v_J=2i_0+J$. For $S\subseteq T$ let $F(S)$ be the set of voxels of $T$ at $\ell^1$ distance at most 1 from $S$; for $d=3$ this is the book's step $\mathsf{stepChair64}(0,\cdot)$. With $q=\mathrm{AND}$, let $S_k\subseteq T$ be the set of ones of $w_k$. The *scale law* at step count $t\ge0$ between the layers $k-1$ and $k$ is

$$
v_J\in F^t(S_k)\iff\mathrm{Oct}(J)\subseteq F^{2t}(S_{k-1})\qquad\text{for all }J\in I, \tag{L}
$$

which for $d=3$ reads $\mathsf{PEXT}_{42}(F^t(w_k))=\mathsf{Coarsen}_\forall(F^{2t}(w_{k-1}))$. For $t=1$ this is (39.16.2). Write $\mathrm{dist}$ for the $\ell^1$ distance, and put $\mathrm{dist}(\emptyset,x)=\infty$ and $\lceil\infty/2\rceil=\infty$.

## 3. Results

**Theorem 1 (any readout).**

(1) *Coordinates.* For a tower put $y_k=q(w_k(i_0,\cdot))$. The map $w\mapsto(b,y)$ is a conjugacy from $\Omega$ onto

$$
Y=\bigl\lbrace(b,y)\in B^{\mathbb Z}\times A^{\mathbb Z}:\ y_{k+1}=g_{b_k}(y_k)\text{ for all }k\bigr\rbrace,
$$

with inverse

$$
w_k(i,j)=b_k(i,j)\ (i\ne i_0),\qquad w_k(i_0,j)=q\bigl(b_{k-1}(j,\cdot)\bigr)\ (j\ne i_0),\qquad w_k(i_0,i_0)=y_{k-1}. \tag{1}
$$

So $b_k$ and $b_{k-1}$ determine every cell of $w_k$ except the corner, and two towers with the same bodies differ at most in corners.

(2) *Fibres.* $\beta$ is onto. Put $E_k(b)=\bigcap_{n\ge1}g_{b_{k-1}}\circ\dots\circ g_{b_{k-n}}(A)$. Then $\lvert E_k(b)\rvert$ is nonincreasing in $k$, and the fibre over $b$ has $\max_k\lvert E_k(b)\rvert$ points, a number in $\lbrace1,\dots,\lvert A\rvert\rbrace$. Let $r$ be the least rank of a word. Every fibre has at least $r$ points. The fibre over $b$ has exactly $r$ points if and only if for every $K$ some word of rank $r$ (which may depend on $K$) occurs in $b$ at positions below $-K$. This holds on a dense $G_\delta$, and with probability one for independent uniform bodies.

(3) *Forgetting the past.* $\beta$ is injective if and only if every composite of $\lvert A\rvert-1$ maps $g_b$ is constant, and equally if and only if every composite of $\lvert A\rvert(\lvert A\rvert-1)/2$ maps is constant. The length $\lvert A\rvert-1$ cannot be lowered: for every $A$ with $\lvert A\rvert\ge2$ and every $m\ge1$ there is a readout with $\beta$ injective and a nonconstant composite of $\lvert A\rvert-2$ maps. If $\beta$ is injective, it is a conjugacy onto the full shift on $N$ symbols, and $w_k$ is determined by $b_{k-\lvert A\rvert},\dots,b_k$.

(4) *Counting.* $\Omega$ is conjugate to the edge shift of $M$. For $n\ge1$ the number of towers with $\sigma^nw=w$ is $\mathrm{tr}(M^n)$, and the zeta function is $1/\det(I-zM)$ for $\lvert z\rvert<1/N$. Let

$$
\Phi(S)=\bigl\lbrace q(u):\ u(i_0)\in S,\ u(j)\in q(A^I)\text{ for }j\ne i_0\bigr\rbrace\qquad(S\subseteq A),
$$

and let $E^*=\bigcap_{n\ge1}\Phi^n(A)$. Then for every $L\ge1$

$$
W_L=\lvert E^*\rvert\,\lvert q(A^I)\rvert^{m-1}N^L .
$$

Hence $N^L\le W_L\le\lvert A\rvert^mN^L$, with equality on the right if and only if $q$ is onto, and the entropy is $\log N=m(m-1)\log\lvert A\rvert$ per layer for every readout.

(5) *Full shifts.* If $\Omega$ is conjugate to the full shift on $R$ symbols, then $R=N$ and $\det(xI-M)=x^{\lvert A\rvert-1}(x-N)$. If all rows of $M$ are equal, or if $\beta$ is injective, then $\Omega$ is conjugate to the full shift on $N$ symbols. Whether the necessary condition is sufficient when $\lvert A\rvert\ge3$ is not decided here.

**Theorem 2 (two letters).** Let $A=\lbrace0,1\rbrace$ and

$$
s=\lvert\lbrace b:g_b=\mathrm{id}\rbrace\rvert-\lvert\lbrace b:g_b=\text{negation}\rbrace\rvert=\sum_{b\in B}\bigl(g_b(1)-g_b(0)\bigr).
$$

1. The fibre over $b$ has two points if there is $k_0$ such that $g_{b_k}$ is bijective for all $k\le k_0$, and one point otherwise.
2. $\beta$ is injective if and only if $q$ does not depend on the coordinate $i_0$. It is exactly two-to-one everywhere if and only if $q(u)=u(i_0)+h(u|_{I'})\bmod2$ for some $h:\lbrace0,1\rbrace^{I'}\to\lbrace0,1\rbrace$. In all other cases both fibre sizes occur: size one on a dense $G_\delta$ and size two on a dense set.
3. There are $N^n+s^n$ towers with $\sigma^nw=w$, and the zeta function is $1/((1-Nz)(1-sz))$.
4. $\Omega$ is conjugate to a full shift if and only if $s=0$, and then to the full shift on $N$ symbols.

For the parity readout and $m\ge2$ one has $g_b(a)=a+\sum_{i\ne i_0,v}b(i,v)\bmod2$, so $s=0$: $\Omega$ is conjugate to a full shift although $\beta$ is exactly two-to-one. So periodic counts do not detect whether the past is forgotten.

**Theorem 3 (AND).** Let $A=\lbrace0,1\rbrace$ and $q=\mathrm{AND}$, $m\ge1$. Call a tile or a body *full* if all its entries are 1; for $m=1$ the empty body is full.

* **(a)** $\beta$ commutes with the layer shift and is onto.
* **(b)** The fibre over $b$ has exactly two points if there is $j_0$ with $b_k$ full for all $k\le j_0$, and exactly one point otherwise. In the first case let $s(b)\in\mathbb Z\cup\lbrace+\infty\rbrace$ be the supremum of such $j_0$. The two towers differ exactly in the corners of the layers $k\le s(b)+2$, and in all layers if $s(b)=+\infty$.
* **(c)** $w_k$ is determined by $b_k$, $b_{k-1}$ and the bit "$w_{k-2}$ is full", and that bit is the corner $w_k(i_0,i_0)$. The other window cells are $w_k(i_0,j)=\mathrm{AND}_v\ b_{k-1}(j,v)$.
* **(d)** For every $n\ge1$ exactly $N^n+1$ towers satisfy $\sigma^nw=w$. The zeta function is $1/((1-Nz)(1-z))$, the entropy is $m(m-1)\log2$ per layer, and $W_L=2^mN^L$ for every $L\ge1$.
* **(e)** $\Omega$ is the disjoint union of two invariant sets. The first, $\Omega_0$, is the closed set of towers with no full tile, equivalently with all corners 0; $\beta$ maps it conjugately onto the full shift on $N$ symbols. The second, $\Omega_1$, is the set of towers with a full tile. Each of its towers is full from some layer downwards, and $\beta$ maps $\Omega_1$ bijectively onto the set $D$ of body sequences that are full below some layer.
* **(f)** Every shift-invariant Borel probability measure on $\Omega$ gives mass 0 to the towers that contain a full tile but are not full everywhere. So a stationary random tower almost surely has no full tile or consists of full tiles only.
* **(g)** $\Omega$ is not conjugate to any full shift.

The same holds for $q=\mathrm{OR}$ with 0 and 1 exchanged: "empty" (all entries 0) replaces "full", and the corner is 0 exactly when the tile two layers down is empty. For the book ($m=8$, $N=2^{56}$): bit 63 of $w_k$ says whether $w_{k-2}=\mathtt{0xFFFFFFFFFFFFFFFF}$, and the other 63 bits are functions of $b_k$ and $b_{k-1}$. The two towers over the constant sequence of full bodies are the constant towers $\mathtt{0xFFFFFFFFFFFFFFFF}$ and $\mathtt{0x7FFFFFFFFFFFFFFF}$. Any $L$ consecutive layers carry exactly $56L+8$ free bits, and the entropy is $56\log2$ per layer.

**Proposition 4 (the scale law along a tower).** Use the voxel geometry of §2 with $q=\mathrm{AND}$, $d\ge1$.

(1) For fixed $k$, the scale law (L) holds for all $t\ge0$ if and only if

$$
\mathrm{dist}(S_k,v_J)=\Bigl\lceil\tfrac12\max_{u\in\mathrm{Oct}(J)}\mathrm{dist}(S_{k-1},u)\Bigr\rceil\qquad\text{for all }J\in I .
$$

(2) The criterion holds if $S_{k-1}=\bigcup_{J\in W}\mathrm{Oct}(J)$ and $S_k=\lbrace v_J:J\in W\rbrace$ for some $W\subseteq I$. These are the 256 pairs of (39.16.2) when $d=3$. So for them the law holds for every step count $t$, not only for $t=1$.

(3) In every dimension $d\ge1$ some pair of adjacent layers of some tower violates (L) at $t=1$.

(4) If the hypothesis of part 2 holds for every $k\in\mathbb Z$, the tower is the zero tower.

So (39.16.2) is a statement about one pair of adjacent layers in a special state. Its hypothesis cannot be passed along a nonzero tower, and without it the law can fail.

## 4. Proof of Theorem 1

**Part 1.** Let $w$ be a tower and $y_k=q(w_k(i_0,\cdot))$. At $j=i_0$, (T) reads $w_{k+1}(i_0,i_0)=q(w_k(i_0,\cdot))=y_k$. At $j\ne i_0$ it reads $w_{k+1}(i_0,j)=q(b_k(j,\cdot))$, because row $j$ lies in the body. So the window of $w_{k+1}$ is the word $u$ with $u(i_0)=y_k$ and $u(j)=q(b_k(j,\cdot))$ for $j\ne i_0$, and by the definition of $g$

$$
y_{k+1}=q\bigl(w_{k+1}(i_0,\cdot)\bigr)=q(u)=g_{b_k}(y_k).
$$

This proves $(b,y)\in Y$ and formula (1), and (1) shows that $w\mapsto(b,y)$ is injective.

Conversely let $(b,y)\in Y$ and define $w_k$ by (1). The body of $w_k$ is $b_k$, and its window is the word with $y_{k-1}$ at $i_0$ and $q(b_{k-1}(j,\cdot))$ at $j\ne i_0$, so $q(w_k(i_0,\cdot))=g_{b_{k-1}}(y_{k-1})=y_k$. Hence $w_{k+1}(i_0,j)=q(b_k(j,\cdot))=q(w_k(j,\cdot))$ for $j\ne i_0$, and $w_{k+1}(i_0,i_0)=y_k=q(w_k(i_0,\cdot))$. This is (T), and the coordinates of $w$ are $(b,y)$. So the map is a bijection. In both directions a coordinate with index $k$ depends only on coordinates with indices $k$ and $k-1$, by a rule that does not depend on $k$. So both maps are continuous and commute with the shift. The last sentence of part 1 is read off from (1). $\square$

**Part 2.** By part 1 the fibre over $b$ is in bijection with the set $X(b)$ of all $y\in A^{\mathbb Z}$ with $y_{k+1}=h_k(y_k)$, where $h_k=g_{b_k}$. Put $E_{k,n}=h_{k-1}\circ\dots\circ h_{k-n}(A)$. For fixed $k$ these are nonempty sets, decreasing in $n$, so they are eventually equal to $E_k=E_k(b)$, which is therefore nonempty. For large $n$, $E_{k+1}=E_{k+1,n+1}=h_k(E_{k,n})=h_k(E_k)$. Hence $\lvert E_{k+1}\rvert\le\lvert E_k\rvert\le\lvert A\rvert$. The integers $\lvert E_k\rvert$ grow as $k$ decreases and are bounded, so there is $k_0$ with $\lvert E_k\rvert=\lvert E_{k_0}\rvert=\max_j\lvert E_j\rvert$ for all $k\le k_0$, and for $k<k_0$ the map $h_k:E_k\to E_{k+1}$ is a surjection between sets of equal size, hence a bijection.

If $y\in X(b)$, then $y_k\in E_{k,n}$ for all $n$, so $y_k\in E_k$ for all $k$. The map $X(b)\to E_{k_0}$, $y\mapsto y_{k_0}$, is injective: $y_{k_0}$ determines $y_k$ for $k>k_0$ by applying the maps $h$, and for $k<k_0$ because $y_k\in E_k$ and $h_k$ is injective on $E_k$. It is surjective: given $e\in E_{k_0}$, apply the maps $h$ upwards and the inverse bijections $E_{k+1}\to E_k$ downwards. So the fibre has $\lvert E_{k_0}\rvert$ points, a number between 1 and $\lvert A\rvert$. In particular $\beta$ is onto.

Each $E_k$ equals some $E_{k,n}$, the image of a composite, so $\lvert E_k\rvert\ge r$, and every fibre has at least $r$ points. Suppose that for every $K$ a word of rank $r$ occurs in $b$ below $-K$. For each $k$ there is such an occurrence below $k$. Then $E_k$ lies in the image of a composite of which the map of that word is a factor, so $\lvert E_k\rvert\le r$. Hence $\lvert E_k\rvert=r$ for all $k$, and the fibre has $r$ points. Conversely, if the fibre has $r$ points, then $\lvert E_k\rvert=r$ for all $k$, since all are at least $r$ and their maximum is $r$. For large $n$, $E_{k,n}=E_k$, so the word $b_{k-n},\dots,b_{k-1}$ has rank $r$; taking $k=-K$ gives a word of rank $r$ below $-K$.

Fix one word $u$ of rank $r$, of length $p$. The set of $b$ in which $u$ occurs at arbitrarily negative positions is the intersection over $K\ge1$ of the open sets $G_K$ of sequences that contain $u$ somewhere below $-K$. Each $G_K$ is dense, because a basic open set restricts finitely many coordinates and $u$ can be placed further to the left. By Baire's theorem the intersection is a dense $G_\delta$, and all its points have fibres with $r$ points. For independent uniform bodies, the disjoint blocks of length $p$ to the left of $-K$ are equal to $u$ independently, each with probability $N^{-p}>0$, so $G_K$ has probability one, and so has the countable intersection. $\square$

**Part 3.** If $\lvert A\rvert=1$ every statement is trivial (a composite of zero maps is the identity, which is constant), so let $\lvert A\rvert\ge2$ and put $L_0=\lvert A\rvert(\lvert A\rvert-1)/2$, the number of two-element subsets of $A$. Since $L_0\ge\lvert A\rvert-1$, constancy of all composites of $\lvert A\rvert-1$ maps implies constancy of all composites of $L_0$ maps. We show: (i) if all composites of $L_0$ maps are constant, then $\beta$ is injective; (ii) if $\beta$ is injective, then all composites of $L_0$ maps are constant; (iii) if all composites of some length are constant, then all composites of $\lvert A\rvert-1$ maps are constant. Together these give the two equivalences.

(i) If all composites of some length are constant, then $\lvert E_k(b)\rvert=1$ for all $b$ and $k$, and $\beta$ is injective by part 2.

(ii) Suppose some composite $g_{u_{L_0}}\circ\dots\circ g_{u_1}$ is not constant. Choose $a,a'$ with different images, and let $P_t$, $0\le t\le L_0$, be the set of images of $a$ and $a'$ after the first $t$ maps. All $P_t$ have two elements, because equal images stay equal. There are $L_0+1$ of them, so $P_s=P_t$ for some $s<t$. Let $b$ be the periodic body sequence with $b_{j(t-s)+i}=u_{s+1+i}$ for $j\in\mathbb Z$ and $0\le i<t-s$. The maps $g_{u_{s+1}},\dots,g_{u_t}$ restrict to bijections $P_s\to P_{s+1}\to\dots\to P_t=P_s$ that close up into a cycle. So each of the two points of $P_s$, placed at position 0, extends to a sequence in $X(b)$, by applying these bijections upwards and their inverses downwards. The fibre over $b$ has at least two points, and $\beta$ is not injective.

(iii) For $j\ge0$ write $a\sim_ja'$ if $g_u(a)=g_u(a')$ for every word $u$ of $j$ bodies. Then $\sim_0$ is equality, and $\sim_j$ is contained in $\sim_{j+1}$, because equal images stay equal. Splitting off the first map of a word,

$$
a\sim_{j+1}a'\iff g_b(a)\sim_jg_b(a')\ \text{for every body }b .
$$

So $\sim_{j+1}$ is determined by $\sim_j$, and $\sim_j=\sim_{j+1}$ implies $\sim_j=\sim_i$ for all $i\ge j$. Hence the number of classes of $\sim_j$ drops by at least one at each step until the sequence becomes stationary, which happens at some $j\le\lvert A\rvert-1$. By assumption some $\sim_j$ has a single class, so the stationary relation has a single class, and $\sim_{\lvert A\rvert-1}$ has a single class: every composite of $\lvert A\rvert-1$ maps is constant.

*Sharpness.* Let $A=\lbrace0,\dots,a-1\rbrace$ with $a\ge2$, $m\ge1$, and $q(u)=\max(u(i_0)-1,0)$. Every $g_b$ is the map $x\mapsto\max(x-1,0)$. Its $(a-1)$-st power is constant, so $\beta$ is injective, and its $(a-2)$-nd power takes the values 0 and 1.

*Consequences.* If $\beta$ is injective, it is a continuous bijection between compact Hausdorff spaces, hence a homeomorphism, and it commutes with the shift. The corner of $w_k$ is $y_{k-1}=g_{b_{k-2}}\circ\dots\circ g_{b_{k-\lvert A\rvert}}(y_{k-\lvert A\rvert})$, a composite of $\lvert A\rvert-1$ maps applied to some letter, so it is the constant value of that composite. With part 1, $w_k$ is determined by $b_{k-\lvert A\rvert},\dots,b_k$. $\square$

**Part 4.** Let $\Gamma$ be the directed graph with vertex set $A$ and edge set $A\times B$, the edge $(a,b)$ running from $a$ to $g_b(a)$. There are $M_{a,a'}$ edges from $a$ to $a'$. The bi-infinite paths of $\Gamma$ are the sequences $(y_k,b_k)_k$ with $y_{k+1}=g_{b_k}(y_k)$, that is, the elements of $Y$. So $Y$, and by part 1 also $\Omega$, is conjugate to the edge shift of $M$. A conjugacy maps $\lbrace w:\sigma^nw=w\rbrace$ bijectively onto the $n$-periodic paths, which are the closed paths of length $n$ with a marked start; their number is $\sum M_{a_0a_1}M_{a_1a_2}\cdots M_{a_{n-1}a_0}=\mathrm{tr}(M^n)$. Let $\lambda_1,\dots,\lambda_{\lvert A\rvert}$ be the eigenvalues of $M$. All rows of the nonnegative matrix $M$ sum to $N$, so $\lvert\lambda_i\rvert\le N$, and for $\lvert z\rvert<1/N$

$$
\sum_{n\ge1}\frac{\mathrm{tr}(M^n)z^n}{n}=\sum_i\sum_{n\ge1}\frac{(\lambda_iz)^n}{n}=-\sum_i\log(1-\lambda_iz),
$$

whose exponential is $1/\det(I-zM)$.

For the word count, a stack $(w_1,\dots,w_L)$ that satisfies (T) between its layers is determined by the window of $w_1$ and by the bodies $b_1,\dots,b_L$, since the window of $w_{k+1}$ is $\rho(w_k)$. If some tower has the window $c$ at layer 1, then replacing its bodies $b_1,b_2,\dots$ by arbitrary bodies and recomputing the windows above layer 1 by (T) gives another tower, because layer 0 and the window of layer 1 are unchanged. So $W_L=\lvert V\rvert N^L$, where $V$ is the set of windows that occur at layer 1. By (1) that window is $y_0$ at $i_0$ and $q(b_0(j,\cdot))$ at $j\ne i_0$. In the coordinates of part 1, $b_0$ can be changed freely without changing $y_0$, and its rows $b_0(j,\cdot)$, $j\ne i_0$, are independent elements of $A^I$. So $V=E'\times q(A^I)^{I'}$, where $E'$ is the set of letters that occur as $y_0$.

It remains to show $E'=E^*$. For $S\subseteq A$, $\bigcup_bg_b(S)=\Phi(S)$, because $g_b(a)$ is $q$ of the word with $a$ at $i_0$ and $q(b(j,\cdot))$ at $j\ne i_0$, and the rows of $b$ are independent. If $y_0$ occurs in a tower, then $y_0=g_{b_{-1}}\circ\dots\circ g_{b_{-n}}(y_{-n})\in\Phi^n(A)$ for every $n$, so $E'\subseteq E^*$. Conversely, the sets $\Phi^n(A)$ decrease, since $\Phi(A)\subseteq A$ and $\Phi$ is monotone, so they are eventually equal to $E^*$, and $\Phi(E^*)=E^*$. So every $e\in E^*$ is $g_b(e')$ for some body $b$ and some $e'\in E^*$. Repeating this downwards gives $y_0=e,y_{-1},y_{-2},\dots$ and bodies $b_{-1},b_{-2},\dots$, and choosing all bodies above layer $-1$ freely gives an element of $Y$. So $E^*\subseteq E'$.

Hence $W_L=\lvert E^*\rvert\lvert q(A^I)\rvert^{m-1}N^L$. Both factors before $N^L$ lie between 1 and $\lvert A\rvert$, which gives $N^L\le W_L\le\lvert A\rvert^mN^L$ and the entropy $\log N$. If $q$ is onto, then $\Phi(A)=q(A^I)=A$, so $E^*=A$ and $W_L=\lvert A\rvert^mN^L$. If $W_L=\lvert A\rvert^mN^L$, then $E^*=A$; since $E^*\subseteq\Phi(A)\subseteq q(A^I)$, $q$ is onto. $\square$

**Part 5.** The full shift on $R$ symbols has $R^n$ points with $\sigma^nx=x$. If $\Omega$ is conjugate to it, then $\sum_i\lambda_i^n=\mathrm{tr}(M^n)=R^n$ for all $n\ge1$. Then $\sum_i\lambda_iz/(1-\lambda_iz)=Rz/(1-Rz)$ as power series; comparing poles shows that the nonzero eigenvalues of $M$, with multiplicity, consist of the single number $R$. Since $N$ is an eigenvalue (the all-ones vector is an eigenvector), $R=N$ and $\det(xI-M)=x^{\lvert A\rvert-1}(x-N)$.

If all rows of $M$ are equal, let $v_{a'}$ be the common value of $M_{a,a'}$, so $\sum_{a'}v_{a'}=N$, and let $\Sigma=\lbrace(a',i):a'\in A,\ 1\le i\le v_{a'}\rbrace$, a set with $N$ elements. For each vertex $a$ choose a bijection $\lambda_a$ from the edges of $\Gamma$ that start at $a$ onto $\Sigma$, such that an edge ending at $a'$ receives a label with first component $a'$. Map a path $(e_k)$ to the label sequence $(\lambda_{\mathrm{start}(e_k)}(e_k))$. This is a conjugacy onto $\Sigma^{\mathbb Z}$. Given labels $(x_k)$, the start of $e_k$ is the end of $e_{k-1}$, which is the first component of $x_{k-1}$, so $e_k=\lambda^{-1}_{\mathrm{first}(x_{k-1})}(x_k)$ is forced. These edges form a path, because $e_k$ ends at $\mathrm{first}(x_k)$, the start of $e_{k+1}$. Both maps are given by local rules independent of $k$. If $\beta$ is injective, part 3 applies. $\square$

## 5. Proof of Theorem 2

Every $g_b$ is one of the four maps identity, negation, constant 0, constant 1.

**Part 1.** If $g_{b_k}$ is bijective for all $k\le k_0$, all sets $E_{k,n}$ with $k\le k_0$ equal $A$, so $\lvert E_k\rvert=2$ for $k\le k_0$ and the fibre has two points by Theorem 1(2). Otherwise $g_{b_k}$ is constant for arbitrarily negative $k$, every $E_k$ is a single point, and the fibre has one point.

**Part 2.** By Theorem 1(3) with $\lvert A\rvert-1=1$, $\beta$ is injective if and only if all $g_b$ are constant. If $q$ is constant, all $g_b$ are constant, $q$ ignores $i_0$, $q$ is not of the form $u(i_0)+h$, and $\beta$ is not two-to-one; so the claims hold. Let $q$ be nonconstant. Then $q$ takes both values, so for every $c\in\lbrace0,1\rbrace^{I'}$ there is a body $b$ with $q(b(j,\cdot))=c(j)$ for all $j\ne i_0$, and then $g_b(a)=q(c,a)$, where $(c,a)$ is the word with $a$ at $i_0$. Hence all $g_b$ are constant if and only if $q(c,0)=q(c,1)$ for all $c$, that is, if $q$ ignores $i_0$. By part 1, if all $g_b$ are bijective, every fibre has two points; if some $g_b$ is constant, the constant sequence $b,b,b,\dots$ has a one-point fibre. So $\beta$ is exactly two-to-one if and only if $q(c,0)\ne q(c,1)$ for all $c$, that is, $q(c,a)=a+h(c)\bmod2$ with $h(c)=q(c,0)$. In the remaining cases some $g_b$ is constant and some $g_{b'}$ is bijective. Then $r=1$, so by Theorem 1(2) the fibres have one point on a dense $G_\delta$; and the sequences equal to $b'$ below some layer form a dense set with two-point fibres.

**Part 3.** Let $p=\lvert\lbrace b:g_b(0)=1\rbrace\rvert$ and $t=\lvert\lbrace b:g_b(1)=1\rbrace\rvert$. In the order $0,1$, $M=\begin{pmatrix}N-p&p\cr N-t&t\end{pmatrix}$, with trace $N+(t-p)$ and determinant $(N-p)t-p(N-t)=N(t-p)$. So its eigenvalues are $N$ and $t-p=\sum_b(g_b(1)-g_b(0))=s$. Apply Theorem 1(4).

**Part 4.** If $\Omega$ is conjugate to the full shift on $R$ symbols, then $R=N+s$ and $R^2=N^2+s^2$ by part 3, so $2Ns=0$ and $s=0$. Conversely, if $s=0$ then $p=t$, both rows of $M$ are equal, and Theorem 1(5) applies.

*Parity.* For $q(u)=\sum_ju(j)\bmod2$, $g_b(a)=a+\sum_{i\ne i_0}\sum_vb(i,v)\bmod2$. For $m\ge2$ the index set $I'\times I$ is nonempty, so exactly half of the bodies have even sum, and $s=N/2-N/2=0$. $\square$

## 6. Proof of Theorem 3

For $q=\mathrm{AND}$, $g_b(a)=1$ if and only if $a=1$ and $\mathrm{AND}_v\ b(j,v)=1$ for all $j\ne i_0$. So $g_b$ is the identity if $b$ is full and the constant 0 otherwise. Exactly one body is full, so $s=1$. The case $m=1$ is included: there $N=1$, $g$ is the identity, and the towers are the two constant sequences.

**(a)** follows from Theorem 1(2); directly, $y=0$ solves the recursion for every $b$.

**(b)** The count is Theorem 2(1). Let $b_k$ be full for all $k\le j_0$. The recursion reads $y_{k+1}=y_k\wedge[b_k\text{ full}]$. One solution is $y=0$. The other solution has some $y_l=1$, and then $y_j=1$ for all $j\le l$. If $y_k=1$, then $y_{k-1}=1$ and $b_{k-1}$ is full, and inductively all $b_j$ with $j<k$ are full. Conversely, if all $b_j$ with $j<k$ are full, take $l\le k$ with $y_l=1$ and go up from $l$ to get $y_k=1$. So the second solution has $y_k=1$ if and only if $k-1\le s(b)$. By (1) the two towers differ exactly where the corner $w_k(i_0,i_0)=y_{k-1}$ differs, that is, for $k-2\le s(b)$.

**(c)** Formula (1) gives the first statement, with $w_k(i_0,i_0)=y_{k-1}=q(\rho(w_{k-2}))$, and $\mathrm{AND}_j\mathrm{AND}_v\ w_{k-2}(j,v)=1$ if and only if $w_{k-2}$ is full.

**(d)** Theorem 2(3) with $s=1$; AND is onto, so Theorem 1(4) gives $W_L=2^mN^L$ and the entropy $\log N$.

**(e)** If $w_{k+1}$ is full, its window is full, so $\rho(w_k)$ is all ones and $w_k$ is full. So a tower with a full tile is full from that layer downwards. By (c), $w_k$ is full for some $k$ if and only if some corner $w_{k+2}(i_0,i_0)$ is 1. Hence $\Omega_0=\lbrace w:\text{all corners are }0\rbrace$, which corresponds to $y=0$; it is closed and invariant, and $\beta$ restricted to $\Omega_0$ is a continuous bijection onto $B^{\mathbb Z}$, hence a conjugacy by compactness. $\Omega_1$ corresponds to the solutions $y\ne0$, and by (b) there is exactly one over each $b\in D$ and none over other $b$. (This also gives the count in (d): a periodic tower in $\Omega_1$ is full from some layer downwards, hence full everywhere, so $\Omega_1$ contributes one periodic tower for each $n$ and $\Omega_0$ contributes $N^n$.)

**(f)** Let $\mu$ be an invariant probability measure and $U_k=\lbrace w:w_k\text{ full}\rbrace$. By (e), $U_{k+1}\subseteq U_k$, and $\sigma^{-1}U_k=U_{k+1}$, so $\mu(U_k)=c$ does not depend on $k$. By continuity of measure, $\mu(\Omega_1)=\mu(\bigcup_kU_k)=c$ and $\mu(\text{full tower})=\mu(\bigcap_kU_k)=c$. Subtract.

**(g)** is Theorem 2(4) with $s=1$.

*OR.* Exchanging 0 and 1 in every cell turns AND towers into OR towers and commutes with everything above.

*The book.* The window bits and the corner bit 63 were identified in §2. The full tile is $\mathtt{0xFFFFFFFFFFFFFFFF}$, the tile that is full except for its corner is $\mathtt{0x7FFFFFFFFFFFFFFF}$, and these are the two towers over the constant full body sequence, with all corners 1 and all corners 0. The count of free bits is $\log_2W_L=8+56L$. $\square$

## 7. Proof of Proposition 4

With the identification $(i,v)\leftrightarrow2i+v$, row $J$ of a tile is $\mathrm{Oct}(J)$ and the window cell $(i_0,J)$ is the voxel $v_J$. So (T) says: $v_J\in S_k$ if and only if $\mathrm{Oct}(J)\subseteq S_{k-1}$. Any two voxels of the box $T$ are joined by an $\ell^1$ geodesic inside $T$ (change one coordinate at a time, monotonically). Hence $F^t(S)=\lbrace x\in T:\mathrm{dist}(S,x)\le t\rbrace$.

**Part 1.** $v_J\in F^t(S_k)$ if and only if $t\ge\mathrm{dist}(S_k,v_J)$. And $\mathrm{Oct}(J)\subseteq F^{2t}(S_{k-1})$ if and only if $2t\ge\max_{u\in\mathrm{Oct}(J)}\mathrm{dist}(S_{k-1},u)$, that is, $t\ge\lceil\frac12\max\rceil$. Two sets $\lbrace t\in\mathbb N:t\ge x\rbrace$ and $\lbrace t\in\mathbb N:t\ge x'\rbrace$ with $x,x'\in\mathbb N\cup\lbrace\infty\rbrace$ are equal if and only if $x=x'$.

**Part 2.** If $W$ is empty, both sides are $\infty$. Let $W$ be nonempty and let $H$ be the Hamming distance on $I$. Since $v_J=2i_0+J$, $\mathrm{dist}(v_{J'},v_J)=H(J,J')$, so the left side is $\min_{J'\in W}H(J,J')$. For $u\in\mathrm{Oct}(J)$, the distance from $u$ to $\mathrm{Oct}(J')$ is the sum over the coordinates of the distance from $u_i$ to $\lbrace2J'_i,2J'_i+1\rbrace$, which is 0 if $J_i=J'_i$ and at most 2 otherwise. So it is at most $2H(J,J')$. At the outer corner $u=3J=2J+J$ of $\mathrm{Oct}(J)$ it equals $2H(J,J')$, for all $J'$ at once. Hence $\max_{u\in\mathrm{Oct}(J)}\min_{J'\in W}\mathrm{dist}(u,\mathrm{Oct}(J'))=2\min_{J'\in W}H(J,J')$, and the criterion of part 1 holds. (These pairs are adjacent layers of towers: $\mathrm{Oct}(J)\subseteq S_{k-1}$ exactly for $J\in W$, so the window of $w_k$ is $\lbrace v_J:J\in W\rbrace$; and every pair of adjacent layers that satisfies (T) extends to a tower, as shown in the next part.)

**Part 3.** Take $S_{k-1}=\mathrm{Oct}(0)\setminus\lbrace0\rbrace$, which is nonempty. No octant is contained in it, so by (T) the window of $w_k$ is empty. Take the body of $w_k$ empty as well, so $S_k=\emptyset$. This pair of layers extends to a tower. Upwards, choose arbitrary bodies and compute windows by (T). Downwards, given $w_k$, choose for each $j$ a row $r_j\in\lbrace0,1\rbrace^I$ with $\mathrm{AND}(r_j)=w_k(i_0,j)$, which is possible because AND is onto, and let $w_{k-1}$ be the tile with these rows; then $\rho(w_{k-1})$ is the window of $w_k$; repeat. At $t=1$ the left side of (L) is false for $J=0$, since $F(\emptyset)=\emptyset$. The right side is true: the voxel $0$ is adjacent to a voxel of $S_{k-1}$ (change its first coordinate to 1), so $\mathrm{Oct}(0)\subseteq F(S_{k-1})\subseteq F^2(S_{k-1})$. For $d=3$ this is the child $\mathtt{0x330032}$ under the parent $0$ of §39.16.

**Part 4.** Suppose $S_{k-1}=\bigcup_{J\in W_k}\mathrm{Oct}(J)$ and $S_k=\lbrace v_J:J\in W_k\rbrace$ for every $k$. Then $S_k$ lies in the window $\mathrm{Oct}(i_0)$, and also $S_k=\bigcup_{J\in W_{k+1}}\mathrm{Oct}(J)$. A union of octants inside $\mathrm{Oct}(i_0)$ uses at most the octant $i_0$, so $W_{k+1}\subseteq\lbrace i_0\rbrace$ for all $k$. If $W_{k+1}=\lbrace i_0\rbrace$ for some $k$, then $S_k=\mathrm{Oct}(i_0)=\lbrace v_J:J\in I\rbrace$, so $W_k=I$, which is not contained in $\lbrace i_0\rbrace$ because $\lvert I\rvert=2^d\ge2$. So every $W_k$ is empty, and every $S_k$ is empty. $\square$

For $d=3$ the argument says more precisely: the only words that are both an empty-bodied parent $\mathsf{PDEP}_{42}(V)$ and an inflated child $\mathsf{Inflate}(W)$ are $0$ and the window $\mathtt{0xCC00CC0000000000}$, and the layer below the window is the full tile. So the hypothesis of (39.16.2) holds for two consecutive pairs of layers (full tile, window, corner bit) but never for three, unless all layers are zero.

## 8. Remarks

* **What the two-sided limit adds.** A stack that starts at a lowest layer $k_0$, an element of the book's space $\mathcal S_{k_0}$, has a free bottom window: every body sequence $(b_k)_{k\ge k_0}$ carries exactly $\lvert A\rvert^m$ such stacks, which is 256 in the book. In a two-sided tower, $m-1$ of the $m$ window cells are fixed by the body one layer below, and the last one by the infinite past. At most $\lvert A\rvert$ letters survive in the corner, and for AND a second letter survives only over body sequences that are full below some layer.
* **Boundary cases.** For $\lvert A\rvert=1$ there is one tower. For $m=1$, $N=1$ and a tower is a bi-infinite orbit of $q:A\to A$; for AND with $m=1$ there are $N^n+1=2$ periodic towers of every period and the zeta function is $1/(1-z)^2$.
* **Periodic counts do not see injectivity.** An injective $\beta$ forces $\mathrm{tr}(M^n)=N^n$, by Theorem 1(3) and (4). Parity shows that the converse fails.
* **The number $s$ as an influence.** For $A=\lbrace0,1\rbrace$ let $p=\lvert q^{-1}(1)\rvert/2^m$. A coarse word $c\in\lbrace0,1\rbrace^{I'}$ arises from $\prod_{j\ne i_0}\lvert q^{-1}(c_j)\rvert$ bodies, so $s/N$ is the expected value of $q(c,1)-q(c,0)$ for independent bits $c_j$ equal to 1 with probability $p$: the signed influence of the coordinate $i_0$ on $q$. For AND, $p=2^{-m}$ and $s/N=p^{m-1}=1/N$.
* **Three letters.** Among the $3^9=19683$ readouts with $\lvert A\rvert=3$ and $m=2$, exactly 513 have $\beta$ injective, and for 414 of these some $g_b$ is not constant, so composites of length 2 are needed. Exactly 723 readouts satisfy the necessary condition $\det(xI-M)=x^2(x-9)$ of Theorem 1(5). For 705 of them the sufficient conditions apply, so $\Omega$ is conjugate to the full shift on 9 symbols. The other 18 are not decided here. For example, with $I=\lbrace0,1\rbrace$, $i_0=1$ and $q(c,x)$ the letter for the word with $c$ at $0$ and $x$ at $1$, the readout $q(0,x)=x$, $q(1,x)=x+1\bmod3$, $q(2,0)=2$, $q(2,1)=q(2,2)=1$ has $M=\begin{pmatrix}2&4&3\cr 0&5&4\cr 4&3&2\end{pmatrix}$, which satisfies the necessary condition, while $\beta$ is not injective and the rows of $M$ differ. For a matrix with $\det(xI-M)=x^2(x-9)$ and rank 2, $\Omega$ is a full shift exactly when $M$ is strong shift equivalent to $(9)$ in the sense of Williams; this was not decided for the 18 matrices.

## 9. Literature and what is new

- Theorem 1(1) presents $\Omega$ as a skew product over the full shift on bodies with a finite fibre, and Theorem 1(4) as an edge shift. The counting of periodic points by traces and the determinant formula for the zeta function are due to R. Bowen and O. E. Lanford III, *Zeta functions of restrictions of the shift transformation*, Global Analysis, Proceedings of Symposia in Pure Mathematics 14, American Mathematical Society, 1970, 43–49, [doi:10.1090/pspum/014/9985](https://doi.org/10.1090/pspum/014/9985). Edge shifts, finite-to-one factor codes and their degree, and the labelling argument used in Theorem 1(5) are standard, see D. Lind and B. Marcus, *An Introduction to Symbolic Dynamics and Coding*, Cambridge University Press, 1995, Chapters 2, 4, 6, 8 and 9, [doi:10.1017/CBO9780511626302](https://doi.org/10.1017/CBO9780511626302).
- Conjugacy of edge shifts is strong shift equivalence of their matrices by R. F. Williams, *Classification of subshifts of finite type*, Annals of Mathematics 98 (1973), 120–153, [doi:10.2307/1970908](https://doi.org/10.2307/1970908). This is why the question left open in Theorem 1(5) is a question about the matrices $M$.
- The length $\lvert A\rvert-1$ in Theorem 1(3) is the classical bound for definite automata: an automaton with $n$ states in which every long enough input word forgets the initial state forgets it after $n-1$ letters. See M. Perles, M. O. Rabin and E. Shamir, *The theory of definite automata*, IEEE Transactions on Electronic Computers EC-12 (1963), 233–243, [doi:10.1109/PGEC.1963.263534](https://doi.org/10.1109/PGEC.1963.263534). The pair argument for $\lvert A\rvert(\lvert A\rvert-1)/2$ is the usual pair-graph argument.

New here are the reduction of nested tile towers with an arbitrary readout to this setting (Theorem 1(1)), the exact word count of Theorem 1(4) with the set $E^*$, the complete description for two letters (Theorem 2) and for AND and OR (Theorem 3), including the book's 64-bit instance with its corner bit 63, and Proposition 4 on the scale law of (39.16.2). A short literature search found no source for these statements about nested tiles. The search was limited, and no claim of priority is made.

## 10. Finite checks

The program [nested-tile-towers.py](nested-tile-towers.py) uses only the Python standard library and exact integer arithmetic, reads no files and uses fixed random seeds. Run it from the repository root:

```sh
python3 experiments/quantum-geometry/ch39-structure-theorems/nested-tile-towers.py
```

It prints one line per check and ends with `79 checks, 0 failures`. The exit status is 1 if a check fails. With Python 3.13 it needs about 9 seconds of processor time.

Most checks work on whole tiles, from the law (T) alone, and compare with the numbers predicted by the reduced recursion. A readout is a table of $\lvert A\rvert^m$ letters, so "all readouts" with $(\lvert A\rvert,m)=(2,3)$ means all 256 tables.

| Statement | Range checked |
| --- | --- |
| Theorem 1(1) | formula (1) on random stacks for all binary readouts with $m=2$, 100 ternary readouts with $m=2$ and 50 binary readouts with $m=3$; towers with equal bodies differ only in corners, over the body sequences below |
| Theorem 1(2) | 55640 body sequences that are periodic to the left, for all 16 binary readouts and every 131st ternary readout with $m=2$: the number of towers, counted on tiles, equals the size of the periodic core of the composite over one period; it is at least $r$, and equal to $r$ when the period word has rank $r$ |
| Theorem 1(3) | injectivity on tiles (acyclic pair graph) agrees with both criteria for 2746 readouts (all with $(\lvert A\rvert,m)=(2,1),(2,2),(2,3),(3,1),(4,1)$, every ninth with $(3,2)$); sharpness of $\lvert A\rvert-1$ for $\lvert A\rvert=2,\dots,8$; the window of $w_k$ is a function of $b_{k-3},b_{k-2},b_{k-1}$ for the 79 injective readouts among every seventh ternary readout with $m=2$; the counts 513 and 414 over all 19683 ternary readouts with $m=2$ |
| Theorem 1(4) | number of periodic towers on tiles equals $\mathrm{tr}(M^n)$ for the same 2746 readouts; the set of occurring windows has $\lvert E^*\rvert\lvert q(A^I)\rvert^{m-1}$ elements, and $\lvert A\rvert^m$ exactly when $q$ is onto, for 20242 readouts (all with $(\lvert A\rvert,m)=(2,1),(2,2),(2,3),(3,1),(4,1),(3,2)$); $W_L$ for $L=1,2$ by listing all stacks, for all readouts with $(\lvert A\rvert,m)=(2,1),(2,2),(3,1)$ and every sixteenth with $(2,3)$ |
| Theorem 1(5) | all 19683 ternary readouts with $m=2$: traces $9,81,729$ exactly when $\det(xI-M)=x^2(x-9)$; the counts 723, 705 and 18; the example of §8 |
| Theorem 2 | all binary readouts with $m=1,2,3$: the periodic counts $N^n+s^n$ on tiles, the criteria for injective and two-to-one, $s=0$ exactly for equal rows of $M$, the fibre sizes over constant body sequences, the numbers of readouts of each kind; $s$ for parity, AND and OR |
| Theorem 3 | AND and OR with $m=1,2,3$: $N^n+1$ periodic towers on tiles and the matrix $M$; part (b) on tiles for $m=2,3$; the book's instance: the masks, the window and the corner bit, $\mathsf{PEXT}_{42}\circ\mathsf{PDEP}_{42}=\mathrm{id}$, the two constant towers, 300 random body sequences each for AND and OR (where the two towers differ, the corner bit, the other 63 bits, the surviving windows), the $256\times256$ window matrix with traces $N+1$ and $N^2+1$ and its reduction to $M$, the counts $N^n+1$ for $n\le12$ |
| Proposition 4 | the equivalence of part 1 for all 64 legal pairs of adjacent layers when $d=1$, for 4000 random pairs when $d=2$ and for 800 random pairs when $d=3$, checking (L) up to $t=3d+1$, after which both sides no longer change; all $2^{2^d}$ pairs of part 2; the counterexample of part 3 for $d=1,2,3$; part 4 for $d=1,2,3$; for the book: the 256 pairs of (39.16.2), the child $\mathtt{0x330032}$, and the pairs $(V,W)$ with $\mathsf{PDEP}_{42}(V)=\mathsf{Inflate}(W)$ |

The checks do not cover: the conjugacies themselves (only the counts they imply are tested), fibres over body sequences that are not periodic to the left, the topological and measure statements (dense $G_\delta$, Theorem 3(f)), entropy as a limit, the 18 undecided ternary readouts, readouts with larger alphabets or tiles than listed, and Proposition 4 for $d\ge4$. The statements are proved above in general, and the checks only test them.
